# Domain decomposition: patches, tiles and MPI ranks

Sections 1 to 3 are the design, written before the code (with the reasons and the rejected alternatives); section
4 is how to build and run, section 5 what has been proved and how to repeat it, section 6 the runs on two GPUs of one
node, section 7 what has not been proved.

## 1. Goal

One domain (and its nests) runs as N *patches*. A patch is a rectangle of the horizontal grid with its own memory
(its points plus a halo), its own device and its own execution context. In the verified configurations, tested
single-node layouts (up to 48 CPU ranks or two NVIDIA GPUs) match WRF v4.8.0 real*8 (gfortran 14.2, glibc 2.41, one process, `-r8` or `-r8 -fdefault-double-8` as noted)
at tolerance 0 and match the corresponding one-patch run.

A patch is run by a *worker*. There are two kinds of worker, and they share every line of the decomposition code:

| Worker | Selected by | Transport between workers |
|---|---|---|
| tile: a host thread of one process | `run.tiles = PxQ` / `CPPWRF_TILES` | in-process mailboxes |
| rank: an MPI process | a `CPPWRF_MPI` build under `mpirun -n N` | `MPI_Isend` / `MPI_Recv` |

Tiles and ranks are not combined (an MPI run with `run.tiles` is an error).

## 2. Why exact decomposition is possible here

WRF dmpar is not bit-identical to serial WRF: its loop bounds are the patch's, so gfortran's vectorised loops put
different points in the SIMD body and in the scalar remainder, and glibc's libmvec lanes differ from the scalar
libm in the last bit ([PERF.md](PERF.md)). CPPWRF's kernels compute every point from its global index:
`cppwrf::vm::pow(x, y, i, n)` takes the lane from the position in *WRF's serial loop*, never from the launch
range. So a point computed on any patch gets the operations of the serial run, provided its inputs are the serial
run's. The decomposition therefore only has to (a) give every kernel the inputs of the serial run and (b) keep
every domain-wide operation (sums, maxima, scans in WRF's loop order, I/O order) independent of the layout.

## 3. Architecture

### 3.1 Patches and ownership

`P x Q` patches. Patch `t = tx + P ty` owns the mass points `[tx nx / P, (tx + 1) nx / P) x [ty ny / Q,
(ty + 1) ny / Q)` and the faces with the same indices. The patches at the domain's edge also own the last face
(`nx`, `ny`) and the lateral (physical-boundary) halo beyond the edge. Every point of every array of the serial run
has exactly one owner.

### 3.2 Memory: a window with global indices

A field of a patch is allocated for its *window*: the owned points plus `Grid::halo` (3) points on each side.
The view's origin is shifted so that `f(i, j, k)` takes the **global** indices: kernels, loop bounds, boundary
distances, `vm::` lanes and WRF's index-dependent branches are unchanged. `Grid` carries the patch (`Grid::win`),
`Layout::make` allocates the window, and `Layout` records the window so that host code can loop over it.

Rejected: *local indices* (a patch as a small domain with `nx = patch width`). Every use of an index as a position
(boundary zones, `i == ide - 1` branches, libmvec lanes, staggering at the last face) would need a translation, in
90 000 lines of verified kernels. Rejected: *whole-domain arrays in every worker* (an early tiling design): memory and I/O
not divided, which is the point of this task. Rejected: *whole-domain virtual memory with untouched pages*: not
possible on a GPU and it hides out-of-patch writes instead of preventing them.

### 3.3 Launches

`tile::ctx` is on for the whole life of a patch (initially it was active only inside each step). Every launch over `(i, j)` is clipped
to the points the patch owns (edge patches: open-ended, as the serial range). Launches whose index space is not
`(i, j)` (halo lines, boundary rings, edge copies, column batches) clip themselves to the window; `tile::Whole`
keeps meaning "this launch is not clipped to the owned points", and each of its uses states which points it
writes. Host loops over the domain (`fill_host`, the start-up code) loop over the window.

### 3.4 Halo exchange

Halo exchange semantics: *a patch receives the points other patches own inside its
window*. It is collective: every worker calls it with the same fields in the same order, so messages need no
field identifiers. For each (receiver, sender) pair both sides compute the same boxes from the patch table; the
sender packs them (a kernel on its device), the transport moves bytes, the receiver unpacks.

A boundary fill (`fill_halo*`) is: exchange; then per direction, x first, then y (WRF's order, which fixes the
corners):

- direction not periodic, or periodic with one patch along it: the serial halo-line kernel, on the window's
  tangential range, writing only halo points inside the window;
- direction periodic with several patches along it: a *wrap exchange*: halo point `i` receives the value of
  point `i mod n` from its owner, over the window's whole tangential range (so the y pass carries the x halos, as
  the serial y pass does).

Proof that this equals the serial fill: the serial fill is `value(i, j) = s_x s_y v(m_x(i), m_y(j))` with index
maps `m` and signs `s` per direction (the wall face keeps its value). The exchange delivers every interior point of
the window; each pass then applies one direction's map to rows/columns that already hold the serial values.

Halo transport. An exchange of a set of fields (a fill's exchange, a wrap exchange, a line of a periodic
direction) is *planned* at its first call and the plan is kept (per worker, keyed by the kind and the fields'
registry entries; a field freed and allocated again is a new entry, so a plan never names a freed field): the boxes
each worker sends and receives, their offsets in one send buffer and one receive buffer (a message per peer:
a 24-byte header naming the collective, its kind, its bytes and a fingerprint of its boxes, then its boxes, each
8-byte aligned, alignment padding sent as zeros), and on the GPU the boxes as a table
in device memory. Every later exchange with that plan:

1. packs every box it sends with **one** kernel launch on the worker's stream (`kpieces`: a block belongs to one box,
   a thread copies one 4- or 8-byte element), behind the kernels that wrote the fields;
2. moves the messages:
   - GPU-aware MPI (`run.gpu_aware_mpi`, below): waits for its stream (not the device), posts every receive
     (`MPI_Irecv`) into the device receive buffer, every send (`MPI_Isend`) from the device send buffer, one
     `MPI_Waitall`;
   - otherwise (any MPI, and tiles): one asynchronous copy of the whole send buffer into a pinned host buffer behind
     the pack, the wait for its stream, the same `MPI_Irecv` / `MPI_Isend` / `MPI_Waitall` over the pinned buffers
     (tiles: the in-process mailboxes), one asynchronous copy of the receive buffer to the device;
3. unpacks every box received with **one** launch on the stream. Nothing waits for it: the worker's next kernels
   are behind it on the same stream.

The buffers (device, pinned host) are the worker's, grown to the largest exchange and kept for the run. The CPU
build packs and unpacks with `memcpy` into the same buffers. MPI messages of the exchanges travel on a duplicate of
`MPI_COMM_WORLD` with a tag of their own (freed after a successful run); the received size is checked, and the
header (the collective's number and kind, the bytes, the fingerprint of the boxes: each box's field name, element
size, levels and extents in their order) before a byte is unpacked: workers whose calls differ in their kind,
their fields or their order stop with a message instead of unpacking another exchange's bytes. With device buffers
the header is a host message of its own posted just before each message (the same pair and tag: MPI keeps their
order). Every count is checked and the request storage allocated before the first post; a failed post or wait
calls `MPI_Abort` with the buffers alive. Periodic lines and per-level maxima have kinds of their own. A field
given twice to one exchange is exchanged once.

Why the bits cannot change: the plan's boxes are the ones the previous code computed per call (the same functions of
the patch table); pack and unpack copy raw 4- or 8-byte patterns, no arithmetic; the boxes a worker receives are
points other workers own and the boxes it sends points it owns, so no box read is written in the same exchange, and
the boxes received are disjoint (each point has one owner): neither the order in which messages arrive nor the
scheduling of the launch's blocks can change what a point holds. The receive buffer is unpacked only after
`MPI_Waitall` (and, staged, after its copy to the device, on the same stream). Before, every exchange waited for the
whole device twice (`gpuDeviceSynchronize` before the pack and after the unpack), launched one kernel per (field,
peer) box in each direction, staged through pageable `std::vector`s (copied once more per message) and received
with a blocking `MPI_Probe` / `MPI_Recv` per peer in rank order.

Fewer exchanges and overlap with the acoustic steps. `SmallStep::run_stage` merges fills where no launch
between two of them reads the first one's halo or writes its fields: the stage's three opening fills (u_2, v_2,
ph_2, t_save, u_save, v_save; mu_2, muts; p, al) become one after calc_p_rho (which reads only its column), without
u_2 and v_2 (advance_uv reads and writes them only at the point, and the fill after advance_uv refreshes their halos
before any other launch reads them: the halos read are the same values); each small
step's mu_2 / mudf / muts goes with ph_2 / p / al after calc_p_rho (advance_w, its boundary update and calc_p_rho read
those three only at the point and write none of them); the last small step's goes with the stage's muts / ru_m /
rv_m / ww_m. A field's halo then gets the same values later, before its first reader (P8 with n_sound 4: 49
exchanges per time step instead of 65). The fill before each advance_uv is a `FillAsync` (core/halo.hpp): `begin`
packs and queues the send buffer's copy, marks the stream (`host_mark`: under CUDA graphs the open segment is
launched there) and returns; advance_uv is launched for the patch's points at least one point from its edges
(`launch_interior`: it reads its fields at (i - 1, j), (i, j - 1) and the point, so those points read no halo point of
the fill); `finish` waits for the marker only (`host_section_begin_at_mark`: the interior launch runs on during the
transfer), moves the messages, unpacks behind the interior launch and makes the boundary fill; `launch_rest`
launches the other points (four strips, `tile::Region`). Every point of advance_uv is computed once by the same
operations from the same inputs; the launches between `begin` and `finish` write no point of the fields and read
none of their halos; no other collective may run in between (checked). Without a decomposition, with
`CPPWRF_TILE_CHECK` (whose launch sequence is the one-patch run's) or with `CPPWRF_HALO_OVERLAP=0` advance_uv is one
launch after the fill, as before. The vm dump (one patch) keeps the fills one by one.

Rejected: one-sided pulls from the neighbours' arrays (`cudaMemcpy3D` between tiles' copies): needs every
worker's memory in one address space. Not done: CUDA IPC between the ranks of a node (a neighbour's device buffer
mapped once), which a GPU-aware MPI does itself over NVLink / PCIe where it can.

### 3.5 Domain-wide operations

| Operation | How it stays layout-independent |
|---|---|
| maximum (CFL, adaptive time step, map factor maxima) | maximum over own points, then over the workers (exact) |
| sums (diagnostics) | the summands go to the root in global order; the root adds them in the serial order |
| "any point in the row" / scans in WRF's loop order (Tiedtke rows, Noah's carried RC) | a collective per-row reduction / west-to-east hand-over |
| a value at one point (ideal `u_base` = column (0, 0)) | the owner sends it to all |
| fatal stops | each worker's code; the smallest non-zero code wins everywhere (WRF's first stop) |

The maxima, the fatal codes, the per-row reductions and the owner's value reach every worker in one `MPI_Allgather`
(each value behind the header that names the collective, checked on arrival); every worker then combines them in
worker order, as it combined the messages it received from each worker in turn before (previously, a message
from every rank to every other rank). Tiles keep the messages. `CPPWRF_TILE_TRACE=1` only prints: a rank-local
setting cannot make the ranks' calls differ (it selected the messages before, which could hang an MPI run).

### 3.6 Input and output

Output (wrfout, wrfrst, auxhist, native snapshots and restart, diag.csv, run.json): **one writer**, patch 0. The
code that builds WRF's output (`WrfHistory`, the restart writers) runs on the writer only, inside a
`tile::Service` scope: the other workers wait in that scope and answer the writer's requests, each a whole field
gathered from its owners (`tile::download`) or the writer's values spread to the workers that hold the points
(`tile::upload`). The file is the serial run's because the same writer code gets the same arrays in the same
order. The writer holds one whole variable at a time, as WRF's monitor process does (and the few whole arrays
`WrfHistory` keeps between calls). Parallel netCDF was rejected: it would need the netCDF-4 parallel layout and a
proof of identical bytes for no gain in correctness. Running `WrfHistory` on every worker with gathers inside was
rejected too: every branch of that code would have to be symmetric on workers that hold no whole arrays.

Input: a real-data start reads only the worker's window (patch and halo) of wrfinput's 3-D variables
(`io_netcdf::WArray`: a window of a variable under the whole variable's flat index, so the start's code is the
one-patch code) and computes the base state on it. What is still whole on every worker: wrfinput's 2-D variables
during the start (1 / nz of a 3-D field each), the wrfbdy records and the lateral boundary slabs (whole edges:
perimeter, not area), a restart file's fields one at a time while they are read, and the ideal cases' initial
arrays during the start. The writer also holds the output frame it stages for the NetCDF file (every variable of
the frame, as a run with one patch does). None of this changes values.

### 3.7 Nests

Each domain has its own decomposition, the same `P x Q` over its own points; `tile::Use` selects the domain whose
patch clips the launches. Force, feedback and the nest's initialisation read one grid while writing the other, and
a worker's patch of the parent and its patch of the nest cover different areas. The kernel that writes a domain
runs on the worker's patch of that domain and reads a **copy of a box** of the other domain's field
(`tile::WholeCopy` with a box, `nest::WholeField`): the points of that field the worker's kernel reads, each from
its owner (`tile::gather_box`: every worker computes every worker's box, so a worker sends each other worker the
part of its own points inside that worker's box, and nothing where they do not meet). The copy is allocated for
the box and indexed with the domain's indices, so the interpolation and averaging kernels are unchanged.

- Forcing: of the nest's boundary slabs (whole edges on every worker) a worker computes the entries of the nest's
  points it holds, its patch and halo (the relaxation reads the entries of a point's neighbours). The nest's own
  field is the worker's, its halo exchanged after the coupling; the parent's box is the area under those points
  with the 5 x 5 stencil.
- Feedback: the worker's patch of the parent reads the nest's box over that patch (two parent cells around it); a
  worker whose patch does not meet the nest receives nothing. The smoother reads neighbours on the parent: the
  parent field's halo is exchanged after every pass.
- The nest's initialisation (once) and the history fields' feedback (the writer finds the pairs of fields and names
  them to the other workers, `tile::field_index`) read whole copies (`tile::gather`).
- The coupling of the nest forcing averages `mu_2` across the patches' edges, so `mu_2`'s points of the other
  workers are exchanged before it; its lateral halo stays as the dycore's schedule left it, as in WRF.

Rejected: whole copies of both fields for every forced and fed-back field (the first implementation: exact, but
every worker received every field of both domains at every nest step, and a nested run slowed down with more
ranks); one-sided reads of another worker's memory (tiles only).

### 3.8 What a build without MPI keeps

`CPPWRF_MPI` is off by default. Without it no MPI header is included and the transport is the in-process one only.
With one patch nothing is exchanged, the window is the whole domain and every range is the serial range.

## 4. Building and running

```bash
# CPU, MPI ranks (any MPI with the C API: MPICH, Open MPI); CPPWRF_MPI is OFF by default
cmake -B build-mpi -DCMAKE_BUILD_TYPE=Release -DCPPWRF_DOUBLE=ON -DCPPWRF_ENABLE_CUDA=OFF -DCPPWRF_MPI=ON
cmake --build build-mpi -j --target cppwrf
OMP_NUM_THREADS=4 mpirun -np 6 build-mpi/cppwrf CONFIG.ini                    # 2 x 3 patches (P <= Q, most square)
CPPWRF_RANKS=3x2 OMP_NUM_THREADS=4 mpirun -np 6 build-mpi/cppwrf CONFIG.ini   # or run.ranks = 3x2
# CUDA with MPI ranks: a node's ranks over its GPUs (local rank r on device r mod count), or CPPWRF_RANK_DEVICES
cmake -B build-cuda-mpi -DCMAKE_BUILD_TYPE=Release -DCPPWRF_DOUBLE=ON -DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_MPI=ON
mpirun -np 2 build-cuda-mpi/cppwrf CONFIG.ini
# tiles: the same decomposition as host threads of one process, any build
CPPWRF_TILES=2x2 build/cppwrf CONFIG.ini
```

- Ranks times `OMP_NUM_THREADS` should not exceed the cores (CPU build). The result does not depend on either.
- Rank 0 writes every output file and the log; the other ranks' standard output is discarded, their errors go to
  standard error, and an error on any rank ends the run (`MPI_Abort`).
- A patch must be at least 3 points wide. A 2-D (x-z) domain needs `Nx1`, a y-z domain `1xN`.
- A nested run uses the same `P x Q` for every domain.
- CUDA builds: each rank takes a device by its rank among the ranks of its node (`MPI_Comm_split_type` with
  `MPI_COMM_TYPE_SHARED`), not by its global rank. With `CPPWRF_RANK_DEVICES=d0,d1,...` (non-negative device numbers
  below the count the rank sees, else the run stops with an error) node-local rank `r` takes `d[r mod n]`; without it
  and with several visible devices `r mod count`; with one visible device (also when the launcher gives each rank its
  own through `CUDA_VISIBLE_DEVICES`) every rank stays on device 0, as one process. Only the entry a rank takes must
  be below the count it sees. The numbering assumes that the ranks of a node see the same devices in the same order
  (or one device each) and that `MPI_COMM_TYPE_SHARED` spans the node: a launcher that gives the ranks of a node
  reordered `CUDA_VISIBLE_DEVICES` lists, or an MPI whose shared-memory communicator is narrower than the node, can
  put two ranks on one GPU (the per-device budget below still counts them by UUID within the communicator). Rank 0 prints the mapping
  (`cppwrf: CUDA device of each rank ...`) unless every rank is on device 0. The device is a rank's context only:
  results do not depend on it.
- CUDA builds: K ranks of a node on one device (counted by the device's UUID) each size their work buffers (the
  column physics' work arrays, RRTMG's batch scratch: `device_work_budget`) for 1 / K of the budget of one process,
  and every rank sizes the column work buffer for its own patch's columns. Both only change how many columns a launch
  takes; every column is computed by itself, so the values do not change.
- The run prints `cppwrf: peak host memory: ... MiB the writer (rank 0), ... MiB the largest other rank, ... MiB in all`.
- GPU builds, the halo transport (section 3.4): `run.gpu_aware_mpi = auto | on | off` (the environment
  `CPPWRF_GPU_AWARE_MPI` overrides it; rank 0's mode holds for every rank). `auto` (default): device buffers to MPI
  when the library of every rank reports at run time that it takes device memory (one rank that does not, or cannot
  say, gives pinned host buffers for all) (Open MPI: `MPIX_Query_cuda_support()`, built
  with CUDA; MPICH 4 or later: `MPIX_GPU_query_support`, which MPICH enables with `MPIR_CVAR_ENABLE_GPU=1` when it
  was built for the GPU; ROCm: the `rocm` equivalents), else pinned host buffers. `on`: device buffers unless the
  library of a rank reports that it does not take device memory: then the run stops at its start with an error that
  says so (an Open MPI built without CUDA had every rank crash in its shared-memory transport, `mca_btl_vader`, at the
  first exchange); a library that cannot say (no query: an MPI without `MPIX_Query_cuda_support` /
  `MPIX_GPU_query_support`) is taken at the setting's word, so `on` is the way to force device buffers with such a
  library. HIP: Open MPI before 5.0 has no ROCm query (`MPIX_Query_rocm_support` came with 5.0), whether or not
  its UCX was built with ROCm (the usual ROCm-aware Open MPI 4 setup); `on` is then trusted, so give it only when
  the library takes device memory. `off`: pinned host buffers. Rank 0 prints
  the choice: `cppwrf: halo exchanges from and into device buffers (GPU-aware MPI)` or `... through pinned host
  buffers`, with what the library reported. To see what an installation offers: `ompi_info --parsable --all | grep
  mpi_built_with_cuda_support:value` (Open MPI), `mpichversion` / `MPIR_CVAR_ENABLE_GPU` (MPICH). The values do not
  depend on the choice.
- GPU builds: an MPI rank runs its time steps as CUDA graphs, as one process does (the segments between its halo
  exchanges and fatal checks; `CPPWRF_GRAPHS=0` launches without them), and prepares the next step while the device
  runs the last one. Tiles (several workers in one process) launch without graphs.
- A rank that stops names itself and the MPI operation it was in, on stderr: MPI's errors are returned to CPPWRF
  (`MPI_ERRORS_RETURN`) and reported as `cppwrf: error (rank R): MPI: <call> failed (rank R: <MPI's error string>)`
  before `MPI_Abort`; a fatal signal (SIGSEGV, SIGBUS, SIGFPE, SIGILL, SIGABRT) prints `cppwrf: rank R: SIGSEGV during
  <operation>` before the library's own handler; `MPI_Abort` and an exit without `MPI_Finalize` (Open MPI then says
  only that a process exited "improperly") print `cppwrf: rank R: MPI_Abort during <operation>` / `... exits without
  MPI_Finalize during <operation>`. The operations: a halo exchange (pinned host or device buffers), a collective
  (`MPI_Allgather`), a message, the run outside an MPI call, the end of the run, `MPI_Finalize`.
- `CPPWRF_HALO_STATS=1`: each worker prints its exchanges, plans, messages and bytes sent at its end, and the wall
  time of every plan's exchanges in four parts (pack launch, wait for the stream, transfer, unpack launch; the
  overlapped ones marked) and of the other collectives by kind (3 maximum, 5 fatal codes). `CPPWRF_HALO_OVERLAP=0`:
  advance_uv waits for the fill before it (section 3.4).
  `CPPWRF_TILE_DEVICE_BUFFERS=1` (tiles, GPU builds; a check): the exchanges take the device-buffer path that a
  GPU-aware MPI takes, the bytes copied through the mailboxes.
- The MPI binary without `mpirun`, or with one rank, is the one-process program.
- Debugging: `CPPWRF_TILE_TRACE=1` prints every message of the collectives; `CPPWRF_TILE_CHECK=1` (tiles, CPU
  build, no nests) compares every launch of every step with a run with one patch and names the first field and
  point that differ. Host code of a decomposed run that stands for launches of the one-patch run calls
  `tile::after_launch` once per launch it replaces, leaving their fields as they do (Noah's RC at the land-ice
  points, Tiedtke's row flag). The suite cases `*_chk` (tests/verify/cases/85_tiles.py, `suite.tile_check`) run it.

## 5. What has been proved

All runs are on one Colab G4 runtime (AMD EPYC 9B45, 48 vCPUs, 176 GB; NVIDIA RTX PRO 6000 Blackwell), MPICH
4.2.1 of Debian 13 (CPU) and MPICH 4.2.0 of the runtime's Ubuntu (GPU), with `tools/colab/colab_mpi.sh` and
`tools/bench/colab_bench.sh --scaling`. "Identical" means: the suite's comparison of every variable of every
wrfout frame with the WRF real*8 reference at tolerance 0 passes, as for a run without MPI, and every output file
of the layout (wrfout, wrfrst, auxhist, native snapshots and restarts; not the logs and the files that hold wall
times) has the sha256 of the run with one rank.

**CPU FP64, MPI ranks, every layout identical:**

| Cases | Layouts (P x Q) | Rank counts |
|---|---|---|
| R1 (dry dynamics), P4 (WSM6, KF, YSU, Noah, RRTMG), MYNN, N3 (two-way nest, feedback, smooth_option 2), em_quarter_ss (periodic x and y, TKE), em_squall2d_x (2-D: N x 1), the native restart check of MYNN, Morrison 1 h restarted from WRF's wrfrst in the middle | 1, 1x2, 1x3, 3x1, 2x2, 1x5, 5x1, 2x3, 3x2, 2x4, 4x2, 8x1, 1x8 | 1, 2, 3, 4, 5, 6, 8 |
| 53 CPU FP64 suite cases (tools/colab/colab_mpi.sh, 2026-11-14: `SUITE PASS 53` in every layout): R1 and T1 (dry dynamics, TKE); the physics suites P1, P2 and P4 - P9, MYNN, Noah-MP (NMP1) and the slab LSM (SLAB1); Morrison, ACM2 over Pleim-Xiu, auxhist3 (A09) and the skin-temperature options on the nest (SKN), these four restarted in the middle from their wrfrst files; V1 - V3 (tropics, Arctic with sea and land ice, Alps at 3 km); Tiedtke (T6), gravity wave drag (G2), fractional sea ice (F1), WRF's default CONUS namelist on two domains (D0 / D0V, 6 h; D0V also writing wrfrst files); Dudhia shortwave, RRTM longwave, Kessler + KF, aerosol-aware Thompson (C01), hypsometric_opt 1 (HY1); the adaptive time step (B01), grid nudging (FD1, nested FDN), sst_update (SU1), the skin SST (SKV); the nests N2, N3, N3D50 and Morrison and ACM2 on N3; seven idealised cases (hill2d_x, grav2d_x, squall2d_x and _y, quarter_ss periodic, open and with km_opt 2); w_damping (W1); the restart checks of P1 and MYNN; the drop-in runs of P1 and N1 | 1, 2x3, 4x2, 1x5 | 1, 5, 6, 8 |
| P4, L (359 x 269 x 44, a domain the suite has never seen), N3, 1 h with history: every layout's wrfout against the one-process run's | 1x2, 2x2, 2x4, 3x4, 4x6, 6x8 | 2 to 48 |

**CUDA FP64.** On the RTX 2060, thread tiles (the same engine and the same pack / unpack kernels as MPI
ranks): squall2d_x with 1, 2, 3 tiles, quarter_ss 2x2, 1x3, 3x1 and P4 2x1, 2x2 are byte-identical to the CUDA run
with one patch, whose snapshots and wrfout are the CPU build's. The CUDA build with `CPPWRF_MPI` compiles and
links on the Colab runtime, and under `mpirun -np 1` 8 cuda_dp suite cases pass against the WRF references; the
CUDA FP32 build as one process writes the base revision's files (5 of 6 cases every file; MYNN's native restart
differs, a file that carries the build's commit). **On the Colab runtime several MPI ranks on one GPU have not been run** (they were on an RTX 2060, below): the runtime's
Ubuntu MPICH package (4.2.0, built for PMIx) starts every process as a world of one under its own `mpirun`, so the
"2 rank" runs there were two one-process runs writing the same files. A CPPWRF_MPI build now stops when
`CPPWRF_RANKS` or `run.ranks` asks for several ranks and the process is alone (a build without MPI too), and `tools/colab/mpi_gpu.sh` uses the runtime's
Open MPI (whose `mpirun` starts two ranks there); that run has not been made.

**Several CUDA FP64 ranks on one GPU** (an RTX 2060, 6 GB; MPICH 5.0.2 from its PyPI wheel, whose
`mpirun` starts real ranks): P1 and P4, 3 steps, with 2 ranks (1 x 2) and 4 ranks (2 x 2), each with
`CPPWRF_RANK_DEVICES` unset and set to `0,0`: every snapshot and diag.csv (without its wall-time column) is
byte-identical to the CUDA run with one process, whose snapshots are the CPU build's. P4 with 4 ranks on the 6 GB GPU
needs the per-rank work buffers (section 4): before them each rank reserved the column work buffer for the whole
domain, the four ranks held 5417 MiB after the set-up and rank 1 stopped for lack of device memory; with them they
hold 4333 MiB (2 ranks: 3471 MiB instead of 3831 MiB).

**Deliberate one-line bugs** (a test counts only if a bug makes it fail):

| Bug | Caught by |
|---|---|
| halo exchange between workers off | R1 2x2: 4 of 5 output files differ |
| one exchange of the feedback smoother removed | N3 2x2: 9 of 18 files differ |
| `mu_2` not exchanged before the nest coupling (found by the first MPI run, not planted) | N3 1x5: d01 V differs in the last bit at one point after 2 min |
| Noah's carried RC not handed across the workers | the land-ice domain (D0V) 3x2 with wrfrst files: RS differs (suite case `real_d0v_r8_fp64_cpu_wrst` under `colab_mpi.sh`) |
| Tiedtke's row flag not combined over the workers | D0 and D0V, 6 h, 8x1 and 4x2: U, V, W differ from 1 - 2 h on (1x8, with whole rows per rank: identical, as it must be) |

Thread tiles (the same engine) run the suite's `*_tPxQ` cases; AddressSanitizer runs of P4 2x2 and N3 2x2, 4x2,
1x5 are clean.

**Strong scaling against WRF v4.8.0 real*8 dmpar** (same runtime, same MPICH, WRF built by its GNU configure;
stepping seconds per simulated hour, history off; `N x 1`: N ranks with one thread each, as WRF dmpar):

| Case | Ranks | WRF dmpar | CPPWRF N x 1 | CPPWRF / WRF speed | writer MiB | largest other rank MiB |
|---|---|---|---|---|---|---|
| P4 (466 k cells) | 1 | 168.7 | 164.0 | 1.03x | - | - |
| | 2 | 85.4 | 82.5 | 1.03x | 1649 | 861 |
| | 4 | 45.2 | 44.5 | 1.02x | 1375 | 550 |
| | 8 | 27.2 | 23.5 | 1.16x | 1156 | 354 |
| | 12 | 16.6 | 17.3 | 0.96x | 1056 | 273 |
| | 24 | 10.3 | 11.2 | 0.92x | 1040 | 225 |
| | 48 | 13.8 | 11.2 | 1.24x | 1021 | 155 |
| L (4.25 M cells) | 6 | 87.2 | 142.2 | 0.61x | 6740 | 1953 |
| | 12 | 53.9 | 71.1 | 0.76x | 5945 | 1288 |
| | 24 | 44.9 | 49.4 | 0.91x | 5660 | 784 |
| | 48 | 50.0 | 53.4 | 0.94x | 5404 | 717 |
| N3 (two-way nest) | 4 | 123.9 | 139.6 | 0.89x | 1850 | 990 |
| | 12 | 49.3 | 58.0 | 0.85x | 1365 | 530 |
| | 24 | 35.8 | 41.8 | 0.86x | 1323 | 428 |
| | 48 | 44.6 | 47.4 | 0.94x | 1236 | 380 |

One 48-vCPU runtime (AMD EPYC 9B45), MPICH 4.2.1 over shared memory. One process with 48 OpenMP threads: P4
11.0 s, L 52.6 s, N3 37.6 s. The memory of a rank other than the writer falls with the rank count (L: 1953 MiB
with 6 ranks, 717 MiB with 48); the writer holds the output frame it stages and whole 2-D inputs. With whole
copies in place of box fetches the nest ran at 0.49x of WRF with 48 ranks (89.6 s).

WRF's own results depend on its rank layout ([PERF.md](PERF.md)); CPPWRF's do not, which the comparisons above check.

## 6. Several GPUs: two T4 on one Kaggle node

A Kaggle GPU runtime (2 x NVIDIA Tesla T4, 15 GB each, driver 580.178.04; 4 vCPUs, 31 GB; Ubuntu 24.04, CUDA 13.0,
gcc 13.3, Open MPI 4.1.6 over shared memory) ran the CUDA FP64 build with `CPPWRF_MPI` (`tools/kaggle/kaggle_mpi.sh`,
which runs `tools/kaggle/kg_body.sh` there) on source 9f9bb77. Seven cuda_dp suite checks ran in seven layouts:

| Layout | What runs | GPUs used (nvidia-smi, sampled every 500 ms) |
|---|---|---|
| `plain` | one process, no `mpirun` | GPU 0 only |
| `1` | `mpirun -np 1` | GPU 0 only |
| `1x2`, `2x1` | two MPI ranks, one per GPU (node-local rank r on device r mod 2) | both, one process each |
| `2x2` | four MPI ranks, two per GPU | both, two processes each |
| `t1x2`, `t2x1` | one process, two tiles, one per GPU (`CPPWRF_TILE_DEVICES=0,1`) | both, from one process |

The checks: `real_fdn_r8_fp64_cuda` (grid nudging on a two-way nest), `real_acm1_r8_fp64_cuda` and its 1 h version
(ACM2 over Pleim-Xiu), `real_acmn_r8_fp64_cuda` and its 1 h version (ACM2 on the nest N3), and the restart checks
`restart_t1_fp64_cuda` and `restart_acm7_fp64_cuda` (3 steps straight against a run resumed from the native restart
file after step 1). **Every layout: `SUITE PASS 7 FAIL 0`**, so every wrfout frame of every case equals the WRF
v4.8.0 real*8 reference at tolerance 0 in every variable (49 of 49 case-layout runs). Every output file of a layout
(wrfout, wrfrst, native snapshots and restarts, without logs and files with wall times) was then compared byte for
byte with the `plain` layout's: layout `1` had the same 50 files; the decomposed layouts had the same files except
the native `restart_<step>.nc` of the two restart checks, which as one patch held the halo points (`HALO_<name>`)
and decomposed did not; a second run (`1x2`, `t1x2`) compared those files variable by variable: every variable both
files had was identical. Since then a decomposed run writes the halo points too (gathered from the edge patches,
`DomainRunner::save_restart_file`) and a resumed decomposed run reads them back into the patches that hold them, so
the native restart file no longer depends on the decomposition; the suite cases `real_p4_r8_fp64_cpu_rst_t2x2` and
`ideal_quarter_ss_k2_fp64_cpu_rst_t2x2` (periodic; `wrf_suite.layout_restart`) compare every restart file of a 2 x 2
CPU run with the one-patch run's, every variable and attribute, and `real_p4_r8_fp64_cpu_chain_t2x2` resumes a 2 x 2 run from both restart files. The Kaggle
comparison was rerun after that change (section 6.1).

To repeat (a Kaggle account with the CLI authenticated and phone verification, which enables GPUs with internet):

```bash
tools/kaggle/kaggle_mpi.sh --cases real_acm1_r8_fp64_cuda,real_acmn_r8_fp64_cuda,real_acm1_r8_fp64_cuda_1h,\
real_acmn_r8_fp64_cuda_1h,real_fdn_r8_fp64_cuda,restart_acm7_fp64_cuda,restart_t1_fp64_cuda \
  --layouts plain,1,1x2,2x1,2x2,t1x2,t2x1 --hours 4
```

The script uploads `git archive` of the revision as a private dataset, runs a private kernel on the `NvidiaTeslaT4`
machine (building takes about 20 minutes), fetches the data tars from the public data release and writes, per
layout, the suite's lines, the sha256 of the output files, the files that differ from the first layout's with their
differing NetCDF variables, and the processes and memory seen on each GPU (`OUT/output/kg/summary.txt`, `same.txt`,
`devices_<layout>.txt`, `diff_<layout>.txt`).

Scope of this first run: two GPUs of one node, ranks talking over shared memory; a correctness proof, not a speed
measurement.

### 6.1 v1.7: FP64 and FP32 identity, nests and restarts

The same node type (driver 580.178.04, CUDA 13.0.88, Open MPI 4.1.6 without CUDA support, Ubuntu 24.04, gcc 13.3)
ran source 93d74e75 (v1.7 development line) with both CUDA builds, each with `CPPWRF_MPI` (`kaggle_mpi.sh --builds
dp,id`): the FP64 build on cuda_dp cases against WRF 4.8.0 real*8, the FP32 identity build on cuda_sp_id cases
against WRF 4.8.0 real*4, every case in the seven layouts of the table above.

| Cases | Build | Every layout |
|---|---|---|
| `real_p4_r8_fp64_cuda_1h`, `real_n3_r8_fp64_cuda_1h` (two-way nest), `real_p3n3_r8_fp64_cuda_1h` (P3 on the nest N3), `real_p3n3r_r8_fp64_cuda_1h` (the same restarted from WRF's wrfrst at 30 min), `real_p4_r8_fp64_cuda_chain` and `real_n3_r8_fp64_cuda_chain` (a run resumed from its own wrfrst / native restart files against the straight run and against WRF) | FP64 | PASS at tolerance 0 |
| `real_p4_fp32_cuda_id_1h`, `real_n3_fp32_cuda_id_1h`, `real_p3n3_fp32_cuda_id_1h`, `real_p3n3r_fp32_cuda_id_1h` (restarted at 30 min) | FP32 identity | PASS at tolerance 0 |

The 93 output files of these ten cases (wrfout, wrfrst, native snapshots and restart files) had the same sha256 in
all seven layouts (`plain`, `1`, `1x2`, `2x1`, `2x2`, `t1x2`, `t2x1`), the decomposed restarts included: the native
restart file no longer depends on the decomposition (section 6, above). An eleventh case, NSSL
(`real_p4n18_fp32_cuda_id_1h_rst`), passed in `plain`, `1`, `1x2` and `t1x2` and was refused, as designed, by the
layouts that split x (`2x1`, `2x2`, `t2x1`: "mp_physics = 18 (NSSL) with a domain decomposition in x is not ported",
docs/USER_GUIDE.md).

A domain four times P4's columns, M (239 x 179 x 44 cells, 15 km, P4's physics; WPS 4.6.0 on the GFS analysis of
2026-10-12 and WRF r8 real.exe; `mgpu3_bench_data.tar`), has the suite cases `real_m_r8_fp64_cpu_10m` and
`real_m_r8_fp64_cuda_10m` against WRF r8 (10 min, a frame every 5 min); CPPWRF CPU FP64 is bit-identical to it over
10 steps with history every step as well (220 of 220 variables, 11 frames).

On the two T4 (source 598fbb02, FP64 build) `real_m_r8_fp64_cuda_10m` passed against WRF r8 at tolerance 0 in
`plain`, `1x2`, `2x1` and `t1x2` (3 frames, 219 of 219 variables), its wrfout file byte-identical in all four.

### 6.2 Speed: one T4 against two

Domains a T4 is saturated with: M (1.88 M cells) and L (359 x 269 x 44, 4.25 M cells, 9.1 x P4; the same recipe,
inputs only), with P4 (0.47 M cells) for contrast. 1 h (60 steps of 60 s), history off, P4's physics (WSM6, KF,
YSU, Noah, RRTMG with radt 1 min), source 598fbb02, `tools/kaggle/kaggle_perf.sh --blocks big`. `plain` is one
process on one T4 (CUDA graphs on); `1x2` / `2x1` are two MPI ranks, one per T4 (the halo through pinned host
buffers: the node's Open MPI is not GPU-aware; CUDA graphs are off with several workers; the halo overlap on, the
default). Each configuration ran 3 times (M) or 2 times (L, P4) in alternating order; the table gives the median
seconds per step of the steady steps (`tools/bench/bench_parse.py`, all 60 steps) and the median wall time of the
whole run (start-up, input and the frame at t = 0 included). Peak device memory: `CPPWRF_MEMINFO` (largest rank).

| Case | Build | 1 T4: s / step | 1x2: s / step (speed-up) | 2x1: s / step (speed-up) | wall 1 T4 -> 1x2 | peak MiB 1 T4 / 1x2 |
|---|---|---|---|---|---|---|
| L (4.25 M cells) | FP64 | 2.127 | 1.061 (2.00x) | 1.112 (1.91x) | 143.6 -> 83.6 s | 13331 / 9229 |
| | FP32 identity | 0.799 | 0.401 (1.99x) | 0.425 (1.88x) | 59.1 -> 36.0 s | 8535 / 5565 |
| M (1.88 M cells) | FP64 | 0.926 | 0.480 (1.91x) | 0.505 (1.83x) | 63.1 -> 37.6 s | 7991 / 5389 |
| | FP32 identity | 0.342 | 0.182 (1.87x) | 0.190 (1.80x) | 26.2 -> 17.5 s | 4759 / 3699 |
| P4 (0.47 M cells) | FP64 | 0.245 | 0.138 (1.78x) | 0.139 (1.76x) | 18.1 -> 12.5 s | - |
| | FP32 identity | 0.093 | 0.058 (1.61x) | 0.058 (1.60x) | 8.3 -> 6.9 s | - |

Conditions: Kaggle "GPU T4 x2" (2 x Tesla T4 15 GB, 70 W power limit, PCIe, peer access between them, pinned
host-device copies 12.4 / 13.2 GB/s; 4 vCPUs), driver 580.178.04, CUDA 13.0.88, sm_75, Open MPI 4.1.6 over shared
memory. The T4 clocks itself down under its 70 W limit: the median SM clock of the timed runs was 945 - 1234 MHz
with one GPU and 1095 - 1346 MHz per GPU with two (less work per GPU, less power), which adds to the speed-up; L
reaches 2.0x. The halo statistics of `1x2` (`CPPWRF_HALO_STATS`, L FP64: 3192 exchanges in 60 steps, 29.3 / 29.9 s
per rank, of which 1.5 / 4.6 s transfers and the rest waiting for the other rank and for the stream) show the
exchanges sit mostly behind the kernels. One T4 holds L in both precisions (13.3 GB in FP64). `1x2` (a north and a
south half) is 4 - 6 % faster than `2x1` on these domains. Not measured here: a GPU-aware MPI, more than two GPUs,
GPUs on several nodes, the halo overlap on against off with one rank per GPU (docs/PERF.md, OVL1).

## 7. What has not been proved

Several nodes were not available; every run above is on one machine. Several GPUs have run on one node only (two
T4, section 6), with Open MPI 4.1.6; a CUDA build has run as several MPI ranks on one GPU on an RTX 2060 (section
5, MPICH) and on that node (layout `2x2`, Open MPI).
The design should hold across nodes because (a) a rank's GPU is its own CUDA context and stream as a tile's is
(`CPPWRF_RANK_DEVICES` only changes which device the context is on), (b) the transport
carries bytes and nothing in the numerical path depends on where a rank runs, (c) the result is independent of
message timing: every exchange unpacks fully determined, disjoint boxes only after all its messages have arrived (section 3.4). Not run:
`CPPWRF_RANK_DEVICES` with more than one device (the runs of section 6 used the node-local default), more than two
GPUs, a GPU-aware MPI (`run.gpu_aware_mpi`: device buffers handed to MPI; section 3.4), an MPI run across nodes (a network transport, a file
system shared by the ranks at the start), Open MPI on CPU-only runs (the CPU runs of section 5 used MPICH 4.2), more
than 48 ranks.
