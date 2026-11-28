! SPDX-License-Identifier: GPL-3.0-or-later
! nwp_diagnostics column test, WRF side: WRF v4.8.0's cal_helicity (module_diffusion_em.o) and diagnostic_output_nwp
! (module_diag_nwp.o) of the build in WRF_DIR, one patch with specified boundaries, NT steps (itimestep 1 .. NT) on
! the inputs of generate_inputs.py, in solve_em's order (cal_helicity in first_rk_step_part2, then the diagnostics
! at the end of the step). Output per step: WSPD10MAX, UP_HELI_MAX, W_UP_MAX, W_DN_MAX, W_MEAN, GRPL_MAX, REFD_MAX,
! HAIL_MAXK1, HAIL_MAX2D, UH, W_COLMEAN, NUMCOLPTS, GRPL_COLINT (nx x ny each, float64).
!   driver_nwp_fortran INPUT OUTPUT
program driver_nwp
#ifdef NWP_STUB
  use cfgstub, only: grid_config_rec_type
#else
  use module_configure, only: grid_config_rec_type
#endif
  use module_diag_nwp, only: diagnostic_output_nwp
  use module_diffusion_em, only: cal_helicity
  implicit none
  character(len=256) :: fin, fout
  real(8) :: h(16)
  real(8), allocatable :: d1(:), d2(:,:), d3(:,:,:)
  integer :: nx, ny, nz, nt, mp, hist, it, i, j, k, ims, ime, jms, jme, kms, kme
  real :: dt, rdx, rdy, cf1, cf2, cf3, xtime
  real, allocatable :: znw(:), dn(:), fnm(:), fnp(:), dnw(:)
  real, allocatable :: ht(:,:), msfux(:,:), msfuy(:,:), msfvx(:,:), msfvy(:,:)
  real, allocatable :: phb(:,:,:), zx(:,:,:), zy(:,:,:), rdz(:,:,:), rdzw(:,:,:)
  real, allocatable :: u(:,:,:), v(:,:,:), w(:,:,:), ph(:,:,:), p8w(:,:,:), rho(:,:,:), qg(:,:,:), refl(:,:,:), &
                       temp(:,:,:)
  real, allocatable :: u10(:,:), v10(:,:)
  real, allocatable :: wspd10max(:,:), up_heli_max(:,:), w_up_max(:,:), w_dn_max(:,:), w_mean(:,:), grpl_max(:,:), &
                       refd_max(:,:), hail_maxk1(:,:), hail_max2d(:,:), uh(:,:), w_colmean(:,:), numcolpts(:,:), &
                       grpl_colint(:,:)
  integer :: i_start(1), i_end(1), j_start(1), j_end(1)
  type(grid_config_rec_type) :: cf
  call get_command_argument(1, fin)
  call get_command_argument(2, fout)
  open(10, file=fin, access='stream', form='unformatted', status='old')
  read(10) h
  nx = nint(h(1)); ny = nint(h(2)); nz = nint(h(3)); nt = nint(h(4)); mp = nint(h(5)); hist = nint(h(6))
  dt = h(7); rdx = h(8); rdy = h(9); cf1 = h(10); cf2 = h(11); cf3 = h(12)
  ims = 1 - 4; ime = nx + 1 + 4; jms = 1 - 4; jme = ny + 1 + 4; kms = 1; kme = nz + 1
  allocate(znw(kms:kme), dn(kms:kme), fnm(kms:kme), fnp(kms:kme), dnw(kms:kme))
  znw = 0; dn = 0; fnm = 0; fnp = 0; dnw = 0
  allocate(d1(nz + 1)); read(10) d1; znw(1:nz+1) = d1
  read(10) d1; dn(1:nz+1) = d1
  read(10) d1; fnm(1:nz+1) = d1
  read(10) d1; fnp(1:nz+1) = d1
  deallocate(d1); allocate(d1(nz)); read(10) d1; dnw(1:nz) = d1
  allocate(ht(ims:ime,jms:jme), msfux(ims:ime,jms:jme), msfuy(ims:ime,jms:jme), msfvx(ims:ime,jms:jme), &
           msfvy(ims:ime,jms:jme))
  ht = 0; msfux = 1; msfuy = 1; msfvx = 1; msfvy = 1
  call r2(ht, nx, ny); call r2(msfux, nx + 1, ny); call r2(msfvy, nx, ny + 1)
  allocate(phb(ims:ime,kms:kme,jms:jme), zx(ims:ime,kms:kme,jms:jme), zy(ims:ime,kms:kme,jms:jme), &
           rdz(ims:ime,kms:kme,jms:jme), rdzw(ims:ime,kms:kme,jms:jme))
  phb = 0; zx = 0; zy = 0; rdz = 0; rdzw = 0
  call r3(phb, nx, ny, nz + 1); call r3(zx, nx + 1, ny, nz + 1); call r3(zy, nx, ny + 1, nz + 1)
  call r3(rdzw, nx, ny, nz)
  allocate(u(ims:ime,kms:kme,jms:jme), v(ims:ime,kms:kme,jms:jme), w(ims:ime,kms:kme,jms:jme), &
           ph(ims:ime,kms:kme,jms:jme), p8w(ims:ime,kms:kme,jms:jme), rho(ims:ime,kms:kme,jms:jme), &
           qg(ims:ime,kms:kme,jms:jme), refl(ims:ime,kms:kme,jms:jme), temp(ims:ime,kms:kme,jms:jme))
  u = 0; v = 0; w = 0; ph = 0; p8w = 0; rho = 0; qg = 0; refl = 0; temp = 0
  allocate(u10(ims:ime,jms:jme), v10(ims:ime,jms:jme))
  allocate(wspd10max(ims:ime,jms:jme), up_heli_max(ims:ime,jms:jme), w_up_max(ims:ime,jms:jme), &
           w_dn_max(ims:ime,jms:jme), w_mean(ims:ime,jms:jme), grpl_max(ims:ime,jms:jme), refd_max(ims:ime,jms:jme), &
           hail_maxk1(ims:ime,jms:jme), hail_max2d(ims:ime,jms:jme), uh(ims:ime,jms:jme), w_colmean(ims:ime,jms:jme), &
           numcolpts(ims:ime,jms:jme), grpl_colint(ims:ime,jms:jme))
  u10 = 0; v10 = 0; wspd10max = 0; up_heli_max = 0; w_up_max = 0; w_dn_max = 0; w_mean = 0; grpl_max = 0
  refd_max = 0; hail_maxk1 = 0; hail_max2d = 0; uh = 0; w_colmean = 0; numcolpts = 0; grpl_colint = 0
  cf%specified = .true.; cf%nested = .false.; cf%periodic_x = .false.; cf%periodic_y = .false.
  cf%open_xs = .false.; cf%open_xe = .false.; cf%open_ys = .false.; cf%open_ye = .false.
  cf%nssl_2moment_on = 1; cf%nssl_hail_on = 1
  i_start = 1; i_end = nx; j_start = 1; j_end = ny  ! the tile without the staggered end (min(i_end, ide-1))
  open(11, file=fout, access='stream', form='unformatted', status='replace')
  do it = 1, nt
    call r3(u, nx + 1, ny, nz); call r3(v, nx, ny + 1, nz); call r3(w, nx, ny, nz + 1); call r3(ph, nx, ny, nz + 1)
    call r3(p8w, nx, ny, nz + 1); call r3(rho, nx, ny, nz); call r3(qg, nx, ny, nz); call r3(refl, nx, ny, 1)
    call r2(u10, nx, ny); call r2(v10, nx, ny)
    ! first_rk_step_part2: the tile its..ite = 1..ide (set_tiles with the staggered patch), k_start..k_end = 1..kde
    call cal_helicity(cf, u, v, w, uh, up_heli_max, ph, phb, msfux, msfuy, msfvx, msfvy, ht, rdx, rdy, dn, dnw, rdz, &
                      rdzw, fnm, fnp, cf1, cf2, cf3, zx, zy, 1, nx + 1, 1, ny + 1, 1, nz + 1, ims, ime, jms, jme, &
                      kms, kme, 1, nx + 1, 1, ny + 1, 1, nz + 1)
    xtime = (it - 1) * dt / 60.
    call diagnostic_output_nwp(config_flags=cf, ids=1, ide=nx + 1, jds=1, jde=ny + 1, kds=1, kde=nz + 1, &
         ims=ims, ime=ime, jms=jms, jme=jme, kms=kms, kme=kme, ips=1, ipe=nx + 1, jps=1, jpe=ny + 1, kps=1, &
         kpe=nz + 1, i_start=i_start, i_end=i_end, j_start=j_start, j_end=j_end, kts=1, kte=nz, num_tiles=1, &
         u=u, v=v, temp=temp, p8w=p8w, dt=dt, xtime=xtime, sbw=5, mphysics_opt=mp, gsfcgce_hail=0, &
         gsfcgce_2ice=0, mpuse_hail=0, nssl_cnoh=4.e5, nssl_cnohl=4.e4, nssl_rho_qh=500., nssl_rho_qhl=900., &
         nssl_alphah=0., nssl_alphahl=0., curr_secs2=xtime * 60., nwp_diagnostics=1, diagflag=.true., &
         history_interval=hist, itimestep=it, u10=u10, v10=v10, w=w, wspd10max=wspd10max, up_heli_max=up_heli_max, &
         w_up_max=w_up_max, w_dn_max=w_dn_max, znw=znw, w_colmean=w_colmean, numcolpts=numcolpts, w_mean=w_mean, &
         grpl_max=grpl_max, grpl_colint=grpl_colint, refd_max=refd_max, refl_10cm=refl, hail_maxk1=hail_maxk1, &
         hail_max2d=hail_max2d, qg_curr=qg, rho=rho, ph=ph, phb=phb, g=9.81, max_time_step=0, adaptive_ts=.false.)
    call w2(wspd10max); call w2(up_heli_max); call w2(w_up_max); call w2(w_dn_max); call w2(w_mean)
    call w2(grpl_max); call w2(refd_max); call w2(hail_maxk1); call w2(hail_max2d); call w2(uh); call w2(w_colmean)
    call w2(numcolpts); call w2(grpl_colint)
  end do
  close(10); close(11)
contains
  subroutine r2(a, n1, n2)  ! (i, j) of the file into a(1:n1, 1:n2)
    real, intent(inout) :: a(ims:, jms:)
    integer, intent(in) :: n1, n2
    real(8) :: b(n1, n2)
    read(10) b
    a(1:n1, 1:n2) = b
  end subroutine
  subroutine r3(a, n1, n2, n3)  ! (i, j, k) of the file into a(i, k, j)
    real, intent(inout) :: a(ims:, kms:, jms:)
    integer, intent(in) :: n1, n2, n3
    real(8) :: b(n1, n2, n3)
    integer :: kk
    read(10) b
    do kk = 1, n3
      a(1:n1, kk, 1:n2) = b(:, :, kk)
    end do
  end subroutine
  subroutine w2(a)
    real, intent(in) :: a(ims:, jms:)
    write(11) real(a(1:nx, 1:ny), 8)
  end subroutine
end program
