! SPDX-License-Identifier: GPL-3.0-or-later
! The WRF side of the Goddard 4-ice column test: gsfcgce_4ice_nuwrf of the build's module_mp_gsfcgce_4ice_nuwrf.o
! (-r8) on the slab of generate_inputs.py (memory i 1..ni+2, tile 2..ni+1), nsteps calls in a row (itimestep it0,
! it0+1, ...; the forcing dth, dqv added before each), with the arguments microphysics_driver passes; then
! microphysics_driver's PHYS_TOT and ACPHYS_TOT. Output per step: th qv qc qr qi qs qg qh, re_cloud re_rain re_ice
! re_snow re_graupel re_hail, acphysc acphyse acphysd acphyss acphysm acphysf phys_tot acphys_tot refl_10cm;
! rainnc rainncv snownc snowncv graupelnc graupelncv hailnc hailncv sr.
program driver_god
  use module_mp_gsfcgce_4ice_nuwrf, only: gsfcgce_4ice_nuwrf
  implicit none
  character(len=256) :: infile, outfile
  integer :: hdr(6), ni, nj, nz, nsteps, it0, radar, s, nim, nz1, n
  real*8 :: hd(2)
  real :: dt, dx
  logical :: diag
  real*8, allocatable :: b3(:,:,:), b2(:,:)
  real, allocatable, dimension(:,:,:) :: th, qv, qc, qr, qi, qs, qg, qh, rho, pii, p, z, dz8w, w, dth, dqv, &
       physc, physe, physd, physs, physm, physf, acphysc, acphyse, acphysd, acphyss, acphysm, acphysf, &
       phys_tot, acphys_tot, re_cloud, re_rain, re_ice, re_snow, re_graupel, re_hail, refl, &
       preci3d, precs3d, precg3d, prech3d, precr3d
  real, allocatable, dimension(:,:) :: ht, xland, rainnc, rainncv, snownc, snowncv, graupelnc, graupelncv, &
       hailnc, hailncv, sr
  call get_command_argument(1, infile)
  call get_command_argument(2, outfile)
  open(10, file=trim(infile), status='old', access='stream', form='unformatted', convert='little_endian')
  read(10) hdr, hd
  ni = hdr(1); nj = hdr(2); nz = hdr(3); nsteps = hdr(4); it0 = hdr(5); radar = hdr(6)
  dt = real(hd(1)); dx = real(hd(2))
  nim = ni + 2; nz1 = nz + 1
  allocate(b3(nim,nz1,nj), b2(nim,nj))
  allocate(th(nim,nz1,nj), qv(nim,nz1,nj), qc(nim,nz1,nj), qr(nim,nz1,nj), qi(nim,nz1,nj), qs(nim,nz1,nj), &
           qg(nim,nz1,nj), qh(nim,nz1,nj), rho(nim,nz1,nj), pii(nim,nz1,nj), p(nim,nz1,nj), z(nim,nz1,nj), &
           dz8w(nim,nz1,nj), w(nim,nz1,nj), dth(nim,nz1,nj), dqv(nim,nz1,nj))
  allocate(physc(nim,nz1,nj), physe(nim,nz1,nj), physd(nim,nz1,nj), physs(nim,nz1,nj), physm(nim,nz1,nj), &
           physf(nim,nz1,nj), acphysc(nim,nz1,nj), acphyse(nim,nz1,nj), acphysd(nim,nz1,nj), &
           acphyss(nim,nz1,nj), acphysm(nim,nz1,nj), acphysf(nim,nz1,nj), phys_tot(nim,nz1,nj), &
           acphys_tot(nim,nz1,nj), re_cloud(nim,nz1,nj), re_rain(nim,nz1,nj), re_ice(nim,nz1,nj), &
           re_snow(nim,nz1,nj), re_graupel(nim,nz1,nj), re_hail(nim,nz1,nj), refl(nim,nz1,nj), &
           preci3d(nim,nz1,nj), precs3d(nim,nz1,nj), precg3d(nim,nz1,nj), prech3d(nim,nz1,nj), precr3d(nim,nz1,nj))
  allocate(ht(nim,nj), xland(nim,nj), rainnc(nim,nj), rainncv(nim,nj), snownc(nim,nj), snowncv(nim,nj), &
           graupelnc(nim,nj), graupelncv(nim,nj), hailnc(nim,nj), hailncv(nim,nj), sr(nim,nj))
  read(10) b3; th = real(b3)
  read(10) b3; qv = real(b3)
  read(10) b3; qc = real(b3)
  read(10) b3; qr = real(b3)
  read(10) b3; qi = real(b3)
  read(10) b3; qs = real(b3)
  read(10) b3; qg = real(b3)
  read(10) b3; qh = real(b3)
  read(10) b3; rho = real(b3)
  read(10) b3; pii = real(b3)
  read(10) b3; p = real(b3)
  read(10) b3; z = real(b3)
  read(10) b3; dz8w = real(b3)
  read(10) b3; w = real(b3)
  read(10) b3; dth = real(b3)
  read(10) b3; dqv = real(b3)
  read(10) b3; acphysc = real(b3)
  read(10) b3; acphyse = real(b3)
  read(10) b3; acphysd = real(b3)
  read(10) b3; acphyss = real(b3)
  read(10) b3; acphysm = real(b3)
  read(10) b3; acphysf = real(b3)
  read(10) b2; ht = real(b2)
  read(10) b2; xland = real(b2)
  read(10) b2; rainnc = real(b2)
  read(10) b2; snownc = real(b2)
  read(10) b2; graupelnc = real(b2)
  read(10) b2; hailnc = real(b2)
  close(10)
  physc = 0.; physe = 0.; physd = 0.; physs = 0.; physm = 0.; physf = 0.; phys_tot = 0.; acphys_tot = 0.
  re_cloud = 0.; re_rain = 0.; re_ice = 0.; re_snow = 0.; re_graupel = 0.; re_hail = 0.; refl = -99.
  rainncv = 0.; snowncv = 0.; graupelncv = 0.; hailncv = 0.; sr = 0.
  diag = radar == 1
  open(11, file=trim(outfile), access='stream', form='unformatted', status='replace', convert='little_endian')
  do s = 1, nsteps
    th = th + dth
    qv = qv + dqv
    call gsfcgce_4ice_nuwrf(th, qv, qc, qr, qi, qs, qh, rho, pii, p, dt, z, ht, dz8w, 9.81, w, 1000., 100., &
         it0 + s - 1, xland, dx, &
         1, nim + 1, 1, nj + 1, 1, nz1, 1, nim, 1, nj, 1, nz1, 2, ni + 1, 1, nj, 1, nz, &
         rainnc, rainncv, snownc, snowncv, sr, graupelnc, graupelncv, refl, diag, radar, hailnc, hailncv, &
         .true., qg, physc, physe, physd, physs, physm, physf, acphysc, acphyse, acphysd, acphyss, acphysm, acphysf, &
         re_cloud, re_rain, re_ice, re_snow, re_graupel, re_hail, preci3d, precs3d, precg3d, prech3d, precr3d)
    ! microphysics_driver
    phys_tot(2:ni+1,1:nz,:) = physc(2:ni+1,1:nz,:) + physe(2:ni+1,1:nz,:) + physd(2:ni+1,1:nz,:) + &
         physs(2:ni+1,1:nz,:) + physm(2:ni+1,1:nz,:) + physf(2:ni+1,1:nz,:)
    acphys_tot(2:ni+1,1:nz,:) = acphysc(2:ni+1,1:nz,:) + acphyse(2:ni+1,1:nz,:) + acphysd(2:ni+1,1:nz,:) + &
         acphyss(2:ni+1,1:nz,:) + acphysm(2:ni+1,1:nz,:) + acphysf(2:ni+1,1:nz,:)
    write(11) real(th, 8), real(qv, 8), real(qc, 8), real(qr, 8), real(qi, 8), real(qs, 8), real(qg, 8), &
              real(qh, 8), real(re_cloud, 8), real(re_rain, 8), real(re_ice, 8), real(re_snow, 8), &
              real(re_graupel, 8), real(re_hail, 8), real(acphysc, 8), real(acphyse, 8), real(acphysd, 8), &
              real(acphyss, 8), real(acphysm, 8), real(acphysf, 8), real(phys_tot, 8), real(acphys_tot, 8), &
              real(refl, 8)
    write(11) real(rainnc, 8), real(rainncv, 8), real(snownc, 8), real(snowncv, 8), real(graupelnc, 8), &
              real(graupelncv, 8), real(hailnc, 8), real(hailncv, 8), real(sr, 8)
  end do
  close(11)
end program driver_god
