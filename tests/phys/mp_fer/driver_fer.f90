! SPDX-License-Identifier: GPL-3.0-or-later
! The WRF side of the Ferrier-Aligo column test: fer_hires_init and FER_HIRES of the build's module_mp_fer_hires.o
! (-r8) on the slab of generate_inputs.py, nsteps calls in a row (the forcing dth, dqv added before each), with the
! arguments microphysics_driver passes (LOWLYR from fer_hires_init, GID). ETAMPNEW_DATA.expanded_rain (the _DBL
! file) in the working directory. Output per step: th, qv, qc, qr, qi, qt, f_ice, f_rain, f_rimef, rainnc, rainncv, sr.
program driver_fer
  use module_mp_fer_hires, only: fer_hires, fer_hires_init
  implicit none
  character(len=256) :: infile, outfile
  integer :: hdr(5), ni, nj, nz, nsteps, gid, s
  real*8 :: dt8
  real :: dt
  real*8, allocatable :: b3(:,:,:), b2(:,:)
  real, allocatable, dimension(:,:,:) :: th, qv, qc, qr, qi, qt, f_ice, f_rain, f_rimef, dz8w, rho, p, pii, dth, dqv
  real, allocatable, dimension(:,:) :: rainnc, rainncv, sr
  integer, allocatable :: lowlyr(:,:)
  call get_command_argument(1, infile)
  call get_command_argument(2, outfile)
  open(10, file=trim(infile), status='old', access='stream', form='unformatted', convert='little_endian')
  read(10) hdr, dt8
  ni = hdr(1); nj = hdr(2); nz = hdr(3); nsteps = hdr(4); gid = hdr(5); dt = real(dt8)
  allocate(b3(ni,nz,nj), b2(ni,nj), lowlyr(ni,nj))
  allocate(th(ni,nz,nj), qv(ni,nz,nj), qc(ni,nz,nj), qr(ni,nz,nj), qi(ni,nz,nj), qt(ni,nz,nj), f_ice(ni,nz,nj), &
           f_rain(ni,nz,nj), f_rimef(ni,nz,nj), dz8w(ni,nz,nj), rho(ni,nz,nj), p(ni,nz,nj), pii(ni,nz,nj), &
           dth(ni,nz,nj), dqv(ni,nz,nj), rainnc(ni,nj), rainncv(ni,nj), sr(ni,nj))
  read(10) b3; th = real(b3)
  read(10) b3; qv = real(b3)
  read(10) b3; qc = real(b3)
  read(10) b3; qr = real(b3)
  read(10) b3; qi = real(b3)
  read(10) b3; f_ice = real(b3)
  read(10) b3; f_rain = real(b3)
  read(10) b3; f_rimef = real(b3)
  read(10) b3; dz8w = real(b3)
  read(10) b3; rho = real(b3)
  read(10) b3; p = real(b3)
  read(10) b3; pii = real(b3)
  read(10) b3; dth = real(b3)
  read(10) b3; dqv = real(b3)
  read(10) b2; rainnc = real(b2)
  read(10) b2; rainncv = real(b2)
  close(10)
  qt = 0.
  ! restart = .true.: the slab's F_ICE_PHY, F_RAIN_PHY, F_RIMEF_PHY are kept
  call fer_hires_init(0., dt, 3000., 3000., lowlyr, .true., .true., &
                      1, ni + 1, 1, nj + 1, 1, nz + 1, 1, ni, 1, nj, 1, nz, 1, ni, 1, nj, 1, nz, &
                      f_ice, f_rain, f_rimef)
  open(11, file=trim(outfile), access='stream', form='unformatted', status='replace', convert='little_endian')
  do s = 1, nsteps
    th = th + dth
    qv = qv + dqv
    call fer_hires(s, dt, 3000., 3000., gid, rainnc, rainncv, dz8w, rho, p, pii, th, qv, qt, lowlyr, sr, &
                   f_ice, f_rain, f_rimef, qc, qr, qi, &
                   1, ni + 1, 1, nj + 1, 1, nz + 1, 1, ni, 1, nj, 1, nz, 1, ni, 1, nj, 1, nz)
    write(11) real(th, 8), real(qv, 8), real(qc, 8), real(qr, 8), real(qi, 8), real(qt, 8), real(f_ice, 8), &
              real(f_rain, 8), real(f_rimef, 8), real(rainnc, 8), real(rainncv, 8), real(sr, 8)
  end do
  close(11)
end program driver_fer
