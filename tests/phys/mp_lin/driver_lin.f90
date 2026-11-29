! SPDX-License-Identifier: GPL-3.0-or-later
! The WRF side of the Lin column test: lin_et_al of the build's module_mp_lin.o (-r8: real*8; real*4 build: REAL) on
! an ni x nj slab, nsteps calls in a row, with the microphysics_driver's arguments (module_model_constants, F_QG, no
! QNDROP, no chemistry outputs, do_radar_ref = 0). The input is real*8 (generate_inputs.py); the output is the build's
! REAL: ggamma at the arguments clphy1d uses, then per step the state and the precipitation (compare.py's layout).
program driver_lin
  use module_mp_lin, only: lin_et_al, ggamma
  use module_model_constants, only: g, cp, r_d, r_v, xls, xlv, xlf, rhowater, rhosnow, ep_2, svp1, svp2, svp3, svpt0
  implicit none
  character(len=256) :: infile, outfile
  integer :: hdr(5), ni, nj, nz, nsteps, s
  real*8 :: dt8
  real :: dt
  real*8, allocatable :: b3(:,:,:), b2(:,:)
  real, allocatable, dimension(:,:,:) :: th, qv, qc, qr, qi, qs, qg, rho, pii, p, z, dz8w, refl
  real, allocatable, dimension(:,:) :: ht, rainnc, rainncv, snownc, snowncv, graupelnc, graupelncv, sr
  real :: gam(10)
  call get_command_argument(1, infile)
  call get_command_argument(2, outfile)
  open(10, file=trim(infile), status='old', access='stream', form='unformatted')
  read(10) hdr, dt8
  ni = hdr(1); nj = hdr(2); nz = hdr(3); nsteps = hdr(4)
  allocate(b3(ni,nz,nj), b2(ni,nj))
  allocate(th(ni,nz,nj), qv(ni,nz,nj), qc(ni,nz,nj), qr(ni,nz,nj), qi(ni,nz,nj), qs(ni,nz,nj), qg(ni,nz,nj), &
           rho(ni,nz,nj), pii(ni,nz,nj), p(ni,nz,nj), z(ni,nz,nj), dz8w(ni,nz,nj), refl(ni,nz,nj), ht(ni,nj), &
           rainnc(ni,nj), rainncv(ni,nj), snownc(ni,nj), snowncv(ni,nj), graupelnc(ni,nj), graupelncv(ni,nj), &
           sr(ni,nj))
  dt = real(dt8)
  read(10) b3; th = real(b3)
  read(10) b3; qv = real(b3)
  read(10) b3; qc = real(b3)
  read(10) b3; qr = real(b3)
  read(10) b3; qi = real(b3)
  read(10) b3; qs = real(b3)
  read(10) b3; qg = real(b3)
  read(10) b3; rho = real(b3)
  read(10) b3; pii = real(b3)
  read(10) b3; p = real(b3)
  read(10) b3; z = real(b3)
  read(10) b3; dz8w = real(b3)
  read(10) b2; ht = real(b2)
  read(10) b2; rainnc = real(b2)
  read(10) b2; snownc = real(b2)
  read(10) b2; graupelnc = real(b2)
  close(10)
  rainncv = 0.; snowncv = 0.; graupelncv = 0.; sr = 0.; refl = 0.
  gam = (/ ggamma(0.8+4.), ggamma(0.25+4.), ggamma(4.5), ggamma(0.8+3.), ggamma(0.25+3.), ggamma(0.8+6), &
           ggamma(3.5), ggamma(2.75), ggamma((0.8+5.)/2.), ggamma((0.25+5.)/2.) /)
  open(20, file=trim(outfile), status='replace', access='stream', form='unformatted')
  write(20) gam
  do s = 1, nsteps
    call lin_et_al(TH=th, QV=qv, QL=qc, QR=qr, QI=qi, QS=qs, RHO=rho, PII=pii, P=p, DT_IN=dt, Z=z, HT=ht, &
                   DZ8W=dz8w, GRAV=g, CP=cp, RAIR=r_d, RVAPOR=r_v, XLS=xls, XLV=xlv, XLF=xlf, RHOWATER=rhowater, &
                   RHOSNOW=rhosnow, EP2=ep_2, SVP1=svp1, SVP2=svp2, SVP3=svp3, SVPT0=svpt0, RAINNC=rainnc, &
                   RAINNCV=rainncv, SNOWNC=snownc, SNOWNCV=snowncv, GRAUPELNC=graupelnc, GRAUPELNCV=graupelncv, &
                   SR=sr, REFL_10CM=refl, diagflag=.false., do_radar_ref=0, &
                   IDS=1, IDE=ni+1, JDS=1, JDE=nj+1, KDS=1, KDE=nz+1, IMS=1, IME=ni, JMS=1, JME=nj, KMS=1, KME=nz, &
                   ITS=1, ITE=ni, JTS=1, JTE=nj, KTS=1, KTE=nz, F_QG=.true., F_QNDROP=.false., QG=qg)
    write(20) th, qv, qc, qr, qi, qs, qg, rainnc, rainncv, snownc, snowncv, graupelnc, graupelncv, sr
  end do
  close(20)
end program driver_lin
