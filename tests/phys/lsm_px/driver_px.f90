! SPDX-License-Identifier: GPL-3.0-or-later
! The WRF side of the Pleim-Xiu LSM column test: pxlsm of the build's module_sf_pxlsm.o (-r8) on an ni x nj slab,
! nsteps calls in a row (ITIMESTEP it0, it0 + 1, ...), with the surface driver's arguments for pxlsm_soil_nudge = 0
! (the nudging inputs 0, ANAL_INTERVAL 0). Input and output layout: generate_inputs.py / compare.py.
program driver_px
  use module_sf_pxlsm, only: pxlsm
  implicit none
  character(len=256) :: infile, outfile
  integer :: hdr(8), ni, nj, nlcat, nscat, nsteps, it0, smois_init, modis_veg, s, it
  real*8 :: hdr8(4)
  real :: dt, dtbl, curr_secs
  real :: zs(2), dzs(2)
  real*8, allocatable :: b2(:,:), b3a(:,:,:), b3s(:,:,:), b3l(:,:,:), b3c(:,:,:)
  real, allocatable, dimension(:,:,:) :: u3d, v3d, dz8w, qv3d, t3d, th3d, rho, smois, tslb, landusef, soilctop, soilcbot
  real, allocatable, dimension(:,:) :: psfc, gsw, glw, rainbl, emiss, xland, xice, albbck, albedo, snoalb, mavail, &
      ta2, qa2, qsfc, psih, vegfra, vegf_px, ra, rs, lai, imperv, canfra, hfx, qfx, lh, tsk, sst, znt, canwat, &
      grdflx, shdmin, shdmax, snowc, pblh, rmol, ust, capg, snow, snowh, snowncv, t2_ndg_old, t2_ndg_new, &
      q2_ndg_old, q2_ndg_new, sn_ndg_old, sn_ndg_new, t2obs, q2obs, lai_px, wwlt_px, wfc_px, wsat_px, clay_px, &
      csand_px, fmsand_px
  integer, allocatable :: isltyp(:,:)
  call get_command_argument(1, infile)
  call get_command_argument(2, outfile)
  open(10, file=trim(infile), status='old', access='stream', form='unformatted')
  read(10) hdr, hdr8
  ni = hdr(1); nj = hdr(2); nlcat = hdr(3); nscat = hdr(4); nsteps = hdr(5); it0 = hdr(6)
  smois_init = hdr(7); modis_veg = hdr(8)
  dt = real(hdr8(1)); dtbl = real(hdr8(2)); dzs(1) = real(hdr8(3)); dzs(2) = real(hdr8(4))
  zs(1) = 0.005; zs(2) = 0.505
  allocate(b2(ni,nj), b3a(ni,2,nj), b3s(ni,2,nj), b3l(ni,nlcat,nj), b3c(ni,nscat,nj))
  allocate(u3d(ni,2,nj), v3d(ni,2,nj), dz8w(ni,2,nj), qv3d(ni,2,nj), t3d(ni,2,nj), th3d(ni,2,nj), rho(ni,2,nj), &
           smois(ni,2,nj), tslb(ni,2,nj), landusef(ni,nlcat,nj), soilctop(ni,nscat,nj), soilcbot(ni,nscat,nj))
  allocate(psfc(ni,nj), gsw(ni,nj), glw(ni,nj), rainbl(ni,nj), emiss(ni,nj), xland(ni,nj), xice(ni,nj), &
           albbck(ni,nj), albedo(ni,nj), snoalb(ni,nj), mavail(ni,nj), ta2(ni,nj), qa2(ni,nj), qsfc(ni,nj), &
           psih(ni,nj), vegfra(ni,nj), vegf_px(ni,nj), ra(ni,nj), rs(ni,nj), lai(ni,nj), imperv(ni,nj), &
           canfra(ni,nj), hfx(ni,nj), qfx(ni,nj), lh(ni,nj), tsk(ni,nj), sst(ni,nj), znt(ni,nj), canwat(ni,nj), &
           grdflx(ni,nj), shdmin(ni,nj), shdmax(ni,nj), snowc(ni,nj), pblh(ni,nj), rmol(ni,nj), ust(ni,nj), &
           capg(ni,nj), snow(ni,nj), snowh(ni,nj), snowncv(ni,nj), t2_ndg_old(ni,nj), t2_ndg_new(ni,nj), &
           q2_ndg_old(ni,nj), q2_ndg_new(ni,nj), sn_ndg_old(ni,nj), sn_ndg_new(ni,nj), t2obs(ni,nj), q2obs(ni,nj), &
           lai_px(ni,nj), wwlt_px(ni,nj), wfc_px(ni,nj), wsat_px(ni,nj), clay_px(ni,nj), csand_px(ni,nj), &
           fmsand_px(ni,nj), isltyp(ni,nj))
  ! the 3-D inputs (levels 1, 2), the soil, the categories
  read(10) b3a; dz8w = real(b3a)
  read(10) b3a; qv3d = real(b3a)
  read(10) b3a; t3d = real(b3a)
  read(10) b3a; th3d = real(b3a)
  read(10) b3a; rho = real(b3a)
  read(10) b3s; smois = real(b3s)
  read(10) b3s; tslb = real(b3s)
  read(10) b3l; landusef = real(b3l)
  read(10) b3c; soilcbot = real(b3c)
  ! the 2-D fields (generate_inputs.py's F2 order)
  read(10) b2; psfc = real(b2)
  read(10) b2; gsw = real(b2)
  read(10) b2; glw = real(b2)
  read(10) b2; rainbl = real(b2)
  read(10) b2; emiss = real(b2)
  read(10) b2; xland = real(b2)
  read(10) b2; xice = real(b2)
  read(10) b2; albedo = real(b2)
  read(10) b2; snoalb = real(b2)
  read(10) b2; mavail = real(b2)
  read(10) b2; ta2 = real(b2)
  read(10) b2; qa2 = real(b2)
  read(10) b2; qsfc = real(b2)
  read(10) b2; psih = real(b2)
  read(10) b2; vegfra = real(b2)
  read(10) b2; vegf_px = real(b2)
  read(10) b2; ra = real(b2)
  read(10) b2; rs = real(b2)
  read(10) b2; lai = real(b2)
  read(10) b2; imperv = real(b2)
  read(10) b2; canfra = real(b2)
  read(10) b2; hfx = real(b2)
  read(10) b2; qfx = real(b2)
  read(10) b2; lh = real(b2)
  read(10) b2; tsk = real(b2)
  read(10) b2; sst = real(b2)
  read(10) b2; znt = real(b2)
  read(10) b2; canwat = real(b2)
  read(10) b2; grdflx = real(b2)
  read(10) b2; shdmin = real(b2)
  read(10) b2; shdmax = real(b2)
  read(10) b2; snowc = real(b2)
  read(10) b2; pblh = real(b2)
  read(10) b2; rmol = real(b2)
  read(10) b2; ust = real(b2)
  read(10) b2; capg = real(b2)
  read(10) b2; snow = real(b2)
  read(10) b2; snowh = real(b2)
  read(10) b2; isltyp = nint(b2)
  close(10)
  u3d = 0.; v3d = 0.; soilctop = soilcbot; albbck = albedo; snowncv = 0.
  t2_ndg_old = 0.; t2_ndg_new = 0.; q2_ndg_old = 0.; q2_ndg_new = 0.; sn_ndg_old = 0.; sn_ndg_new = 0.
  t2obs = 0.; q2obs = 0.; lai_px = 0.; wwlt_px = 0.; wfc_px = 0.; wsat_px = 0.; clay_px = 0.; csand_px = 0.
  fmsand_px = 0.
  open(20, file=trim(outfile), status='replace', access='stream', form='unformatted')
  do s = 1, nsteps
    it = it0 + s - 1
    curr_secs = real(it) * dt
    call pxlsm(U3D=u3d, V3D=v3d, DZ8W=dz8w, QV3D=qv3d, T3D=t3d, TH3D=th3d, RHO=rho, PSFC=psfc, GSW=gsw, GLW=glw, &
               RAINBL=rainbl, EMISS=emiss, ITIMESTEP=it, CURR_SECS=curr_secs, NSOIL=2, DT=dt, ANAL_INTERVAL=0, &
               XLAND=xland, XICE=xice, ALBBCK=albbck, ALBEDO=albedo, SNOALB=snoalb, SMOIS=smois, TSLB=tslb, &
               MAVAIL=mavail, TA2=ta2, QA2=qa2, QSFC=qsfc, ZS=zs, DZS=dzs, PSIH=psih, LANDUSEF=landusef, &
               SOILCTOP=soilctop, SOILCBOT=soilcbot, VEGFRA=vegfra, VEGF_PX=vegf_px, ISLTYP=isltyp, RA=ra, RS=rs, &
               LAI=lai, IMPERV=imperv, CANFRA=canfra, NLCAT=nlcat, NSCAT=nscat, HFX=hfx, QFX=qfx, LH=lh, TSK=tsk, &
               SST=sst, ZNT=znt, CANWAT=canwat, GRDFLX=grdflx, SHDMIN=shdmin, SHDMAX=shdmax, SNOWC=snowc, &
               PBLH=pblh, RMOL=rmol, UST=ust, CAPG=capg, DTBL=dtbl, T2_NDG_OLD=t2_ndg_old, T2_NDG_NEW=t2_ndg_new, &
               Q2_NDG_OLD=q2_ndg_old, Q2_NDG_NEW=q2_ndg_new, SN_NDG_OLD=sn_ndg_old, SN_NDG_NEW=sn_ndg_new, &
               SNOW=snow, SNOWH=snowh, SNOWNCV=snowncv, T2OBS=t2obs, Q2OBS=q2obs, PXLSM_SMOIS_INIT=smois_init, &
               PXLSM_SOIL_NUDGE=0, pxlsm_modis_veg=modis_veg, LAI_PX=lai_px, WWLT_PX=wwlt_px, WFC_PX=wfc_px, &
               WSAT_PX=wsat_px, CLAY_PX=clay_px, CSAND_PX=csand_px, FMSAND_PX=fmsand_px, &
               IDS=1, IDE=ni+1, JDS=1, JDE=nj+1, KDS=1, KDE=3, IMS=1, IME=ni, JMS=1, JME=nj, KMS=1, KME=2, &
               ITS=1, ITE=ni, JTS=1, JTE=nj, KTS=1, KTE=2)
    write(20) xland, xice, albedo, snoalb, ta2, qa2, qsfc, psih, vegf_px, ra, rs, lai, hfx, qfx, lh, tsk, znt, &
              canwat, grdflx, snowc, capg, snow, snowh, lai_px, wwlt_px, wfc_px, wsat_px, clay_px, csand_px, &
              fmsand_px, real(isltyp), smois, tslb
  end do
  close(20)
end program driver_px
