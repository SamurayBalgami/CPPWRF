! WRF v4.8.0 phys/module_fdda_spnudging.F spectralnudgingfilterfft2dncar, verbatim (messages removed), compiled as the
! -r8 module is (-fdefault-real-8): REAL is real(8) here, while FFTPACK5's arrays are real(kind=4).
SUBROUTINE spectralnudgingfilterfft2dncar(nx,ny,nwave,fin)
  IMPLICIT NONE
  INTEGER , INTENT(IN) :: nx, ny, nwave
  REAL , DIMENSION(nx,ny), INTENT(INOUT) :: fin
  INTEGER :: i, j
  REAL, dimension(nx,ny) :: fp
  INTEGER :: lensave, ier, nh, n1
  INTEGER :: lot, jump, n, inc, lenr, lensav, lenwrk
  REAL, DIMENSION(nx+15) :: wsave
  REAL, DIMENSION(nx,ny) :: work
  n = nx
  lot = ny
  lensav = n+15
  inc = 1
  lenr = nx*ny
  jump = nx
  lenwrk = lenr
  call rfftmi(n,wsave,lensav,ier)
  call rfftmf( lot, jump, n, inc, fin, lenr, wsave, lensav, work, lenwrk, ier )
      nh = min(max(1 + 2*nwave,0),n)
  fp = 1.
  DO j=1,ny
     DO i=nh+1,n
         fp(i,j) = 0.
     ENDDO
  ENDDO
  DO j=1,ny
    DO i=1,nx
      fin(i,j) = fp(i,j)*fin(i,j)
    ENDDO
  ENDDO
  call rfftmb( lot, jump, n, inc, fin, lenr, wsave, lensav, work, lenwrk, ier )
END SUBROUTINE spectralnudgingfilterfft2dncar
