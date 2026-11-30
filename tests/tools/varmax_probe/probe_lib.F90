! SPDX-License-Identifier: GPL-3.0-or-later
! MAX / MIN of variables in the shapes the WRF sources use (test_varmax: the tie side tools/varmax.py reads from the
! optimized GIMPLE against the side the compiled code returns)
module varmax_probe
  implicit none
contains
  subroutine two(a, b, r)               ! dummy arguments in source order
    real, intent(in) :: a, b
    real, intent(out) :: r
    r = max(a, b)
  end subroutine
  subroutine expr_first(ustar, simm, cxch, r)   ! Noah / SLUCM AKMS = MAX(USTARK / SIMM, CXCH)
    real, intent(in) :: ustar, simm, cxch
    real, intent(out) :: r
    r = max(ustar / simm, cxch)
  end subroutine
  subroutine expr_late(ustar, simm, cxch, r, s)  ! CXCH loaded before the MAX
    real, intent(in) :: ustar, simm, cxch
    real, intent(out) :: r, s
    s = cxch * 2.0
    r = max(ustar / simm, cxch)
  end subroutine
  subroutine accum(x, y, r)             ! SNOALB2 = MAX(SNOALB2, ALB)
    real, intent(in) :: y
    real, intent(inout) :: x
    real, intent(out) :: r
    x = x * 1.0
    x = min(x, y)
    r = x
  end subroutine
  subroutine three(a, b, c, r)          ! three operands, scalar
    real, intent(in) :: a, b, c
    real, intent(out) :: r
    r = max(a, b, c)
  end subroutine
end module
