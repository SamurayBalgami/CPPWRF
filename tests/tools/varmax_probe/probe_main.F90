! SPDX-License-Identifier: GPL-3.0-or-later
! prints, for each probe call, the argument (1-based) whose value the call returns when every operand is a NaN of its
! own payload: maxss / maxsd return the second operand on a NaN as on a tie, so this is the tie side
program varmax_main
  use varmax_probe
  implicit none
  real :: n(3), r, x
  integer :: i
  do i = 1, 3
    n(i) = nanp(i)
  end do
  call two(n(1), n(2), r); print '(a,1x,i0)', 'two', which(r)
  call expr_first(n(1), 1.0, n(2), r); print '(a,1x,i0)', 'expr_first', which(r)
  call expr_late(n(1), 1.0, n(2), r, x); print '(a,1x,i0)', 'expr_late', which(r)
  x = n(1); call accum(x, n(2), r); print '(a,1x,i0)', 'accum', which(r)
  call three(n(1), n(2), n(3), r); print '(a,1x,i0)', 'three', which(r)
contains
  real function nanp(k)
    integer :: k
#if RK == 8
    nanp = transfer(int(z'7FF8000000000000', 8) + k, nanp)
#else
    nanp = transfer(int(z'7FC00000', 4) + k, nanp)
#endif
  end function
  integer function which(r)
    real :: r
    integer :: k
    which = 0
    do k = 1, 3
      if (same(r, nanp(k))) which = k
    end do
  end function
  logical function same(a, b)
    real :: a, b
#if RK == 8
    same = transfer(a, 0_8) == transfer(b, 0_8)
#else
    same = transfer(a, 0) == transfer(b, 0)
#endif
  end function
end program
