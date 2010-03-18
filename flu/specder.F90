subroutine specder(&
  & pspec  ,&! (I) - spectral coefficients of original field
  & pspecm  &! (O) - spectral coefficients of its horizontal derivative
&)

! -----
! PURPOSE:
!   Spectral computation of horizontal derivative for 2D vertical 
!   plane model.
!
! METHOD:
!   Input array pspec contains spectral coefficients of original field.
!   Output array pspecm contains spectral coefficients of its horizontal
!   derivative.
!   Spectral coefficients are ordered as in 2D vertical plane ALADIN
!   file.
!
! ORIGINAL:
!   ??
!
! MODIFICATIONS:
!   16-08-2002, J. Masek:
!     Thinned interface, cleaning, rewriting into free from.
!
!   02-01-2006, J. Masek
!     All modules merged into mod_aux.
!
! -----

use glkind, only: jpim,jprb
use mod_aux, only: ely, nsefre, nsmax, rpi

implicit none

! -----
! I/O arguments
! -----

real(kind=jprb), intent(in)  :: pspec (nsefre)
real(kind=jprb), intent(out) :: pspecm(nsefre)

! -----
! local variables
! -----

integer(kind=jpim) :: i1, i2, jn

real(kind=jprb) :: zcoef

! =====

! initialize derivative
pspecm(:) = 0.0_jprb

! compute derivative in y direction
do jn = 0, nsmax
  i1         = 4*jn + 1
  i2         = 4*jn + 2
  zcoef      = (2._jprb*rpi/ely)*jn
  pspecm(i1) = -zcoef*pspec(i2)
  pspecm(i2) = +zcoef*pspec(i1)
enddo

return
end subroutine specder

