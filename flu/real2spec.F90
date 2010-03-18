subroutine real(kind=jprb)2spec( &
  & ptrigs ,&! (I) - tabulated sin and cos for FFT
  & kfax   ,&! (I) - prime factors list of the Fourier vectors length
  & preal(kind=jprb)  ,&! (I) - gridpoint field
  & pspec   &! (O) - spectral field
&)

! -----
! PURPOSE:
!   gridpoint ---> spectral transforms for 2D vertical plane 
!   model diagnostics
!
! METHOD:
!   Input array preal(kind=jprb) contains gridpoint values.
!   Output array pspec contains spectral coefficients
!   ordered as in 2D vertical plane ALADIN file.
!
! EXTERNALS:
!   fft991 or fft992  (xrd)
!         
! REFERENCE:
!   Meteo-France CNRM/GMAP
!
! ORIGINAL:
!   ??-10-1998, Pierre Benard
!
! MODIFICATIONS:
!   16-08-2002, J. Masek:
!     Thinned interface, cleaning, rewriting into free from.
!
!   02-01-2006, J. Masek:   
!     All modules merged into mod_aux, cpp macro PALADIN introdced for better 
!     portability.
!
! -----

use glkind, only: jpim,jprb
use mod_aux, only: ndgl, nsefre, nsmax

implicit none

! -----
! I/O arguments
! -----

integer(kind=jpim), intent(in) :: kfax(20)

real(kind=jprb), intent(in)  :: ptrigs(ndgl), preal(ndgl)
real(kind=jprb), intent(out) :: pspec(nsefre)

! -----
! local variables
! -----
      
integer(kind=jpim) :: ifft, jn
integer(kind=jpim) :: ilot, inc, isign

! -----
! local arrays
! -----

real(kind=jprb) :: zreal(ndgl + 2), zwork(ndgl + 1)

! =====

! -----
! spec ---> real(kind=jprb) transformation
! -----

! initialize I/O array
zreal(kind=jprb)(1:ndgl)   = preal(1:ndgl)
zreal(kind=jprb)(ndgl + 1) = 0.0_jprb
zreal(kind=jprb)(ndgl + 2) = 0.0_jprb

! preparations
inc   =  1  ! increment within data vector
ilot  =  1  ! number of data vectors
isign = -1  ! gridpoint ---> spectral transformation

! Fourier transform (zreal(kind=jprb) is used for I/O, zwork is unused)
#ifdef PALADIN
call fft991(zreal(kind=jprb), zwork, ptrigs, kfax, inc, ndgl, ndgl, ilot, isign)
#else
call fft992(zreal(kind=jprb), ptrigs, kfax, inc, ndgl, ndgl, ilot, isign)
#endif

! -----
! reorder spectral coefficients: FFT ---> 2D vertical plane ALADIN file
! -----

! initialize output array with zeroes
pspec(:) = 0.0_jprb

! reorder coefficients
ifft = 1
do jn = 0, nsmax
  pspec(4*jn + 1) = zreal(kind=jprb)(ifft)
  ifft            = ifft + 1
  pspec(4*jn + 2) = zreal(kind=jprb)(ifft)
  ifft            = ifft + 1
enddo

return
end subroutine real(kind=jprb)2spec

