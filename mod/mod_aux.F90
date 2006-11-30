module mod_aux

! -----
! PURPOSE:
!   Auxiliary module for constants and global variables.
!
! ORIGINAL:
!   02-01-2006, J. Masek
!
! MODIFICATIONS:
!
! -----

implicit none

! -----
! user defined types
! -----

type type_gfl_comp
  logical :: lactive
end type type_gfl_comp

! -----
! global variables
! -----

integer :: ndgl, ndlnpr, nflevg, nsefre, nsmax, nulout

real :: edely, ely
real :: ratm, rcpd, rcpv, rcs, rcvd, rcw, rd, rg, rhydr0, rpi, rv
real :: toppres

logical :: laprxpk, lnhdyn, lrubc, lvercor

type(type_gfl_comp) :: yg, yi, yl, yr, ys

end module mod_aux

