!
! Copyright 2011 ECMWF
! 
! This software was developed at ECMWF for evaluation
! and may be used for academic and research purposes only.
! The software is provided as is without any warranty.
! 
! This software can be used, copied and modified but not
! redistributed or sold. This notice must be reproduced
! on each copy made.
!

!> Convert Fortran strings to/from C++

module string_f_c_mod

use, intrinsic :: iso_c_binding, only : c_char, c_null_char

implicit none
private
public f_c_string, c_f_string

contains

! ------------------------------------------------------------------------------
!> Convert Fortran string to allocatable C++ string.

subroutine f_c_string(fstring, cstring)
character(len=*), intent(in)               :: fstring
character(kind=c_char, len=1), allocatable, intent(inout) :: cstring(:)
integer :: jj

if (allocated(cstring)) then
  if (size(cstring)<len(fstring)+1) deallocate(cstring)
endif
if (.not.allocated(cstring)) allocate(cstring(len(fstring)+1))

do jj=1,len(fstring)
  cstring(jj) = fstring(jj:jj)
enddo
cstring(len(fstring)+1) = c_null_char

end subroutine f_c_string

! ------------------------------------------------------------------------------
!> Convert C++ string to Fortran string.

subroutine c_f_string(cstring, fstring)
character(kind=c_char, len=1), intent(in) :: cstring(:)
character(len=*), intent(inout)           :: fstring
integer :: jj

if (len(fstring)<size(cstring)-1) call abor1_ftn('c_f_string: fstring too short')

fstring=''
do jj=1,size(cstring)-1
  if (IACHAR(cstring(jj)) == 0) EXIT
  fstring(jj:jj) = cstring(jj)
enddo

end subroutine c_f_string

! ------------------------------------------------------------------------------

end module string_f_c_mod
