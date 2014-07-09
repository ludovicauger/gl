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

!>  Define interface for C++ duration code called from Fortran

!-------------------------------------------------------------------------------
interface
!-------------------------------------------------------------------------------
integer(kind=c_int64_t) function c_duration_str_int(str) bind(C,name='duration_str_int_f')
  use, intrinsic :: iso_c_binding
  implicit none
  character(kind=c_char, len=1), intent(in) :: str(*)
end function c_duration_str_int
!-------------------------------------------------------------------------------
integer(kind=c_int64_t) function c_duration_int(ptr) bind(C,name='duration_int_f')
  use, intrinsic :: iso_c_binding
  implicit none
  type(c_ptr), value :: ptr
end function c_duration_int
!-------------------------------------------------------------------------------
subroutine c_duration_int_str(ksecs, str) bind(C,name='duration_int_str_f')
  use, intrinsic :: iso_c_binding
  implicit none
  integer(kind=c_int64_t), intent(in) :: ksecs
  character(kind=c_char, len=1), intent(out) :: str(21)
end subroutine c_duration_int_str
!-------------------------------------------------------------------------------
end interface
!-------------------------------------------------------------------------------
