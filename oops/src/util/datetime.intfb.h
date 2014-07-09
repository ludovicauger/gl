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

!>  Define interface for C++ datetime code called from Fortran

!-------------------------------------------------------------------------------
interface
!-------------------------------------------------------------------------------
type(c_ptr) function c_datetime_construct(str) bind(C,name='datetime_construct_f')
  use, intrinsic :: iso_c_binding
  implicit none
  character(kind=c_char, len=1), intent(in) :: str(21)
end function c_datetime_construct
!-------------------------------------------------------------------------------
subroutine c_datetime_set(str, ptr) bind(C,name='datetime_set_f')
  use, intrinsic :: iso_c_binding
  implicit none
  character(kind=c_char, len=1), intent(in) :: str(21)
  type(c_ptr), value :: ptr
end subroutine c_datetime_set
!-------------------------------------------------------------------------------
subroutine c_datetime_destruct(ptr) bind(C,name='datetime_destruct_f')
  use, intrinsic :: iso_c_binding
  implicit none
  type(c_ptr), value :: ptr
end subroutine c_datetime_destruct
!-------------------------------------------------------------------------------
subroutine c_datetime_string(ptr, c_string) bind(C,name='datetime_string_f')
  use, intrinsic :: iso_c_binding
  implicit none
  type(c_ptr), value :: ptr
  character(kind=c_char,len=1), intent(inout) :: c_string(21)
end subroutine c_datetime_string
!-------------------------------------------------------------------------------
integer(kind=c_int64_t) function c_datetime_diff(d1, d2) bind(C,name='datetime_diff_f')
  use, intrinsic :: iso_c_binding
  implicit none
  type(c_ptr), value :: d1, d2
end function c_datetime_diff
!-------------------------------------------------------------------------------
subroutine c_datetime_update(ptt,kdt) bind(C,name='datetime_update_f')
  use, intrinsic :: iso_c_binding
  implicit none
  type(c_ptr), value :: ptt
  integer(c_int64_t), intent(in) :: kdt
end subroutine c_datetime_update
!-------------------------------------------------------------------------------
end interface
!-------------------------------------------------------------------------------
