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

!>  Define interface for C++ config code called from Fortran

!-------------------------------------------------------------------------------
interface
!-------------------------------------------------------------------------------

integer(kind=c_int) function c_config_get_data_length(dom, str) &
              & bind(C,name='config_get_data_length_f')
  use, intrinsic :: iso_c_binding
  implicit none
  type(c_ptr), value :: dom
  character(kind=c_char, len=1), intent(in) :: str(*)
end function c_config_get_data_length

!-------------------------------------------------------------------------------

logical(kind=c_bool) function c_config_empty(dom) bind(C,name='config_empty_f')
  use, intrinsic :: iso_c_binding
  implicit none
  type(c_ptr), value :: dom
end function c_config_empty

!-------------------------------------------------------------------------------

logical(kind=c_bool) function c_config_element_exists(dom, str) &
              & bind(C,name='config_element_exists_f')
  use, intrinsic :: iso_c_binding
  implicit none
  type(c_ptr), value :: dom
  character(kind=c_char, len=1), intent(in) :: str(*)
end function c_config_element_exists

!-------------------------------------------------------------------------------

integer(kind=c_int) function c_config_get_data_as_int(dom, str) &
              & bind(C,name='config_get_data_as_int_f')
  use, intrinsic :: iso_c_binding
  implicit none
  type(c_ptr), value :: dom
  character(kind=c_char, len=1), intent(in) :: str(*)
end function c_config_get_data_as_int

!-------------------------------------------------------------------------------

real(kind=c_double) function c_config_get_data_as_double(dom, str) &
              & bind(C,name='config_get_data_as_double_f')
  use, intrinsic :: iso_c_binding
  implicit none
  type(c_ptr), value :: dom
  character(kind=c_char, len=1), intent(in) :: str(*)
end function c_config_get_data_as_double

!-------------------------------------------------------------------------------

subroutine c_config_get_data(dom, str, output) bind(C,name='config_get_data_f')
  use, intrinsic :: iso_c_binding
  implicit none
  type(c_ptr), value :: dom
  character(kind=c_char, len=1), intent(in)  :: str(*)
  character(kind=c_char, len=1), intent(out) :: output(*)
end subroutine c_config_get_data

!-------------------------------------------------------------------------------
end interface
!-------------------------------------------------------------------------------
