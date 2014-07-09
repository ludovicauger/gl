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

!>  Fortran module handling the interface to logger::Logger

module logger_mod

use, intrinsic :: iso_c_binding, only : c_int, c_char, c_null_char

implicit none

private

save

public logger, &
     & log_trace,   &
     & log_debug,   &
     & log_info,    &
     & log_warning, &
     & log_error

!> Fortran derived type to represent a logger::Category
type logger_category
  integer(kind=c_int) :: category = -1
end type logger_category

type(logger_category) :: log_trace
type(logger_category) :: log_debug
type(logger_category) :: log_info
type(logger_category) :: log_warning
type(logger_category) :: log_error

interface
  subroutine c_logger(c_str,c_cat) bind(C,NAME='logger_f')
    use, intrinsic :: iso_c_binding
    implicit none
    character(kind=c_char, len=1), intent(in) :: c_str(*)
    integer(kind=c_int), intent(in) :: c_cat
  end subroutine c_logger
end interface

interface
  integer(kind=c_int) function c_logger_lookup(c_str) bind(C,NAME='logger_lookup_f')
    use, intrinsic :: iso_c_binding
    implicit none
    character(kind=c_char, len=1), intent(in) :: c_str(*)
  end function c_logger_lookup
end interface

contains

!-------------------------------------------------------------------------------

!>  Log a message

subroutine logger(category,string)

  implicit none

  type(logger_category), intent(in) :: category
  character(len=*), intent(in) :: string

  character(kind=c_char,len=1), allocatable :: c_string(:)

  if (category%category < 0) then
    call abor1_ftn("logger::logger called for an uninitialised category")
  endif

  call ftn_to_c_string(string, c_string)

  call c_logger(c_string, category%category)

end subroutine logger

!-------------------------------------------------------------------------------

!> Map the fortran logging categories to their c++ equivalents

subroutine logger_init() BIND(C,NAME="ftn_logger_init")
  implicit none

  call lookup_category("Info"   ,log_info)
  call logger(log_info,"Fortran initialised logging category Info")

  call lookup_category("Trace"  ,log_trace)
  call logger(log_info,"Fortran initialised logging category Trace")

  call lookup_category("Debug"  ,log_debug)
  call logger(log_info,"Fortran initialised logging category Debug")

  call lookup_category("Warning",log_warning)
  call logger(log_info,"Fortran initialised logging category Warning")

  call lookup_category("Error"  ,log_error)
  call logger(log_info,"Fortran initialised logging category Error")
end subroutine logger_init

!-------------------------------------------------------------------------------

subroutine lookup_category(name,category)
  implicit none
  character(len=*), intent(in) :: name
  type(logger_category),intent(out) :: category

  character(kind=c_char,len=1), allocatable :: c_string(:)

  call ftn_to_c_string(name, c_string)
 
  category%category = c_logger_lookup(c_string)

  if (category%category < 0) then
    write(0,*) 'Lookup failed for logging category "',name,'"'
    call abor1_ftn("Lookup failed while initializing logger")
  endif
end subroutine lookup_category

!-------------------------------------------------------------------------------

!> Convert Fortran string to c string, allocating space for the latter.

subroutine ftn_to_c_string(ftnstring,cstring)
  implicit none
  character(len=*), intent(in)  :: ftnstring
  character(kind=c_char, len=1), intent(out), allocatable :: cstring(:)
  integer ilen, jj

  ilen = len(trim(ftnstring))
  allocate(cstring(ilen+1))

  do jj=1,ilen
    cstring(jj) = ftnstring(jj:jj)
  enddo
  cstring(ilen+1) = c_null_char

end subroutine ftn_to_c_string

!-------------------------------------------------------------------------------

end module logger_mod
