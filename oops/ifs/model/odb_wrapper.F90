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

!> Interfaces to be called from C++ for ODB constructor/destructor

module odb_wrapper

implicit none
private

integer, save :: icount = -1

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

subroutine odb_setup_c() bind(c,name='odb_setup_f90')
use iso_c_binding
use yommp0, only : myproc, nproc
USE odb_module
use ostats_mod, only : ostats
implicit none
INTEGER(KIND=JPIM) :: rc, pid, info(2)

if (icount==0) call abor1_ftn("odb_wrapper:setup:: ODB already closed")
if (icount<0) then

  call ostats(71,0,CC='odb_setup_c')
  rc = ODB_init(myproc, nproc, pid)
  CALL OPENDB('CCMA', 'OLD', info, 2)
  icount=1
  call ostats(71,1)
else
  icount=icount+1
endif
write(0,*)'odb_wrapper:setup: icount=',icount

end subroutine odb_setup_c

! ------------------------------------------------------------------------------

subroutine odb_delete_c() bind(c,name='odb_delete_f90')
use iso_c_binding
USE odb_module
use ostats_mod, only : ostats
implicit none

if (icount<=0) call abor1_ftn("odb_wrapper:delete:: ODB already closed")
icount=icount-1
write(0,*)'odb_wrapper:delete: icount=',icount
if (icount==0) then
  call ostats(72,0,CC='odb_delete_c')
  CALL CLOSEDB(.TRUE.)
  call ostats(72,1)
endif

end subroutine odb_delete_c

! ------------------------------------------------------------------------------

end module odb_wrapper
