SUBROUTINE msgpass_obsdata(khandle, kmode, kret)
!
! A routine to exchange ODB-data between processors
! Called from module ODB: ODB_open():open_db & ODB_close()
!
! *** This routine is called, but is not coded yet ***
!

#include "tsmbkind.h"
USE odb_module
implicit none
INTEGER_M, intent(in)  :: khandle ! database handle
INTEGER_M, intent(in)  :: kmode   ! whether called from open=1 or close=-1
INTEGER_M, intent(out) :: kret    ! return code
kret = 0 ! for now
END SUBROUTINE msgpass_obsdata
