SUBROUTINE apply_poolmasking(khandle, kversion, &
                             ktslot, kobstype, kcodetype, ksensor, &
                             ksubtype, kbufrtype)

#include "tsmbkind.h"

USE odb_module

implicit none

INTEGER_M, intent(in) :: khandle, kversion
INTEGER_M, intent(in) :: ktslot, kobstype, kcodetype, ksensor
INTEGER_M, intent(in) :: ksubtype, kbufrtype

INTEGER_M, parameter :: OFF = 0
INTEGER_M :: oldvalue, rc, poolno, nrows, ncols, nra
INTEGER_M, allocatable :: pool_list(:,:)
INTEGER_M :: j1, j2
character(len=9), save :: cvar(6) = (/'$obstype ', & ! 1
                                      '$codetype', & ! 2
                                      '$sensor  ', & ! 3
                                      '$tslot   ', & ! 4
                                      '$subtype ', & ! 5
                                      '$bufrtype'/)  ! 6
REAL_B :: z(size(cvar))
INTEGER_M, parameter :: min_version = 1
INTEGER_M, parameter :: max_version = 3
logical, save :: view_added(min_version:max_version)
logical, save :: first_time = .TRUE.
character(len=20) viewname

!-- detect somehow whether poolmask is already properly set (to be done)

if (kversion < min_version .or. kversion > max_version) return

if (first_time) then
  view_added(:) = .FALSE.
  first_time = .FALSE.
endif

z(:) = -1

if (kversion == 1) then      ! (obstype,codetype,sensor) present

  j1 = 1
  j2 = 3
  z(1) = kobstype
  if (abs(kobstype ) == abs(ODB_NMDI) .or. kobstype  == -1) j1 = 2
  z(2) = kcodetype
  if (abs(kcodetype) == abs(ODB_NMDI) .or. kcodetype == -1) z(2) = -1
  z(3) = ksensor
  if (abs(ksensor  ) == abs(ODB_NMDI) .or. ksensor   == -1) j2 = 2

else if (kversion == 2) then ! (obstype,codetype,sensor,tslot) present

  j1 = 1
  j2 = 4
  z(1) = kobstype
  if (abs(kobstype ) == abs(ODB_NMDI) .or. kobstype  == -1) j1 = 2
  z(2) = kcodetype
  if (abs(kcodetype) == abs(ODB_NMDI) .or. kcodetype == -1) z(2) = -1
  z(3) = ksensor
  if (abs(ksensor  ) == abs(ODB_NMDI) .or. ksensor   == -1) z(3) = -1
  z(4) = ktslot
  if (abs(ktslot   ) == abs(ODB_NMDI) .or. ktslot    == -1) j2 = 3

else if (kversion == 3) then ! (subtype,bufrtype) present

  j1 = 5
  j2 = 6
  z(5) = ksubtype
  if (abs(ksubtype ) == abs(ODB_NMDI) .or. ksubtype  == -1) j1 = 6
  z(6) = kbufrtype
  if (abs(kbufrtype) == abs(ODB_NMDI) .or. kbufrtype == -1) j2 = 5

endif

!-- Construct view name 
CALL append_num(viewname, 'poolmask_', kversion)

!-- Add view name to the list of known views
if (.not.view_added(kversion)) then
  rc = ODB_addview(khandle, viewname)
  view_added(kversion) = .TRUE.
endif

!-- Poolmask is available on EVERY pool; so apply on first mypool i.e. ODBMP_myproc !
poolno = ODBMP_myproc

!-- Make sure that "poolno" is masked in i.e. disable any existing poolmasks for the moment
CALL cODB_toggle_poolmask(khandle, OFF, oldvalue)

!-- Select data : get poolmasks that satisfy SQL to be executed
rc = ODB_select(khandle, viewname, nrows, ncols, nra=nra, poolno=poolno, &
                setvars=cvar(j1:j2), values=z(j1:j2))
allocate(pool_list(nra, 0:ncols))
rc = ODB_get(khandle, viewname, pool_list, nrows, ncols, poolno=poolno)
rc = ODB_cancel(khandle, viewname, poolno=poolno)

!-- Enable (possible) old poolmask
CALL cODB_toggle_poolmask(khandle, oldvalue, rc)

!-- Change poolmask (internally per OpenMP thread!) & release space occupied by pool_list
CALL cODB_set_poolmask(khandle, nrows, pool_list(1,1))

deallocate(pool_list)

END SUBROUTINE apply_poolmasking
