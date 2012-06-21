SUBROUTINE opendb(cdname, cdstat, kinfo, kinfolen)
#include "tsmbkind.h"
USE yomdb
USE odbmp, only : ODBMP_myproc
USE odb, only : ODB_open
USE odbutil, only : ODB_getval
USE yomlun, only : NULOUT
USE odbshared, only : dummy_load
USE PARCMA, ONLY : JPMXUP
USE yomvar, only : NUPTRA
implicit none
INTEGER_M    , intent(in)    :: kinfolen
INTEGER_M    , intent(inout) :: kinfo(kinfolen)
character(len=*), intent(in) :: cdname
character(len=*), intent(in) :: cdstat
character(len=len(cdname)) :: CLname
INTEGER_M :: j, inpools, ihandle, idebug
INTEGER_M, parameter :: jpdef_debug = 0 ! Default debugging : 0=OFF, 1=ON
INTEGER_M, external :: isopendb
INTEGER_M imxupd
logical LLtranslator
logical, save :: first_time = .TRUE.

LLtranslator = (NUPTRA == -9999) ! Set to this number in odbtools.F90 to indicate a kind of translator

imxupd = JPMXUP

inpools = 0
if (kinfolen >= 1) then
  if (kinfo(1) > 0) inpools = kinfo(1)
endif

if (NUMSIMDB < JPMAXSIMDB) then
  j = isopendb(cdname)
  if (j > 0) then
    if (CSTATUSDB(j) /= cdstat) then
      CALL abortdb('OPENDB',&
                   'Conflicting open status with already opened DB "'//&
                   trim(cdname)//'"', j)
    endif
    inpools = NPOOLSDB(j)
  else
    CLname = cdname
    ihandle = ODB_open(dbname=CLname, status=cdstat, npools=inpools)
    LOOP: do j=1,JPMAXSIMDB
      if (NHANDLEDB(j) <= 0) then
        NHANDLEDB(j) = ihandle
        COPENDB(j) = cdname
        CSTATUSDB(j) = cdstat
        NPOOLSDB(j) = inpools
        NUMSIMDB = NUMSIMDB + 1
        exit LOOP
      endif
    enddo LOOP
  endif
  CALL setactivedb(cdname)
  if (kinfolen >= 1) kinfo(1) = inpools
  if (kinfolen >= 2) kinfo(2) = ODB_getval(ihandle, '$nmxupd')
else
  CALL abortdb('OPENDB',&
               'Max. no. of opened DBs exceeded for "'//&
               trim(cdname)//'"',JPMAXSIMDB)
endif

CALL util_igetenv('ODB_DEBUG', jpdef_debug, idebug)
L_debug = (idebug == -1 .or. idebug == ODBMP_myproc)

if (first_time) then
  imxupd = ODB_getval(ihandle, '$nmxupd')
  if (imxupd < 1) imxupd = JPMXUP
  imxupd = MIN(imxupd,JPMXUP)
  CALL INITMDB(imxupd)
  first_time = .FALSE.
endif

IF (L_debug) THEN
  WRITE(0,*)'OPENDB("'//trim(cdname)//'") --> ',NACTIVEDB
ENDIF

CALL CTXINITDB(cdname, ' ', 0)

if (L_debug) CALL codb_print_vars(1, 'OPENDB("'//trim(cdname)//'")')

if (LLtranslator) then
  if (NULOUT /= 20) NULOUT = 0
endif

END SUBROUTINE opendb
