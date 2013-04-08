!OPTION! -O nodarg
PROGRAM odbtools

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK, ONLY : LHOOK, DR_HOOK

!
!-- A jacket routine to run of one the
!
!   (1) to_odb   : ECMA or CCMA to ODB database translation
!   (2) to_ecma  : ODB to ECMA back translation
!   (3) shuffle  : performs various database shuffles, like
!       (a) ECMASCR -> ECMA translation (load balanced [lb], Screening DB)
!       (b) ECMA    -> CCMA translation (lb, active data, Minimization DB)
!       (a) CCMA    -> ECMA update ("matchup", before Feedback)
!       (d) ECMA    -> ECMA update (after "bufr2odb" also known as "mergeodb"-step)
!
! E. Sevault 18-May-2009 : SX9 compiler de-optimisation for safety reasons.
! P. Marguinaud 07-Nov-2012 : Add final Call to MPL_END
!
USE odb_module
USE mpl_module
#ifdef RS6K
USE YOMERRTRAP ! from ifsaux
#endif

implicit none
character(len=512) clstr
character(len=256) :: env
INTEGER(KIND=JPIM) :: ipos, iloc
INTEGER(KIND=JPIM) :: rc, myproc, nproc, pid
logical :: LL_to_odb, LL_to_ecma, LL_shuffle, LL_finish

INTERFACE
#include "abortdb.h"
END INTERFACE

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ODBTOOLS',0,ZHOOK_HANDLE)

!-- The very first thing: initialize parallel- and ODB processing

call mpl_init()
#ifdef RS6K
CALL SET_ERR_TRAP
#endif
CALL codb_putenv("ODB_MPE_INIT=1")
CALL codb_putenv("ODB_MPE_END=1")

rc = ODB_init(myproc, nproc, pid)
call c_drhook_init_signals(1)

!-- Set NUPTRA & LECMWF

CALL init_odbtools()

!
!-- Sense from executable name the tool to be run
!

call MPL_getarg(0, clstr)

ipos = SCAN(clstr,'/',back=.TRUE.) ! Get the last '/' (if any)
if (ipos == 0) ipos = 1

!-- Spot the actual tool to be branched off

LL_to_odb  = .FALSE.
LL_to_ecma = .FALSE.
LL_shuffle = .FALSE.
LL_finish  = .FALSE.

iloc = INDEX(clstr(ipos:),'to_odb')
LL_to_odb = (iloc > 0)

iloc = INDEX(clstr(ipos:),'to_ecma')
LL_to_ecma = (iloc > 0)

iloc = INDEX(clstr(ipos:),'shuffle')
LL_shuffle = (iloc > 0)

if (LL_to_odb ) then
!  CALL to_odb(myproc, nproc, pid)
!  LL_finish  = .TRUE.
  write(0,*)'***Error: to_odb is now obsolete'
else if (LL_to_ecma) then
!  CALL to_ecma(myproc, nproc, pid, -1, -1)
!  LL_finish  = .TRUE.
  write(0,*)'***Error: to_ecma is now obsolete'
else if (LL_shuffle) then
  CALL shuffle(myproc, nproc, pid)
  LL_finish  = .TRUE.
else
  LL_finish  = .FALSE.
endif

if (LL_finish) then
!-- The very last thing: finalize parallel- and ODB processing
  rc = ODB_end()
else 
!-- If you ever end up here, something must have gone wrong ...
  CALL abortdb('ODBTOOLS','Unrecognized tool "'//trim(clstr(ipos:))//'"',ipos)
endif
call mpl_end()
IF (LHOOK) CALL DR_HOOK('ODBTOOLS',1,ZHOOK_HANDLE)

END PROGRAM odbtools
