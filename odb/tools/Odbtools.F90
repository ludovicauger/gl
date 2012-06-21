PROGRAM odbtools

#include "tsmbkind.h"

!
!-- A jacket routine to run of one the
!
!   (1) to_odb   : ECMA or CCMA to ODB database translation
!   (2) to_ecma  : ODB to ECMA back translation
!   (3) shuffle  : performs various database shuffles, like
!       (a) ECMASCR -> ECMA translation (load balanced [lb], Screening DB)
!       (b) ECMA    -> CCMA translation (lb, active data, Minimization DB)
!       (a) CCMA    -> ECMA update ("matchup", before Feedback)
!
!
USE odb,    only : ODB_init, ODB_end
USE yomvar, only : NUPTRA
USE YOMCT0B, ONLY : LECMWF

implicit none
character(len=512) clstr
character(len=256) :: env
INTEGER_M :: ipos, iloc
INTEGER_M :: rc, myproc, nproc, pid
logical :: LL_to_odb, LL_to_ecma, LL_shuffle, LL_finish

!-- The very first thing: initialize parallel- and ODB processing

CALL putenv("ODB_MPE_INIT=1")
CALL putenv("ODB_MPE_END=1")

rc = ODB_init(myproc, nproc, pid)

!-- Set NUPTRA to a large negative number to indicate that a translator
!   is in concern.
!   This number is then used in ctxinitdb() as a trigger

NUPTRA = -9999

LECMWF=.true.
call getenv('TO_ODB_ECMWF',env)
if (env /= ' ') LECMWF = (trim(env) == '1')

!
!-- Sense from executable name the tool to be run
!

call getarg(0, clstr)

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
  CALL to_odb(myproc, nproc, pid)
  LL_finish  = .TRUE.
else if (LL_to_ecma) then
  CALL to_ecma(myproc, nproc, pid, -1, -1)
  LL_finish  = .TRUE.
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

END PROGRAM odbtools
