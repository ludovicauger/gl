SUBROUTINE SUOBSADDR(KTSLOTNO)

!**** SUBROUTINE SUOBSADDR - Setup MAPOMM & ABNOBs and pass them to ODB

!     PURPOSE
!     -------
!       After SUALOBS and RD_OBS_BOXES have been called, 
!       we can set MAPOMM-array and store it to ODB's @index-table
!       as a column MDB_MAPOMM_AT_INDEX.
!       We can also calculate ABNOBs here.
!
!       Previously MAPOMM-vector was initialized every time OBATABS was
!       called and did not exist in ODB
!       Also, ABNOB -- already an ODB entry -- was recalculated
!       while calling ECSET
!
!     CALLED FROM
!     -----------
!       This routine should be called from OBADAT after RD_OBS_BOXES-call
!
!     INPUT ARGS
!     ----------
!
!     KTSLOTNO - TIMESLOT number in concern which has to be either
!                -1 i.e. ALL timeslots between 1 and NACTIM or
!                >0 i.e. a timeslot number between 1 and NACTIM
!
!     MODIFICATIONS
!     -------------
!        S.Saarinen 2002-06-19 : ORIGINAL (ECMWF)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDB
USE YOMECTAB , ONLY : NTSLTOBOFF, NTSLTOVOFF, NTSLNTVOFF, NTSLSCAOFF, &
                    & NTSLTOB   , NTSLTOV   , NTSLNTV   , NTSLSCA
USE YOMDIMO  , ONLY : NACTIM
USE YOMCOCTP , ONLY : NSATEM   ,NSTMCD   ,NSTOVS   ,NSTRO3   ,&
                     &NGTHR1   ,NGTHRB   ,NGTHR2   ,NSSMI    ,NSCATT
USE YOMLUN   , ONLY : NULOUT   ,NULERR

IMPLICIT NONE

INTEGER_M, intent(in) :: KTSLOTNO

INTEGER_M :: IOFFTOT(NACTIM), IOFFTOV(NACTIM), IOFFNTV(NACTIM), IOFFSCA(NACTIM)
INTEGER_M :: JTSLOT, JSTA, JEND, INFO(0), JOBS, ICOUNT, IUNORDERED, JTSPREV
INTEGER_M :: IRET, IEXPECT, IMAPOMM, IOTP, ICDTYP
LOGICAL   :: LLABORT
REAL_B :: ZINFO(0)

INTERFACE
#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"
END INTERFACE

#include "openmp_obs.h"

write(nulout,*)'suobsaddr: KTSLOTNO, NACTIM=',KTSLOTNO, NACTIM

IF (KTSLOTNO == -1) THEN
  JSTA = 1
  JEND = NACTIM
ELSE IF (KTSLOTNO >= 1 .AND. KTSLOTNO <= NACTIM) THEN
  JSTA = KTSLOTNO
  JEND = KTSLOTNO
ELSE
  WRITE(NULERR,*)'*** Error in SUOBSADDR: KTSLOTNO is not between [1 .. NACTIM]'
  WRITE(NULERR,*)'    KTSLOTNO, NACTIM =',KTSLOTNO, NACTIM
  CALL ABORTDB('SUOBSADDR','KTSLOTNO is not between [1 .. NACTIM]',KTSLOTNO)
ENDIF

IEXPECT = SUM(NTSLTOB(JSTA:JEND))

IRET = 0
CALL GETDB('SUOBSADDR', 0, IRET, INFO, 0, ZINFO, 0, &  ! Get MOBSU
          & -1, KTSLOTNO, -1, -1, -1, -1)

write(nulout,*)'suobsaddr: IEXPECT, IRET, JSTA, JEND=',IEXPECT, IRET, JSTA, JEND

IF (IRET /= IEXPECT) THEN
  WRITE(NULERR,*) '*** Error in SUOBSADDR: INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'
  WRITE(NULERR,*) 'For timeslot=',KTSLOTNO,' expecting =',IEXPECT,', but got =',IRET
  CALL ABORTDB('SUOBSADDR','INCONSISTENCIES FROM GETDB',IRET)
ENDIF

!-- Keep the task JOBS-driven (NOT tslot i.e. JTSLOT-driven)
!   By the way: We *DO* require that the view was tslot-ORDERED_BY in SQL

!-- (0) Check that SQL has produced timeslots between valid range [JSTA..JEND] ...
!       ... and that TSLOTs are in ascending order

ICOUNT = 0
IUNORDERED = 0
JTSPREV = 0
DO JOBS=1,IRET
  JTSLOT = MOBSU(JOBS, MDB_TSLOT_AT_INDEX)
  IF (JTSLOT < JSTA .or. JTSLOT > JEND) ICOUNT = ICOUNT + 1
  IF (JTSLOT < JTSPREV) IUNORDERED = IUNORDERED + 1
  JTSPREV = JTSLOT
ENDDO

LLABORT = ((ICOUNT > 0) .OR. (IUNORDERED > 0))

IF (ICOUNT > 0) THEN
  WRITE(NULERR,*)'*** Error in SUOBSADDR: Not all retrieved timeslots in correct range'
  WRITE(NULERR,*)'    KTSLOTNO, ICOUNT=',KTSLOTNO, ICOUNT,', RANGE from ',JSTA,' to ',JEND
ENDIF

IF (IUNORDERED > 0) THEN
  WRITE(NULERR,*)'*** Error in SUOBSADDR: Timeslots not in ascending order i.e. not sorted'
  WRITE(NULERR,*)'    KTSLOTNO, IUNORDERED=',KTSLOTNO, IUNORDERED
ENDIF

IF (LLABORT) CALL ABORTDB('SUOBSADDR',&
                  'Not all retrieved timeslots in correct range and/or timeslot-ordered',-1)

!-- (1) Fill in ABNOB (used to be done repeatedly in "var/ecset.F90")

DO JTSLOT=JSTA,JEND
  IOFFTOT(JTSLOT) = NTSLTOBOFF(JTSLOT)
ENDDO

write(nulout,*)'suobsaddr: IOFFTOT(JSTA:JEND) in = ',IOFFTOT(JSTA:JEND)

DO JOBS=1,IRET
  JTSLOT = MOBSU(JOBS, MDB_TSLOT_AT_INDEX)
  IOFFTOT(JTSLOT) = IOFFTOT(JTSLOT) + 1
  MOBSU(JOBS, MDB_ABNOB_AT_INDEX) = IOFFTOT(JTSLOT)
ENDDO

write(nulout,*)'suobsaddr: IOFFTOT(JSTA:JEND) out = ',IOFFTOT(JSTA:JEND)

!-- (2) Fill in MAPOMM (used to be done repeatedly in "obs_preproc/obatabs.F90")

DO JTSLOT=JSTA,JEND
  IOFFTOT(JTSLOT) = NTSLTOBOFF(JTSLOT)
  IOFFTOV(JTSLOT) = NTSLTOVOFF(JTSLOT)
  IOFFNTV(JTSLOT) = NTSLNTVOFF(JTSLOT)
  IOFFSCA(JTSLOT) = NTSLSCAOFF(JTSLOT)
ENDDO

write(nulout,*)'suobsaddr: IOFFTOT(JSTA:JEND) in = ',IOFFTOT(JSTA:JEND)
write(nulout,*)'suobsaddr: IOFFTOV(JSTA:JEND) in = ',IOFFTOV(JSTA:JEND)
write(nulout,*)'suobsaddr: IOFFNTV(JSTA:JEND) in = ',IOFFNTV(JSTA:JEND)
write(nulout,*)'suobsaddr: IOFFSCA(JSTA:JEND) in = ',IOFFSCA(JSTA:JEND)

ICOUNT = 0
DO JOBS=1,IRET
  JTSLOT = MOBSU(JOBS, MDB_TSLOT_AT_INDEX)
  IOTP = MOBSU(JOBS, MDBOTP)
  IF (IOTP == NSATEM) THEN
    ICDTYP = MOBSU(JOBS,MDB_OBSCHAR_D_CODETYPE_AT_HDR)
    IF (ICDTYP == NGTHR1 .OR. ICDTYP == NGTHR2 .OR.&
       &ICDTYP == NGTHRB .OR.&
       &ICDTYP == NSTMCD .OR.&
       &ICDTYP == NSTOVS .OR.&
       &ICDTYP == NSTRO3 .OR.&
       &ICDTYP == NSSMI       ) THEN
      IOFFTOV(JTSLOT) = IOFFTOV(JTSLOT) + 1
      IMAPOMM = IOFFTOV(JTSLOT)
    ELSE
      IMAPOMM = -abs(MDIDB)
      ICOUNT = ICOUNT + 1 ! If > 0, then abort after the loop has finished
    ENDIF
  ELSEIF(IOTP == NSCATT) THEN
    IOFFSCA(JTSLOT) = IOFFSCA(JTSLOT) + 1
    IMAPOMM = IOFFSCA(JTSLOT)
  ELSE
    IOFFNTV(JTSLOT) = IOFFNTV(JTSLOT) + 1
    IMAPOMM = IOFFNTV(JTSLOT)
  ENDIF
  MOBSU(JOBS,MDB_MAPOMM_AT_INDEX) = IMAPOMM
  IOFFTOT(JTSLOT) = IOFFTOT(JTSLOT) + 1
ENDDO

write(nulout,*)'suobsaddr: IOFFTOT(JSTA:JEND) out = ',IOFFTOT(JSTA:JEND)
write(nulout,*)'suobsaddr: IOFFTOV(JSTA:JEND) out = ',IOFFTOV(JSTA:JEND)
write(nulout,*)'suobsaddr: IOFFNTV(JSTA:JEND) out = ',IOFFNTV(JSTA:JEND)
write(nulout,*)'suobsaddr: IOFFSCA(JSTA:JEND) out = ',IOFFSCA(JSTA:JEND)

call flush(nulout)

CALL PUTDB('SUOBSADDR', 0, IRET, INFO, 0, ZINFO, 0)

IF (ICOUNT > 0) THEN
  WRITE(NULERR,*)'*** Error in SUOBSADDR: Not all SATEMs got MAPOMM assignment correctly'
  WRITE(NULERR,*)'    KTSLOTNO, NACTIM, ICOUNT =',KTSLOTNO, NACTIM, ICOUNT
  CALL ABORTDB('SUOBSADDR','Not all SATEMs got MAPOMM assignment correctly',ICOUNT)
ENDIF
    
END SUBROUTINE SUOBSADDR
