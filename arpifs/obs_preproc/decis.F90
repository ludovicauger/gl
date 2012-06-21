SUBROUTINE DECIS(KTSLOT)

!**** SUBROUTINE DECIS - CONTROLS IFS OBS. SCREENING DECISIONS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995
!          DRASKO VASILJEVIC ECMWF          21/10/1999

!*    PURPOSE
!     -------

!        CONTROLS IFS OBS. SCREENING DECISIONS

!**   INTERFACE
!     ---------

!     ***CALL* *DECIS(KTSLOT)
!     WHERE KTSLOT = TIME SLOT

!        DECIS IS CALLED BY SUBROUTINE SCREEN

!*    METHOD
!     ------

!        CONTROLS IFS OBSERVATION SCREENING DECISION MAKING.
!     OBSERVATIONS ARE HANDLED IN SETS AS DEFINED IN ECSET.

!*    EXTERNALS
!     ---------

!        GETDB- GET DB DATA
!        PUTDB- PUT DB DATA
!        PRECH - PRELIMINARY CHECKS: RDB FLAGS, REPORTING PRACTICE ETC.
!        BLACK - BLACKLISTING
!        FIRST - FIRST GUESS CHECK
!        VERCO - VERTICAL CONSISTENCY OF MULTILEVEL REPORTS
!        MISCE - A MISCELLANEOUS COLLECTION OF INDEPENDENT CHECKS
!        GLOBA - MAKE GLOBAL TIME-LOCATION ARRAYS FOR SELECTED PLATFORMS
!        REDUN - ALL REDUNDANCY CHECKS
!        THINN - THINNING OF DATA

!**   MODIFICATIONS
!     -------------
!    08/07/1999 : D. Puech : pas d'appel scaqc pour LMFSCREEN
!                            balcktovs -> blacksat
!    08/09/1999 : P. Moll  : appel conditionnel de blackcln (cleaning
!                            a haute resolution) 

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDB
USE YOMOBSET , ONLY : NSETOT   ,MLNSET   ,MTYPOB
USE YOMOBS   , ONLY : LMFSCREEN,LOBCLN
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMSCC   , ONLY : LFIRST
USE YOMCOCTP , ONLY : NSCATT   ,NAIREP

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KTSLOT

!INTEGER_M :: INFO(5)
INTEGER_M :: infoa(2)
INTEGER_M :: INFO, IRET

!     LOCAL INTEGER SCALARS
INTEGER_M :: JSET, ILEN, ISET, IOBTYP

!     LOCAL LOGICAL SCALARS
!LOGICAL :: LLRET
LOGICAL :: LLDUPLI, LLSCAQC, LLREDUN, LLTHINN

REAL_B :: ZINFO

!*
!     ------------------------------------------------------------------

!*       1.       START
!                 -----

WRITE(NULOUT,'('' *** DECIS '',I10,'' SETS'')') NSETOT
LLDUPLI = .TRUE.
LLSCAQC = .TRUE.
LLREDUN = .TRUE.
LLTHINN = .TRUE.
!*
!     ------------------------------------------------------------------

!*       2.       MAKE THE INDEPENDENT DECISIONS FIRST
!                 ------------------------------------

IF(NSETOT == 0) THEN
  WRITE(NULOUT,'(''     NO ECSETS AVAILABLE '')')
  WRITE(NULOUT,'(''     FOR TIME SLOT: '',I10)') KTSLOT
  GO TO 3
ENDIF

!           2.1   PRELIMINARY CHECKS


WRITE(NULOUT,'('' *** DECIS_1'')')
ECSET_LOOP1: DO JSET = 1, NSETOT
  ISET = JSET

!           2.1.0 INITIALIZE DB (LOCALL; ALL REPs)

  IRET = 0
  CALL GETDB('DECIS',1,IRET,INFO,0,ZINFO,0,&
              ISET, KTSLOT, -1, -1, -1)
  ILEN = IRET
  IF(ILEN /= MLNSET(JSET) ) THEN
    WRITE(NULERR,'('' *** ERROR IN DECIS(_1) '')')
    WRITE(NULERR,'(''     SLOT: '',I10)') KTSLOT
    WRITE(NULERR,'(''     SET : '',I10)') ISET
    WRITE(NULERR,'(''     ILEN: '',I10)') ILEN
    WRITE(NULERR,'(''     MLNSET'',I10)') MLNSET(JSET)
    CALL ABOR1(' DECIS(_1) : ILEN AND MLNSET NOT EQUAL ')
  ENDIF

!           2.1.1 RDB FLAGS, REPORTING PRACTICE ETC.

  CALL PRECH(ISET)

!           2.1.2 PUT THE DB AWAY

  CALL PUTDB('DECIS',1,IRET,INFO,0,ZINFO,0)

!*          2.2   NEXT AVAILABLE SET

ENDDO ECSET_LOOP1

!           2.3   BLACKLIST

ECSET_LOOP2: DO JSET = 1, NSETOT
  ISET = JSET

!           2.3.1 BLACKLISTING

CALL BLACKHAT(KTSLOT,ISET)

!*          2.4   NEXT AVAILABLE SET

ENDDO ECSET_LOOP2

!           2.5   ALL OTHER CHECKS

ECSET_LOOP3: DO JSET = 1, NSETOT
  ISET = JSET

!           2.5.0 INITIALIZE DB (LOCALL; ALL REPs)

  IRET = 0
  CALL GETDB('DECIS',2,IRET,INFO,0,ZINFO,0,&
              ISET, KTSLOT, -1, -1, -1)
  ILEN = IRET
  IF(ILEN /= MLNSET(JSET) ) THEN
    WRITE(NULERR,'('' *** ERROR IN DECIS(_2) '')')
    WRITE(NULERR,'(''     SLOT: '',I10)') KTSLOT
    WRITE(NULERR,'(''     SET : '',I10)') ISET
    WRITE(NULERR,'(''     ILEN: '',I10)') ILEN
    WRITE(NULERR,'(''     MLNSET'',I10)') MLNSET(JSET)
    CALL ABOR1(' DECIS(_2) : ILEN AND MLNSET NOT EQUAL ')
  ENDIF
!           2.5.1 FIRST GUESS CHECK

  IF(LFIRST) CALL FIRST(ISET)

!           2.5.2 VERTICAL CONSISTENCY OF MULTILEVEL REPORTS

  CALL VERCO(ISET)

!           2.5.3 REMAINING INDEPENDENT DECISIONS

  CALL MISCE(ISET)


!*          2.5.4 TRANSFORM THE FLAG INFORMATION INTO REPORT/DATUM STATUS

  CALL FLGTST(ISET)

!           2.5.5 PUT THE DB AWAY

  CALL PUTDB('DECIS',2,IRET,INFO,0,ZINFO,0)

!*          2.6   NEXT AVAILABLE SET

ENDDO ECSET_LOOP3
!*
!     ------------------------------------------------------------------

!*       3.       REMOVE DUPLICATED AIREP REPORTS
!                 -------------------------------

3 CONTINUE
WRITE(NULOUT,'('' *** DECIS_3'')')

!           3.1   INITIALIZE DB (GLOBAL; ALL ACTIVE AIREPS)

IRET = 0
CALL GETDB('DECIS',3,IRET,INFO,0,ZINFO,0,&
            -1, KTSLOT, -1,NAIREP, -1)
IF(IRET == 0) THEN
  WRITE(NULOUT,'(''     NO REQUIRED (AIREP) REPORTS AVAILABLE '')')
ELSE
  WRITE(NULOUT,'(''     REPORTS (AIREP) FOUND: '',I10)') IRET
ENDIF
ILEN = IRET

!*          3.2   REMOVE DUPLICATED AIREP REPORTS

IF(LLDUPLI) THEN
  CALL DUPLI(ILEN)
ENDIF

!           3.3   PUT THE DB AWAY

CALL PUTDB('DECIS',3,IRET,INFO,0,ZINFO,0)

!*
!     ------------------------------------------------------------------

!*       4.       MAKE THE DECISIONS THAT DEPEND ALSO ON OTHER SETS
!                 -------------------------------------------------

4 CONTINUE
!           4.1   ALL REDUNDANCY CHECKS, INCLUDING LEVEL SELECTION

IF(LLREDUN) THEN
  CALL REDUN(KTSLOT)
ENDIF

!           4.2   QUALITY CHECK OF THE SCATT DATA

WRITE(NULOUT,'('' *** DECIS_4'')')

!           4.2.1 INITIALIZE DB (LOCAL, ACTIVE SCAT, ALL SETS, THIS TIMESLOT)

IRET = 0
CALL GETDB('DECIS',4,IRET,INFO,0,ZINFO,0,&
            -1, KTSLOT, -1,NSCATT, -1)

!           4.2.3 DATA FOUND (OR NOT) PERFORM QC (OTHERWISE AN MP-DEADLOCK)

ILEN = IRET
WRITE(NULOUT,'(''     REPORTS (SCAT) FOUND: '',I10)') IRET
IF(LLSCAQC .AND. .NOT.LMFSCREEN) THEN
  CALL SCAQC(ILEN,'ERS')
  CALL SCAQC(ILEN,'NSCAT')
  CALL SCAQC(ILEN,'QSCAT')
ENDIF

!           4.2.4 PUT THE DB AWAY

IF (ILEN > 0) CALL PUTDB('DECIS',4,IRET,INFO,0,ZINFO,0)

!           4.3   THINNING OF DATA

IF(LLTHINN) THEN
  CALL THINN(KTSLOT)
ENDIF
!*
!     ------------------------------------------------------------------

!*       5.       SOMETHING ELSE
!                 --------------

!xDO JSET = 1, NSETOT
!x  IF ( LMFSCREEN .AND. LOBCLN ) CALL BLACKCLN(JSET)
!xENDDO
!*
!     ------------------------------------------------------------------

!        6.       RETURN
!                 ------

RETURN
END SUBROUTINE DECIS
