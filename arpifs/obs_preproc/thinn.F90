SUBROUTINE THINN(KTSLOT)

!**** SUBROUTINE THINN - CONTROL OF THINNING OF SATELLITE DATA

!          HEIKKI JARVINEN   ECMWF          15/AUG/1995
!          DRASKO VASILJEVIC ECMWF          25/OCT/1999

!*    PURPOSE
!     -------

!        REDUCE THE NUMBER OF SATELLITE REPORTS (TOVS/SATEM-SSMI/SATOB)
!     TO AN AFFORDABLE LEVEL. ADVAR QUALITY CONTROL HAS ALREADY BEEN
!     PERFORMED AT THIS STAGE.

!**   INTERFACE
!     ---------

!     ***CALL*THINN(KTSLOT)
!     WHERE KTSLOT = TIME SLOT

!        THINN IS CALLED BY SUBROUTINE DECIS

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     E.Gerard    150199 : SSMI PWC and WSP have their own thinning parameter
!     E.Andersson 040200 : Introduced generic thinner routine

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE PARCMA   , ONLY : JPSMETSND
USE YOMLUN   , ONLY : NULOUT
USE YOMSCC   , ONLY : RMIND_TOV,   RFIND_TOV,&
                    & RMIND_SSMI,  RFIND_SSMI_PWC, RFIND_SSMI_WSP,&
                    & RMIND_SATOB, RFIND_SATOB,&
                    & RMIND_SATAM, RFIND_SATAM,    RMIND_GEO
USE YOMCOCTP , ONLY : NSATEM,   NSSMI,    NGTHRB,   NGTHR1,&
                    & NGTHR2,   NSATOB,   NSTB87,   NSCATT,   NSTMCD
USE YOMVNMB  , ONLY : NVNUMB
USE YOMOBS   , ONLY : LMFSCREEN

IMPLICIT NONE

!     DUMMY SCALARS
INTEGER_M :: KTSLOT

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEN, INFO, IRET

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLTHITOV, LLTHIGEOS, LLTHISSM, LLTHISAT, LLTHISAM, LLTHISCAT

!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

WRITE(NULOUT,'('' *** THINNING OF SAT DATA '')')
LLTHITOV = .TRUE.
LLTHIGEOS= .TRUE.
LLTHISSM = .TRUE.
LLTHISAT = .TRUE.
LLTHISAM = .TRUE.
LLTHISCAT = .FALSE.

!*
!     ------------------------------------------------------------------

!        2.       THINNING OF ACTIVE TOVS DATA
!                 ----------------------------

!*          2.0   INFORM

WRITE(NULOUT,'(''     THINN_1; THINNING (R)TOVS DATA '')')
WRITE(NULOUT,'(''     ALL SETS'')')

!           2.1   INITIALIZE DB (GLOBAL; NGTHR1=211, NGTHR2=212)

IRET = 0
CALL NGETDB('THINN',1,IRET,INFO,0,&
             -1, KTSLOT, -1, -1, -1)
IF(IRET == 0) THEN
  WRITE(NULOUT,'(''     NO (R)TOVS REPORTS AVAILABLE '')')
  GO TO 3
ELSE
  WRITE(NULOUT,'(''     (R)TOVS REPORTS FOUND: '',I10)') IRET
ENDIF
ILEN = IRET

!*
!           2.2   ENSURE A MINIMUM DISTANCE 50KM, THEN FINAL (250km) THINNING

IF(LLTHITOV) THEN
  CALL THINNER(ILEN,RMIND_TOV,'TOVS',NSATEM,NGTHR1,0,0)
  CALL THINNER(ILEN,RMIND_TOV,'TOVS',NSATEM,NGTHR2,0,0)
  CALL THINNER(ILEN,RFIND_TOV,'TOVS',NSATEM,NGTHR1,0,0)
  CALL THINNER(ILEN,RFIND_TOV,'TOVS',NSATEM,NGTHR2,0,0)
ENDIF

!           2.3   PUT THE DB AWAY

CALL NPUTDB('THINN',1,IRET,INFO,0)

!*
!     ------------------------------------------------------------------

!        3.       THINNING OF ACTIVE GEOS DATA
!                 ----------------------------

3 CONTINUE

!*          3.0   INFORM

WRITE(NULOUT,'(''     THINN_2; THINNING OF GEOS DATA '')')
WRITE(NULOUT,'(''     ALL SETS'')')

!           3.1   INITIALIZE DB (GLOBAL; NGTHRB=210, ISSIOB == 20)

IRET = 0
CALL NGETDB('THINN',2,IRET,INFO,0,&
            -1, KTSLOT, -1, -1, -1)
IF(IRET == 0) THEN
  WRITE(NULOUT,'(''     NO GEOS REPORTS AVAILABLE '')')
  GO TO 4
ELSE
  WRITE(NULOUT,'(''     GEOS REPORTS FOUND: '',I10)') IRET
ENDIF
ILEN = IRET

!*
!           3.2   ENSURE A MINIMUM DISTANCE BETWEEN ANY GEOS (50KM)

IF(LLTHIGEOS) THEN
  CALL THINNER(ILEN,RMIND_GEO,'GEOS',NSATEM,NGTHRB,JPSMETSND,0)
ENDIF

!           3.3   PUT THE DB AWAY

CALL NPUTDB('THINN',2,IRET,INFO,0)
!*
!*
!     ------------------------------------------------------------------

!        4.       THINNING OF ACTIVE SSMI DATA
!                 ----------------------------

4 CONTINUE

!*          4.0   INFORM

WRITE(NULOUT,'(''     THINN_3; THINNING OF SSMI DATA '')')
WRITE(NULOUT,'(''     ALL SETS'')')

!           4.1   INITIALIZE DB (GLOBAL; NSSMI =215)

IRET = 0
CALL NGETDB('THINN',3,IRET,INFO,0,&
            -1, KTSLOT, -1, -1, -1)
IF(IRET == 0) THEN
  WRITE(NULOUT,'(''     NO SSMI REPORTS AVAILABLE '')')
  GO TO 5
ELSE
  WRITE(NULOUT,'(''     SSMI REPORTS FOUND: '',I10)') IRET
ENDIF
ILEN = IRET

IF(LLTHISSM) THEN
!*
!           4.2   ENSURE A MINIMUM DISTANCE BETWEEN ANY SSMI (50KM)
!                 THINNING PERFORMED ON THE REPORT

  CALL THINNER(ILEN,RMIND_SSMI,'SSMI',NSATEM,NSSMI,0,0)
!*
!           4.3   GO DOWN TO THE FINAL RFIND_SSMI_WSP RESOLUTION FOR WSP
!                 THINNING PERFORMED ON THE DATUM

  CALL THINNER(ILEN,RFIND_SSMI_WSP,'SSMI',NSATEM,NSSMI,0,NVNUMB(49))

!           4.4   GO DOWN TO THE FINAL RFIND_SSMI_PWC RESOLUTION FOR PWC
!                 THINNING PERFORMED ON THE DATUM

  CALL THINNER(ILEN,RFIND_SSMI_PWC,'SSMI',NSATEM,NSSMI,0,NVNUMB( 6))
ENDIF

!           4.5   PUT THE DB AWAY

CALL NPUTDB('THINN',3,IRET,INFO,0)

!*
!     ------------------------------------------------------------------

!        5.       THINNING OF ACTIVE SATOB DATA
!                 -----------------------------

5 CONTINUE

!*          5.0   INFORM

WRITE(NULOUT,'(''     THINN_4; THINNING OF SATOB (NSTBCD, NSTB86 AND'',&
 &'' NSTB87(IDPTU/=254) DATA'')')
WRITE(NULOUT,'(''     ALL SETS'')')

!           5.1   INITIALIZE DB (GLOBAL; NSTBCD,
!                                        NSTB86,
!                                        NSTB87.and.IDPTU/=254)

IRET = 0
CALL NGETDB('THINN',4,IRET,INFO,0,&
            -1, KTSLOT, -1, -1, -1)
IF(IRET == 0) THEN
  WRITE(NULOUT,'(''     NO APPROPRIATE SATOB REPORTS AVAILABLE '')')
  GO TO 6
ELSE
  WRITE(NULOUT,'(''     APPROPRIATE SATOB REPORTS FOUND: '',I10)') IRET
ENDIF
ILEN = IRET

!*
!           5.2   FIRST 50 KM, THEN FINAL 250KM RESOLUTION

IF(LLTHISAT) THEN
  CALL THINNER(ILEN,RMIND_SATOB,'SATOB',NSATOB,0,0,0)
  CALL THINNER(ILEN,RFIND_SATOB,'SATOB',NSATOB,0,0,0)
ENDIF

!           5.3   PUT THE DB AWAY

CALL NPUTDB('THINN',4,IRET,INFO,0)

!     ------------------------------------------------------------------

!        6.       THINNING OF ACTIVE SATOB DATA
!                 -----------------------------

6 CONTINUE

!*          6.0   INFORM

WRITE(NULOUT,'(''     THINN_5; THINNING OF SATOB'',&
 &'' (NSTB87 and IDPTU = 254) DATA '')')
WRITE(NULOUT,'(''     ALL SETS'')')

!           6.1   INITIALIZE DB (GLOBAL; NSTB87.AND.IDPTU == 254)

IRET = 0
CALL NGETDB('THINN',5,IRET,INFO,0,&
            -1, KTSLOT, -1, -1, -1)
IF(IRET == 0) THEN
  WRITE(NULOUT,'(''     NO APPROPRIATE SATOB REPORTS AVAILABLE '')')
  GO TO 7
ELSE
  WRITE(NULOUT,'(''     APPROPRIATE SATOB REPORTS FOUND: '',I10)') IRET
ENDIF
ILEN = IRET

!*
!           6.2   FIRST 50 KM THEN 250KM

IF(LLTHISAM) THEN
  CALL THINNER(ILEN,RMIND_SATAM,'SATAM',NSATOB,NSTB87,0,0)
  CALL THINNER(ILEN,RFIND_SATAM,'SATAM',NSATOB,NSTB87,0,0)
ENDIF

!           6.3   PUT THE DB AWAY

CALL NPUTDB('THINN',5,IRET,INFO,0)

!     ------------------------------------------------------------------

!        6.       THINNING OF ACTIVE SCAT DATA
!                 -----------------------------

7 CONTINUE

!*          7.0   INFORM

WRITE(NULOUT,'(''     THINN_6; THINNING OF SCAT DATA'')')
WRITE(NULOUT,'(''     ALL SETS'')')

!           7.1   INITIALIZE DB (GLOBAL, ALL SCAT SUB-TYPES)

IRET = 0
CALL NGETDB('THINN',6,IRET,INFO,0,&
            -1, KTSLOT, -1, -1, -1)
IF(IRET == 0) THEN
  WRITE(NULOUT,'(''     NO APPROPRIATE SCAT REPORTS AVAILABLE '')')
  GO TO 8
ELSE
  WRITE(NULOUT,'(''     APPROPRIATE SCAT REPORTS FOUND: '',I10)') IRET
ENDIF
ILEN = IRET

!*
!           7.2   FIRST 50 KM THEN 250KM

IF(LLTHISCAT) THEN
  CALL THINNER(ILEN,RMIND_SSMI,'SCATT',NSCATT,0,0,0)
  CALL THINNER(ILEN,RFIND_SSMI_WSP,'SCATT',NSCATT,0,0,0)
ENDIF

!           7.3   PUT THE DB AWAY

CALL NPUTDB('THINN',6,IRET,INFO,0)


!     ------------------------------------------------------------------

!        2.       THINNING OF ACTIVE SATEM/STMCD DATA
!                 -------------------------------------

!*          2.0   INFORM

8 CONTINUE
IF (LMFSCREEN) THEN

  WRITE(NULOUT,'(''     THINN_7; THINNING SATEM/STMCD DATA '')')
  WRITE(NULOUT,'(''     ALL SETS'')')

!           2.1   INITIALIZE DB (GLOBAL; STMCD=86)

  IRET = 0
  CALL NGETDB('THINN',7,IRET,INFO,0,&
               -1, KTSLOT, -1, -1, -1)
  IF(IRET == 0) THEN
    WRITE(NULOUT,'(''     NO STMCD REPORTS AVAILABLE '')')
    GO TO 9
  ELSE
    WRITE(NULOUT,'(''     STMCD REPORTS FOUND: '',I10)') IRET
  ENDIF
  ILEN = IRET

!*
!           2.2   ENSURE A MINIMUM DISTANCE 50KM, THEN FINAL (250km) THINNING

  CALL THINNER(ILEN,RMIND_TOV,'STMCD',NSATEM,NSTMCD,0,0)
  CALL THINNER(ILEN,RFIND_TOV,'STMCD',NSATEM,NSTMCD,0,0)

!           2.3   PUT THE DB AWAY

  CALL NPUTDB('THINN',7,IRET,INFO,0)

ENDIF


!*
!     ------------------------------------------------------------------

!        7.       RETURN
!                 ------
9 CONTINUE
RETURN
END SUBROUTINE THINN
