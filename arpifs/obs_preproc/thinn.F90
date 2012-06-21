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

USE YOMLUN   , ONLY : NULOUT
USE YOMSCC   , ONLY : RMIND_TOV,   RFIND_TOV,&
                    & RMIND_SSMI,  RFIND_SSMI_PWC, RFIND_SSMI_WSP,&
                    & RMIND_SATOB, RFIND_SATOB,&
                    & RMIND_SATAM, RFIND_SATAM, RMIND_RAD1C, RFIND_RAD1C
USE YOMCOCTP , ONLY : NSATEM,   NSSMI,    NGTHRB,   NGTHR1,&
                    & NGTHR2,   NSATOB,   NSTB87,   NSCATT,   NSTMCD
USE YOMVNMB  , ONLY : NVNUMB
USE YOMTVRAD , ONLY : MSENSOR_METEOSAT,MSENSOR_AMSUA,MSENSOR_AMSUB,&
                    & MSENSOR_HIRS,MSENSOR_MSU,MSENSOR_SSU,&
                    & MSENSOR_VTPR1,MSENSOR_VTPR2,MXSENSOR
USE YOMOBS   , ONLY : LMFSCREEN

IMPLICIT NONE

!     DUMMY SCALARS
INTEGER_M :: KTSLOT

INTEGER_M :: ILEN,INFO,ISENSOR_LIST(MXSENSOR+1),ISENSOR,J,IL

REAL_B :: ZINFO
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*
!     ------------------------------------------------------------------

!        2.       THINNING OF ACTIVE TOVS DATA
!                 ----------------------------

!*          2.0   INFORM

WRITE(NULOUT,'(''     THINN_1; THINNING (R)TOVS DATA '')')

!           2.1   INITIALIZE DB (GLOBAL; NGTHR1=211, NGTHR2=212)

ILEN = 0
CALL GETDB('THINN',1,ILEN,INFO,0,ZINFO,0,&
             -1, KTSLOT, -1, -1, -1)
IF(ILEN == 0) GO TO 3
WRITE(NULOUT,'(''     (R)TOVS REPORTS FOUND: '',I10)') ILEN

!           2.2   ENSURE A MINIMUM DISTANCE 50KM, THEN FINAL (250km) THINNING

IF(RMIND_TOV > _ZERO_) THEN
  CALL THINNER(ILEN,RMIND_TOV,'TOVS',NSATEM,NGTHR1,-1,-1)
  CALL THINNER(ILEN,RMIND_TOV,'TOVS',NSATEM,NGTHR2,-1,-1)
ENDIF
IF(RFIND_TOV > _ZERO_) THEN
  CALL THINNER(ILEN,RFIND_TOV,'TOVS',NSATEM,NGTHR1,-1,-1)
  CALL THINNER(ILEN,RFIND_TOV,'TOVS',NSATEM,NGTHR2,-1,-1)
ENDIF

!           2.3   PUT THE DB AWAY

CALL PUTDB('THINN',1,ILEN,INFO,0,ZINFO,0)

!*
!     ------------------------------------------------------------------

!        3.       THINNING OF ACTIVE RAD1C DATA
!                 -----------------------------

3 CONTINUE

!*          3.0   INFORM

WRITE(NULOUT,'(''     THINN_2; THINNING OF RAD1C DATA '')')

!           3.1   INITIALIZE DB (GLOBAL; NGTHRB=210, ISSIOB == 20)

ILEN = 0
CALL GETDB('THINN',2,ILEN,INFO,0,ZINFO,0,&
            -1, KTSLOT, -1, -1, -1)
IF(ILEN == 0) GO TO 4
WRITE(NULOUT,'(''     RAD1C REPORTS FOUND: '',I10)') ILEN


!           3.2   THIN RAD1C DATA

ISENSOR=MSENSOR_METEOSAT
IF(RMIND_RAD1C(ISENSOR) > _ZERO_) &
& CALL THINNER(ILEN,RMIND_RAD1C(ISENSOR),'GEOS',NSATEM,NGTHRB,ISENSOR,-1)
IF(RFIND_RAD1C(ISENSOR) > _ZERO_) &
& CALL THINNER(ILEN,RFIND_RAD1C(ISENSOR),'GEOS',NSATEM,NGTHRB,ISENSOR,-1)

IL=7
ISENSOR_LIST(1:IL)=(/MSENSOR_HIRS,MSENSOR_MSU,MSENSOR_SSU,MSENSOR_AMSUA &
                    & ,MSENSOR_AMSUB,MSENSOR_VTPR1,MSENSOR_VTPR2/)
DO J=1,IL
  ISENSOR=ISENSOR_LIST(J)
  IF(RMIND_RAD1C(ISENSOR) > _ZERO_) &
  & CALL THINNER(ILEN,RMIND_RAD1C(ISENSOR),'RAD1C',NSATEM,NGTHRB,ISENSOR,-1)
  IF(RFIND_RAD1C(ISENSOR) > _ZERO_) &
  & CALL THINNER(ILEN,RFIND_RAD1C(ISENSOR),'RAD1C',NSATEM,NGTHRB,ISENSOR,-1)
ENDDO

!           3.3   PUT THE DB AWAY

CALL PUTDB('THINN',2,ILEN,INFO,0,ZINFO,0)
!*
!*
!     ------------------------------------------------------------------

!        4.       THINNING OF ACTIVE SSMI DATA
!                 ----------------------------

4 CONTINUE

!*          4.0   INFORM

WRITE(NULOUT,'(''     THINN_3; THINNING OF SSMI DATA '')')

!           4.1   INITIALIZE DB (GLOBAL; NSSMI =215)

ILEN = 0
ILEN = 0
CALL GETDB('THINN',3,ILEN,INFO,0,ZINFO,0,&
            -1, KTSLOT, -1, -1, -1)
IF(ILEN == 0) GO TO 5
WRITE(NULOUT,'(''     SSMI REPORTS FOUND: '',I10)') ILEN
IF(ILEN == 0) GO TO 5
WRITE(NULOUT,'(''     SSMI REPORTS FOUND: '',I10)') ILEN

!*
!           4.2   ENSURE A MINIMUM DISTANCE BETWEEN ANY SSMI (50KM)
!                 THINNING PERFORMED ON THE REPORT

IF(RMIND_SSMI > _ZERO_) &
& CALL THINNER(ILEN,RMIND_SSMI,'SSMI',NSATEM,NSSMI,-1,-1)
!*
!           4.3   GO DOWN TO THE FINAL RFIND_SSMI_WSP RESOLUTION FOR WSP
!                 THINNING PERFORMED ON THE DATUM

IF(RFIND_SSMI_WSP > _ZERO_) &
& CALL THINNER(ILEN,RFIND_SSMI_WSP,'SSMI',NSATEM,NSSMI,-1,NVNUMB(49))

!           4.4   GO DOWN TO THE FINAL RFIND_SSMI_PWC RESOLUTION FOR PWC
!                 THINNING PERFORMED ON THE DATUM

IF(RFIND_SSMI_PWC > _ZERO_) &
& CALL THINNER(ILEN,RFIND_SSMI_PWC,'SSMI',NSATEM,NSSMI,-1,NVNUMB( 6))

!           4.5   PUT THE DB AWAY

CALL PUTDB('THINN',3,ILEN,INFO,0,ZINFO,0)

!*
!     ------------------------------------------------------------------

!        5.       THINNING OF ACTIVE SATOB DATA
!                 -----------------------------

5 CONTINUE

!*          5.0   INFORM

WRITE(NULOUT,'(''     THINN_4; THINNING OF SATOB (NSTBCD, NSTB86 AND'',&
 &'' NSTB87(IDPTU/=254) DATA'')')

!           5.1   INITIALIZE DB (GLOBAL; NSTBCD,
!                                        NSTB86,
!                                        NSTB87.and.IDPTU/=254)

ILEN = 0
CALL GETDB('THINN',4,ILEN,INFO,0,ZINFO,0,&
            -1, KTSLOT, -1, -1, -1)
IF(ILEN == 0) GO TO 6
WRITE(NULOUT,'(''     APPROPRIATE SATOB REPORTS FOUND: '',I10)') ILEN

!           5.2   FIRST 50 KM, THEN FINAL 250KM RESOLUTION

IF(RMIND_SATOB > _ZERO_) &
& CALL THINNER(ILEN,RMIND_SATOB,'SATOB',NSATOB,-1,-1,-1)
IF(RFIND_SATOB > _ZERO_) &
& CALL THINNER(ILEN,RFIND_SATOB,'SATOB',NSATOB,-1,-1,-1)

!           5.3   PUT THE DB AWAY

CALL PUTDB('THINN',4,ILEN,INFO,0,ZINFO,0)

!     ------------------------------------------------------------------

!        6.       THINNING OF ACTIVE SATOB DATA
!                 -----------------------------

6 CONTINUE

!*          6.0   INFORM

WRITE(NULOUT,'(''     THINN_5; THINNING OF SATOB'',&
 &'' (NSTB87 and IDPTU = 254) DATA '')')

!           6.1   INITIALIZE DB (GLOBAL; NSTB87.AND.IDPTU == 254)

ILEN = 0
CALL GETDB('THINN',5,ILEN,INFO,0,ZINFO,0,&
            -1, KTSLOT, -1, -1, -1)
IF(ILEN == 0) GO TO 7
WRITE(NULOUT,'(''     APPROPRIATE SATOB REPORTS FOUND: '',I10)') ILEN

!           6.2   FIRST 50 KM THEN 250KM

IF(RMIND_SATAM > _ZERO_) &
& CALL THINNER(ILEN,RMIND_SATAM,'SATAM',NSATOB,NSTB87,-1,-1)
IF(RFIND_SATAM > _ZERO_) &
& CALL THINNER(ILEN,RFIND_SATAM,'SATAM',NSATOB,NSTB87,-1,-1)

!           6.3   PUT THE DB AWAY

CALL PUTDB('THINN',5,ILEN,INFO,0,ZINFO,0)

!     ------------------------------------------------------------------

!        7.       THINNING OF ACTIVE SCAT DATA.  Not yet tested!
!                 -----------------------------

7 CONTINUE

!*          7.0   INFORM

!WRITE(NULOUT,'(''     THINN_6; THINNING OF SCAT DATA'')')

!           7.1   INITIALIZE DB (GLOBAL, ALL SCAT SUB-TYPES)

!ILEN = 0
!CALL GETDB('THINN',6,ILEN,INFO,0,ZINFO,0,&
!            -1, KTSLOT, -1, -1, -1)
!IF(ILEN == 0) GO TO 8
!WRITE(NULOUT,'(''     APPROPRIATE SCAT REPORTS FOUND: '',I10)') ILEN

!*
!           7.2   FIRST 50 KM THEN 250KM

!IF(RMIND_SCATT > _ZERO_) &
!& CALL THINNER(ILEN,RMIND_SCATT,'SCATT',NSCATT,-1,-1,-1)
!IF(RFIND_SCATT > _ZERO_) &
!& CALL THINNER(ILEN,RFIND_SCATT,'SCATT',NSCATT,-1,-1,-1)

!           7.3   PUT THE DB AWAY

!CALL PUTDB('THINN',6,ILEN,INFO,0,ZINFO,0)


!     ------------------------------------------------------------------

!        2.       THINNING OF ACTIVE SATEM/STMCD DATA
!                 -------------------------------------

!*          2.0   INFORM

8 CONTINUE
IF (LMFSCREEN) THEN

  WRITE(NULOUT,'(''     THINN_7; THINNING SATEM/STMCD DATA '')')

!           2.1   INITIALIZE DB (GLOBAL; STMCD=86)

  ILEN = 0
  CALL GETDB('THINN',7,ILEN,INFO,0,ZINFO,0,&
               -1, KTSLOT, -1, -1, -1)
  IF(ILEN == 0) GO TO 9

!*
!           2.2   ENSURE A MINIMUM DISTANCE 50KM, THEN FINAL (250km) THINNING

  CALL THINNER(ILEN,RMIND_TOV,'STMCD',NSATEM,NSTMCD,-1,-1)
  CALL THINNER(ILEN,RFIND_TOV,'STMCD',NSATEM,NSTMCD,-1,-1)

!           2.3   PUT THE DB AWAY

  CALL PUTDB('THINN',7,ILEN,INFO,0,ZINFO,0)

ENDIF


!*
!     ------------------------------------------------------------------

!        7.       RETURN
!                 ------
9 CONTINUE
RETURN
END SUBROUTINE THINN
