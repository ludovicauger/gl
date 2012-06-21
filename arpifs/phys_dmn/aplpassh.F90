!OPTIONS XOPT(NOEVAL)
! -------------------------------------------------------------
SUBROUTINE APLPASSH (KIDIA,KFDIA,KLON,KLEV,&
! -------------------------------------------------------------
! - INPUT 
                     &PAPRS, PQ,&
                     &PSNS, PTS, PWS, PITM, PVEG, &
! - OUTPUT
                     &PQS)

!**** *APLPASSH* - COMPUTATION OF SURFACE SPECIFIC HUMIDITY


!    Subject.
!    --------
!    - COMPUTATION OF SURFACE SPECIFIC HUMIDITY FOR SIMPLIFIED
!      PHYSICAL PARAMETRIZATION

!**  Interface.
!    ----------
!     *CALL APLPASSH*

! --------------------------------------------------------------

! -   INPUT ARGUMENTS.
!     ----------------

! - DIMENSIONAL PARAMETERS.

! KIDIA,KFDIA : START/END OF HORIZONTAL LOOP (IST, IEND IN *CPG*).
! KLON  : HORIZONTAL DIMENSION               (NPROMA IN *CPG*).


! - THE NAMES OF THE PHYSICAL VARIABLES.

! - 2D (0:KLEV)

! PAPRS    : PRESSURE ON HALF-LEVELS.

! - 2D (1:KLEV)

! PQ       : SPECIFIC HUMIDITY OF WATER VAPOUR.

! - 1D (PROGNOSTIC QUANTITIES).


! PSNS       : MASS OF SNOW PER UNIT SURFACE.
! PTS        : SURFACE LAYER TEMPERATURE.
! PWS        : SURFACE LAYER WATER CONTENT.

! - 1D (GEOGRAPHICAL DISTRIBUTION) .

! PITM       : LAND/SEA MASK.
! PVEG       : FRACTIONAL COVER BY VEGETATION.

!-----------------------------------------------------------------------

! -  OUTPUT ARGUMENTS.
!    -----------------

! - 1D

! PQS        : SURFACE SPECIFIC HUMIDITY

!-----------------------------------------------------------------------

! -   IMPLICIT ARGUMENTS.
!     ---------------------

! COMMON/YOMLUN /: UNITE NULOUT.
! COMMON/YOMCST /: UNIVERSAL CONSTANTS.
! COMDECK/FCTTRM/: THERMODYNAMICAL FUNCTIONS.
! COMMON/YOMPHY /: LOGICAL INDICATORS.
! COMMON/YOMPHY0, YOMPHY1, YOMPHY2, YOMPHY3/:
!       PHYSICAL CONSTANTS   (USED WITHIN METEO-FRANCE PHYSICS)
!       ( TEMPORARILY DIMENSIONLESS VERTICAL COORDINATE /YOMGEM/).

!-----------------------------------------------------------------------

!     Externes.
!     ---------

!     Methode.
!     --------
!     - SATURATION CALCULATION WITH CALL TO DEFINED FUNCTIONS.
!     - COMPUTATIONS CONCERNING SURFACE HUMIDITY

!     Author.
!     -------
!     96-01-18  - M. Janiskova

!     Modifications.
!     --------------


!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMPHY   , ONLY : LNEIGE
USE YOMCST   , ONLY : RPI      ,RV       ,RCPV     ,RETV     ,&
            &RCW      ,RCS      ,RLVTT    ,RLSTT    ,RTT      ,&
            &RALPW    ,RBETW    ,RGAMW    ,RALPS    ,RBETS    ,&
            &RGAMS    ,RALPD    ,RBETD    ,RGAMD
USE YOMPHY1  , ONLY : WCRIN    ,WSMX


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON


!     ------------------------------------------------------------------


!*
!     ------------------------------------------------------------------
!     DECLARATION OF THE ARGUMENTS

REAL_B :: PAPRS(KLON,0:KLEV)
REAL_B :: PQ (KLON,KLEV)

REAL_B :: PTS(KLON) ,PSNS(KLON)  ,PQS(KLON),&
     &PWS(KLON) ,PITM(KLON)  ,PVEG(KLON)

! - TEMPORARY 1D FIELD

! ZDELT     : ONE FOR SATURATION CALCULATION FOR ICE, ZERO OTHERWISE.
! ZESP      : SATURATION WATER VAPOUR PRESSURE OVER PRESSURE.
! ZQSATS    : SPECIFIC HUMIDITY OF SATURATION AT THE SURFACE.
! ZWSMX     : MAXIMUM CONTENT OF THE SURFACE RESERVOIR.

REAL_B :: ZNEIJ(KLON), ZDELT(KLON), ZESP(KLON), ZQSATS(KLON),&
     &ZHU(KLON) , ZHQ(KLON)  , ZWSMX(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLON

!     LOCAL REAL SCALARS
REAL_B :: ZDEW, ZEW


!     ------------------------------------------------------------------
#include "fcttrm.h"


!     -------------------------------------------------------------------
!      - COMPUTATION OF SURFACE SPECIFIC HUMIDITY
!     -------------------------------------------------------------------
DO JLON=KIDIA,KFDIA

!     SETTING TO A CONSTANT VALUE THE MAXIMUM CONTENT OF THE
!     SURFACE WATER RESERVOIR (HYPER-SIMPLIFIED SOIL PHYSICS).

  ZWSMX(JLON)=WSMX

!     COMPUTATIONS CONCERNING THE PRESENCE OR ABSENCE OF SNOW ON GROUND.


  IF (LNEIGE) THEN
    ZDELT(JLON)=MAX(_ZERO_,SIGN(_ONE_,RTT-PTS(JLON)))
    ZNEIJ(JLON)=PITM(JLON)*PSNS(JLON)/(PSNS(JLON)+WCRIN)
  ELSE
    ZDELT(JLON)=_ZERO_
    ZNEIJ(JLON)=_ZERO_
  ENDIF


!     SATURATION CALCULATION WITH CALL TO DEFINED FUNCTIONS.

  ZEW= FOEW (PTS(JLON),ZDELT(JLON))
  ZESP(JLON)=ZEW/PAPRS(JLON,KLEV)

  ZQSATS(JLON)= FOQS (ZESP(JLON))


!     COMPUTATIONS CONCERNING SURFACE HUMIDITY.

  ZHU(JLON)=_ONE_+PITM(JLON)*(_ONE_-ZNEIJ(JLON))*(_HALF_*(_ONE_-COS(RPI &
   &*PWS(JLON)/ZWSMX(JLON)))-_ONE_)
  ZHQ(JLON)=(_ONE_-ZHU(JLON))*PVEG(JLON)

  ZDEW=MAX(_ZERO_,SIGN(_ONE_,PQ(JLON,KLEV)-ZQSATS(JLON)))

  ZHU(JLON)=ZHU(JLON)+ZDEW*ZHQ(JLON)
  ZHQ(JLON)=ZHQ(JLON)-ZDEW*ZHQ(JLON)
  PQS(JLON)=ZHU(JLON)*ZQSATS(JLON)+ZHQ(JLON)*PQ(JLON,KLEV)

ENDDO

!*
RETURN
END SUBROUTINE APLPASSH




