SUBROUTINE SRFRCG(&
  &KIDIA  , KFDIA  , KLON     , KLEVS ,&
  &LDLAND , LDSICE ,&
  &PTSAM1M, PCVL   , PCVH     ,&
  &PCTSA)

!**** *SRFT* - COMPUTES SOIL VOLUMETRIC HEAT CAPACITY.

!     Original    P.VITERBO      E.C.M.W.F.     14/10/93
!     Modified    P.VITERBO  99-03-26   Tiling of the land surface

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE APARENT VOLUMETRIC HEAT CAPACITY
!          IN THE SOIL, TAKING INTO ACCOUNT SNOW. APPARENT STANDS FOR
!          THE FACT THAT THE EFFECTS OF FREEZING AND MELTING OF WATER
!          IN THE SOIL ARE TAKEN INTO ACCOUNT.

!**   INTERFACE.
!     ----------

!          *SRFRCG* IS CALLED FROM *SRFT* AND DIAGNOSTIC (DDH) ROUTINES.


!     PARAMETER   DESCRIPTION                                    UNITS
!     ---------   -----------                                    -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*      START POINT
!    *KFDIA*      END POINT
!    *KLON*       NUMBER OF GRID POINTS PER PACKET
!    *KLEVS*      NUMBER OF SOIL LAYERS

!     INPUT PARAMETERS (LOGICAL):

!    *LDLAND*     LAND/SEA MASK (TRUE/FALSE)
!    *LDSICE*     SEA ICE MASK (.T. OVER SEA ICE)

!     INPUT PARAMETERS AT T-1 OR CONSTANT IN TIME (REAL):

!    *PTSAM1M*    SOIL TEMPERATURE                               K
!    *PCVL*       LOW VEGETATION COVER  (CORRECTED)              (0-1)
!    *PCVH*       HIGH VEGETATION COVER (CORRECTED)              (0-1)


!     OUTPUT PARAMETERS:

!    *PCTSA*      VOLUMETRIC HEAT CAPACITY                      J/K/M**3


!     METHOD.
!     -------

!          STRAIGHTFORWARD ONCE THE DEFINITION OF THE CONSTANTS IS
!     UNDERSTOOD. FOR THIS REFER TO DOCUMENTATION.

!     EXTERNALS.
!     ----------

!          NONE.

!     REFERENCE.
!     ----------

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RLMLT
USE YOETHF   , ONLY : RHOH2O
USE YOESOIL  , ONLY : RRCSOIL  ,RWCAP    ,RGH2O    ,RTF1     ,&
            &RTF2     ,RTF3     ,RTF4     ,RRCSICE  ,RDAT     ,RDAW


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEVS
INTEGER_M :: KLON




!*         0.1    DECLARATION OF GLOBAL VARIABLES.
!                 ----------- -- ------ ----------


LOGICAL LDLAND(KLON),LDSICE(KLON)
REAL_B :: PTSAM1M(KLON,KLEVS)
REAL_B :: PCVL(KLON),PCVH(KLON)
REAL_B :: PCTSA(KLON,KLEVS)

REAL_B :: ZDFDT(KLON,KLEVS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JK, JL

!     LOCAL REAL SCALARS
REAL_B :: ZD1, ZD2, ZD3, ZD4, ZGICE, ZRCSICE, ZSNOWI, ZWA


!     ------------------------------------------------------------------

!*         1.    SET UP SOME CONSTANTS.
!                --- -- ---- ----------


!*               PHYSICAL CONSTANTS.
!                -------- ----------

ZD1=RDAT(1)
ZD2=RDAT(2)
ZD3=RDAT(3)
ZD4=RDAT(4)
ZGICE=_HALF_*RGH2O
ZSNOWI=_ONE_/ZD1
ZRCSICE=RRCSICE

!     ------------------------------------------------------------------

!*         2. CONTRIBUTION TO APPARENT HEAT CAPACITY.
!             ---------------------------------------

!          CONTRIBUTION TO APPARENT HEAT CAPACITY, TAKING INTO ACCOUNT
!          FREEZING/MELTING OF SOIL WATER.


DO JK=1,KLEVS
  DO JL=KIDIA,KFDIA
    IF (LDLAND(JL)) THEN

!     NOTE: ZDFDT STANDS FOR D/DT OF THE FUNCTION F(T) IN THE
!           ROUTINE SRFENE

      IF(PTSAM1M(JL,JK) < RTF1.AND.PTSAM1M(JL,JK) > RTF2) THEN
        ZDFDT(JL,JK)=-_HALF_*RTF4*COS(RTF4*(PTSAM1M(JL,JK)-RTF3))
      ELSE
        ZDFDT(JL,JK)=_ZERO_
      ENDIF
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*         3. COMPUTE HEAT CAPACITIES.
!             ------------------------

DO JL=KIDIA,KFDIA

  IF (LDLAND(JL)) THEN

!          SOIL THERMAL COEFFICIENTS MODIFIED WHEN SNOW COVERS
!          THE GROUND AND IS PARTIALLY MASKED BY THE VEGETATION.

    ZWA=(PCVL(JL)+PCVH(JL))*RWCAP/RDAW(1)
    PCTSA(JL,1)=RRCSOIL-RLMLT*RHOH2O*ZWA*ZDFDT(JL,1)
    PCTSA(JL,2)=RRCSOIL-RLMLT*RHOH2O*ZWA*ZDFDT(JL,2)
    PCTSA(JL,3)=RRCSOIL-RLMLT*RHOH2O*ZWA*ZDFDT(JL,3)
    PCTSA(JL,4)=RRCSOIL-RLMLT*RHOH2O*ZWA*ZDFDT(JL,4)

!          SEA ICE POINTS

  ELSEIF (LDSICE(JL)) THEN
    PCTSA(JL,1)=ZRCSICE
    PCTSA(JL,2)=_ZERO_
    PCTSA(JL,3)=_ZERO_
    PCTSA(JL,4)=_ZERO_

!          SEA POINTS

  ELSE
    PCTSA(JL,1)=_ZERO_
    PCTSA(JL,2)=_ZERO_
    PCTSA(JL,3)=_ZERO_
    PCTSA(JL,4)=_ZERO_
  ENDIF
ENDDO

RETURN
END SUBROUTINE SRFRCG
