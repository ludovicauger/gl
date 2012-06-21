SUBROUTINE SRFENE(&
  &KIDIA  , KFDIA  , KLON  , KLEVS,&
  &LDLAND , LDSICE ,&
  &PTSAM1M, PCVL , PCVH ,&
  &PENES)

!**** *SRFENE* - COMPUTES SOIL ENERGY FOR EACH LAYER.

!     Original  P.VITERBO      E.C.M.W.F.     26/03/96
!     Modified  P.VITERBO  99-03-26   Tiling of the land surface

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE SOIL ENERGY
!          IN THE SOIL, AVOIDING DELICATE SNOW SITUATIONS. APPARENT
!          STANDS FOR THE FACT THAT THE EFFECTS OF FREEZING AND MELTING
!          OF WATER IN THE SOIL ARE TAKEN INTO ACCOUNT.

!**   INTERFACE.
!     ----------

!          *SRFENE* IS CALLED FROM DIAGNOSTIC (DDH) ROUTINES.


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
!    *PCVL*         LOW VEGETATION COVER  (CORRECTED)              (0-1)
!    *PCVH*         HIGH VEGETATION COVER (CORRECTED)              (0-1)


!     OUTPUT PARAMETERS:

!    *PENES*      SOIL VOLUMETRIC ENERGY                         J/M**3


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


LOGICAL LDLAND(KLON)   ,LDSICE(KLON)
REAL_B :: PTSAM1M(KLON,KLEVS)
REAL_B :: PCVL(KLON)        ,PCVH(KLON)
REAL_B :: PENES(KLON,KLEVS)

REAL_B :: ZF(KLON,KLEVS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JK, JL

!     LOCAL REAL SCALARS
REAL_B :: ZD1, ZD2, ZD3, ZD4, ZRCSICE, ZWA


!     ------------------------------------------------------------------

!*         1.    SET UP SOME CONSTANTS.
!                --- -- ---- ----------


!*               PHYSICAL CONSTANTS.
!                -------- ----------

ZD1=RDAT(1)
ZD2=RDAT(2)
ZD3=RDAT(3)
ZD4=RDAT(4)
ZRCSICE=RRCSICE

!     ------------------------------------------------------------------

!*         2. CONTRIBUTION TO APPARENT ENERGY.
!             --------------------------------

!          CONTRIBUTION TO APPARENT ENERGY, TAKING INTO ACCOUNT
!          FREEZING/MELTING OF SOIL WATER.

DO JK=1,KLEVS
  DO JL=KIDIA,KFDIA
    IF (LDLAND(JL)) THEN

!     NOTE: FUNCTION F(T). THE FUNCTION DFDT IN ROUTINE SRFRCG HAS
!           TO BE D/DT (F(T))

      IF(PTSAM1M(JL,JK) < RTF1.AND.PTSAM1M(JL,JK) > RTF2) THEN
        ZF(JL,JK)=_HALF_*(_ONE_-SIN(RTF4*(PTSAM1M(JL,JK)-RTF3)))
      ELSEIF (PTSAM1M(JL,JK) <= RTF2) THEN
        ZF(JL,JK)=_ONE_
      ELSE
        ZF(JL,JK)=_ZERO_
      ENDIF
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*         3. COMPUTE ENERGY.
!             ---------------


!          APPARENT SOIL ENERGY, TAKING INTO ACCOUNT FREEZING/
!          MELTING OF SOIL WATER. NOTHING IS DONE TO THE FIRST LAYER
!          IN THE PRESENCE OF A SIGNIFICANT AMOUNT OF SNOW, BECAUSE OF
!          THE MIXED THERMAL NATURE OF THE SOIL. 

DO JL=KIDIA,KFDIA

!          SOIL THERMAL COEFFICIENTS MODIFIED WHEN SNOW COVERS
!          THE GROUND AND IS PARTIALLY MASKED BY THE VEGETATION.

  IF (LDLAND(JL)) THEN
    ZWA=(PCVL(JL)+PCVH(JL))*RWCAP/RDAW(1)
    PENES(JL,1)=RRCSOIL*PTSAM1M(JL,1)
    PENES(JL,1)=PENES(JL,1)-RLMLT*RHOH2O*ZWA*ZF(JL,1)
    PENES(JL,2)=RRCSOIL*PTSAM1M(JL,2)
    PENES(JL,2)=PENES(JL,2)-RLMLT*RHOH2O*ZWA*ZF(JL,2)
    PENES(JL,3)=RRCSOIL*PTSAM1M(JL,3)
    PENES(JL,3)=PENES(JL,3)-RLMLT*RHOH2O*ZWA*ZF(JL,3)
    PENES(JL,4)=RRCSOIL*PTSAM1M(JL,4)
    PENES(JL,4)=PENES(JL,4)-RLMLT*RHOH2O*ZWA*ZF(JL,4)

!          SEA ICE POINTS

  ELSEIF (LDSICE(JL)) THEN
    PENES(JL,1)=ZRCSICE*PTSAM1M(JL,1)
    PENES(JL,2)=_ZERO_
    PENES(JL,3)=_ZERO_
    PENES(JL,4)=_ZERO_

!          SEA POINTS

  ELSE
    PENES(JL,1)=_ZERO_
    PENES(JL,2)=_ZERO_
    PENES(JL,3)=_ZERO_
    PENES(JL,4)=_ZERO_
  ENDIF
ENDDO

RETURN
END SUBROUTINE SRFENE
