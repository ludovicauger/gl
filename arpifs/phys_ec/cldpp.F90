SUBROUTINE CLDPP ( KIDIA  , KFDIA , KLON   , KTDIA  , KLEV &
                 &, PAPHM1 , PA    , PL     , PI    &
                 &, PCC    , PCH   , PCL    , PCM    , PCT &
                 &, PCLC   , PQIWP , PQLWP )

!**** *CLDPP*  - COMPUTES CLOUD COVER AND LIQUID WATER PATH

!     PURPOSE.
!     --------
!         THIS ROUTINE COMPUTES CLOUD AMOUNTS FOR THE POSTPROCESSING
!         AND LIQUID WATER PATH, CLOUD WATER AND CLOUD ICE CONTENTS
!         REQUIRED BY THE RADIATION SCHEME FOR THE COMPUTATION 
!         OF THE FLUXES. INPUT ARE THE LIQUID WATER CONTENT AND CLOUD 
!         FRACTION CALCULATED IN CLOUDSC IN THE PREVIOUS TIME STEP

!**   INTERFACE.
!     ----------
!              *CLDPP* IS CALLED FROM *CALLPAR*

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
!     ==== OUTPUTS ===

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS

!     INPUT PARAMETERS (REAL)

!    *PAPRSM1*      PRESSURE ON HALF-LEVELS (T-1)                  PA
!    *PA*           FRACTIONAL CLOUD COVER (T-1)
!    *PL*           LIQUID WATER CONTENT (T-1) (IN GRID VOLUME)   KG/KG
!    *PI*           ICE WATER CONTENT (T-1) (IN GRID VOLUME)      KG/KG

!     OUTPUT PARAMETERS (REAL)

!     FOR POSTPROCESSING:

!    *PCC*          CONVECTIVE CLOUD COVER (0. AT THE MOMENT)
!    *PHC*          CLOUD COVER HIGH CLOUDS
!    *PLC*          CLOUD COVER LOW CLOUDS
!    *PLM*          CLOUD COVER MID-LEVEL CLOUDS
!    *PTT*          TOTAL CLOUD COVER

!     FOR RADIATION:

!    *PCLC*         FRACTIONAL CLOUD COVER
!    *PQIWP*        CLOUD ICE CONTENT                             KG/KG
!    *PQLWP*        CLOUD WATER CONTENT                           KG/KG

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE "I.F.S"

!     AUTHOR.
!     -------
!     CH. JAKOB         *ECMWF*       94-01-27

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOECLD   , ONLY : RETAHB   ,RETAMB   ,REPSEC
USE YOERDI   , ONLY : REPCLC


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KTDIA



!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------


REAL_B ::    PAPHM1(KLON,KLEV+1),     PI(KLON,KLEV),&
        &PA(KLON,KLEV),           PL(KLON,KLEV)

REAL_B ::    PCT(KLON),&
        &PQIWP(KLON,KLEV),        PQLWP(KLON,KLEV),&
        &PCC(KLON),               PCM(KLON),&
        &PCH(KLON),               PCL(KLON),&
        &PCLC(KLON,KLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JK, JL

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLH, LLL, LLM

!     LOCAL REAL SCALARS
REAL_B :: ZZETA


!     -----------------------------------------------------------------


!*         1.     SET LEVEL BOUNDARIES FOR CLOUD TYPES
!                 AND INITIALIZE
!                 ------------------------------------


DO JL=KIDIA,KFDIA
  PCLC(JL,1)=MIN(MAX(PA(JL,1),REPCLC),_ONE_-REPCLC)
  PCT(JL)=_ONE_-PCLC(JL,1)
  PCH(JL)=_ONE_-PCLC(JL,1)
  PCM(JL)=_ONE_
  PCL(JL)=_ONE_
  PCC(JL)=_ZERO_
ENDDO


!          2.     CALCULATE LIQUID WATER PATH, CLOUD WATER AND
!                 ICE CONTENT AND CLOUD FRACTIONS
!                 -----------------------------------------------


DO JK=2,KLEV
  DO JL=KIDIA,KFDIA
    PCLC(JL,JK)=MIN(MAX(PA(JL,JK),REPCLC),_ONE_-REPCLC)
    ZZETA=PAPHM1(JL,JK)/PAPHM1(JL,KLEV+1)
    LLL=ZZETA > RETAMB
    LLM=ZZETA <= RETAMB.AND.ZZETA >= RETAHB
    LLH=ZZETA < RETAHB
    IF(PA(JL,JK-1) < _ONE_-REPSEC) THEN
      PCT(JL)=PCT(JL)*(_ONE_-MAX(PA(JL,JK),PA(JL,JK-1)))&
       &/(_ONE_-MIN(PA(JL,JK-1),_ONE_-REPSEC))

      IF(LLH)&
       &PCH(JL)=PCH(JL)*(_ONE_-MAX(PA(JL,JK),PA(JL,JK-1)))&
       &/(_ONE_-MIN(PA(JL,JK-1),_ONE_-REPSEC))

      IF(LLM)&
       &PCM(JL)=PCM(JL)*(_ONE_-MAX(PA(JL,JK),PA(JL,JK-1)))     &
       &/(_ONE_-MIN(PA(JL,JK-1),_ONE_-REPSEC))

      IF(LLL)&
       &PCL(JL)=PCL(JL)*(_ONE_-MAX(PA(JL,JK),PA(JL,JK-1)))    &
       &/(_ONE_-MIN(PA(JL,JK-1),_ONE_-REPSEC))
    ENDIF
  ENDDO
ENDDO

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    IF(PCLC(JL,JK) > REPCLC) THEN
      PQLWP(JL,JK)=PL(JL,JK)
      PQIWP(JL,JK)=PI(JL,JK)
    ELSE
      PQLWP(JL,JK)=_ZERO_
      PQIWP(JL,JK)=_ZERO_
    ENDIF
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  PCT(JL)=_ONE_-PCT(JL)
  PCH(JL)=_ONE_-PCH(JL)
  PCM(JL)=_ONE_-PCM(JL)
  PCL(JL)=_ONE_-PCL(JL)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CLDPP
