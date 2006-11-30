SUBROUTINE CLDPP ( KIDIA  , KFDIA , KLON   , KTDIA  , KLEV,&
 & PAPHM1 , PA    , PL     , PI,&
 & PCC    , PCH   , PCL    , PCM    , PCT,&
 & PCLC   , PQIWP , PQLWP )  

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOECLD   , ONLY : RETAHB   ,RETAMB   ,REPSEC
USE YOERDI   , ONLY : REPCLC

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KTDIA ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHM1(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PA(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PL(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCC(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCH(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCL(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCM(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCT(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLC(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQIWP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQLWP(KLON,KLEV) 
!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------

INTEGER(KIND=JPIM) :: JK, JL

LOGICAL :: LLH, LLL, LLM

REAL(KIND=JPRB) :: ZZETA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     -----------------------------------------------------------------

!*         1.     SET LEVEL BOUNDARIES FOR CLOUD TYPES
!                 AND INITIALIZE
!                 ------------------------------------

IF (LHOOK) CALL DR_HOOK('CLDPP',0,ZHOOK_HANDLE)
DO JL=KIDIA,KFDIA
  PCLC(JL,1)=MIN(MAX(PA(JL,1),REPCLC),1.0_JPRB-REPCLC)
  PCT(JL)=1.0_JPRB-PCLC(JL,1)
  PCH(JL)=1.0_JPRB-PCLC(JL,1)
  PCM(JL)=1.0_JPRB
  PCL(JL)=1.0_JPRB
  PCC(JL)=0.0_JPRB
ENDDO

!          2.     CALCULATE LIQUID WATER PATH, CLOUD WATER AND
!                 ICE CONTENT AND CLOUD FRACTIONS
!                 -----------------------------------------------

DO JK=2,KLEV
  DO JL=KIDIA,KFDIA
    PCLC(JL,JK)=MIN(MAX(PA(JL,JK),REPCLC),1.0_JPRB-REPCLC)
    ZZETA=PAPHM1(JL,JK)/PAPHM1(JL,KLEV+1)
    LLL=ZZETA > RETAMB
    LLM=ZZETA <= RETAMB.AND.ZZETA >= RETAHB
    LLH=ZZETA < RETAHB
    IF(PA(JL,JK-1) < 1.0_JPRB-REPSEC) THEN
      PCT(JL)=PCT(JL)*(1.0_JPRB-MAX(PA(JL,JK),PA(JL,JK-1)))&
       & /(1.0_JPRB-MIN(PA(JL,JK-1),1.0_JPRB-REPSEC))  

      IF(LLH)&
       & PCH(JL)=PCH(JL)*(1.0_JPRB-MAX(PA(JL,JK),PA(JL,JK-1)))&
       & /(1.0_JPRB-MIN(PA(JL,JK-1),1.0_JPRB-REPSEC))  

      IF(LLM)&
       & PCM(JL)=PCM(JL)*(1.0_JPRB-MAX(PA(JL,JK),PA(JL,JK-1)))     &
       & /(1.0_JPRB-MIN(PA(JL,JK-1),1.0_JPRB-REPSEC))  

      IF(LLL)&
       & PCL(JL)=PCL(JL)*(1.0_JPRB-MAX(PA(JL,JK),PA(JL,JK-1)))    &
       & /(1.0_JPRB-MIN(PA(JL,JK-1),1.0_JPRB-REPSEC))  
    ENDIF
  ENDDO
ENDDO

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    IF(PCLC(JL,JK) > REPCLC) THEN
      PQLWP(JL,JK)=PL(JL,JK)
      PQIWP(JL,JK)=PI(JL,JK)
    ELSE
      PQLWP(JL,JK)=0.0_JPRB
      PQIWP(JL,JK)=0.0_JPRB
    ENDIF
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  PCT(JL)=1.0_JPRB-PCT(JL)
  PCH(JL)=1.0_JPRB-PCH(JL)
  PCM(JL)=1.0_JPRB-PCM(JL)
  PCL(JL)=1.0_JPRB-PCL(JL)
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CLDPP',1,ZHOOK_HANDLE)
END SUBROUTINE CLDPP
