SUBROUTINE CLDPPTL ( KIDIA , KFDIA  , KLON   , KTDIA  , KLEV,&
 & PA5   , PL5    , PI5,&
 & PCLC5  , PQIWP5 , PQLWP5,&
 & PA     , PL     , PI,&
 & PCLC   , PQIWP  , PQLWP  )  

!**** *CLDPPTL*  - COMPUTES CLOUD COVER AND LIQUID WATER PATH
!                  (tangent linear)

!     PURPOSE.
!     --------
!         THIS ROUTINE COMPUTES LIQUID WATER PATH, CLOUD WATER AND 
!         CLOUD ICE CONTENTS REQUIRED BY THE RADIATION SCHEME FOR 
!         THE COMPUTATION OF THE FLUXES. INPUT ARE THE LIQUID WATER 
!         CONTENT AND CLOUD  FRACTION CALCULATED IN CLOUDSTTL IN 
!         THE PREVIOUS TIME STEP

!**   INTERFACE.
!     ----------
!              *CLDPPTL* IS CALLED FROM *CALLPARTL*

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

!    *PAPRSM15*  PRESSURE ON HALF-LEVELS (T-1)               (Trajectory)
!    *PA5*       FRACTIONAL CLOUD COVER (T-1)                (Trajectory)
!    *PL5*       LIQUID WATER CONTENT (T-1) (IN GRID VOLUME) (Trajectory)
!    *PI5*       ICE WATER CONTENT (T-1) (IN GRID VOLUME)    (Trajectory)
!    *PAPRSM1*   PRESSURE ON HALF-LEVELS (T-1)                  PA
!    *PA*        FRACTIONAL CLOUD COVER (T-1)
!    *PL*        LIQUID WATER CONTENT (T-1) (IN GRID VOLUME)   KG/KG
!    *PI*        ICE WATER CONTENT (T-1) (IN GRID VOLUME)      KG/KG

!     OUTPUT PARAMETERS (REAL)

!     FOR RADIATION:

!    *PCLC5*     FRACTIONAL CLOUD COVER                  (Trajectory)  
!    *PQIWP5*    CLOUD ICE CONTENT                       (Trajectory)       
!    *PQLWP5*    CLOUD WATER CONTENT                     (Trajectory)      
!    *PCLC*      FRACTIONAL CLOUD COVER
!    *PQIWP*     CLOUD ICE CONTENT                             KG/KG
!    *PQLWP*     CLOUD WATER CONTENT                           KG/KG

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!     AUTHOR.
!     -------
!     M. Janiskova         *ECMWF*       2002-11-01

!     MODIFICATIONS.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOERDI   , ONLY : REPCLC

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KTDIA ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PA5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PL5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLC5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQIWP5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQLWP5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PA(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PL(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLC(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQIWP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQLWP(KLON,KLEV) 
!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------

INTEGER(KIND=JPIM) :: JK, JL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CLDPPTL',0,ZHOOK_HANDLE)
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    IF (PA5(JL,JK) <= REPCLC) THEN
      PA (JL,JK) = 0.0_JPRB
      PA5(JL,JK) = REPCLC
    ENDIF
    IF (PA5(JL,JK) > (1.0_JPRB-REPCLC)) THEN
      PCLC (JL,JK) = 0.0_JPRB
      PCLC5(JL,JK) = 1.0_JPRB-REPCLC
    ELSE
      PCLC (JL,JK) = PA (JL,JK)
      PCLC5(JL,JK) = PA5(JL,JK)
    ENDIF
  ENDDO
ENDDO

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    IF(PCLC5(JL,JK) > REPCLC) THEN
      PQLWP (JL,JK) = PL (JL,JK)
      PQLWP5(JL,JK) = PL5(JL,JK)
      PQIWP (JL,JK) = PI (JL,JK)
      PQIWP5(JL,JK) = PI5(JL,JK)
    ELSE
      PQLWP (JL,JK) = 0.0_JPRB
      PQLWP5(JL,JK) = 0.0_JPRB
      PQIWP (JL,JK) = 0.0_JPRB
      PQIWP5(JL,JK) = 0.0_JPRB
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CLDPPTL',1,ZHOOK_HANDLE)
END SUBROUTINE CLDPPTL
