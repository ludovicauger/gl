SUBROUTINE CUENTRTL &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & KK,       KLWMIN,   KTYPE,    KCBOT,    KCTOP0,&
 & LDCUM,    LDWORK,&
 & PTENH5,   PQENH5,   PQSEN5,   PAPH5,    PGEOH5,&
 & PMFU5,    PENTR5,&
 & PCBASE5,  PDMFEN5,  PDMFDE5,&
 & PTENH,    PQENH,    PQSEN,    PAPH,     PGEOH,&
 & PMFU,     PENTR,&
 & PCBASE,   PDMFEN,   PDMFDE )  

!          J.F. MAHFOUF      E.C.M.W.F.     06/12/96

!          Adapted from

!          M.TIEDTKE         E.C.M.W.F.     12/89

!          PURPOSE.
!          --------
!          THIS ROUTINE CALCULATES ENTRAINMENT/DETRAINMENT RATES
!          FOR UPDRAFTS IN CUMULUS PARAMETERIZATION

!          INTERFACE
!          ---------

!          THIS ROUTINE IS CALLED FROM *CUASCTL*.
!          INPUT ARE ENVIRONMENTAL VALUES T,Q ETC
!          AND UPDRAFT VALUES T,Q ETC
!          IT RETURNS ENTRAINMENT/DETRAINMENT RATES

!          METHOD.
!          --------
!          M. TIEDTKE (1989)

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KK*           CURRENT LEVEL
!    *KLWMIN*       LEVEL OF MAXIMUM VERTICAL VELOCITY
!    *KTYPE*        TYPE OF CONVECTION
!                       1 = PENETRATIVE CONVECTION
!                       2 = SHALLOW CONVECTION
!                       3 = MIDLEVEL CONVECTION
!    *KCBOT*        CLOUD BASE LEVEL
!    *KCTOP0*       FIRST GUESS OF CLOUD TOP LEVEL

!    INPUT PARAMETERS (LOGICAL):

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS

!    INPUT PARAMETERS (REAL):

!    *PTENH5*       ENV. TEMPERATURE (T+1) ON HALF LEVELS      (Trajectory) 
!    *PQENH5*       ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS   (Trajectory) 
!    *PQSEN5*       SATURATION SPEC. HUMIDITY                  (Trajectory) 
!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS        (Trajectory) 
!    *PGEOH5*       PROVISIONAL GEOPOTENTIAL ON HALF LEVELS    (Trajectory) 
!    *PMFU5*        MASSFLUX IN UPDRAFTS                       (Trajectory) 
!    *PENTR5*       FRACTIONAL MASS ENTRAINMENT RATE           (Trajectory) 

!    *PTENH*        ENV. TEMPERATURE (T+1) ON HALF LEVELS         K
!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS    KG/KG
!    *PQSEN*        SATURATION SPEC. HUMIDITY                   KG/(KG S)
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS          PA
!    *PGEOH*        PROVISIONAL GEOPOTENTIAL ON HALF LEVELS     M2/S2
!    *PMFU*         MASSFLUX IN UPDRAFTS                        KG/(M2*S)
!    *PENTR*        FRACTIONAL MASS ENTRAINMENT RATE             1/M

!    OUTPUT PARAMETERS (REAL):

!    *PCBASE5*      PRESSURE AT CLOUD BASE                     (Trajectory)
!    *PDMFEN5*      ENTRAINMENT RATE                           (Trajectory)
!    *PDMFDE5*      DETRAINMENT RATE                           (Trajectory)

!    *PCBASE*       PRESSURE AT CLOUD BASE                       PA
!    *PDMFEN*       ENTRAINMENT RATE                            KG/(M2*S)
!    *PDMFDE*       DETRAINMENT RATE                            KG/(M2*S)

!          EXTERNALS
!          ---------
!          NONE

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KTDIA ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KK 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLWMIN(KLON) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYPE(KLON) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCBOT(KLON) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCTOP0(KLON) 
LOGICAL           ,INTENT(IN)    :: LDCUM(KLON) 
LOGICAL           ,INTENT(IN)    :: LDWORK 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENH5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQENH5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQSEN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH5(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOH5(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PENTR5(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCBASE5(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDMFEN5(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDMFDE5(KLON) 
REAL(KIND=JPRB)                  :: PTENH(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PQENH(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PQSEN(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PAPH(KLON,KLEV+1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGEOH(KLON,KLEV+1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMFU(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PENTR(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PCBASE(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PDMFEN(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PDMFDE(KLON) ! Argument NOT used

LOGICAL ::  LLO1

INTEGER(KIND=JPIM) :: JL, IK1

REAL(KIND=JPRB) :: ZDZ5, ZENTR5, ZENTR25, ZRG5
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

!*    1.           CALCULATE ENTRAINMENT AND DETRAINMENT RATES
!                  -------------------------------------------

IF (LHOOK) CALL DR_HOOK('CUENTRTL',0,ZHOOK_HANDLE)
IF(LDWORK) THEN

  ZRG5=1.0_JPRB/RG
  DO JL=KIDIA,KFDIA
    PDMFEN5(JL)=0.0_JPRB
    PDMFDE5(JL)=0.0_JPRB
    IF (LDCUM(JL)) THEN
      IK1=max(1,KCBOT(JL))
      PCBASE5(JL)=PAPH5(JL,IK1)
    ENDIF
  ENDDO

!*    1.1          SPECIFY ENTRAINMENT RATES
!                  -------------------------

  DO JL=KIDIA,KFDIA
    IF(LDCUM(JL)) THEN
      ZDZ5=(PGEOH5(JL,KK)-PGEOH5(JL,KK+1))*ZRG5
      ZENTR5=PENTR5(JL)*PMFU5(JL,KK+1)*ZDZ5
      LLO1=KK < KCBOT(JL)
      IF(LLO1) THEN
        PDMFDE5(JL)=ZENTR5
        PDMFEN5(JL)=ZENTR5

        IK1=MAX(1,KCBOT(JL))
        ZENTR25=PQSEN5(JL,KK)/PQSEN5(JL,IK1)
        ZENTR25=MIN(1.0_JPRB,ZENTR25)
        ZENTR25=4.0_JPRB*ZENTR25**2

        PDMFEN5(JL)=PDMFEN5(JL)*ZENTR25
        PDMFDE5(JL)=PDMFDE5(JL)*1.2_JPRB
      ENDIF
    ENDIF
  ENDDO

ENDIF

IF (LHOOK) CALL DR_HOOK('CUENTRTL',1,ZHOOK_HANDLE)
END SUBROUTINE CUENTRTL
