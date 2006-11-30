SUBROUTINE CUENTRTL &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & KK,       KLWMIN,   KTYPE,    KCBOT,    KCTOP0,&
 & LDCUM,    LDWORK,&
 & PTENH5,   PQENH5,   PTENQ5,   PAPH5,    PAP5,&
 & PMFU5,    PENTR5,&
 & PCBASE5,  PDMFEN5,  PDMFDE5,&
 & PTENH,    PQENH,    PTENQ,    PAPH,     PAP,&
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
!    *PTENQ5*       MOISTURE TENDENCY                          (Trajectory) 
!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS        (Trajectory) 
!    *PAP5*         PROVISIONAL PRESSURE ON FULL LEVELS        (Trajectory) 
!    *PMFU5*        MASSFLUX IN UPDRAFTS                       (Trajectory) 
!    *PENTR5*       FRACTIONAL MASS ENTRAINMENT RATE           (Trajectory) 

!    *PTENH*        ENV. TEMPERATURE (T+1) ON HALF LEVELS         K
!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS    KG/KG
!    *PTENQ*        MOISTURE TENDENCY                           KG/(KG S)
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS          PA
!    *PAP*          PROVISIONAL PRESSURE ON FULL LEVELS          PA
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

USE YOMCST   , ONLY : RG       ,RD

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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENQ5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH5(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAP5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PENTR5(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCBASE5(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDMFEN5(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDMFDE5(KLON) 
REAL(KIND=JPRB)                  :: PTENH(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PQENH(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PTENQ(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PAPH(KLON,KLEV+1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PAP(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMFU(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PENTR(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PCBASE(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PDMFEN(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PDMFDE(KLON) ! Argument NOT used
REAL(KIND=JPRB) ::     ZRHO5(KLON),            ZPTOP5(KLON)

LOGICAL ::  LLO1,LLO2

INTEGER(KIND=JPIM) :: IKLWMIN, JL, IK1,IK2

REAL(KIND=JPRB) :: Z1S5, Z2S5, ZDPRHO5, ZENTR5, ZPMID5
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

!*    1.           CALCULATE ENTRAINMENT AND DETRAINMENT RATES
!                  -------------------------------------------

IF (LHOOK) CALL DR_HOOK('CUENTRTL',0,ZHOOK_HANDLE)
IF(LDWORK) THEN

  DO JL=KIDIA,KFDIA
    PDMFEN5(JL)=0.0_JPRB
    PDMFDE5(JL)=0.0_JPRB
    ZRHO5(JL)=PAPH5(JL,KK+1)/(RD*PTENH5(JL,KK+1))
    IK1=max(1,KCBOT(JL))
    IK2=max(1,KCTOP0(JL))
    PCBASE5(JL)=PAPH5(JL,IK1)
    ZPTOP5(JL)=PAPH5(JL,IK2)
  ENDDO

!*    1.1          SPECIFY ENTRAINMENT RATES FOR SHALLOW CLOUDS
!                  --------------------------------------------

!*    1.2          SPECIFY ENTRAINMENT RATES FOR DEEP CLOUDS
!                  -----------------------------------------

  DO JL=KIDIA,KFDIA
    IF(LDCUM(JL)) THEN
      ZDPRHO5=(PAPH5(JL,KK+1)-PAPH5(JL,KK))/(RG*ZRHO5(JL))
      ZENTR5=PENTR5(JL)*PMFU5(JL,KK+1)*ZDPRHO5
      LLO1=KK < KCBOT(JL)
      IF(LLO1) PDMFDE5(JL)=ZENTR5
      ZPMID5=0.5_JPRB*(PCBASE5(JL)+ZPTOP5(JL))
      LLO2=LLO1.AND.KTYPE(JL) == 2.AND.&
       & (PCBASE5(JL)-PAPH5(JL,KK) < 0.2E5_JPRB.OR.&
       & PAPH5(JL,KK) > ZPMID5)  
      IF(LLO2) PDMFEN5(JL)=ZENTR5
      IKLWMIN=MAX(KLWMIN(JL),KCTOP0(JL)+2)
      LLO2=LLO1.AND.(KTYPE(JL) == 1.OR.KTYPE(JL) == 3).AND.&
       & (KK >= IKLWMIN.OR.PAP5(JL,KK) > ZPMID5)  
      IF(LLO2) PDMFEN5(JL)=ZENTR5
      LLO1=PDMFEN5(JL) > 0.0_JPRB.AND.(KTYPE(JL) == 1.OR.KTYPE(JL) == 2)
      IF(LLO1) THEN
!jfm            ZENTR5=ZENTR5*
!jfm     1        (1.+3.*(1.-MIN(1.,(PCBASE5(JL)-PAP5(JL,KK))/1.5E4)))
!jfm            PDMFEN5(JL)=PDMFEN5(JL)*
!jfm     1        (1.+3.*(1.-MIN(1.,(PCBASE5(JL)-PAP5(JL,KK))/1.5E4)))
!jfm            PDMFDE5(JL)=PDMFDE5(JL)*
!jfm     1        (1.+3.*(1.-MIN(1.,(PCBASE5(JL)-PAP5(JL,KK))/1.5E4)))
        IF ((PCBASE5(JL)-PAP5(JL,KK))/1.5E4_JPRB < 1.0_JPRB) THEN
          Z1S5 = 1.0_JPRB+ 3._JPRB*(1.0_JPRB-(PCBASE5(JL)-PAP5(JL,KK))/1.5E4_JPRB)
        ELSE
          Z1S5 = 1.0_JPRB
        ENDIF
        ZENTR5=ZENTR5*Z1S5
        PDMFEN5(JL)=PDMFEN5(JL)*Z1S5
        PDMFDE5(JL)=PDMFDE5(JL)*Z1S5
      ENDIF
      IF(LLO2.AND.PQENH5(JL,KK+1) > 1.E-5_JPRB)THEN
!jfm         IF(LLO2.AND.PQENH5(JL,KK+1).GT.1.E-5)
!jfm     1   PDMFEN5(JL)=ZENTR5+MAX(PTENQ5(JL,KK),0.)/PQENH5(JL,KK+1)*
!jfm     1              ZRHO5(JL)*ZDPRHO5
        IF (PTENQ5(JL,KK) < 0.0_JPRB) THEN
          Z2S5 = 0.0_JPRB
        ELSE
          Z2S5 = PTENQ5(JL,KK)
        ENDIF
        PDMFEN5(JL)=ZENTR5+Z2S5/PQENH5(JL,KK+1)*ZRHO5(JL)*ZDPRHO5
      ENDIF
    ENDIF
  ENDDO

ENDIF

IF (LHOOK) CALL DR_HOOK('CUENTRTL',1,ZHOOK_HANDLE)
END SUBROUTINE CUENTRTL
