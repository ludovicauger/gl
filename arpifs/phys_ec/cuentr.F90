SUBROUTINE CUENTR &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & KK,       KLWMIN,   KTYPE,    KCBOT,    KCTOP0,&
 & LDCUM,    LDWORK,&
 & PTENH,    PQENH,    PTENQ,    PAPH,     PAP,&
 & PMFU,     PENTR,&
 & PCBASE,   PDMFEN,   PDMFDE )  

!          M.TIEDTKE         E.C.M.W.F.     12/89

!          PURPOSE.
!          --------
!          THIS ROUTINE CALCULATES ENTRAINMENT/DETRAINMENT RATES
!          FOR UPDRAFTS IN CUMULUS PARAMETERIZATION

!          INTERFACE
!          ---------

!          THIS ROUTINE IS CALLED FROM *CUASC*.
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

!    *PTENH*        ENV. TEMPERATURE (T+1) ON HALF LEVELS         K
!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS    KG/KG
!    *PTENQ*        MOISTURE TENDENCY                           KG/(KG S)
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS          PA
!    *PAP*          PROVISIONAL PRESSURE ON FULL LEVELS          PA
!    *PMFU*         MASSFLUX IN UPDRAFTS                        KG/(M2*S)
!    *PENTR*        FRACTIONAL MASS ENTRAINMENT RATE             1/M

!    OUTPUT PARAMETERS (REAL):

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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQENH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PENTR(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCBASE(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDMFEN(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDMFDE(KLON) 
REAL(KIND=JPRB) ::     ZRHO(KLON),             ZPTOP(KLON)

LOGICAL ::  LLO1,LLO2

INTEGER(KIND=JPIM) :: IKLWMIN, JL, IK1,IK2

REAL(KIND=JPRB) :: ZDPRHO, ZENTR, ZPMID
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

!*    1.           CALCULATE ENTRAINMENT AND DETRAINMENT RATES
!                  -------------------------------------------

IF (LHOOK) CALL DR_HOOK('CUENTR',0,ZHOOK_HANDLE)
IF(LDWORK) THEN

  DO JL=KIDIA,KFDIA
    PDMFEN(JL)=0.0_JPRB
    PDMFDE(JL)=0.0_JPRB
    ZRHO(JL)=PAPH(JL,KK+1)/(RD*PTENH(JL,KK+1))
    IK1=max(1,KCBOT(JL))
    IK2=max(1,KCTOP0(JL))
    PCBASE(JL)=PAPH(JL,IK1)
    ZPTOP(JL)=PAPH(JL,IK2)
  ENDDO

!*    1.1          SPECIFY ENTRAINMENT RATES FOR SHALLOW CLOUDS
!                  --------------------------------------------

!*    1.2          SPECIFY ENTRAINMENT RATES FOR DEEP CLOUDS
!                  -----------------------------------------

  DO JL=KIDIA,KFDIA
    IF(LDCUM(JL)) THEN
      ZDPRHO=(PAPH(JL,KK+1)-PAPH(JL,KK))/(RG*ZRHO(JL))
      ZENTR=PENTR(JL)*PMFU(JL,KK+1)*ZDPRHO
      LLO1=KK < KCBOT(JL)
      IF(LLO1) PDMFDE(JL)=ZENTR
      ZPMID=0.5_JPRB*(PCBASE(JL)+ZPTOP(JL))
      LLO2=LLO1.AND.KTYPE(JL) == 2.AND.&
       & (PCBASE(JL)-PAPH(JL,KK) < 0.2E5_JPRB.OR.&
       & PAPH(JL,KK) > ZPMID)  
      IF(LLO2) PDMFEN(JL)=ZENTR
      IKLWMIN=MAX(KLWMIN(JL),KCTOP0(JL)+2)
      LLO2=LLO1.AND.(KTYPE(JL) == 1.OR.KTYPE(JL) == 3).AND.&
       & (KK >= IKLWMIN.OR.PAP(JL,KK) > ZPMID)  
      IF(LLO2) PDMFEN(JL)=ZENTR
      LLO1=PDMFEN(JL) > 0.0_JPRB.AND.(KTYPE(JL) == 1.OR.KTYPE(JL) == 2)
      IF(LLO1) THEN
        ZENTR=ZENTR*&
         & (1.0_JPRB+3._JPRB*(1.0_JPRB-MIN(1.0_JPRB,(PCBASE(JL)-PAP(JL,KK))/ &
         & 1.5E4_JPRB)))  
        PDMFEN(JL)=PDMFEN(JL)*&
         & (1.0_JPRB+3._JPRB*(1.0_JPRB-MIN(1.0_JPRB,(PCBASE(JL)-PAP(JL,KK))/ &
         & 1.5E4_JPRB)))  
        PDMFDE(JL)=PDMFDE(JL)*&
         & (1.0_JPRB+3._JPRB*(1.0_JPRB-MIN(1.0_JPRB,(PCBASE(JL)-PAP(JL,KK))/ &
         & 1.5E4_JPRB)))  
      ENDIF
      IF(LLO2.AND.PQENH(JL,KK+1) > 1.E-5_JPRB)&
       & PDMFEN(JL)=ZENTR+MAX(PTENQ(JL,KK),0.0_JPRB)/PQENH(JL,KK+1)*&
       & ZRHO(JL)*ZDPRHO  
    ENDIF
  ENDDO

ENDIF

IF (LHOOK) CALL DR_HOOK('CUENTR',1,ZHOOK_HANDLE)
END SUBROUTINE CUENTR
