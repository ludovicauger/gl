SUBROUTINE CUDDRAFN2 &
 & (KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & KCBOT,    KCTOP,    LDLAND,   LDCUM,   LDRAIN,&
 & PTENH,    PQENH,    PUEN,     PVEN,&
 & PTEN,     PQSEN,    PGEO,&
 & PGEOH,    PAPH,     PTU,      PQU,      PLU,&
 & PUU,      PVU,      PRFL,&
 & PTD,      PQD,      PUD,      PVD,      PMFU,&
 & PMFD,     PMFDS,    PMFDQ,    PDMFDP,&
 & KDTOP,    LDDRAF,&
 & PMFDDE_RATE )  

!          THIS ROUTINE CALCULATES LEVEL OF FREE SINKING FOR
!          CUMULUS DOWNDRAFTS, PROFILES OF T,Q,U AND V VALUES,
!          AND PROFILE OF Md(Z)/Md(LFS).

!          M.TIEDTKE         E.C.M.W.F.    12/86 MODIF. 12/89

!          PURPOSE.
!          --------
!          TO PRODUCE CUMULUS DOWNDRAFTS FOR THE
!          SIMPLIFIED MASSFLUX CUMULUS PARAMETERIZATION

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM *CUMASTR*.
!          INPUT ARE ENVIRONMENTAL VALUES OF T,Q,U,V,P,PHI
!          AND UPDRAFT VALUES T,Q,U AND V AND ALSO
!          CLOUD BASE MASSFLUX AND CU-PRECIPITATION RATE.
!          IT RETURNS T,Q,U AND V VALUES AND MASSFLUX AT LFS.

!          METHOD.

!          CHECK FOR NEGATIVE BUOYANCY OF AIR OF EQUAL PARTS OF
!          MOIST ENVIRONMENTAL AIR AND CLOUD AIR.

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KCBOT*        CLOUD BASE LEVEL
!    *KCTOP*        CLOUD TOP LEVEL

!    INPUT PARAMETERS (LOGICAL):

!    *LDLAND*       LAND SEA MASK (.TRUE. FOR LAND)
!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS

!    INPUT PARAMETERS (REAL):

!    *PTENH*        ENV. TEMPERATURE (T+1) ON HALF LEVELS          K
!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS     KG/KG
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)      M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)      M/S
!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)       K
!    *PQSEN*        ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1)   KG/KG
!    *PGEO*         GEOPOTENTIAL                                  M2/S2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                  M2/S2
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS           PA
!    *PTU*          TEMPERATURE IN UPDRAFTS                        K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                   KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS             KG/KG
!    *PUU*          U-VELOCITY IN UPDRAFTS                        M/S
!    *PVU*          V-VELOCITY IN UPDRAFTS                        M/S
!    *PMFU*         MASSFLUX IN UPDRAFTS                         KG/(M2*S)

!    UPDATED PARAMETERS (REAL):

!    *PRFL*         PRECIPITATION RATE                           KG/(M2*S)

!    OUTPUT PARAMETERS (REAL):

!    *PTD*          TEMPERATURE IN DOWNDRAFTS                      K
!    *PQD*          SPEC. HUMIDITY IN DOWNDRAFTS                 KG/KG
!    *PUD*          U-VELOCITY IN DOWNDRAFTS                      M/S
!    *PVD*          V-VELOCITY IN DOWNDRAFTS                      M/S
!    *PMFD*         MASSFLUX IN DOWNDRAFTS                       KG/(M2*S)
!    *PMFDS*        FLUX OF DRY STATIC ENERGY IN DOWNDRAFTS       J/(M2*S)
!    *PMFDQ*        FLUX OF SPEC. HUMIDITY IN DOWNDRAFTS         KG/(M2*S)
!    *PDMFDP*       FLUX DIFFERENCE OF PRECIP. IN DOWNDRAFTS     KG/(M2*S)
!    *PMFDDE_RATE*  DOWNDRAFT DETRAINMENT RATE                   KG/(M2*S)

!    OUTPUT PARAMETERS (INTEGER):

!    *KDTOP*        TOP LEVEL OF DOWNDRAFTS

!    OUTPUT PARAMETERS (LOGICAL):

!    *LDDRAF*       .TRUE. IF DOWNDRAFTS EXIST

!          EXTERNALS
!          ---------
!          *CUADJTQ* FOR CALCULATING WET BULB T AND Q AT LFS

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE
!             99-06-04 : Optimisation        D.SALMOND 
!             M.Hamrud     01-Oct-2003 CY28 Cleaning
!             P. Lopez    11-01-2007  Added switch LDRAIN (1D-Var rain)
!             P. Lopez    20-06-2007  Bug correction in latent heat ZOELHM

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RCPD     ,RETV     ,RLVTT    ,RLSTT    ,RTT  ,&
 & RG  
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
 & RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,&
 & RTWAT_RTICE_R      ,RTWAT_RTICECU_R  
USE YOECUMF2 , ONLY : RMFDEPS2  ,LMFDD2    ,LMFDUDV2
USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KTDIA ! Argument NOT used
INTEGER(KIND=JPIM)               :: KCBOT(KLON) ! Argument NOT used
INTEGER(KIND=JPIM)               :: KCTOP(KLON) ! Argument NOT used
LOGICAL                          :: LDLAND(KLON) ! Argument NOT used
LOGICAL                          :: LDCUM(KLON) ! Argument NOT used
LOGICAL           ,INTENT(IN)    :: LDRAIN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQENH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUEN(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVEN(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTEN(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQSEN(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEO(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQU(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PLU(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRFL(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTD(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQD(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUD(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVD(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFD(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFDS(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFDQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDMFDP(KLON,KLEV) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KDTOP(KLON) 
LOGICAL           ,INTENT(INOUT) :: LDDRAF(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFDDE_RATE(KLON,KLEV)

! local arrays 
INTEGER(KIND=JPIM) ::          IKHSMIN(KLON)
REAL(KIND=JPRB) ::             ZDZ(KLON)
REAL(KIND=JPRB) :: ZTENWB(KLON,KLEV),      ZQENWB(KLON,KLEV),&
 & ZCOND(KLON),            ZPH(KLON),&
 & ZHSMIN(KLON),           ZSDH(KLON,KLEV),&
 & ZSENH(KLON,KLEV)  
REAL(KIND=JPRB) :: ZDMFDE(KLON,KLEV)

LOGICAL ::  LLO2(KLON)

INTEGER(KIND=JPIM) :: ICALL, IK, IKE, IS, JK, JL

REAL(KIND=JPRB) :: ZBUO, ZHSK, ZMFTOP, ZOEALFA,&
 & ZOELHM, ZQTEST, ZTARG, ZTTEST,&
 & ZCUV, ZEPS, ZENT, ZDET, ZCD, ZQF, ZSF, ZRAIN  
REAL(KIND=JPRB) :: ZDMIX, ZMIXUV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cuadjtq.intfb.h"
#include "cuadjtqs.intfb.h"

#include "fcttre.h"
!----------------------------------------------------------------------

!     0.           INITIALIZATION OF CONSTANTS AND ARRAYS
!                  --------------------------------------

IF (LHOOK) CALL DR_HOOK('CUDDRAFN2',0,ZHOOK_HANDLE)
ZCUV=1.0_JPRB
ZCD=0.3_JPRB
ZSDH(:,:)=0.0_JPRB
ZDMFDE(:,:)=0.0_JPRB

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZSENH(JL,JK) = RCPD*PTENH(JL,JK)+PGEOH(JL,JK)
  ENDDO
ENDDO

!     1.           SET DEFAULT VALUES FOR DOWNDRAFTS
!                  ---------------------------------

DO JL=KIDIA,KFDIA
  LDDRAF(JL)=.FALSE.
  KDTOP(JL)=KLEV+1
  IKHSMIN(JL)=KLEV+1
  ZHSMIN(JL)=1.E8_JPRB
ENDDO

IF(LMFDD2) THEN

!----------------------------------------------------------------------

!     2.           DETERMINE LEVEL OF FREE SINKING:
!                  DOWNDRAFTS SHALL START AT MODEL LEVEL OF MINIMUM
!                  OF SATURATION MOIST STATIC ENERGY OR BELOW
!                  RESPECTIVELY

!                  FOR EVERY POINT AND PROCEED AS FOLLOWS:

!                    (1) DETERMINE LEVEL OF MINIMUM OF HS
!                    (2) DETERMINE WET BULB ENVIRONMENTAL T AND Q
!                    (3) DO MIXING WITH CUMULUS CLOUD AIR
!                    (4) CHECK FOR NEGATIVE BUOYANCY
!                    (5) IF BUOYANCY>0 REPEAT (2) TO (4) FOR NEXT
!                        LEVEL BELOW

!                  THE ASSUMPTION IS THAT AIR OF DOWNDRAFTS IS MIXTURE
!                  OF 50% CLOUD AIR + 50% ENVIRONMENTAL AIR AT WET BULB
!                  TEMPERATURE (I.E. WHICH BECAME SATURATED DUE TO
!                  EVAPORATION OF RAIN AND CLOUD WATER)
!                  ----------------------------------------------------

  DO JK=3,KLEV-2

    IF (LPHYLIN .OR. LDRAIN) THEN

      DO JL=KIDIA,KFDIA
        ZTARG=PTEN(JL,JK)
        ZOEALFA=0.545_JPRB*(TANH(0.17_JPRB*(ZTARG-RLPTRC))+1.0_JPRB)
        ZOELHM =ZOEALFA*RLVTT+(1.0_JPRB-ZOEALFA)*RLSTT
        ZHSK=RCPD*PTEN(JL,JK)+PGEO(JL,JK)+ZOELHM*PQSEN(JL,JK)
        IF(ZHSK < ZHSMIN(JL)) THEN
          ZHSMIN(JL)=ZHSK
          IKHSMIN(JL)=JK
        ENDIF
      ENDDO

    ELSE

      DO JL=KIDIA,KFDIA
        ZHSK=RCPD*PTEN(JL,JK)+PGEO(JL,JK)+FOELHMCU(PTEN(JL,JK))*PQSEN(JL,JK)
        IF(ZHSK < ZHSMIN(JL)) THEN
          ZHSMIN(JL)=ZHSK
          IKHSMIN(JL)=JK
        ENDIF
      ENDDO

    ENDIF

  ENDDO
  IKE=KLEV-3
  DO JK=3,IKE

!     2.1          CALCULATE WET-BULB TEMPERATURE AND MOISTURE
!                  FOR ENVIRONMENTAL AIR IN *CUADJTQ*
!                  -------------------------------------------

    IS=0
    DO JL=KIDIA,KFDIA
      ZTENWB(JL,JK)=PTENH(JL,JK)
      ZQENWB(JL,JK)=PQENH(JL,JK)
      ZPH(JL)=PAPH(JL,JK)
      LLO2(JL)=LDCUM(JL).AND.PRFL(JL) > 0.0_JPRB.AND..NOT.LDDRAF(JL).AND.&
       & (JK < KCBOT(JL).AND.JK > KCTOP(JL)).AND.&
       & JK >= IKHSMIN(JL)  
      IF(LLO2(JL))THEN
        IS=IS+1
      ENDIF
    ENDDO
    IF(IS == 0) CYCLE

    IK=JK
    IF (LPHYLIN .OR. LDRAIN) THEN
      ICALL=2
      CALL CUADJTQS &
       & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
       & IK,&
       & ZPH,      ZTENWB,   ZQENWB,   LLO2,     ICALL)  
    ELSE
      ICALL=2
      CALL CUADJTQ &
       & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
       & IK,&
       & ZPH,      ZTENWB,   ZQENWB,   LLO2,     ICALL)  
    ENDIF

!     2.2          DO MIXING OF CUMULUS AND ENVIRONMENTAL AIR
!                  AND CHECK FOR NEGATIVE BUOYANCY.
!                  THEN SET VALUES FOR DOWNDRAFT AT LFS.
!                  ----------------------------------------

!DIR$ IVDEP
!OCL NOVREC
    DO JL=KIDIA,KFDIA
      IF(LLO2(JL)) THEN
        ZTTEST=0.5_JPRB*(PTU(JL,JK)+ZTENWB(JL,JK))
        ZQTEST=0.5_JPRB*(PQU(JL,JK)+ZQENWB(JL,JK))
        ZBUO=ZTTEST*(1.0_JPRB+RETV  *ZQTEST)-&
         & PTENH(JL,JK)*(1.0_JPRB+RETV  *PQENH(JL,JK))  
        ZCOND(JL)=PQENH(JL,JK)-ZQENWB(JL,JK)
        ZMFTOP=-RMFDEPS2
        IF(ZBUO < 0.0_JPRB.AND.PRFL(JL) > 10._JPRB*ZMFTOP*ZCOND(JL)) THEN
          KDTOP(JL)=JK
          LDDRAF(JL)=.TRUE.
          PTD(JL,JK)=ZTTEST
          PQD(JL,JK)=ZQTEST
          ZSDH(JL,JK)=RCPD*PTD(JL,JK)+PGEOH(JL,JK)
          PMFD(JL,JK)=ZMFTOP
          PMFDS(JL,JK)=PMFD(JL,JK)*ZSDH(JL,JK)
          PMFDQ(JL,JK)=PMFD(JL,JK)*PQD(JL,JK)
          PDMFDP(JL,JK-1)=-0.5_JPRB*PMFD(JL,JK)*ZCOND(JL)
          PRFL(JL)=PRFL(JL)+PDMFDP(JL,JK-1)
          ZDMFDE(JL,JK)=ZMFTOP/(PAPH(JL,KLEV+1)-PAPH(JL,JK))
        ENDIF
      ENDIF
    ENDDO
    IF(LMFDUDV2) THEN
      DO JL=KIDIA,KFDIA
        IF(PMFD(JL,JK) < 0.0_JPRB) THEN
          PUD(JL,JK)=0.5_JPRB*(PUU(JL,JK)+PUEN(JL,JK-1))
          PVD(JL,JK)=0.5_JPRB*(PVU(JL,JK)+PVEN(JL,JK-1))
        ENDIF
      ENDDO
    ENDIF

  ENDDO

!   ** COMPUTE VERTICAL PROFILES OF DOWNDRAFT CHARACTERISTICS
!   ** WITH INCLUSION OF ENTRAINMENT 
!   ** COMPUTE VERTICAL PROFILE OF Md(z)/Md(LSF) 
!   ** WITH INCLUSION OF ENTRAINMENT AND DETRAINMENT

  DO JK=3,KLEV

    IS=0 
    DO JL=KIDIA,KFDIA
      LLO2(JL)=LDDRAF(JL).AND.PMFD(JL,JK-1) < 0.0_JPRB
      IF(LLO2(JL)) THEN
        IS=IS+1
      ENDIF
    ENDDO
    IF(IS == 0) CYCLE

    DO JL=KIDIA,KFDIA
      IF (LLO2(JL)) THEN
        ZDZ(JL) = (PGEOH(JL,JK-1) - PGEOH(JL,JK))/RG
        ZEPS = 2.E-04_JPRB
        ZENT = 0.5_JPRB*ZDZ(JL)*ZEPS
        ZDET = 0.5_JPRB*ZDZ(JL)*(1.E-04_JPRB &
         & + ZCD*RG/(PGEO(JL,JK-1)-PGEOH(JL,KLEV+1)))  

! Downdraft temperature and specific humidity
        ZQF = (PQENH(JL,JK-1) + PQENH(JL,JK))*0.5_JPRB
        ZSF = (ZSENH(JL,JK-1) + ZSENH(JL,JK))*0.5_JPRB
        ZDMIX=1.0_JPRB/(1.0_JPRB+ZENT)
        PQD(JL,JK)= (PQD(JL,JK-1)*(1.0_JPRB-ZENT)&
         & + ZQF*2.0_JPRB*ZENT)*ZDMIX  
        ZSDH(JL,JK)= (ZSDH(JL,JK-1)*(1.0_JPRB-ZENT)&
         & + ZSF*2.0_JPRB*ZENT)*ZDMIX  
        ZCOND(JL) = PQD(JL,JK)
        PTD (JL,JK) = (ZSDH(JL,JK)-PGEOH(JL,JK))/RCPD
        ZPH (JL) = PAPH(JL,JK)

! Downdraft momentum
        IF(LMFDUDV2) THEN
          ZMIXUV=ZCUV*ZENT
          ZDMIX=1.0_JPRB/(1.0_JPRB+ZMIXUV)
          PUD(JL,JK)= (PUD(JL,JK-1)*(1.0_JPRB-ZMIXUV) &
           & + PUEN(JL,JK-1)*2.0_JPRB*ZMIXUV)*ZDMIX  
          PVD(JL,JK)= (PVD(JL,JK-1)*(1.0_JPRB-ZMIXUV) &
           & + PVEN(JL,JK-1)*2.0_JPRB*ZMIXUV)*ZDMIX  
        ENDIF

! Downdraft mass-flux
        PMFD(JL,JK)= PMFD(JL,JK-1)-ZDMFDE(JL,JK)*(PAPH(JL,JK)-PAPH(JL,JK-1))

! Detrainment rate
        PMFDDE_RATE(JL,JK)= -ZDMFDE(JL,JK)*(PAPH(JL,JK)-PAPH(JL,JK-1))

      ENDIF
    ENDDO

    IK=JK
    IF (LPHYLIN .OR. LDRAIN) THEN
      ICALL=2
      CALL CUADJTQS &
       & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
       & IK,&
       & ZPH,      PTD,      PQD,      LLO2,     ICALL)  
    ELSE
      ICALL=2
      CALL CUADJTQ &
       & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
       & IK,&
       & ZPH,      PTD,      PQD,      LLO2,     ICALL)  
    ENDIF

    DO JL=KIDIA,KFDIA
      IF(LLO2(JL)) THEN
        ZSDH(JL,JK)=RCPD*PTD(JL,JK)+PGEOH(JL,JK)
        ZCOND(JL)=ZCOND(JL)-PQD(JL,JK)
        ZBUO=PTD(JL,JK)*(1.0_JPRB+RETV  *PQD(JL,JK))-&
         & PTENH(JL,JK)*(1.0_JPRB+RETV  *PQENH(JL,JK))  
        IF(PRFL(JL) > 0.0_JPRB.AND.PMFU(JL,JK) > 0.0_JPRB) THEN
          ZRAIN=PRFL(JL)/PMFU(JL,JK)
          ZBUO=ZBUO-PTD(JL,JK)*ZRAIN
        ENDIF
        IF(ZBUO >= 0.0_JPRB.OR.PRFL(JL) <= (PMFD(JL,JK)*ZCOND(JL)).OR.&
           & PMFD(JL,JK) > 0.0_JPRB) THEN  
          PMFD(JL,JK)=0.0_JPRB
        ENDIF
        PMFDS(JL,JK)=(RCPD*PTD(JL,JK)+PGEOH(JL,JK))*PMFD(JL,JK)
        PMFDQ(JL,JK)=PQD(JL,JK)*PMFD(JL,JK)
        PDMFDP(JL,JK-1)=-ZCOND(JL)*PMFD(JL,JK)
        PRFL(JL)=PRFL(JL)+PDMFDP(JL,JK-1)
      ENDIF
    ENDDO

  ENDDO
  
ENDIF

IF (LHOOK) CALL DR_HOOK('CUDDRAFN2',1,ZHOOK_HANDLE)
END SUBROUTINE CUDDRAFN2
