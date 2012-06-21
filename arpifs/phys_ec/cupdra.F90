SUBROUTINE CUPDRA &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & K_JKSTART,  LD_LLGO_ON, LDRAIN,&
 & PQENH,    PGEOH,    PAPH,     PGEO,&
 & PUEN,     PVEN,&
 & PTU,      PQU,      PLU,      PUU,      PVU,&
 & PSENH,    PWU2H,    PSUH,&
 & PBUOH,    PLGLAC,   PQPRCV,&
 & KLAB,     LDCUM,    LDSC,     KCBOT,&
 & KBOTSC,   KCTOP,    KSTUP  )  

!          THIS ROUTINE CALCULATES CHARACTERISTICS OF 
!          THE CUMULUS UPDRAFTS, CLOUD BASE HEIGHT AND 
!          CLOUD TOP HEIGHT

!          P. LOPEZ     ECMWF   (01/2002)
!          inspired from A. Pier Siebesma (KNMI)
!          and C. Jakob (ECMWF) (01/2001) 

!          PURPOSE.
!          --------
!          TO PRODUCE UPDRAFT CALCULATION, CLOUD BASE AND CLOUD \
!          TOP VALUES FOR SIMPLIFIED CONVECTIVE PARAMETRIZATION

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM *CUBASEN2*.
!          INPUT ARE ENVIRONM. VALUES OF T,Q,P,PHI AT HALF LEVELS.
!          IT RETURNS CLOUD FIELDS VALUES AND FLAGS AS FOLLOWS;
!                 KLAB=0 FOR STABLE LAYERS
!                 KLAB=1 FOR SUBCLOUD LEVELS
!                 KLAB=2 FOR CLOUD LEVELS LEVEL

!          METHOD.
!          --------
!          LIFT SURFACE AIR DRY-ADIABATICALLY TO CLOUD TOP.
!          ENTRAINING PLUME WITH ENTRAINMENT PROPORTIONAL TO 1/Z
!          FOR SHALLOW CONVECTION (STARTING FROM LOWEST MODEL LEVEL)
!          AND FIXED OTHERWISE.

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS

!    INPUT PARAMETERS (REAL):

!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS      KG/KG
!    *PQHFL*        MOISTURE FLUX (EXCEPT FROM SNOW EVAP.)        KG/(SM2)
!    *PAHFS*        SENSIBLE HEAT FLUX                            W/M2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                   M2/S2
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS             PA
!    *PQEN*         PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)  KG/KG
!    *PGEO*         GEOPOTENTIAL                                  M2/S2
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)       M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)       M/S
!    *PQHFL*        MOISTURE FLUX (EXCEPT FROM SNOW EVAP.)        KG/(SM2)
!    *PAHFS*        SENSIBLE HEAT FLUX                            W/M2

!    UPDATED PARAMETERS (REAL):

!    *PTU*          TEMPERATURE IN UPDRAFTS                         K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                    KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS              KG/KG
!    *PUU*          U-VELOCITY IN UPDRAFTS                         M/S
!    *PVU*          V-VELOCITY IN UPDRAFTS                         M/S
!    *PBUOH*        BUOYANCY ON HALF LEVELS                       M/S2

!    UPDATED PARAMETERS (INTEGER):

!    *KLAB*         FLAG KLAB=1 FOR SUBCLOUD LEVELS
!                        KLAB=2 FOR CLOUD LEVELS

!    OUTPUT PARAMETERS (LOGICAL):

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 
!    *LDSC*         FLAG: .TRUE. IF BL-CLOUDS EXIST

!    OUTPUT PARAMETERS (INTEGER):

!    *KSTUP*       LEVEL AT WHICH THE UPDRAFT STARTS 
!    *KCBOT*       CLOUD BASE LEVEL     
!    *KCTOP*       CLOUD TOP LEVEL = HEIGHEST HALF LEVEL 
!                  WITH A NON-ZERO CLOUD UPDRAFT.
!    *KBOTSC*      CLOUD BASE LEVEL OF BL-CLOUDS

!    OUTPUT PARAMETERS (REAL):

!    *PLGLAC*      FROZEN CLOUD WATER CONTENT                   KG/KG 
!    *PQPRCV*      CONVECTIVE PRECIPITATION CONTENT             KG/KG 

!          EXTERNALS
!          ---------
!          *CUADJTQ*  FOR ADJUSTING T AND Q DUE TO CONDENSATION IN ASCENT
!          *CUADJTQS* FOR ADJUSTING T AND Q DUE TO CONDENSATION IN ASCENT

!          MODIFICATIONS
!          -------------
!          P.Lopez       01-Oct-2005 New version of linearized convection
!          P.Lopez       11-Jan-2007 Added option LDRAIN (1D-Var rain)

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM,  JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK

USE YOMCST   , ONLY : RETV,   RD,    RG,   RCPD,&
                    & RLVTT,  RLSTT, RTT  
USE YOECUMF2 , ONLY : LMFDUDV2, ENTRPEN2, RPRCON2, NJKT22
USE YOECLDP  , ONLY : RLMIN
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES   ,R5ALVCP  ,R5ALSCP  ,&
 & RALVDCP  ,RALSDCP  ,RALFDCP ,RTWAT    ,RTICE    ,RTICECU  ,&
 & RTWAT_RTICE_R      ,RTWAT_RTICECU_R    ,RTBER    ,RTBERCU  
USE YOEPHLI  , ONLY : LPHYLIN

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: K_JKSTART 
LOGICAL           ,INTENT(INOUT) :: LD_LLGO_ON(KLON) 
LOGICAL           ,INTENT(IN)    :: LDRAIN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQENH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEO(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUEN(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVEN(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSENH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWU2H(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSUH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PBUOH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLGLAC(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQPRCV(KLON,KLEV) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLAB(KLON,KLEV) 
LOGICAL           ,INTENT(INOUT) :: LDCUM(KLON) 
LOGICAL           ,INTENT(INOUT) :: LDSC(KLON) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KCBOT(KLON) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KBOTSC(KLON) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KCTOP(KLON) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KSTUP(KLON) 

!             LOCAL STORAGE
!             ----- -------

INTEGER(KIND=JPIM) :: ICALL, IK, JOK, JK, JL, JKT2

REAL(KIND=JPRB) :: ZQOLD(KLON),ZPH(KLON)
REAL(KIND=JPRB) :: ZMIX(KLON),ZDMIX(KLON),ZDMIX2
REAL(KIND=JPRB) :: ZDZ(KLON),ZCBASE(KLON)

REAL(KIND=JPRB) :: ZBUOF, ZLUOLD
REAL(KIND=JPRB) :: ZD, ZCOND, ZINT, ZLNEW, ZCBF, ZWU, ZWU0, Z1ZD
REAL(KIND=JPRB) :: ZQCMAX, ZLMAX
REAL(KIND=JPRB) :: ZEPS      ! FRACTIONAL ENTRAINMENT RATE   [M^-1]
REAL(KIND=JPRB) :: ZTVENH    ! ENVIRONMENT VIRTUAL TEMPERATURE AT HALF LEVELS (K)  
REAL(KIND=JPRB) :: ZTVUH     ! UPDRAFT VIRTUAL TEMPERATURE AT HALF LEVELS     (K)
REAL(KIND=JPRB) :: ZQSU, ZCOR, ZDQ, ZALFAW, ZFACW, ZFACI, ZFAC,&
                 & ZESDP,ZDQSDT,ZDTDP,ZDP,ZPDIFFTOP,ZPDIFFBOT,&
                 & ZSF,ZQF,ZAW,ZBW,ZCUV  
REAL(KIND=JPRB) :: Z1DPH,ZMIXUV,ZDMIXUV
REAL(KIND=JPRB) :: ZRG, ZRCPD
REAL(KIND=JPRB) :: ZPRCDGW, Z_CLCRIT, Z_CPRC2, ZPRCON, ZDT, ZZCO, ZC
REAL(KIND=JPRB) :: ZLCRIT, ZDFI, ZDT1, ZFACT3, ZLCRITI, ZCBFI, ZEXP, ZSQRT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cuadjtq.intfb.h"
#include "cuadjtqs.intfb.h"

!DIR$ VFUNCTION EXPHF
#include "fcttre.h"

!----------------------------------------------------------------------
!     0.           INITIALIZE CONSTANTS AND FIELDS
!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CUPDRA',0,ZHOOK_HANDLE)

ZAW=1.0_JPRB
ZBW=1.0_JPRB
ZQCMAX=5.E-03_JPRB
ZCUV=1.0_JPRB
ZPRCDGW=RPRCON2/RG
Z_CLCRIT=0.5E-3_JPRB
Z_CPRC2=0.5_JPRB
ZRG=1.0_JPRB/RG
ZRCPD=1.0_JPRB/RCPD

JKT2=NJKT22

!----------------------------------------------------------------------

!     1.0          DO ASCENT IN SUBCLOUD AND LAYER,
!                  CHECK FOR EXISTENCE OF CONDENSATION LEVEL,
!                  ADJUST T,Q AND L ACCORDINGLY IN *CUADJTQ*,
!                  CHECK FOR BUOYANCY AND SET FLAGS
!                  -------------------------------------
!       ------------------------------------------------------------
!        1.1  DO THE VERTICAL ASCENT UNTIL VELOCITY BECOMES NEGATIVE
!       ------------------------------------------------------------

DO JK=K_JKSTART,JKT2,-1
  JOK=0
  DO JL=KIDIA,KFDIA
    IF (LD_LLGO_ON(JL)) THEN
      JOK=JOK+1
      ZDZ(JL) = (PGEOH(JL,JK) - PGEOH(JL,JK+1))*ZRG
      IF (K_JKSTART == KLEV-1) THEN
        ZEPS = 0.55_JPRB/(PGEO(JL,JK)*ZRG + ZDZ(JL)) + 1.E-04_JPRB
      ELSE
        ZEPS = ENTRPEN2
      ENDIF
      ZMIX(JL)= 0.5_JPRB*ZDZ(JL)*ZEPS
      ZDMIX(JL)= 1.0_JPRB/(1.0_JPRB+ZMIX(JL))
      ZQF = (PQENH(JL,JK+1) + PQENH(JL,JK))*0.5_JPRB
      ZSF = (PSENH(JL,JK+1) + PSENH(JL,JK))*0.5_JPRB
      PQU(JL,JK)= (PQU(JL,JK+1)*(1.0_JPRB-ZMIX(JL))&
       & + 2.0_JPRB*ZQF*ZMIX(JL))*ZDMIX(JL)  
      PSUH (JL,JK)= (PSUH(JL,JK+1)*(1.0_JPRB-ZMIX(JL))&
       & + 2.0_JPRB*ZSF*ZMIX(JL))*ZDMIX(JL)  
      ZQOLD(JL)   = PQU(JL,JK)
      PTU (JL,JK) = (PSUH(JL,JK)-PGEOH(JL,JK))*ZRCPD
      ZPH  (JL)   = PAPH(JL,JK)

      IF(LMFDUDV2) THEN
        ZMIXUV=ZCUV*ZMIX(JL)
        ZDMIXUV=1.0_JPRB/(1.0_JPRB+ZMIXUV)
        PUU(JL,JK)= (PUU(JL,JK+1)*(1.0_JPRB-ZMIXUV) &
         & + 2.0_JPRB*PUEN(JL,JK)*ZMIXUV)*ZDMIXUV  
        PVU(JL,JK)= (PVU(JL,JK+1)*(1.0_JPRB-ZMIXUV) &
         & + 2.0_JPRB*PVEN(JL,JK)*ZMIXUV)*ZDMIXUV  
      ENDIF

    ENDIF
  ENDDO
  
  IK=JK
  IF (LPHYLIN .OR. LDRAIN) THEN
    ICALL=1
    CALL CUADJTQS &
     & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
     & IK,&
     & ZPH,      PTU,      PQU,      LD_LLGO_ON,  ICALL)  
  ELSE
    ICALL=1
    CALL CUADJTQ &
     & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
     & IK,&
     & ZPH,      PTU,      PQU,      LD_LLGO_ON,  ICALL)  
  ENDIF

!DIR$ IVDEP
!OCL NOVREC

  DO JL=KIDIA,KFDIA
    IF(LD_LLGO_ON(JL)) THEN

! condensation 

      ZCOND=MAX(ZQOLD(JL)-PQU(JL,JK),0.0_JPRB)

! microphysics

      ZLUOLD=PLU(JL,JK+1)
      ZLMAX=MAX(ZLUOLD+ZCOND,0.0_JPRB)

      IF(ZLMAX > 1.E-10_JPRB) THEN
        ZWU0=SQRT(PWU2H(JL,JK+1))
        ZWU=MIN(10._JPRB,MAX(0.01_JPRB,ZWU0))
        ZPRCON=ZPRCDGW/(0.75_JPRB*ZWU)
        ZDT1=RTBER-PTU(JL,JK)
        ZDT=MIN(RTBERCU-RTICECU,MAX(ZDT1,0.0_JPRB))
        ZSQRT=SQRT(ZDT)
        ZCBF=1.0_JPRB+Z_CPRC2*ZSQRT
        ZZCO=ZPRCON*ZCBF
        ZCBFI=1.0_JPRB/ZCBF
        ZLCRIT=Z_CLCRIT*ZCBFI
        ZDFI=PGEOH(JL,JK)-PGEOH(JL,JK+1)
        ZC=ZLMAX-ZLUOLD
        ZLCRITI=1.0_JPRB/ZLCRIT
        ZEXP=EXP(-(ZLMAX*ZLCRITI)**2)
        ZD=ZZCO*ZDFI*(1.0_JPRB-ZEXP)
        ZINT=EXP(-ZD)
        Z1ZD=1.0_JPRB/ZD
        ZLNEW=ZLUOLD*ZINT+ZC*Z1ZD*(1.0_JPRB-ZINT)
        ZLNEW=MAX(0.0_JPRB,MIN(ZLMAX,ZLNEW))
      ELSE
        ZLNEW=ZLMAX
      ENDIF

      ZLNEW=MIN(ZQCMAX,ZLNEW)
      PQPRCV(JL,JK)=MAX(0.0_JPRB,ZLMAX-ZLNEW)
      PLU(JL,JK)=ZLNEW

! frozen water

      PLGLAC(JL,JK)=ZCOND*((1.0_JPRB-FOEALFCU(PTU(JL,JK)))-&
       & (1.0_JPRB-FOEALFCU(PTU(JL,JK+1))))   
                
! update dry static energy after condensation + freezing

      PSUH(JL,JK)    = RCPD*(PTU(JL,JK)+RALFDCP*PLGLAC(JL,JK))+PGEOH(JL,JK)
      
! Buoyancy on half and full levels
         
      ZTVUH           = (1.0_JPRB+RETV*PQU(JL,JK)-PLU(JL,JK))*PTU(JL,JK)&
       & +RALFDCP*PLGLAC(JL,JK)  
      ZTVENH          = (1.0_JPRB+RETV*PQENH(JL,JK)) &
       & *(PSENH(JL,JK)-PGEOH(JL,JK))*ZRCPD  
      PBUOH(JL,JK)   = (ZTVUH-ZTVENH)*RG/ZTVENH
      ZBUOF          = (PBUOH(JL,JK) + PBUOH(JL,JK+1))*0.5_JPRB

! solve kinetic energy equation

      ZDMIX2=1.0_JPRB/(1.0_JPRB+2.0_JPRB*ZBW*ZMIX(JL))
      PWU2H(JL,JK) = (PWU2H(JL,JK+1)*(1.0_JPRB-2.0_JPRB*ZBW*ZMIX(JL))&
       & + 2.0_JPRB*ZAW*ZBUOF*ZDZ(JL))*ZDMIX2  

! first layer with liquid water - find exact cloud base

      IF(PLU(JL,JK) >0.0_JPRB.AND.KLAB(JL,JK+1)==1) THEN
        
        IK=JK+1

        ZALFAW=FOEALFA(PTU(JL,IK))
        Z1DPH=1.0_JPRB/PAPH(JL,IK)
        ZQSU=FOEEWM(PTU(JL,IK))*Z1DPH
        ZQSU=MIN(0.5_JPRB,ZQSU)
        ZCOR=1.0_JPRB/(1.0_JPRB-RETV*ZQSU)
        ZQSU=ZQSU*ZCOR
        ZDQ=PQU(JL,IK)-ZQSU
        ZFACW=R5LES/((PTU(JL,IK)-R4LES)**2)
        ZFACI=R5IES/((PTU(JL,IK)-R4IES)**2)
        ZFAC=ZALFAW*ZFACW+(1.-ZALFAW)*ZFACI
        ZESDP=FOEEWM(PTU(JL,IK))*Z1DPH
        ZCOR=1.0_JPRB/(1.0_JPRB-RETV*ZESDP)
        ZDQSDT=ZFAC*ZCOR*ZQSU
        ZDTDP=RD*PTU(JL,IK)*ZRCPD*Z1DPH
        ZFACT3=1.0_JPRB/(ZDQSDT*ZDTDP)
        ZDP=ZDQ*ZFACT3
        ZCBASE(JL)=PAPH(JL,IK)+ZDP
        
! chose nearest half level as cloud base

        ZPDIFFTOP=ZCBASE(JL)-PAPH(JL,JK)
        ZPDIFFBOT=PAPH(JL,JK+1)-ZCBASE(JL)
        
        IF(ZPDIFFTOP > ZPDIFFBOT.AND.PWU2H(JL,JK+1)>0.0_JPRB.AND.&
           & JK < KLEV-1) THEN  
          KLAB(JL,JK)=2
          KLAB(JL,JK+1)=2
          LDSC(JL)   =.TRUE.
          KBOTSC(JL) =JK+1
          KCBOT(JL)  =JK+1
          PLU(JL,JK+1) = RLMIN
        ELSEIF((ZPDIFFTOP <= ZPDIFFBOT .OR. &
           & (ZPDIFFTOP > ZPDIFFBOT .AND. JK == KLEV-1)) .AND. &
           & PWU2H(JL,JK)>0.0_JPRB) THEN  
          KLAB(JL,JK)=2
          LDSC(JL)   =.TRUE.
          KBOTSC(JL) =JK
          KCBOT(JL)  =JK
        ENDIF
      ENDIF

! decide on presence of convection, cloud base and cloud top based on
! kinetic energy

      IF (PWU2H(JL,JK) < 0.0_JPRB) THEN
        LD_LLGO_ON(JL) = .FALSE.
        IF (PLU(JL,JK+1)>0.0_JPRB) THEN
          KCTOP(JL)   = JK
          KSTUP(JL)   = K_JKSTART+1
          LDCUM(JL)   = .TRUE.
        ELSE
          LDCUM(JL)   = .FALSE.
          KCBOT(JL)   = -1
          KCTOP(JL)   = -1
        ENDIF
      ELSE
        IF (PLU(JL,JK)>0.0_JPRB) THEN
          KLAB(JL,JK) = 2
        ELSE
          KLAB(JL,JK) = 1
        ENDIF
      ENDIF
    ENDIF
  ENDDO

  IF (JOK == 0) EXIT

ENDDO

IF (LHOOK) CALL DR_HOOK('CUPDRA',1,ZHOOK_HANDLE)
END SUBROUTINE CUPDRA
