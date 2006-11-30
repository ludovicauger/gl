SUBROUTINE CUPDRAAD &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & K_JKSTART,  LD_LLGO_ON,&
 & PQENH5,   PGEOH5,   PAPH5,&
 & PQHFL5,   PAHFS5,&
 & PQEN5,    PGEO5,&
 & PUEN5,    PVEN5,&
 & PTU5,     PQU5,     PLU5,     PUU5,     PVU5,&
 & PSENH5,   PWU2H5,   PSUH5,&
 & PBUOH5,   PWUBASE5, PLGLAC5,  PQPRCV5,&
 & KLAB,     LDCUM,    LDSC,     KCBOT,&
 & KBOTSC,   KCTOP,    KSTUP,&
 & PQENH,    PGEOH,    PAPH,&
 & PQHFL,    PAHFS,&
 & PQEN,     PGEO,&
 & PUEN,     PVEN,&
 & PTU,      PQU,      PLU,      PUU,      PVU,&
 & PSENH,    PWU2H,    PSUH,&
 & PBUOH,    PWUBASE,  PLGLAC,   PQPRCV )  

!          THIS ROUTINE CALCULATES CHARACTERISTICS OF 
!          THE CUMULUS UPDRAFTS, CLOUD BASE HEIGHT AND 
!          CLOUD TOP HEIGHT
!          (ADJOINT VERSION)

!          Ph LOPEZ (ECMWF) (07/2002) 
!          inspired from A. Pier Siebesma (KNMI)
!          and C. Jakob (ECMWF) (01/2001)

!          PURPOSE.
!          --------
!          TO PRODUCE UPDRAFT CALCULATION, CLOUD BASE AND CLOUD \
!          TOP VALUES FOR SIMPLIFIED CONVECTIVE PARAMETRIZATION

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM *CUBASEN2AD*.
!          INPUT ARE ENVIRONM. VALUES OF T,Q,P,PHI AT HALF LEVELS.
!          IT RETURNS CLOUD FIELDS VALUES AND FLAGS AS FOLLOWS;
!                 KLAB=0 FOR STABLE LAYERS
!                 KLAB=1 FOR SUBCLOUD LEVELS
!                 KLAB=2 FOR CLOUD LEVELS LEVEL

!          METHOD.
!          --------
!          LIFT SURFACE AIR DRY-ADIABATICALLY TO CLOUD TOP
!          (ENTRAINING PLUME, WITH ENTRAINMENT PROPORTIONAL TO (1/Z))

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS

!    INPUT PARAMETERS (REAL):

! not used at the moment because we want to use linear intepolation
! for fields on the half levels.
 
!    *PQENH5*       ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS      (Trajectory)

!    *PQHFL5*       MOISTURE FLUX (EXCEPT FROM SNOW EVAP.)        (Trajectory)
!    *PAHFS5*       SENSIBLE HEAT FLUX                            (Trajectory)
!    *PGEOH5*       GEOPOTENTIAL ON HALF LEVELS                   (Trajectory)
!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS           (Trajectory)
!    *PQEN5*        PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)  (Trajectory)
!    *PGEO5*        GEOPOTENTIAL                                  (Trajectory)
!    *PUEN5*        PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)      (Trajectory)
!    *PVEN5*        PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)      (Trajectory)
!    *PQHFL5*       MOISTURE FLUX (EXCEPT FROM SNOW EVAP.)        (Trajectory)
!    *PAHFS5*       SENSIBLE HEAT FLUX                            (Trajectory)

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

!    *PTU5*         TEMPERATURE IN UPDRAFTS                       (Trajectory)
!    *PQU5*         SPEC. HUMIDITY IN UPDRAFTS                    (Trajectory)
!    *PLU5*         LIQUID WATER CONTENT IN UPDRAFTS              (Trajectory)
!    *PUU5*         U-VELOCITY IN UPDRAFTS                        (Trajectory)
!    *PVU5*         V-VELOCITY IN UPDRAFTS                        (Trajectory)
!    *PBUOH5*       BUOYANCY ON HALF LEVELS                       (Trajectory)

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
!                     WITH A NON-ZERO CLOUD UPDRAFT.
!    *KBOTSC*      CLOUD BASE LEVEL OF BL-CLOUDS

!    OUTPUT PARAMETERS (REAL):

!    *PLGLAC5*     FROZEN CLOUD WATER CONTENT                   (Trajectory)
!    *PQPRCV5*     CONVECTIVE PRECIPITATION CONTENT             (Trajectory)

!    *PLGLAC*      FROZEN CLOUD WATER CONTENT                   KG/KG 
!    *PQPRCV*      CONVECTIVE PRECIPITATION CONTENT             KG/KG 

!          EXTERNALS
!          ---------
!          *CUADJTQ* FOR ADJUSTING T AND Q DUE TO CONDENSATION IN ASCENT

!          MODIFICATIONS
!          -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY :      RETV, RD, RG,RCPD,&
 & RLVTT    ,RLSTT    ,RTT  
USE YOECUMF  , ONLY : LMFDUDV
USE YOECLDP  , ONLY : RLMIN
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
 & RALVDCP  ,RALSDCP  ,RALFDCP  ,RTWAT    ,RTICE    ,RTICECU  ,&
 & RTWAT_RTICE_R      ,RTWAT_RTICECU_R  
USE YOMCUMFS , ONLY : RAUTCV,  RDZAUT,  RENTRS, LREGCV

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KTDIA ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: K_JKSTART 
LOGICAL           ,INTENT(INOUT) :: LD_LLGO_ON(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQENH5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOH5(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH5(KLON,KLEV+1) 
REAL(KIND=JPRB)                  :: PQHFL5(KLON,KLEV+1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PAHFS5(KLON,KLEV+1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PQEN5(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEO5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUEN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVEN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSENH5(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWU2H5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSUH5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PBUOH5(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PWUBASE5(KLON) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLGLAC5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQPRCV5(KLON,KLEV) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLAB(KLON,KLEV) 
LOGICAL           ,INTENT(OUT)   :: LDCUM(KLON) 
LOGICAL           ,INTENT(OUT)   :: LDSC(KLON) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KCBOT(KLON) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KBOTSC(KLON) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KCTOP(KLON) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KSTUP(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQENH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGEOH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAPH(KLON,KLEV+1) 
REAL(KIND=JPRB)                  :: PQHFL(KLON,KLEV+1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PAHFS(KLON,KLEV+1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PQEN(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGEO(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUEN(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVEN(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSENH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWU2H(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSUH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PBUOH(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PWUBASE(KLON) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLGLAC(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQPRCV(KLON,KLEV) 
REAL(KIND=JPRB) ::     ZTU155(KLON,KLEV),      ZQU155(KLON,KLEV)
REAL(KIND=JPRB) ::     ZQU15(KLON,KLEV),&
 & ZSUH15(KLON,KLEV),      ZLU15(KLON,KLEV),&
 & ZLU25(KLON,KLEV)  

INTEGER(KIND=JPIM) ::            I_KKBASE(KLON),           &
 & I_KCBOT2(KLON,KLEV)  

!             LOCAL STORAGE
!             ----- -------

LOGICAL ::     LL_LDBASE(KLON,KLEV),     LLGO_ON2(KLON,KLEV)

INTEGER(KIND=JPIM) :: JOK(KLEV)

INTEGER(KIND=JPIM) :: ICALL, IK, JK, JL 

REAL(KIND=JPRB) :: ZQOLD5(KLON,KLEV),  ZPH5(KLON)
REAL(KIND=JPRB) :: ZMIX5(KLON,KLEV),   ZDMIX5(KLON,KLEV)
REAL(KIND=JPRB) :: ZDZ5(KLON,KLEV),    ZPHIB5(KLON)
REAL(KIND=JPRB) :: ZPHIB55(KLON,KLEV) 

REAL(KIND=JPRB) :: ZQOLD(KLON),        ZPH(KLON)
REAL(KIND=JPRB) :: ZMIX(KLON)       
REAL(KIND=JPRB) :: ZDZ(KLON),          ZCBASE(KLON)
REAL(KIND=JPRB) :: ZPHIB(KLON)

REAL(KIND=JPRB) :: ZBUOF5(KLON,KLEV),  ZLUOLD5(KLON,KLEV),    ZZDZ5(KLON,KLEV)
REAL(KIND=JPRB) :: ZFACI5(KLON),       ZFACW5(KLON),          ZFAC5(KLON)
REAL(KIND=JPRB) :: ZD5(KLON,KLEV),     ZCOND5(KLON,KLEV),     ZINT5(KLON,KLEV)
REAL(KIND=JPRB) :: ZLNEW15(KLON,KLEV), ZCBF5(KLON,KLEV),      ZWU5(KLON,KLEV)
REAL(KIND=JPRB) :: ZLENT5(KLON,KLEV),  ZLMAX5(KLON,KLEV),     ZDQ5(KLON)
REAL(KIND=JPRB) :: ZTVENH5(KLON,KLEV), ZTVUH5(KLON,KLEV),     ZQSU15(KLON),&
 & ZQSU25(KLON),       ZQSU35(KLON),          ZCOR15(KLON),&
 & ZALFAW5(KLON),      ZDQSDT5(KLON),         ZDTDP5(KLON),&
 & ZDP5(KLON),         ZPDIFFTOP5(KLON),      ZPDIFFBOT5(KLON),&
 & ZSF5(KLON,KLEV),    ZQF5(KLON,KLEV),       ZARG5(KLON,KLEV),&
 & ZCOR25(KLON),       ZLNEW25(KLON,KLEV),    ZLNEW35(KLON,KLEV)  

REAL(KIND=JPRB) :: ZBUOF, ZC2, ZLUOLD, ZZDZ
REAL(KIND=JPRB) :: ZD, ZCOND, ZINT, ZLNEW, ZCBF, ZWU
REAL(KIND=JPRB) :: ZQCMAX, ZLENT, ZLMAX
REAL(KIND=JPRB) :: ZEPS        ! FRACTIONAL ENTRAINMENT RATE   [M^-1]
REAL(KIND=JPRB) :: ZTVENH    ! ENVIRONMENT VIRTUAL TEMPERATURE AT HALF LEVELS (K)  
REAL(KIND=JPRB) :: ZTVUH     ! UPDRAFT VIRTUAL TEMPERATURE AT HALF LEVELS     (K)
REAL(KIND=JPRB) :: ZQSU, ZCOR, ZDQ, ZFACI, ZFACW, ZFAC, &
 & ZESDP,ZDQSDT,ZDTDP,ZDP,ZPDIFFTOP,ZPDIFFBOT,&
 & ZSF,ZQF,ZAW,ZBW,ZCUV,ZMIXUV,ZARG,ZALFAW,ZALFAD,ZFACT1  

REAL(KIND=JPRB) :: ZEPS5,ZESDP5,ZMIXUV5,ZDMIX25,Z1DPH5, &
 & ZDMIXUV5,ZMIX25,ZCBASE5,Z1ZD5  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cuadjtqs.intfb.h"
#include "cuadjtqsad.intfb.h"

!DIR$ VFUNCTION EXPHF
#include "fcttre.h"
#include "fcttread.h"

!----------------------------------------------------------------------
!     0.           INITIALIZE CONSTANTS AND FIELDS
!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CUPDRAAD',0,ZHOOK_HANDLE)
ZC2=RENTRS
ZAW=2.0_JPRB/3._JPRB
ZBW=1.0_JPRB
ZQCMAX=5.E-03_JPRB
ZCUV=1.0_JPRB

LL_LDBASE(:,:)=.FALSE.
ZPHIB5(:)=PGEOH5(:,K_JKSTART+1)
DO JK=1,KLEV
  ZPHIB55(:,JK)=ZPHIB5(:)
ENDDO

JOK(:)=0

ZTU155(:,:)=PTU5(:,:)
ZQU155(:,:)=PQU5(:,:)
ZQU15(:,:)=PQU5(:,:)
ZLU15(:,:)=0.0_JPRB
ZLU25(:,:)=0.0_JPRB
ZSUH15(:,:)=PSUH5(:,:)
I_KKBASE(:)=-1
I_KCBOT2(:,:)=-1
LLGO_ON2(:,:)=.FALSE.

!----------------------------------------------------------------------

!     1.0          DO ASCENT IN SUBCLOUD AND LAYER,
!                  CHECK FOR EXISTENCE OF CONDENSATION LEVEL,
!                  ADJUST T,Q AND L ACCORDINGLY IN *CUADJTQ*,
!                  CHECK FOR BUOYANCY AND SET FLAGS
!                  -------------------------------------
!       ------------------------------------------------------------
!        1.1  DO THE VERTICAL ASCENT UNTIL VELOCITY BECOMES NEGATIVE
!       ------------------------------------------------------------

KLAB(:,1:K_JKSTART)=0

LLGO_ON2(:,K_JKSTART)=LD_LLGO_ON(:)

DO JK=K_JKSTART,2,-1
  DO JL=KIDIA,KFDIA
    IF (LD_LLGO_ON(JL)) THEN
      JOK(JK)=JOK(JK)+1
      ZDZ5(JL,JK)= (PGEOH5(JL,JK) - PGEOH5(JL,JK+1))/RG
      ZEPS5   = ZC2*RG/(PGEO5(JL,JK)-PGEOH5(JL,K_JKSTART+1))+1.E-05_JPRB
      ZMIX5(JL,JK)= 0.5_JPRB*ZDZ5(JL,JK)*ZEPS5
      ZDMIX5(JL,JK)=1.0_JPRB/(1.0_JPRB+ZMIX5(JL,JK))

      ZQF5(JL,JK)= (PQENH5(JL,JK+1) + PQENH5(JL,JK))*0.5_JPRB
      ZSF5(JL,JK)= (PSENH5(JL,JK+1) + PSENH5(JL,JK))*0.5_JPRB

      PQU5(JL,JK)= (PQU5(JL,JK+1)*(1.0_JPRB-ZMIX5(JL,JK))&
       & + 2.0_JPRB*ZQF5(JL,JK)*ZMIX5(JL,JK))*ZDMIX5(JL,JK)  
      PSUH5(JL,JK)= (PSUH5(JL,JK+1)*(1.0_JPRB-ZMIX5(JL,JK))&
       & + 2.0_JPRB*ZSF5(JL,JK)*ZMIX5(JL,JK))*ZDMIX5(JL,JK)  

      ZQOLD5(JL,JK)  = PQU5(JL,JK)
      PTU5(JL,JK) = (PSUH5(JL,JK)-PGEOH5(JL,JK))/RCPD
      ZPH5 (JL)   = PAPH5(JL,JK)

      IF(LMFDUDV) THEN
        ZMIXUV5=ZCUV*ZMIX5(JL,JK)
        ZDMIXUV5=1.0_JPRB/(1.0_JPRB+ZMIXUV5)
        PUU5(JL,JK)= (PUU5(JL,JK+1)*(1.0_JPRB-ZMIXUV5) &
         & + 2.0_JPRB*PUEN5(JL,JK)*ZMIXUV5)*ZDMIXUV5  
        PVU5(JL,JK)= (PVU5(JL,JK+1)*(1.0_JPRB-ZMIXUV5) &
         & + 2.0_JPRB*PVEN5(JL,JK)*ZMIXUV5)*ZDMIXUV5  
      ENDIF

    ENDIF
  ENDDO
  
  DO JL=KIDIA,KFDIA
    ZQU15(JL,JK)=PQU5(JL,JK)
    ZSUH15(JL,JK)=PSUH5(JL,JK)
    ZTU155(JL,JK)=PTU5(JL,JK)
    ZQU155(JL,JK)=PQU5(JL,JK)
  ENDDO

  IK=JK
  ICALL=1
  
  CALL CUADJTQS &
   & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
   & IK,&
   & ZPH5,     PTU5,     PQU5,     LD_LLGO_ON,  ICALL)  

!DIR$ IVDEP
!OCL NOVREC
  DO JL=KIDIA,KFDIA
    IF(LD_LLGO_ON(JL)) THEN

! condensation 

      ZLU15(JL,JK+1)=PLU5(JL,JK+1)

      ZCOND5(JL,JK)=MAX(ZQOLD5(JL,JK)-PQU5(JL,JK),0.0_JPRB)
      ZMIX25=(1.0_JPRB-ZMIX5(JL,JK))*ZDMIX5(JL,JK)
      ZLENT5(JL,JK)=(ZMIX25-1.0_JPRB)*PLU5(JL,JK+1)

! microphysics

      ZLUOLD5(JL,JK)=PLU5(JL,JK+1)
      ZLMAX5(JL,JK)=MAX(ZLUOLD5(JL,JK)+ZCOND5(JL,JK)+ZLENT5(JL,JK),0.0_JPRB)

      I_KCBOT2(JL,JK)=KCBOT(JL)
      ZPHIB55(JL,JK)=ZPHIB5(JL)

      IF (PGEO5(JL,JK)-ZPHIB5(JL)-RDZAUT*RG >= 0.0_JPRB) THEN
        ZARG5(JL,JK)=(260._JPRB-PTU5(JL,JK))/15._JPRB
        ZCBF5(JL,JK)=1.0_JPRB+4._JPRB*MIN(1.0_JPRB,MAX(ZARG5(JL,JK),0.0_JPRB))
        IF (ZCOND5(JL,JK) > 0.0_JPRB .AND. KCBOT(JL) == -1) THEN
          ZPHIB5(JL)=PGEOH5(JL,JK+1)
        ENDIF
        ZZDZ5(JL,JK)=(PGEOH5(JL,JK)-PGEOH5(JL,JK+1))/RG
        IF (PWU2H5(JL,JK+1)-PWU2H5(JL,JK+2) >= 0.0_JPRB .OR. &
        & PGEO5(JL,JK) >= 7.E+04_JPRB) THEN
          ZWU5(JL,JK)=MIN(10._JPRB,SQRT(MAX(0.2_JPRB,PWU2H5(JL,JK+1))))
        ELSE
          ZWU5(JL,JK)=3._JPRB
        ENDIF
        ZD5(JL,JK)=RAUTCV*ZCBF5(JL,JK)*ZZDZ5(JL,JK)/ZWU5(JL,JK)
        ZINT5(JL,JK)=EXP(-ZD5(JL,JK))
        ZLNEW15(JL,JK)=ZLUOLD5(JL,JK)*ZINT5(JL,JK)+(ZCOND5(JL,JK) &
         & +ZLENT5(JL,JK))/ZD5(JL,JK)*(1.0_JPRB-ZINT5(JL,JK))  
        ZLNEW25(JL,JK)=MAX(0.0_JPRB,MIN(ZLMAX5(JL,JK),ZLNEW15(JL,JK)))
      ELSE
        ZLNEW25(JL,JK)=ZLMAX5(JL,JK)
      ENDIF

      ZLNEW35(JL,JK)=MIN(ZQCMAX,ZLNEW25(JL,JK))

      PQPRCV5(JL,JK)=MAX(0.0_JPRB,ZLMAX5(JL,JK)-ZLNEW35(JL,JK))
      PLU5(JL,JK)=ZLNEW35(JL,JK)

      ZLU25(JL,JK)=PLU5(JL,JK)

! frozen water

      PLGLAC5(JL,JK)=PLU5(JL,JK)*((1.0_JPRB-FOEALFCU(PTU5(JL,JK))) &
       & -(1.0_JPRB-FOEALFCU(PTU5(JL,JK+1))))  
           
! update dry static energy after condensation + freezing

      PSUH5(JL,JK) = RCPD*(PTU5(JL,JK)+RALFDCP*PLGLAC5(JL,JK))+PGEOH5(JL,JK)
      
! Buoyancy on half and full levels
         
      ZTVUH5(JL,JK) = (1.0_JPRB+RETV*PQU5(JL,JK)-PLU5(JL,JK) &
       & - PQPRCV5(JL,JK))*PTU5(JL,JK) &
       & + RALFDCP*PLGLAC5(JL,JK)  
      ZTVENH5(JL,JK) = (1.0_JPRB+RETV*PQENH5(JL,JK)) &
       & * (PSENH5(JL,JK)-PGEOH5(JL,JK))/RCPD  
      PBUOH5(JL,JK) = RG*(ZTVUH5(JL,JK)-ZTVENH5(JL,JK))/ZTVENH5(JL,JK)
      ZBUOF5(JL,JK) = (PBUOH5(JL,JK) + PBUOH5(JL,JK+1))*0.5_JPRB

! solve kinetic energy equation

      ZDMIX25=1.0_JPRB/(1.0_JPRB+2.0_JPRB*ZBW*ZMIX5(JL,JK))
      PWU2H5(JL,JK) = (PWU2H5(JL,JK+1)*(1.0_JPRB-2.0_JPRB*ZBW*ZMIX5(JL,JK)) &
       & + 2.0_JPRB*ZAW*ZBUOF5(JL,JK)*ZDZ5(JL,JK))*ZDMIX25  

! first layer with liquid water - find exact cloud base

      IF (PLU5(JL,JK) >0.0_JPRB.AND.KLAB(JL,JK+1)==1) THEN

        I_KKBASE(JL)=JK

        ik=jk+1

        zalfaw5(jl)=foealfa(ptu5(jl,ik))
        z1dph5=1.0_JPRB/PAPH5(JL,IK)
        zqsu15(jl)=FOEEWM(ptu5(JL,IK))*z1dph5
        ZQSU25(jl)=MIN(0.5_JPRB,ZQSU15(jl))
        ZCOR15(jl)=1.0_JPRB/(1.0_JPRB-RETV*ZQSU25(jl))
        ZQSU35(jl)=ZQSU25(jl)*ZCOR15(jl)
        zdq5(jl)=pqu5(jl,ik)-zqsu35(jl)

        zfacw5(jl)=r5les/((ptu5(jl,ik)-r4les)**2)
        zfaci5(jl)=r5ies/((ptu5(jl,ik)-r4ies)**2)
        zfac5(jl)=zalfaw5(jl)*zfacw5(jl) &
         & +(1.-zalfaw5(jl))*zfaci5(jl)  

        zesdp5=foeewm(ptu5(jl,ik))*z1dph5
        zcor25(jl)=1.0_JPRB/(1.0_JPRB-retv*zesdp5)
        zdqsdt5(jl)=zfac5(jl)*zcor25(jl)*zqsu35(jl)
        zdtdp5(jl)=rd*ptu5(jl,ik)/rcpd*z1dph5
        zdp5(jl)=zdq5(jl)/(zdqsdt5(jl)*zdtdp5(jl))
        zcbase5=paph5(jl,ik)+zdp5(jl)
        
! chose nearest half level as cloud base

        zpdifftop5(jl)=zcbase5-paph5(jl,jk)
        zpdiffbot5(jl)=paph5(jl,jk+1)-zcbase5
        
        if(zpdifftop5(jl) > zpdiffbot5(jl) .and. &
           & PWU2H5(JL,JK+1) > 0.0_JPRB &
           & .and. JK < KLEV-1) then  
          KLAB(JL,JK)=2
          KLAB(JL,JK+1)=2
          LL_LDBASE(JL,JK)=.TRUE.
          LDSC(JL)   =.TRUE.
          KBOTSC(JL) =JK+1
          KCBOT(JL)  =JK+1
          PLU5(JL,JK+1)= RLMIN
        elseif((zpdifftop5(jl) <= zpdiffbot5(jl) .or. &
           & (zpdifftop5(jl) > zpdiffbot5(jl) .and. &
           & JK == KLEV-1)) .and. &
           & PWU2H5(JL,JK) > 0.0_JPRB) then  
          KLAB(JL,JK)=2
          LL_LDBASE(JL,JK)=.TRUE.
          LDSC(JL)   =.TRUE.
          KBOTSC(JL) =JK
          KCBOT(JL)  =JK
        endif
      endif

! decide on presence of convection, cloud base and cloud top based on
! kinetic energy

      IF (PWU2H5(JL,JK) < 0.0_JPRB) THEN
        LD_LLGO_ON(JL) = .FALSE.
        IF (PLU5(JL,JK+1)>0.0_JPRB) THEN
          KCTOP(JL)   = JK
          KSTUP(JL)   = K_JKSTART+1
          LDCUM(JL)   = .TRUE.
        ELSE
          LDCUM(JL)   = .FALSE.
          KCBOT(JL)   = -1
          KCTOP(JL)   = -1
        ENDIF
      ELSE
        IF (PLU5(JL,JK)>0.0_JPRB) THEN
          KLAB(JL,JK) = 2
        ELSE
          KLAB(JL,JK) = 1
        ENDIF
      ENDIF

      LLGO_ON2(JL,JK-1)=LD_LLGO_ON(JL)

    ENDIF
  ENDDO

  IF (JOK(JK) == 0) EXIT 

ENDDO

!     -----------------------------------------------------------
!     -----------------------------------------------------------

!     *****               ADJOINT CALCULATIONS             ******

!     -----------------------------------------------------------
!     -----------------------------------------------------------

!*         0.     INITIALIZATIONS
!                 ---------------

ZPHIB(:)=0.0_JPRB

!----------------------------------------------------------------------

!     1.0          DO ASCENT IN SUBCLOUD AND LAYER,
!                  CHECK FOR EXISTENCE OF CONDENSATION LEVEL,
!                  ADJUST T,Q AND L ACCORDINGLY IN *CUADJTQ*,
!                  CHECK FOR BUOYANCY AND SET FLAGS
!                  -------------------------------------
!       ------------------------------------------------------------
!        1.1  DO THE VERTICAL ASCENT UNTIL VELOCITY BECOMES NEGATIVE
!       ------------------------------------------------------------

DO JK=2,K_JKSTART
  IF (JOK(JK) == 0) THEN
    CYCLE
  ELSE
    
    ZCBASE(:)=0.0_JPRB
    ZMIX(:)=0.0_JPRB
    ZDZ(:)=0.0_JPRB
    ZQOLD(:)=0.0_JPRB
    ZPH(:)=0.0_JPRB

!DIR$ IVDEP
!OCL NOVREC

    DO JL=KIDIA,KFDIA

      IF(LLGO_ON2(JL,JK)) THEN
    
! first layer with liquid water - find exact cloud base

        IF (JK == I_KKBASE(JL)) THEN

          ik=jk+1
          z1dph5=1.0_JPRB/PAPH5(JL,IK)

          zdp=0.0_JPRB
          zdq=0.0_JPRB
          zdqsdt=0.0_JPRB
          zdtdp=0.0_JPRB
          zqsu=0.0_JPRB
          zcor=0.0_JPRB
          zfac=0.0_JPRB
          zesdp=0.0_JPRB
          zfacw=0.0_JPRB
          zfaci=0.0_JPRB
          zalfaw=0.0_JPRB
          zpdiffbot=0.0_JPRB
          zpdifftop=0.0_JPRB

! chose nearest half level as cloud base

          IF (ZPDIFFTOP5(JL) > ZPDIFFBOT5(JL) .AND. &
             & PWU2H5(JL,JK+1) > 0.0_JPRB .AND. JK < KLEV-1) THEN  
            PLU(JL,JK+1)=0.0_JPRB
          ENDIF

          paph(jl,jk+1)=paph(jl,jk+1)+zpdiffbot
          zcbase(jl)=zcbase(jl)-zpdiffbot
          zpdiffbot=0.0_JPRB

          zcbase(jl)=zcbase(jl)+zpdifftop
          paph(jl,jk)=paph(jl,jk)-zpdifftop
          zpdifftop=0.0_JPRB

          paph(jl,ik)=paph(jl,ik)+zcbase(jl)
          zdp=zdp+zcbase(jl) 
          zcbase(jl)=0.0_JPRB

          zdq=zdq+zdp*zdp5(jl)/zdq5(jl)
          zdqsdt=zdqsdt-zdp*zdp5(jl)/zdqsdt5(jl)
          zdtdp=zdtdp-zdp*zdp5(jl)/zdtdp5(jl)
          zdp=0.0_JPRB

          ptu(jl,ik)=ptu(jl,ik)+zdtdp*zdtdp5(jl)/ptu5(jl,ik)
          paph(jl,ik)=paph(jl,ik)-zdtdp*zdtdp5(jl)*z1dph5
          zdtdp=0.0_JPRB

          zqsu=zqsu+zdqsdt*zfac5(jl)*zcor25(jl)
          zcor=zcor+zdqsdt*zfac5(jl)*zqsu35(jl)
          zfac=zfac+zdqsdt*zcor25(jl)*zqsu35(jl)
          zdqsdt=0.0_JPRB

          zesdp=zesdp+zcor*retv*(zcor25(jl)**2) 
          zcor=0.0_JPRB

          zalfad=foealfaad(zesdp,ptu5(jl,ik))
          ptu(jl,ik)=ptu(jl,ik)+z1dph5 &
           & *foeewmad(zesdp,ptu5(jl,ik),zalfad)  
          paph(jl,ik)=paph(jl,ik)-zesdp*foeewm(ptu5(jl,ik)) &
           & *(z1dph5**2)  
          zesdp=0.0_JPRB

          zfacw  = zfacw  + zfac* zalfaw5(jl)
          zalfaw = zalfaw + zfac*(zfacw5(jl)-zfaci5(jl))
          zfaci  = zfaci  + zfac* (1.-zalfaw5(jl))
          zfac=0.0_JPRB
         
          ptu(jl,ik)=ptu(jl,ik)-zfaci*2.0_JPRB*zfaci5(jl) &
           & /(ptu5(jl,ik)-r4ies)   
          zfaci=0.0_JPRB
        
          ptu(jl,ik)=ptu(jl,ik)-zfacw*2.0_JPRB*zfacw5(jl) &
           & /(ptu5(jl,ik)-r4les)   
          zfacw=0.0_JPRB
        
          pqu(jl,ik)=pqu(jl,ik)+zdq
          zqsu=zqsu-zdq
          zdq=0.0_JPRB

          ZCOR=ZCOR+ZQSU*ZQSU25(JL)
          ZQSU=ZQSU*ZCOR15(JL)
        
          ZQSU=ZQSU+ZCOR*RETV*(ZCOR15(JL)**2)
          ZCOR=0.0_JPRB
        
          IF (ZQSU15(JL) > 0.5_JPRB) ZQSU=0.0_JPRB
        
          ZALFAD=FOEALFAAD(ZQSU,PTU5(JL,IK))
          PTU(JL,IK)=PTU(JL,IK)+Z1DPH5*FOEEWMAD(ZQSU,PTU5(JL,IK),ZALFAD) 
          PAPH(JL,IK)=PAPH(JL,IK)-ZQSU*FOEEWM(PTU5(JL,IK)) &
           & *(Z1DPH5**2)  
          ZQSU=0.0_JPRB

          PTU(JL,IK)=PTU(JL,IK)+FOEALFAAD(ZALFAW,PTU5(JL,IK))
          ZALFAW=0.0_JPRB

        ENDIF
        
! solve kinetic energy equation

        ZDMIX25=1.0_JPRB/(1.0_JPRB+2.0_JPRB*ZBW*ZMIX5(JL,JK))

        ZBUOF=0.0_JPRB

        PWU2H(JL,JK+1)=PWU2H(JL,JK+1)+PWU2H(JL,JK) &
         & *(1.0_JPRB-2.0_JPRB*ZBW*ZMIX5(JL,JK))*ZDMIX25  
        ZMIX(JL)=ZMIX(JL)-PWU2H(JL,JK)*2.0_JPRB*ZBW &
         & *(PWU2H5(JL,JK+1)+PWU2H5(JL,JK))*ZDMIX25  
        ZDZ(JL)=ZDZ(JL)+PWU2H(JL,JK)*2.0_JPRB*ZAW &
         & *ZBUOF5(JL,JK)*ZDMIX25  
        ZBUOF=ZBUOF+PWU2H(JL,JK)*2.0_JPRB*ZAW &
         & *ZDZ5(JL,JK)*ZDMIX25  
        PWU2H(JL,JK)=0.0_JPRB
      
! Reduce buoyancy perturbation if required
        IF (LREGCV) THEN
          ZBUOF=ZBUOF*0.33_JPRB
        ENDIF

! Buoyancy on half and full levels

        PBUOH(JL,JK  )=PBUOH(JL,JK  )+0.5_JPRB*ZBUOF
        PBUOH(JL,JK+1)=PBUOH(JL,JK+1)+0.5_JPRB*ZBUOF
        ZBUOF=0.0_JPRB
  
        ZTVUH=0.0_JPRB
        ZTVENH=0.0_JPRB

        ZTVUH=ZTVUH+PBUOH(JL,JK)*RG/ZTVENH5(JL,JK)
        ZTVENH=ZTVENH-PBUOH(JL,JK)*RG*ZTVUH5(JL,JK) &
         & /(ZTVENH5(JL,JK)**2)  
        PBUOH(JL,JK)=0.0_JPRB

        PSENH(JL,JK)=PSENH(JL,JK)+ZTVENH &
         & *(1.0_JPRB+RETV*PQENH5(JL,JK))/RCPD  
        PGEOH(JL,JK)=PGEOH(JL,JK)-ZTVENH &
         & *(1.0_JPRB+RETV*PQENH5(JL,JK))/RCPD  
        PQENH(JL,JK)=PQENH(JL,JK)+ZTVENH &
         & *RETV*(PSENH5(JL,JK)-PGEOH5(JL,JK))/RCPD  
        ZTVENH=0.0_JPRB

        PQU(JL,JK)=PQU(JL,JK)+ZTVUH*RETV*PTU5(JL,JK)
        PLU(JL,JK)=PLU(JL,JK)-ZTVUH*PTU5(JL,JK)
        PQPRCV(JL,JK)=PQPRCV(JL,JK)-ZTVUH*PTU5(JL,JK)
        PTU(JL,JK)=PTU(JL,JK)+ZTVUH &
         & *(1.0_JPRB+RETV*PQU5(JL,JK)-ZLU25(JL,JK)-PQPRCV5(JL,JK))   
        PLGLAC(JL,JK)=PLGLAC(JL,JK)+RALFDCP*ZTVUH
        ZTVUH=0.0_JPRB

! update dry static energy after condensation + freezing

        PTU(JL,JK)=PTU(JL,JK)+PSUH(JL,JK)*RCPD
        PLGLAC(JL,JK)=PLGLAC(JL,JK)+PSUH(JL,JK)*RCPD*RALFDCP
        PGEOH(JL,JK)=PGEOH(JL,JK)+PSUH(JL,JK)
        PSUH(JL,JK)=0.0_JPRB
  
! frozen water

        PTU(JL,JK)=PTU(JL,JK)-ZLU25(JL,JK) &
         & *FOEALFCUAD(PLGLAC(JL,JK),PTU5(JL,JK))   
        PTU(JL,JK+1)=PTU(JL,JK+1)+ZLU25(JL,JK) &
         & *FOEALFCUAD(PLGLAC(JL,JK),PTU5(JL,JK+1))  
        PLU(JL,JK)=PLU(JL,JK)+PLGLAC(JL,JK) &
         & *( (1.0_JPRB-FOEALFCU(PTU5(JL,JK))) &
         & -  (1.0_JPRB-FOEALFCU(PTU5(JL,JK+1))) )  
        PLGLAC(JL,JK)=0.0_JPRB
      
! microphysics

        ZLNEW=0.0_JPRB
        ZLMAX=0.0_JPRB
        ZLUOLD=0.0_JPRB
        ZCOND=0.0_JPRB
        ZLENT=0.0_JPRB

        ZLNEW=ZLNEW+PLU(JL,JK)
        PLU(JL,JK)=0.0_JPRB

        IF (ZLMAX5(JL,JK)-ZLNEW35(JL,JK) > 0.0_JPRB) THEN      
          ZLMAX=ZLMAX+PQPRCV(JL,JK)
          ZLNEW=ZLNEW-PQPRCV(JL,JK)
        ENDIF
        PQPRCV(JL,JK)=0.0_JPRB
      
        IF (ZLNEW25(JL,JK) > ZQCMAX) THEN
          ZLNEW=0.0_JPRB
        ENDIF
      
        IF (PGEO5(JL,JK)-ZPHIB55(JL,JK)-RDZAUT*RG >= 0.0_JPRB) THEN

          ZINT=0.0_JPRB
          ZD=0.0_JPRB
          ZCBF=0.0_JPRB
          ZZDZ=0.0_JPRB
          ZWU=0.0_JPRB
          ZARG=0.0_JPRB

          IF (ZLMAX5(JL,JK) < ZLNEW15(JL,JK)) THEN
            IF (ZLMAX5(JL,JK) > 0.0_JPRB) THEN
              ZLMAX=ZLMAX+ZLNEW
              ZLNEW=0.0_JPRB
            ELSE
              ZLNEW=0.0_JPRB
            ENDIF
          ELSE
            IF (ZLNEW15(JL,JK) <= 0.0_JPRB) ZLNEW=0.0_JPRB
          ENDIF

          Z1ZD5=1.0_JPRB/ZD5(JL,JK)
          ZLUOLD= ZLUOLD+ZLNEW*ZINT5(JL,JK)
          ZINT  = ZINT+ZLNEW*(ZLUOLD5(JL,JK) &
           & - (ZCOND5(JL,JK)+ZLENT5(JL,JK))*Z1ZD5)  
          ZCOND = ZCOND+ZLNEW*(1.0_JPRB-ZINT5(JL,JK))*Z1ZD5
          ZLENT = ZLENT+ZLNEW*(1.0_JPRB-ZINT5(JL,JK))*Z1ZD5
          ZD    = ZD-ZLNEW*(ZCOND5(JL,JK)+ZLENT5(JL,JK)) &
           & * (1.0_JPRB-ZINT5(JL,JK))*(Z1ZD5**2)  
          ZLNEW=0.0_JPRB

          ZD=ZD-ZINT*ZINT5(JL,JK)
          ZINT=0.0_JPRB
  
          ZCBF=ZCBF+ZD*ZD5(JL,JK)/ZCBF5(JL,JK)
          ZZDZ=ZZDZ+ZD*ZD5(JL,JK)/ZZDZ5(JL,JK)
          ZWU=ZWU-ZD*ZD5(JL,JK)/ZWU5(JL,JK)
          ZD=0.0_JPRB

          IF ( (PWU2H5(JL,JK+1)-PWU2H5(JL,JK+2) >= 0.0_JPRB .OR. &
        &       PGEO5(JL,JK) >= 7.E+04_JPRB) .AND. &
        &      PWU2H5(JL,JK+1) > 0.2_JPRB .AND. PWU2H5(JL,JK+1) < 100._JPRB) THEN
            PWU2H(JL,JK+1)=PWU2H(JL,JK+1)+ZWU*0.5_JPRB/ZWU5(JL,JK)
          ENDIF
          ZWU=0.0_JPRB 
        
          PGEOH(JL,JK)=PGEOH(JL,JK)+ZZDZ/RG
          PGEOH(JL,JK+1)=PGEOH(JL,JK+1)-ZZDZ/RG
          ZZDZ=0.0_JPRB

          IF (ZCOND5(JL,JK) > 0.0_JPRB .AND. I_KCBOT2(JL,JK) == -1) THEN
            PGEOH(JL,JK+1)=PGEOH(JL,JK+1)+ZPHIB(JL)
            ZPHIB(JL)=0.0_JPRB
          ENDIF
        
          IF (ZARG5(JL,JK) > 0.0_JPRB .AND. ZARG5(JL,JK) < 1.0_JPRB) THEN
            ZARG=ZARG+4._JPRB*ZCBF
          ENDIF
          ZCBF=0.0_JPRB
        
          PTU(JL,JK)=PTU(JL,JK)-ZARG/15._JPRB
          ZARG=0.0_JPRB

        ELSE
          ZLMAX=ZLMAX+ZLNEW
          ZLNEW=0.0_JPRB
        ENDIF

        IF (ZLUOLD5(JL,JK)+ZCOND5(JL,JK)+ZLENT5(JL,JK) > 0.0_JPRB) THEN
          ZLUOLD=ZLUOLD+ZLMAX
          ZCOND=ZCOND+ZLMAX
          ZLENT=ZLENT+ZLMAX
        ENDIF
        ZLMAX=0.0_JPRB
      
        PLU(JL,JK+1)=PLU(JL,JK+1)+ZLUOLD
        ZLUOLD=0.0_JPRB

! condensation

        ZMIX25=(1.0_JPRB-ZMIX5(JL,JK))*ZDMIX5(JL,JK)
        ZMIX(JL)=ZMIX(JL)-ZLENT*ZDMIX5(JL,JK)*(ZMIX25+1.0_JPRB) &
         & *ZLU15(JL,JK+1)  
        PLU(JL,JK+1)=PLU(JL,JK+1)+ZLENT*(ZMIX25-1.0_JPRB)
        ZLENT=0.0_JPRB

        IF (ZQOLD5(JL,JK)-PQU5(JL,JK) > 0.0_JPRB) THEN
          ZQOLD(JL)=ZQOLD(JL)+ZCOND
          PQU(JL,JK)=PQU(JL,JK)-ZCOND
        ENDIF
        ZCOND=0.0_JPRB

! ENDIF LLGO_ON2(JL,JK)
      ENDIF

      ZPH5(JL)= PAPH5(JL,JK)
      LD_LLGO_ON(JL)=LLGO_ON2(JL,JK)

! LOOP OVER JL
    ENDDO

    IK=JK
    ICALL=1

    CALL CUADJTQSAD &
     & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
     & IK,&
     & ZPH5,     ZTU155,   ZQU155,&
     & ZPH,      PTU,      PQU,      LD_LLGO_ON,   ICALL)  

    DO JL=KIDIA,KFDIA
      IF (LLGO_ON2(JL,JK)) THEN

        IF(LMFDUDV) THEN
    
          ZMIXUV5=ZCUV*ZMIX5(JL,JK)
          ZDMIXUV5=1.0_JPRB/(1.0_JPRB+ZMIXUV5)
          ZMIXUV=0.0_JPRB

          PVU(JL,JK+1)=PVU(JL,JK+1)+PVU(JL,JK) &
           & *(1.0_JPRB-ZMIXUV5)*ZDMIXUV5  
          ZMIXUV=ZMIXUV+PVU(JL,JK)*(2.0_JPRB*PVEN5(JL,JK) &
           & -PVU5(JL,JK+1)-PVU5(JL,JK))*ZDMIXUV5  
          PVEN(JL,JK)=PVEN(JL,JK)+PVU(JL,JK) &
           & *2.0_JPRB*ZMIXUV5*ZDMIXUV5  
          PVU(JL,JK)=0.0_JPRB
        
          PUU(JL,JK+1)=PUU(JL,JK+1)+PUU(JL,JK) &
           & *(1.0_JPRB-ZMIXUV5)*ZDMIXUV5  
          ZMIXUV=ZMIXUV+PUU(JL,JK)*(2.0_JPRB*PUEN5(JL,JK) &
           & -PUU5(JL,JK+1)-PUU5(JL,JK))*ZDMIXUV5  
          PUEN(JL,JK)=PUEN(JL,JK)+PUU(JL,JK) &
           & *2.0_JPRB*ZMIXUV5*ZDMIXUV5  
          PUU(JL,JK)=0.0_JPRB

          ZMIX(JL)=ZMIX(JL)+ZCUV*ZMIXUV
          ZMIXUV=0.0_JPRB
        ENDIF

        PAPH(JL,JK)=PAPH(JL,JK)+ZPH(JL) 
        ZPH(JL)=0.0_JPRB
 
        PSUH(JL,JK)=PSUH(JL,JK)+PTU(JL,JK)/RCPD
        PGEOH(JL,JK)=PGEOH(JL,JK)-PTU(JL,JK)/RCPD
        PTU(JL,JK)=0.0_JPRB
    
        PQU(JL,JK)=PQU(JL,JK)+ZQOLD(JL)
        ZQOLD(JL)=0.0_JPRB

        ZSF=0.0_JPRB

        PSUH(JL,JK+1)=PSUH(JL,JK+1)+PSUH(JL,JK) &
         & *(1.0_JPRB-ZMIX5(JL,JK))*ZDMIX5(JL,JK)   
        ZMIX(JL)=ZMIX(JL)+PSUH(JL,JK)*(2.0_JPRB*ZSF5(JL,JK) &
         & -PSUH5(JL,JK+1)-ZSUH15(JL,JK))*ZDMIX5(JL,JK)   
        ZSF=ZSF+PSUH(JL,JK)*2.0_JPRB*ZMIX5(JL,JK)*ZDMIX5(JL,JK) 
        PSUH(JL,JK)=0.0_JPRB
  
        ZQF=0.0_JPRB

        PQU(JL,JK+1)=PQU(JL,JK+1)+PQU(JL,JK) &
         & *(1.0_JPRB-ZMIX5(JL,JK))*ZDMIX5(JL,JK)   
        ZMIX(JL)=ZMIX(JL)+PQU(JL,JK)*(2.0_JPRB*ZQF5(JL,JK) &
         & -PQU5(JL,JK+1)-ZQU15(JL,JK))*ZDMIX5(JL,JK)   
        ZQF=ZQF+PQU(JL,JK)*2.0_JPRB*ZMIX5(JL,JK)*ZDMIX5(JL,JK) 
        PQU(JL,JK)=0.0_JPRB
  
        PSENH(JL,JK+1)=PSENH(JL,JK+1)+ZSF*0.5_JPRB
        PSENH(JL,JK  )=PSENH(JL,JK  )+ZSF*0.5_JPRB
        ZSF=0.0_JPRB

        PQENH(JL,JK+1)=PQENH(JL,JK+1)+ZQF*0.5_JPRB
        PQENH(JL,JK  )=PQENH(JL,JK  )+ZQF*0.5_JPRB
        ZQF=0.0_JPRB

        ZEPS=0.0_JPRB

        ZEPS5=ZC2*RG/(PGEO5(JL,JK)-PGEOH5(JL,K_JKSTART+1))+1.E-05_JPRB

        ZEPS=ZEPS+ZMIX(JL)*0.5_JPRB*ZDZ5(JL,JK)
        ZDZ(JL)=ZDZ(JL)+ZMIX(JL)*0.5_JPRB*ZEPS5
        ZMIX(JL)=0.0_JPRB
 
        ZFACT1=ZC2*RG/(PGEO5(JL,JK)-PGEOH5(JL,K_JKSTART+1))**2
        PGEO(JL,JK)=PGEO(JL,JK)-ZEPS*ZFACT1
        PGEOH(JL,K_JKSTART+1)=PGEOH(JL,K_JKSTART+1)+ZEPS*ZFACT1
        ZEPS=0.0_JPRB

        PGEOH(JL,JK)=PGEOH(JL,JK)+ZDZ(JL)/RG
        PGEOH(JL,JK+1)=PGEOH(JL,JK+1)-ZDZ(JL)/RG
        ZDZ(JL)=0.0_JPRB
              
! ENDIF LLGO_ON2(JL,JK)
      ENDIF
! LOOP OVER JL
    ENDDO

! ENDIF JOK(JK)=0
  ENDIF

! LOOP OVER JK
ENDDO

!----------------------------------------------------------------------
!     0.           INITIALIZE FIELDS
!----------------------------------------------------------------------

DO JL=KIDIA,KFDIA
  PGEOH(JL,K_JKSTART+1)=PGEOH(JL,K_JKSTART+1)+ZPHIB(JL)
  ZPHIB(JL)=0.0_JPRB
ENDDO

IF (LHOOK) CALL DR_HOOK('CUPDRAAD',1,ZHOOK_HANDLE)
END SUBROUTINE CUPDRAAD
