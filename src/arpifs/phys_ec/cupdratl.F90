SUBROUTINE CUPDRATL &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & K_JKSTART,  LD_LLGO_ON,&
 & PQENH5,   PGEOH5,   PAPH5,&
 & PQHFL5,   PAHFS5,&
 & PQEN5,    PGEO5,&
 & PUEN5,    PVEN5,&
 & PTU5,     PQU5,     PLU5,     PUU5,     PVU5,&
 & PSENH5,   PWU2H5,   PSUH5,&
 & pbuoh5,   pwubase5, PLGLAC5,  PQPRCV5,&
 & KLAB,     LDCUM,    LDSC,     KCBOT,&
 & KBOTSC,   KCTOP,    KSTUP,&
 & PQENH,    PGEOH,    PAPH,&
 & PQHFL,    PAHFS,&
 & PQEN,     PGEO,&
 & PUEN,     PVEN,&
 & PTU,      PQU,      PLU,      PUU,      PVU,&
 & PSENH,    PWU2H,    PSUH,&
 & pbuoh,    pwubase,  PLGLAC,   PQPRCV )  

!          THIS ROUTINE CALCULATES CHARACTERISTICS OF 
!          THE CUMULUS UPDRAFTS, CLOUD BASE HEIGHT AND 
!          CLOUD TOP HEIGHT
!          (TANGENT LINEAR VERSION)

!          Ph Lopez (ECMWF) (05/2002) 
!          inspired from A. Pier Siebesma (KNMI)
!          and C. Jakob (ECMWF) (01/2001)

!          PURPOSE.
!          --------
!          TO PRODUCE UPDRAFT CALCULATION, CLOUD BASE AND CLOUD \
!          TOP VALUES FOR SIMPLIFIED CONVECTIVE PARAMETRIZATION

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM *CUBASEN2TL*.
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
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLAB(KLON,KLEV) 
LOGICAL           ,INTENT(OUT)   :: LDCUM(KLON) 
LOGICAL           ,INTENT(OUT)   :: LDSC(KLON) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KCBOT(KLON) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KBOTSC(KLON) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KCTOP(KLON) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KSTUP(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQENH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH(KLON,KLEV+1) 
REAL(KIND=JPRB)                  :: PQHFL(KLON,KLEV+1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PAHFS(KLON,KLEV+1) ! Argument NOT used
REAL(KIND=JPRB)                  :: PQEN(KLON,KLEV) ! Argument NOT used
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
REAL(KIND=JPRB)                  :: PWUBASE(KLON) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLGLAC(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQPRCV(KLON,KLEV) 
!             LOCAL STORAGE
!             ----- -------

LOGICAL ::     LL_LDBASE(KLON)

INTEGER(KIND=JPIM) :: ICALL, IK, JOK, JK, JL 

REAL(KIND=JPRB) :: ZQOLD5(KLON),ZPH5(KLON)
REAL(KIND=JPRB) :: ZMIX5(KLON),ZDMIX5(KLON)
REAL(KIND=JPRB) :: ZDZ5(KLON),zcbase5(klon)
REAL(KIND=JPRB) :: ZPHIB5(KLON)

REAL(KIND=JPRB) :: ZQOLD(KLON),ZPH(KLON)
REAL(KIND=JPRB) :: ZMIX(KLON)       
REAL(KIND=JPRB) :: ZDZ(KLON),zcbase(klon)
REAL(KIND=JPRB) :: ZPHIB(KLON)

REAL(KIND=JPRB) :: ZBUOF, ZC2, ZLUOLD, ZZDZ
REAL(KIND=JPRB) :: ZD, ZCOND, ZINT, ZLNEW, ZCBF, ZWU
REAL(KIND=JPRB) :: ZQCMAX, ZLENT, ZLMAX
REAL(KIND=JPRB) :: ZEPS        ! FRACTIONAL ENTRAINMENT RATE   [M^-1]
REAL(KIND=JPRB) :: ZTVENH    ! ENVIRONMENT VIRTUAL TEMPERATURE AT HALF LEVELS (K)  
REAL(KIND=JPRB) :: ZTVUH     ! UPDRAFT VIRTUAL TEMPERATURE AT HALF LEVELS     (K)
REAL(KIND=JPRB) :: ZQSU, ZCOR, ZDQ, ZFACI, ZFACW, ZFAC, &
 & ZESDP,ZDQSDT,ZDTDP,ZDP,ZPDIFFTOP,ZPDIFFBOT,&
 & ZSF,ZQF,ZAW,ZBW,ZCUV,ZMIXUV,ZARG,ZALFAW  

REAL(KIND=JPRB) :: ZBUOF5, ZLUOLD5, ZZDZ5, ZFACI5, ZFACW5, ZFAC5
REAL(KIND=JPRB) :: ZD5, ZCOND5, ZINT5, ZLNEW5, ZCBF5, ZWU5
REAL(KIND=JPRB) :: ZLENT5, ZLMAX5
REAL(KIND=JPRB) ::  ZEPS5, ZTVENH5, ZTVUH5, ZQSU5, ZCOR5, ZDQ5,&
 & ZALFAW5,ZESDP5,ZDQSDT5,ZDTDP5,ZDP5,ZPDIFFTOP5,ZPDIFFBOT5,&
 & ZSF5,ZQF5,ZMIXUV5,ZARG5,ZDMIX25,Z1DPH5,ZDMIXUV5,&
 & ZMIX25  
REAL(KIND=JPRB) :: ZFACT1
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cuadjtqstl.intfb.h"

!DIR$ VFUNCTION EXPHF
#include "fcttre.h"
#include "fcttretl.h"

!----------------------------------------------------------------------
!     0.           INITIALIZE CONSTANTS AND FIELDS
!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CUPDRATL',0,ZHOOK_HANDLE)
ZC2=RENTRS
ZAW=2.0_JPRB/3._JPRB
ZBW=1.0_JPRB
ZQCMAX=5.E-03_JPRB
ZCUV=1.0_JPRB

DO JL=KIDIA,KFDIA
  ZPHIB5(JL)=PGEOH5(JL,K_JKSTART+1)
  ZPHIB(JL)=PGEOH(JL,K_JKSTART+1)
ENDDO

!----------------------------------------------------------------------

!     1.0          DO ASCENT IN SUBCLOUD AND LAYER,
!                  CHECK FOR EXISTENCE OF CONDENSATION LEVEL,
!                  ADJUST T,Q AND L ACCORDINGLY IN *CUADJTQ*,
!                  CHECK FOR BUOYANCY AND SET FLAGS
!                  -------------------------------------
!       ------------------------------------------------------------
!        1.1  DO THE VERTICAL ASCENT UNTIL VELOCITY BECOMES NEGATIVE
!       ------------------------------------------------------------

DO JK=K_JKSTART,2,-1
  JOK=0
  DO JL=KIDIA,KFDIA
    IF (LD_LLGO_ON(JL)) THEN
      JOK=JOK+1
      ZDZ5(JL)= (PGEOH5(JL,JK) - PGEOH5(JL,JK+1))/RG
      ZDZ(JL) = (PGEOH(JL,JK) - PGEOH(JL,JK+1))/RG

      ZEPS5   = ZC2*RG/(PGEO5(JL,JK)-PGEOH5(JL,K_JKSTART+1))+1.E-05_JPRB
      ZFACT1  = ZC2*RG/(PGEO5(JL,JK)-PGEOH5(JL,K_JKSTART+1))**2
      ZEPS    = -ZFACT1*(PGEO(JL,JK)-PGEOH(JL,K_JKSTART+1))

      ZMIX5(JL)= 0.5_JPRB*ZDZ5(JL)*ZEPS5
      ZMIX(JL)= 0.5_JPRB*(ZDZ5(JL)*ZEPS+ZDZ(JL)*ZEPS5)
      ZDMIX5(JL)=1.0_JPRB/(1.0_JPRB+ZMIX5(JL))

      ZQF5= (PQENH5(JL,JK+1) + PQENH5(JL,JK))*0.5_JPRB
      ZQF = (PQENH (JL,JK+1) + PQENH (JL,JK))*0.5_JPRB
      ZSF5= (PSENH5(JL,JK+1) + PSENH5(JL,JK))*0.5_JPRB
      ZSF = (PSENH (JL,JK+1) + PSENH (JL,JK))*0.5_JPRB

      PQU5(JL,JK)= (PQU5(JL,JK+1)*(1.0_JPRB-ZMIX5(JL))&
       & + 2.0_JPRB*ZQF5*ZMIX5(JL))*ZDMIX5(JL)  
      PQU(JL,JK)=( PQU(JL,JK+1)*(1.0_JPRB-ZMIX5(JL)) &
       & -  PQU5(JL,JK+1)*ZMIX(JL) &
       & +  2.0_JPRB*(ZQF*ZMIX5(JL)+ZQF5*ZMIX(JL)) &
       & - PQU5(JL,JK)*ZMIX(JL) ) * ZDMIX5(JL)   
      PSUH5(JL,JK)= (PSUH5(JL,JK+1)*(1.0_JPRB-ZMIX5(JL))&
       & + 2.0_JPRB*ZSF5*ZMIX5(JL))*ZDMIX5(JL)  
      PSUH(JL,JK)=( PSUH(JL,JK+1)*(1.0_JPRB-ZMIX5(JL)) &
       & -  PSUH5(JL,JK+1)*ZMIX(JL) &
       & +  2.0_JPRB*(ZSF*ZMIX5(JL)+ZSF5*ZMIX(JL)) &
       & - PSUH5(JL,JK)*ZMIX(JL) ) * ZDMIX5(JL)   

      ZQOLD5(JL)  = PQU5(JL,JK)
      ZQOLD(JL)   = PQU(JL,JK)
      PTU5(JL,JK) = (PSUH5(JL,JK)-PGEOH5(JL,JK))/RCPD
      PTU (JL,JK) = (PSUH(JL,JK)-PGEOH(JL,JK))/RCPD
      ZPH5 (JL)   = PAPH5(JL,JK)
      ZPH  (JL)   = PAPH(JL,JK)

      IF(LMFDUDV) THEN

        ZMIXUV5=ZCUV*ZMIX5(JL)
        ZMIXUV=ZCUV*ZMIX(JL)
        ZDMIXUV5=1.0_JPRB/(1.0_JPRB+ZMIXUV5)

        PUU5(JL,JK)= (PUU5(JL,JK+1)*(1.0_JPRB-ZMIXUV5) &
         & + 2.0_JPRB*PUEN5(JL,JK)*ZMIXUV5)*ZDMIXUV5  
        PUU(JL,JK)=( PUU(JL,JK+1)*(1.0_JPRB-ZMIXUV5) &
         & -  PUU5(JL,JK+1)*ZMIXUV &
         & + 2.0_JPRB*(PUEN(JL,JK)*ZMIXUV5+PUEN5(JL,JK)*ZMIXUV) &
         & - ZMIXUV*PUU5(JL,JK) )*ZDMIXUV5  

        PVU5(JL,JK)= (PVU5(JL,JK+1)*(1.0_JPRB-ZMIXUV5) &
         & + 2.0_JPRB*PVEN5(JL,JK)*ZMIXUV5)*ZDMIXUV5  
        PVU(JL,JK)=( PVU(JL,JK+1)*(1.0_JPRB-ZMIXUV5) &
         & -  PVU5(JL,JK+1)*ZMIXUV &
         & + 2.0_JPRB*(PVEN(JL,JK)*ZMIXUV5+PVEN5(JL,JK)*ZMIXUV) &
         & - ZMIXUV*PVU5(JL,JK) )*ZDMIXUV5   
      ENDIF

    ENDIF
  ENDDO
  
  IK=JK
  ICALL=1
  
  CALL CUADJTQSTL &
   & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
   & IK,&
   & ZPH5,     PTU5,     PQU5,&
   & ZPH,      PTU,      PQU,      LD_LLGO_ON,   ICALL)  

!DIR$ IVDEP
!OCL NOVREC

  DO JL=KIDIA,KFDIA
    IF(LD_LLGO_ON(JL)) THEN

! condensation 

      ZCOND5=MAX(ZQOLD5(JL)-PQU5(JL,JK),0.0_JPRB)
      IF (ZQOLD5(JL)-PQU5(JL,JK) > 0.0_JPRB) THEN
        ZCOND=ZQOLD(JL)-PQU(JL,JK)
      ELSE
        ZCOND=0.0_JPRB
      ENDIF
      ZMIX25=(1.0_JPRB-ZMIX5(JL))*ZDMIX5(JL)
      ZLENT5=(ZMIX25-1.0_JPRB)*PLU5(JL,JK+1)
      ZLENT= -ZMIX(JL)*ZDMIX5(JL)*(ZMIX25+1.0_JPRB)*PLU5(JL,JK+1) &
       & + (ZMIX25-1.0_JPRB)*PLU(JL,JK+1)  

! microphysics

      ZLUOLD5=PLU5(JL,JK+1)
      ZLUOLD=PLU(JL,JK+1)
      ZLMAX5=MAX(ZLUOLD5+ZCOND5+ZLENT5,0.0_JPRB)
      IF (ZLUOLD5+ZCOND5+ZLENT5 > 0.0_JPRB) THEN
        ZLMAX=ZLUOLD+ZCOND+ZLENT
      ELSE
        ZLMAX=0.0_JPRB
      ENDIF

      IF (PGEO5(JL,JK)-ZPHIB5(JL)-RDZAUT*RG >= 0.0_JPRB) THEN
        ZARG5=(260._JPRB-PTU5(JL,JK))/15._JPRB
        ZARG=-PTU(JL,JK)/15._JPRB
        ZCBF5=1.0_JPRB+4._JPRB*MIN(1.0_JPRB,MAX(ZARG5,0.0_JPRB))
        IF (ZARG5 > 0.0_JPRB .AND. ZARG5 < 1.0_JPRB) THEN
          ZCBF=4._JPRB*ZARG
        ELSE
          ZCBF=0.0_JPRB
        ENDIF

        IF (ZCOND5 > 0.0_JPRB .AND. KCBOT(JL) == -1) THEN
          ZPHIB5(JL)=PGEOH5(JL,JK+1)
          ZPHIB(JL)=PGEOH(JL,JK+1)
        ENDIF
     
        ZZDZ5=(PGEOH5(JL,JK)-PGEOH5(JL,JK+1))/RG
        ZZDZ=(PGEOH(JL,JK)-PGEOH(JL,JK+1))/RG

        IF (PWU2H5(JL,JK+1)-PWU2H5(JL,JK+2) >= 0.0_JPRB .OR. &
        & PGEO5(JL,JK) >= 7.E+04_JPRB) THEN
          ZWU5=MIN(10._JPRB,SQRT(MAX(0.2_JPRB,PWU2H5(JL,JK+1))))
          IF (PWU2H5(JL,JK+1) > 0.2_JPRB .AND. PWU2H5(JL,JK+1) < 100._JPRB) THEN
            ZWU=0.5_JPRB*PWU2H(JL,JK+1)/ZWU5
          ELSE
            ZWU=0._JPRB
          ENDIF
        ELSE
          ZWU5=3._JPRB
          ZWU =0._JPRB
        ENDIF

        ZD5=RAUTCV*ZCBF5*ZZDZ5/ZWU5
        ZD=ZD5*(ZCBF/ZCBF5+ZZDZ/ZZDZ5-ZWU/ZWU5)
        ZINT5=EXP(-ZD5)
        ZINT=-ZD*ZINT5
        ZLNEW5=ZLUOLD5*ZINT5+(ZCOND5+ZLENT5)/ZD5*(1.0_JPRB-ZINT5)
        ZLNEW=ZLUOLD*ZINT5+ZLUOLD5*ZINT+((ZCOND+ZLENT)*(1.0_JPRB-ZINT5) &
         & -(ZCOND5+ZLENT5)*(ZINT+ZD*(1.0_JPRB-ZINT5)/ZD5))/ZD5  

        IF (ZLMAX5 < ZLNEW5) THEN
          IF (ZLMAX5 > 0.0_JPRB) THEN
            ZLNEW=ZLMAX
          ELSE
            ZLNEW=0.0_JPRB
          ENDIF
        ELSE
          IF (ZLNEW5 <= 0.0_JPRB) ZLNEW=0.0_JPRB
        ENDIF
        ZLNEW5=MAX(0.0_JPRB,MIN(ZLMAX5,ZLNEW5))

      ELSE
        ZLNEW5=ZLMAX5
        ZLNEW=ZLMAX
      ENDIF

      IF (ZLNEW5 > ZQCMAX) THEN
        ZLNEW=0.0_JPRB
      ENDIF
      ZLNEW5=MIN(ZQCMAX,ZLNEW5)

      PQPRCV5(JL,JK)=MAX(0.0_JPRB,ZLMAX5-ZLNEW5)
      IF (ZLMAX5-ZLNEW5 > 0.0_JPRB) THEN
        PQPRCV(JL,JK)=ZLMAX-ZLNEW
      ELSE
        PQPRCV(JL,JK)=0.0_JPRB
      ENDIF
      PLU5(JL,JK)=ZLNEW5
      PLU(JL,JK)=ZLNEW

! frozen water

      PLGLAC5(JL,JK)=PLU5(JL,JK)*((1.0_JPRB-FOEALFCU(PTU5(JL,JK))) &
       & -(1.0_JPRB-FOEALFCU(PTU5(JL,JK+1))))  
      PLGLAC(JL,JK)=PLU5(JL,JK)*(-FOEALFCUTL(PTU(JL,JK),PTU5(JL,JK)) &
       & +FOEALFCUTL(PTU(JL,JK+1),PTU5(JL,JK+1))) &
       & +PLU(JL,JK)*((1.0_JPRB-FOEALFCU(PTU5(JL,JK))) &
       & -(1.0_JPRB-FOEALFCU(PTU5(JL,JK+1))))  
           
! update dry static energy after condensation + freezing

      PSUH5(JL,JK) = RCPD*(PTU5(JL,JK)+RALFDCP*PLGLAC5(JL,JK))+PGEOH5(JL,JK)
      PSUH(JL,JK)  = RCPD*(PTU (JL,JK)+RALFDCP*PLGLAC (JL,JK))+PGEOH (JL,JK)
      
! Buoyancy on half and full levels
         
      ZTVUH5 = (1.0_JPRB+RETV*PQU5(JL,JK)-PLU5(JL,JK)-PQPRCV5(JL,JK))*PTU5(JL,JK)&
       & + RALFDCP*PLGLAC5(JL,JK)  
      ZTVUH  = (RETV*PQU(JL,JK)-PLU(JL,JK)-PQPRCV(JL,JK))*PTU5(JL,JK)&
       & + (1.0_JPRB+RETV*PQU5(JL,JK)-PLU5(JL,JK)-PQPRCV5(JL,JK))*PTU(JL,JK)&
       & + RALFDCP*PLGLAC(JL,JK)  
      ZTVENH5 = (1.0_JPRB+RETV*PQENH5(JL,JK)) &
       & * (PSENH5(JL,JK)-PGEOH5(JL,JK))/RCPD  
      ZTVENH  = ((1.0_JPRB+RETV*PQENH5(JL,JK))*(PSENH(JL,JK)-PGEOH(JL,JK)) &
       & + RETV*PQENH(JL,JK)*(PSENH5(JL,JK)-PGEOH5(JL,JK)))/RCPD   
      PBUOH5(JL,JK) = RG*(ZTVUH5-ZTVENH5)/ZTVENH5
      PBUOH(JL,JK)  = RG*(ZTVUH*ZTVENH5-ZTVUH5*ZTVENH)/(ZTVENH5**2)
      ZBUOF5 = (PBUOH5(JL,JK) + PBUOH5(JL,JK+1))*0.5_JPRB
      ZBUOF  = (PBUOH(JL,JK)  + PBUOH(JL,JK+1)) *0.5_JPRB

! Reduce buoyancy perturbation if required
      IF (LREGCV) THEN
        ZBUOF=ZBUOF*0.33_JPRB
      ENDIF

! solve kinetic energy equation

      ZDMIX25=1.0_JPRB/(1.0_JPRB+2.0_JPRB*ZBW*ZMIX5(JL))
      PWU2H5(JL,JK) = (PWU2H5(JL,JK+1)*(1.0_JPRB-2.0_JPRB*ZBW*ZMIX5(JL)) &
       & + 2.0_JPRB*ZAW*ZBUOF5*ZDZ5(JL))*ZDMIX25  
      PWU2H(JL,JK) =( PWU2H(JL,JK+1)*(1.0_JPRB-2.0_JPRB*ZBW*ZMIX5(JL)) &
       & - 2.0_JPRB*ZBW*ZMIX(JL)*(PWU2H5(JL,JK+1)+PWU2H5(JL,JK)) &
       & + 2.0_JPRB*ZAW*(ZBUOF5*ZDZ(JL)+ZBUOF*ZDZ5(JL)) )*ZDMIX25  

! first layer with liquid water - find exact cloud base

      IF (PLU5(JL,JK) >0.0_JPRB.AND.KLAB(JL,JK+1)==1) THEN
        
        ik=jk+1

        zalfaw5=foealfa(ptu5(jl,ik))
        zalfaw=foealfatl(ptu(jl,ik),ptu5(jl,ik))
        z1dph5=1.0_JPRB/PAPH5(JL,IK)
        zqsu5=FOEEWM(ptu5(JL,IK))*z1dph5
        zqsu=(FOEEWMTL(ptu(JL,IK),ptu5(JL,IK),zalfaw)*paph5(jl,ik) &
         & -FOEEWM(ptu5(JL,IK))*paph(jl,ik))*(z1dph5**2)  
        IF (ZQSU5 > 0.5_JPRB) ZQSU=0.0_JPRB
        ZQSU5=MIN(0.5_JPRB,ZQSU5)
        ZCOR5=1.0_JPRB/(1.0_JPRB-RETV*ZQSU5)
        ZCOR=RETV*ZQSU*(ZCOR5**2)
        ZQSU=ZQSU5*ZCOR+ZQSU*ZCOR5
        ZQSU5=ZQSU5*ZCOR5
        zdq5=pqu5(jl,ik)-zqsu5
        zdq=pqu(jl,ik)-zqsu

        zfacw5=r5les/((ptu5(jl,ik)-r4les)**2)
        zfacw=-2.0_JPRB*ptu(jl,ik)*zfacw5/(ptu5(jl,ik)-r4les)
        zfaci5=r5ies/((ptu5(jl,ik)-r4ies)**2)
        zfaci=-2.0_JPRB*ptu(jl,ik)*zfaci5/(ptu5(jl,ik)-r4ies)
        zfac5=zalfaw5*zfacw5+(1.-zalfaw5)*zfaci5
        zfac=zalfaw5*zfacw+zalfaw*zfacw5+(1.-zalfaw5)*zfaci-zalfaw*zfaci5

        zesdp5=foeewm(ptu5(jl,ik))*z1dph5
        zesdp=(foeewmtl(ptu(jl,ik),ptu5(jl,ik),zalfaw)*paph5(jl,ik) &
         & - foeewm(ptu5(jl,ik))*paph(jl,ik))*(z1dph5**2)  
        zcor5=1.0_JPRB/(1.0_JPRB-retv*zesdp5)
        zcor=retv*zesdp*(zcor5**2)
        zdqsdt5=zfac5*zcor5*zqsu5
        zdqsdt=zfac5*zcor5*zqsu+zfac5*zcor*zqsu5+zfac*zcor5*zqsu5
        zdtdp5=rd*ptu5(jl,ik)/rcpd*z1dph5
        zdtdp=zdtdp5*(ptu(jl,ik)/ptu5(jl,ik)-paph(jl,ik)*z1dph5)
        zdp5=zdq5/(zdqsdt5*zdtdp5)
        zdp=zdp5*(zdq/zdq5-zdqsdt/zdqsdt5-zdtdp/zdtdp5)
        zcbase5(jl)=paph5(jl,ik)+zdp5
        zcbase(jl)=paph(jl,ik)+zdp
        
! chose nearest half level as cloud base

        zpdifftop5=zcbase5(jl)-paph5(jl,jk)
        zpdifftop=zcbase(jl)-paph(jl,jk)
        zpdiffbot5=paph5(jl,jk+1)-zcbase5(jl)
        zpdiffbot=paph(jl,jk+1)-zcbase(jl)
        
        if(zpdifftop5 > zpdiffbot5 .and. PWU2H5(JL,JK+1) > 0.0_JPRB &
           & .and. JK < KLEV-1) then  
          KLAB(JL,JK)=2
          KLAB(JL,JK+1)=2
          LL_LDBASE(JL) =.TRUE.
          LDSC(JL)   =.TRUE.
          KBOTSC(JL) =JK+1
          KCBOT(JL)  =JK+1
          PLU5(JL,JK+1)= RLMIN
          PLU(JL,JK+1) = 0.0_JPRB
        elseif((zpdifftop5 <= zpdiffbot5 .or. &
           & (zpdifftop5 > zpdiffbot5 .and. JK == KLEV-1)) .and. &
           & PWU2H5(JL,JK) > 0.0_JPRB) then  
          KLAB(JL,JK)=2
          LL_LDBASE(JL) =.TRUE.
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
    ENDIF
  ENDDO

  IF (JOK == 0) EXIT

ENDDO

IF (LHOOK) CALL DR_HOOK('CUPDRATL',1,ZHOOK_HANDLE)
END SUBROUTINE CUPDRATL
