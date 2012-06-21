SUBROUTINE CUPDRA &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & K_JKSTART,  LD_LLGO_ON,&
 & PQENH,    PGEOH,    PAPH,&
 & PQHFL,    PAHFS,&
 & PQEN,     PGEO,&
 & PUEN,     PVEN,&
 & PTU,      PQU,      PLU,      PUU,      PVU,&
 & PSENH,    PWU2H,    PSUH,&
 & pbuoh,    pwubase,  PLGLAC,   PQPRCV,&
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
!                     WITH A NON-ZERO CLOUD UPDRAFT.
!    *KBOTSC*      CLOUD BASE LEVEL OF BL-CLOUDS

!    OUTPUT PARAMETERS (REAL):

!    *PLGLAC*      FROZEN CLOUD WATER CONTENT                   KG/KG 
!    *PQPRCV*      CONVECTIVE PRECIPITATION CONTENT             KG/KG 

!          EXTERNALS
!          ---------
!          *CUADJTQ* FOR ADJUSTING T AND Q DUE TO CONDENSATION IN ASCENT

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE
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
USE YOMCUMFS , ONLY : RAUTCV,  RDZAUT,  RENTRS
USE YOEPHLI  , ONLY : LPHYLIN

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KTDIA ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: K_JKSTART 
LOGICAL           ,INTENT(INOUT) :: LD_LLGO_ON(KLON) 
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
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLAB(KLON,KLEV) 
LOGICAL           ,INTENT(OUT)   :: LDCUM(KLON) 
LOGICAL           ,INTENT(OUT)   :: LDSC(KLON) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KCBOT(KLON) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KBOTSC(KLON) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KCTOP(KLON) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KSTUP(KLON) 
!             LOCAL STORAGE
!             ----- -------

LOGICAL ::     LL_LDBASE(KLON)

INTEGER(KIND=JPIM) :: ICALL, IK, JOK, JK, JL 

REAL(KIND=JPRB) :: ZQOLD(KLON),ZPH(KLON)
REAL(KIND=JPRB) :: ZMIX(KLON),ZDMIX(KLON),ZDMIX2
REAL(KIND=JPRB) :: ZDZ(KLON),zcbase(klon)
REAL(KIND=JPRB) :: ZPHIB(KLON)

REAL(KIND=JPRB) :: ZBUOF, ZC2, ZLUOLD, ZZDZ
REAL(KIND=JPRB) :: ZD, ZCOND, ZINT, ZLNEW, ZCBF, ZWU
REAL(KIND=JPRB) :: ZQCMAX, ZLENT, ZLMAX
REAL(KIND=JPRB) :: ZEPS        ! FRACTIONAL ENTRAINMENT RATE   [M^-1]
REAL(KIND=JPRB) :: ZTVENH    ! ENVIRONMENT VIRTUAL TEMPERATURE AT HALF LEVELS (K)  
REAL(KIND=JPRB) :: ZTVUH     ! UPDRAFT VIRTUAL TEMPERATURE AT HALF LEVELS     (K)
REAL(KIND=JPRB) :: ZQSU, ZCOR, ZDQ, ZALFAW, ZFACW, ZFACI, ZFAC,&
 & ZESDP,ZDQSDT,ZDTDP,ZDP,ZPDIFFTOP,ZPDIFFBOT,&
 & ZSF,ZQF,ZAW,ZBW,ZCUV  
REAL(KIND=JPRB) :: Z1DPH,ZMIXUV,ZDMIXUV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cuadjtq.intfb.h"
#include "cuadjtqs.intfb.h"

!DIR$ VFUNCTION EXPHF
#include "fcttre.h"

!----------------------------------------------------------------------
!     0.           INITIALIZE CONSTANTS AND FIELDS
!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CUPDRA',0,ZHOOK_HANDLE)
ZC2=RENTRS
ZAW=2.0_JPRB/3._JPRB
ZBW=1.0_JPRB
ZQCMAX=5.E-03_JPRB
ZCUV=1.0_JPRB

DO JL=KIDIA,KFDIA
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
      ZDZ(JL) = (PGEOH(JL,JK) - PGEOH(JL,JK+1))/RG
      ZEPS    = ZC2*RG/(PGEO(JL,JK)-PGEOH(JL,K_JKSTART+1))+1.E-05_JPRB
      ZMIX(JL)= 0.5_JPRB*ZDZ(JL)*ZEPS
      ZDMIX(JL)= 1.0_JPRB/(1.0_JPRB+ZMIX(JL))
      ZQF = (PQENH(JL,JK+1) + PQENH(JL,JK))*0.5_JPRB
      ZSF = (PSENH(JL,JK+1) + PSENH(JL,JK))*0.5_JPRB
      PQU(JL,JK)= (PQU(JL,JK+1)*(1.0_JPRB-ZMIX(JL))&
       & + 2.0_JPRB*ZQF*ZMIX(JL))*ZDMIX(JL)  
      PSUH (JL,JK)= (PSUH(JL,JK+1)*(1.0_JPRB-ZMIX(JL))&
       & + 2.0_JPRB*ZSF*ZMIX(JL))*ZDMIX(JL)  
      ZQOLD(JL)   = PQU(JL,JK)
      PTU (JL,JK) = (PSUH(JL,JK)-PGEOH(JL,JK))/RCPD
      ZPH  (JL)   = PAPH(JL,JK)

      IF(LMFDUDV) THEN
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
  IF (LPHYLIN) THEN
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
      ZDMIX2=(1.0_JPRB-ZMIX(JL))*ZDMIX(JL)
      ZLENT=(ZDMIX2-1.0_JPRB)*PLU(JL,JK+1)

! microphysics

      ZLUOLD=PLU(JL,JK+1)
      ZLMAX=MAX(ZLUOLD+ZCOND+ZLENT,0.0_JPRB)

      IF (PGEO(JL,JK)-ZPHIB(JL)-RDZAUT*RG >= 0.0_JPRB) THEN
        ZCBF=1.0_JPRB+4._JPRB*MIN(1.0_JPRB,MAX((260._JPRB-PTU(JL,JK))/15._JPRB,0.0_JPRB))
        IF (ZCOND > 0.0_JPRB .AND. KCBOT(JL) == -1) ZPHIB(JL)=PGEOH(JL,JK+1)
        ZZDZ=(PGEOH(JL,JK)-PGEOH(JL,JK+1))/RG
        IF (PWU2H(JL,JK+1)-PWU2H(JL,JK+2) >= 0.0_JPRB .OR. &
        & PGEO(JL,JK) >= 7.E+04_JPRB) THEN
          ZWU=MIN(10._JPRB,SQRT(MAX(0.2_JPRB,PWU2H(JL,JK+1))))
        ELSE
          ZWU=3._JPRB
        ENDIF
        ZD=RAUTCV*ZCBF*ZZDZ/ZWU
        ZINT=EXP(-ZD)
        ZLNEW=ZLUOLD*ZINT+(ZCOND+ZLENT)/ZD*(1.0_JPRB-ZINT)
        ZLNEW=MAX(0.0_JPRB,MIN(ZLMAX,ZLNEW))
      ELSE
        ZLNEW=ZLMAX
      ENDIF
      ZLNEW=MIN(ZQCMAX,ZLNEW)
      PQPRCV(JL,JK)=MAX(0.0_JPRB,ZLMAX-ZLNEW)
      PLU(JL,JK)=ZLNEW

! frozen water

      PLGLAC(JL,JK)=PLU(JL,JK)*((1.0_JPRB-FOEALFCU(PTU(JL,JK)))-&
       & (1.0_JPRB-FOEALFCU(PTU(JL,JK+1))))  
           
! update dry static energy after condensation + freezing

      PSUH(JL,JK)    = RCPD*(PTU(JL,JK)+RALFDCP*PLGLAC(JL,JK))+PGEOH(JL,JK)
      
! Buoyancy on half and full levels
         
      ZTVUH           = (1.0_JPRB+RETV*PQU(JL,JK)-PLU(JL,JK)-PQPRCV(JL,JK))*PTU(JL,JK)&
       & +RALFDCP*PLGLAC(JL,JK)  
      ZTVENH          = (1.0_JPRB+RETV*PQENH(JL,JK)) &
       & *(PSENH(JL,JK)-PGEOH(JL,JK))/RCPD  
      PBUOH(JL,JK)   = (ZTVUH-ZTVENH)*RG/ZTVENH
      ZBUOF          = (PBUOH(JL,JK) + PBUOH(JL,JK+1))*0.5_JPRB

! solve kinetic energy equation

      ZDMIX2=1.0_JPRB/(1.0_JPRB+2.0_JPRB*ZBW*ZMIX(JL))
      PWU2H(JL,JK) = (PWU2H(JL,JK+1)*(1.0_JPRB-2.0_JPRB*ZBW*ZMIX(JL))&
       & + 2.0_JPRB*ZAW*ZBUOF*ZDZ(JL))*ZDMIX2  

! first layer with liquid water - find exact cloud base

      if(plu(jl,jk) >0.0_JPRB.and.KLAB(JL,JK+1)==1) then
        
        ik=jk+1

        zalfaw=foealfa(ptu(jl,ik))
        z1dph=1.0_JPRB/paph(jl,ik)
        zqsu=FOEEWM(ptu(JL,IK))*z1dph
        ZQSU=MIN(0.5_JPRB,ZQSU)
        ZCOR=1.0_JPRB/(1.0_JPRB-RETV*ZQSU)
        ZQSU=ZQSU*ZCOR
        zdq=pqu(jl,ik)-zqsu
        zfacw=r5les/((ptu(jl,ik)-r4les)**2)
        zfaci=r5ies/((ptu(jl,ik)-r4ies)**2)
        zfac=zalfaw*zfacw+(1.-zalfaw)*zfaci
        zesdp=foeewm(ptu(jl,ik))*z1dph
        zcor=1.0_JPRB/(1.0_JPRB-retv*zesdp)
        zdqsdt=zfac*zcor*zqsu
        zdtdp=rd*ptu(jl,ik)/rcpd*z1dph
        zdp=zdq/(zdqsdt*zdtdp)
        zcbase(jl)=paph(jl,ik)+zdp
        
! chose nearest half level as cloud base

        zpdifftop=zcbase(jl)-paph(jl,jk)
        zpdiffbot=paph(jl,jk+1)-zcbase(jl)
        
        if(zpdifftop > zpdiffbot.and.PWU2H(JL,JK+1)>0.0_JPRB.and.&
           & JK < KLEV-1) then  
          KLAB(JL,JK)=2
          KLAB(JL,JK+1)=2
          LL_LDBASE(JL) =.TRUE.
          LDSC(JL)   =.TRUE.
          KBOTSC(JL) =JK+1
          KCBOT(JL)  =JK+1
          PLU(JL,JK+1) = RLMIN
        elseif((zpdifftop <= zpdiffbot .or. &
           & (zpdifftop > zpdiffbot .and. JK == KLEV-1)) .and. &
           & PWU2H(JL,JK)>0.0_JPRB) then  
          KLAB(JL,JK)=2
          LL_LDBASE(JL) =.TRUE.
          LDSC(JL)   =.TRUE.
          KBOTSC(JL) =JK
          KCBOT(JL)  =JK
        endif
      endif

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
        endif
      else
        IF (PLU(JL,JK)>0.0_JPRB) then
          KLAB(JL,JK) = 2
        else
          klab(jl,jk) = 1
        endif
      ENDIF
    ENDIF
  ENDDO

  IF (JOK == 0) EXIT

ENDDO

IF (LHOOK) CALL DR_HOOK('CUPDRA',1,ZHOOK_HANDLE)
END SUBROUTINE CUPDRA
