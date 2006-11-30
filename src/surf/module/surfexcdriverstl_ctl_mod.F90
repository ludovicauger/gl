MODULE SURFEXCDRIVERSTL_CTL_MOD
CONTAINS
SUBROUTINE SURFEXCDRIVERSTL_CTL( &
 &   KIDIA, KFDIA, KLON, KLEVS, KTILES, KSTEP &
 & , PTSTEP, PRVDIFTS, LDNOPERT &
! input data, non-tiled
 & , KTVL, KTVH &
 & , PUMLEV5, PVMLEV5 , PTMLEV5, PQMLEV5, PAPHMS5, PGEOMLEV5, PCPTGZLEV5 &
 & , PSST   , PTSKM1M5, PCHAR  , PSSRFL5, PTICE5 , PTSNOW5  &
 & , PWLMX5 &
! input data, soil - trajectory
 & , PTSAM1M5, PWSAM1M5 &
! input data, tiled - trajectory
 & , PFRTI, PALBTI5 &
! updated data, tiled - trajectory
 & , PUSTRTI5, PVSTRTI5, PAHFSTI5, PEVAPTI5, PTSKTI5 &
! updated data, non-tiled - trajectory
 & , PZ0M5, PZ0H5 &
! output data, tiled - trajectory
 & , PSSRFLTI5, PQSTI5 , PDQSTI5 , PCPTSTI5 &
 & , PCFHTI5  , PCFQTI5, PCSATTI5, PCAIRTI5 &
! output data, non-tiled - trajectory
 & , PCFMLEV5, PEVAPSNW5 &
 & , PZ0MW5  , PZ0HW5    , PZ0QW5, PCPTSPP5, PQSAPP5, PBUOMPP5 &
! input data, non-tiled
 & , PUMLEV  , PVMLEV    , PTMLEV, PQMLEV  , PAPHMS , PGEOMLEV, PCPTGZLEV &
 & , PTSKM1M , PSSRFL &
! input data, soil
 & , PTSAM1M , PWSAM1M &
! input data, tiled
 & , PALBTI &
! updated data, tiled
 & , PUSTRTI , PVSTRTI , PAHFSTI, PEVAPTI, PTSKTI &
! updated data, non-tiled
 & , PZ0M, PZ0H &
! output data, tiled
 & , PSSRFLTI, PQSTI   , PDQSTI, PCPTSTI , PCFHTI, PCFQTI, PCSATTI, PCAIRTI &
! output data, non-tiled
 & , PCFMLEV , PEVAPSNW &
 & , PZ0MW   , PZ0HW    , PZ0QW, PCPTSPP , PQSAPP, PBUOMPP &
 & )

USE PARKIND1  ,ONLY : JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK

USE YOS_EXC   ,ONLY : RKAP, REPDU2
USE YOS_CST   ,ONLY : RG, RD, RSIGMA, RTT, RETV
USE YOS_VEG   ,ONLY : RVTRSR
USE YOS_SOIL  ,ONLY : RALFMAXSN
USE YOS_THF   ,ONLY : R2ES, R3LES, R3IES, R4LES, R4IES, R5LES, R5IES

USE VUPDZ0_MOD
USE VSURF_MOD
USE VEXCSS_MOD
USE VEVAP_MOD

#ifdef DOC
!------------------------------------------------------------------------

!  PURPOSE:
!    Routine SURFEXCDRIVERSTL controls the ensemble of routines that prepare
!    the surface exchange coefficients and associated surface quantities
!    needed for the solution of the vertical diffusion equations. 
!    (Tangent linear)

!  SURFEXCDRIVERSTL is called by VDFMAINSTL

!  METHOD:
!    This routine is only a shell needed by the surface library
!    externalisation.

!  AUTHOR:
!    M. Janiskova       ECMWF June 2005  

!  REVISION HISTORY:
!    T. Stockdale    ECMWF Jan 2006   Keyword arguments for VUPDZ0

!  INTERFACE: 

!    Integers (In):
!      KIDIA    :    Begin point in arrays
!      KFDIA    :    End point in arrays
!      KLON     :    Length of arrays
!      KLEVS    :    Number of soil layers
!      KTILES   :    Number of tiles
!      KSTEP    :    Time step index
!      KTVL     :    Dominant low vegetation type
!      KTVH     :    Dominant high vegetation type

!    Reals (In):
!      PTSTEP   :    Timestep
!      PRVDIFTS :    Semi-implicit factor for vertical diffusion discretization

!  Logical:
!      LDNOPERT :    TRUE when no perturbations is required for surface arrays

!*      Reals with tile index (In): 
!  Trajectory  Perturbation  Description                               Unit
!  PFRTI       ---           TILE FRACTIONS                            (0-1)
!                            1: WATER         5: SNOW ON LOW-VEG+BARE-SOIL
!                            2: ICE           6: DRY SNOW-FREE HIGH-VEG
!                            3: WET SKIN      7: SNOW UNDER HIGH-VEG
!                            4: DRY SNOW-FREE 8: BARE SOIL
!                               LOW-VEG
!  PALBTI5     PALBTI        Tile albedo                               (0-1)

!*      Reals independent of tiles (In):
!  Trajectory  Perturbation  Description                               Unit
!  PUMLEV5     PUMLEV        X-VELOCITY COMPONENT, lowest              m/s
!                            atmospheric level
!  PVMLEV5     PVMLEV        Y-VELOCITY COMPONENT, lowest              m/s
!                            atmospheric level
!  PTMLEV5     PTMLEV        TEMPERATURE, lowest atmospheric level     K
!  PQMLEV5     PQMLEV        SPECIFIC HUMIDITY                         kg/kg
!  PAPHMS5     PAPHMS        Surface pressure                          Pa
!  PGEOMLEV5   PGEOMLEV      Geopotential, lowest atmospehric level    m2/s2
!  PCPTGZLEV5  PCPTGZLEV     Geopotential, lowest atmospehric level    J/kg
!  PSST        ---           (OPEN) SEA SURFACE TEMPERATURE            K
!  PTSKM1M5    PTSKM1M       SKIN TEMPERATURE                          K
!  PCHAR       ---           "EQUIVALENT" CHARNOCK PARAMETER           -
!  PSSRFL5     PSSRFL        NET SHORTWAVE RADIATION FLUX AT SURFACE   W/m2
!  PTSAM1M5    PTSAM1M       SURFACE TEMPERATURE                       K
!  PWSAM1M5    PWSAM1M       SOIL MOISTURE ALL LAYERS                 m**3/m**3
!  PTICE5      ---           Ice temperature, top slab                 K
!  PTSNOW5     ---           Snow temperature                          K
!  PWLMX5      ---           Maximum interception layer capacity       kg/m**2

!*      Reals with tile index (In/Out):
!  Trajectory  Perturbation  Description                               Unit
!  PUSTRTI5    PUSTRTI       SURFACE U-STRESS                          N/m2
!  PVSTRTI5    PVSTRTI       SURFACE V-STRESS                          N/m2
!  PAHFSTI5    PAHFSTI       SURFACE SENSIBLE HEAT FLUX                W/m2
!  PEVAPTI5    PEVAPTI       SURFACE MOISTURE FLUX                     KG/m2/s
!  PTSKTI5     PTSKTI        SKIN TEMPERATURE                          K

!*      Reals independent of tiles (In/Out):
!  Trajectory  Perturbation  Description                               Unit
!  PZ0M5       PZ0M          AERODYNAMIC ROUGHNESS LENGTH              m
!  PZ0H5       PZ0H          ROUGHNESS LENGTH FOR HEAT                 m

!*      Reals with tile index (Out):
!  Trajectory  Perturbation  Description                               Unit
!  PSSRFLTI5   PSSRFLTI      Tiled NET SHORTWAVE RADIATION FLUX        W/m2
!                            AT SURFACE
!  PQSTI5      PQSTI         Tiled SATURATION Q AT SURFACE             kg/kg
!  PDQSTI5     PDQSTI        Tiled DERIVATIVE OF SATURATION Q-CURVE    kg/kg/K
!  PCPTSTI5    PCPTSTI       Tiled DRY STATIC ENERGY AT SURFACE        J/kg
!  PCFHTI5     PCFHTI        Tiled EXCHANGE COEFFICIENT AT THE SURFACE ????
!  PCFQTI5     PCFQTI        Tiled EXCHANGE COEFFICIENT AT THE SURFACE ????
!  PCSATTI5    PCSATTI       MULTIPLICATION FACTOR FOR QS AT SURFACE   -
!                            FOR SURFACE FLUX COMPUTATION
!  PCAIRTI5    PCAIRTI       MULTIPLICATION FACTOR FOR Q AT LOWEST     - 
!                            MODEL LEVEL FOR SURFACE FLUX COMPUTATION

!*      Reals independent of tiles (Out):
!  Trajectory  Perturbation  Description                               Unit
!  PCFMLEV5    PCFMLEV       PROP. TO EXCH. COEFF. FOR MOMENTUM        ????
!                             (C-STAR IN DOC.) (SURFACE LAYER ONLY)
!  PEVAPSNW5   PEVAPSNW      Evaporation from snow under forest        kgm-2s-1
!  PZ0MW5      PZ0MW         Roughness length for momentum,WMO station m
!  PZ0HW5      PZ0HW         Roughness length for heat, WMO station    m
!  PZ0QW5      PZ0QW         Roughness length for moisture,WMO station m
!  PCPTSPP5    PCPTSPP       Cp*Ts for post-processing of weather      J/kg
!                            parameters
!  PQSAPP5     PQSAPP        Apparent surface humidity                 kg/kg
!                            post-processing of weather parameters
!  PBUOMPP5    PBUOMPP       Buoyancy flux, for post-processing        ???? 
!                            of gustiness

!     EXTERNALS.
!     ----------

!     ** SURFEXCDRIVERSTL_CTL CALLS SUCCESSIVELY:
!         *VUPDZ0*
!         *VSURF*
!         *VEXCS*
!         *VEVAP*

!  DOCUMENTATION:
!    See Physics Volume of IFS documentation

!------------------------------------------------------------------------
#endif

IMPLICIT NONE

! Declaration of arguments

INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVS
INTEGER(KIND=JPIM),INTENT(IN)    :: KTILES
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSTEP
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRVDIFTS
LOGICAL           ,INTENT(IN)    :: LDNOPERT

INTEGER(KIND=JPIM),INTENT(IN)    :: KTVL(:) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTVH(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUMLEV5(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVMLEV5(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTMLEV5(:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQMLEV5(:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHMS5(:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOMLEV5(:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCPTGZLEV5(:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSST(:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSKM1M5(:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCHAR(:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSSRFL5(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTICE5(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSNOW5(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWLMX5(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSAM1M5(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWSAM1M5(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFRTI(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALBTI5(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUSTRTI5(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVSTRTI5(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAHFSTI5(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEVAPTI5(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTSKTI5(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PZ0M5(:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PZ0H5(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSSRFLTI5(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQSTI5(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDQSTI5(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCPTSTI5(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCFHTI5(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCFQTI5(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCSATTI5(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCAIRTI5(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCFMLEV5(:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEVAPSNW5(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ0MW5(:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ0HW5(:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ0QW5(:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCPTSPP5(:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQSAPP5(:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBUOMPP5(:)

REAL(KIND=JPRB)   ,INTENT(IN)    :: PUMLEV(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVMLEV(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTMLEV(:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQMLEV(:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHMS(:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOMLEV(:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCPTGZLEV(:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSKM1M(:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSSRFL(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSAM1M(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWSAM1M(:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALBTI(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUSTRTI(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVSTRTI(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAHFSTI(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEVAPTI(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTSKTI(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PZ0M(:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PZ0H(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSSRFLTI(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQSTI(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDQSTI(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCPTSTI(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCFHTI(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCFQTI(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCSATTI(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCAIRTI(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCFMLEV(:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEVAPSNW(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ0MW(:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ0HW(:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ0QW(:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCPTSPP(:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQSAPP(:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBUOMPP(:)

! Local variables

INTEGER(KIND=JPIM) :: IFRMAX(KLON)

REAL(KIND=JPRB) :: ZZ0MTI5(KLON,KTILES) , ZZ0HTI5(KLON,KTILES) ,&
                 & ZZ0QTI5(KLON,KTILES) , ZBUOMTI5(KLON,KTILES),&
                 & ZZDLTI5(KLON,KTILES) , ZRAQTI5(KLON,KTILES) ,&
                 & ZQSATI5(KLON,KTILES) , ZCFMTI5(KLON,KTILES) ,&
                 & ZZQSATI5(KLON,KTILES)

REAL(KIND=JPRB) :: ZFRMAX5(KLON) , ZALB5(KLON)  , ZSSRFL15(KLON) , &
                 & ZSRFD5(KLON)  , ZWETL5(KLON) , ZWETH5(KLON)   , &
                 & ZWETHS5(KLON) , ZWETB5(KLON) , &
                 & ZTSA5(KLON)   , ZCSNW5(KLON)

REAL(KIND=JPRB) :: ZZ0MTI(KLON,KTILES) , ZZ0HTI(KLON,KTILES) ,&
                 & ZZ0QTI(KLON,KTILES) , ZBUOMTI(KLON,KTILES),&
                 & ZZDLTI(KLON,KTILES) , ZRAQTI(KLON,KTILES) ,&
                 & ZQSATI(KLON,KTILES) , ZCFMTI(KLON,KTILES) ,&
                 & ZZQSATI(KLON,KTILES)

REAL(KIND=JPRB) :: ZFRMAX(KLON)   , ZALB(KLON)     , ZSSRFL1(KLON)  , &
                 & ZSRFD(KLON)    , ZWETL(KLON)    , ZWETH(KLON)    , &
                 & ZWETHS(KLON)   , ZWETB(KLON)    , &
                 & ZTSA(KLON)     , ZCSNW(KLON)

INTEGER(KIND=JPIM) :: JL, JTILE

REAL(KIND=JPRB) :: ZDUA5, ZRHO5, ZZCDN5, ZQSSN5, ZCOR5, Z1S5, Z2S5
REAL(KIND=JPRB) :: ZDUA, ZRHO, ZZCDN, ZQSSN, ZCOR, ZCONS1, Z1S, Z2S , &
                 & ZZ0MWMO, ZZ0HWMO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

LOGICAL         :: LLAND, LLSICE, LLHISSR(KLON)

#include "fcsttre.h"

!*         1.     Set up of general quantities
!                 ----------------------------

IF (LHOOK) &
 & CALL DR_HOOK('SURFEXCDRIVERSTL_CTL_MOD:SURFEXCDRIVERSTL_CTL',0,ZHOOK_HANDLE)

ZCONS1=1./(RG*PTSTEP)

!*         1.1  ESTIMATE SURF.FL. FOR STEP 0
!*              (ASSUME NEUTRAL STRATIFICATION)

IF ( KSTEP == 0) THEN
  DO JL=KIDIA,KFDIA
    Z1S  = 2.0_JPRB*(PUMLEV(JL)*PUMLEV5(JL)+PVMLEV(JL)*PVMLEV5(JL))
    Z1S5 = PUMLEV5(JL)**2+PVMLEV5(JL)**2
    IF (Z1S5 < REPDU2) THEN
      ZDUA  = 0.0_JPRB
      ZDUA5 = SQRT(REPDU2)
    ELSE
      ZDUA  = Z1S/(2.0_JPRB*SQRT(Z1S5))
      ZDUA5 = SQRT(Z1S5)
    ENDIF
    ZRHO = PAPHMS (JL) &
     & / (RD*PTMLEV5(JL)*(1.0_JPRB+RETV*PQMLEV5(JL))) &
     & - PAPHMS5(JL)*PTMLEV(JL) &
     & / (RD*PTMLEV5(JL)**2*(1.0_JPRB+RETV*PQMLEV5(JL)) ) &
     & - PAPHMS5(JL)*RETV*PQMLEV(JL)&
     & / (RD*PTMLEV5(JL)*(1.0_JPRB+RETV*PQMLEV5(JL))**2)
    ZRHO5 = PAPHMS5(JL)&
     & / (RD*PTMLEV5(JL)*(1.0_JPRB+RETV*PQMLEV5(JL)) )

    Z2S  = (PGEOMLEV(JL)*PZ0M5(JL)-PGEOMLEV5(JL)*PZ0M(JL)) &
     & / (RG*PZ0M5(JL)**2)
    Z2S5 = 1.0_JPRB+PGEOMLEV5(JL)/(RG*PZ0M5(JL))
    ZZCDN  = -2.0_JPRB*RKAP**2*Z2S/(Z2S5*LOG(Z2S5)**3)
    ZZCDN5 = (RKAP/LOG(Z2S5))**2
    PUSTRTI (JL,1) = ZRHO *PUMLEV5(JL)*ZDUA5*ZZCDN5 &
     & + ZRHO5*PUMLEV (JL)*ZDUA5*ZZCDN5 &
     & + ZRHO5*PUMLEV5(JL)*ZDUA *ZZCDN5 &
     & + ZRHO5*PUMLEV5(JL)*ZDUA5*ZZCDN
    PUSTRTI5(JL,1) = ZRHO5*PUMLEV5(JL)*ZDUA5*ZZCDN5
    PVSTRTI (JL,1) = ZRHO *PVMLEV5(JL)*ZDUA5*ZZCDN5 &
     & + ZRHO5*PVMLEV (JL)*ZDUA5*ZZCDN5 &
     & + ZRHO5*PVMLEV5(JL)*ZDUA *ZZCDN5 &
     & + ZRHO5*PVMLEV5(JL)*ZDUA5*ZZCDN
    PVSTRTI5(JL,1) = ZRHO5*PVMLEV5(JL)*ZDUA5*ZZCDN5
    PAHFSTI (JL,1) = 0.0_JPRB
    PAHFSTI5(JL,1) = 0.0_JPRB
    PEVAPTI (JL,1) = 0.0_JPRB
    PEVAPTI5(JL,1) = 0.0_JPRB
    PTSKTI(JL,1)   = 0.0_JPRB
    PTSKTI5(JL,1)  = PSST(JL)
  ENDDO
  DO JTILE=2,KTILES
    DO JL=KIDIA,KFDIA
      PUSTRTI (JL,JTILE) = PUSTRTI (JL,1)
      PUSTRTI5(JL,JTILE) = PUSTRTI5(JL,1)
      PVSTRTI (JL,JTILE) = PVSTRTI (JL,1)
      PVSTRTI5(JL,JTILE) = PVSTRTI5(JL,1)
      PAHFSTI (JL,JTILE) = PAHFSTI (JL,1)
      PAHFSTI5(JL,JTILE) = PAHFSTI5(JL,1)
      PEVAPTI (JL,JTILE) = PEVAPTI (JL,1)
      PEVAPTI5(JL,JTILE) = PEVAPTI5(JL,1)
      PTSKTI  (JL,JTILE) = PTSKM1M (JL)
      PTSKTI5 (JL,JTILE) = PTSKM1M5(JL)
    ENDDO
  ENDDO
ENDIF


!*         1.2  UPDATE Z0

IF (LDNOPERT) THEN
  DO JTILE=1,KTILES
    LLAND=(JTILE /= 1).AND.(JTILE /= 2)
    LLSICE=(JTILE == 2)
    ZZ0MTI (KIDIA:KFDIA,JTILE) = PZ0M (KIDIA:KFDIA)
    ZZ0MTI5(KIDIA:KFDIA,JTILE) = PZ0M5(KIDIA:KFDIA)
    ZZ0HTI (KIDIA:KFDIA,JTILE) = PZ0H (KIDIA:KFDIA)
    ZZ0HTI5(KIDIA:KFDIA,JTILE) = PZ0H5(KIDIA:KFDIA)

    CALL VUPDZ0(KIDIA=KIDIA,KFDIA=KFDIA,KLON=KLON,LDLAND=LLAND,LDSICE=LLSICE,&
     & PRVDIFTS=PRVDIFTS,&
     & PUMLEV=PUMLEV5, PVMLEV=PVMLEV5,&
     & PTMLEV=PTMLEV5, PQMLEV=PQMLEV5, PAPHMS=PAPHMS5, PGEOMLEV=PGEOMLEV5,&
     & PUSTR=PUSTRTI5(:,JTILE), PVSTR=PVSTRTI5(:,JTILE),&
     & PAHFS=PAHFSTI5(:,JTILE), PEVAP=PEVAPTI5(:,JTILE),&
     & PTSM1M=PTSKTI5(:,JTILE), PCHAR=PCHAR,&
     & PZ0M=ZZ0MTI5(:,JTILE), PZ0H=ZZ0HTI5(:,JTILE),&
     & PZ0Q=ZZ0QTI5(:,JTILE), PBUO=ZBUOMTI5(:,JTILE),&
     & PZDL=ZZDLTI5(:,JTILE), PRAQ=ZRAQTI5(:,JTILE))

! perturbations are put to zero

    ZZ0MTI(KIDIA:KFDIA,JTILE) = 0.0_JPRB
    ZZ0HTI(KIDIA:KFDIA,JTILE) = 0.0_JPRB
    ZZ0QTI(KIDIA:KFDIA,JTILE) = 0.0_JPRB
    ZBUOMTI(KIDIA:KFDIA,JTILE)= 0.0_JPRB
    ZZDLTI(KIDIA:KFDIA,JTILE) = 0.0_JPRB
    ZRAQTI(KIDIA:KFDIA,JTILE) = 0.0_JPRB
  ENDDO
ELSE
  CALL ABOR1('SURFEXCDRIVERSTL: corresponding TL routine does not exist')

! the routine VUPDZ0TL should be re-created once one would like
! to use the perturbations of the surface variables

ENDIF


!*         1.3  FIND DOMINANT SURFACE TYPE parameters for postprocessing

ZFRMAX (KIDIA:KFDIA) = 0.0_JPRB
ZFRMAX5(KIDIA:KFDIA) = PFRTI(KIDIA:KFDIA,1)
IFRMAX(KIDIA:KFDIA) = 1
DO JTILE=2,KTILES
  DO JL=KIDIA,KFDIA
    IF (PFRTI(JL,JTILE)  >  ZFRMAX5(JL)) THEN
      ZFRMAX(JL) = 0.0_JPRB
      ZFRMAX5(JL)= PFRTI(JL,JTILE)
      IFRMAX(JL) = JTILE
    ENDIF
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  JTILE=IFRMAX(JL)
  PZ0M (JL) = ZZ0MTI(JL,JTILE)
  PZ0M5(JL) = ZZ0MTI5(JL,JTILE)
  PZ0H (JL) = ZZ0HTI(JL,JTILE)
  PZ0H5(JL) = ZZ0HTI5(JL,JTILE)
ENDDO


!     ------------------------------------------------------------------

!*         2.     SURFACE BOUNDARY CONDITIONS FOR T AND Q
!                 ---------------------------------------

!    2.1 Albedo

ZALB(KIDIA:KFDIA)=PFRTI(KIDIA:KFDIA,1)*PALBTI(KIDIA:KFDIA,1)&
 & +PFRTI(KIDIA:KFDIA,2)*PALBTI(KIDIA:KFDIA,2)&
 & +PFRTI(KIDIA:KFDIA,3)*PALBTI(KIDIA:KFDIA,3)&
 & +PFRTI(KIDIA:KFDIA,4)*PALBTI(KIDIA:KFDIA,4)&
 & +PFRTI(KIDIA:KFDIA,5)*PALBTI(KIDIA:KFDIA,5)&
 & +PFRTI(KIDIA:KFDIA,6)*PALBTI(KIDIA:KFDIA,6)&
 & +PFRTI(KIDIA:KFDIA,7)*PALBTI(KIDIA:KFDIA,7)&
 & +PFRTI(KIDIA:KFDIA,8)*PALBTI(KIDIA:KFDIA,8)
ZALB5(KIDIA:KFDIA)=PFRTI(KIDIA:KFDIA,1)*PALBTI5(KIDIA:KFDIA,1)&
 & +PFRTI(KIDIA:KFDIA,2)*PALBTI5(KIDIA:KFDIA,2)&
 & +PFRTI(KIDIA:KFDIA,3)*PALBTI5(KIDIA:KFDIA,3)&
 & +PFRTI(KIDIA:KFDIA,4)*PALBTI5(KIDIA:KFDIA,4)&
 & +PFRTI(KIDIA:KFDIA,5)*PALBTI5(KIDIA:KFDIA,5)&
 & +PFRTI(KIDIA:KFDIA,6)*PALBTI5(KIDIA:KFDIA,6)&
 & +PFRTI(KIDIA:KFDIA,7)*PALBTI5(KIDIA:KFDIA,7)&
 & +PFRTI(KIDIA:KFDIA,8)*PALBTI5(KIDIA:KFDIA,8)

ZSSRFL1 (KIDIA:KFDIA) = 0.0_JPRB
ZSSRFL15(KIDIA:KFDIA) = 0.0_JPRB

LLHISSR(KIDIA:KFDIA)=.FALSE.
DO JTILE=1,KTILES
  DO JL=KIDIA,KFDIA
! Disaggregate solar flux but limit to 700 W/m2 (due to inconsistency
!  with albedo)
    PSSRFLTI(JL,JTILE) = ((1.0_JPRB-PALBTI5(JL,JTILE))&
     & /(1.0_JPRB-ZALB5(JL)))*PSSRFL(JL)&
     & -(PSSRFL5(JL)/(1.0_JPRB-ZALB5(JL)))&
     & *PALBTI(JL,JTILE)&
     & +(PSSRFL5(JL)*(1.0_JPRB-PALBTI5(JL,JTILE))&
     & /(1.0_JPRB-ZALB5(JL))**2)*ZALB(JL)
    PSSRFLTI5(JL,JTILE) = ((1.0_JPRB-PALBTI5(JL,JTILE))&
     & /(1.0_JPRB-ZALB5(JL)))*PSSRFL5(JL)
    IF (PSSRFLTI5(JL,JTILE) > 700._JPRB) THEN
      LLHISSR(JL)=.TRUE.
      PSSRFLTI (JL,JTILE) = 0._JPRB
      PSSRFLTI5(JL,JTILE) = 700._JPRB
    ENDIF

! Compute averaged net solar flux after limiting to 700 W/m2
    ZSSRFL1(JL)  = ZSSRFL1(JL)&
     & + PFRTI(JL,JTILE)*PSSRFLTI(JL,JTILE)
    ZSSRFL15(JL) = ZSSRFL15(JL)&
     & + PFRTI(JL,JTILE)*PSSRFLTI5(JL,JTILE)
  ENDDO
ENDDO

DO JTILE=1,KTILES
  DO JL=KIDIA,KFDIA
    IF (LLHISSR(JL)) THEN
      PSSRFLTI(JL,JTILE)  = (PSSRFLTI(JL,JTILE)*PSSRFL5(JL) &
       & + PSSRFLTI5(JL,JTILE)*PSSRFL(JL))/ZSSRFL15(JL) &
       & - PSSRFLTI5(JL,JTILE)*PSSRFL5(JL)*ZSSRFL1(JL)/ZSSRFL15(JL)**2
      PSSRFLTI5(JL,JTILE) = PSSRFLTI5(JL,JTILE)*PSSRFL5(JL)/ZSSRFL15(JL)
    ENDIF
    ZSRFD(JL)  = PSSRFLTI(JL,JTILE)/(1.0_JPRB-PALBTI5(JL,JTILE)) &
     & + PALBTI(JL,JTILE)*PSSRFLTI5(JL,JTILE) &
     & / (1.0_JPRB-PALBTI5(JL,JTILE))**2
    ZSRFD5(JL) = PSSRFLTI5(JL,JTILE)/(1.0_JPRB-PALBTI5(JL,JTILE))
  ENDDO
  
  IF (LDNOPERT) THEN
    CALL VSURF(KIDIA,KFDIA,KLON,KLEVS,JTILE,&
     & KTVL,KTVH,&
     & PTMLEV5  ,PQMLEV5 ,PAPHMS5 ,&
     & PTSKTI5(:,JTILE)  ,PWSAM1M5,PTSAM1M5,&
     & ZSRFD5, ZRAQTI5(:,JTILE) , ZQSATI5(:,JTILE),&
     & PQSTI5(:,JTILE)   ,PDQSTI5(:,JTILE) ,&
     & ZWETB5, PCPTSTI5(:,JTILE), ZWETL5 , ZWETH5, ZWETHS5 )  

! perturbations are put to zero

    ZQSATI (KIDIA:KFDIA,JTILE) = 0.0_JPRB
    PQSTI  (KIDIA:KFDIA,JTILE) = 0.0_JPRB
    PDQSTI (KIDIA:KFDIA,JTILE) = 0.0_JPRB
    PCPTSTI(KIDIA:KFDIA,JTILE) = 0.0_JPRB
    ZWETB  (KIDIA:KFDIA) = 0.0_JPRB
    ZWETL  (KIDIA:KFDIA) = 0.0_JPRB
    ZWETH  (KIDIA:KFDIA) = 0.0_JPRB
    ZWETHS (KIDIA:KFDIA) = 0.0_JPRB
  ELSE
    CALL ABOR1('SURFEXCDRIVERSTL: corresponding TL routine does not exist')

! the routine VSURFTL should be re-created once one would like
! to use the perturbations of the surface variables

  ENDIF
ENDDO


!*         3.     EXCHANGE COEFFICIENTS
!                 ---------------------

!*         3.1  SURFACE EXCHANGE COEFFICIENTS

IF (LDNOPERT) THEN
  DO JTILE=1,KTILES

    CALL VEXCSS(KIDIA,KFDIA,KLON,PTSTEP,PRVDIFTS,&
     & PUMLEV5,PVMLEV5,PTMLEV5,PQMLEV5,PAPHMS5,PGEOMLEV5,PCPTGZLEV5,&
     & PCPTSTI5(:,JTILE),ZQSATI5(:,JTILE) ,&
     & ZZ0MTI5(:,JTILE) ,ZZ0HTI5(:,JTILE) ,&
     & ZZ0QTI5(:,JTILE) ,ZBUOMTI5(:,JTILE),&
     & ZCFMTI5(:,JTILE) ,PCFHTI5(:,JTILE) ,&
     & PCFQTI5(:,JTILE))

! perturbations are put to zero
    ZCFMTI(KIDIA:KFDIA,JTILE)=0.0_JPRB
    PCFHTI(KIDIA:KFDIA,JTILE)=0.0_JPRB
    PCFQTI(KIDIA:KFDIA,JTILE)=0.0_JPRB
  ENDDO
ELSE
  CALL ABOR1('SURFEXCDRIVERSTL: corresponding TL routine does not exist')

! the routine VEXCSSTL should be re-created once one would like
! to use the perturbations of the surface variables

ENDIF


!*         3.2  EQUIVALENT EVAPOTRANSPIRATION EFFICIENCY COEFFICIENT

IF (LDNOPERT) THEN
  DO JTILE=1,KTILES
    IF     (JTILE == 1) THEN
      ZTSA5(KIDIA:KFDIA)=PSST(KIDIA:KFDIA)
    ELSEIF (JTILE == 2) THEN
      ZTSA5(KIDIA:KFDIA)=PTICE5(KIDIA:KFDIA)
    ELSEIF (JTILE == 5 .OR. JTILE == 7) THEN
      ZTSA5(KIDIA:KFDIA)=PTSNOW5(KIDIA:KFDIA)
    ELSE
      ZTSA5(KIDIA:KFDIA)=PTSAM1M5(KIDIA:KFDIA,1)
    ENDIF
    CALL VEVAP(KIDIA,KFDIA,KLON,PTSTEP,PRVDIFTS,JTILE,&
     & PWLMX5 ,PTMLEV5 ,PQMLEV5 ,PAPHMS5 ,PTSKTI5(:,JTILE) ,ZTSA5,&
     & PQSTI5(:,JTILE),PCFQTI5(:,JTILE),ZWETB5,ZWETL5,ZWETH5,ZWETHS5,&
     & PCPTSTI5(:,JTILE),PCSATTI5(:,JTILE),PCAIRTI5(:,JTILE),&
     & ZCSNW5)  

! perturbations are put to zero
    PCPTSTI(KIDIA:KFDIA,JTILE) = 0.0_JPRB
    PCSATTI(KIDIA:KFDIA,JTILE) = 0.0_JPRB
    PCAIRTI(KIDIA:KFDIA,JTILE) = 0.0_JPRB
    ZCSNW(KIDIA:KFDIA) = 0.0_JPRB
  ENDDO
ELSE
  CALL ABOR1('SURFEXCDRIVERSTL: corresponding TL routine does not exist')

! the routine VEVAPTL should be re-created once one would like
! to use the perturbations of the surface variables

ENDIF

!          COMPUTE SNOW EVAPORATION FROM BELOW TREES i.e. TILE 7

! Note the use of qsat(Tsnow), rather than tile 7 skin. Skin T7 is a
! canopy temperature, definitely not what is desirable. Skin T5 can go
! up (and down ..) freely, not really what we want. The use of
! qsat (Tsnow) is tantamount to neglecting the skin effect there.

DO JL=KIDIA,KFDIA
  ZQSSN  = -(FOEEW(PTSNOW5(JL))/PAPHMS5(JL)**2)*PAPHMS(JL)
  ZQSSN5 = FOEEW(PTSNOW5(JL))/PAPHMS5(JL)
  ZCOR  = RETV * ZQSSN/(1.0_JPRB-RETV  *ZQSSN5)**2
  ZCOR5 = 1.0_JPRB/(1.0_JPRB-RETV  *ZQSSN5)
  ZQSSN = ZQSSN5*ZCOR + ZCOR5*ZQSSN
  ZQSSN5= ZQSSN5*ZCOR5
  PEVAPSNW (JL) = &
   &   ZCONS1*ZCSNW5(JL)*(PQMLEV5(JL)-ZQSSN5)*PCFQTI(JL,7)&
   & + ZCONS1*PCFQTI5(JL,7)*(PQMLEV5(JL)-ZQSSN5)*ZCSNW(JL)&
   & + ZCONS1*ZCSNW5(JL)*PCFQTI5(JL,7)*PQMLEV(JL)&
   & - ZCONS1*ZCSNW5(JL)*PCFQTI5(JL,7)*ZQSSN
  PEVAPSNW5(JL) = &
   & ZCONS1*PCFQTI5(JL,7)*ZCSNW5(JL)*(PQMLEV5(JL)-ZQSSN5)
ENDDO

!          3.2A    COMPUTE SURFACE FLUXES, WEIGHTED AVERAGE OVER TILES
!                  ------- ------- ------- -------- ------- ---- -----

PCFMLEV (KIDIA:KFDIA) = 0.0_JPRB
PCFMLEV5(KIDIA:KFDIA) = 0.0_JPRB
DO JTILE=1,KTILES
  DO JL=KIDIA,KFDIA
    PCFMLEV (JL) = PCFMLEV(JL)+PFRTI(JL,JTILE)*ZCFMTI(JL,JTILE)
    PCFMLEV5(JL) = PCFMLEV5(JL)+PFRTI(JL,JTILE)*ZCFMTI5(JL,JTILE)
  ENDDO
ENDDO

!*         4.  Preparation for "POST-PROCESSING" of surface weather parameters

!          POST-PROCESSING WITH LOCAL INSTEAD OF EFFECTIVE
!          SURFACE ROUGHNESS LENGTH. THE LOCAL ONES ARE FOR
!          WMO-TYPE WIND STATIONS I.E. OPEN TERRAIN WITH GRASS

ZZ0MWMO=0.03_JPRB
ZZ0HWMO=0.003_JPRB
DO JL=KIDIA,KFDIA
  JTILE=IFRMAX(JL)
  IF (JTILE  >  2.AND. ZZ0MTI5(JL,JTILE)  >  ZZ0MWMO) THEN
    PZ0MW (JL) = 0.0_JPRB
    PZ0MW5(JL) = ZZ0MWMO 
    PZ0HW (JL) = 0.0_JPRB
    PZ0HW5(JL) = ZZ0HWMO
    PZ0QW (JL) = 0.0_JPRB
    PZ0QW5(JL) = ZZ0HWMO
  ELSE
    PZ0MW (JL) = ZZ0MTI (JL,JTILE)
    PZ0MW5(JL) = ZZ0MTI5(JL,JTILE)
    PZ0HW (JL) = ZZ0HTI (JL,JTILE)
    PZ0HW5(JL) = ZZ0HTI5(JL,JTILE)
    PZ0QW (JL) = ZZ0QTI (JL,JTILE)
    PZ0QW5(JL) = ZZ0QTI5(JL,JTILE)
  ENDIF
ENDDO

DO JTILE=1,KTILES
  DO JL=KIDIA,KFDIA
    ZZQSATI (JL,JTILE) = PQMLEV (JL)*(1.0_JPRB-PCAIRTI5(JL,JTILE)) &
     & - PQMLEV5(JL)*PCAIRTI (JL,JTILE) &
     & + PCSATTI5(JL,JTILE)*PQSTI (JL,JTILE) &
     & + PCSATTI (JL,JTILE)*PQSTI5(JL,JTILE)
    ZZQSATI5(JL,JTILE)=PQMLEV5(JL)*(1.0_JPRB-PCAIRTI5(JL,JTILE)) &
     & + PCSATTI5(JL,JTILE)*PQSTI5(JL,JTILE)
    IF (ZZQSATI5(JL,JTILE) < 1.0E-12_JPRB) THEN
      ZZQSATI (JL,JTILE) = 0.0_JPRB
      ZZQSATI5(JL,JTILE) = 1.0E-12_JPRB
    ENDIF
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  JTILE=IFRMAX(JL)
  PCPTSPP (JL) = PCPTSTI (JL,JTILE)
  PCPTSPP5(JL) = PCPTSTI5(JL,JTILE)
  PQSAPP (JL) = ZZQSATI (JL,JTILE)
  PQSAPP5(JL) = ZZQSATI5(JL,JTILE)
  PBUOMPP (JL) = ZBUOMTI (JL,JTILE)
  PBUOMPP5(JL) = ZBUOMTI5(JL,JTILE)
ENDDO

IF (LHOOK) &
 & CALL DR_HOOK('SURFEXCDRIVERSTL_CTL_MOD:SURFEXCDRIVERSTL_CTL',1,ZHOOK_HANDLE)

END SUBROUTINE SURFEXCDRIVERSTL_CTL
END MODULE SURFEXCDRIVERSTL_CTL_MOD
