SUBROUTINE TURBULENCE_S_LAYER( &
 ! Input quantities
 &  KDIM, PAUX, state, tendency, AUXL, &
 ! Input/Output quantities
 &  GEMSL, PSURF, SURFL, FLUX, PDIAG, & 
 ! Output tendencies
 &  tendency_loc)

!**** *TURBULENCE_S_LAYER* - Layer routine calling simplified turbulence scheme

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! PAUX     : Derived variables for general auxiliary quantities
! state    : Derived variable for model state
! tendency : D. V. for model tendencies (entering convection) from processes before 
! AUXL     : Derived variables for local auxiliary quantities

!     ==== Input/output ====
! GEMSL        : Derived variables for local GEMS quantities
! PSURF        : Derived variables for general surface quantities
! SURFL        : Derived variables for local surface quantities
! FLUX         : Derived variable for fluxes
! PDIAG        : Derived variable for diagnostics quantities

!    ==== Output tendencies from convection ====
! tendency_loc :  Output process tendencies


!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!      Original : 2012-11-26  F. VANA (c) ECMWF

!     MODIFICATIONS.
!     --------------
!      2013-08-07 M. Janiskova - adding zfrsoti, zevapsnw to vdfmains

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, &
  &  AUX_DIAG_LOCAL_TYPE, SURF_AND_MORE_TYPE, SURF_AND_MORE_LOCAL_TYPE, &
  &  FLUX_TYPE, GEMS_LOCAL_TYPE,AUX_DIAG_TYPE
USE SURFACE_FIELDS_MIX , ONLY : YRSURF
USE YOMPHY2  , ONLY : YRPHY2
USE YOECLDP  , ONLY : YRECLDP, NCLDQI, NCLDQL

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (STATE_TYPE)              , INTENT (IN)   :: state
TYPE (STATE_TYPE)              , INTENT (IN)   :: tendency
TYPE (AUX_DIAG_LOCAL_TYPE)     , INTENT (IN)   :: AUXL
TYPE (GEMS_LOCAL_TYPE)         , INTENT(INOUT) :: GEMSL
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (SURF_AND_MORE_LOCAL_TYPE), INTENT(INOUT) :: SURFL
TYPE (FLUX_TYPE)               , INTENT(INOUT) :: FLUX
TYPE (AUX_DIAG_TYPE)           , INTENT(INOUT) :: PDIAG
TYPE (STATE_TYPE)              , INTENT (OUT)  :: tendency_loc

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "vdfmains.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TURBULENCE_S_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(TSPHY=>YRPHY2%TSPHY, &
 & YSP_SG=>YRSURF%YSP_SG, YSP_SB=>YRSURF%YSP_SB, YSD_WS=>YRSURF%YSD_WS, &
 & YSP_RR=>YRSURF%YSP_RR, YSD_VF=>YRSURF%YSD_VF, YSD_VD=>YRSURF%YSD_VD)

!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL VDFMAINS


CALL VDFMAINS (KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,KDIM%KLEVS,KDIM%KTILES,&
  & GEMSL%ITRAC,TSPHY,PSURF%ITVL,PSURF%ITVH, PSURF%PCVL  , PSURF%PCVH,&
  & PSURF%PLAIL, PSURF%PLAIH , PSURF%PSP_SG(:,YSP_SG%YF%MP9), PSURF%PSP_SG(:,YSP_SG%YR%MP9), SURFL%ZHSDFOR, &
  & state%u    , state%v    , state%T   , state%q  , GEMSL%ZCEN  , PAUX%PAPRS, PAUX%PGEOM1, PAUX%PGEOMH ,&
  & PSURF%PSP_RR(:,YSP_RR%YT%MP9)   , PSURF%PSP_SB(:,:,YSP_SB%YT%MP9)  , PSURF%PSP_SB(:,:,YSP_SB%YQ%MP9),&
  & FLUX%PFRSO(:,KDIM%KLEV) , FLUX%PFRTH(:,KDIM%KLEV), PSURF%PEMIS,&
  & SURFL%ZTHKICE, SURFL%ZSNTICE, &
  & PSURF%PSP_SG(:,YSP_SG%YT%MP9)  ,PSURF%PSP_SB(:,1,YSP_SB%YTL%MP9),&
  ! & PSURF%PSP_SL(:,YSP_SL%YLICD%MP) , SURFL%ZPTLICE , SURFL%ZPTLWML , & !lake passive
  & PSURF%PSD_VF(:,YSD_VF%YSST%MP)  , PSURF%ISOTY , SURFL%ZFRTI , SURFL%ZALBTI , SURFL%ZWLMX,&
  & PSURF%PSD_WS(:,YSD_WS%YCHAR%MP) ,AUXL%ZTSKRAD, GEMSL%ZCFLX,&
  ! OUTPUT 
  & GEMSL%ZAZ0M , GEMSL%ZAZ0H,&
  & PSURF%PSD_VD(:,YSD_VD%Y10U%MP) , PSURF%PSD_VD(:,YSD_VD%Y10V%MP ) , PSURF%PSD_VD(:,YSD_VD%Y2T%MP) , &
  & PSURF%PSD_VD(:,YSD_VD%Y2D%MP) , PSURF%PQCFL, PSURF%PSD_VD(:,YSD_VD%Y10NU%MP), PSURF%PSD_VD(:,YSD_VD%Y10NV%MP),&
  & SURFL%ZFRSOTI, SURFL%ZEVAPSNW, &
  ! INPUT TENDENDCIES
  & tendency%T , tendency%q , tendency%u , tendency%v , &
  ! OUTPUT TENDENDCIES
  & tendency_loc%T, tendency_loc%q, tendency_loc%u, tendency_loc%v, GEMSL%ZTENC, PSURF%PTLE1,&
  !-UPDATED FIELDS FOR TILES 
  & PSURF%PUSTRTI ,PSURF%PVSTRTI ,PSURF%PAHFSTI ,PSURF%PEVAPTI ,PSURF%PTSKTI,&
  ! FLUX OUTPUTS 
  & FLUX%PDIFTS  ,FLUX%PDIFTQ  ,FLUX%PSTRTU  ,FLUX%PSTRTV )

!  Zero the tendencies not used in simplified scheme
tendency_loc%cld(:,:,NCLDQL) = 0.0_JPRB
tendency_loc%cld(:,:,NCLDQI) = 0.0_JPRB
tendency_loc%a(:,:)          = 0.0_JPRB

! zeroing fluxes being not computed
FLUX%PSTRDU(KDIM%KIDIA:KDIM%KFDIA,:)=0._JPRB
FLUX%PSTRDV(KDIM%KIDIA:KDIM%KFDIA,:)=0._JPRB

! surface flux of u,v momentum due to gwd 
PDIAG%PUSTRG(KDIM%KIDIA:KDIM%KFDIA)=FLUX%PSTRDU(KDIM%KIDIA:KDIM%KFDIA,KDIM%KLEV)
PDIAG%PVSTRG(KDIM%KIDIA:KDIM%KFDIA)=FLUX%PSTRDV(KDIM%KIDIA:KDIM%KFDIA,KDIM%KLEV)


!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TURBULENCE_S_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE TURBULENCE_S_LAYER
