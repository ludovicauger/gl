SUBROUTINE CLOUD_LAYER( &
 ! Input quantities
 &  KDIM, LDSLPHY, LDMAINCALL, PAUX, state, tendency_cml, tendency_tmp, tendency_dyn, tendency_vdf, PRAD, &
 &  PSAVTENDSAT, PSURF, LLKEYS, &
 ! Input/Output quantities
 &  AUXL, FLUX, PDIAG, & 
 ! Output tendencies
 &  tendency_loc)

!**** *CLOUD_LAYER* - Layer routine calling cloud scheme

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! LDSLPHY  : key to activate SL physics
! LDMAINCALL:  key to distinguish between first simplified call or the full one
! PAUX     : Derived variables for general auxiliary quantities
! state    : Derived variable for model state
! tendency_cml : D. V. for model tendencies  from processes before 
! tendency_tmp : D. V. for model tendencies (entering cloud) from processes before 
! tendency_dyn : D. V. for model tendencies from explicit dynamics
! tendency_vdf : D. V. for model tendencies from turbulence scheme
! PRAD     : D. V. for radiative quantities
! PSAVTENDSAT : Supersat clipped at previous time level in SLTEND
! PSURF    : D.V. for surface quantities
! LLKEYS   : D.V. for local switches

!     ==== Input/output ====
! AUXL         : Derived variable for local quantites
! FLUX         : Derived variable for fluxes
! PDIAG        : Derived variable for diagnostics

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
!      Original : 2012-11-28  F. VANA (c) ECMWF

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, &
  &  FLUX_TYPE, AUX_DIAG_LOCAL_TYPE, AUX_RAD_TYPE, KEYS_LOCAL_TYPE, &
  &  SURF_AND_MORE_TYPE, AUX_DIAG_TYPE
USE YOMPHY2  , ONLY : YRPHY2
USE YOECLDP  , ONLY : NCLDQL, NCLDQR, NCLDQI, NCLDQS
USE SURFACE_FIELDS_MIX , ONLY : YRSURF

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
LOGICAL                        , INTENT (IN)   :: LDSLPHY
LOGICAL                        , INTENT (IN)   :: LDMAINCALL
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (STATE_TYPE)              , INTENT (IN)   :: state
TYPE (STATE_TYPE)              , INTENT (IN)   :: tendency_cml
TYPE (STATE_TYPE)              , INTENT (IN)   :: tendency_tmp
TYPE (STATE_TYPE)              , INTENT (IN)   :: tendency_dyn
TYPE (STATE_TYPE)              , INTENT (IN)   :: tendency_vdf
TYPE (AUX_RAD_TYPE)            , INTENT (IN)   :: PRAD
REAL(KIND=JPRB)                , INTENT (IN)   :: PSAVTENDSAT(KDIM%KLON,KDIM%KLEV)
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (KEYS_LOCAL_TYPE)         , INTENT (IN)   :: LLKEYS
TYPE (AUX_DIAG_LOCAL_TYPE)     , INTENT(INOUT) :: AUXL
TYPE (FLUX_TYPE)               , INTENT(INOUT) :: FLUX
TYPE (AUX_DIAG_TYPE)           , INTENT(INOUT) :: PDIAG
TYPE (STATE_TYPE)              , INTENT(INOUT) :: tendency_loc

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "cloudsc.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CLOUD_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(TSPHY=>YRPHY2%TSPHY, &
 & YSD_VF=>YRSURF%YSD_VF)

!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL CLOUDSC


CALL CLOUDSC &
  & (KDIM%KIDIA,    KDIM%KFDIA,    KDIM%KLON,    KDIM%KLEV,&
  & TSPHY,&
  & state%T, state%q , tendency_cml, tendency_tmp,tendency_loc, &
  & tendency_vdf%a, tendency_vdf%cld(:,:,NCLDQL),tendency_vdf%cld(:,:,NCLDQI), tendency_dyn%a, &
  &     tendency_dyn%cld(:,:,NCLDQL), tendency_dyn%cld(:,:,NCLDQI),&
  & PRAD%PHRSW,    PRAD%PHRLW,&
  & PAUX%PVERVEL,  PAUX%PRSF1,    PAUX%PRS1,&
  & PSURF%PSD_VF(:,YSD_VF%YLSM%MP),     LLKEYS%LLCUM,    AUXL%ITYPE,&
  & AUXL%ZLU,      AUXL%ZLUDE,    PDIAG%PMFU,     PDIAG%PMFD,&
  & LDSLPHY,  LDMAINCALL,&
  & state%a, &
  & state%cld, &
  & PSAVTENDSAT,&
!-- arrays for aerosol-cloud interactions
!!-- aerosol climatology     & ZQAER, 6, &
  & AUXL%ZLCRIT_AER,AUXL%ZICRIT_AER, &     
  & AUXL%ZRE_ICE, &     
  & AUXL%ZCCN,     AUXL%ZNICE,&
!--
  & PDIAG%PCOVPTOT,&
  & FLUX%PFCSQL,   FLUX%PFCSQN ,  FLUX%PFCQNNG,  FLUX%PFCQLNG,&
  & FLUX%PFSQRF,   FLUX%PFSQSF ,  FLUX%PFCQRNG,  FLUX%PFCQSNG,&
  & FLUX%PFSQLTUR, FLUX%PFSQITUR , &
  & FLUX%PFPLSL,   FLUX%PFPLSN,   FLUX%PFHPSL,   FLUX%PFHPSN,&
  & PSURF%PSD_XA, KDIM%KFLDX)  


!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CLOUD_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE CLOUD_LAYER
