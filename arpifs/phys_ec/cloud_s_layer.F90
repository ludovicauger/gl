SUBROUTINE CLOUD_S_LAYER( &
 ! Input quantities
 &  KDIM, LDRAIN1D, KEYMASK, PAUX, state, tendency, &
 ! Input/Output quantities
 &  AUXL, FLUX, PDIAG, & 
 ! Output tendencies
 &  tendency_loc)

!**** *CLOUD_S_LAYER* - Layer routine calling simplified cloud scheme

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! LDRAIN1D : key to activate 1DRAIN
! KEYMASK  : Mask of GFL fields usage
! state    : Derived variable for model state
! tendency : D. V. for model tendencies (entering cloud) from processes before 
! PAUX     : Derived variables for general auxiliary quantities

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
  &  FLUX_TYPE, MASK_GFL_TYPE, AUX_DIAG_LOCAL_TYPE, AUX_DIAG_TYPE
USE YOMPHY2  , ONLY : YRPHY2
USE YOECLDP  , ONLY : YRECLDP, NCLDQR, NCLDQS, NCLDQI, NCLDQL

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
LOGICAL                        , INTENT (IN)   :: LDRAIN1D
TYPE (MASK_GFL_TYPE)           , INTENT (IN)   :: KEYMASK
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (STATE_TYPE)              , INTENT (IN)   :: state
TYPE (STATE_TYPE)              , INTENT (IN)   :: tendency
TYPE (AUX_DIAG_LOCAL_TYPE)     , INTENT(INOUT) :: AUXL
TYPE (FLUX_TYPE)               , INTENT(INOUT) :: FLUX
TYPE (AUX_DIAG_TYPE)           , INTENT(INOUT) :: PDIAG
TYPE (STATE_TYPE)              , INTENT (OUT)  :: tendency_loc

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "cloudst.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CLOUD_S_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(TSPHY=>YRPHY2%TSPHY)

!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL CLOUDST


CALL CLOUDST &
  & (KDIM%KIDIA  , KDIM%KFDIA , KDIM%KLON , KDIM%KTDIA , KDIM%KLEV, LDRAIN1D, &
  & TSPHY  , &
  & PAUX%PAPRS  , PAUX%PAPRSF, state%q   , PDIAG%PQSAT , state%T, &
  & PDIAG%ZLUDE , PDIAG%ZLU   , &
  & tendency_loc%T, tendency%T, tendency_loc%q, tendency%q, &
  & AUXL%ZPATMP , AUXL%ZPLSMP, AUXL%ZPLTMP,FLUX%PFPLSL  , FLUX%PFPLSN, &
  & FLUX%PFHPSL, FLUX%PFHPSN, PDIAG%PCOVPTOT )


! Set other tendencis of more sophisticated cloud schemes to be zero
IF (KEYMASK%a ) tendency_loc%a(:,:)         =0.0_JPRB
IF (KEYMASK%ql) tendency_loc%cld(:,:,NCLDQL)=0.0_JPRB
IF (KEYMASK%qi) tendency_loc%cld(:,:,NCLDQI)=0.0_JPRB
IF (KEYMASK%qr) tendency_loc%cld(:,:,NCLDQR)=0.0_JPRB
IF (KEYMASK%qs) tendency_loc%cld(:,:,NCLDQS)=0.0_JPRB

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CLOUD_S_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE CLOUD_S_LAYER
