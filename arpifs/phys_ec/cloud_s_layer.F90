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
!      F. Vana  8-Apr-2016  small fix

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
TYPE (STATE_TYPE)              , INTENT (IN)   :: STATE
TYPE (STATE_TYPE)              , INTENT (IN)   :: TENDENCY
TYPE (AUX_DIAG_LOCAL_TYPE)     , INTENT(INOUT) :: AUXL
TYPE (FLUX_TYPE)               , INTENT(INOUT) :: FLUX
TYPE (AUX_DIAG_TYPE)           , INTENT(INOUT) :: PDIAG
TYPE (STATE_TYPE)              , INTENT (OUT)  :: TENDENCY_LOC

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
  & PAUX%PAPRS  , PAUX%PAPRSF, STATE%Q   , PDIAG%PQSAT , STATE%T, &
  & PDIAG%ZLUDE , PDIAG%ZLU   , &
  & TENDENCY_LOC%T, TENDENCY%T, TENDENCY_LOC%Q, TENDENCY%Q, &
  & AUXL%ZPATMP , AUXL%ZPLSMP, AUXL%ZPLTMP,FLUX%PFPLSL  , FLUX%PFPLSN, &
  & FLUX%PFHPSL, FLUX%PFHPSN, PDIAG%PCOVPTOT )


! Set other tendencis of more sophisticated cloud schemes to be zero
IF (KEYMASK%A ) TENDENCY_LOC%A(:,:)         =0.0_JPRB
IF (KEYMASK%QL) TENDENCY_LOC%CLD(:,:,NCLDQL)=0.0_JPRB
IF (KEYMASK%QI) TENDENCY_LOC%CLD(:,:,NCLDQI)=0.0_JPRB
IF (KEYMASK%QR) TENDENCY_LOC%CLD(:,:,NCLDQR)=0.0_JPRB
IF (KEYMASK%QS) TENDENCY_LOC%CLD(:,:,NCLDQS)=0.0_JPRB

! Some security for diagnostics
PDIAG%PPRECTYPE(KDIM%KIDIA:KDIM%KFDIA) = 0._JPRB
PDIAG%PFZRA    (KDIM%KIDIA:KDIM%KFDIA) = 0._JPRB
!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CLOUD_S_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE CLOUD_S_LAYER
