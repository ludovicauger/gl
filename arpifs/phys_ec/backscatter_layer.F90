SUBROUTINE BACKSCATTER_LAYER( &
 ! Input quantities
 &  KDIM, PAUX, AUXL, state_t0, state_tmp, PPERT, &
 ! Input/Output quantities
 &  PPERT2, PERTL, PDIAG, PSURF, tendency)

!**** *BACKSCATTER_LAYER* - Layer routine calling the backscatter scheme

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! PAUX     : Derived variable for general auxiliary quantities
! AUXL     : Derived variable for local auxiliary quantities
! state_t0 : Derived variable for model state at t0
! state_tmp: Derived variable for model state entering the convection scheme
! PPERT    : Derived variable for perturbartions

!     ==== Input/output ====
! PPERT2   : Derived variable for in/out perturbartions
! PERTL    : Derived variable for local perturbartions
! PDIAG    : Derived variable for diagnostics quantities
! PSURF    : Derived variable for surface (and more) fields
! tendency : local tendency


!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!       Note: Output directly applied to the tendencies which are then IN/OUT here

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!      Original : 2012-11-23  F. VANA (c) ECMWF

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, AUX_DIAG_LOCAL_TYPE, &
  &  PERTURB_IN_TYPE, PERTURB_INOUT_TYPE, PERTURB_LOCAL_TYPE, SURF_AND_MORE_TYPE, &
  &  AUX_DIAG_TYPE

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (aux_diag_local_type)     , INTENT (IN)   :: AUXL
TYPE (STATE_TYPE)              , INTENT (IN)   :: state_t0
TYPE (STATE_TYPE)              , INTENT (IN)   :: state_tmp
TYPE (PERTURB_IN_TYPE)         , INTENT (IN)   :: PPERT
TYPE (PERTURB_INOUT_TYPE)      , INTENT(INOUT) :: PPERT2
TYPE (PERTURB_LOCAL_TYPE)      , INTENT(INOUT) :: PERTL
TYPE (AUX_DIAG_TYPE)           , INTENT(INOUT) :: PDIAG
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (STATE_TYPE)              , INTENT(INOUT) :: tendency


!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "spbsgpupd.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BACKSCATTER_LAYER',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL CUCALLN

CALL SPBSGPUPD(KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,PPERT%PVORTGRADX,PPERT%PVORTGRADY, &
         & PPERT%PVORT,tendency%u,tendency%v,PAUX%PAPRSF,state_t0%T,PDIAG%PMFUDE_RATE,PDIAG%PMFU,PERTL%ZWMEAN, &
         & state_tmp%T,state_tmp%q,PAUX%PRSF1,PPERT2%PSTREAM,PPERT2%PTEMP,PPERT%PSTOPHCA, &
         & PPERT2%PTOTDISS,PPERT%PTOTDISS_SMOOTH, PERTL%ZDISSGW,PSURF%PSD_XA,PSURF%PSD_X2, &
         & KDIM%KLEVX,KDIM%KFLDX,KDIM%KFLDX2,PAUX%PGEMU,state_t0%u,state_t0%v,PAUX%PAPRS,AUXL%ITYPE)


!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BACKSCATTER_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE BACKSCATTER_LAYER
