SUBROUTINE SLTEND_LAYER( &
 ! Input quantities
 &  KDIM, PAUX, state_t0, tendency_dyn, tendency_vdf, tendency_cml, PSLPHY9, &
 ! Input/Output quantities
 &  PSAVTEND, PGFLSLP, &
 ! Output tendencies
 &  tendency_loc)

!**** *SLTEND_LAYER* - Layer routine calling SLTEND

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM         : Derived variable for dimensions
! PAUX         : Derived variable for general auxiliary quantities
! state_t0     : Derived variable for model state at t0
! tendency_dyn : D. V. for model tendencies from explicit dynamics
! tendency_vdf : D. V. for model tendencies from turbulence scheme
! tendency_cml : D. V. for cumulated tendencies from all processes
! PSLPHY9      : D. V. for 0.5* phys tendencies from (t) at departure point

!     ==== Input/output ====
!PSAVTEND   : ARRAY OF GMV TENDENCIES + AUX. SUPERSATURATION TO BE SAVED FOR NEXT TIME STEP
!PGFLSLP    : ARRAY OF GFL TENDENCIES + AUX. SUPERSATURATION TO BE SAVED FOR NEXT TIME STEP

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
!      Original : 2012-11-22  F. VANA (c) ECMWF

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, &
  &  MODEL_STATE_TYPE
USE YOMSLPHY , ONLY : YRSLPHY
USE YOM_YGFL , ONLY : YGFL

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (STATE_TYPE)              , INTENT (IN)   :: state_t0
TYPE (STATE_TYPE)              , INTENT (IN)   :: tendency_dyn
TYPE (STATE_TYPE)              , INTENT (IN)   :: tendency_vdf
TYPE (STATE_TYPE)              , INTENT (IN)   :: tendency_cml
TYPE (MODEL_STATE_TYPE)        , INTENT (IN)   :: PSLPHY9
REAL(KIND=JPRB)   ,INTENT(OUT) :: PSAVTEND(KDIM%KLON,KDIM%KLEV,YRSLPHY%NVTEND) 
REAL(KIND=JPRB)   ,INTENT(OUT) :: PGFLSLP(KDIM%KLON,KDIM%KLEV,YGFL%NDIMSLP)
TYPE (STATE_TYPE)              , INTENT (INOUT) :: tendency_loc

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "sltend.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SLTEND_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(NDIMSLP=>YGFL%NDIMSLP, &
 & NVTEND=>YRSLPHY%NVTEND)

!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL SLTEND

CALL SLTEND(KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KLEV, NVTEND, &
  & state_t0%T, state_t0%q, state_t0%a, PAUX%PRSF1, PAUX%PRS1, &
  & tendency_dyn%u, tendency_dyn%v, tendency_dyn%T, tendency_dyn%q, tendency_dyn%o3, tendency_dyn%a, &
  & tendency_cml%u, tendency_cml%v, tendency_cml%T, tendency_cml%q, tendency_cml%o3, tendency_cml%a, &
  & tendency_loc%u, tendency_loc%v, tendency_loc%T, tendency_loc%q, tendency_loc%o3, tendency_loc%a, &
  & PSLPHY9%U, PSLPHY9%V, PSLPHY9%T, PSLPHY9%GFL, &
  & tendency_vdf%u, tendency_vdf%v, tendency_vdf%T, tendency_vdf%q, tendency_vdf%a, &
  & PSAVTEND, PGFLSLP ) 


!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SLTEND_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE SLTEND_LAYER
