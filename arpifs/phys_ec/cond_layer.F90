SUBROUTINE COND_LAYER( &
 ! Input quantities
 &  KDIM, KEYMASK, PAUX, state, tendency, &
 ! Input/Output quantities
 &  FLUX, & 
 ! Output tendencies
 &  tendency_loc)

!**** *COND_LAYER* - Layer routine calling cond scheme

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! KEYMASK  : Mask of GFL fields usage
! state    : Derived variable for model state
! tendency : D. V. for model tendencies (entering cloud) from processes before 
! PAUX     : Derived variables for general auxiliary quantities

!     ==== Input/output ====
! FLUX         : Derived variable for fluxes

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
  &  FLUX_TYPE, MASK_GFL_TYPE
USE YOMPHY2  , ONLY : YRPHY2
USE YOECLDP  , ONLY : YRECLDP, NCLDQR, NCLDQS, NCLDQI, NCLDQL

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (MASK_GFL_TYPE)           , INTENT (IN)   :: KEYMASK
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (STATE_TYPE)              , INTENT (IN)   :: state
TYPE (STATE_TYPE)              , INTENT (IN)   :: tendency
TYPE (FLUX_TYPE)               , INTENT(INOUT) :: FLUX
TYPE (STATE_TYPE)              , INTENT (OUT)  :: tendency_loc

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "cond.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('COND_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(TSPHY=>YRPHY2%TSPHY)

!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL COND

CALL COND &
 & ( KDIM%KIDIA , KDIM%KFDIA , KDIM%KLON  , KDIM%KLEV, &
 & TSPHY,&
 & state%T    , state%q    , PAUX%PRS1,   PAUX%PRSF1,&
 & tendency_loc%T, tendency%T, tendency_loc%q, tendency%q, &
 & FLUX%PFHPSL, FLUX%PFHPSN, FLUX%PFPLSL, FLUX%PFPLSN          )  

!  zero other tendencis of more sophisticated cloud schemes
IF (KEYMASK%a ) tendency_loc%a(:,:)         =0.0_JPRB
IF (KEYMASK%ql) tendency_loc%cld(:,:,NCLDQL)=0.0_JPRB
IF (KEYMASK%qi) tendency_loc%cld(:,:,NCLDQI)=0.0_JPRB
IF (KEYMASK%qr) tendency_loc%cld(:,:,NCLDQR)=0.0_JPRB
IF (KEYMASK%qs) tendency_loc%cld(:,:,NCLDQS)=0.0_JPRB

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('COND_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE COND_LAYER
