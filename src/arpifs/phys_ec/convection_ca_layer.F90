SUBROUTINE CONVECTION_CA_LAYER( &
 ! Input quantities
 &  KDIM, PAUX, state, &
 ! Input/Output quantities
 &  tendency, PPERT2, PERTL)

!**** *CONVECTION_CA_LAYER* - Layer routine calling CA scheme in convection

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

!     ==== Input/output ====
! tendency : D. V. for model tendencies (entering convection) 
! PPERT2   : Derived variables for local perturbartions
! PERTL    : Derived variables for local perturbartions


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

USE PARKIND1  ,ONLY : JPIM ,   JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, &
  &  PERTURB_INOUT_TYPE, PERTURB_LOCAL_TYPE
USE YOMPHY2  , ONLY : YRPHY2
USE YOECUMF  , ONLY : YRECUMF
USE YOE_CUCONVCA, ONLY : YRECUCONVCA


!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (STATE_TYPE)              , INTENT (IN)   :: STATE
TYPE (STATE_TYPE)              , INTENT(INOUT) :: TENDENCY
TYPE (PERTURB_INOUT_TYPE)      , INTENT(INOUT) :: PPERT2
TYPE (PERTURB_LOCAL_TYPE)      , INTENT(INOUT) :: PERTL

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JL
REAL(KIND=JPRB) :: ZFAC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "ca_profpert.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CONVECTION_CA_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(NLIVES=>YRECUCONVCA%NLIVES, &
 & LMFPROFP=>YRECUMF%LMFPROFP, &
 & TSPHY=>YRPHY2%TSPHY)

!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL CUCALLN


IF (LMFPROFP) THEN
  CALL CA_PROFPERT(KDIM%KLON,KDIM%KLEV,KDIM%KIDIA,KDIM%KFDIA,TSPHY,STATE%Q, &
    &     TENDENCY%T,TENDENCY%Q,PAUX%PAPRSF,PPERT2%PCUCONVCA,PPERT2%PNLCONVCA)
ENDIF

! scaling of CA values before used in convection to modulate base mass flux
ZFAC=3.0_JPRB/REAL(NLIVES)
DO JL=KDIM%KIDIA,KDIM%KFDIA
  PERTL%ZCUCONVCA(JL)=PPERT2%PCUCONVCA(JL)*ZFAC
ENDDO



!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CONVECTION_CA_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE CONVECTION_CA_LAYER
