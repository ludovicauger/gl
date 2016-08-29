SUBROUTINE STOCHPERT_LAYER( &
 ! Input quantities
 &  KDIM, PAUX, state, tendency_dyn, PPERT, &
 ! Input/Output quantities
 &  tendency)

!**** *STOCHPERT_LAYER* - Layer routine calling stochatic perturbation to physics

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM         : Derived variable for dimensions
! PAUX         : Derived variables for general auxiliary quantities
! state        : Derived variable for (updated) model state
! tendency_dyn : D. V. for model tendencies from explicit dynamics
! PPERT        : Input perturbations

!     ==== Input/output ====
! tendency     :  Cumulated tendencies


!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     Note: Here the tendencies are modified as a results, there
!           should be then INOUT.

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!      Original : 2012-11-29  F. VANA (c) ECMWF

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM ,   JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, &
  &  PERTURB_IN_TYPE
USE YOMPHY2  , ONLY : YRPHY2
USE STOPH_MIX , ONLY : YRSTOPH
USE YOMSPSDT ,  ONLY : LSPSDT

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (STATE_TYPE)              , INTENT (IN)   :: STATE
TYPE (STATE_TYPE)              , INTENT (IN)   :: TENDENCY_DYN
TYPE (PERTURB_IN_TYPE)         , INTENT (IN)   :: PPERT
TYPE (STATE_TYPE)              , INTENT(INOUT) :: TENDENCY

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JK, JL
REAL(KIND=JPRB) :: ZMULNOISE(KDIM%KLON,KDIM%KLEV)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "stochadiaten.intfb.h"
#include "sppten.intfb.h"
#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('STOCHPERT_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(TSPHY=>YRPHY2%TSPHY, LSTOPH=>YRSTOPH%LSTOPH)

!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL APPROPTIATE ROUTINE

IF (LSTOPH) THEN
  CALL STOCHADIATEN (KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,  TSPHY,&
    & STATE%T, STATE%Q, STATE%A, PAUX%PRSF1,&
    & TENDENCY_DYN%U,TENDENCY_DYN%V,TENDENCY_DYN%T,TENDENCY_DYN%Q,&
    & PPERT%PSTOPHU,PPERT%PSTOPHV,PPERT%PSTOPHT,PPERT%PSTOPHQ,&
    & TENDENCY%U,  TENDENCY%V,  TENDENCY%T,  TENDENCY%Q )  
ELSEIF (LSPSDT) THEN
  DO JK=1,KDIM%KLEV
    DO JL=KDIM%KIDIA,KDIM%KFDIA
      ZMULNOISE(JL,JK)=PPERT%PGP2DSDT(JL,1)
    ENDDO
  ENDDO
  CALL SPPTEN (KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,  TSPHY,&
    & STATE%T, STATE%Q, STATE%A, PAUX%PRSF1, PAUX%PRS1,&
    & TENDENCY_DYN%U,TENDENCY_DYN%V,TENDENCY_DYN%T,TENDENCY_DYN%Q,&
    & ZMULNOISE, &
    & TENDENCY%U,  TENDENCY%V,  TENDENCY%T,  TENDENCY%Q)  
ELSE
  CALL ABOR1('Should only get here if LSTOPH or LSPSDT!')
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('STOCHPERT_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE STOCHPERT_LAYER
