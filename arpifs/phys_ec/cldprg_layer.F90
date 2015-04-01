SUBROUTINE CLDPRG_LAYER( &
 &  KDIM,PAUX,state,PSURF,PRAD)

!**** *CLDPRG_LAYER* - Layer routine calling cloud computation for radiation when prognostics cloud scheme is on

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
! PSURF    : Derived variables for general surface quantities
! PRAD     : Derived variables for variables used in radiation scheme


!        IMPLICIT ARGUMENTS :   NONE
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
!      Original : 2012-12-04  F. VANA (c) ECMWF

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_RAD_TYPE, AUX_TYPE, &
  &  SURF_AND_MORE_TYPE
USE YOECLDP  , ONLY : YRECLDP, NCLDQI, NCLDQL
USE SURFACE_FIELDS_MIX , ONLY : YRSURF

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (STATE_TYPE)              , INTENT (IN)   :: state
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (AUX_RAD_TYPE)            , INTENT(INOUT) :: PRAD

!-----------------------------------------------------------------------

LOGICAL ::  LLCLDCOVER

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "cldpp.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CLDPRG_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(YSD_VD=>YRSURF%YSD_VD)

!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL CLDPP

LLCLDCOVER=.TRUE.

CALL  CLDPP &
  & ( KDIM%KIDIA , KDIM%KFDIA  , KDIM%KLON   , KDIM%KLEV,&
  & PAUX%PAPRS   , PAUX%PAPRSF , state%a  , state%cld(:,:,NCLDQL), &
  & state%cld(:,:,NCLDQI), state%T, PAUX%PGELAT  , PAUX%PGELAM , &
  & LLCLDCOVER  , PSURF%PSD_VD(:,YSD_VD%YCCC%MP ) , PSURF%PSD_VD(:,YSD_VD%YHCC%MP)   , &
  & PSURF%PSD_VD(:,YSD_VD%YLCC%MP ), PSURF%PSD_VD(:,YSD_VD%YMCC%MP) , PSURF%PSD_VD(:,YSD_VD%YTCC%MP),&
  & PRAD%PNEB    , PRAD%PQICE  , PRAD%PQLI ) 

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CLDPRG_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE CLDPRG_LAYER
