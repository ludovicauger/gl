SUBROUTINE RADIATION_LAYER( &
 &  KDIM,state,PDIAG,PRAD,PAUX,AUXL,PSURF,SURFL)

!**** *RADIATION_LAYER* - Layer routine calling RADIATION scheme

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! state    : Derived variable for model state
! PDIAG    : Derived variable for diagnostic quantities

!     ==== Input/output ====
! PRAD     : Derived variables for variables used in radiation scheme
! PAUX     : Derived variables for general auxiliary quantities
! AUXL     : Derived variables for local auxiliary quantities
! PSURF    : Derived variables for general surface quantities
! SURFL    : Derived variables for local surface quantities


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
!      Original : 2012-11-22  F. VANA (c) ECMWF

!     MODIFICATIONS.
!     --------------
!      June 2014  R. Hogan   Pass surface LW down flux (PSRLWD) to RADINA

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_RAD_TYPE, AUX_TYPE, &
  &  AUX_DIAG_TYPE, AUX_DIAG_LOCAL_TYPE, SURF_AND_MORE_TYPE, SURF_AND_MORE_LOCAL_TYPE
USE YOECLDP  , ONLY : YRECLDP, NCLDQR, NCLDQS
USE SURFACE_FIELDS_MIX , ONLY : YRSURF

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (STATE_TYPE)              , INTENT (IN)   :: state
TYPE (AUX_DIAG_TYPE)           , INTENT (IN)   :: PDIAG
TYPE (AUX_RAD_TYPE)            , INTENT(INOUT) :: PRAD
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (AUX_DIAG_LOCAL_TYPE)     , INTENT(INOUT) :: AUXL
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (SURF_AND_MORE_LOCAL_TYPE), INTENT(INOUT) :: SURFL

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "radina.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RADIATION_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(YSD_VF=>YRSURF%YSD_VF, YSP_RR=>YRSURF%YSP_RR)


!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL RADIATION


CALL RADINA &
  & ( KDIM%KIDIA  , KDIM%KFDIA , KDIM%KLON  , KDIM%KLEV   ,&
  & SURFL%ZALBD  , SURFL%ZALBP  , PAUX%PAPRS  , PAUX%PAPRSF ,&
  & AUXL%ZCCNL  , AUXL%ZCCNO  , PRAD%PNEB   ,&
  & PAUX%PGELAM , PAUX%PCLON  , PAUX%PSLON  ,&
  & PAUX%PDELP  , SURFL%ZEMIR  , SURFL%ZEMIW  ,&
  & PAUX%PGEMU  , PAUX%PMU0   , state%q   , PDIAG%PQSAT  ,&
  & PRAD%PQICE  , PRAD%PQLI   , state%cld(:,:,NCLDQR), state%cld(:,:,NCLDQS), &
  & PSURF%PSD_VF(:,YSD_VF%YLSM%MP), state%T, PSURF%PSP_RR(:,YSP_RR%YT%MP9),&
  & PRAD%PEMTD  , PRAD%PTRSW,&
  & AUXL%ZEMIT  , AUXL%ZTHT   , AUXL%ZCTRSO , AUXL%ZCEMTR , AUXL%ZTRSOD, PRAD%PSRLWD, &
  & AUXL%ZSUDU  , PRAD%PISUND , AUXL%ZDSRP &
  & )  

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('RADIATION_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE RADIATION_LAYER
