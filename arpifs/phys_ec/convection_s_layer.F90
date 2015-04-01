SUBROUTINE CONVECTION_S_LAYER( &
 ! Input quantities
 &  KDIM, LDSLPHY, LDRAIN1D, state, tendency_cml, tendency_tmp, PAUX, &
 ! Input/Output quantities
 &  LLKEYS, PDIAG, AUXL, FLUX, PSURF, GEMSL, & 
 ! Output tendencies
 &  tendency_loc)

!**** *CONVECTION_LAYER* - Layer routine calling simplified convection scheme

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! LDSLPHY  : Key for SL phys
! LDRAIN1D : Key for 1D rain assim
! state    : Derived variable for  model state
! tendency_cml : D. V. for model resulting tendencies
! tendency_tmp : D. V. for model tendencies entering convection
! PAUX     : Derived variables for general auxiliary quantities

!     ==== Input/output ====
! LLKEYS       : Derived variable with keys
! PDIAG        : Derived variable for diagnostic quantities
! AUXL         : Derived variables for local auxiliary quantities
! FLUX         : Derived variable for fluxes
! PSURF        : Derived variables for general surface quantities
! GEMSL        : Derived variables for local GEMS quantities

!    ==== Output tendencies from convection ====
! tendency_loc :  Derived variables with process tendencies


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
!     F. Vana  Oct-2013  Bugfix

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, &
  &  AUX_DIAG_TYPE, AUX_DIAG_LOCAL_TYPE, SURF_AND_MORE_TYPE, &
  &  KEYS_LOCAL_TYPE, FLUX_TYPE, GEMS_LOCAL_TYPE
USE SURFACE_FIELDS_MIX , ONLY : YRSURF
USE YOMPHY2  , ONLY : YRPHY2

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
LOGICAL                        , INTENT (IN)   :: LDSLPHY
LOGICAL                        , INTENT (IN)   :: LDRAIN1D
TYPE (STATE_TYPE)              , INTENT (IN)   :: state
TYPE (STATE_TYPE)              , INTENT (IN)   :: tendency_cml
TYPE (STATE_TYPE)              , INTENT (IN)   :: tendency_tmp
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (KEYS_LOCAL_TYPE)         , INTENT(INOUT) :: LLKEYS
TYPE (AUX_DIAG_TYPE)           , INTENT(INOUT) :: PDIAG
TYPE (AUX_DIAG_LOCAL_TYPE)     , INTENT(INOUT) :: AUXL
TYPE (FLUX_TYPE)               , INTENT(INOUT) :: FLUX
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (GEMS_LOCAL_TYPE)         , INTENT(INOUT) :: GEMSL
TYPE (STATE_TYPE)              , INTENT(INOUT) :: tendency_loc

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "cucalln2.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CONVECTION_S_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(TSPHY=>YRPHY2%TSPHY, &
 & YSD_VN=>YRSURF%YSD_VN)

!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL CUCALLN2

CALL CUCALLN2 &
  & ( KDIM%KIDIA  , KDIM%KFDIA , KDIM%KLON  , KDIM%KLEV,&
  & LLKEYS%LLLAND, LDSLPHY, LDRAIN1D, &
  & TSPHY,&
  & state%T     , state%q  , state%u    , state%v,&
  & PAUX%PVERVEL, FLUX%PDIFTQ, FLUX%PDIFTS, PAUX%PAPRS,&
  & PAUX%PRSF1  , PAUX%PRS1  , PAUX%PGEOM1, PAUX%PGEOMH, PAUX%PGAW,&
  & tendency_loc%T, tendency_cml%T, tendency_tmp%T,&
  & tendency_loc%q, tendency_cml%q, tendency_tmp%q,&
  & tendency_loc%u, tendency_cml%u, tendency_tmp%u,&
  & tendency_loc%v ,tendency_cml%v, tendency_tmp%v,&
  & PSURF%PSD_VN(:,YSD_VN%YACPR%MP),&
  & AUXL%ITOPC  , AUXL%IBASC , PDIAG%ITYPE,&
  & PDIAG%ICBOT , PDIAG%ICTOP, AUXL%IBOTSC, LLKEYS%LLCUM , LLKEYS%LLSC,&
  & PDIAG%ZLU   , PDIAG%ZLUDE, PDIAG%PMFU , PDIAG%PMFD,&
  & FLUX%PDIFCQ , FLUX%PDIFCS, FLUX%PFHPCL, FLUX%PFHPCN,&
  & FLUX%PFPLCL , FLUX%PFPLCN, FLUX%PSTRCU, FLUX%PSTRCV, FLUX%PFCCQL, FLUX%PFCCQN,&
  & PDIAG%Pmfude_rate ,    PDIAG%Pmfdde_rate ,   PDIAG%pcape,&
  & GEMSL%ITRAC  , GEMSL%ZCEN  , GEMSL%ZTENC,  GEMSL%ZSCAV )


!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CONVECTION_S_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE CONVECTION_S_LAYER
