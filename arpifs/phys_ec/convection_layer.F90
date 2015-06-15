SUBROUTINE CONVECTION_LAYER(YDSURF, &
 ! Input quantities
  & KDIM, LDSLPHY, STATE, TENDENCY_CML, TENDENCY_TMP, PAUX, &
 ! Input/Output quantities
  & LLKEYS, PDIAG, AUXL, PERTL, FLUX, PSURF, GEMSL, &
 ! Output tendencies
  & TENDENCY_LOC)

!**** *CONVECTION_LAYER* - Layer routine calling full convection scheme

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! LDSLPHY  : Key for SL phys
! state    : Derived variable for model state
! tendency_cml : D. V. for stored model tendencies from processes before 
! tendency_tmp : D. V. for model tendencies (entering convection) from processes before 
! PAUX     : Derived variables for general auxiliary quantities

!     ==== Input/output ====
! LLKEYS       : Derived variable with keys
! PDIAG        : Derived variable for diagnostic quantities
! AUXL         : Derived variables for local auxiliary quantities
! PERTL        : Derived variables for local perturbartions
! FLUX         : Derived variable for fluxes
! PSURF        : Derived variables for general surface quantities
! GEMSL        : Derived variables for local GEMS quantities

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
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     --------------

!-----------------------------------------------------------------------

USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, &
   & AUX_DIAG_TYPE, AUX_DIAG_LOCAL_TYPE, SURF_AND_MORE_TYPE, &
   & KEYS_LOCAL_TYPE, PERTURB_LOCAL_TYPE, FLUX_TYPE, GEMS_LOCAL_TYPE
USE YOMPHY2  , ONLY : YRPHY2

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
LOGICAL                        , INTENT (IN)   :: LDSLPHY
TYPE (STATE_TYPE)              , INTENT (IN)   :: STATE
TYPE (STATE_TYPE)              , INTENT (IN)   :: TENDENCY_CML
TYPE (STATE_TYPE)              , INTENT (IN)   :: TENDENCY_TMP
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (KEYS_LOCAL_TYPE)         , INTENT(INOUT) :: LLKEYS
TYPE (AUX_DIAG_TYPE)           , INTENT(INOUT) :: PDIAG
TYPE (AUX_DIAG_LOCAL_TYPE)     , INTENT(INOUT) :: AUXL
TYPE (PERTURB_LOCAL_TYPE)      , INTENT(INOUT) :: PERTL
TYPE (FLUX_TYPE)               , INTENT(INOUT) :: FLUX
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (GEMS_LOCAL_TYPE)         , INTENT(INOUT) :: GEMSL
TYPE (STATE_TYPE)              , INTENT(INOUT) :: TENDENCY_LOC
!-----------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "cucalln.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CONVECTION_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(TSPHY=>YRPHY2%TSPHY, &
 & YSD_VN=>YDSURF%YSD_VN)

!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL CUCALLN

CALL CUCALLN &
  & ( KDIM%KIDIA  , KDIM%KFDIA , KDIM%KLON  , KDIM%KSMAX  , KDIM%KLEV,&
  & LLKEYS%LLLAND, LDSLPHY,&
  & TSPHY,&
  & STATE%T    , STATE%Q   , STATE%U   , STATE%V,   AUXL%ZLISUM,&
  & PAUX%PVERVEL, FLUX%PDIFTQ, FLUX%PDIFTS,  PAUX%PAPRS,&
  & PAUX%PRSF1  , PAUX%PRS1  , PAUX%PGEOM1, PAUX%PGEOMH, PAUX%PGAW,&
  & PERTL%ZCUCONVCA,&
  & TENDENCY_CML, TENDENCY_TMP, TENDENCY_LOC, & 
  & PSURF%PSD_VN(:,YSD_VN%YACPR%MP),&
  & AUXL%ITOPC  , AUXL%IBASC , PDIAG%ITYPE, &
  & PDIAG%ICBOT , PDIAG%ICTOP, AUXL%IBOTSC, LLKEYS%LLCUM , LLKEYS%LLSC,&
  & LLKEYS%LLSHCV,&
  & AUXL%ZLCRIT_AER,&
  & PDIAG%ZLU   , PDIAG%ZLUDE, PDIAG%ZSNDE, PDIAG%PMFU , PDIAG%PMFD,&
  & FLUX%PDIFCQ , FLUX%PDIFCS, FLUX%PFHPCL, FLUX%PFHPCN,&
  & FLUX%PFPLCL , FLUX%PFPLCN, FLUX%PSTRCU, FLUX%PSTRCV, FLUX%PFCCQL, FLUX%PFCCQN,&
  & PDIAG%PMFUDE_RATE ,    PDIAG%PMFDDE_RATE ,   PDIAG%PCAPE,  PERTL%ZWMEAN,  PERTL%ZDISSCU,&
  & GEMSL%ITRAC  , GEMSL%ZCEN  , GEMSL%ZTENC, GEMSL%ZSCAV )


!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CONVECTION_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE CONVECTION_LAYER
