SUBROUTINE CHEM_MAIN_LAYER( &
 ! Input quantities
 &  KDIM, PAUX, state, PDIAG, SURFL, FLUX, PGFL, PTENGFL, &
 ! Input/Output quantities
 &  GEMSL, PSURF)

!**** *CHEM_MAIN_LAYER* - Layer routine calling the chemistry

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! PAUX     : Derived variables for general auxiliary quantities
! state    : Derived variable for updated model state
! PDIAG    : Derived variable for diagnostic quantities
! SURFL    : Derived variable for local surface quantities 
! FLUX     : Derived variable for fluxes
! PGFL     : GFL arrays
! PTENGFL  : GFL arrays tendency

!     ==== Input/output ====
! GEMSL    : Derived variables for local GEMS quantities
! PSURF    : Derived variables for general surface quantities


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
!      Original : 10-Apr-2013 F. VANA (c) ECMWF

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMPHYDER , ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, SURF_AND_MORE_TYPE, &
  &  FLUX_TYPE, GEMS_LOCAL_TYPE, SURF_AND_MORE_LOCAL_TYPE, AUX_DIAG_TYPE
USE SURFACE_FIELDS_MIX , ONLY : YRSURF
USE YOMPHY2   , ONLY : YRPHY2
USE YOM_YGFL  , ONLY : YGFL
USE YOECLDP   , ONLY : NCLDQL, NCLDQI, NCLDQR, NCLDQS 

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (STATE_TYPE)              , INTENT (IN)   :: state
TYPE (AUX_DIAG_TYPE)           , INTENT (IN)   :: PDIAG
TYPE (SURF_AND_MORE_LOCAL_TYPE), INTENT (IN)   :: SURFL
TYPE (FLUX_TYPE)               , INTENT (IN)   :: FLUX
REAL(KIND=JPRB)                , INTENT (IN)   :: PGFL(KDIM%KLON,KDIM%KLEV,YGFL%NDIM)
REAL(KIND=JPRB)                , INTENT (IN)   :: PTENGFL(KDIM%KLON,KDIM%KLEV,YGFL%NDIM1)
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (GEMS_LOCAL_TYPE)         , INTENT(INOUT) :: GEMSL

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM)           ::  JL
REAL(KIND=JPRB) :: ZWND(KDIM%KLON)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "chem_main.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CHEM_MAIN_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(TSPHY=>YRPHY2%TSPHY, &
 & YSD_VF=>YRSURF%YSD_VF)

!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL CHEM_MAIN

DO JL=KDIM%KIDIA,KDIM%KFDIA
  ZWND(JL)=SQRT( state%u(JL,KDIM%KLEV)*state%u(JL,KDIM%KLEV) &
   &           + state%v(JL,KDIM%KLEV)*state%v(JL,KDIM%KLEV) )
ENDDO 

CALL CHEM_MAIN &
  &( KDIM%KIDIA , KDIM%KFDIA , KDIM%KLON , KDIM%KLEV, KDIM%KVCLIS, GEMSL%ITRAC, GEMSL%ICHEM  , &
  &  TSPHY ,  KDIM%KFLDX  , KDIM%KFLDX2 , KDIM%KLEVX, &
  &  PSURF%PSD_XA , PSURF%PSD_X2,  PAUX%PDELP, PAUX%PAPRS, PAUX%PAPRSF, PAUX%PGEOMH, state%q, state%T, &
  &  state%cld(:,:,NCLDQL), state%cld(:,:,NCLDQI), state%cld(:,:,NCLDQR), state%cld(:,:,NCLDQS),  state%a, & 
  &  FLUX%PFPLCL, FLUX%PFPLCN, FLUX%PFPLSL, FLUX%PFPLSN, PDIAG%PCOVPTOT, SURFL%ZALBD(:,2), ZWND, PSURF%PSD_VF(:,YSD_VF%YLSM%MP), & 
  &  PAUX%PMU0, PAUX%PGELAT, PAUX%PGELAM, PAUX%PGEMU, GEMSL%ZKOZO, GEMSL%ZCFLX, GEMSL%ZCHEMDV, PGFL, &
  &  PTENGFL, GEMSL%ZCEN, GEMSL%ZTENC )

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CHEM_MAIN_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE CHEM_MAIN_LAYER
