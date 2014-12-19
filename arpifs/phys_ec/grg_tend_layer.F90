SUBROUTINE GRG_TEND_LAYER( &
 ! Input quantities
 &  KDIM, PAUX, state, PSURF, &
 ! Input/Output quantities
 &  GEMSL, PGFL, PTENGFL )

!**** *GRG_TEND_LAYER* - Layer routine calling the GRG tendency application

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
! PSURF    : Derived variables for general surface quantities

!     ==== Input/output ====
! GEMSL        : Derived variables for local GEMS quantities
! PGFL         : GFL arrays
! PTENGFL      : GFL arrays tendency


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
!      Original : 2012-12-05  F. VANA (c) ECMWF

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMPHYDER, ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, &
  &  SURF_AND_MORE_TYPE, GEMS_LOCAL_TYPE
USE SURFACE_FIELDS_MIX , ONLY : YRSURF
USE YOMPHY2  , ONLY : YRPHY2
USE YOM_YGFL , ONLY : YGFL
USE YOECLDP  , ONLY : NCLDQL,  NCLDQI
USE YOMCT3   , ONLY : NSTEP
USE YOMCT0   , ONLY : NSTART

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (STATE_TYPE)              , INTENT (IN)   :: state
TYPE (SURF_AND_MORE_TYPE)      , INTENT (IN)   :: PSURF
TYPE (GEMS_LOCAL_TYPE)         , INTENT(INOUT) :: GEMSL
REAL(KIND=JPRB)                , INTENT(INOUT) :: PGFL(KDIM%KLON,KDIM%KLEV,YGFL%NDIM)
REAL(KIND=JPRB)                , INTENT(INOUT) :: PTENGFL(KDIM%KLON,KDIM%KLEV,YGFL%NDIM1)


!-----------------------------------------------------------------------

INTEGER(KIND=JPIM)           :: JEXT, JK, JL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "grg_tendctm.intfb.h"
#include "grg_nox2no2.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GRG_TEND_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(TSPHY=>YRPHY2%TSPHY, &
 & YGRG=>YGFL%YGRG, NGRG=>YGFL%NGRG, &
 & YSD_VF=>YRSURF%YSD_VF, YSD_VD=>YRSURF%YSD_VD)

!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL GRG_TENDCTM AND GRG_NOX2NO2

DO JEXT=1,NGRG
  DO JK=1,KDIM%KLEV
    DO JL=KDIM%KIDIA,KDIM%KFDIA
      GEMSL%ZCEN(JL,JK,GEMSL%IGRG(JEXT))=PGFL(JL,JK,YGRG(JEXT)%MP9_PH)
    ENDDO
  ENDDO
ENDDO

CALL GRG_TENDCTM &
  &(  (NSTEP == NSTART), KDIM%KIDIA , KDIM%KFDIA , KDIM%KLON , KDIM%KLEV, GEMSL%ITRAC, GEMSL%IGRG   , &
  &  TSPHY ,  PAUX%PDELP, PAUX%PAPRS, PAUX%PAPRSF, state%T, GEMSL%ZGRGTEND, GEMSL%ZCEN, GEMSL%ZTENC, PTENGFL )

CALL GRG_NOX2NO2  &
  & ( KDIM%KIDIA , KDIM%KFDIA , KDIM%KLON , KDIM%KLEV,GEMSL%ITRAC, GEMSL%IGRG, GEMSL%ITRACER,  &
  &   PAUX%PRS1, PAUX%PRSF1, state%q, state%T, state%cld(:,:,NCLDQL), state%cld(:,:,NCLDQI), &
  &   state%a, PAUX%PMU0, PSURF%PSD_VD(:,YSD_VD%YALB%MP ), PSURF%PSD_VF(:,YSD_VF%YLSM%MP), GEMSL%ZCEN, PGFL )

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GRG_TEND_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE GRG_TEND_LAYER
