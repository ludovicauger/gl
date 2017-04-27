SUBROUTINE CLOUD_LAYER(YDSURF, &
 ! Input quantities
  & YDECLDP,YDECUMF,YDEPHLI,YDPHY2,KDIM, LDSLPHY, LDMAINCALL, PAUX, PPERT, STATE, & 
  & TENDENCY_CML, TENDENCY_TMP, TENDENCY_DYN, TENDENCY_VDF, PRAD, &
  & PSAVTENDSAT, PSURF, LLKEYS, &
 ! Input/Output quantities
  & AUXL, FLUX, PDIAG, &
 ! Output tendencies
  & TENDENCY_LOC)

!**** *CLOUD_LAYER* - Layer routine calling cloud scheme

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! LDSLPHY  : key to activate SL physics
! LDMAINCALL:  key to distinguish between first simplified call or the full one
! PAUX     : Derived variables for general auxiliary quantities
! PPERT    : Derived variable for incoming perturbations etc... 
! state    : Derived variable for model state
! tendency_cml : D. V. for model tendencies  from processes before 
! tendency_tmp : D. V. for model tendencies (entering cloud) from processes before 
! tendency_dyn : D. V. for model tendencies from explicit dynamics
! tendency_vdf : D. V. for model tendencies from turbulence scheme
! PRAD     : D. V. for radiative quantities
! PSAVTENDSAT : Supersat clipped at previous time level in SLTEND
! PSURF    : D.V. for surface quantities
! LLKEYS   : D.V. for local switches

!     ==== Input/output ====
! AUXL         : Derived variable for local quantites
! FLUX         : Derived variable for fluxes
! PDIAG        : Derived variable for diagnostics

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
!      2015-01-10  R. Forbes  Precip type diags now here so called every timestp
!      M. Leutbecher & S.-J. Lock (Jan 2016) Introduced SPP scheme (LSPP)
!-----------------------------------------------------------------------

USE YOECLDP            , ONLY : TECLDP, NCLDQR, NCLDQS, NCLDQI, NCLDQL
USE YOECUMF            , ONLY : TECUMF
USE YOEPHLI            , ONLY : TEPHLI
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK
USE YOMCST             , ONLY : RTT
USE YOMPHYDER          , ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, PERTURB_IN_TYPE, &
 &                              FLUX_TYPE, AUX_DIAG_LOCAL_TYPE, AUX_RAD_TYPE, KEYS_LOCAL_TYPE, &
 &                              SURF_AND_MORE_TYPE, AUX_DIAG_TYPE
USE YOMPHY2            , ONLY : TPHY2
USE SPP_MOD            , ONLY : YSPP

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE(TECLDP),INTENT(INOUT) :: YDECLDP
TYPE(TECUMF),INTENT(INOUT) :: YDECUMF
TYPE(TEPHLI),INTENT(INOUT) :: YDEPHLI
TYPE(TPHY2) ,INTENT(INOUT) :: YDPHY2
TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
LOGICAL                        , INTENT (IN)   :: LDSLPHY
LOGICAL                        , INTENT (IN)   :: LDMAINCALL
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (PERTURB_IN_TYPE)         , INTENT (IN)   :: PPERT
TYPE (STATE_TYPE)              , INTENT (IN)   :: STATE
TYPE (STATE_TYPE)              , INTENT (IN)   :: TENDENCY_CML
TYPE (STATE_TYPE)              , INTENT (IN)   :: TENDENCY_TMP
TYPE (STATE_TYPE)              , INTENT (IN)   :: TENDENCY_DYN
TYPE (STATE_TYPE)              , INTENT (IN)   :: TENDENCY_VDF
TYPE (AUX_RAD_TYPE)            , INTENT (IN)   :: PRAD
REAL(KIND=JPRB)                , INTENT (IN)   :: PSAVTENDSAT(KDIM%KLON,KDIM%KLEV)
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (KEYS_LOCAL_TYPE)         , INTENT (IN)   :: LLKEYS
TYPE (AUX_DIAG_LOCAL_TYPE)     , INTENT(INOUT) :: AUXL
TYPE (FLUX_TYPE)               , INTENT(INOUT) :: FLUX
TYPE (AUX_DIAG_TYPE)           , INTENT(INOUT) :: PDIAG
TYPE (STATE_TYPE)              , INTENT(INOUT) :: TENDENCY_LOC
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JARP, JL
REAL(KIND=JPRB)    :: ZGP2DSPP(KDIM%KLON, YSPP%N2D)          !SPP pattern


REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "cloudsc.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CLOUD_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(TSPHY=>YDPHY2%TSPHY, &
 & YSD_VF=>YDSURF%YSD_VF, YSD_VD=>YDSURF%YSD_VD)
!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL CLOUDSC

DO JARP=1, YSPP%N2D
  DO JL=KDIM%KIDIA,KDIM%KFDIA
    ZGP2DSPP(JL,JARP)=PPERT%PGP2DSPP(JL,1,JARP)
  ENDDO
ENDDO

CALL CLOUDSC &
  & (YDECLDP,YDECUMF,YDEPHLI,  KDIM%KIDIA,    KDIM%KFDIA,    KDIM%KLON,    KDIM%KLEV, YSPP%N2D, &
  & TSPHY,&
  & STATE%T, STATE%Q , TENDENCY_CML, TENDENCY_TMP,TENDENCY_LOC, &
  & TENDENCY_VDF%A, TENDENCY_VDF%CLD(:,:,NCLDQL),TENDENCY_VDF%CLD(:,:,NCLDQI), TENDENCY_DYN%A, &
  &     TENDENCY_DYN%CLD(:,:,NCLDQL), TENDENCY_DYN%CLD(:,:,NCLDQI),&
  & PRAD%PHRSW,    PRAD%PHRLW,&
  & PAUX%PVERVEL,  PAUX%PRSF1,    PAUX%PRS1,&
  & PSURF%PSD_VF(:,YSD_VF%YLSM%MP),PAUX%PGAW,     LLKEYS%LLCUM,   PDIAG%ITYPE,&
  & PDIAG%ZLU,     PDIAG%ZLUDE,    PDIAG%ZSNDE,   PDIAG%PMFU,     PDIAG%PMFD, ZGP2DSPP,&
  & LDSLPHY,  LDMAINCALL,&
  & STATE%A, &
  & STATE%CLD, &
  & PSAVTENDSAT,&
!-- arrays for aerosol-cloud interactions
!!-- aerosol climatology     & ZQAER, 6, &
  & AUXL%ZLCRIT_AER,AUXL%ZICRIT_AER, &     
  & AUXL%ZRE_ICE, &     
  & AUXL%ZCCN,     AUXL%ZNICE,&
!--
  & PDIAG%PCOVPTOT,AUXL%ZRAINFRAC_TOPRFZ,&
  & FLUX%PFCSQL,   FLUX%PFCSQN ,  FLUX%PFCQNNG,  FLUX%PFCQLNG,&
  & FLUX%PFSQRF,   FLUX%PFSQSF ,  FLUX%PFCQRNG,  FLUX%PFCQSNG,&
  & FLUX%PFSQLTUR, FLUX%PFSQITUR , &
  & FLUX%PFPLSL,   FLUX%PFPLSN,   FLUX%PFHPSL,   FLUX%PFHPSN,&
  & PSURF%PSD_XA, KDIM%KFLDX)  

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CLOUD_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE CLOUD_LAYER
