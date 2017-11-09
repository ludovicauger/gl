SUBROUTINE RADFLUX_LAYER(YDSURF,YDERAD,YDERDI,YDPHY2,YDPHY3, &
  & KDIM,PAUX,STATE,PSURF, PRAD,AUXL,FLUX,TENDENCY_LOC, PPERT)

!**** *RADFLUX_LAYER* - Layer routine calling radiative fluxes computation

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ====
! KDIM     : Derived variable for dimensions
! PAUX     : Derived variables for general auxiliary quantities
! state    : Derived variable for model state
! PSURF    : Derived variables for general surface quantities

!     ==== Input/output ====
! PRAD     : Derived variables for variables used in radiation scheme
! AUXL     : Derived variables for local auxiliary quantities
! FLUX     : Derived variables for fluxes

!     ==== Output ====
! tendency_loc  :  Derived variables for process tendencies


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
!      R J Hogan  May-Oct 2014: Pass through surface dn LW, partial derivative,
!                 albedo and PMU0M (cosine of sun angle at last radiation call)
!      M. Leutbecher & S.-J. Lock (Jan 2016) Introduced SPP scheme (LSPP)
!-----------------------------------------------------------------------

USE YOERAD             , ONLY : TERAD
USE YOERDI             , ONLY : TERDI
USE YOMPHY2            , ONLY : TPHY2
USE YOMPHY3            , ONLY : TPHY3
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1           , ONLY : JPIM ,   JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_RAD_TYPE, AUX_TYPE, &
   & AUX_DIAG_LOCAL_TYPE, SURF_AND_MORE_TYPE, FLUX_TYPE, PERTURB_IN_TYPE
USE SPP_MOD  , ONLY : YSPP

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE(TERAD) ,INTENT(INOUT) :: YDERAD
TYPE(TERDI) ,INTENT(INOUT) :: YDERDI
TYPE(TPHY2) ,INTENT(INOUT) :: YDPHY2
TYPE(TPHY3) ,INTENT(INOUT) :: YDPHY3
TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (STATE_TYPE)              , INTENT (IN)   :: STATE
TYPE (SURF_AND_MORE_TYPE)      , INTENT (IN)   :: PSURF
TYPE (AUX_RAD_TYPE)            , INTENT(INOUT) :: PRAD
TYPE (AUX_DIAG_LOCAL_TYPE)     , INTENT(INOUT) :: AUXL
TYPE (FLUX_TYPE)               , INTENT(INOUT) :: FLUX
TYPE (STATE_TYPE)              , INTENT(OUT)   :: TENDENCY_LOC
TYPE (PERTURB_IN_TYPE)         , INTENT (IN)   :: PPERT
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JL, JARP

REAL(KIND=JPRB)    :: ZGP2DSPP(KDIM%KLON, YSPP%N2D)      !SPP: for local 2D random patterns
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "radheatn.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RADFLUX_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(YSP_RR=>YDSURF%YSP_RR)


!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL RADIATION

! NOTE: LW emissivity PSURF%PEMIS is passed to RADHEATN, and if
! LApproxLwUpdate=TRUE this is then used to update the LW fluxes
! according to the local skin temperature.  However, this was not the
! longwave emissivity actually used by the radiation scheme, which
! constructs emissivity from the contributions from the surface tiles
! and includes separate window and non-window values.  It would be
! desirable to use an emissivity that returns the same upwelling flux
! as the radiation scheme when provided the same skin temperature. To
! attempt this, one could compute this emissivity as a function of the
! surface net longwave (PEMTD), the downwelling longwave (PSRLWD) and
! the skin temperature (PEDRO) at the last call to the radiation
! scheme with:
!    black_body_lw_net = PRAD%PSRLWD(JL) - RSIGMA*PRAD%PEDRO(JL)**4
!    emissivity(JL)    = PRAD%PEMTD(JL,KDIM%KLEV+1)/black_body_lw_net
! However, when this is tried, due to the fact that some of these
! fields have been interpolated back from the radiation grid, the
! resulting emissivity can be a bit noisy (including being outside the
! range 0-1), which is why this is not done at present.

TENDENCY_LOC%T(:,:) = 0._JPRB

!SPP: unpack random pattern fields
DO JARP=1, YSPP%N2D
  DO JL=KDIM%KIDIA,KDIM%KFDIA
    ZGP2DSPP(JL,JARP)=PPERT%PGP2DSPP(JL,1,JARP)
  ENDDO
ENDDO

CALL RADHEATN &
 & (  YDERAD,YDERDI,YDPHY2,YDPHY3, KDIM%KIDIA  , KDIM%KFDIA  , KDIM%KLON   , KDIM%KLEV, YSPP%N2D,&
 & PAUX%PAPRS  ,&
 & PSURF%PEMIS  , PRAD%PEMTD, PAUX%PMU0, PAUX%PMU0M,&
 & STATE%Q,&
 & TENDENCY_LOC%T , PRAD%PTRSW  , AUXL%ZTRSOD , PRAD%PSRLWD, PRAD%PSRSWDC, PRAD%PSRLWDC, &
 & PSURF%PSP_RR(:,YSP_RR%YT%MP9), &
 & PRAD%PHRSW  , PRAD%PHRLW  , PRAD%PHRSC  , PRAD%PHRLC  ,&
 & FLUX%PFRSO  , FLUX%PFRTH  , FLUX%PFRSOD , FLUX%PFRSODC, FLUX%PFRTHD, FLUX%PFRTHDC,&
 & PRAD%PEMTC  , PRAD%PTRSC  , FLUX%PFRSOC , FLUX%PFRTHC , PRAD%PINCSR,&
 & AUXL%ZSUDU  , PRAD%PISUND , PRAD%PDSRP,&
 & PRAD%PSRSWUVB  , PRAD%PSRSWPAR  , PRAD%PSRSWPARC , PRAD%PSRSWTINC , PRAD%PSRFDIR , PRAD%PSRCDIR, &
 & FLUX%PUVDF  , FLUX%PPARF  , FLUX%PPARCF , PRAD%PTINCF , PRAD%PFDIR  , PRAD%PCDIR,  &
 & PRAD%DERIVATIVELW,  &
 & PNEB=PRAD%PNEB   , PAP=PAUX%PRSF1  , PGP2DSPP=ZGP2DSPP)  

!       Clear sky fluxes at top and surface
DO JL=KDIM%KIDIA,KDIM%KFDIA
  FLUX%PFRTHC(JL,0)=AUXL%ZCEMTR(JL,0)
  FLUX%PFRTHC(JL,1)=AUXL%ZCEMTR(JL,1)
  FLUX%PFRSOC(JL,0)=PRAD%PINCSR(JL) * AUXL%ZCTRSO(JL,0)
  FLUX%PFRSOC(JL,1)=PRAD%PINCSR(JL) * AUXL%ZCTRSO(JL,1)
  PRAD%PTINCF(JL)  =PRAD%PINCSR(JL)
ENDDO


!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('RADFLUX_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE RADFLUX_LAYER
