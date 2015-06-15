SUBROUTINE UVRADI_LAYER(YDSURF, &
  & KDIM, PAUX, AUXL, GEMSL, SURFL, STATE, PDIAG, PSURF, PGFL)


!**** *UVRADI_LAYER* - Layer routine calling time stepping of surface scheme

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! PAUX     : Derived variables for general auxiliary quantities
! AUXL     : Derived variables for local auxiliary quantities
! GEMSL    : Derived variables for local GEMS quantities
! SURFL    : Derived variables for local surface quantities
! state    : Derived variable for model state 
! PDIAG    : Derived variable for diagnostics quantities
! PSURF    : Derived variables for general surface quantities

!     ==== Input/output ====
! PGFL     : GFL structure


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
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-----------------------------------------------------------------------

USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMPHYDER, ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, &
   & SURF_AND_MORE_TYPE, SURF_AND_MORE_LOCAL_TYPE, AUX_DIAG_LOCAL_TYPE, &
   & GEMS_LOCAL_TYPE, AUX_DIAG_TYPE
USE YOMPHY2  , ONLY : YRPHY2
USE YOMCT3   , ONLY : NSTEP
USE YOMCT0   , ONLY : LTWOTL, LIFSMIN, LIFSTRAJ
USE YOMRIP   , ONLY : YRRIP
USE YOM_YGFL , ONLY : YGFL
USE YOERAD   , ONLY : YRERAD
USE YOE_UVRAD, ONLY : YREUVRAD
USE YOECLDP  , ONLY : YRECLDP, NCLDQI, NCLDQL

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (AUX_DIAG_LOCAL_TYPE)     , INTENT (IN)   :: AUXL
TYPE (GEMS_LOCAL_TYPE)         , INTENT (IN)   :: GEMSL
TYPE (SURF_AND_MORE_LOCAL_TYPE), INTENT (IN)   :: SURFL
TYPE (STATE_TYPE)              , INTENT (IN)   :: STATE
TYPE (AUX_DIAG_TYPE)           , INTENT (IN)   :: PDIAG
TYPE (SURF_AND_MORE_TYPE)      , INTENT (IN)   :: PSURF
REAL(KIND=JPRB)                , INTENT(INOUT) :: PGFL(KDIM%KLON,KDIM%KLEV,YGFL%NDIM)
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JCAER
INTEGER(KIND=JPIM) :: ITIME, IZT

REAL(KIND=JPRB) :: ZRMUZ
REAL(KIND=JPRB) :: ZUVC(KDIM%KLON,YRERAD%NUV), ZUVT(KDIM%KLON,YRERAD%NUV), ZUVCTOT(KDIM%KLON), ZUVTTOT(KDIM%KLON)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "uvradi.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('UVRADI_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(NACTAERO=>YGFL%NACTAERO, NDIM=>YGFL%NDIM, YUVP=>YGFL%YUVP, &
 & NAER=>YRERAD%NAER, NSW=>YRERAD%NSW, NUV=>YRERAD%NUV, &
 & LUVDBG=>YREUVRAD%LUVDBG, NUVTIM=>YREUVRAD%NUVTIM, RMUZUV=>YREUVRAD%RMUZUV, &
 & NSTART=>YRRIP%NSTART, &
 & YSD_VF=>YDSURF%YSD_VF, YSP_RR=>YDSURF%YSP_RR,TSPHY=>YRPHY2%TSPHY)

!     ------------------------------------------------------------------

!*         0.  Do the job :-)   

IF (NAER == 1) THEN
  JCAER=6
ELSE
  JCAER=0
ENDIF

ZRMUZ=MAX(0._JPRB, MAXVAL(PAUX%PMU0(KDIM%KIDIA:KDIM%KFDIA)))

ITIME=NINT(TSPHY)
IF (LTWOTL) THEN
  IZT=NINT(TSPHY*(REAL(NSTEP,JPRB)+0.5_JPRB))
ELSE
  IZT=ITIME*NSTEP
ENDIF

IF(NACTAERO > 0 .AND. .NOT.LIFSMIN .AND. .NOT. LIFSTRAJ) THEN
  PGFL(KDIM%KIDIA:KDIM%KFDIA,1,        YUVP(1)%MP)=PAUX%PMU0(KDIM%KIDIA:KDIM%KFDIA)
  PGFL(KDIM%KIDIA:KDIM%KFDIA,2:2*NUV+3,YUVP(1)%MP)=0._JPRB      
ENDIF      

IF (ZRMUZ > RMUZUV .AND. IZT <= NUVTIM ) THEN

  LUVDBG=.FALSE.
  IF (NSTEP == NSTART) THEN
    LUVDBG=.TRUE.
  ENDIF

  CALL UVRADI &
    & ( KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON , KDIM%KTDIA , KDIM%KLEV , JCAER, NSW   , NUV  , &
    &   GEMSL%ZAEROP,SURFL%ZALBD, SURFL%ZALBP, PAUX%PAPRS, PAUX%PAPRSF, AUXL%ZCCNL, AUXL%ZCCNO , STATE%A   , &
    &   PAUX%PGELAM,PAUX%PCLON, PAUX%PSLON, PAUX%PDELP , PAUX%PGEMU, PAUX%PMU0 , STATE%O3 , STATE%Q , PDIAG%PQSAT, &
    &   STATE%CLD(:,:,NCLDQI)   , STATE%CLD(:,:,NCLDQL)   , PSURF%PSD_VF(:,YSD_VF%YLSM%MP) , STATE%T , &
    &   PSURF%PSP_RR(:,YSP_RR%YT%MP9)  , &
    &   ZUVC , ZUVT ,ZUVCTOT,ZUVTTOT, &
    &   PGFL)

ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('UVRADI_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE UVRADI_LAYER
