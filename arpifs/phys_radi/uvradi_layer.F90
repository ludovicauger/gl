SUBROUTINE UVRADI_LAYER(YDSURF, &
  & YDMODEL,KDIM, PAUX, AUXL, GEMSL, SURFL, STATE, PDIAG, PSURF, PGFL)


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
!      ABozzo Sep 2016: included switch to pass O3 from chemistry 
!-----------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMPHYDER          , ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, &
 &                              SURF_AND_MORE_TYPE, SURF_AND_MORE_LOCAL_TYPE, AUX_DIAG_LOCAL_TYPE, &
 &                              GEMS_LOCAL_TYPE, AUX_DIAG_TYPE
USE YOMCT3             , ONLY : NSTEP
USE YOMCT0             , ONLY : LTWOTL, LIFSMIN, LIFSTRAJ
USE YOECLDP            , ONLY : NCLDQI, NCLDQL

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE(MODEL) ,INTENT(INOUT) :: YDMODEL
TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (AUX_DIAG_LOCAL_TYPE)     , INTENT (IN)   :: AUXL
TYPE (GEMS_LOCAL_TYPE)         , INTENT (IN)   :: GEMSL
TYPE (SURF_AND_MORE_LOCAL_TYPE), INTENT (IN)   :: SURFL
TYPE (STATE_TYPE)              , INTENT (IN)   :: STATE
TYPE (AUX_DIAG_TYPE)           , INTENT (IN)   :: PDIAG
TYPE (SURF_AND_MORE_TYPE)      , INTENT (INOUT):: PSURF
REAL(KIND=JPRB)                , INTENT(INOUT) :: PGFL(KDIM%KLON,KDIM%KLEV,YDMODEL%YRML_GCONF%YGFL%NDIM)
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JCAER,JCHEM,IO3_CHEM
INTEGER(KIND=JPIM) :: ITIME, IZT, JL, JK

REAL(KIND=JPRB) :: ZRMUZ
REAL(KIND=JPRB) :: ZUVC(KDIM%KLON,YDMODEL%YRML_PHY_RAD%YRERAD%NUV), ZUVT(KDIM%KLON,YDMODEL%YRML_PHY_RAD%YRERAD%NUV)

REAL(KIND=JPRB) :: ZO3_MMR(KDIM%KLON,KDIM%KLEV)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "uvradi.intfb.h"
#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('UVRADI_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(YDEUVRAD=>YDMODEL%YRML_PHY_RAD%YREUVRAD,YDRIP=>YDMODEL%YRML_GCONF%YRRIP,YDERAD=>YDMODEL%YRML_PHY_RAD%YRERAD, &
 & YDPHY2=>YDMODEL%YRML_PHY_MF%YRPHY2,YGFL=>YDMODEL%YRML_GCONF%YGFL)
ASSOCIATE(NACTAERO=>YGFL%NACTAERO, NDIM=>YGFL%NDIM, YUVP=>YGFL%YUVP, &
 & NAER=>YDERAD%NAER, NSW=>YDERAD%NSW, NUV=>YDERAD%NUV, &
 & LUVDBG=>YDEUVRAD%LUVDBG, NUVTIM=>YDEUVRAD%NUVTIM, RMUZUV=>YDEUVRAD%RMUZUV, &
 & NSTART=>YDRIP%NSTART, YSD_VD=>YDSURF%YSD_VD, &
 & YSD_VF=>YDSURF%YSD_VF, YSP_RR=>YDSURF%YSP_RR,TSPHY=>YDPHY2%TSPHY, &
 & LO3_CHEM_UV=>YDEUVRAD%LO3_CHEM_UV, YO3=>YGFL%YO3)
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

IO3_CHEM=-999
IF (LO3_CHEM_UV) THEN  
! find prognostic ozone in chemistry array
  DO JCHEM=1,YGFL%NCHEM
    IF (TRIM(YGFL%YCHEM(JCHEM)%CNAME) == 'O3' )  IO3_CHEM = JCHEM
  ENDDO

  IF (IO3_CHEM > 0  ) THEN 
    DO JK=1,KDIM%KLEV
     DO JL=KDIM%KIDIA,KDIM%KFDIA
        ZO3_MMR(JL,JK)=PGFL(JL,JK,YGFL%YCHEM(IO3_CHEM)%MP9_PH)
     ENDDO
    ENDDO
  ELSE
    CALL ABOR1('UVRADI_LAYER: chemical ozone is not defined')
  ENDIF
ELSE
  IF (YO3%LGP) THEN  
    ZO3_MMR=STATE%O3
  ELSE
    CALL ABOR1('UVRADI_LAYER: IFS ozone is not defined')
  ENDIF
ENDIF

IF (ZRMUZ > RMUZUV .AND. IZT <= NUVTIM ) THEN

  LUVDBG=.FALSE.
  IF (NSTEP == NSTART) THEN
    LUVDBG=.TRUE.
  ENDIF

  CALL UVRADI &
    & ( YDMODEL, KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON , KDIM%KLEV , JCAER, NSW   , NUV  , &
    &   GEMSL%ZAEROP,SURFL%ZALBD, SURFL%ZALBP, PAUX%PAPRS, PAUX%PAPRSF, AUXL%ZCCNL, AUXL%ZCCNO , STATE%A   , &
    &   PAUX%PGELAM,PAUX%PCLON, PAUX%PSLON, PAUX%PDELP , PAUX%PGEMU, PAUX%PMU0 , ZO3_MMR , STATE%Q , PDIAG%PQSAT, &
    &   STATE%CLD(:,:,NCLDQI)   , STATE%CLD(:,:,NCLDQL)   , PSURF%PSD_VF(:,YSD_VF%YLSM%MP) , STATE%T , &
    &   PSURF%PSP_RR(:,YSP_RR%YT%MP9)  , &
    &   ZUVC , ZUVT ,PSURF%PSD_VD(:,YSD_VD%YUVBEDCS%MP),PSURF%PSD_VD(:,YSD_VD%YUVBED%MP), &
    &   PGFL)

ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('UVRADI_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE UVRADI_LAYER
