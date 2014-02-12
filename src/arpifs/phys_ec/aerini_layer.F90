SUBROUTINE AERINI_LAYER( &
 &  KDIM,PAUX,state,PSURF,SURFL,GEMSL)

!**** *AERINI_LAYER* - Layer routine calling time stepping of surface scheme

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
! SURFL    : Derived variables for local surface quantities
! GEMSL    : Derived variable for local GEMS quantities.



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
!      Original : 2012-12-03  F. VANA (c) ECMWF

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, &
  &  SURF_AND_MORE_TYPE, SURF_AND_MORE_LOCAL_TYPE, GEMS_LOCAL_TYPE
USE SURFACE_FIELDS_MIX , ONLY : YSD_VF, YSP_SG, YSP_RR, YSP_SB
USE YOMPHY2  , ONLY : TSPHY
USE YOERAD   , ONLY : NSW 

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (STATE_TYPE)              , INTENT (IN)   :: state
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (SURF_AND_MORE_LOCAL_TYPE), INTENT(INOUT) :: SURFL
TYPE (GEMS_LOCAL_TYPE)         , INTENT(INOUT) :: GEMSL

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "aer_wind.intfb.h"
#include "aer_phy2.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('AERINI_LAYER',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL AER_WIND AND AER_PHY2


CALL AER_WIND & 
 &( KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KTILES,&
 &  state%u(:,KDIM%KLEV),state%v(:,KDIM%KLEV),state%T(:,KDIM%KLEV),state%q(:,KDIM%KLEV), &
 &  PAUX%PAPRS(:,KDIM%KLEV),PAUX%PGEOM1(:,KDIM%KLEV),&
 &  PSURF%PUSTRTI,PSURF%PVSTRTI,PSURF%PAHFSTI,PSURF%PEVAPTI,SURFL%ZFRTI,GEMSL%ZAZ0M,&
 &  GEMSL%ZAERWS, GEMSL%ZAERGUST, GEMSL%ZAERUST )

CALL AER_PHY2 &
 &( KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON , KDIM%KTDIA, KDIM%KLEV   , KDIM%KTILES, KDIM%KSTGLO, &
 &  GEMSL%ITRAC, GEMSL%IAERO, NSW  , &
 &  PAUX%PRS1 , PAUX%PRSF1, PAUX%PAPHI, state%T , PAUX%PVERVEL, GEMSL%ZCEN  , PAUX%PGEOMH, GEMSL%ZDIST , &
 &  PSURF%PSD_VF(:,YSD_VF%YALBF%MP), SURFL%ZALBP, PSURF%PSD_VF(:,YSD_VF%YALUVP%MP), &
 &  PSURF%PSD_VF(:,YSD_VF%YAERDEP%MP),PSURF%PSD_VF(:,YSD_VF%YAERLTS%MP),PSURF%PSD_VF(:,YSD_VF%YAERSCC%MP), &
 &  GEMSL%ZAERWS, GEMSL%ZAERGUST, GEMSL%ZAERUST, &
 &  PSURF%PSD_VF(:,YSD_VF%YBCBF%MP), PSURF%PSD_VF(:,YSD_VF%YBCFF%MP), PSURF%PSD_VF(:,YSD_VF%YBCGF%MP), &
 &  PSURF%PSD_VF(:,YSD_VF%YOMBF%MP), PSURF%PSD_VF(:,YSD_VF%YOMFF%MP), PSURF%PSD_VF(:,YSD_VF%YOMGF%MP), &
 &  PSURF%PSD_VF(:,YSD_VF%YSO2L%MP), PSURF%PSD_VF(:,YSD_VF%YSO2H%MP), PSURF%PSD_VF(:,YSD_VF%YSOGF%MP) , &
 &  PSURF%PSD_VF(:,YSD_VF%YVOLC%MP), PSURF%PSD_VF(:,YSD_VF%YVOLE%MP), PSURF%PSD_VF(:,YSD_VF%YSOA%MP), &
 &  PSURF%PSD_VF(:,YSD_VF%YCI%MP)  , SURFL%ZFRTI, PSURF%PSD_VF(:,YSD_VF%YLSM%MP) , state%q  , &
 &  PSURF%PSP_SG(:,YSP_SG%YF%MP9) , PSURF%PSP_RR(:,YSP_RR%YT%MP9)  , PAUX%PGELAM, PAUX%PGELAT, PAUX%PGEMU, SURFL%ZHSDFOR, &
 &  state%u(:,KDIM%KLEV) , state%v(:,KDIM%KLEV) , PSURF%PSP_SB(:,1,YSP_SB%YQ%MP9)   , TSPHY, &
 &  GEMSL%ZCFLX, GEMSL%ZTENC, &
 &  GEMSL%ZAERDDP, GEMSL%ZAERSDM, GEMSL%ZAERSRC, GEMSL%ZAERMAP, GEMSL%ZAERFLX, GEMSL%ZAERLIF &
 &)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AERINI_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE AERINI_LAYER
