SUBROUTINE AERINI_LAYER(YDGEOMETRY,YDSURF,&
  & KDIM,PAUX,STATE,PSURF,SURFL,GEMSL)

!**** *AERINI_LAYER* - Layer routine calling time stepping of first part
!                      of prognostic aerosol computations 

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
!     JJMorcrette 20131001 DMS-related variables and diagnostics
!     SRemy       20150126 Add arguments for biomass burning injection heights
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMPHYDER, ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE,&
   & SURF_AND_MORE_TYPE, SURF_AND_MORE_LOCAL_TYPE, GEMS_LOCAL_TYPE
USE YOMPHY2  , ONLY : YRPHY2
USE YOM_YGFL , ONLY : YGFL
USE YOERAD   , ONLY : YRERAD

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (STATE_TYPE)              , INTENT (IN)   :: STATE
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (SURF_AND_MORE_LOCAL_TYPE), INTENT(INOUT) :: SURFL
TYPE (GEMS_LOCAL_TYPE)         , INTENT(INOUT) :: GEMSL
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "aer_wind.intfb.h"
#include "aer_phy2.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('AERINI_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NACTAERO=>YGFL%NACTAERO, &
 & LECSRAD=>YRERAD%LECSRAD, NCSRADF=>YRERAD%NCSRADF, NSW=>YRERAD%NSW, &
 & YSD_VD=>YDSURF%YSD_VD, YSD_VF=>YDSURF%YSD_VF, YSP_RR=>YDSURF%YSP_RR, &
 & YSP_SB=>YDSURF%YSP_SB, YSP_SG=>YDSURF%YSP_SG, TSPHY=>YRPHY2%TSPHY)

!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL AER_WIND AND AER_PHY2


CALL AER_WIND&
 &( KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KTILES,&
 &STATE%U(:,KDIM%KLEV),STATE%V(:,KDIM%KLEV),STATE%T(:,KDIM%KLEV),STATE%Q(:,KDIM%KLEV),&
 &PAUX%PAPRS(:,KDIM%KLEV),PAUX%PGEOM1(:,KDIM%KLEV),&
 &PSURF%PUSTRTI,PSURF%PVSTRTI,PSURF%PAHFSTI,PSURF%PEVAPTI,SURFL%ZFRTI,GEMSL%ZAZ0M,&
 &  GEMSL%ZAERWS, GEMSL%ZAERGUST, GEMSL%ZAERUST )

CALL AER_PHY2&
 &(YDGEOMETRY, KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON , KDIM%KTDIA, KDIM%KLEV   , KDIM%KTILES, KDIM%KSTGLO, &
 &GEMSL%ITRAC, GEMSL%IAERO, NSW  ,&
 &PAUX%PRS1 , PAUX%PRSF1, PAUX%PAPHI, STATE%T , PAUX%PVERVEL, GEMSL%ZCEN  , PAUX%PGEOMH,&
 &PSURF%PSD_VD(:,YSD_VD%YALB%MP), SURFL%ZALBD, PSURF%PSD_VF(:,YSD_VF%YALUVD%MP),&
 &PSURF%PSD_VF(:,YSD_VF%YAERDEP%MP),PSURF%PSD_VF(:,YSD_VF%YAERLTS%MP),PSURF%PSD_VF(:,YSD_VF%YAERSCC%MP),&
 &GEMSL%ZAERWS, GEMSL%ZAERGUST, GEMSL%ZAERUST,&
 &PSURF%PSD_VF(:,YSD_VF%YBCBF%MP), PSURF%PSD_VF(:,YSD_VF%YBCFF%MP), PSURF%PSD_VF(:,YSD_VF%YBCGF%MP),&
 &PSURF%PSD_VF(:,YSD_VF%YOMBF%MP), PSURF%PSD_VF(:,YSD_VF%YOMFF%MP), PSURF%PSD_VF(:,YSD_VF%YOMGF%MP),&
 &PSURF%PSD_VF(:,YSD_VF%YSO2L%MP), PSURF%PSD_VF(:,YSD_VF%YSO2H%MP), PSURF%PSD_VF(:,YSD_VF%YSOGF%MP),&
 &PSURF%PSD_VF(:,YSD_VF%YVOLC%MP), PSURF%PSD_VF(:,YSD_VF%YVOLE%MP), PSURF%PSD_VF(:,YSD_VF%YSOA%MP) ,&
 &PSURF%PSD_VF(:,YSD_VF%YDMSO%MP),&
 &PSURF%PSD_VF(:,YSD_VF%YCI%MP)  , PSURF%PSD_VF(:,YSD_VF%YINJF%MP) , PSURF%PSD_VD(:,YSD_VD%YBLH%MP) ,&
 &PAUX%PDELP, SURFL%ZFRTI, PSURF%PSD_VF(:,YSD_VF%YLSM%MP) , STATE%Q  ,&
 &PSURF%PSP_SG(:,YSP_SG%YF%MP9) , PSURF%PSP_RR(:,YSP_RR%YT%MP9)  , PAUX%PGELAM, PAUX%PGELAT, PAUX%PGEMU, SURFL%ZHSDFOR,&
 &STATE%U(:,KDIM%KLEV) , STATE%V(:,KDIM%KLEV) , PSURF%PSP_SB(:,1,YSP_SB%YQ%MP9)   , TSPHY, GEMSL%ZAZ0M,&
 &GEMSL%ZCFLX, GEMSL%ZTENC,&
 &GEMSL%ZDMSO, GEMSL%ZLDAY, GEMSL%ZLISS, GEMSL%ZSO2, GEMSL%ZTDMS,&
 &GEMSL%ZAERDDP, GEMSL%ZAERSDM, GEMSL%ZAERSRC, GEMSL%ZAERMAP, GEMSL%ZAERFLX, GEMSL%ZAERLIF,&
 &GEMSL%ZDMSI, GEMSL%ZODMS&
 &)

IF (LECSRAD .AND. NCSRADF == 1 .AND. NACTAERO >= 12) THEN
  DO JL=KDIM%KIDIA,KDIM%KFDIA
    PSURF%PSD_XA(JL,15,14)=SURFL%ZHSDFOR(JL)                        ! stand.dev. form orography
    PSURF%PSD_XA(JL,16,14)=SURFL%ZFRTI(JL,4)                        ! tile fraction
    PSURF%PSD_XA(JL,17,14)=SURFL%ZFRTI(JL,8)                        ! tile fraction
    PSURF%PSD_XA(JL,18,14)=0._JPRB
    PSURF%PSD_XA(JL,19,14)=PSURF%PSD_VD(JL,YSD_VD%YALB%MP)          ! background albedo
    PSURF%PSD_XA(JL,20,14)=PSURF%PSD_VF(JL,YSD_VF%YALUVD%MP)        ! diffuse UVis albedo
    PSURF%PSD_XA(JL,21,14)=SURFL%ZALBD(JL,1)                        ! diffuse albedo 1st interval
    PSURF%PSD_XA(JL,22,14)=PSURF%PSP_SG(JL,YSP_SG%YF%MP9)           ! snow SNS 
! - DMS-related
    PSURF%PSD_XA(JL,23,14)=GEMSL%ZDMSO(JL)
    PSURF%PSD_XA(JL,24,14)=GEMSL%ZLDAY(JL)
    PSURF%PSD_XA(JL,25,14)=GEMSL%ZSO2(JL)
    PSURF%PSD_XA(JL,26,14)=GEMSL%ZAERWS(JL)
    PSURF%PSD_XA(JL,27,14)=GEMSL%ZLISS(JL)
    PSURF%PSD_XA(JL,28,14)=GEMSL%ZTDMS(JL)
    PSURF%PSD_XA(JL,29,14)=GEMSL%ZODMS(JL)
    PSURF%PSD_XA(JL,30,14)=GEMSL%ZDMSI(JL)
  ENDDO
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('AERINI_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE AERINI_LAYER
