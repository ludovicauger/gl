SUBROUTINE CHEM_MAIN_LAYER(YDVAB,YDDIMV,YDSURF,&
 ! Input quantities
  & YDMODEL,KDIM, PAUX, STATE, PDIAG, SURFL, FLUX, PGFL, PTENGFL,&
 ! Input/Output quantities
  & GEMSL, PSURF)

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

USE TYPE_MODEL         , ONLY : MODEL
USE YOMVERT            , ONLY : TVAB
USE YOMDIMV            , ONLY : TDIMV
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMPHYDER , ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, SURF_AND_MORE_TYPE,&
   & FLUX_TYPE, GEMS_LOCAL_TYPE, SURF_AND_MORE_LOCAL_TYPE, AUX_DIAG_TYPE
USE YOECLDP   , ONLY : NCLDQR, NCLDQS, NCLDQI, NCLDQL
!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TVAB)                     , INTENT (IN)    :: YDVAB
TYPE(TDIMV)                    , INTENT (IN)    :: YDDIMV
TYPE(TSURF)                    , INTENT (INOUT) :: YDSURF
TYPE(MODEL)                     ,INTENT(INOUT)  :: YDMODEL
TYPE (DIMENSION_TYPE)          , INTENT (IN)    :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)    :: PAUX
TYPE (STATE_TYPE)              , INTENT (IN)    :: STATE
TYPE (AUX_DIAG_TYPE)           , INTENT (IN)    :: PDIAG
TYPE (SURF_AND_MORE_LOCAL_TYPE), INTENT (IN)    :: SURFL
TYPE (FLUX_TYPE)               , INTENT (IN)    :: FLUX
REAL(KIND=JPRB)                , INTENT (IN)    :: PGFL(KDIM%KLON,KDIM%KLEV,YDMODEL%YRML_GCONF%YGFL%NDIM)
REAL(KIND=JPRB)                , INTENT (IN)    :: PTENGFL(KDIM%KLON,KDIM%KLEV,YDMODEL%YRML_GCONF%YGFL%NDIM1)
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT)  :: PSURF
TYPE (GEMS_LOCAL_TYPE)         , INTENT(INOUT)  :: GEMSL
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM)           ::  JL
REAL(KIND=JPRB) :: ZWND(KDIM%KLON)

!REAL(KIND=JPRB) :: ZAERO(KDIM%KLON,KDIM%KLEV,YGFL%NACTAERO)
!REAL(KIND=JPRB) :: ZAERTAULT(KDIM%KLON,KDIM%KLEV,2)
!REAL(KIND=JPRB) :: ZAERTAULB(KDIM%KLON,KDIM%KLEV,2)
!REAL(KIND=JPRB) :: ZAERASYL(KDIM%KLON,KDIM%KLEV,2)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "chem_main.intfb.h"
#include "aer2massdia.intfb.h"
#include "ghg_main.intfb.h"
!     ------------------------------------------------------------------


IF (LHOOK) CALL DR_HOOK('CHEM_MAIN_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(YGFL=>YDMODEL%YRML_GCONF%YGFL,YDPHY2=>YDMODEL%YRML_PHY_MF%YRPHY2,YDCOMPO=>YDMODEL%YRML_CHEM%YRCOMPO)
ASSOCIATE(NACTAERO=>YGFL%NACTAERO, NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1,&
 & LCHEM_DIA=>YDCOMPO%LCHEM_DIA,NCHEM=>YGFL%NCHEM, NGHG=>YGFL%NGHG,&
 & YSD_VF=>YDSURF%YSD_VF, TSPHY=>YDPHY2%TSPHY)
!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL CHEM_MAIN

IF (NCHEM > 0 ) THEN  
  DO JL=KDIM%KIDIA,KDIM%KFDIA
    ZWND(JL)=SQRT( STATE%U(JL,KDIM%KLEV)*STATE%U(JL,KDIM%KLEV)&
     &           + STATE%V(JL,KDIM%KLEV)*STATE%V(JL,KDIM%KLEV) )
  ENDDO 

  CALL CHEM_MAIN &
    &( YDVAB, YDDIMV, YDMODEL, KDIM%KIDIA , KDIM%KFDIA , KDIM%KLON , KDIM%KLEV, KDIM%KVCLIS, GEMSL%ITRAC, GEMSL%ICHEM,&
    &  TSPHY , KDIM%KGPLAT,  KDIM%KFLDX  , KDIM%KFLDX2 , KDIM%KLEVX,&
    &  PSURF%PSD_XA , PSURF%PSD_X2,  PAUX%PDELP, PAUX%PAPRS, PAUX%PAPRSF, PAUX%PGEOMH, STATE%Q, STATE%T,&
    &  STATE%CLD(:,:,NCLDQL), STATE%CLD(:,:,NCLDQI), STATE%CLD(:,:,NCLDQR), STATE%CLD(:,:,NCLDQS),  STATE%A,& 
    &  FLUX%PFPLCL, FLUX%PFPLCN, FLUX%PFPLSL, FLUX%PFPLSN, PDIAG%PCOVPTOT,& 
    &  SURFL%ZALBD(:,2), ZWND, PSURF%PSD_VF(:,YSD_VF%YLSM%MP),& 
    &  PAUX%PMU0, PAUX%PGELAT, PAUX%PGELAM, PAUX%PGEMU, GEMSL%ZKOZO, GEMSL%ZCFLX, GEMSL%ZCFLXO, GEMSL%ZCHEMDV, PGFL,&
    &  GEMSL%ZAEROP, GEMSL%ZAERTAULT, GEMSL%ZAERTAULB, GEMSL%ZAERASYL,&
    &  PTENGFL, GEMSL%ZCEN, GEMSL%ZTENC )
ENDIF

IF ( NGHG > 0 )  THEN
   CALL GHG_MAIN&
  &( YDMODEL%YRML_CHEM,YGFL, &
  & KDIM%KIDIA , KDIM%KFDIA , KDIM%KLON , KDIM%KLEV, KDIM%KFLDX, KDIM%KLEVX, GEMSL%ITRAC, TSPHY, PAUX%PAPRS, GEMSL%ZLRCH4,&
  &  GEMSL%ZCFLX, PGFL, PTENGFL, PSURF%PSD_XA,  GEMSL%ZCEN, GEMSL%ZTENC )
ENDIF 

IF ( LCHEM_DIA .AND. NACTAERO > 0 ) THEN
   CALL AER2MASSDIA&
  &( YGFL, KDIM%KIDIA , KDIM%KFDIA , KDIM%KLON , KDIM%KLEV, KDIM%KVCLIS, GEMSL%ITRAC, GEMSL%ICHEM, GEMSL%IAERO,&
  &  TSPHY ,  KDIM%KFLDX  , KDIM%KFLDX2 , KDIM%KLEVX,&
  &  PSURF%PSD_XA ,GEMSL%ZAERDDP, GEMSL%ZAERSDM, GEMSL%ZAERSRC)
ENDIF 

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CHEM_MAIN_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE CHEM_MAIN_LAYER
