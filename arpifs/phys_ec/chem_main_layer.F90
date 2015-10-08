SUBROUTINE CHEM_MAIN_LAYER(YDDIMV,YDSURF,&
 ! Input quantities
  & KDIM, PAUX, STATE, PDIAG, SURFL, FLUX, PGFL, PTENGFL,&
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
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     --------------

!-----------------------------------------------------------------------

USE YOMDIMV            , ONLY : TDIMV
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMPHYDER , ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, SURF_AND_MORE_TYPE,&
   & FLUX_TYPE, GEMS_LOCAL_TYPE, SURF_AND_MORE_LOCAL_TYPE, AUX_DIAG_TYPE
USE YOMPHY2   , ONLY : YRPHY2
USE YOM_YGFL  , ONLY : YGFL
USE YOECLDP   , ONLY : YRECLDP, NCLDQR, NCLDQS, NCLDQI, NCLDQL
USE YOMCHEM   , ONLY : YRCHEM

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (STATE_TYPE)              , INTENT (IN)   :: STATE
TYPE (AUX_DIAG_TYPE)           , INTENT (IN)   :: PDIAG
TYPE (SURF_AND_MORE_LOCAL_TYPE), INTENT (IN)   :: SURFL
TYPE (FLUX_TYPE)               , INTENT (IN)   :: FLUX
REAL(KIND=JPRB)                , INTENT (IN)   :: PGFL(KDIM%KLON,KDIM%KLEV,YGFL%NDIM)
REAL(KIND=JPRB)                , INTENT (IN)   :: PTENGFL(KDIM%KLON,KDIM%KLEV,YGFL%NDIM1)
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (GEMS_LOCAL_TYPE)         , INTENT(INOUT) :: GEMSL
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM)           ::  JL, JK, JEXT
REAL(KIND=JPRB) :: ZWND(KDIM%KLON)

!REAL(KIND=JPRB) :: ZAERO(KDIM%KLON,KDIM%KLEV,YGFL%NACTAERO)
!REAL(KIND=JPRB) :: ZAERTAULT(KDIM%KLON,KDIM%KLEV,2)
!REAL(KIND=JPRB) :: ZAERTAULB(KDIM%KLON,KDIM%KLEV,2)
!REAL(KIND=JPRB) :: ZAERASYL(KDIM%KLON,KDIM%KLEV,2)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "chem_main.intfb.h"
#include "aer2massdia.intfb.h"

!     ------------------------------------------------------------------


IF (LHOOK) CALL DR_HOOK('CHEM_MAIN_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(NACTAERO=>YGFL%NACTAERO, NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1, &
 & LCHEM_DIA=>YRCHEM%LCHEM_DIA, &
 & YSD_VF=>YDSURF%YSD_VF, TSPHY=>YRPHY2%TSPHY)

!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL CHEM_MAIN

DO JL=KDIM%KIDIA,KDIM%KFDIA
  ZWND(JL)=SQRT( STATE%U(JL,KDIM%KLEV)*STATE%U(JL,KDIM%KLEV)&
   &           + STATE%V(JL,KDIM%KLEV)*STATE%V(JL,KDIM%KLEV) )
ENDDO 

!  Set aerosol fields and aerosol optical thickness if present
!IF (NACTAERO > 0) THEN
!  DO JEXT=1,NACTAERO
!    DO JK=1,KDIM%KLEV
!      DO JL=KDIM%KIDIA,KDIM%KFDIA
!        ZAERO(JL,JK,JEXT) = GEMSL%ZAEROP(JL,JK,JEXT) 
!      ENDDO
!    ENDDO
!  ENDDO
!  DO JEXT=1,2
!    DO JK=1,KDIM%KLEV
!      DO JL=KDIM%KIDIA,KDIM%KFDIA
!        ZAERTAULT(JL,JK,JEXT) = GEMSL%ZAERTAULT(JL,JK,JEXT) 
!        ZAERTAULB(JL,JK,JEXT) = GEMSL%ZAERTAULB(JL,JK,JEXT) 
!        ZAERASYL (JL,JK,JEXT) = GEMSL%ZAERASYL (JL,JK,JEXT) 
!      ENDDO
!    ENDDO
!  ENDDO
!ELSE
!  ZAERO(:,:,:)    =0.0_JPRB
!  ZAERTAULT(:,:,:)=0.0_JPRB
!  ZAERTAULB(:,:,:)=0.0_JPRB
!  ZAERASYL(:,:,:) =0.0_JPRB
!ENDIF

CALL CHEM_MAIN&
  &(YDDIMV, KDIM%KIDIA , KDIM%KFDIA , KDIM%KLON , KDIM%KLEV, KDIM%KVCLIS, GEMSL%ITRAC, GEMSL%ICHEM, &
  &TSPHY ,  KDIM%KFLDX  , KDIM%KFLDX2 , KDIM%KLEVX,&
  &PSURF%PSD_XA , PSURF%PSD_X2,  PAUX%PDELP, PAUX%PAPRS, PAUX%PAPRSF, PAUX%PGEOMH, STATE%Q, STATE%T,&
  &STATE%CLD(:,:,NCLDQL), STATE%CLD(:,:,NCLDQI), STATE%CLD(:,:,NCLDQR), STATE%CLD(:,:,NCLDQS),  STATE%A,&
  &FLUX%PFPLCL, FLUX%PFPLCN, FLUX%PFPLSL, FLUX%PFPLSN, PDIAG%PCOVPTOT, SURFL%ZALBD(:,2), ZWND, PSURF%PSD_VF(:,YSD_VF%YLSM%MP),&
  &PAUX%PMU0, PAUX%PGELAT, PAUX%PGELAM, PAUX%PGEMU, GEMSL%ZKOZO, GEMSL%ZCFLX, GEMSL%ZCHEMDV, PGFL,&
  &GEMSL%ZAEROP, GEMSL%ZAERTAULT, GEMSL%ZAERTAULB, GEMSL%ZAERASYL,&
  &  PTENGFL, GEMSL%ZCEN, GEMSL%ZTENC )

IF (LCHEM_DIA .AND. NACTAERO > 0 )   CALL AER2MASSDIA&
  &( KDIM%KIDIA , KDIM%KFDIA , KDIM%KLON , KDIM%KLEV, KDIM%KVCLIS, GEMSL%ITRAC, GEMSL%ICHEM, GEMSL%IAERO,&
  &TSPHY ,  KDIM%KFLDX  , KDIM%KFLDX2 , KDIM%KLEVX,&
  &  PSURF%PSD_XA ,PAUX%PDELP, GEMSL%ZAERDDP, GEMSL%ZAERSDM, GEMSL%ZAERSRC)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CHEM_MAIN_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE CHEM_MAIN_LAYER
