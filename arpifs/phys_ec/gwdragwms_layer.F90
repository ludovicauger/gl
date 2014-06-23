SUBROUTINE GWDRAGWMS_LAYER( &
 ! Input quantities
 &  KDIM, state, PAUX, &
 ! Input/Output quantities
 & FLUX, PGFL)

!**** *GWDRAGWMS_LAYER* - Routine computing the full non orographic gravity wave drag

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! state    : Derived variable for updated model state
! PAUX     : Derived variables for general auxiliary quantities

!     ==== Input/output ====
! FLUX     : Derived variable for fluxes
! PGFL     : GFL atructure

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
!      Original : 2012-11-27  F. VANA (c) ECMWF

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMPHYDER, ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, FLUX_TYPE
USE YOM_YGFL , ONLY : YGFL
USE YOEGWWMS , ONLY : GTPHYGWWMS

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (STATE_TYPE)              , INTENT (IN)   :: state
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (FLUX_TYPE)               , INTENT(INOUT) :: FLUX
REAL(KIND=JPRB)                , INTENT(INOUT) :: PGFL(KDIM%KLON,KDIM%KLEV,YGFL%NDIM)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JK, JL
REAL(KIND=JPRB) :: ZRAINT(KDIM%KLON)
REAL(KIND=JPRB) :: ZFLXWGWU(KDIM%KLON,0:KDIM%KLEV), ZFLXWGWV(KDIM%KLON,0:KDIM%KLEV)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "gwdrag_wms.intfb.h"

!     ------------------------------------------------------------------

ASSOCIATE(YNOGW=>YGFL%YNOGW)
IF (LHOOK) CALL DR_HOOK('GWDRAGWMS_LAYER',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*         0.     INITIALIZATION

ZRAINT(KDIM%KIDIA:KDIM%KFDIA)=MAX(0.0_JPRB, &
  &  FLUX%PFPLCL(KDIM%KIDIA:KDIM%KFDIA,KDIM%KLEV)+FLUX%PFPLCN(KDIM%KIDIA:KDIM%KFDIA,KDIM%KLEV)+ &
  &  FLUX%PFPLSL(KDIM%KIDIA:KDIM%KFDIA,KDIM%KLEV)+FLUX%PFPLSN(KDIM%KIDIA:KDIM%KFDIA,KDIM%KLEV))

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL GWDRAG_WMS

CALL GWDRAG_WMS( KDIM%KIDIA,  KDIM%KFDIA, KDIM%KLON  , KDIM%KLEV , GTPHYGWWMS, &
  & state%T, state%u, state%v, PAUX%PAPRSF, PAUX%PAPRS, PAUX%PAPHIF, &
  & PAUX%PGELAT, ZRAINT, PGFL(:,:,YNOGW(1)%MP),PGFL(:,:,YNOGW(2)%MP), ZFLXWGWU, ZFLXWGWV )


!*         2.     ADD CONTRIBUTION TO GWD DRAG 

DO JK=0,KDIM%KLEV
  DO JL=KDIM%KIDIA,KDIM%KFDIA
    FLUX%PSTRDU(JL,JK)=FLUX%PSTRDU(JL,JK)+ZFLXWGWU(JL,JK)
    FLUX%PSTRDV(JL,JK)=FLUX%PSTRDV(JL,JK)+ZFLXWGWV(JL,JK)
  ENDDO
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GWDRAGWMS_LAYER',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE GWDRAGWMS_LAYER
