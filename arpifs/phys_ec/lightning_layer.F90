SUBROUTINE LIGHTNING_LAYER( &
 ! Input quantities
 &  KDIM, PAUX, LLKEYS, state, AUXL, PDIAG, FLUX, &
 ! Output quantity
 &  PNOEMI) 

!**** *LIGHTNING_LAYER* - Layer routine calling lightning scheme

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! PAUX     : Derived variables for general auxiliary quantities
! LLKEYS   : Derived variable with keys
! state    : Derived variable for model state
! tendency : D. V. for model tendencies (entering convection) from processes before 
! AUXL     : Derived variables for local auxiliary quantities
! PDIAG    : Derived variable for diagnostic quantities
! FLUX     : Derived variable for fluxes

!    ==== Output tendencies from convection ====
! PNOEMI   :  3D NO Emissions in            kg/m*2/s


!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION
!        This routine is not very active at the moment as most
!        of the output quantities are not passed higher...

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!      Original : 2012-11-22  F. VANA (c) ECMWF

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM ,   JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, &
  &  AUX_DIAG_TYPE, AUX_DIAG_LOCAL_TYPE, KEYS_LOCAL_TYPE, FLUX_TYPE

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (KEYS_LOCAL_TYPE)         , INTENT (IN)   :: LLKEYS
TYPE (STATE_TYPE)              , INTENT (IN)   :: state
TYPE (AUX_DIAG_LOCAL_TYPE)     , INTENT (IN)   :: AUXL
TYPE (AUX_DIAG_TYPE)           , INTENT (IN)   :: PDIAG
TYPE (FLUX_TYPE)               , INTENT (IN)   :: FLUX
REAL(KIND=JPRB)                , INTENT (OUT)  :: PNOEMI(KDIM%KLON,KDIM%KLEV)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ILMODE  
REAL(KIND=JPRB)    :: ZLIGH_TOT(KDIM%KLON), ZLIGH_CTG(KDIM%KLON), ZLIGH_EMI(KDIM%KLON), ZWMFU(KDIM%KLON)
REAL(KIND=JPRB)    :: ZCTOPH(KDIM%KLON), ZPRECMX(KDIM%KLON), ZICETOT(KDIM%KLON), ZCDEPTH(KDIM%KLON)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "culight.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LIGHTNING_LAYER',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL CULIGHT

ILMODE=4

CALL CULIGHT ( ILMODE, KDIM%KSMAX, &
  &    KDIM%KIDIA,     KDIM%KFDIA,     KDIM%KLON,    KDIM%KLEV, PAUX%PGAW, PAUX%PGELAT,&
  &    PAUX%PRSF1,     PAUX%PRS1,      PAUX%PAPHI,   PAUX%PAPHIF,  LLKEYS%LLLAND,&
  &    state%T,       AUXL%ZLU,       PDIAG%PMFU,&
  &    FLUX%PFPLCL,    FLUX%PFPLCN,&
  &    LLKEYS%LLCUM,     AUXL%ICBOT,     AUXL%ICTOP,&
  &    ZLIGH_TOT, ZLIGH_CTG, ZCTOPH,&
  &    ZPRECMX,   ZICETOT,   ZCDEPTH, ZWMFU, PNOEMI, ZLIGH_EMI)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LIGHTNING_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE LIGHTNING_LAYER
