MODULE YOMCVER

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULNAM   
USE YOMCT0   , ONLY : LR2D     ,LECMWF   ,LNHDYN   ,LSLAG

IMPLICIT NONE

SAVE

! =============================================================================

! * Variables related to vertical discretisation in finite elements:

! LVERTFE : .T./.F. Finite element/conventional vertical discretisation.
! NVSCH   : type of basis if the finite element vertical discretisation is used.
!           1: linear functions.
!           3: Hermite cubic functions.

! LVFE_LAPL     : VFE for vertical Laplacian term (NH model)
! LVFE_LAPL_BC  : VFE for boundary cond. in vertical Laplacian term (NH model)
!               : if inner domain is purely in VFE manner
! LVFE_X_TERM   : VFE X-term (NH model)
! LVFE_Z_TERM   : VFE Z-term (w on full levels in NH model)
! LVFE_GW       : VFE for vertical velocity (NH model); in this case
!                 vertical velocity is at full levels.
! LVFE_DELNHPRE : VFE to compute [Delta pre] at full levels.
! LVFE_GWMPA    : VFE for AROME physics vertical velocity
!                 (NH model with AROME physics)
! LVFE_DERIB    : If VFE for derivatives in non-advective terms, use RDERB.
! LVFE_CENTRI   : Centripetal method for full levels eta_vfe calculation.
! RVFE_CENTRI   : Exponent in function computing eta_vfe if LVFE_CENTRI=T
! LVFE_APPROX   : Approximation (or interpolation) used to represent a function.
! LVFE_VDA      : T if variation diminishing spline approximaton of input
!                  vector in the case of LVFE_DERIB key or LVFE_INTB key.
! LVFE_INT_ECMWF: T if original ECMWF way to compute RINTE
!                 F if B-splines to compute RINTE (and RINTBF11 too)
! LVFE_INTB     : T if integrals with explicit BBC and TBC.
! NVFE_ORDER    : Order of spline (2 for linear, 4 for cubic ?)
! LVFE_LAPL_HALF: Vertical Laplacian uses derivative operators full->half->full

! ----------------------------------------------------------------------

LOGICAL :: LVERTFE
INTEGER(KIND=JPIM) :: NVSCH
LOGICAL :: LVFE_LAPL
LOGICAL :: LVFE_LAPL_BC
LOGICAL :: LVFE_X_TERM
LOGICAL :: LVFE_Z_TERM
LOGICAL :: LVFE_GW
LOGICAL :: LVFE_DELNHPRE
LOGICAL :: LVFE_GWMPA
LOGICAL :: LVFE_DERIB
LOGICAL :: LVFE_CENTRI
REAL(KIND=JPRB) :: RVFE_CENTRI
LOGICAL :: LVFE_APPROX
LOGICAL :: LVFE_VDA
LOGICAL :: LVFE_INT_ECMWF
LOGICAL :: LVFE_INTB
INTEGER(KIND=JPIM) :: NVFE_ORDER
LOGICAL :: LVFE_LAPL_HALF

! =============================================================================

NAMELIST/NAMCVER/LVERTFE,NVSCH, &
      & LVFE_LAPL,LVFE_LAPL_BC,LVFE_X_TERM,LVFE_GW,LVFE_Z_TERM,LVFE_GWMPA, &
      & LVFE_DELNHPRE,LVFE_DERIB, &
      & LVFE_CENTRI,RVFE_CENTRI,LVFE_APPROX,LVFE_VDA, &
      & LVFE_INT_ECMWF,LVFE_INTB,NVFE_ORDER,LVFE_LAPL_HALF

! =============================================================================

#include "abor1.intfb.h"
#include "posnam.intfb.h"

CONTAINS

! =============================================================================
SUBROUTINE SUCVER

!**** *SUCVER*   - Set-up for some keys
!                  used in the vertical finite elements discretisation

!     Purpose.
!     --------
!      sets-up YOMCVER

!**   Interface.
!     ----------
!        *CALL* *SUCVER(...)

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      K. Yessad (from some SUCT0 and SUDYN code).
!      Original : May 2012

! Modifications
! -------------
! End Modifications
!      ----------------------------------------------------------------

IMPLICIT NONE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('YOMCVER:SUCVER',0,ZHOOK_HANDLE)
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------

IF (LECMWF) THEN
  IF(.NOT.LNHDYN .AND. .NOT.LR2D) THEN
    IF(LSLAG) THEN
      LVERTFE=.TRUE.
      NVSCH=3
    ELSE
      LVERTFE=.FALSE.
      NVSCH=0
    ENDIF
  ELSE
    LVERTFE=.FALSE.
    NVSCH=0
  ENDIF
ELSE
  LVERTFE=.FALSE.
  NVSCH=0
ENDIF

LVFE_LAPL=LVERTFE.AND.LNHDYN
LVFE_LAPL_BC=LVERTFE.AND.LNHDYN
LVFE_X_TERM=LVERTFE
LVFE_GW=LVERTFE
LVFE_Z_TERM=LVERTFE.AND.LNHDYN
LVFE_DELNHPRE=LVERTFE.AND.LNHDYN
LVFE_GWMPA=.FALSE.
LVFE_DERIB=.FALSE.
LVFE_CENTRI=.FALSE.
RVFE_CENTRI=0.5_JPRB
LVFE_APPROX=.FALSE.
LVFE_VDA=.FALSE.
!!later LVFE_INT_ECMWF=.NOT.LNHDYN
LVFE_INT_ECMWF=.TRUE. ! ky: for the time being default = old VFE
LVFE_INTB=.FALSE.
NVFE_ORDER=4
LVFE_LAPL_HALF=.FALSE.

!      ----------------------------------------------------------------
!*       2.    Modifies default values.
!              -----------------------

CALL POSNAM(NULNAM,'NAMCVER')
READ(NULNAM,NAMCVER)

!     ------------------------------------------------------------------

!*       3.    Reset variables and test.
!              -------------------------

IF(.NOT.LVERTFE) NVSCH=0

! * Reset the LVFE_... keys to F if LVERTFE=F.
LVFE_LAPL=(LVERTFE.AND.LNHDYN).AND.LVFE_LAPL
LVFE_LAPL_BC=(LVERTFE.AND.LNHDYN).AND.LVFE_LAPL_BC
LVFE_X_TERM=LVERTFE.AND.LVFE_X_TERM
LVFE_GW=LVERTFE.AND.LVFE_GW
LVFE_Z_TERM=(LVERTFE.AND.LNHDYN).AND.LVFE_Z_TERM
LVFE_DELNHPRE=(LVERTFE.AND.LNHDYN).AND.LVFE_DELNHPRE
LVFE_GWMPA=LVERTFE.AND.LVFE_GWMPA
LVFE_DERIB=LVERTFE.AND.LVFE_DERIB
LVFE_INTB=(LVERTFE.AND. .NOT.LVFE_INT_ECMWF).AND.LVFE_INTB
LVFE_VDA=LVERTFE.AND.LVFE_VDA
LVFE_CENTRI=LVERTFE.AND.LVFE_CENTRI
LVFE_APPROX=(LVERTFE.AND. .NOT.LVFE_INT_ECMWF).AND.LVFE_APPROX
LVFE_LAPL_HALF=LVERTFE.AND.LVFE_LAPL_HALF

! * Reset LVFE_INT_ECMWF to .T. if LVERTFE.AND.NVSCH==1.
IF (LVERTFE.AND.NVSCH==1) THEN
  LVFE_INT_ECMWF=.TRUE.
  WRITE(NULOUT,*) ' SUCVER_EXTRA: LVERTFE.AND.NVSCH=1 => LVFE_INT_ECMWF set to TRUE'
ENDIF

! * Reset LVFE_CENTRI to .F. if LVERTFE.AND.LVFE_APPROX.
IF( LVERTFE.AND.LVFE_APPROX.AND.LVFE_CENTRI ) THEN
  ! * Approximation in VFE and centripetal definition of VFE_ETAH?
  LVFE_CENTRI=.FALSE.
  WRITE(NULOUT,*) ' SUCVER_EXTRA: LVERTFE.AND.LVFE_APPROX => LVFE_CENTRI set to FALSE'
ENDIF

! * Bound RVFE_CENTRI between 0 and 1.
RVFE_CENTRI=MAX(0._JPRB,MIN(1._JPRB,RVFE_CENTRI))

! * NVFE_ORDER must be >=2.
IF( NVFE_ORDER < 2 ) THEN
  CALL ABOR1(' SUCVER_EXTRA: NVFE_ORDER must be >= 2')
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('YOMCVER:SUCVER',1,ZHOOK_HANDLE)
END SUBROUTINE SUCVER

SUBROUTINE PRT_CVER

!**** *PRT_CVER*   - Prints YOMCVER/NAMCVER keys 
!      ----------------------------------------------------------------
IMPLICIT NONE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!      ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('YOMCVER:PRT_CVER',0,ZHOOK_HANDLE)
!      ----------------------------------------------------------------

WRITE(UNIT=NULOUT,FMT='('' '')')
WRITE(UNIT=NULOUT,FMT='('' Printings of YOMCVER/NAMCVER variables '')')
WRITE(UNIT=NULOUT,FMT='('' LVERTFE= '',L2,'' NVSCH= '',I2)') LVERTFE,NVSCH
WRITE(UNIT=NULOUT,FMT='('' LVFE_LAPL = '',L2)') LVFE_LAPL
WRITE(UNIT=NULOUT,FMT='('' LVFE_LAPL_BC = '',L2)') LVFE_LAPL_BC
WRITE(UNIT=NULOUT,FMT='('' LVFE_X_TERM = '',L2)') LVFE_X_TERM
WRITE(UNIT=NULOUT,FMT='('' LVFE_GW = '',L2)') LVFE_GW
WRITE(UNIT=NULOUT,FMT='('' LVFE_Z_TERM = '',L2)') LVFE_Z_TERM
WRITE(UNIT=NULOUT,FMT='('' LVFE_DELNHPRE = '',L2)') LVFE_DELNHPRE
WRITE(UNIT=NULOUT,FMT='('' LVFE_GWMPA = '',L2)') LVFE_GWMPA
WRITE(UNIT=NULOUT,FMT='('' LVFE_DERIB = '',L2)') LVFE_DERIB
WRITE(UNIT=NULOUT,FMT='('' LVFE_CENTRI = '',L2)') LVFE_CENTRI
WRITE(UNIT=NULOUT,FMT='('' RVFE_CENTRI= '',F20.14)') RVFE_CENTRI
WRITE(UNIT=NULOUT,FMT='('' LVFE_APPROX = '',L2)') LVFE_APPROX
WRITE(UNIT=NULOUT,FMT='('' LVFE_VDA = '',L2)') LVFE_VDA
WRITE(UNIT=NULOUT,FMT='('' LVFE_INT_ECMWF= '',L2)') LVFE_INT_ECMWF
WRITE(UNIT=NULOUT,FMT='('' LVFE_INTB = '',L2)') LVFE_INTB
WRITE(UNIT=NULOUT,FMT='('' NVFE_ORDER= '',I2)') NVFE_ORDER
WRITE(UNIT=NULOUT,FMT='('' LVFE_LAPL_HALF = '',L2)') LVFE_LAPL_HALF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('YOMCVER:PRT_CVER',1,ZHOOK_HANDLE)
END SUBROUTINE PRT_CVER

! =============================================================================
END MODULE YOMCVER
