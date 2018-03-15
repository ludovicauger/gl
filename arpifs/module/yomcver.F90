MODULE YOMCVER

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULNAM   
USE YOMCT0   , ONLY : LR2D     ,LECMWF   ,LNHDYN   ,LSLAG

IMPLICIT NONE

SAVE

! =============================================================================

! * Variables related to vertical discretisation in finite elements:

! NVSCH         : type of basis if the finite element vertical discretisation is used.
!               (1=>linear functions, 3=>Hermite cubic functions)
! NVFE_TYPE     : Type of spline basis used for finite element vertical discretisation.
!               (1 = linear, 3 = cubic)
! NVFE_ORDER    : Order of spline used in VFE; NVFE_ORDER=NVFE_TYPE+1
! NVFE_INTBC/DERBC : Boundary conditions used for integrals/derivatives
!               0 - no bc applied (RINTE/RDERI/RDDERI used)
!               1 - old LVFE_INTB/DERIB (as in cy45)
!               2 - implicit definition through basis
!               3 - explicit definition
! NVFE_INTERNALS: number of internals knots
! NVFE_BC       : integer that determines the way the boundary knots are defined
!               0 - full levels used
!               1 - regular distribution between last internal knot and boundary

! LVERTFE       : .T./.F. Finite element/conventional vertical discretisation.
! LVFE_LAPL     : VFE for vertical Laplacian term (NH model)
! LVFE_LAPL_BC  : VFE for boundary cond. in vert. Laplacian term (NH model)
! LVFE_LAPL_TBC/BBC: VFE for top/bottom boundary cond. in vert. Laplacian term (NH model)
!               : if inner domain is purely in VFE manner
! LVFE_LAPL2PI  : simpler formula for vertical Laplacian in VFE
! RLAPL2PI      : parameter used for simpler Laplacian in VFE
! LVFE_X_TERM   : VFE X-term (NH model)
! LVFE_Z_TERM   : VFE Z-term (w on full levels in NH model)
! LVFE_GW       : VFE for vertical velocity (NH model); in this case
!                 vertical velocity is at full levels.
! LVFE_DELNHPRE : VFE to compute [Delta pre] at full levels.
! LVFE_GWMPA    : VFE for AROME physics vertical velocity
!                 (NH model with AROME physics)
! LVFE_CENTRI   : Centripetal method for full levels eta_vfe calculation.
! RVFE_CENTRI   : Exponent in function computing eta_vfe if LVFE_CENTRI=T
! LVFE_APPROX   : Approximation (or interpolation) used to represent a function.
! LVFE_ECMWF    : T if original ECMWF way to compute vertical integral and derivative
! LVFE_LAPL_HALF: Vertical Laplacian uses derivative operators full->half->full
! LVFE_FIX_ORDER: T/F - VFE operators defined with fixed order splines/fixed knot sequence
!                 (BCs are included by changing order of splines)
! LVFE_GW_HALF  : T - GW on HALF levels under key LGWADV 
! LVFE_MAXIMAS  : T/F - full levels at maximas of spline basis functions/full
!                 levels - Greville abscissa - Variation diminishing approach
! LVFE_VERBOSE  : print several diagnostics or not
! RMINDETA      : minimum distance between knots; for smaller intervals knots
!                 are considered to be equal (multiple knots)

! ----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: NVSCH
INTEGER(KIND=JPIM) :: NVFE_TYPE
INTEGER(KIND=JPIM) :: NVFE_ORDER
INTEGER(KIND=JPIM) :: NVFE_INTBC
INTEGER(KIND=JPIM) :: NVFE_DERBC
INTEGER(KIND=JPIM) :: NVFE_INTERNALS
INTEGER(KIND=JPIM) :: NVFE_BC
LOGICAL :: LVERTFE
LOGICAL :: LVFE_LAPL
LOGICAL :: LVFE_LAPL_BC
LOGICAL :: LVFE_LAPL_TBC
LOGICAL :: LVFE_LAPL_BBC
LOGICAL :: LVFE_LAPL2PI
REAL(KIND=JPRB) :: RLAPL2PI = 0._JPRB
LOGICAL :: LVFE_X_TERM
LOGICAL :: LVFE_Z_TERM
LOGICAL :: LVFE_GW
LOGICAL :: LVFE_DELNHPRE
LOGICAL :: LVFE_GWMPA
LOGICAL :: LVFE_CENTRI
REAL(KIND=JPRB) :: RVFE_CENTRI
LOGICAL :: LVFE_APPROX
LOGICAL :: LVFE_ECMWF
LOGICAL :: LVFE_LAPL_HALF
LOGICAL :: LVFE_FIX_ORDER
LOGICAL :: LVFE_GW_HALF
LOGICAL :: LVFE_MAXIMAS
LOGICAL :: LVFE_VERBOSE
REAL(KIND=JPRB) :: RMINDETA

! =============================================================================

NAMELIST/NAMCVER/NVSCH,NVFE_TYPE,NVFE_INTBC,NVFE_DERBC,NVFE_BC, &
      & LVERTFE,LVFE_LAPL,LVFE_LAPL_BC,LVFE_LAPL_TBC,LVFE_LAPL_BBC, &
      & LVFE_LAPL2PI,RLAPL2PI,LVFE_X_TERM,LVFE_Z_TERM,LVFE_GW, &
      & LVFE_DELNHPRE,LVFE_GWMPA,LVFE_CENTRI,RVFE_CENTRI,LVFE_APPROX, &
      & LVFE_ECMWF,LVFE_LAPL_HALF,LVFE_FIX_ORDER,LVFE_GW_HALF, &
      & LVFE_MAXIMAS,LVFE_VERBOSE,RMINDETA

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
      NVFE_TYPE=3
    ELSE
      LVERTFE=.FALSE.
      NVFE_TYPE=0
    ENDIF
  ELSE
    LVERTFE=.FALSE.
    NVFE_TYPE=0
  ENDIF
ELSE
  LVERTFE=.FALSE.
  NVFE_TYPE=0
ENDIF
NVFE_ORDER=NVFE_TYPE+1

NVSCH=0
NVFE_INTBC=0
NVFE_DERBC=0
NVFE_INTERNALS=0
NVFE_BC=0

LVFE_LAPL=LVERTFE.AND.LNHDYN
LVFE_LAPL_BC=LVERTFE.AND.LNHDYN
LVFE_LAPL_TBC=LVERTFE.AND.LNHDYN
LVFE_LAPL_BBC=LVERTFE.AND.LNHDYN
LVFE_LAPL2PI=LVERTFE.AND.LNHDYN
LVFE_X_TERM=LVERTFE.AND.LNHDYN
LVFE_GW=LVERTFE.AND.LNHDYN
LVFE_Z_TERM=LVERTFE.AND.LNHDYN
LVFE_DELNHPRE=LVERTFE.AND.LNHDYN
LVFE_GWMPA=.FALSE.
LVFE_CENTRI=.FALSE.
RVFE_CENTRI=0.5_JPRB
LVFE_APPROX=.FALSE.
!!later LVFE_ECMWF=.NOT.LNHDYN
LVFE_ECMWF=.TRUE. ! ky: for the time being default = old VFE
LVFE_LAPL_HALF=.FALSE.
LVFE_FIX_ORDER=.TRUE.
LVFE_GW_HALF=.FALSE.
LVFE_MAXIMAS=.FALSE.
LVFE_VERBOSE=.FALSE.
RMINDETA=0.0_JPRB


!      ----------------------------------------------------------------
!*       2.    Modifies default values.
!              -----------------------

CALL POSNAM(NULNAM,'NAMCVER')
READ(NULNAM,NAMCVER)

!     ------------------------------------------------------------------

!*       3.    Reset variables and test.
!              -------------------------

IF (NVSCH/=0) THEN
  NVFE_TYPE=NVSCH
ENDIF
IF(.NOT.LVERTFE) THEN
  NVFE_TYPE=0
  NVFE_INTBC = 0
  NVFE_DERBC = 0
ENDIF
IF (LVFE_ECMWF) THEN
  NVFE_INTBC = 0
  NVFE_DERBC = 0
ENDIF
NVFE_ORDER=NVFE_TYPE+1

! * Reset the LVFE_... keys to F if LVERTFE=F.
LVFE_LAPL=(LVERTFE.AND.LNHDYN).AND.LVFE_LAPL
LVFE_LAPL_BC=(LVERTFE.AND.LNHDYN).AND.LVFE_LAPL_BC
LVFE_LAPL_TBC=(LVERTFE.AND.LNHDYN).AND.LVFE_LAPL_TBC
LVFE_LAPL_BBC=(LVERTFE.AND.LNHDYN).AND.LVFE_LAPL_BBC
LVFE_LAPL2PI=(LVERTFE.AND.LNHDYN).AND.LVFE_LAPL2PI
LVFE_X_TERM=LVERTFE.AND.LVFE_X_TERM
LVFE_Z_TERM=(LVERTFE.AND.LNHDYN).AND.LVFE_Z_TERM
LVFE_GW=LVERTFE.AND.LVFE_GW
LVFE_DELNHPRE=(LVERTFE.AND.LNHDYN).AND.LVFE_DELNHPRE
LVFE_GWMPA=LVERTFE.AND.LVFE_GWMPA
LVFE_CENTRI=LVERTFE.AND.LVFE_CENTRI
LVFE_APPROX=(LVERTFE.AND. .NOT.LVFE_ECMWF).AND.LVFE_APPROX
LVFE_LAPL_HALF=LVERTFE.AND.LVFE_LAPL_HALF
LVFE_FIX_ORDER=LVERTFE.AND.LVFE_FIX_ORDER
LVFE_GW_HALF=LVERTFE.AND.LVFE_GW_HALF
LVFE_MAXIMAS=LVERTFE.AND.LVFE_MAXIMAS
LVFE_VERBOSE=LVERTFE.AND.LVFE_VERBOSE

! * Reset LVFE_ECMWF to .T. if LVERTFE.AND.NVFE_TYPE==1.
IF (LVERTFE.AND.NVFE_TYPE==1) THEN
  LVFE_ECMWF=.TRUE.
  WRITE(NULOUT,*) ' SUCVER: LVERTFE.AND.NVFE_TYPE=1 => LVFE_ECMWF set to TRUE'
ENDIF

! * Reset LVFE_ECMWF to .T. if .NOT.LNHDYN
IF (LVERTFE.AND..NOT.LNHDYN) THEN
  LVFE_ECMWF=.TRUE.
  WRITE(NULOUT,*) ' SUCVER: LVERTFE in hydrostatic model => LVFE_ECMWF set to TRUE'
ENDIF

! * Reset LVFE_CENTRI to .F. if LVERTFE.AND.LVFE_APPROX.
IF( LVERTFE.AND.LVFE_APPROX.AND.LVFE_CENTRI ) THEN
  ! * Approximation in VFE and centripetal definition of VFE_ETAH?
  LVFE_CENTRI=.FALSE.
  WRITE(NULOUT,*) ' SUCVER: LVERTFE.AND.LVFE_APPROX => LVFE_CENTRI set to FALSE'
ENDIF

! * Bound RVFE_CENTRI between 0 and 1.
RVFE_CENTRI=MAX(0._JPRB,MIN(1._JPRB,RVFE_CENTRI))

! * NVFE_TYPE must be >=1.
IF( LVERTFE .AND. NVFE_TYPE < 1 ) THEN
  CALL ABOR1(' SUCVER: for VFE NVFE_TYPE must be >= 1')
ENDIF

! * NVFE_INTBC/DERBC must be <=3.
IF( LVERTFE .AND. NVFE_INTBC > 3 ) THEN
  CALL ABOR1(' SUCVER: for VFE NVFE_INTBC must be <= 3')
ENDIF
IF( LVERTFE .AND. NVFE_DERBC > 3 ) THEN
  CALL ABOR1(' SUCVER: for VFE NVFE_DERBC must be <= 3')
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
WRITE(UNIT=NULOUT,FMT='('' LVERTFE= '',L2,'' NVFE_TYPE= '',I2)') LVERTFE,NVFE_TYPE
WRITE(UNIT=NULOUT,FMT='('' NVFE_ORDER= '',I2)') NVFE_ORDER
WRITE(UNIT=NULOUT,FMT='('' NVFE_INTBC= '',I2)') NVFE_INTBC
WRITE(UNIT=NULOUT,FMT='('' NVFE_DERBC= '',I2)') NVFE_DERBC
WRITE(UNIT=NULOUT,FMT='('' LVFE_LAPL = '',L2)') LVFE_LAPL
WRITE(UNIT=NULOUT,FMT='('' LVFE_LAPL_BC = '',L2)') LVFE_LAPL_BC
WRITE(UNIT=NULOUT,FMT='('' LVFE_LAPL_TBC = '',L2)') LVFE_LAPL_TBC
WRITE(UNIT=NULOUT,FMT='('' LVFE_LAPL_BBC = '',L2)') LVFE_LAPL_BBC
WRITE(UNIT=NULOUT,FMT='('' LVFE_LAPL2PI = '',L2,'' RLAPL2PI ='',F20.14)') LVFE_LAPL2PI,RLAPL2PI
WRITE(UNIT=NULOUT,FMT='('' LVFE_X_TERM = '',L2)') LVFE_X_TERM
WRITE(UNIT=NULOUT,FMT='('' LVFE_Z_TERM = '',L2)') LVFE_Z_TERM
WRITE(UNIT=NULOUT,FMT='('' LVFE_GW = '',L2)') LVFE_GW
WRITE(UNIT=NULOUT,FMT='('' LVFE_DELNHPRE = '',L2)') LVFE_DELNHPRE
WRITE(UNIT=NULOUT,FMT='('' LVFE_GWMPA = '',L2)') LVFE_GWMPA
WRITE(UNIT=NULOUT,FMT='('' LVFE_CENTRI = '',L2,'' RVFE_CENTRI= '',F20.14)') LVFE_CENTRI,RVFE_CENTRI
WRITE(UNIT=NULOUT,FMT='('' LVFE_APPROX = '',L2)') LVFE_APPROX
WRITE(UNIT=NULOUT,FMT='('' LVFE_ECMWF= '',L2)') LVFE_ECMWF
WRITE(UNIT=NULOUT,FMT='('' LVFE_LAPL_HALF = '',L2)') LVFE_LAPL_HALF
WRITE(UNIT=NULOUT,FMT='('' LVFE_FIX_ORDER = '',L2)') LVFE_FIX_ORDER
WRITE(UNIT=NULOUT,FMT='('' LVFE_GW_HALF = '',L2)') LVFE_GW_HALF
WRITE(UNIT=NULOUT,FMT='('' LVFE_MAXIMAS = '',L2)') LVFE_MAXIMAS
WRITE(UNIT=NULOUT,FMT='('' LVFE_VERBOSE = '',L2)') LVFE_VERBOSE
WRITE(UNIT=NULOUT,FMT='('' RMINDETA = '',F20.14)') RMINDETA

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('YOMCVER:PRT_CVER',1,ZHOOK_HANDLE)
END SUBROUTINE PRT_CVER

! =============================================================================
END MODULE YOMCVER
