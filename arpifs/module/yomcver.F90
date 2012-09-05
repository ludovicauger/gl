MODULE YOMCVER

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULNAM   
USE YOMCT0   , ONLY : NCONF    ,LECMWF   ,LNHDYN   ,LSLAG
USE YOMDYNA  , ONLY : LNH_GEOGW,LGWADV

IMPLICIT NONE

SAVE

! =============================================================================

! * Variables related to vertical discretisation in finite elements:

! LVERTFE : .T./.F. Finite element/conventional vertical discretisation.
! NVSCH   : type of basis if the finite element vertical discretisation is used.
!           1: linear functions.
!           3: Hermite cubic functions.

! LRNHC1  : .T.: in the NH model, ensure constraint C1 by using (FD,NDLNPR=1)
!           in the linear terms (SI scheme) even if other vertical
!           discretisations (ex VFE) are activated in the non-linear model.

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
! LVFE_DBCS     : If VFE for derivatives in non-advective terms, use RDERI
!                 and correct surface boundary condition.
! LVFE_DBCT     : If VFE for derivatives in non-advective terms, use RDERI
!                 and correct top boundary condition.
! ----------------------------------------------------------------------

LOGICAL :: LVERTFE
INTEGER(KIND=JPIM) :: NVSCH
LOGICAL :: LRNHC1
LOGICAL :: LVFE_LAPL
LOGICAL :: LVFE_LAPL_BC
LOGICAL :: LVFE_X_TERM
LOGICAL :: LVFE_Z_TERM
LOGICAL :: LVFE_GW
LOGICAL :: LVFE_DELNHPRE
LOGICAL :: LVFE_GWMPA
LOGICAL :: LVFE_DERIB
LOGICAL :: LVFE_DBCS
LOGICAL :: LVFE_DBCT

! =============================================================================

NAMELIST/NAMCVER/LVERTFE,NVSCH,LRNHC1 &
      &,LVFE_LAPL,LVFE_LAPL_BC,LVFE_X_TERM,LVFE_GW,LVFE_Z_TERM,LVFE_GWMPA &
      &,LVFE_DELNHPRE,LVFE_DBCS,LVFE_DBCT,LVFE_DERIB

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
LOGICAL :: LL2D
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('YOMCVER:SUCVER',0,ZHOOK_HANDLE)
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------

! must be replaced later by LR2D
LL2D=(NCONF/100 == 2).OR.(MOD(NCONF,100)/10 == 2)

IF (LECMWF) THEN
  IF(.NOT.LNHDYN .AND. .NOT.LL2D) THEN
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

LRNHC1=.FALSE.

LVFE_LAPL=LVERTFE.AND.LNHDYN
LVFE_LAPL_BC=LVERTFE.AND.LNHDYN
LVFE_X_TERM=LVERTFE
LVFE_GW=LVERTFE
LVFE_Z_TERM=LVERTFE.AND.LNHDYN
LVFE_DELNHPRE=LVERTFE.AND.LNHDYN
LVFE_GWMPA=.FALSE.
LVFE_DERIB=.FALSE.
LVFE_DBCS=.FALSE.
LVFE_DBCT=.FALSE.

!      ----------------------------------------------------------------
!*       2.    Modifies default values.
!              -----------------------

CALL POSNAM(NULNAM,'NAMCVER')
READ(NULNAM,NAMCVER)

!     ------------------------------------------------------------------

!*       3.    Reset variables and test.
!              -------------------------

IF(.NOT.LVERTFE) NVSCH=0

! * FD vertical discretisation used in a Phi-gw NH model?
IF( LNH_GEOGW.AND.(.NOT.LVERTFE) ) THEN
  WRITE (NULOUT,*) ' SUCVER: Phi-gw NH model is currently coded only for VFE.'
  CALL ABOR1('SUCVER: ABOR1 CALLED')
ENDIF

! * Reset the LVFE_... keys to F if LVERTFE=F.
LVFE_LAPL=(LVERTFE.AND.LNHDYN).AND.LVFE_LAPL
LVFE_LAPL_BC=(LVERTFE.AND.LNHDYN).AND.LVFE_LAPL_BC
LVFE_X_TERM=LVERTFE.AND.LVFE_X_TERM
LVFE_GW=LVERTFE.AND.LVFE_GW
LVFE_Z_TERM=(LVERTFE.AND.LNHDYN).AND.LVFE_Z_TERM
LVFE_DELNHPRE=(LVERTFE.AND.LNHDYN).AND.LVFE_DELNHPRE
LVFE_GWMPA=LVERTFE.AND.LVFE_GWMPA
LVFE_DERIB=LVERTFE.AND.LVFE_DERIB
LVFE_DBCS=LVERTFE.AND.LVFE_DBCS
LVFE_DBCT=LVERTFE.AND.LVFE_DBCT

! * Reset the LVFE_... keys to T if LVERTFE=T and LNH_GEOGW=T.
!   (remark: some of them are not used in this case but they are reset
!   to .T. for safety).
!   LVFE_DELNHPRE is not reset (can be set to F or T). 
IF (LNH_GEOGW.AND.LVERTFE) THEN
  LVFE_LAPL=.TRUE.
  LVFE_LAPL_BC=.TRUE.
  LVFE_X_TERM=.TRUE.
  LVFE_GW=.TRUE.
  LVFE_Z_TERM=.TRUE.
ENDIF

! * Check that we have not LVFE_LAPL=T, LVFE_LAPL_BC=T if LGWADV=T.
IF (LGWADV.AND.(LVFE_LAPL.OR.LVFE_LAPL_BC)) THEN
  WRITE(NULOUT,*) ' SUCVER: If LGWADV=T, LVFE_LAPL,LVFE_LAPL_BC should be F'
  CALL ABOR1('SUCVER: ABOR1 CALLED')
ENDIF

! * If LVFE_DBCS=T or LVFE_DBCT=T, LVFE_DERIB should be F.
IF ((LVFE_DBCS.OR.LVFE_DBCT).AND.LVFE_DERIB) THEN
  WRITE(NULOUT,*) ' SUCVER: If (LVFE_DBCS.OR.LVFE_DBCT)=T, LVFE_DERIB should be F'
  CALL ABOR1('SUCVER: ABOR1 CALLED')
ENDIF
! * If LVFE_DERIB=T, LVFE_DBCS and LVFE_DBCT should be F.
IF (LVFE_DERIB.AND.(LVFE_DBCS.OR.LVFE_DBCT)) THEN
  WRITE(NULOUT,*) ' SUCVER: If LVFE_DERIB=T, LVFE_DBCS and LVFE_DBCT should be F'
  CALL ABOR1('SUCVER: ABOR1 CALLED')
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
WRITE(UNIT=NULOUT,FMT='('' LRNHC1= '',L2)') LRNHC1
WRITE(UNIT=NULOUT,FMT='('' LVFE_LAPL = '',L2)') LVFE_LAPL
WRITE(UNIT=NULOUT,FMT='('' LVFE_LAPL_BC = '',L2)') LVFE_LAPL_BC
WRITE(UNIT=NULOUT,FMT='('' LVFE_X_TERM = '',L2)') LVFE_X_TERM
WRITE(UNIT=NULOUT,FMT='('' LVFE_GW = '',L2)') LVFE_GW
WRITE(UNIT=NULOUT,FMT='('' LVFE_Z_TERM = '',L2)') LVFE_Z_TERM
WRITE(UNIT=NULOUT,FMT='('' LVFE_DELNHPRE = '',L2)') LVFE_DELNHPRE
WRITE(UNIT=NULOUT,FMT='('' LVFE_GWMPA = '',L2)') LVFE_GWMPA
WRITE(UNIT=NULOUT,FMT='('' LVFE_DERIB = '',L2)') LVFE_DERIB
WRITE(UNIT=NULOUT,FMT='('' LVFE_DBCS = '',L2)') LVFE_DBCS
WRITE(UNIT=NULOUT,FMT='('' LVFE_DBCT = '',L2)') LVFE_DBCT

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('YOMCVER:PRT_CVER',1,ZHOOK_HANDLE)
END SUBROUTINE PRT_CVER

! =============================================================================
END MODULE YOMCVER
