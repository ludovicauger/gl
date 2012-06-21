SUBROUTINE SPEC2SPGP(YDCV,YDSP,YDGP)

!   Purpose.
!   --------
!     Converts spectral fields only (like control variable) into
!     spectral and grid point fields.
!
!   Author.
!   -------
!     Y. Tremolet
!
!   Modifications.
!   --------------
!     Original   17-Mar-2004
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMDIM  , ONLY: NSMAX, NMSMAX
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE
TYPE(SPECTRAL_FIELD), INTENT(IN)    :: YDCV
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP
TYPE(GRIDPOINT_FIELD),INTENT(INOUT) :: YDGP

INTEGER(KIND=JPIM) :: jf
INTEGER(KIND=JPIM), ALLOCATABLE :: igrib(:)
TYPE(SPECTRAL_FIELD) :: YLSP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "spec2grid.intfb.h"
#include "spec_part_copy.intfb.h"
#include "abor1.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPEC2SPGP',0,ZHOOK_HANDLE)
IF (YDCV%NS3D/=YDSP%NS3D+YDGP%NG3D) CALL ABOR1('SPEC2SPGP: Error nb 3D fields')
IF (YDCV%NS2G/=YDSP%NS2G+YDGP%NG2D) CALL ABOR1('SPEC2SPGP: Error nb 2D fields')
IF (YDCV%NSPEC2/=YDSP%NSPEC2) CALL ABOR1('SPEC2SPGP: Error resolution')
IF (YDCV%NFLEVL/=YDSP%NFLEVL) CALL ABOR1('SPEC2SPGP: Error levels')

CALL SPEC_PART_COPY(YDSP,YDCV)

! Transform to grid point
! -----------------------
IF (YDGP%NG3D>0 .OR. YDGP%NG2D>0) THEN
  ALLOCATE(igrib(YDGP%NG3D+YDGP%NG2D))
  DO jf=1,YDGP%NG3D
    igrib(jf)=YDCV%NGRIB3(YDSP%NS3D+jf)
  ENDDO
  DO jf=1,YDGP%NG2D
    igrib(YDGP%NG3D+jf)=YDCV%NGRIB2(YDSP%NS2G+jf)
  ENDDO
  CALL ALLOCATE_SPEC(YLSP,NSMAX,NMSMAX,YDGP%NG3D,YDGP%NG2D,0,igrib)

  CALL SPEC_PART_COPY(YLSP,YDCV)
  CALL SPEC2GRID(YLSP,YDGP)

  CALL DEALLOCATE_SPEC(YLSP)
  DEALLOCATE(igrib)
ENDIF

IF (LHOOK) CALL DR_HOOK('SPEC2SPGP',1,ZHOOK_HANDLE)
END SUBROUTINE SPEC2SPGP
