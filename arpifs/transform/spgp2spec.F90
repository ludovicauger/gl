SUBROUTINE SPGP2SPEC(YDSP,YDGP,YDCV)

!   Purpose.
!   --------
!     Converts spectral fields and grid point fields into spectral
!     fields only (like control variable).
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
TYPE(SPECTRAL_FIELD), INTENT(IN)    :: YDSP
TYPE(GRIDPOINT_FIELD),INTENT(IN)    :: YDGP
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDCV

INTEGER(KIND=JPIM) :: jf
INTEGER(KIND=JPIM), ALLOCATABLE :: igrib(:)
TYPE(SPECTRAL_FIELD) :: YLSP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "grid2spec.intfb.h"
#include "spec_part_copy.intfb.h"
#include "abor1.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPGP2SPEC',0,ZHOOK_HANDLE)
IF (YDCV%NS3D/=YDSP%NS3D+YDGP%NG3D) CALL ABOR1('SPGP2SPEC: Error nb 3D fields')
IF (YDCV%NS2G/=YDSP%NS2G+YDGP%NG2D) CALL ABOR1('SPGP2SPEC: Error nb 2D fields')
IF (YDCV%NSPEC2/=YDSP%NSPEC2) CALL ABOR1('SPGP2SPEC: Error resolution')
IF (YDCV%NFLEVL/=YDSP%NFLEVL) CALL ABOR1('SPGP2SPEC: Error levels')

CALL SPEC_PART_COPY(YDCV,YDSP)

! Transform from grid point
! -------------------------
IF (YDGP%NG3D>0 .OR. YDGP%NG2D>0) THEN
  ALLOCATE(igrib(YDGP%NG3D+YDGP%NG2D))
  DO jf=1,YDGP%NG3D
    igrib(jf)=YDCV%NGRIB3(YDSP%NS3D+jf)
  ENDDO
  DO jf=1,YDGP%NG2D
    igrib(YDGP%NG3D+jf)=YDCV%NGRIB2(YDSP%NS2G+jf)
  ENDDO
  CALL ALLOCATE_SPEC(YLSP,NSMAX,NMSMAX,YDGP%NG3D,YDGP%NG2D,0,igrib)

  CALL GRID2SPEC(YDGP,YLSP)
  CALL SPEC_PART_COPY(YDCV,YLSP)

  CALL DEALLOCATE_SPEC(YLSP)
  DEALLOCATE(igrib)
ENDIF

IF (LHOOK) CALL DR_HOOK('SPGP2SPEC',1,ZHOOK_HANDLE)
END SUBROUTINE SPGP2SPEC
