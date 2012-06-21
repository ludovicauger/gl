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
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE
TYPE(SPECTRAL_FIELD), INTENT(IN)    :: YDCV
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP
TYPE(GRIDPOINT_FIELD),INTENT(INOUT) :: YDGP

INTEGER(KIND=JPIM) :: jf,js,jl
INTEGER(KIND=JPIM), ALLOCATABLE :: igrib(:)
TYPE(SPECTRAL_FIELD) :: YLSP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "spec2grid.intfb.h"
#include "abor1.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPEC2SPGP',0,ZHOOK_HANDLE)
IF (YDCV%NS3D/=YDSP%NS3D+YDGP%NG3D) CALL ABOR1('SPEC2SPGP: Error nb 3D fields')
IF (YDCV%NS2G/=YDSP%NS2G+YDGP%NG2D) CALL ABOR1('SPEC2SPGP: Error nb 2D fields')
IF (YDCV%NSPEC2/=YDSP%NSPEC2) CALL ABOR1('SPEC2SPGP: Error resolution')
IF (YDCV%NFLEVL/=YDSP%NFLEVL) CALL ABOR1('SPEC2SPGP: Error levels')

! 3D spectral fields
! ------------------
DO jf=1,YDSP%NS3D
  DO js=1,YDSP%NSPEC2
    DO jl=1,YDSP%NFLEVL
      YDSP%SP3D(jl,js,jf)=YDCV%SP3D(jl,js,jf)
    ENDDO
  ENDDO
ENDDO

! 2D spectral fields
! ------------------
DO jf=1,YDSP%NS2D
  DO js=1,YDSP%NSPEC2
    YDSP%SP2D(js,jf)=YDCV%SP2D(js,jf)
  ENDDO
ENDDO

! Transform to grid point
! -----------------------
IF (YDGP%NG3D>0 .OR. YDGP%NG2D>0) THEN
  ALLOCATE(igrib(YDGP%NG3D+YDGP%NG2D))
  DO jf=1,YDGP%NG3D
    igrib(jf)=YDCV%NGRIB(YDSP%NS3D+jf)
  ENDDO
  DO jf=1,YDGP%NG2D
    igrib(YDGP%NG3D+jf)=YDCV%NGRIB(YDCV%NS3D+YDSP%NS2G+jf)
  ENDDO

  CALL ALLOCATE_SPEC(YLSP,YDCV%NSMAX,YDCV%NMSMAX, &
                   & YDGP%NG3D,YDGP%NG2D,0,igrib)

! 3D grid-point fields
! --------------------
  DO jf=1,YLSP%NS3D
    DO js=1,YLSP%NSPEC2
      DO jl=1,YLSP%NFLEVL
        YLSP%SP3D(jl,js,jf)=YDCV%SP3D(jl,js,YDSP%NS3D+jf)
      ENDDO
    ENDDO
  ENDDO

! 2D grid-point fields
! --------------------
  DO jf=1,YLSP%NS2D
    DO js=1,YLSP%NSPEC2
      YLSP%SP2D(js,jf)=YDCV%SP2D(js,YDSP%NS2D+jf)
    ENDDO
  ENDDO

! Call transforms
! ---------------
  CALL SPEC2GRID(YLSP,YDGP)

  CALL DEALLOCATE_SPEC(YLSP)
  DEALLOCATE(igrib)
ENDIF

IF (LHOOK) CALL DR_HOOK('SPEC2SPGP',1,ZHOOK_HANDLE)
END SUBROUTINE SPEC2SPGP
