SUBROUTINE SAVMODERR

!   Purpose.
!   --------
!     Save model error control variable in GRIB format.

!   Author.
!   -------
!     Y. Tremolet

!   Modifications.
!   --------------
!     Original   22-Aug-2005
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPRB, JPIM
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMCT0  , ONLY: NSTART, NSTOP
USE YOMCT3  , ONLY: NSTEP
USE YOMLUN  , ONLY: NULOUT
USE YOMVAR  , ONLY: NUPTRA
USE MODEL_ERROR, ONLY: NDIM_MODERR, NCOMP_MODERR, NSTEP_MODERR, &
                     & NVE3D, NVE2D, NGRBMERRGP, GPMODERR, GPFGMODERR
USE GRIDPOINT_FIELDS

IMPLICIT NONE

CHARACTER(LEN=14) :: clfile
TYPE(gridpoint_field) :: YLGRID
INTEGER(KIND=JPIM) :: jj, js, isave, istperr, icomp
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "wrmoderr.intfb.h"
#include "abor1.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SAVMODERR',0,ZHOOK_HANDLE)

! Need correct NSTEP for GRIB header
isave=NSTEP

! Allocate work space
CALL ALLOCATE_GRID(YLGRID,NVE3D,NVE2D,NGRBMERRGP)

! Book-keeping for model error components
istperr=(NSTOP-NSTART)/NSTEP_MODERR
NSTEP=NSTART
icomp=0

! Save model error
DO js=1,NSTEP_MODERR
  DO jj=1,NCOMP_MODERR
    icomp=icomp+1

    YLGRID=GPFGMODERR(icomp)
    CALL SELF_ADD(YLGRID,GPMODERR(icomp))

    clfile(1:14)='spmoderrinXXYY'
    WRITE(clfile(11:12),'(I2.2)')NUPTRA
    WRITE(clfile(13:14),'(I2.2)')icomp
    WRITE(NULOUT,*)'SAVMODERR: Saving model error in',clfile
    CALL WRMODERR(clfile,YLGRID,jj)
  ENDDO
  NSTEP=NSTEP+istperr
ENDDO
IF (NSTEP/=NSTOP) CALL ABOR1('SAVMODERR: Error steps')
IF (icomp/=NDIM_MODERR) CALL ABOR1('SAVMODERR: Error components')

! Done
CALL DEALLOCATE_GRID(YLGRID)

NSTEP=isave

IF (LHOOK) CALL DR_HOOK('SAVMODERR',1,ZHOOK_HANDLE)
END SUBROUTINE SAVMODERR
