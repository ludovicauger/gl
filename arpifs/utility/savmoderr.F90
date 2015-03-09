SUBROUTINE SAVMODERR

!   Purpose.
!   --------
!     Save model error control variable in GRIB format.

!   Author.
!   -------
!     Y. Tremolet
!     Original   22-Aug-2005

!   Modifications.
!   --------------
!      K. Yessad (July 2014): Move some variables.
! ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMRIP   , ONLY : YRRIP
USE YOMCT3   , ONLY : NSTEP
USE YOMLUN   , ONLY : NULOUT
USE YOMVAR   , ONLY : NUPTRA
USE YOMMODERR, ONLY : NDIM_MODERR, NCOMP_MODERR, NSTEP_MODERR, NSERR, &
 & NVE3GP, NVE2GP, NGRBMERRGP, GPMODERR, GPFGMODERR, NVE3SP, NVE2SP, &
 & NGRBMERRSP, SPMODERR, SPFGMODERR, LFGMODERR
USE GRIDPOINT_FIELDS_MIX, ONLY : ASSIGNMENT(=), GRIDPOINT_FIELD, &
 & SELF_ADD, DEALLOCATE_GRID, ALLOCATE_GRID
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD, &
 & SELF_ADD, DEALLOCATE_SPEC, ALLOCATE_SPEC

! ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=14) :: clfile
TYPE(gridpoint_field) :: YLGRID
TYPE(spectral_field)  :: YLSPEC
INTEGER(KIND=JPIM) :: jj, js, isave, istperr, icomp
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ------------------------------------------------------------------

#include "wrmoderr.intfb.h"
#include "abor1.intfb.h"

! ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SAVMODERR',0,ZHOOK_HANDLE)
ASSOCIATE(NSTART=>YRRIP%NSTART, NSTOP=>YRRIP%NSTOP)
! ------------------------------------------------------------------

! Need correct NSTEP for GRIB header
isave=NSTEP

! Allocate work space
CALL ALLOCATE_GRID(YLGRID,NVE3GP,NVE2GP,NGRBMERRGP)
CALL ALLOCATE_SPEC(YLSPEC,NSERR,0,NVE3SP,NVE2SP,NGRBMERRSP)

! Book-keeping for model error components
istperr=(NSTOP-NSTART)/NSTEP_MODERR
NSTEP=NSTART
icomp=0

! Save model error
DO js=1,NSTEP_MODERR
  DO jj=1,NCOMP_MODERR
    icomp=icomp+1

    YLGRID=GPMODERR(icomp)
    YLSPEC=SPMODERR(icomp)

    IF (LFGMODERR) THEN
      CALL SELF_ADD(YLGRID,GPFGMODERR(icomp))
      CALL SELF_ADD(YLSPEC,SPFGMODERR(icomp))
    ENDIF
    clfile(1:14)='spmoderrinXXYY'
    WRITE(clfile(11:12),'(I2.2)')NUPTRA
    WRITE(clfile(13:14),'(I2.2)')icomp
    WRITE(NULOUT,*)'SAVMODERR: Saving model error in',clfile
    CALL WRMODERR(clfile,YLSPEC,YLGRID,jj)
  ENDDO
  NSTEP=NSTEP+istperr
ENDDO
IF (NSTEP/=NSTOP) CALL ABOR1('SAVMODERR: Error steps')
IF (icomp/=NDIM_MODERR) CALL ABOR1('SAVMODERR: Error components')
! Done
CALL DEALLOCATE_GRID(YLGRID)
CALL DEALLOCATE_SPEC(YLSPEC)

NSTEP=isave

! ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SAVMODERR',1,ZHOOK_HANDLE)
END SUBROUTINE SAVMODERR
