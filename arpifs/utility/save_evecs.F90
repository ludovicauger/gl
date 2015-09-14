SUBROUTINE SAVE_EVECS(YDGEOMETRY)

!     Purpose.
!     --------
!        Save eigenvectors.

!     Author.
!     -------
!        Y.Tremolet

!     Modifications.
!     --------------
!        Original : 03-Nov-2004
!        M.Fisher : 15-Feb-2013 CVA_STRUCT
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMLUN  , ONLY: NULOUT
USE YOMCT0  , ONLY: CNMEXP
USE YOMCVA  , ONLY: CVA_STRUCT
USE YOMVAR  , ONLY: LEVECCNTL, NUPTRA
USE YOMVCGL , ONLY: NVCGLEV, YVCGLEV, NVCGLPC, YVCGLPC, NSAVEPC, NSAVEEV

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
INTEGER(KIND=JPIM) :: JJ,IVECS
CHARACTER(LEN=12) :: CLFILE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "write_ctlvec_grib.intfb.h"
#include "abor1.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SAVE_EVECS',0,ZHOOK_HANDLE)

IF (.NOT.LEVECCNTL) CALL ABOR1('SAVE_EVECS: Cannot save EV in model space')

! Control vector
! --------------
WRITE(NULOUT,*)"SAVE_EVECS: Saving control vector."
CLFILE="CV"//CNMEXP(1:4)//"XXX000"
WRITE(CLFILE( 7: 9),'(I3.3)') NUPTRA
CALL WRITE_CTLVEC_GRIB(YDGEOMETRY,CLFILE,CVA_STRUCT%YVAZX)

! Preconditioning vectors
! -----------------------
IVECS=MIN(NVCGLPC,NSAVEPC)
WRITE(NULOUT,*)"SAVE_EVECS: Saving",IVECS,"preconditioning vectors",&
             & " out of",NVCGLPC,"."
DO JJ=1,IVECS
  CLFILE="PC"//CNMEXP(1:4)//"XXXXXX"
  WRITE(CLFILE( 7: 9),'(I3.3)') NUPTRA
  WRITE(CLFILE(10:12),'(I3.3)') JJ
  CALL WRITE_CTLVEC_GRIB(YDGEOMETRY,CLFILE,YVCGLPC(JJ))
ENDDO

! Eigenvectors
! ------------
IVECS=MIN(NVCGLEV,NSAVEEV)
WRITE(NULOUT,*)"SAVE_EVECS: Saving",IVECS,"eigenvectors",&
             & " out of",NVCGLEV,"."
DO JJ=1,IVECS
  CLFILE="EV"//CNMEXP(1:4)//"XXXXXX"
  WRITE(CLFILE( 7: 9),'(I3.3)') NUPTRA
  WRITE(CLFILE(10:12),'(I3.3)') JJ
  CALL WRITE_CTLVEC_GRIB(YDGEOMETRY,CLFILE,YVCGLEV(JJ))
ENDDO

IF (LHOOK) CALL DR_HOOK('SAVE_EVECS',1,ZHOOK_HANDLE)
END SUBROUTINE SAVE_EVECS
