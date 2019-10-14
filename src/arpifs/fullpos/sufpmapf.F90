SUBROUTINE SUFPMAPF(KFPDOM,YDFPUSERGEO,KFPRGPG_DEP,PGM)

!**** *SUFPMAPF*  - Setup map factor for LAM geometries - Fullpos

!     Purpose. Interface to call the subroutine in charge of computing the map
!     factor in LAM models
!     Spectral outputs need smoothed map factor if plane geometry
!     --------

!**    INTERFACE : CALL SUFPMAPF
!      ---------

!      EXTERNALS :
!      ----------

!      EXPLICIT ARGUMENTS :
!      ------------------
!                  NONE.

!      REFERENCES :
!      ----------

!      AUTHOR :
!      ------
!       T. DALKILIC(TSMS)         27.08.2012

! Modifications
! -------------
!       R. El Khatib 25-Apr-2012 Bugfix for Mercator projection
!      R. El Khatib 27-Sep-2013 Boyd periodization in Fullpos-2
!       T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
! End Modifications
!      ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE TYPE_FPUSERGEO, ONLY : TFPUSERGEO
USE YOMMP0    ,ONLY : NPROC, MYPROC
USE MPL_MODULE, ONLY : MPL_BROADCAST
!      ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),  INTENT(IN) :: KFPDOM
TYPE (TFPUSERGEO),   INTENT(IN) :: YDFPUSERGEO(KFPDOM)
INTEGER(KIND=JPIM),  INTENT(IN) :: KFPRGPG_DEP
REAL(KIND=JPRB),     INTENT(INOUT) :: PGM(KFPRGPG_DEP)

REAL(KIND=JPRB), ALLOCATABLE :: ZGMG(:,:), ZGM(:,:,:)
INTEGER(KIND=JPIM) :: JDOM, IFDISTG, IFGATHG, ITO(1), IFROM(1), IPTR, IROOT

REAL(KIND=JPRB)                :: ZHOOK_HANDLE
!      ------------------------------------------------------------------

#include "suemapf.intfb.h"

#include "edist_grid.h"
#include "egath_grid.h"

!      ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPMAPF',0,ZHOOK_HANDLE)
ASSOCIATE(NFPSIZEG=>YDFPUSERGEO%NFPSIZEG, LFPMAPF=>YDFPUSERGEO%LFPMAPF, &
 & NFPRESOL=>YDFPUSERGEO%NFPRESOL,NGPTOT=>YDFPUSERGEO%NGPTOT)


IPTR=1
DO JDOM=1,KFPDOM
  IF (LFPMAPF(JDOM)) THEN
    IF (NPROC == 1) THEN
      CALL SUEMAPF(PGM(IPTR:IPTR+NFPSIZEG(JDOM)-1),NFPRESOL(JDOM))
    ELSE
      IFDISTG=1
      IFGATHG=IFDISTG
      IROOT=1
      IFROM(:)=IROOT
      ITO(:)=IROOT
      ALLOCATE(ZGM(NGPTOT(JDOM),IFDISTG,1))
      ALLOCATE(ZGMG(NFPSIZEG(JDOM),1))
      IF (MYPROC == IROOT) THEN
        ZGMG(:,1)=PGM(IPTR:IPTR+NFPSIZEG(JDOM)-1)
        CALL EDIST_GRID(ZGMG,NGPTOT(JDOM),IFDISTG,IFROM,NFPRESOL(JDOM),ZGM)
      ELSE
        CALL EDIST_GRID(ZGMG,NGPTOT(JDOM),IFDISTG,IFROM,NFPRESOL(JDOM),ZGM)
      ENDIF
      CALL SUEMAPF(ZGM(:,1,1),NFPRESOL(JDOM))
      IF (MYPROC == IROOT) THEN
        CALL EGATH_GRID(ZGMG,NGPTOT(JDOM),IFGATHG,ITO,NFPRESOL(JDOM),ZGM)
        PGM(IPTR:IPTR+NFPSIZEG(JDOM)-1)=ZGMG(:,1)
      ELSE
        CALL EGATH_GRID(ZGMG,NGPTOT(JDOM),IFGATHG,ITO,NFPRESOL(JDOM),ZGM)
      ENDIF
      DEALLOCATE(ZGMG)
      DEALLOCATE(ZGM)
    ENDIF
  ENDIF
  IPTR=IPTR+NFPSIZEG(JDOM)
ENDDO

IF (NPROC > 1) THEN
  CALL MPL_BROADCAST(PGM,KTAG=0,KROOT=IROOT,CDSTRING='SUFPMAPF:')
ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUFPMAPF',1,ZHOOK_HANDLE)

END SUBROUTINE SUFPMAPF
