SUBROUTINE GPINITHER(KGL1,KGL2,KST,KEND,PDHSF,KSTGLO)
!****
!     ------------------------------------------------------------------

!     INITIALIZING THE WEIGHT VECTORS.
!     ------------------------------------

!       -------------------------------------------------------
!     GOAL
!     ----

!     INPUT PARAMETERS
!     ----------------

!     ARGUMENTS IMPLICITES
!     --------------------

!     AUTRES ENTREES
!     --------------

!     OUTPUT
!     ------

!     WRITTEN BY
!     ----------

!     MODIFIED
!     --------
!     99-02-15 M. Janiskova: adapted gpiniddh only for the computations
!                            of the weights.

!     ------------------------------------------------------------------
!     PDHSF(NPROMA) : DISTRIBUTION OF HORIZONTAL MEANS WEIGHTS

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGUN    ,NDGUX    ,NDLUN    ,&
            &NDLUX    ,NPROMA
USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
USE YOMSC2   , ONLY : NSTABUF
USE YOMCT0   , ONLY : LMESSP
USE YOMMDDH  , ONLY : HDSF


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KGL1
INTEGER_M :: KGL2
INTEGER_M :: KST
INTEGER_M :: KSTGLO



REAL_B :: PDHSF(NPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBIN, IGL, ILON, IROF, JGL, JLON, JROF


IF (LMESSP) THEN
  DO JROF=KST,KEND
    PDHSF(JROF)=HDSF(JROF+KSTGLO-1)
  ENDDO

ELSE
  IROF=NSTABUF(KGL1)-1
  DO JGL=KGL1,KGL2
    DO JLON=0,NLOEN(JGL)+2

!           Compute IBIN: 1 if inside significant part
!           of gaussian grid, 0 if ARPEGE pole points
!           or ALADIN extension areas.

!           Longitude part of IBIN.

      IBIN=MAX(0,SIGN(1,JGL-NDGUN))
      IBIN=MIN(IBIN,MAX(0,SIGN(1,NDGUX-JGL)))
      IBIN=MIN(IBIN,MAX(0,SIGN(1,JGL-1)))
      IBIN=MIN(IBIN,MAX(0,SIGN(1,NDGL-JGL)))

!           Latitude part of IBIN.

      IBIN=MIN(IBIN,MAX(0,SIGN(1,JLON-NDLUN)))
      IBIN=MIN(IBIN,MAX(0,SIGN(1,NLOEN(JGL)-JLON)))
      IBIN=MIN(IBIN,MAX(0,SIGN(1,NDLUX-JLON)))

!           Initialize location & weight vectors.

      ILON=MAX(1,MIN(NLOEN(JGL),JLON))
      IGL=MAX(1,MIN(NDGL,JGL))
      IROF=IROF+1
      PDHSF(IROF)=REAL(IBIN,JPRB)*HDSF(ILON+NSTAGP(IGL))
    ENDDO
  ENDDO
ENDIF


END SUBROUTINE GPINITHER


