SUBROUTINE GPINITHER(KST,KEND,PDHSF,KSTGLO)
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

USE YOMDIM   , ONLY : NPROMA
USE YOMMDDH  , ONLY : HDSF


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KST
INTEGER_M :: KSTGLO



REAL_B :: PDHSF(NPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JROF


DO JROF=KST,KEND
  PDHSF(JROF)=HDSF(JROF+KSTGLO-1)
ENDDO



END SUBROUTINE GPINITHER


