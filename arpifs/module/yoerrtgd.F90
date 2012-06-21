MODULE YOERRTGD

#include "tsmbkind.h"

USE PARRRTM


IMPLICIT NONE

SAVE

!    -------------------------------------------------------------------

!    -------------------------------------------------------------------

REAL_B :: ABSS1 (JPGPT*JPLAY)
REAL_B :: ATR1  (JPGPT,JPLAY)
REAL_B :: OD    (JPGPT,JPLAY)
REAL_B :: TAU   (JPGPT,JPLAY)
REAL_B :: TAUSF1(JPGPT*JPLAY)
REAL_B :: TF1   (JPGPT,JPLAY)

EQUIVALENCE (ABSS1(1),ATR1(1,1)), (TAUSF1(1),TF1(1,1))

!     -----------------------------------------------------------------
!        * E.C.M.W.F. PHYSICS PACKAGE ** RRTM LW RADIATION **

!     J.-J. MORCRETTE       E.C.M.W.F.      98/07/14

!  NAME     TYPE     PURPOSE
!  ----  :  ----   : ---------------------------------------------------
! ATR1   :  REAL    
! OD     :  REAL
! TAU    :  REAL
! TF1    :  REAL     
!    -------------------------------------------------------------------
END MODULE YOERRTGD


