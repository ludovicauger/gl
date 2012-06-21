MODULE YOERRTSP

#include "tsmbkind.h"

USE PARRRTM


IMPLICIT NONE

SAVE

!    -------------------------------------------------------------------

!    -------------------------------------------------------------------

INTEGER_M :: NMOL
REAL_B :: COLDRY(JPLAY)
REAL_B :: WKL(JPINPX,JPLAY)
REAL_B :: WBROAD(JPLAY)

!     -----------------------------------------------------------------
!        * E.C.M.W.F. PHYSICS PACKAGE ** RRTM LW RADIATION **

!     J.-J. MORCRETTE       E.C.M.W.F.      98/07/14

!  NAME     TYPE     PURPOSE
!  ----  :  ----   : ---------------------------------------------------
! COLDRY :  REAL   : 
! WKL    :  REAL   :
! WBROAD :  REAL   : 
!    -------------------------------------------------------------------
END MODULE YOERRTSP
