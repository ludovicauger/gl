MODULE YOERRTCLD

#include "tsmbkind.h"

USE PARRRTM


IMPLICIT NONE

SAVE

!    -------------------------------------------------------------------

!    -------------------------------------------------------------------

INTEGER_M :: ICLDLYR(JPLAY)
REAL_B :: CLDFRAC(JPLAY)
REAL_B :: TAUCLD(JPLAY,JPBAND)

!     -----------------------------------------------------------------
!        * E.C.M.W.F. PHYSICS PACKAGE ** RRTM LW RADIATION **

!     J.-J. MORCRETTE       E.C.M.W.F.      98/07/14

!  NAME     TYPE     PURPOSE
!  ----  :  ----   : ---------------------------------------------------
! ICLDLYR:  INTEGER: Cloud indicator
! CLDFRAC:  REAL   : Cloud fraction
! TAUCLD :  RAEL   : Spectral optical thickness
!    -------------------------------------------------------------------
END MODULE YOERRTCLD


