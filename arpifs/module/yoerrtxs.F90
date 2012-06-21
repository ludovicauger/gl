MODULE YOERRTXS

#include "tsmbkind.h"

USE PARRRTM


IMPLICIT NONE

SAVE

!    -------------------------------------------------------------------

!    -------------------------------------------------------------------
INTEGER_M ::  NXMOL
INTEGER_M ::  IXINDX(JPINPX)
REAL_B ::     WX(JPXSEC,JPLAY)

!     -----------------------------------------------------------------
!        * E.C.M.W.F. PHYSICS PACKAGE ** RRTM LW RADIATION **

!     J.-J. MORCRETTE       E.C.M.W.F.      98/07/14

!  NAME     TYPE     PURPOSE
!  ----  :  ----   : ---------------------------------------------------
! IXINDX : INTEGER : Indices of trace gases accounted for
! NXMOL  : INTEGER : Total number of trace gases accounted for
! WX     :  REAL   : Amount of trace gases
!    -------------------------------------------------------------------
END MODULE YOERRTXS
