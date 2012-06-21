MODULE YOERRTOUT

#include "tsmbkind.h"

USE PARRRTM


IMPLICIT NONE

SAVE

!    -------------------------------------------------------------------

!    -------------------------------------------------------------------

REAL_B :: CLFNET  (0:JPLAY)
REAL_B :: CLHTR   (0:JPLAY)
REAL_B :: FNET    (0:JPLAY)
REAL_B :: HTR     (0:JPLAY)
REAL_B :: TOTDFLUC(0:JPLAY)
REAL_B :: TOTDFLUX(0:JPLAY)
REAL_B :: TOTUFLUC(0:JPLAY)
REAL_B :: TOTUFLUX(0:JPLAY)

!     -----------------------------------------------------------------
!        * E.C.M.W.F. PHYSICS PACKAGE ** RRTM LW RADIATION **

!     J.-J. MORCRETTE       E.C.M.W.F.      98/07/14

!  NAME     TYPE     PURPOSE
!  ----  :  ----   : ---------------------------------------------------
! CLFNET :  REAL   : 
! CLHTR  :  REAL   :
! FNET   :  REAL   : 
! HTR    :  REAL   :
! TOTDFLUC: REAL   : 
! TOTDFLUX: REAL   : 
! TOTUFLUC: REAL   : 
! TOTUFLUX: REAL   : 
!    -------------------------------------------------------------------
END MODULE YOERRTOUT
