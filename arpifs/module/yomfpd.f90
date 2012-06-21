MODULE YOMFPD

#include "tsmbkind.h"

USE PARFPOS


IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Horizontal dimensions and accuracy of the horizontal (sub)domain(s)

!========== FOR ALL KINDS OF OUTPUT (SUB)DOMAINS =========

! NLAT : number of latitudes, poles are not included if Gaussian grid
!        (DM-global).
! NLON : number of longitudes (DM-global).
! RLATN : northern limit (DM-global)   !
! RLATS : southern limit (DM-global)   !  IN DEGREES !!!!!
! RLONW : western limit  (DM-global)   !
! RLONE : eastern limit  (DM-global)   !
! NFPSIZEG : number of points in each subdomain (DM-global).
! NFPSIZEL : DM-local version for NFPSIZEG (DM-local).
! NFPGP : maximum number of output points (DM-global).
! NFPD1 : first dimension of the array to be written on output file (DM-global)

!========== FOR ALADIN SUBDOMAIN AS OUTPUT ONLY =============

! NFPLUN: actual first row of longitude (DM-global).
! NFPLUX: actual last row of longitude (DM-global).
! NFPGUN: actual first row of latitude (DM-global).
! NFPGUX: actual last row of latitude (DM-global).
! NFPZONL: Half the size of area I in x (DM-global).
! NFPZONG: Half the size of area I in y (DM-global).


INTEGER_M :: NLAT(JPOSDOM)
INTEGER_M :: NLON(JPOSDOM)
REAL_B :: RLATN(JPOSDOM)
REAL_B :: RLATS(JPOSDOM)
REAL_B :: RLONW(JPOSDOM)
REAL_B :: RLONE(JPOSDOM)
INTEGER_M :: NFPSIZEG(JPOSDOM)
INTEGER_M :: NFPSIZEL(JPOSDOM)

INTEGER_M :: NFPLUN
INTEGER_M :: NFPLUX
INTEGER_M :: NFPGUN
INTEGER_M :: NFPGUX
INTEGER_M :: NFPGP
INTEGER_M :: NFPZONL
INTEGER_M :: NFPZONG
INTEGER_M :: NFPD1
!     ------------------------------------------------------------------
END MODULE YOMFPD
