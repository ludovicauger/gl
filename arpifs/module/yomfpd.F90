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
! RLATC : domain centre  (DM-global)   !
! RLONC : domain centre  (DM-global)   !
! RDELX : resolution in x(DM-global)   !
! RDELY : resolution in y(DM-global)   !
! RLATN : northern limit (DM-global)   !
! RLATS : southern limit (DM-global)   !  IN DEGREES !!!!!
! RLONW : western limit  (DM-global)   !
! RLONE : eastern limit  (DM-global)   !
! NFPSIZEG : number of points in each complete core of subdomain (global variable).
! NFPSIZEL : number of points in each complete extension zone of subdomain (global variable).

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
INTEGER_M :: NFPZONL
INTEGER_M :: NFPZONG

REAL_B :: RLATC(JPOSDOM)
REAL_B :: RLONC(JPOSDOM)
REAL_B :: RDELX(JPOSDOM)
REAL_B :: RDELY(JPOSDOM)
!     ------------------------------------------------------------------
END MODULE YOMFPD
