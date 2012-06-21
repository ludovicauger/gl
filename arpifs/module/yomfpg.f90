MODULE YOMFPG

#include "tsmbkind.h"

USE PARFPOS


IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------


!*    Defining the output possibly transformed geometry
!     When not precised variables are DM-global for distributed memory.

!========== FOR ALL KINDS OF OUTPUT (SUB)DOMAINS =========

! NFPMAX : truncation order
! RFPLA : latitudes of the output points (DM-local).
! RFPLO : longitudes of the output points (DM-local).
! NFPRGPG : global number of output points
! NFPRGPL : local  number of output points
! NFPRGPLX: Maximum value of NFPRGPL of all the processors
! LFPOSHOR : .TRUE. for actual horizontal processing
! LFPEZO   : .TRUE. for actual biperiodicisation
! LFPOSBUF : .TRUE. to set up fullpos buffer (else : model-shaped buffer)

!========== FOR GAUSSIAN GRID OR ALADIN SUBDOMAIN AS OUTPUT ONLY =======

! NFPLEV  : number of levels
! FPMUCEN : MU OF THE POLE OF INTEREST
! FPLOCEN : LONGITUDE OF THE POLE OF INTEREST
! FPVALH  : "A" coefficients of vertical system
! FPVBH   : "B" coefficients of vertical system
! FPVP00  : Ref. pressure

! RFPGM   : map factor (DM-local).
! RFPNORX, RFPNORY : rotation matrix (for vector outputs) (DM-local).

!========== FOR GAUSSIAN GRID AS OUTPUT ONLY =============

! NFPHTYP : 0 = regular grid
!         : 1 = number of points proportional to sqrt(1-mu**2)
!         : 2 = number of points read on namelist namfpg
! FPNLGINC: increment to get non-linear grid
! NFPRGRI : nunber of active points on a parallel
! NFPMEN  : max. zonal wave number for a given parallel
! FPSTRET : STRETCHING FACTOR
! NFPTTYP : 1 = POLE OF STRETCHING, POLE OF THE COLLOCATION GRID
!             AT THE NORTHERN POLE OF THE REAL EARTH.
!           2 = POLE OF STRETCHING, POLE OF THE COLLOCATION GRID
!             ANYWHERE ON THE REAL EARTH.
! NFPQUAD : Quadrature ( 1 : Gauss ; 2 : Lobatto)
! RFPMU   : sine of the outpu gaussian latitudes

!========== FOR ALADIN SUBDOMAIN AS OUTPUT ONLY =============

! FPBETA : Angle of rotation
! NMFPMAX: Truncation in y
! LFPMAP : .T./.F. if the domain is defined through its coordinates/wavelengths
! FPLX   : wavelength in x
! FPLY   : wavelength in y
! NFPROTEQ: 0  -- no rotation
!           1  -- the point (FIR,LAR) is rotated to equator, the north
!                      pole is on the new Greenwich meridian
! FPLONR : LAR geographic longitude of ref. point of rotation  !
! FPLATR : FIR geographic latitude of ref. point of rotation   !  IN DEGREES !!!
! FPLON0 : LA0 geographic longitude of ref. for the projection !
! FPLAT0 : FI0 geographic latitude of ref. for the projection  !
! FPRPK  : K projection parameter and definition
! NFPSOTRP: isotropy parameter under projection
! NFPGIV0:  choice of reference point for projection


!========== FOR SUBDOMAINS (ALADIN OR LALON) AS OUTPUT ONLY =============

! RFPDX : GRID SIZE IN Meters ALONG X IF PROJECTION (LELAM)
!         LONGITUDE INCREMENT IN Radians IF SPHERICAL GEOMETRY (LALON)
! RFPDY : GRID SIZE IN Meters ALONG Y IF PROJECTION (LELAM)
!         LATITUDE INCREMENT IN Radians IF SPEHRICAL GEOMETRY (LALON)

!     REAL RFPLA(NFPRGPL)
!     REAL RFPLO(NFPRGPL)
!     REAL RFPMU(NLAT(1))
!     REAL RFPGM(NFPRGPL)
!     REAL RFPNORX(NFPRGPL)
!     REAL RFPNORY(NFPRGPL)
!     REAL RFPDX(NFPDOM)
!     REAL RFPDY(NFPDOM)
!     INTEGER NFPMEN(NLAT(1))

INTEGER_M :: NFPMAX(JPOSDOM)
INTEGER_M :: NFPRGRI(JPOSGL)
REAL_B :: FPVALH(0:JPOSLE)
REAL_B :: FPVBH(0:JPOSLE)

REAL_B,ALLOCATABLE:: RFPLA(:)
REAL_B,ALLOCATABLE:: RFPLO(:)
REAL_B,ALLOCATABLE:: RFPMU(:)
REAL_B,ALLOCATABLE:: RFPGM(:)
REAL_B,ALLOCATABLE:: RFPNORX(:)
REAL_B,ALLOCATABLE:: RFPNORY(:)
REAL_B,ALLOCATABLE:: RFPDX(:)
REAL_B,ALLOCATABLE:: RFPDY(:)
INTEGER_M,ALLOCATABLE:: NFPMEN(:)
INTEGER_M :: NFPLEV
INTEGER_M :: NFPRGPG
INTEGER_M :: NFPRGPL
INTEGER_M :: NFPRGPLX
INTEGER_M :: NFPHTYP
INTEGER_M :: NFPTTYP
INTEGER_M :: NFPQUAD
INTEGER_M :: NMFPMAX
INTEGER_M :: NFPROTEQ
INTEGER_M :: NFPSOTRP
INTEGER_M :: NFPGIV0
REAL_B :: FPMUCEN
REAL_B :: FPLOCEN
REAL_B :: FPSTRET
REAL_B :: FPBETA
REAL_B :: FPVP00
REAL_B :: FPLX
REAL_B :: FPLY
REAL_B :: FPLONR
REAL_B :: FPLATR
REAL_B :: FPLON0
REAL_B :: FPLAT0
REAL_B :: FPRPK
REAL_B :: FPNLGINC
LOGICAL LFPMAP
LOGICAL LFPOSHOR
LOGICAL LFPEZO
LOGICAL LFPOSBUF





!     ------------------------------------------------------------------
END MODULE YOMFPG
