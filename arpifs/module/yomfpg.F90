MODULE YOMFPG

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARFPOS

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Defining the output possibly transformed geometry
!     When not precised variables are DM-global for distributed memory.

!========== FOR ALL KINDS OF OUTPUT (SUB)DOMAINS =========

! NFPMAX  : (global) truncation order
! NFPLEV  : (global) number of levels
! FPVALH  : (global) "A" coefficients of vertical system
! FPVBH   : (global) "B" coefficients of vertical system
! RFPLA   : (local)  latitudes of the output points
! RFPLO   : (local)  longitudes of the output points
! RFPGM   : (local)  map factor (DM-local).
! RFPNORX : (local)  meridional/along X component of compass matrix
! RFPNORY : (local)  longitudinal/along Y component of compass matrix
! NFPNUMD : (local)  subdomain index of the output points
! NFPRGPG : (global) total number of output points where to interpolate
! NFPRGPL : (local)  total number of output points where to interpolate
! NFPRGPLX: (global) maximum value of NFPRGPL among all processors
! LFPOSHOR: (global) .TRUE. for actual horizontal processing
! LFPEZO  : (global) .TRUE. for actual biperiodicisation
! LFPOSBUF: (global) .TRUE. to set up fullpos buffer (else : model-shaped buffer)

!========== FOR GAUSSIAN GRID AS OUTPUT ONLY =============

! FPMUCEN : MU OF THE POLE OF INTEREST
! FPLOCEN : LONGITUDE OF THE POLE OF INTEREST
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
! RFPDX : GRID SIZE IN Meters ALONG X IF PROJECTION (LELAM)
!         LONGITUDE INCREMENT IN Radians IF SPHERICAL GEOMETRY (LALON)
! RFPDY : GRID SIZE IN Meters ALONG Y IF PROJECTION (LELAM)
!         LATITUDE INCREMENT IN Radians IF SPEHRICAL GEOMETRY (LALON)

INTEGER(KIND=JPIM) :: NFPMAX(JPOSDOM)
INTEGER(KIND=JPIM) :: NFPRGRI(JPOSGL)
REAL(KIND=JPRB) :: FPVALH(0:JPOSLE)
REAL(KIND=JPRB) :: FPVBH(0:JPOSLE)

REAL(KIND=JPRB),ALLOCATABLE:: RFPLA(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFPLO(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFPMU(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFPGM(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFPNORX(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFPNORY(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFPDX(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFPDY(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NFPMEN(:)
INTEGER(KIND=JPIM) :: NFPLEV
INTEGER(KIND=JPIM) :: NFPRGPG
INTEGER(KIND=JPIM) :: NFPRGPL
INTEGER(KIND=JPIM) :: NFPRGPLX
INTEGER(KIND=JPIM) :: NFPHTYP
INTEGER(KIND=JPIM) :: NFPTTYP
INTEGER(KIND=JPIM) :: NMFPMAX
INTEGER(KIND=JPIM) :: NFPROTEQ
REAL(KIND=JPRB) :: FPMUCEN
REAL(KIND=JPRB) :: FPLOCEN
REAL(KIND=JPRB) :: FPSTRET
REAL(KIND=JPRB) :: FPBETA
REAL(KIND=JPRB) :: FPLX
REAL(KIND=JPRB) :: FPLY
REAL(KIND=JPRB) :: FPLONR
REAL(KIND=JPRB) :: FPLATR
REAL(KIND=JPRB) :: FPLON0
REAL(KIND=JPRB) :: FPLAT0
REAL(KIND=JPRB) :: FPRPK
REAL(KIND=JPRB) :: FPNLGINC
LOGICAL :: LFPMAP
LOGICAL :: LFPOSHOR
LOGICAL :: LFPEZO
LOGICAL :: LFPOSBUF
INTEGER(KIND=JPIM),ALLOCATABLE:: NFPNUMD(:)

!     ------------------------------------------------------------------
END MODULE YOMFPG
