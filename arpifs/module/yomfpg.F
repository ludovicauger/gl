      MODULE YOMFPG

      USE PARFPOS

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------


!*    Defining the output possibly transformed geometry
!     When not precised variables are DM-global for distributed memory.

!========== FOR ALL KINDS OF OUTPUT (SUB)DOMAINS =========

! NFPMAX : truncation order
! RFPLA : latitudes of the output points (DM-local).
! RFPLA1: latitude of the first output point in a DM-global sense (DM-global).
! RFPLANLAT1: latitude of the output point number NLAT(1) in a DM-global sense 
!             (DM-global).
! RFPLO : longitudes of the output points (DM-local).
! NFPRGPG : effective number of output points (DM-global).
! NFPRGPL : DM-local effective number of output points for one processor
!           (DM-local).
! NFPRGPLX: Maximum of the NFPRGPL of all the processors (DM-global).
! LFPOSHOR : .TRUE. for actual horizontal processing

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
! LFPOLE  : .TRUE. if points at the poles are required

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

      INTEGER NFPMAX(JPOSDOM) 
      INTEGER NFPRGRI(JPOSGL) 
      REAL FPVALH(0:JPOSLE) 
      REAL FPVBH(0:JPOSLE) 

      REAL,ALLOCATABLE:: RFPLA(:) 
      REAL,ALLOCATABLE:: RFPLO(:) 
      REAL,ALLOCATABLE:: RFPMU(:) 
      REAL,ALLOCATABLE:: RFPGM(:) 
      REAL,ALLOCATABLE:: RFPNORX(:) 
      REAL,ALLOCATABLE:: RFPNORY(:) 
      REAL,ALLOCATABLE:: RFPDX(:) 
      REAL,ALLOCATABLE:: RFPDY(:) 
      INTEGER,ALLOCATABLE:: NFPMEN(:) 
      INTEGER NFPLEV 
      INTEGER NFPRGPG 
      INTEGER NFPRGPL 
      INTEGER NFPRGPLX 
      INTEGER NFPHTYP 
      INTEGER NFPTTYP 
      INTEGER NFPQUAD 
      INTEGER NMFPMAX 
      INTEGER NFPROTEQ 
      INTEGER NFPSOTRP 
      INTEGER NFPGIV0 
      REAL FPMUCEN 
      REAL FPLOCEN 
      REAL FPSTRET 
      REAL FPBETA 
      REAL FPVP00 
      REAL FPLX 
      REAL FPLY 
      REAL FPLONR 
      REAL FPLATR 
      REAL FPLON0 
      REAL FPLAT0 
      REAL FPRPK 
      REAL FPNLGINC 
      REAL RFPLA1 
      REAL RFPLANLAT1 
      LOGICAL LFPOLE 
      LOGICAL LFPMAP 
      LOGICAL LFPOSHOR 





!     ------------------------------------------------------------------
      END MODULE YOMFPG
