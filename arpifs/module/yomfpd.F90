MODULE YOMFPD

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARFPOS  ,ONLY : JPOSDOM

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Horizontal dimensions and accuracy of the horizontal (sub)domain(s)
!     All these variables are DM-global.

!========== FOR ALL KINDS OF OUTPUT (SUB)DOMAINS =========

! NLAT : number of latitudes, poles are not included if Gaussian grid.
! NLON : number of longitudes.
! RLATC : domain centre  !
! RLONC : domain centre  !
! RLATN : northern limit !
! RLATS : southern limit !  IN DEGREES !!!!!
! RLONW : western limit  !
! RLONE : eastern limit  !

! RDELX and RDELY: resolution in x and y:
!  given in metres if the arrival domain is LELAM
!  given in degrees otherwise

! RFPMS: resolution of the output grid, always given in metres
!  (squared average between zonal and meridian resolutions).

! NFPSIZEG : number of points in each complete subdomain.

!========== FOR ALADIN SUBDOMAIN AS OUTPUT ONLY =============

! NFPLUX: actual last row of longitude.
! NFPGUX: actual last row of latitude.

! NFPNOEXTZL : alternative extension zone (E') zonal dimension
! NFPNOEXTZG : alternative extension zone (E') meridional dimension
! NFPBZONL : half-width of relaxation zone (I) zonal dimension
! NFPBZONG : half-width of relaxation zone (I) meridional dimension

!========== DEFINITION OF BOYD DOMAIN =============

!     NFPBWX     : width of Boyd extension zone in x direction
!     NFPBLX     : first point of Boyd domain in x dir.
!     NFPBUX     : last point of Boyd domain in x dir.
!     NFPBEX     : width of technical extension zone in x dir.
!     NFPBWY     : width of Boyd extension zone in y direction
!     NFPBLY     : first point of Boyd domain in y dir.
!     NFPBUY     : last point of Boyd domain in y dir.
!     NFPBEY     : width of technical extension zone in y dir.
!     RFPBSCAL   : scalar parameter for Boyd periodization ("L" in Boyd's paper)

!========== FOR FRANGP0025 without missing data =====

! NFPRLX : number of rows of I for interpolation and post-processing in x dir,
! first point
! NFPRLY : number of rows of I for interpolation and post-processing in y dir
! NFPRUX : number of rows of I for interpolation and post-processing in x dir,
! last point
! NFPRUY : number of rows of I for interpolation and post-processing in y dir


INTEGER(KIND=JPIM) :: NLAT(JPOSDOM)
INTEGER(KIND=JPIM) :: NLON(JPOSDOM)
REAL(KIND=JPRB) :: RLATN(JPOSDOM)
REAL(KIND=JPRB) :: RLATS(JPOSDOM)
REAL(KIND=JPRB) :: RLONW(JPOSDOM)
REAL(KIND=JPRB) :: RLONE(JPOSDOM)
INTEGER(KIND=JPIM) :: NFPSIZEG(JPOSDOM)

INTEGER(KIND=JPIM) :: NFPLUX
INTEGER(KIND=JPIM) :: NFPGUX

REAL(KIND=JPRB) :: RLATC(JPOSDOM)
REAL(KIND=JPRB) :: RLONC(JPOSDOM)
REAL(KIND=JPRB) :: RDELX(JPOSDOM)
REAL(KIND=JPRB) :: RDELY(JPOSDOM)
REAL(KIND=JPRB) :: RFPMS(JPOSDOM)

INTEGER(KIND=JPIM) :: NFPBWX
INTEGER(KIND=JPIM) :: NFPBWY
INTEGER(KIND=JPIM) :: NFPBLX
INTEGER(KIND=JPIM) :: NFPBEX
INTEGER(KIND=JPIM) :: NFPBLY
INTEGER(KIND=JPIM) :: NFPBUX
INTEGER(KIND=JPIM) :: NFPBUY
INTEGER(KIND=JPIM) :: NFPBEY
REAL(KIND=JPRB) :: RFPBSCAL


INTEGER(KIND=JPIM) :: NFPNOEXTZL
INTEGER(KIND=JPIM) :: NFPNOEXTZG

INTEGER(KIND=JPIM) :: NFPBZONL
INTEGER(KIND=JPIM) :: NFPBZONG

INTEGER(KIND=JPIM) :: NFPRLX
INTEGER(KIND=JPIM) :: NFPRUX
INTEGER(KIND=JPIM) :: NFPRLY
INTEGER(KIND=JPIM) :: NFPRUY

!     ------------------------------------------------------------------
END MODULE YOMFPD


