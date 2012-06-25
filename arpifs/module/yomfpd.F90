MODULE YOMFPD

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARFPOS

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

! NFPSIZEG : number of points in each complete core of subdomain.
! NFPSIZEL : number of points in each complete extension zone of subdomain.

!========== FOR ALADIN SUBDOMAIN AS OUTPUT ONLY =============

! NFPLUX: actual last row of longitude.
! NFPGUX: actual last row of latitude.

! LWRITECOMPACT : activate compact writing of coupling file
! NCPLSIZE : size of compacting zone around the domain for coupling file compression
! NBITEXP  : number of bit for exponent coding for coupling file compression (must be <8)
! NBITMANT : number of bit for mantissa coding for coupling file compression (must be <23)
! NFPNOEXTZL : alternative extension zone (E') zonal dimension
! NFPNOEXTZG : alternative extension zone (E') meridional dimension

!========== DEFINITION OF BOYD DOMAIN =============

!     NFPBWX     : width of Boyd extension zone in x direction
!     NFPBLX     : first point of Boyd domain in x dir.
!     NFPBUX     : last point of Boyd domain in x dir.
!     NFPBEX     : width of technical extension zone in x dir.
!     NFPBMSMAX  : spectral truncation for Boyd in x direction
!     NFPBWY     : width of Boyd extension zone in y direction
!     NFPBLY     : first point of Boyd domain in y dir.
!     NFPBUY     : last point of Boyd domain in y dir.
!     NFPBEY     : width of technical extension zone in y dir.
!     NFPBSMAX   : spectral truncation for Boyd in y direction
!     RFPBSCAL   : scalar parameter for Boyd periodization ("L" in Boyd's paper)


INTEGER(KIND=JPIM) :: NLAT(JPOSDOM)
INTEGER(KIND=JPIM) :: NLON(JPOSDOM)
REAL(KIND=JPRB) :: RLATN(JPOSDOM)
REAL(KIND=JPRB) :: RLATS(JPOSDOM)
REAL(KIND=JPRB) :: RLONW(JPOSDOM)
REAL(KIND=JPRB) :: RLONE(JPOSDOM)
INTEGER(KIND=JPIM) :: NFPSIZEG(JPOSDOM)
INTEGER(KIND=JPIM) :: NFPSIZEL(JPOSDOM)

INTEGER(KIND=JPIM) :: NFPLUX
INTEGER(KIND=JPIM) :: NFPGUX

REAL(KIND=JPRB) :: RLATC(JPOSDOM)
REAL(KIND=JPRB) :: RLONC(JPOSDOM)
REAL(KIND=JPRB) :: RDELX(JPOSDOM)
REAL(KIND=JPRB) :: RDELY(JPOSDOM)
REAL(KIND=JPRB) :: RFPMS(JPOSDOM)

LOGICAL         :: LWRITECOMPACT
INTEGER(KIND=JPIM) :: NCPLSIZE
INTEGER(KIND=JPIM) :: NBITEXP
INTEGER(KIND=JPIM) :: NBITMANT

INTEGER(KIND=JPIM) :: NFPBWX
INTEGER(KIND=JPIM) :: NFPBWY
INTEGER(KIND=JPIM) :: NFPBLX
INTEGER(KIND=JPIM) :: NFPBEX
INTEGER(KIND=JPIM) :: NFPBLY
INTEGER(KIND=JPIM) :: NFPBUX
INTEGER(KIND=JPIM) :: NFPBUY
INTEGER(KIND=JPIM) :: NFPBEY
INTEGER(KIND=JPIM) :: NFPBMSMAX
INTEGER(KIND=JPIM) :: NFPBSMAX
REAL(KIND=JPRB) :: RFPBSCAL


INTEGER(KIND=JPIM) :: NFPNOEXTZL
INTEGER(KIND=JPIM) :: NFPNOEXTZG

!     ------------------------------------------------------------------
END MODULE YOMFPD
