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

!========== FOR ALADIN SUBDOMAIN AS OUTPUT ONLY =============

! NFPLUX: actual last row of longitude.
! NFPGUX: actual last row of latitude.

! NFPNOEXTZL : alternative extension zone (E') zonal dimension
! NFPNOEXTZG : alternative extension zone (E') meridional dimension
! NFPBZONL : half-width of relaxation zone (I) zonal dimension
! NFPBZONG : half-width of relaxation zone (I) meridional dimension

!========== DEFINITION OF BOYD DOMAIN =============

!     NFPBWX     : width of Boyd extension zone in x direction
!     NFPBWY     : width of Boyd extension zone in y direction


INTEGER(KIND=JPIM) :: NLAT(JPOSDOM)
INTEGER(KIND=JPIM) :: NLON(JPOSDOM)
REAL(KIND=JPRB) :: RLATN(JPOSDOM)
REAL(KIND=JPRB) :: RLATS(JPOSDOM)
REAL(KIND=JPRB) :: RLONW(JPOSDOM)
REAL(KIND=JPRB) :: RLONE(JPOSDOM)

INTEGER(KIND=JPIM) :: NFPLUX
INTEGER(KIND=JPIM) :: NFPGUX

REAL(KIND=JPRB) :: RLATC(JPOSDOM)
REAL(KIND=JPRB) :: RLONC(JPOSDOM)
REAL(KIND=JPRB) :: RDELX(JPOSDOM)
REAL(KIND=JPRB) :: RDELY(JPOSDOM)

INTEGER(KIND=JPIM) :: NFPBWX
INTEGER(KIND=JPIM) :: NFPBWY

INTEGER(KIND=JPIM) :: NFPNOEXTZL
INTEGER(KIND=JPIM) :: NFPNOEXTZG

INTEGER(KIND=JPIM) :: NFPBZONL
INTEGER(KIND=JPIM) :: NFPBZONG

!     ------------------------------------------------------------------
END MODULE YOMFPD
