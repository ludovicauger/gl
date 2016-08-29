MODULE YOMFP4L

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    "lagged" variables needed to write out post-processed fields

! === GRID POINT ARRAY ===

!     NDYNFPL: number of fields
!     NFLDFPL: field codes
!     RLEVFPL: level values
!     NDOMFPL: number of subdomains for each field
!     NINDFPL: indexes of subdomains for each field
!     LFPSRFL: dimension aspects (ua/srf)
!     CFPGPREF : Kind of level / FA prefix name of each field
!     CFPGSUFF : FA suffix name of each field
!     NFPGGRIB : GRIB code of each field

! === SPECTRAL ARRAYS ===

!     NFPSPBL  : local number of fields
!     NFPSPBG  : global number of fields
!     NFPSFLDG : global field codes
!     RFPSLEVG : global level values
!     LFPSSRFG : global dimension aspects (ua/srf)
!     NFPSSETG : V-set for each field (global)
!     NFPSLOCG : Local field adress for each field
!     CFPSPREF : Kind of level / FA prefix name of each field
!     CFPSSUFF : FA suffix name of each field
!     NFPSGRIB : GRIB code of each field

INTEGER(KIND=JPIM) :: NDYNFPL
INTEGER(KIND=JPIM), ALLOCATABLE :: NFLDFPL(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NDOMFPL(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NINDFPL(:,:)
LOGICAL,   ALLOCATABLE :: LFPSRFL(:)
REAL(KIND=JPRB),    ALLOCATABLE :: RLEVFPL(:)

INTEGER(KIND=JPIM) :: NFPSPBL
INTEGER(KIND=JPIM) :: NFPSPBG
INTEGER(KIND=JPIM), ALLOCATABLE :: NFPSFLDG(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NFPSSETG(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NFPSLOCG(:)
LOGICAL,   ALLOCATABLE :: LFPSSRFG(:)
REAL(KIND=JPRB),    ALLOCATABLE :: RFPSLEVG(:)

CHARACTER(LEN=8),  ALLOCATABLE :: CFPSPREF(:)
CHARACTER(LEN=12), ALLOCATABLE :: CFPSSUFF(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NFPSGRIB(:)

CHARACTER(LEN=8),  ALLOCATABLE :: CFPGPREF(:)
CHARACTER(LEN=12), ALLOCATABLE :: CFPGSUFF(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NFPGGRIB(:)

!     ------------------------------------------------------------------
END MODULE YOMFP4L
