MODULE YOMFP4L


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    "lagged" variables needed to write out post-processed fields


! === POST-PROCESSING GRID POINT ARRAY ===

!     NDYNFPL: number of fields
!     NFLDFPL: field pointer
!     RLEVFPL: level values
!     NDOMFPL: number of subdomains for each field
!     NINDFPL: indexes of subdomains for each field
!     LFPSRFL: dimension aspects (ua/srf)

! === MODEL-SHAPED SPECTRAL ARRAYS ===

!     NFPSPBL  : number of fields in SPBFP
!     NFPSPBG  : global number of non-derived spectral fields in output
!     NFPSFLDG : global field pointers for non-derived fields in output
!     RFPSLEVG : global level values for non-derived fields in output
!     LFPSSRFG : global dimension aspects (ua/srf) for non-derived fields in output
!     NFPSSETG : V-set for all spectral fields in output
!     NFPSLOCG : Local field adress for all spectral fields in output


INTEGER_M :: NDYNFPL
INTEGER_M, ALLOCATABLE :: NFLDFPL(:)
INTEGER_M, ALLOCATABLE :: NDOMFPL(:)
INTEGER_M, ALLOCATABLE :: NINDFPL(:,:)
LOGICAL,   ALLOCATABLE :: LFPSRFL(:)
REAL_B,    ALLOCATABLE :: RLEVFPL(:)

INTEGER_M :: NFPSPBL
INTEGER_M :: NFPSPBG
INTEGER_M, ALLOCATABLE :: NFPSFLDG(:)
INTEGER_M, ALLOCATABLE :: NFPSSETG(:)
INTEGER_M, ALLOCATABLE :: NFPSLOCG(:)
LOGICAL,   ALLOCATABLE :: LFPSSRFG(:)
REAL_B,    ALLOCATABLE :: RFPSLEVG(:)

!     ------------------------------------------------------------------
END MODULE YOMFP4L
