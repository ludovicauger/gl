MODULE YOMFP4L


#include "tsmbkind.h"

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

! === SPECTRAL ARRAYS ===

!     NFPSPBL  : local number of fields
!     NFPSPBG  : global number of fields
!     NFPSFLDG : global field codes
!     RFPSLEVG : global level values
!     LFPSSRFG : global dimension aspects (ua/srf)
!     NFPSSETG : V-set for each field (global)
!     NFPSLOCG : Local field adress for each field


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
