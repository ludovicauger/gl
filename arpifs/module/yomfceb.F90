MODULE YOMFCEB

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for forecast error variances

! FCEBUF(NLENFCEB)      : buffer
! NFCEBVO               : locates vorticity errors in buffer
! NFCEBZ                : locates geopotential errors in buffer
! NFCEBQ                : locates Q errors in buffer
! NFCEBTU               : locates unbalanced T errors in buffer
! NFCEBD                : locates divergence errors in buffer
! NFCEBO3               : locates unbalanced ozone errors in buffer
! NFCEBSPU              : locates unbalanced surface pressure errors

! GPBUF_JBVCOORD        : buffer to hold Jb vertical levels
! BLTOP                 : pressure at the top of the boundary layer

INTEGER(KIND=JPIM) :: NFCEBVO
INTEGER(KIND=JPIM) :: NFCEBZ
INTEGER(KIND=JPIM) :: NFCEBQ
INTEGER(KIND=JPIM) :: NFCEBTU
INTEGER(KIND=JPIM) :: NFCEBD
INTEGER(KIND=JPIM) :: NFCEBO3
INTEGER(KIND=JPIM) :: NFCEBSPU

TYPE(gridpoint_buffer) :: FCEBUF, GPBUF_JBVCOORD

REAL(KIND=JPRB), ALLOCATABLE :: BLTOP(:)

!      containing pointers

!     ------------------------------------------------------------------
END MODULE YOMFCEB
