MODULE PTRGPNH

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!*    Pointers for grid point array for non hydrostatic.

!  MGPNH       - whole GPNH-pointer.
!  MGPNH_U     - GPNH-pointer for U.
!  MGPNH_V     - GPNH-pointer for V.
!  MGPNH_T     - GPNH-pointer for T.
!  MGPNH_SPD   - GPNH-pointer for pressure departure variable.
!  MGPNH_SVD   - GPNH-pointer for vertical divergence variable.
!  MGPNH_SP    - GPNH-pointer for log(prehyds).
!  MGPNH_Y     - GPNH-pointer for stranger "Y".
!  MGPNH_RR    - GPNH-pointer for "reduced" gas constant leval 0.
!  MGPNH_GL    - GPNH-pointer for interlayer x-comp of "rssavnabla gz" level 0.
!  MGPNH_GM    - GPNH-pointer for interlayer y-comp of "rssavnabla gz" level 0.
!  MGPNH_WW    - GPNH-pointer for weights to compute (U,V) on interlayers.
!  The same names with a suffix "5": pointers for trajectory.

INTEGER(KIND=JPIM) :: MGPNH
INTEGER(KIND=JPIM) :: MGPNH_U
INTEGER(KIND=JPIM) :: MGPNH_V
INTEGER(KIND=JPIM) :: MGPNH_T
INTEGER(KIND=JPIM) :: MGPNH_SPD
INTEGER(KIND=JPIM) :: MGPNH_SVD
INTEGER(KIND=JPIM) :: MGPNH_SP
INTEGER(KIND=JPIM) :: MGPNH_Y
INTEGER(KIND=JPIM) :: MGPNH_RR
INTEGER(KIND=JPIM) :: MGPNH_GL
INTEGER(KIND=JPIM) :: MGPNH_GM
INTEGER(KIND=JPIM) :: MGPNH_WW

INTEGER(KIND=JPIM) :: MGPNH5
INTEGER(KIND=JPIM) :: MGPNH_U5
INTEGER(KIND=JPIM) :: MGPNH_V5
INTEGER(KIND=JPIM) :: MGPNH_T5
INTEGER(KIND=JPIM) :: MGPNH_SPD5
INTEGER(KIND=JPIM) :: MGPNH_SVD5
INTEGER(KIND=JPIM) :: MGPNH_SP5
INTEGER(KIND=JPIM) :: MGPNH_Y5
INTEGER(KIND=JPIM) :: MGPNH_RR5
INTEGER(KIND=JPIM) :: MGPNH_GL5
INTEGER(KIND=JPIM) :: MGPNH_GM5
INTEGER(KIND=JPIM) :: MGPNH_WW5

END MODULE PTRGPNH
