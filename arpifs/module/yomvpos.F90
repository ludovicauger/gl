MODULE YOMVPOS


#include "tsmbkind.h"

USE FULLPOS_TYPES, ONLY : fullpos_request

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Control variables for vertical post-processing


!     ==== 3D VARIABLES ===

!     LFIT3     : .TRUE. if 3D post-processed fields are fitted

!     XFPLEV    : values of post-processing levels
!     NXFPLEV   : number of post-processing levels


!     ==== 2D VARIABLES ===

!     LFIT2     : .TRUE. if 2D post-processed fields are fitted


INTEGER_M :: NXFPLEV

REAL_B,ALLOCATABLE:: XFPLEV(:)

LOGICAL LFIT2
LOGICAL LFIT3
LOGICAL LFPSU1
LOGICAL LFPSU2
LOGICAL LFPSP
LOGICAL LFPLNSP
INTEGER_M :: NLEVUMOM 
INTEGER_M :: NLEVPSI
INTEGER_M :: NLEVDIVE
INTEGER_M :: NLEVABSV
INTEGER_M :: NLEVVORT
INTEGER_M :: NLEVSTDF
INTEGER_M :: NLEVSHDF

TYPE(fullpos_request) :: QFPTYPE

!     ------------------------------------------------------------------
END MODULE YOMVPOS
