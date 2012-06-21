MODULE YOMHCP

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
! NHECP     : array containing the hours of Trajectoire Synoptique
!             de Reference corrections to be assimilated.

INTEGER(KIND=JPIM) :: NHECP (0:10)
!     ------------------------------------------------------------------
END MODULE YOMHCP
