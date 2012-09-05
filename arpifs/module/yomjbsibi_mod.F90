MODULE YOMJBSIBI_MOD

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!-------------------------------------------------------------------------------
!     SIBI    : INVERSE OF VERTICAL STRUCTURE MATRIX (B) - NEEDED FOR CVAR2...
!
! It is in here, rather than in YOMJG, because it is set up in SUDYN!
!
! Author: Mike Fisher 7 March 2012
!-------------------------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: SIBI(:,:)

END MODULE YOMJBSIBI_MOD
