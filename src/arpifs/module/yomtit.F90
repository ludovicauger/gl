MODULE YOMTIT

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!   -----------------------------------------------------------------

!*   Buffer for trajectory array for the iteration in nonhydro. dynamics

!    NLENIT15B                    : length of buffer for 3D fields
!    TRAJIT(0:NSTOP,NLENIT15B)    : buffer for 3D fields
!    NSTAIT15B(NDGSAG:NDGENG)     : start adresses for packets within
!                                   buffer

INTEGER(KIND=JPIM) :: NLENIT15B

REAL(KIND=JPRB),ALLOCATABLE:: TRAJIT(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NSTAIT15B(:)

!     containing pointers

!   ----------------------------------------------------------------
END MODULE YOMTIT
