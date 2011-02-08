MODULE YOMTPHY

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!   -----------------------------------------------------------------

!*   Buffer for trajectory array at time t-dt

!    NLENGT95B                    : length of buffer for 3D fields
!    NLENGTT5B                    : length of buffer for phys.tendencies
!    NLENGTS5B                    : length of buffer for surface fields
!    TRAJPHYS(NLENGT95B,0:NSTOP)  : buffer for 3D fields
!    TRAJPHTE(NLENGTT5B,0:NSTOP)  : buffer for 3D phys.tendencies
!    TRAJPHSF(NLENGTS5B,0:NSTOP+1): buffer for surface fields

INTEGER(KIND=JPIM) :: NLENGT95B
INTEGER(KIND=JPIM) :: NLENGTT5B
INTEGER(KIND=JPIM) :: NLENGTS5B

REAL(KIND=JPRB),ALLOCATABLE:: TRAJPHYS(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: TRAJPHTE(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: TRAJPHSF(:,:)

!   ----------------------------------------------------------------
END MODULE YOMTPHY
