MODULE YOMANGM

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! Variables for angular momentum.

! 1/ Constants computed in SUPP:
! RXPS,RX3PS: constants involved in the calculation of 2D parts of ang. momentum
! RXUV,RX3UV: constants involved in the calculation of 2D parts of ang. momentum

REAL(KIND=JPRB) :: RXPS
REAL(KIND=JPRB) :: RX3PS
REAL(KIND=JPRB) :: RXUV
REAL(KIND=JPRB) :: RX3UV

! 2/ Angular momentum components computed in CPANGM:
! X1APNH,X2APNH,X3APNH (resp: X1APSH,X2APSH,X3APSH): 2D parts of ang. momentum:
!  components for geographic Northern hemisphere (resp. Southerh hemisphere).
! X1BPNH,X2BPNH,X3BPNH (resp: X1BPSH,X2BPSH,X3BPSH): 3D parts of ang. momentum:
!  components for geographic Northern hemisphere (resp. Southerh hemisphere).
! XSP: sum(prehyds * Gaussian weight) = horizontal average of prehyds

REAL(KIND=JPRB) :: X1APNH
REAL(KIND=JPRB) :: X2APNH
REAL(KIND=JPRB) :: X3APNH
REAL(KIND=JPRB) :: X1BPNH
REAL(KIND=JPRB) :: X2BPNH
REAL(KIND=JPRB) :: X3BPNH
REAL(KIND=JPRB) :: X1APSH
REAL(KIND=JPRB) :: X2APSH
REAL(KIND=JPRB) :: X3APSH
REAL(KIND=JPRB) :: X1BPSH
REAL(KIND=JPRB) :: X2BPSH
REAL(KIND=JPRB) :: X3BPSH
REAL(KIND=JPRB) :: XSP

!     ------------------------------------------------------------------
END MODULE YOMANGM
