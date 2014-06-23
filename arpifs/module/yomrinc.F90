MODULE YOMRINC

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! QNLMINQ : minimum Q returned by QNEGLIM (and TOVCLR)
! QNLCURV : controls curvature of QNEGLIM transfer function for small Q

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: QNLMINQ
REAL(KIND=JPRB) :: QNLCURV

END MODULE YOMRINC
