MODULE YOMPLDSW

! Platform dependent switches

IMPLICIT NONE

SAVE

LOGICAL :: LOPT_SCALAR ! To run code optimised for scalar machines.
LOGICAL :: LOPT_RS6K ! To run code optimised on IBM RS6000 architecture.
!     ------------------------------------------------------------------
END MODULE YOMPLDSW
