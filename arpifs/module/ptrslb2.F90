MODULE PTRSLB2


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     MSLBUF2      - whole SLB2-pointer.
!     MSLB2U1      - SLB2-pointer for grid-point quantity in U-wind eqn.
!     MSLB2V1      - SLB2-pointer for grid-point quantity in V-wind eqn.
!     MSLB2T1      - SLB2-pointer for grid-point quantity in T eqn.
!     MSLB2Q1      - SLB2-pointer for grid-point quantity in moisture eqn.
!     MSLB2O31     - SLB2-pointer for grid-point quantity in gp ozon eqn.
!     MSLB2L1      - SLB2-pointer for grid-point quantity in liquid water eqn.
!     MSLB2I1      - SLB2-pointer for grid-point quantity in ice eqn.
!     MSLB2A1      - SLB2-pointer for grid-point quantity in cloudiness eqn.
!     MSLB2PD1     - SLB2-pointer for grid-point quantity in P-hat eqn (NH).
!     MSLB2VD1     - SLB2-pointer for grid-point quantity in d-hat eqn (NH).
!     MSLB2Y1      - SLB2-pointer for grid-point quantity in Y eqn (NH).
!     MSLB2SV1     - SLB2-pointer for grid-point quantity in pass scal eqn.
!     MSLB2SP1     - SLB2-pointer for grid-point quantity in continuity eqn.
!     MSLB2U0      - 2nd SLB2-pointer for grid-point quantity in U-wind eqn.
!     MSLB2V0      - 2nd SLB2-pointer for grid-point quantity in V-wind eqn.
!     MSLB2T0      - 2nd SLB2-pointer for grid-point quantity in T eqn.
!     MSLB2SP0     - 2nd SLB2-pointer for grid-point quantity in continuity eqn.
!     MSLB2U9      - SLB2-pointer for t-dt U-wind qty used in lagged physics.
!     MSLB2V9      - SLB2-pointer for t-dt V-wind qty used in lagged physics.
!     MSLB2T9      - SLB2-pointer for t-dt T qty used in lagged physics.
!     MSLB2Q9      - SLB2-pointer for t-dt q qty used in lagged physics.
!     MSLB2O39     - SLB2-pointer for t-dt ozon qty used in lagged physics.
!     MSLB2L9      - SLB2-pointer for t-dt ql qty used in lagged physics.
!     MSLB2I9      - SLB2-pointer for t-dt ice qty used in lagged physics.
!     MSLB2A9      - SLB2-pointer for t-dt qa qty used in lagged physics.
!     MSLB2SP9     - SLB2-pointer for t-dt ps/lnps qty used in lagged physics.
!     MSLB2USI     - SLB2-pointer for t SI quantity in U-wind eqn.
!     MSLB2VSI     - SLB2-pointer for t SI quantity in V-wind eqn.
!     MSLB2TSI     - SLB2-pointer for t SI quantity in T eqn.
!     MSLB2PDSI    - SLB2-pointer for t SI quantity in Pcha eqn.
!     MSLB2VDSI    - SLB2-pointer for t SI quantity in dcha eqn.
!     MSLB2SPSI    - SLB2-pointer for t SI quantity in continuity eqn.
!     MSLB2VVEL    - SLB2-pointer for vertical velocity.
!     MSLB2URL     - SLB2-pointer for gp U-wind used in the SL traj research. 
!     MSLB2VRL     - SLB2-pointer for gp V-wind used in the SL traj research.
!     MSLB2WRL     - SLB2-pointer for gp "etadot"-wind used in the SL traj research.
!     MSLB2URL5    - SLB2-pointer for gp U-wind used in the SL traj res (TL).
!     MSLB2VRL5    - SLB2-pointer for gp V-wind used in the SL traj res (TL).
!     MSLB2WRL5    - SLB2-pointer for gp "etadot" used in the SL traj res (TL).
!     MSLB2USI5    - SLB2-pointer for t SI quantity in U-wind eqn
!                    (same as MSLB2USI but for trajectory).
!     MSLB2VSI5    - SLB2-pointer for t SI quantity in V-wind eqn
!                    (same as MSLB2VSI but for trajectory).
!     MSLB2U15     - SLB2-pointer for grid-point quantity in U-wind eqn
!                    (same as MSLB2U1 but for trajectory).
!     MSLB2V15     - SLB2-pointer for grid-point quantity in V-wind eqn
!                    (same as MSLB2V1 but for trajectory).
!     MSLB2VCVWEI  - SLB2-pointer for the weight used in the vertical integrals.
!     MSLB2PC[X]1  - pointers for corrective terms used during corrector in PC_NOTR scheme
!


INTEGER_M :: MSLBUF2
INTEGER_M :: MSLB2U1
INTEGER_M :: MSLB2V1
INTEGER_M :: MSLB2T1
INTEGER_M :: MSLB2Q1
INTEGER_M :: MSLB2O31
INTEGER_M :: MSLB2L1
INTEGER_M :: MSLB2I1
INTEGER_M :: MSLB2A1
INTEGER_M :: MSLB2PD1
INTEGER_M :: MSLB2VD1
INTEGER_M :: MSLB2Y1
INTEGER_M :: MSLB2SV1
INTEGER_M :: MSLB2SP1
INTEGER_M :: MSLB2U0
INTEGER_M :: MSLB2V0
INTEGER_M :: MSLB2T0
INTEGER_M :: MSLB2SP0
INTEGER_M :: MSLB2U9
INTEGER_M :: MSLB2V9
INTEGER_M :: MSLB2T9
INTEGER_M :: MSLB2Q9
INTEGER_M :: MSLB2O39
INTEGER_M :: MSLB2L9
INTEGER_M :: MSLB2I9
INTEGER_M :: MSLB2A9
INTEGER_M :: MSLB2SP9
INTEGER_M :: MSLB2USI
INTEGER_M :: MSLB2VSI
INTEGER_M :: MSLB2TSI
INTEGER_M :: MSLB2PDSI
INTEGER_M :: MSLB2VDSI
INTEGER_M :: MSLB2SPSI
INTEGER_M :: MSLB2VVEL
INTEGER_M :: MSLB2URL
INTEGER_M :: MSLB2VRL
INTEGER_M :: MSLB2WRL
INTEGER_M :: MSLB2URL5
INTEGER_M :: MSLB2VRL5
INTEGER_M :: MSLB2WRL5
INTEGER_M :: MSLB2USI5
INTEGER_M :: MSLB2VSI5
INTEGER_M :: MSLB2U15
INTEGER_M :: MSLB2V15
INTEGER_M :: MSLB2VCVWEI
INTEGER_M :: MSLB2PCU1
INTEGER_M :: MSLB2PCV1
INTEGER_M :: MSLB2PCT1
INTEGER_M :: MSLB2PCPD1
INTEGER_M :: MSLB2PCVD1
INTEGER_M :: MSLB2PCSP1

END MODULE PTRSLB2
