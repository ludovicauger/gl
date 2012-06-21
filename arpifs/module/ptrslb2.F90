MODULE PTRSLB2


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     MSLBUF2      - whole SLB2-pointer.
!     MSLB2Y1      - SLB2-pointer for grid-point quantity in Y eqn (NH).
!     MSLB2DBBC1   - SLB2-pointer for intermediate quantity ((p/mRT)*Jacobian
!                    part of Laplacian) in Lth level for diagnostic BBC in NH.
!     MSLB2DPHI1   - SLB2-pointer for (p/mRT)_L for diagnostic BBC in NH.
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
!     MSLB2DEF0    - SLB2-pointer for horizontal flow deformation at time 0
!                    used by the SLHD.
!     MSLB2PC[X]1  - pointers for corrective terms used during corrector in PC_NOTR scheme
!


INTEGER_M :: MSLBUF2
INTEGER_M :: MSLB2Y1
INTEGER_M :: MSLB2DBBC1
INTEGER_M :: MSLB2DPHI1
INTEGER_M :: MSLB2USI
INTEGER_M :: MSLB2VSI
INTEGER_M :: MSLB2TSI
INTEGER_M :: MSLB2PDSI
INTEGER_M :: MSLB2VDSI
INTEGER_M :: MSLB2VWVTOPSI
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
INTEGER_M :: MSLB2DEF0
INTEGER_M :: MSLB2PCU1
INTEGER_M :: MSLB2PCV1
INTEGER_M :: MSLB2PCT1
INTEGER_M :: MSLB2PCPD1
INTEGER_M :: MSLB2PCVD1
INTEGER_M :: MSLB2PCSP1

END MODULE PTRSLB2
