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
!     MSLB2PD1     - SLB2-pointer for grid-point quantity in Pcha eqn (NH).
!     MSLB2VD1     - SLB2-pointer for grid-point quantity in dcha eqn (NH).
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
!     MSLB2PD9     - SLB2-pointer for t-dt Pcha qty used in lagged physics.
!     MSLB2VD9     - SLB2-pointer for t-dt dcha qty used in lagged physics.
!     MSLB2SV9     - SLB2-pointer for t-dt pass scal qty used in lagged physics.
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
!     MSLB2WRL     - SLB2-pointer for gp W-wind used in the SL traj research.
!     MSLB2E1      - SLB2-pointer for ???. 
!     MSLB2E9      - SLB2-pointer for ???.
!     MSLB2URL5    - SLB2-pointer for gp U-wind used in the SL traj res (TL).
!     MSLB2VRL5    - SLB2-pointer for gp V-wind used in the SL traj res (TL).
!     MSLB2WRL5    - SLB2-pointer for gp W-wind used in the SL traj res (TL).
!     MSLB2USI5    - SLB2-pointer for t SI quantity in U-wind eqn
!                    (same as MSLB2USI but for trajectory).
!     MSLB2VSI5    - SLB2-pointer for t SI quantity in V-wind eqn
!                    (same as MSLB2VSI but for trajectory).
!     MSLB2U15     - SLB2-pointer for grid-point quantity in U-wind eqn
!                    (same as MSLB2U1 but for trajectory).
!     MSLB2V15     - SLB2-pointer for grid-point quantity in V-wind eqn
!                    (same as MSLB2V1 but for trajectory).
!     MSLB2XU0L    - SLB2-pointer for first zonal der of U-wind.
!     MSLB2XV0L    - SLB2-pointer for first zonal der of V-wind.
!     MSLB2XT0L    - SLB2-pointer for first zonal der of T.
!     MSLB2XQ0L    - SLB2-pointer for first zonal der of q.
!     MSLB2XO30L   - SLB2-pointer for first zonal der of O3.
!     MSLB2XL0L    - SLB2-pointer for first zonal der of liquid water.
!     MSLB2XI0L    - SLB2-pointer for first zonal der of ice.
!     MSLB2XSV0L   - SLB2-pointer for first zonal der of passive scalars.
!     MSLB2XSPD0L  - SLB2-pointer for first zonal der of Pcha.
!     MSLB2XSVD0L  - SLB2-pointer for first zonal der of dcha.
!     MSLB2XSP0L   - SLB2-pointer for first zonal der of ps/ln(ps).
!     MSLB2XU0M    - SLB2-pointer for first meridian der of U-wind.
!     MSLB2XV0M    - SLB2-pointer for first meridian der of V-wind.
!     MSLB2XT0M    - SLB2-pointer for first meridian der of T.
!     MSLB2XQ0M    - SLB2-pointer for first meridian der of q.
!     MSLB2XO30M   - SLB2-pointer for first meridian der of O3.
!     MSLB2XL0M    - SLB2-pointer for first meridian der of liquid water.
!     MSLB2XI0M    - SLB2-pointer for first meridian der of ice.
!     MSLB2XSV0M   - SLB2-pointer for first meridian der of passive scalars.
!     MSLB2XSPD0M  - SLB2-pointer for first meridian der of Pcha.
!     MSLB2XSVD0M  - SLB2-pointer for first meridian der of dcha.
!     MSLB2XSP0M   - SLB2-pointer for first meridian der of ps/ln(ps).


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
INTEGER_M :: MSLB2PD9
INTEGER_M :: MSLB2VD9
INTEGER_M :: MSLB2SV9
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
INTEGER_M :: MSLB2E1
INTEGER_M :: MSLB2E9
INTEGER_M :: MSLB2URL5
INTEGER_M :: MSLB2VRL5
INTEGER_M :: MSLB2WRL5
INTEGER_M :: MSLB2USI5
INTEGER_M :: MSLB2VSI5
INTEGER_M :: MSLB2U15
INTEGER_M :: MSLB2V15
INTEGER_M :: MSLB2XU0L
INTEGER_M :: MSLB2XV0L
INTEGER_M :: MSLB2XT0L
INTEGER_M :: MSLB2XQ0L
INTEGER_M :: MSLB2XO30L
INTEGER_M :: MSLB2XL0L
INTEGER_M :: MSLB2XI0L
INTEGER_M :: MSLB2XSV0L
INTEGER_M :: MSLB2XSPD0L
INTEGER_M :: MSLB2XSVD0L
INTEGER_M :: MSLB2XSP0L
INTEGER_M :: MSLB2XU0M
INTEGER_M :: MSLB2XV0M
INTEGER_M :: MSLB2XT0M
INTEGER_M :: MSLB2XQ0M
INTEGER_M :: MSLB2XO30M
INTEGER_M :: MSLB2XL0M
INTEGER_M :: MSLB2XI0M
INTEGER_M :: MSLB2XSV0M
INTEGER_M :: MSLB2XSPD0M
INTEGER_M :: MSLB2XSVD0M
INTEGER_M :: MSLB2XSP0M

END MODULE PTRSLB2
