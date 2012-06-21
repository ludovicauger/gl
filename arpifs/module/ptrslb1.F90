MODULE PTRSLB1


#include "tsmbkind.h"

IMPLICIT NONE

SAVE


!     SEMI LAGRANGIAN BUFFER 1

!     Abbreviations:
!     "O" stands for "origin point", "M" stands for medium point.
!     "NH" stands for "non hydrostatic", "SI" stands for "semi-implicit". 

!     * RPARSL1   : parities for extrapolar extensions for interpol. buffers.
!     * MSLBUF1   : start pointer for interpolation buffer 1.
!     * MSLB1U9   : pointer for U-wind eqn term to be interpolated at O.
!     * MSLB1V9   : pointer for V-wind eqn term to be interpolated at O.
!     * MSLB1T9   : pointer for T eqn term to be interpolated at O.
!     * MSLB1DAT9 : pointer for additional T-eqn term to be interpolated at O 
!                   for double sp.averaged orography.
!     * MSLB1Q9   : pointer for q eqn term to be interpolated at O.
!     * MSLB1O39  : pointer for g.p. ozon eqn term to be interpolated at O.
!     * MSLB1L9   : pointer for liq water eqn term to be interpolated at O.
!     * MSLB1I9   : pointer for ice eqn term to be interpolated at O.
!     * MSLB1A9   : pointer for cloudiness eqn term to be interpolated at O.
!     * MSLB1SV9  : pointer for passive scalar eqn term to be interpolated at O.
!     * MSLB1PD9  : pointer for Pcha eqn term to be interpolated at O (NH).
!     * MSLB1VD9  : pointer for dcha eqn term to be interpolated at O (NH).
!     * MSLB1Y9   : pointer for "Y" SI term to be interpolated at O (NH).
!     * MSLB1UR0  : pointer for U-wind to be interpolated for traj research.
!     * MSLB1VR0  : pointer for V-wind to be interpolated for traj research.
!     * MSLB1WR0  : pointer for "ETA" to be interpolated for traj research.
!     * MSLB1UR9  : pointer for t-dt U-wind to be interpolated at O for 
!                   Coriolis term refined recalculation (L2TLFF=T).
!     * MSLB1VR9  : pointer for t-dt V-wind to be interpolated at O for
!                   Coriolis term refined recalculation (L2TLFF=T).
!     * MSLB1U0   : pointer for U-wind eqn term to be interpolated at M or O
!                   according to NWLAG.
!     * MSLB1V0   : pointer for V-wind eqn term to be interpolated at M or O
!                   according to NWLAG.
!     * MSLB1T0   : pointer for T eqn term to be interpolated at M or O
!                   according to NTLAG.
!     * MSLB1Q0   : pointer for q eqn term to be interpolated at M.
!                   (currently only used if LVENIN=T).
!     * MSLB1PD0  : pointer for Pcha eqn term to be interpolated at M or O
!                   according to NPDLAG.
!     * MSLB1VD0  : pointer for dcha eqn term to be interpolated at M or O
!                   according to NVDLAG.
!     * MSLB1C9   : pointer for 3D continuity eqn term to be interpolated at O.
!     * MSLB1DAC9 : pointer for additional 3D cont eqn term to be interpolated 
!                   at O for doubly sp.averaged orography.
!     * MSLB1SP9  : pointer for 2D continuity eqn term to be interpolated at O.
!     * MSLB1SP0  : pointer for 2D continuity eqn term to be interpolated at 
!                   M or O according to NVLAG.
!     * MSLB1C0   : pointer for 3D continuity eqn term to be interpolated at
!                   M or O according to NVLAG.
!     * MSLB1UZ9  : pointer for U-wind eqn term to be interpolated at O:
!                   residual vertical advection contribution (case LVENIN=T).
!     * MSLB1VZ9  : pointer for V-wind eqn term to be interpolated at O:
!                   residual vertical advection contribution (case LVENIN=T).
!     * MSLB1TZ9  : pointer for T eqn term to be interpolated at O:
!                   residual vertical advection contribution (case LVENIN=T).
!     * MSLB1QZ9  : pointer for q eqn term to be interpolated at O:
!                   residual vertical advection contribution (case LVENIN=T).
!     * MSLB1O3Z9 : pointer for g.p. ozon eqn term to be interpolated at O:
!                   residual vertical advection contribution (case LVENIN=T).
!     * MSLB1LZ9  : pointer for liquid water eqn term to be interpolated at O:
!                   residual vertical advection contribution (case LVENIN=T).
!     * MSLB1IZ9  : pointer for ice eqn term to be interpolated at O:
!                   residual vertical advection contribution (case LVENIN=T).
!     * MSLB1AZ9  : pointer for cloudiness eqn term to be interpolated at O:
!                   residual vertical advection contribution (case LVENIN=T).
!     * MSLB1SVZ9 : pointer for pass. scalar eqn term to be interpolated at O:
!                   residual vertical advection contribution (case LVENIN=T).
!     * MSLB1UZ0  : pointer for U-wind eqn term to be interpolated at M:
!                   residual vertical advection contribution (case LVENIN=T).
!     * MSLB1VZ0  : pointer for V-wind eqn term to be interpolated at M:
!                   residual vertical advection contribution (case LVENIN=T).
!     * MSLB1TZ0  : pointer for T eqn term to be interpolated at M:
!                   residual vertical advection contribution (case LVENIN=T).
!     * MSLB1QZ0  : pointer for q eqn term to be interpolated at M:
!                   residual vertical advection contribution (case LVENIN=T).
!     * MSLB1O3Z0 : pointer for g.p. ozon eqn term to be interpolated at M:
!                   residual vertical advection contribution (case LVENIN=T).
!     * MSLB1LZ0  : pointer for liquid water eqn term to be interpolated at M:
!                   residual vertical advection contribution (case LVENIN=T).
!     * MSLB1IZ0  : pointer for ice eqn term to be interpolated at M:
!                   residual vertical advection contribution (case LVENIN=T).
!     * MSLB1AZ0  : pointer for cloudiness eqn term to be interpolated at M:
!                   residual vertical advection contribution (case LVENIN=T).
!     * MSLB1SVZ0 : pointer for pass. scalar eqn term to be interpolated at M:
!                   residual vertical advection contribution (case LVENIN=T).
!     * MSLB1URL  : linked with MSLB1UR0.
!     * MSLB1VRL  : linked with MSLB1VR0.
!     * MSLB1WRL  : linked with MSLB1WR0.
!     * MSLB1UR05 : as MSLB1UR0 but for trajectory (used in TL/AD)
!     * MSLB1VR05 : as MSLB1VR0 but for trajectory (used in TL/AD)
!     * MSLB1WR05 : as MSLB1WR0 but for trajectory (used in TL/AD)
!     * MSLB1UR95 : as MSLB1UR9 but for trajectory (used in TL/AD)
!     * MSLB1VR95 : as MSLB1VR9 but for trajectory (used in TL/AD)
!     * MSLB1U05  : as MSLB1U0 but for trajectory (used in TL/AD)
!     * MSLB1V05  : as MSLB1V0 but for trajectory (used in TL/AD)
!     * MSLB1T05  : as MSLB1T0 but for trajectory (used in TL/AD)
!     * MSLB1Q05  : as MSLB1Q0 but for trajectory (used in TL/AD)
!     * MSLB1C05  : as MSLB1C0 but for trajectory (used in TL/AD)
!     * MSLB1SP05 : as MSLB1SP0 but for trajectory (used in TL/AD)
!     * MSLB1U95  : as MSLB1U9 but for trajectory (used in TL/AD)
!     * MSLB1V95  : as MSLB1V9 but for trajectory (used in TL/AD)
!     * MSLB1T95  : as MSLB1T9 but for trajectory (used in TL/AD)
!     * MSLB1Q95  : as MSLB1Q9 but for trajectory (used in TL/AD)
!     * MSLB1O395 : as MSLB1O39 but for trajectory (used in TL/AD)
!     * MSLB1C95  : as MSLB1C9 but for trajectory (used in TL/AD)
!     * MSLB1SP95 : as MSLB1SP9 but for trajectory (used in TL/AD)
!     * MSLB1DER  : pointer for zonal derivatives necessary for CUD-5 interp.
!     * MSLB1UP9  : pointer for U-wind eqn term to be interpolated at O:
!                   tendency in split physics (if LSLPHY=.T. only). 
!     * MSLB1VP9  : pointer for V-wind eqn term to be interpolated at O:
!                   tendency in split physics (if LSLPHY=.T. only). 
!     * MSLB1TP9  : pointer for T eqn term to be interpolated at O:
!                   tendency in split physics (if LSLPHY=.T. only). 
!     * MSLB1QP9  : pointer for q eqn term to be interpolated at O:
!                   tendency in split physics (if LSLPHY=.T. only). 
!     * MSLB1O3P9 : pointer for ozone eqn term to be interpolated at O:
!                   tendency in split physics (if LSLPHY=.T. only). 
!     * MSLB1LP9  : pointer for ql eqn term to be interpolated at O:
!                   tendency in split physics (if LSLPHY=.T. only). 
!     * MSLB1IP9  : pointer for qi eqn term to be interpolated at O:
!                   tendency in split physics (if LSLPHY=.T. only). 
!     * MSLB1AP9  : pointer for qa eqn term to be interpolated at O:
!                   tendency in split physics (if LSLPHY=.T. only). 

REAL_B,ALLOCATABLE:: RPARSL1(:)

INTEGER_M :: MSLBUF1
INTEGER_M :: MSLB1U9
INTEGER_M :: MSLB1V9
INTEGER_M :: MSLB1T9
INTEGER_M :: MSLB1DAT9
INTEGER_M :: MSLB1Q9
INTEGER_M :: MSLB1O39
INTEGER_M :: MSLB1L9
INTEGER_M :: MSLB1I9
INTEGER_M :: MSLB1A9
INTEGER_M :: MSLB1SV9
INTEGER_M :: MSLB1PD9
INTEGER_M :: MSLB1VD9
INTEGER_M :: MSLB1Y9
INTEGER_M :: MSLB1UR0
INTEGER_M :: MSLB1VR0
INTEGER_M :: MSLB1WR0
INTEGER_M :: MSLB1UR9
INTEGER_M :: MSLB1VR9
INTEGER_M :: MSLB1U0
INTEGER_M :: MSLB1V0
INTEGER_M :: MSLB1T0
INTEGER_M :: MSLB1Q0
INTEGER_M :: MSLB1PD0
INTEGER_M :: MSLB1VD0
INTEGER_M :: MSLB1C9
INTEGER_M :: MSLB1DAC9
INTEGER_M :: MSLB1SP9
INTEGER_M :: MSLB1SP0
INTEGER_M :: MSLB1C0
INTEGER_M :: MSLB1UZ9
INTEGER_M :: MSLB1VZ9
INTEGER_M :: MSLB1TZ9
INTEGER_M :: MSLB1QZ9
INTEGER_M :: MSLB1O3Z9
INTEGER_M :: MSLB1LZ9
INTEGER_M :: MSLB1IZ9
INTEGER_M :: MSLB1AZ9
INTEGER_M :: MSLB1SVZ9
INTEGER_M :: MSLB1UZ0
INTEGER_M :: MSLB1VZ0
INTEGER_M :: MSLB1TZ0
INTEGER_M :: MSLB1QZ0
INTEGER_M :: MSLB1O3Z0
INTEGER_M :: MSLB1LZ0
INTEGER_M :: MSLB1IZ0
INTEGER_M :: MSLB1AZ0
INTEGER_M :: MSLB1SVZ0
INTEGER_M :: MSLB1URL
INTEGER_M :: MSLB1VRL
INTEGER_M :: MSLB1WRL
INTEGER_M :: MSLB1UR05
INTEGER_M :: MSLB1VR05
INTEGER_M :: MSLB1WR05
INTEGER_M :: MSLB1UR95
INTEGER_M :: MSLB1VR95
INTEGER_M :: MSLB1U05
INTEGER_M :: MSLB1V05
INTEGER_M :: MSLB1T05
INTEGER_M :: MSLB1Q05
INTEGER_M :: MSLB1C05
INTEGER_M :: MSLB1SP05
INTEGER_M :: MSLB1U95
INTEGER_M :: MSLB1V95
INTEGER_M :: MSLB1T95
INTEGER_M :: MSLB1Q95
INTEGER_M :: MSLB1O395
INTEGER_M :: MSLB1C95
INTEGER_M :: MSLB1SP95
INTEGER_M :: MSLB1DER
INTEGER_M :: MSLB1UP9
INTEGER_M :: MSLB1VP9
INTEGER_M :: MSLB1TP9
INTEGER_M :: MSLB1QP9
INTEGER_M :: MSLB1O3P9
INTEGER_M :: MSLB1LP9
INTEGER_M :: MSLB1IP9
INTEGER_M :: MSLB1AP9
END MODULE PTRSLB1
