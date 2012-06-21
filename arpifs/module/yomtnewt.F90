MODULE YOMTNEWT

!     ------------------------------------------------------------------

!*     Global arrays and variables for the truncated Newton algorithm

!         LTNEWT   = .true. => Use truncated Newton minimization
!         LSIMPLE  = .true. => Calculate a "simplified" gradient
!         LIDMODEL = .true. => Replace tl-model by identity operator
!         LEPHYS_I = save original value of LEPHYS during inner iterations
!         LAGPHY_I = save original value of LAGPHY during inner iterations
!         LSPHLC_I = save original value of LSPHLC during inner iterations
!         LVARQCG_I= save original value of LVARQCG during inner iterations
!         LQSCATT_I= save original value of LQSCATT during inner iterations
!         LJC_I    = save original value of LJC during inner iterations
!         LSPFCE_I = save original value of LSPFCE during inner iterations
!         NITERIN  = maximum number of inner iterations per outer step
!         MEMTN    = maximum memory required at the outer level
!         MEMTNIN  = maximum memory required at the inner level
!         GREDTN   = reduction in the gradient norm for inner iterations
!         GFULL    = full (outer) gradient at start of inner iterations
!         GFIRST   = simplified gradient at start of inner iterations
!         XFIRST   = control vector at start of inner iterations

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOM_DISTRIBUTED_VECTORS , ONLY : distributed_vector


IMPLICIT NONE

SAVE

LOGICAL LTNEWT
LOGICAL LSIMPLE
LOGICAL LIDMODEL
LOGICAL LEPHYS_I
LOGICAL LAGPHY_I
LOGICAL LSPHLC_I
LOGICAL LVARQCG_I
LOGICAL LQSCATT_I
LOGICAL LJC_I
LOGICAL LSPFCE_I

INTEGER_M :: NITERIN
INTEGER_M :: MEMTN
INTEGER_M :: MEMTNIN
REAL_B ::    GREDTN

TYPE(distributed_vector) :: GFULL
TYPE(distributed_vector) :: GFIRST
TYPE(distributed_vector) :: XFIRST

END MODULE YOMTNEWT
