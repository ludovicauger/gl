subroutine simplify (ldflag)

!--- sets (ldflag=T) or unsets (ldflag=F) the simplified cost function
!--- for the truncated Newton algorithm

#include "tsmbkind.h"

USE YOEPHY  , ONLY : LEPHYS , LAGPHY
USE YOPHLC  , ONLY : LSPHLC
USE YOMCOSJO, ONLY : LVARQCG, LQSCATT, NOTVAR
USE YOMVAR  , ONLY : LJC
USE YOMJG   , ONLY : LSPFCE
USE YOMTNEWT, ONLY : LSIMPLE, LIDMODEL, LEPHYS_I, LAGPHY_I, LSPHLC_I,&
                    &LVARQCG_I, LQSCATT_I, LJC_I, LSPFCE_I

IMPLICIT NONE


!     DUMMY LOGICAL SCALARS
LOGICAL ldflag

if (ldflag) then      ! Setup simplified (i.e. cheap) cost function for the
                      ! inner iterations of the truncated Newton minimizer.
  LSIMPLE   = .true.
  LIDMODEL  = .true.
  LEPHYS_I  = LEPHYS 
  LEPHYS    = .false.
  LAGPHY_I  = LAGPHY
  LAGPHY    = .false.
  LSPHLC_I  = LSPHLC
  LSPHLC    = .true.
  LVARQCG_I = LVARQCG
!mf======  LVARQCG   = .false.
  LQSCATT_I = LQSCATT
!mf======  LQSCATT   = .true.
  LJC_I     = LJC
  LJC       = .false.
  LSPFCE_I  = LSPFCE
!mf======  LSPFCE    = .true.
!mf======  NOTVAR (:,7) = -1

else                  ! Restore the full cost function for the outer iterations
                      ! of the truncated Newton minimizer, or for M1QN3.
  LSIMPLE  = .false.
  LIDMODEL = .false.
  LEPHYS   = LEPHYS_I
  LAGPHY   = LAGPHY_I
  LSPHLC   = LSPHLC_I
  LVARQCG  = LVARQCG_I
  LQSCATT  = LQSCATT_I
  LJC      = LJC_I
  LSPFCE   = LSPFCE_I
  NOTVAR (:,7) = 0

endif

return
end
