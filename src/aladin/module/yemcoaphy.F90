MODULE YEMCOAPHY

USE PARKIND1  ,ONLY : JPRB
USE EGGPACK  , ONLY : PARAM_PROJ

IMPLICIT NONE

SAVE

!     -----------------------------------------------------------------
!*    ** *YOEPHY* - SWITCHES RELATED TO DIABATIC PROCESSES
!     -----------------------------------------------------------------

!        * MF PHYSICS *

REAL(KIND=JPRB) :: REPHYINT  ! ratio between resolution of physics and dynamics grids
                             ! i.e. DELX_dynamics/DELX_physics

TYPE (PARAM_PROJ) :: YL_PARAM_PROJ ! map projection

END MODULE YEMCOAPHY
