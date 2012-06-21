      MODULE YOMTNEWT

!     ------------------------------------------------------------------

!*     Global arrays and variables for the truncated Newton algorithm

!         LTNEWT   = .true. => Use truncated Newton minimization
!         LSIMPLE  = .true. => Calculate a "simplified" gradient
!         NITERIN  = maximum number of inner iterations per outer step
!         MEMTN    = maximum memory required at the outer level
!         GREDTN   = reduction in the gradient norm for inner iterations
!         GFULL    = full (outer) gradient at start of inner iterations
!         GFIRST   = simplified gradient at start of inner iterations
!         XFIRST   = control vector at start of inner iterations

!     ------------------------------------------------------------------

      USE YOM_DISTRIBUTED_VECTORS , ONLY : distributed_vector

      IMPLICIT NONE
      SAVE

      LOGICAL LTNEWT
      LOGICAL LSIMPLE

      INTEGER NITERIN
      INTEGER MEMTN
      REAL    GREDTN

      TYPE(distributed_vector) :: GFULL
      TYPE(distributed_vector) :: GFIRST
      TYPE(distributed_vector) :: XFIRST

      END MODULE YOMTNEWT
