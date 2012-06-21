      MODULE YOMVRTL

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Switches for variational assimilation
! L131TL  : .T. = the incremental is to be run with the tangent model.
! L801TL  : .T. = the sensitivity  is to be run with the tangent model.
! LTLINT  : .T. = Flag telling if we are in the tangent integration
!                 of the model (incremental)
! LOBSTL  : .T. = we use the tangent linear of the observation operators
!                 (otherwise a finite-difference approximation is used)
! LTRJPR  : .T. = WE write the prognostic surface fields in the traj file. 
      LOGICAL L131TL 
      LOGICAL L801TL 
      LOGICAL LTLINT 
      LOGICAL LTRJPR 
      LOGICAL LOBSTL 

!     ------------------------------------------------------------------
      END MODULE YOMVRTL
