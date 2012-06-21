      MODULE YOMVFP

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Switches for using FullPos in the incremental.
! LARCHFP : .T. = FullPos will be used for communication between
!                 the High and Low resolution run.
! LREFFP  : .T. = The reference field is postprocessed at high resolution
! LRFTLFP : .T. = The reference field is postprocessed at low resolution
! LANAFP  : .T. = The final (analysis) field is postprocessed

      LOGICAL:: LREFFP=.FALSE. 
      LOGICAL:: LRFTLFP=.FALSE. 
      LOGICAL:: LANAFP=.FALSE. 

      LOGICAL LARCHFP 

!     ------------------------------------------------------------------
      END MODULE YOMVFP
