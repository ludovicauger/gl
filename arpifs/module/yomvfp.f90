      MODULE YOMVFP

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Switches for using FullPos in the incremental.
! LARCHFP : .T. = FullPos will be used for communication between
!                 the High and Low resolution run.
! LSPINT  : .T. used together with LARCHFP means follow same data flow but
!               the low resolution fg and analyses will be directly read into
!               the high resolution run and padded with zeros (ECMWF only)
! LREFFP  : .T. = The reference field is postprocessed at high resolution
! LRFTLFP : .T. = The reference field is postprocessed at low resolution
! LANAFP  : .T. = The final (analysis) field is postprocessed

      LOGICAL:: LREFFP=.FALSE. 
      LOGICAL:: LRFTLFP=.FALSE. 
      LOGICAL:: LANAFP=.FALSE. 

      LOGICAL LARCHFP 
      LOGICAL LSPINT

!     ------------------------------------------------------------------
      END MODULE YOMVFP
