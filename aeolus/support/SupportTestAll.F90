program dummy

  ! a dummy program using all support modules to create a single
  ! target for the Makefiles which makes dependency checking 
  ! easier (I hope)

  ! written by:  J. de Kloe, KNMI
  !
  ! Modifications:
  !     12-May-2006  D. Tan       Null use of ParKind1 module
  !

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Numerics,          only:
  USE DateTimeMod,       only:
  USE LunManager,        only:
  USE VerbosityControl,  only:
  USE ErrorHandler,      only:
  USE c_support,         only:
  USE ArrayTools,        only:
  USE Interp1,           only:
  USE AeolusConstants,   only:
  USE Compiler_Features, only:
  USE StringTools,       only:

  print *,"dummy test program"

end program dummy
