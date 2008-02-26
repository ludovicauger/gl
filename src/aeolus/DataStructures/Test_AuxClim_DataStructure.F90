program Test_AuxClim_DataStructure
  !  #[ Description
  !     a simple test program to test the AuxClim_DataStructure module
  !     created:     21-Jul-2006, by: J. de Kloe
  !
  !     Modifications:
  !  #]
  !  #[ modules used
  USE AuxClim_DataStructure, only: Init_AuxClim_DataStruct_Module
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build
  USE VerbosityControl, only: VerbosityError, VerbosityWarn, VerbosityReport
  !  #]

  implicit none

  call Init_AuxClim_DataStruct_Module(VerbosityReport)

end program Test_AuxClim_DataStructure
