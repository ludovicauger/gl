program Test_AuxClim_DataStructure
  !  #[ Description
  !     a simple test program to test the AuxClim_DataStructure module
  !     created:     21-Jul-2006, by: J. de Kloe
  !
  !     Modifications:
  !  #]
  !  #[ modules used
  USE AuxClim_DataStructure, only: AuxClim_DataType, Init_AuxClim_DS, &
                                   Print_AuxClim_DataStructure, &
                                   Construct_Test_Climatology, &
                                   Init_AuxClim_DataStructure, &
                                   Delete_AuxClim_DataStructure
  USE EE_CFI_Datatypes, only: IntAs

  ! support modules
  USE Logging, only: Init_Logging
  USE ErrorHandler, only: no_error, error_allocate
  USE Logging, only: program_abort
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build
  !  #]
  !  #[ variables
  implicit none

  TYPE(AuxClim_DataType) :: AuxClim
  integer :: error_flag, AllocStatus
  !  #]
  !  #[ program code
  error_flag = no_error

  ! the subroutine Construct_Test_Climatology issues some debug 
  ! log messages, so change the default log settings to display them
  call Init_Logging(Stdout_Log_Level_txt="DEBUG",&
                    Stderr_Log_Level_txt="NOOP", &
                    error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Logging")

  ! nullify all pointers in the data structure
  call Init_AuxClim_DataStructure(AuxClim)

  allocate(AuxClim%AuxClim_DS,STAT=AllocStatus)
  IF (AllocStatus .ne. 0) &
       call program_abort(error_allocate,"Test_AuxClim_DataStructure")

  ! allocate and initialise the whole structure
  ! (and specify the dimensions of the look-up table)
  call Init_AuxClim_DS(AuxClim%AuxClim_DS,&
       Num_DateTime_Ranges  =  4_IntAs,& ! small test file used for
       Num_Latitude_Ranges  =  3_IntAs,& ! Gert-Jan's first climatology
       Num_Longitude_Ranges = 12_IntAs,& ! proposal
       Num_Altitude_Ranges  =  4_IntAs,&
       error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_AuxClim_DS")

  print *,"filling the datastruct with data"
  call Construct_Test_Climatology(AuxClim,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Construct_Test_Climatology()")

  ! test print
  call Print_AuxClim_DataStructure(AuxClim,prefix="AuxClim",PrintAll=.true.,&
                                   error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Print_AuxClim_DataStructure")

  call Delete_AuxClim_DataStructure(AuxClim)

  print *,"test finished successfull"
  !  #]
end program Test_AuxClim_DataStructure
