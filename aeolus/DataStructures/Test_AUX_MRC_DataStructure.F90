program Test_AUX_MRC_DataStructure
  !  #[ Description
  !     a simple test program to test the aux_mrc_datastructure module
  !     created:     21-Jul-2016, by: J. de Kloe
  !
  !     Modifications:
  !     -
  !  #]
  !  #[ modules used
  USE AUX_MRC_DataStructure, only: &
       AUX_MRC_DataType, Init_AUX_MRC_DS, Init_AUX_MRC_DataStructure, &
       Delete_AUX_MRC_DataStructure, Print_AUX_MRC_DataStructure

  ! support modules
  USE Logging, only: Init_Logging
  USE ErrorHandler, only: no_error, error_allocate
  USE Logging, only: program_abort
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build
  !  #]
  !  #[ variables
  implicit none

  TYPE(AUX_MRC_DataType) :: AUX_MRC
  integer :: error_flag, AllocStatus
  !  #]
  !  #[ program code
  error_flag = no_error

  ! Ensure also debug log messages are displayed
  call Init_Logging(Stdout_Log_Level_txt="DEBUG",&
                    Stderr_Log_Level_txt="NOOP", &
                    error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Logging")

  ! nullify all pointers in the data structure
  call Init_AUX_MRC_DataStructure(AUX_MRC)

  allocate(AUX_MRC%AUX_MRC_DS, STAT=AllocStatus)
  IF (AllocStatus .ne. 0) &
       call program_abort(error_allocate,"Test_AUX_MRC_DataStructure")

  ! allocate and initialise the whole structure
  call Init_AUX_MRC_DS(AUX_MRC%AUX_MRC_DS)

  ! test print
  call Print_AUX_MRC_DataStructure(AUX_MRC, prefix="AUX_MRC", &
                                   PrintAll=.false.,&
                                   error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Print_AUX_MRC_DataStructure")

  call Delete_AUX_MRC_DataStructure(AUX_MRC)

  print *,"test finished successfull"
  !  #]
end program Test_AUX_MRC_DataStructure
