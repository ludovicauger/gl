program Test_Screening_RBC_Data
  !  #[ Documentation
  !     a test program for the screening_rbc_data module
  !     written by: J. de Kloe (KNMI)
  !
  !     Modifications:
  !     26-Sep-2008  J. de Kloe  initial version
  !     27-Feb-2014  J. de Kloe  adapt to changes in DirectBinary module
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE RBC_DataStructure, only: RBC_DataType, &
                               Init_RBC_DataStructure, Delete_RBC_DataStructure
  USE ReadRBCdata, only: ReadRBCfile, InitReadRBCfileModule
  USE screening_rbc_data, only: screen_rbc_data
  USE ErrorHandler, only: no_error, error_cmdline_options
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE logging, only: Init_Logging, program_abort
  !  #]
  !  #[ variables
  implicit none

  integer            :: error_flag, nr_of_arguments
  character(len=256) :: RBC_Filename        ! without extension
  TYPE(RBC_DataType) :: RBC
  !  #]
  !  #[ program code

  call Init_Logging("DEBUG","NOOP",error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Logging")  

  ! read the filename without extension as 1st commandline parameter:
  nr_of_arguments = iargc_aeolus()
  IF (nr_of_arguments .ne. 1) THEN
     print *,"Usage: Test_Screening_RBC_Data <RBC_Filename[without extension]>"
     call program_abort(error_cmdline_options,"Test_Screening_RBC_Data")
  END IF

  ! get the RBC filename given on the commandline (without extension)
  call getarg_aeolus(1,RBC_Filename)

  call Init_RBC_DataStructure(RBC, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_RBC_DataStructure")  

  call InitReadRBCfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadRBCfileModule")

  ! read the data
  call ReadRBCfile(RBC, RBC_Filename,error_flag)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"ReadRBCfile")

  ! screen the data
  call Screen_RBC_Data(RBC, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Screen_RBC_Data")

  ! cleaning up
  call Delete_RBC_DataStructure(RBC)

  !  #]
end program Test_Screening_RBC_Data
