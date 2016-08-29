program TestReadAuxCaldata
  !  #[ Documentation
  !
  ! a test program for the ReadAuxCaldata module
  ! written by: J. de Kloe (KNMI), 06-Jul-2011
  !
  ! Modifications:
  !     06-Jul-2011  J. de Kloe  Initial version
  !     27-Feb-2014  J. de Kloe  adapt to changes in DirectBinary module
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE AuxCal_DataStructure, only: AuxCal_DataType, Init_AuxCal_DataStructure, &
       Delete_AuxCal_DataStructure, Check_CAL_DS_with_Dummy_data
  USE ReadAuxCaldata, only: ReadAuxCalfile, InitReadAuxCalfileModule
  USE ErrorHandler, only: no_error, error_cmdline_options
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE Logging, only: Init_Logging, program_abort

  !  #]
  !  #[ variables
  implicit none

  integer               :: error_flag, nr_of_arguments
  character(len=256)    :: filename ! without extension
  character(len=256)    :: argument
  TYPE(AuxCal_DataType) :: AuxCal
  logical               :: check_dummy_content
  !  #]
  !  #[ program code
  error_flag = no_error
  check_dummy_content = .false.

  call Init_Logging("DEBUG","NOOP",error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Logging")  

  call Init_AuxCal_DataStructure(AuxCal, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_AuxCal_DataStructure")  

  call InitReadAuxCalfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadAuxCalfileModule")

  ! read the filename without extension as 1st commandline parameter:
  nr_of_arguments = iargc_aeolus()
  IF ( (nr_of_arguments .lt. 1) .or. (nr_of_arguments .gt. 2) ) THEN
     print *,"Usage: TestReadAuxCaldata <filename[without extension]>"
     print *,"Or:    TestReadAuxCaldata <filename[without extension]> "//&
          "-checkdummycontent"
     call program_abort(error_cmdline_options,"TestReadAuxCaldata")
  END IF

  call getarg_aeolus(1,filename)

  
  IF (nr_of_arguments .eq. 2) THEN
     call getarg_aeolus(2,argument)
     if (trim(argument) .eq. "-checkdummycontent") then
        check_dummy_content = .true.
     else
        print *,"Optional 2nd argument not recognised: "//trim(argument)
        print *,"Currently only the -checkdummycontent option "//&
             "has been implemented"
        call program_abort(error_cmdline_options,"TestReadAuxCaldata")
     end if
  END IF

  ! read all datablocks
  call ReadAuxCalfile(AuxCal, filename, error_flag)
  !call ReadAuxCalfile(AuxCal, filename, error_flag, Only_DBL=.true.)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"ReadAuxCalfile")

  if (check_dummy_content) then
     print *,"Checking datacontents of dummy CAL_DS"
     call Check_CAL_DS_with_Dummy_data(AuxCal%CAL_DS,error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"Check_CAL_DS_with_Dummy_data")
  end if

  print *,"Test succesfully completed"

  call Delete_AuxCal_DataStructure(AuxCal)
  !  #]
end program TestReadAuxCaldata
