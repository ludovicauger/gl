program TestRead_AUX_MRC
  !  #[ Description
  !     a simple test program to test the read_aux_mrc  module
  !     created by: J. de Kloe, KNMI
  !
  ! Modifications:
  !   19-Jul-2016 J. de Kloe 
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
!  USE AUX_MRC_SPH, only: Init_AUX_MRC_SPH, AUX_MRC_SPH_type, &
!       Print_AUX_MRC_SPH, Delete_AUX_MRC_SPH, Get_AUX_MRC_SPH_from_xml_tree
  USE AUX_MRC_DataStructure, only: Init_AUX_MRC_DataStructure, &
       Delete_AUX_MRC_DataStructure, AsciiWrite_AUX_MRC_DataStruct, &
       Get_AUX_MRC_DS_from_xmltree, AUX_MRC_DataType, &
       Print_AUX_MRC_DataStructure

  USE Read_AUX_MRC, only: InitRead_AUX_MRC_fileModule, Read_AUX_MRC_file
  
  ! support modules
  USE ErrorHandler, only: no_error, error_cmdline_options
  USE StringTools, only: Split_path_and_filename
  USE Compiler_Features, only: iargc_aeolus, getarg_aeolus
  USE logging, only: program_abort
  !  #]
  !  #[ variables
  implicit none

  TYPE(AUX_MRC_DataType) :: test_AUX_MRC
  integer                :: error_flag
  character(len=256)     :: filename_aux_mrc
  integer                :: nr_of_arguments
  !  #]
  !  #[ program code
  print *,"starting test program"

  ! commandline handling
  nr_of_arguments = iargc_aeolus()
  IF (nr_of_arguments .lt. 1) THEN
     call print_usage
     call program_abort(error_cmdline_options,'Test_Read_AUX_MRC_file')
  END IF

  ! get the AUX_MRC filename
  call getarg_aeolus(1,filename_aux_mrc)

  call InitRead_AUX_MRC_fileModule(error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitRead_AUX_MRC_fileModule")

  call Init_AUX_MRC_DataStructure(test_AUX_MRC)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_AUX_MRC_DataStructure")

  print *,"Reading AUX_MRC input file..."
  call Read_AUX_MRC_file(test_AUX_MRC, filename_aux_mrc, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Read_AUX_MRC_file")

  print *,"done with reading AUX_MRC file"
  
  call Print_AUX_MRC_DataStructure(test_AUX_MRC, "test_AUX_MRC",&
                                   PrintAll=.true., error_flag=error_flag)  
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Print_AUX_MRC_DataStructure")

  call Delete_AUX_MRC_DataStructure(test_AUX_MRC)

  print *,"test program end successfull"
  !  #]
contains
  subroutine print_usage
    !  #[
    ! local variables
    character(len=256) :: executable_name, arg0, exe_path

    call getarg_aeolus(0,arg0)
    call Split_path_and_filename(arg0,exe_path,executable_name)

    print *,"============================================"
    print *,""
    print *,"Usage: "
    print *,trim(executable_name)//" <L2B_AuxPar filename> "
    print *,"============================================"

  end subroutine print_usage
    !  #]
end program TestRead_AUX_MRC
