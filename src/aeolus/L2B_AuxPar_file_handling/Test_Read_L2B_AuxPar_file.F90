program TestReadL2BauxPar
  !  #[ Description
  !     a simple test program to test the read_l2b_auxpar_data  module
  !     created by: J. de Kloe, KNMI
  !
  ! Modifications:
  !   16-Jan-2008 J. de Kloe phase out integer kind i_
  !   22-Sep-2011 J. de Kloe add commandline handling
  !   02-Nov-2012 J. de Kloe  remove unused use imports
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Read_L2B_AuxPar_data, only: InitRead_L2B_AuxPar_fileModule,&
                                  Read_L2B_AuxPar_file
  USE L2B_AuxPar_DataStructure, only: Init_L2B_AuxPar, L2B_AuxPar_Type, &
                                      Print_L2B_AuxPar,  Delete_L2B_AuxPar
  ! support modules
  USE ErrorHandler, only: no_error, error_cmdline_options
  USE StringTools, only: Split_path_and_filename
  USE Compiler_Features, only: iargc_aeolus, getarg_aeolus !, bs
  USE logging, only: program_abort
  !  #]
  implicit none

  TYPE(L2B_AuxPar_Type) :: test_L2B_AuxPar
  integer               :: error_flag
  character(len=256)    :: filename_auxpar
  integer               :: nr_of_arguments

  print *,"starting test program"

  ! commandline handling
  nr_of_arguments = iargc_aeolus()
  IF (nr_of_arguments .lt. 1) THEN
     call print_usage
     call program_abort(error_cmdline_options,'Test_Read_L2B_AuxPar_file')
  END IF

  ! get the L2B auxpar filename
  call getarg_aeolus(1,filename_auxpar)

  call InitRead_L2B_AuxPar_fileModule(error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitRead_L2B_AuxPar_fileModule")

  call Init_L2B_AuxPar(test_L2B_AuxPar,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L2B_AuxPar")

  call Read_L2B_AuxPar_file(test_L2B_AuxPar, filename_auxpar, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Read_L2B_AuxPar_file")

  call Print_L2B_AuxPar(test_L2B_AuxPar,"test_L2B_AuxPar",error_flag)  
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Print_L2B_AuxPar")

  call Delete_L2B_AuxPar(test_L2B_AuxPar)

  print *,"test program end successfull"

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
end program TestReadL2BauxPar
