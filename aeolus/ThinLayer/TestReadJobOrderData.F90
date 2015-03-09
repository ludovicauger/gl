program TestReadJobOrderData

  !  #[ Description
  !     a simple test program to test thereadjoborderfile module
  !     created by: J. de Kloe, KNMI
  !
  !     Modifications:
  !     16-Jan-2008 J. de Kloe  phase out integer kind i_
  !     22-Jun-2011 J. de Kloe  add TaskName parameter to ReadJobOrderFile()
  !     25-Feb-2014 J. de Kloe  added commandline handling
  !
  !  #]

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE JobOrder_DataStructure, only: JobOrderData_type, Init_JobOrderData, &
                                    Print_JobOrderData, Delete_JobOrderData
  USE ReadJobOrderData, only: ReadJobOrderFile
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE ErrorHandler, only: no_error, error_cmdline_options
  USE logging, only: program_abort
  USE AeolusConstants, only: software_TaskName_L2BP

  implicit none

  character(len=512)      :: joborder_path_and_filename
  TYPE(JobOrderData_type) :: test_JobOrderData
  integer                 :: Task_Number, error_flag, nr_of_arguments

  print *,"Starting test program"

  call Init_JobOrderData(test_JobOrderData)

  ! commandline handling
  nr_of_arguments = iargc_aeolus()
  IF (nr_of_arguments .lt. 1) THEN
     call Print_Usage
     call program_abort(error_cmdline_options,"TestReadJobOrderData")
  END IF
  call getarg_aeolus(1,joborder_path_and_filename)

  call ReadJobOrderFile(test_JobOrderData, joborder_path_and_filename,&
                        software_TaskName_L2BP, Task_Number,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"ReadJobOrderFile")

  call Print_JobOrderData(test_JobOrderData, Task_Number,&
                          "test_JobOrderData",error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Print_JobOrderData")

  call Delete_JobOrderData(test_JobOrderData)

  print *,"Ended test program"

contains
  subroutine Print_Usage
     !  #[ 
    print *,"============================================"
    print *,""
    print *,"Usage:"
    print *,"    TestReadJobOrderData <JobOrderFile.xml>"
    print *,""
  end subroutine Print_Usage
end program TestReadJobOrderData

