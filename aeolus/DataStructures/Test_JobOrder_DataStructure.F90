program Test_JobOrder_DataStructure
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE JobOrder_DataStructure, only: Init_JobOrderData, Print_JobOrderData, &
                                    Delete_JobOrderData, JobOrderData_type
  USE Numerics, only: i_
  USE ErrorHandler, only: no_error, program_abort
  !  #]
  !  #[ variables
  implicit none
  TYPE(JobOrderData_Type) :: test_JobOrderData
  integer(i_)             :: error_flag, Task_Number
  !  #]
  !  #[ program code
  print *,"testing module joborder_datastructure:"

  call Init_JobOrderData(test_JobOrderData)

  Task_Number = 1
  call Print_JobOrderData(test_JobOrderData, Task_Number, &
                          "test_JobOrderData", error_flag)

  call Delete_JobOrderData(test_JobOrderData)

  print *,"done"
  !  #]
end program Test_JobOrder_DataStructure
