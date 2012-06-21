program TestL1B_DataStructure
  !  #[ Description
  !     a simple test program to test the L1B_DataStructure module
  !     created:     11-07-2005, by: J. de Kloe, KNMI
  !
  !     Modifications:
  !      12-May-2006  D. Tan       Null use of ParKind1 module
  !
  !  #]
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_Datastructure
  USE L1B_Geoloc_ADS
  USE L1B_PCD_ADS
  USE L1B_GWD_ADS
  USE L1B_US_MDS
  USE ErrorHandler, only: no_error, program_abort

  implicit none

  TYPE(L1B_DataType) :: L1B
  integer(i_)        :: error_flag
  integer(i_), parameter :: N_meas        = 67
  integer(i_), parameter :: N_range_gates = 24

  print *,"test L1B_DataStructure"

  call Init_L1B_DataStructure(L1B,error_flag, &
!                              use_binary_datasets = .true.)
                              use_binary_datasets = .false., &
!                              use_Geoloc_dataset  = .true., &
!                              use_PCD_dataset     = .true., &
!                              use_GWD_dataset     = .true., &
                              use_US_dataset      = .true.)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_DataStructure")
  print *,"structure is initialised"

  call Init_L1B_Working_Arrays(L1B, N_meas, N_range_gates, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_Working_Arrays")

  call Print_L1B_Geoloc_ADS(L1B%Geoloc_ADS)
  call Print_L1B_PCD_ADS(L1B%PCD_ADS)
  call Print_L1B_GWD_ADS(L1B%GWD_ADS)
  call Print_L1B_US_MDS(L1B%US_MDS)
!  call Print_L1B_WV_MDS(L1B%WV_MDS)

  call Delete_L1B_DataStructure(L1B)
  print *,"structure is deleted"

  print *,"test ended succesfull"

end program TestL1B_DataStructure
