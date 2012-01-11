program TestL1B_DataStructure
  !  #[ Description
  !     a simple test program to test the L1B_DataStructure module
  !     created:     11-07-2005, by: J. de Kloe, KNMI
  !
  !     Modifications:
  !      12-May-2006  D. Tan       Null use of ParKind1 module
  !      28-Aug-2007  D. Tan       Phase out obsolete Init routine
  !      04-Sep-2007  P. Poli      change L1B_DataType to L1B_BRC_DataType
  !                                and L1B_HDR_DataType
  !      16-Jan-2008  J. de Kloe   phase out integer kind i_ 
  !      27-Oct-2008  J. de Kloe   adapted to new interface 
  !                                of Init_L1B_BRC_DataStructure
  !      07-Nov-2008  J. de Kloe   updated to changed Print_L1B_Geoloc_ADS
  !      18-Nov-2010  J. de Kloe   updated to changed L1B_PCD_ADS interface
  !      01-Dec-2010  J. de Kloe   updated to changed L1B_PCD_ADS interface
  !      
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_Datastructure
  USE L1B_Geoloc_ADS
  USE L1B_PCD_ADS
  USE L1B_GWD_ADS
  USE L1B_US_MDS
  USE ErrorHandler, only: no_error, program_abort
  USE ee_cfi_datatypes, only: IntAul
  !  #]
  !  #[ variables
  implicit none

  TYPE(L1B_BRC_DataType) :: L1B
  TYPE(L1B_HDR_DataType) :: L1B_Headers
  integer                :: error_flag
  logical, parameter :: workaround_pre_5_00 = .true.
  logical, parameter :: workaround_pre_5_04 = .true.
  logical, parameter :: workaround_pre_5_06 = .true.

  !  #]
  !  #[ program code
  print *,"test L1B_BRC_DataStructure"

  call Init_L1B_BRC_DataStructure(L1B,error_flag, &
                                  NF_Order=5_IntAul,&
!                              use_binary_datasets = .true.)
                              use_binary_datasets = .false., &
!                              use_Geoloc_dataset  = .true., &
!                              use_PCD_dataset     = .true., &
!                              use_GWD_dataset     = .true., &
                              use_US_dataset      = .true.)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_BDR_DataStructure")
  print *,"BRC structure is initialised"

  ! stick to printing the 1.10 format (for compatibility reasons)
  call Print_L1B_Geoloc_ADS(L1B%Geoloc_ADS, prefix="L1B%Geoloc_ADS",&
                            PrintAll=.false., error_flag=error_flag, &
                            workaround_pre_1_11=.true.)
  !IF (error_flag .ne. no_error) &
  !     call program_abort(error_flag,"Print_L1B_Geoloc_ADS")

  ! ignore the error reported by the above call, caused by passing
  ! it a nullified pointer
  error_flag = no_error

  call Print_L1B_PCD_ADS(L1B%PCD_ADS, workaround_pre_5_00, &
                         workaround_pre_5_06, &
                         prefix="L1B%PCD_ADS", PrintAll=.false., &
                         error_flag=error_flag)
  !IF (error_flag .ne. no_error) &
  !     call program_abort(error_flag,"Print_L1B_PCD_ADS")

  ! ignore the error reported by the above call, caused by passing
  ! it a nullified pointer
  error_flag = no_error

  call Print_L1B_GWD_ADS(L1B%GWD_ADS, prefix="L1B%GWD_ADS",&
                         PrintAll=.false., error_flag=error_flag, &
                         workaround_pre_5_00=workaround_pre_5_00,&
                         workaround_pre_5_04=workaround_pre_5_04)

  call Print_L1B_US_MDS(L1B%US_MDS)
!  call Print_L1B_WV_MDS(L1B%WV_MDS)

  call Delete_L1B_BRC_DataStructure(L1B)
  print *,"BRC structure is deleted"

  print *,"test L1B_HDR_DataStructure"
  call Init_L1B_HDR_DataStructure(L1B_Headers,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_HDR_DataStructure")
  print *,"HDR structure is initialised"
  call Delete_L1B_HDR_DataStructure(L1B_Headers)
  print *,"HDR structure is deleted"

  ! test robustness by calling it twice
  call Delete_L1B_HDR_DataStructure(L1B_Headers)
  print *,"second delete call successfull"

  print *,"test ended succesfull"
  !  #]
end program TestL1B_DataStructure
