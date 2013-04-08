program TestL1B_DataStructure
  !  #[ Description
  !     a simple test program to test the L1B_DataStructure module
  !     created:     11-07-2005, by: J. de Kloe, KNMI
  !
  ! Modifications:
  !   12-May-2006  D. Tan      Null use of ParKind1 module
  !   28-Aug-2007  D. Tan      Phase out obsolete Init routine
  !   04-Sep-2007  P. Poli     change L1B_DataType to L1B_BRC_DataType
  !                            and L1B_HDR_DataType
  !   16-Jan-2008  J. de Kloe  phase out integer kind i_ 
  !   27-Oct-2008  J. de Kloe  adapted to new interface 
  !                            of Init_L1B_BRC_DataStructure
  !   07-Nov-2008  J. de Kloe  updated to changed Print_L1B_Geoloc_ADS
  !   18-Nov-2010  J. de Kloe  updated to changed L1B_PCD_ADS interface
  !   01-Dec-2010  J. de Kloe  updated to changed L1B_PCD_ADS interface
  !   10-Mar-2011  J. de Kloe  updated interface to Print_L1B_US_MDS  
  !   22-Mar-2011  J. de Kloe  initialise all L1B datasets now, to have
  !                            more usefull testing of the print routines
  !   08-Apr-2011  J. de Kloe  corrected mistake in handling DS with just 1 DSR
  !   07-Jul-2011  J. de Kloe  remove workarounds to read old L1B file versions
  !   20-Jun_2012  J. de Kloe  adapted to changed interface
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_Datastructure
  USE L1B_Geoloc_ADS
  USE L1B_PCD_ADS
  USE L1B_GWD_ADS
  USE L1B_US_MDS
  USE ErrorHandler, only: no_error
  USE Logging, only: program_abort
  USE ee_cfi_datatypes, only: IntAul
  !  #]
  !  #[ variables
  implicit none

  TYPE(L1B_BRC_DataType) :: L1B
  TYPE(L1B_HDR_DataType) :: L1B_Headers
  integer                :: error_flag

  !  #]
  !  #[ program code
  print *,"test L1B_BRC_DataStructure"

  call Init_L1B_BRC_DataStructure(L1B)
  call Allocate_L1B_BRC_DataStructure(L1B,&
       NF_Order=5_IntAul, N_meas=5, N_range_gates=24, first_brc=.true., &
       NumFreqStepsMRC=7, NumFreqStepsRRC=5, error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Allocate_L1B_BDR_DataStructure")
  print *,"BRC structure is initialised"

  call Print_L1B_Geoloc_ADS(L1B%Geoloc_ADS, prefix="L1B%Geoloc_ADS",&
                            PrintAll=.false., error_flag=error_flag)
  !IF (error_flag .ne. no_error) &
  !     call program_abort(error_flag,"Print_L1B_Geoloc_ADS")

  ! ignore the error reported by the above call, caused by passing
  ! it a nullified pointer
  error_flag = no_error

  call Print_L1B_PCD_ADS(L1B%PCD_ADS, &
                         prefix="L1B%PCD_ADS", PrintAll=.false., &
                         error_flag=error_flag)
  !IF (error_flag .ne. no_error) &
  !     call program_abort(error_flag,"Print_L1B_PCD_ADS")

  ! ignore the error reported by the above call, caused by passing
  ! it a nullified pointer
  error_flag = no_error

  call Print_L1B_GWD_ADS(L1B%GWD_ADS, prefix="L1B%GWD_ADS",&
                         PrintAll=.false., error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Print_L1B_GWD_ADS")

  call Print_L1B_US_MDS(L1B%US_MDS, prefix="L1B%US_MDS",&
                        PrintAll=.false., error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Print_L1B_US_MDS")

!  call Print_L1B_WV_MDS(L1B%WV_MDS)
!  IF (error_flag .ne. no_error) &
!         call program_abort(error_flag,"Print_L1B_WV_MDS")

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
