program TestLiteDataModule
  !  #[ Description:
  !     A test program for the LiteDataModule module
  !   
  !     created:     17-11-2005, by: J. de Kloe, KNMI
  !
  !     Modifications:
  !     12-May-2006 D. Tan       Null use of ParKind1 module
  !     20-Jul-2006 J. de Kloe   added test for Get_Nr_available_BRCs()
  !     05-Oct-2006 J. de Kloe   adapted to the new WorkingData structure
  !     03-Nov-2006 J. de Kloe   added call to AddDummyLatLonData()
  !                              and testprint for DateTime
  !     16-Jan-2008 J. de Kloe   phase out integer kind i_
  !     23-Oct-2008 J. de Kloe   adapted to changed InitWorkingdata call
  !     01-Sep-2011 J. de Kloe   adapted to interface changes
  !     01-Dec-2011 J. de Kloe   adapted to changes in workingdata
  !     04-Jan-2012 J. de Kloe   adapted to changes in workingdata
  !     26-Jan-2012 J. de Kloe   adapted to changes in workingdata
  !     02-Nov-2012 J. de Kloe   remove unused use imports
  !
  !  #]
  !  #[ Modules used:
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE LiteDataModule, only: Fill_WorkingData_with_Lite_Data,&
                            Get_Nr_available_BRCs, AddDummyLatLonData
  USE MolScat, only: InitMolScatModule, get_ref_mol_scat
  ! a routine to define the globally used L2B data struct
  USE Working_DataStructure, only: WorkingDataType, &
       InitWorkingData, DeleteWorkingData, AllocateMeasLevelData
  USE EE_CFI_Datatypes, only: maxlen_datetime_kvt,construct_kvt_datetime
  !                           IntAus, 
  ! support modules
!  USE VerbosityControl, only: VerbosityError, VerbosityWarn, VerbosityReport
  USE numerics, only: r8_
  USE ErrorHandler, only: no_error !, error_allocate
  USE logging, only: program_abort
  USE AeolusConstants, only: N_range_gates

  !  #]
  !  #[ Parameter/Variable/Type declarations

  implicit none
  character(len=256) :: filename
  integer            :: error_flag
  integer            :: nr_BRCs_available
  integer            :: read_which_BRC
  integer            :: m, r
  real(r8_)          :: alt_mid, beta_m
  character(len=maxlen_DateTime_KVT) :: txt_DateTime_KVT

  integer, parameter :: N_Meas             = 67

  ! a struct to hold all necessary data for the processor
  TYPE(WorkingDataType), save :: WorkingData

  !  #]
  !  #[ program code
  print *,"running testprogram: TestLiteDataModule"

  ! initialise the modules used by the program
  call InitWorkingData(WorkingData)

  call AllocateMeasLevelData(WorkingData, N_meas, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"AllocateMeasLevelData")

  call InitMolScatModule()

  filename = "backscatterdata.dat"

  print *,"testing subroutine: Get_Nr_available_BRCs"
  call Get_Nr_available_BRCs(filename,nr_BRCs_available,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Get_Nr_available_BRCs")
  print *,"nr_BRCs_available = ",nr_BRCs_available

  ! loop over all BRCs in the file
  print *,"testing subroutine: Fill_WorkingData_With_Lite_Data"
  read_which_BRC = 1
  call Fill_WorkingData_With_Lite_Data(WorkingData, filename, read_which_BRC, &
                                       nr_BRCs_available, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Fill_WorkingData_With_Lite_Data")

  print *,"Lite data was successfully read"

  call AddDummyLatLonData(WorkingData)
  print *,"Dummy latlon and datetime added"

  ! printing data for 1st and last Rayleigh measurement
  print *,"Printing molecular data (Rayleigh):"
  print *,"REALACC(6)"
  DO m=1,size(WorkingData%Meas_Level_Data),&
         size(WorkingData%Meas_Level_Data)-1
     txt_DateTime_KVT = &
          Construct_KVT_DateTime(WorkingData%Meas_Level_Data(m)%&
                                    meas_centroid_datetime)
     print *,"dummy Lite datetime Rayleigh = ",trim(txt_DateTime_KVT)," [UTC]"
     print *,"alt_bottom_from_geoid alt_top_from_geoid beta_m obs_signal"
     DO r=1,N_range_gates
        alt_mid = &
             0.5_r8_*(WorkingData%Meas_Level_Data(m)%&
                             RayleighMeas%RangeGate(r)%alt_bottom_from_geoid+&
                      WorkingData%Meas_Level_Data(m)%&
                             RayleighMeas%RangeGate(r)%alt_top_from_geoid   )
        beta_m = get_ref_mol_scat(alt_mid,two_digits_only=.true.)
        print "(1x,i5,5x,i5,1x,2(1x,es10.3E2))",&
             nint(WorkingData%Meas_Level_Data(m)%&
                         RayleighMeas%RangeGate(r)%alt_bottom_from_geoid),&
             nint(WorkingData%Meas_Level_Data(m)%&
                         RayleighMeas%RangeGate(r)%alt_top_from_geoid),&
             beta_m,&
             WorkingData%Meas_Level_Data(m)%&
                         RayleighMeas%RangeGate(r)%obs_signal_level
     END DO
  END DO
  print *,"ENDREALACC"

  ! printing data for 1st and last Mie measurement
  print *,"Printing Lite aerosol data (Mie):"
  print *,"REALACC(6)"
  DO m=1,size(WorkingData%Meas_Level_Data), &
         size(WorkingData%Meas_Level_Data)-1
     txt_DateTime_KVT = &
          Construct_KVT_DateTime(WorkingData%Meas_Level_Data(m)%&
                                        meas_centroid_datetime)
     print *,"dummy Lite datetime Mie = ",trim(txt_DateTime_KVT)," [UTC]"
     print *,"alt_bottom_from_geoid alt_top_from_geoid obs_signal"
     DO r=1,N_range_gates
        print "(1x,i5,5x,i5,2x,es10.3E2)",&
             nint(WorkingData%Meas_Level_Data(m)%&
                         MieMeas%RangeGate(r)%alt_bottom_from_geoid),&
             nint(WorkingData%Meas_Level_Data(m)%&
                         MieMeas%RangeGate(r)%alt_top_from_geoid),&
             WorkingData%Meas_Level_Data(m)%&
                         MieMeas%RangeGate(r)%obs_signal_level
     END DO
  END DO
  print *,"ENDREALACC"

  ! free allocated memory when done
  call DeleteWorkingData(WorkingData)

  !  #]
end program TestLiteDataModule
