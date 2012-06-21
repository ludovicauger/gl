program TestWriteAMDdata
  !  #[ Documentation
  !     a test program for the WriteAMDdata module
  !
  !     The program reads raw aux met data in ascii format
  !     and writes to EE-format.
  !
  !     written by: David Tan (ECMWF)
  !     created:    02-Feb-2006
  !
  !     Modifications:
  !     02-Feb-2006  D. Tan       Original version
  !     03-Feb-2006  D. Tan       Off_nadir datasets filled via convertor
  !     30-Mar-2006  D. Tan       Fill nadir datasets with copy of off-nadir.
  !     31-Mar-2006  D. Tan       Remove incorrect looping
  !     03-May-2006  J. de Kloe   Removed returns (these are not allowed 
  !                               in a main program)
  !     12-May-2006  D. Tan       Null use of ParKind1 module
  !     17-Aug-2006  P. Poli      Removed obsolete variables
  !     24-Apr-2007  J. de Kloe   phase out the SummaryVars code
  !     06-Jun-2007  P. Poli      changed num_BRC, added knmi_file,
  !                               num_knmi_profiles_to_skip_in, infile
  !                               added environment variables KNMINUMBRC,
  !                               INFILENOINC, KNMIFILENOINC
  !                               * if KNMINUMBRC is defined => sets the number of
  !                               BRCs to write and knmi_file is used for met data input
  !                               * if KNMINUMBRC is defined and INFILENOINC == 'yes' => the 1st
  !                               profile from infile is repeated for geolocation information
  !                               * if KNMINUMBRC is defined and KNMIFILENOINC == 'yes' => the 1st
  !                               profile from knmifile is repeated for met data information
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Numerics, only: i_, r_, r8_
  ! define the date and time types
  USE DateTimeMod, only: date_type, time_type, set_time, set_date
  ! define some parameters for verbosity control
  USE VerbosityControl, only: VerbosityError, VerbosityWarn, VerbosityReport
  ! define a module to handle errors and program aborts
  USE ErrorHandler, only: no_error, program_abort, error_allocate

  ! define a module to read ascii met data into a profile_type
  USE AuxiliaryModule, only: profile_type, GetAuxiliaryData, &
       TestPrintAuxiliaryData,        DeallocAuxiliaryData, &
       InitAuxiliaryModule, RawProfile_to_AMD_DataStructure

  USE EE_CFI_Datatypes, only: DateTimeType,SetDateTime

  ! define a module to hold the AMD_DataStructure
  USE AMD_DataStructure, only: AMD_DataType, Init_AMD_DataStructure, &
                               Delete_AMD_DataStructure, &
                               Print_AMD_DataStructure, &
                               Handle_AMDHeaders
  USE AMD_Geoloc_ADS,   only: Init_AMD_Geoloc_ADS
  USE AMD_Met_MDS,      only: Init_AMD_Met_MDS
  USE WriteAMDdata,     only: InitWriteAMDfileModule, WriteAMDfile

  !  #]
  !  #[ local variables and parameters

  implicit none

  ! Variables related to reading of ascii met file

!  integer(i_)        :: num_profiles_to_process  ! nr of profiles to process from in_file
! To do: make num_profiles_to_process a command line option

  integer(i_), parameter :: Num_model_layers         = 60
! To do: make num_model_layers a command line option, and pass to GetAuxiliaryData.

!  real(r_)           :: lat1, lon1 ! in degrees
!  TYPE(DateTimeType) :: datetime ! struct(YYYY,MM,DD)
!  real(r_)           :: lat2, lon2 ! in degrees
!  real(r8_)          :: timestep   ! in seconds
  integer(i_)        :: num_profiles_to_skip  ! nr of profiles to skip
  integer(i_)        :: nprofiles  ! nr of profiles read
  TYPE(profile_type), dimension(:), pointer :: profiles
  character(len=256) :: in_file ! filename to read aux data from

  ! Variables related to output EE file

  integer(i_)        :: error_flag, AllocStatus
  integer(i_)        :: i_output_profile  ! index for output profile
  ! P. Poli: modified this structure so that it can store several BRCs
  TYPE(AMD_DataType), dimension(:), allocatable :: AMD

  integer(i_)        :: iBRC, Num_BRC !, i_layer
  logical            :: fill_off_nadir_flag
  character(100)     :: env_knmi_Num_BRC, env_infilenoinc, env_knmifilenoinc
  !  #]
  !  #[ program code

  print *,"starting TestWriteAMDdata"

  !*** initialisations ***
  error_flag = no_error
  call InitWriteAMDfileModule(error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitWriteAMDfileModule()")

  call InitAuxiliaryModule(error_flag,ChoosenVerbosity=VerbosityError)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitAuxiliaryModule")

  env_knmi_Num_BRC(:)=' '
  call getenv('KNMINUMBRC',env_knmi_Num_BRC)
  if (env_knmi_Num_BRC /= '') then
     read (env_knmi_Num_BRC,*) Num_BRC
     print *,'TestWriteAMDdata: need to create ',Num_BRC,' BRCs'
  else
     Num_BRC=19
     print *,'TestWriteAMDdata: assuming ',Num_BRC,' BRCs'
     print *,'Set environment variable KNMINUMBRC if you want to change that number'
  endif

  allocate(AMD(Num_BRC),stat=AllocStatus)
  IF (AllocStatus .ne. 0) &
       call program_abort(error_allocate,"TestWriteAMDdata")

  BRC_loop: do iBRC=1,Num_BRC
     !  #[

     !print *,'TestWriteAMDdata: Processing BRC #',iBRC,' =============='

     call Init_AMD_DataStructure(AMD(iBRC), Num_Model_Layers, error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"Init_AMD_DataStructure")

     print *,'TestWriteAMDdata: initialized AMD(',iBRC,')'

     call Init_AMD_Geoloc_ADS(AMD(iBRC)%Geoloc_ADS_off_nadir, &
!                              Num_Model_Layers, &
                              error_flag)
     if (error_flag .ne. no_error) &
        call Program_Abort(error_flag,"Init_AMD_Geoloc_ADS")

     call Init_AMD_Geoloc_ADS(AMD(iBRC)%Geoloc_ADS_nadir, &
!                              Num_Model_Layers, &
                              error_flag)
     if (error_flag .ne. no_error) &
        call Program_Abort(error_flag,"Init_AMD_Geoloc_ADS")

     call Init_AMD_Met_MDS(AMD(iBRC)%Met_MDS_nadir, &
                              Num_Model_Layers, error_flag)
     if (error_flag .ne. no_error) &
        call Program_Abort(error_flag,"Init_AMD_Met_MDS")

     call Init_AMD_Met_MDS(AMD(iBRC)%Met_MDS_off_nadir, &
                              Num_Model_Layers, error_flag)
     if (error_flag .ne. no_error) &
        call Program_Abort(error_flag,"Init_AMD_Met_MDS")

!  call Print_AMD_DataStructure(AMD, error_flag)

  ! define some dummy testdata
  in_file = "./infile.dat"
!  lat1 = 55.0
!  lat2 = lat1 + 1.
!  lon1 = 5.0
!  lon2 = lon1 + 1.
!  ! date is 20041201 (see email David 18 Mar/7 june) 
!  call SetDateTime(datetime,2004,12,01,00,14,05.0_r8_)
!  timestep = 126. ! 2 minutes 6 seconds
!  ! Time range:  001405 (first profile) to 001611 (see email David 07-06-2005)

!  num_profiles_to_process = 19
!  num_profiles_to_process = 2 * Num_BRC - 1
! num_profiles_to_process should be an input from the command line

  num_profiles_to_skip = ( iBRC - 1 )

!  do num_profiles_to_skip = 0, ( num_profiles_to_process - 1 )

  env_infilenoinc(:)=' '
  call getenv('INFILENOINC',env_infilenoinc)
  env_knmifilenoinc(:)=' '
  call getenv('KNMIFILENOINC',env_knmifilenoinc)
  if (env_knmi_Num_BRC /= '') then
     if (env_infilenoinc == 'yes') then
        if (env_knmifilenoinc == 'yes') then
           print *,'TestWriteAMDdata: using geolocation from 1st infile profile and met data from 1st knmi profile'
           call GetAuxiliaryData( in_file,             & ! input
                                  0,                   & ! input
                                  nprofiles,profiles,  & ! output
                                  error_flag, &          ! output
                                  knmi_file='./knmi_file.asc', &
                                  num_knmi_profiles_to_skip_in=0)
        else
           print *,'TestWriteAMDdata: using geolocation from 1st infile profile and met data from knmi profiles'
           call GetAuxiliaryData( in_file,             & ! input
                                  0,                   & ! input
                                  nprofiles,profiles,  & ! output
                                  error_flag, &          ! output
                                  knmi_file='./knmi_file.asc', &
                                  num_knmi_profiles_to_skip_in=num_profiles_to_skip)
        endif
     else
        if (env_knmifilenoinc == 'yes') then
           print *,'TestWriteAMDdata: using geolocation from infile profiles and met data from 1st knmi profile'
           call GetAuxiliaryData( in_file,             & ! input
                                  num_profiles_to_skip,& ! input
                                  nprofiles,profiles,  & ! output
                                  error_flag, &          ! output
                                  knmi_file='./knmi_file.asc', &
                                  num_knmi_profiles_to_skip_in=0)
        else
           print *,'TestWriteAMDdata: using geolocation from infile profiles and met data from knmi profiles'
           call GetAuxiliaryData( in_file,             & ! input
                                  num_profiles_to_skip,& ! input
                                  nprofiles,profiles,  & ! output
                                  error_flag, &          ! output
                                  knmi_file='./knmi_file.asc', &
                                  num_knmi_profiles_to_skip_in=num_profiles_to_skip)
        endif
     endif
  else
     print *,'TestWriteAMDdata: using geolocation and met data from infile'
     call GetAuxiliaryData( in_file,             & ! input
                            num_profiles_to_skip,& ! input
                            nprofiles,profiles,  & ! output
                            error_flag)            ! output
  endif
     
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"get_auxiliary_data")
     
     ! print the result before conversion
     print *,"Pre-conversion result:"
     print *,"nprofiles = ",nprofiles
     call TestPrintAuxiliaryData(profiles(1))
     
     i_output_profile = num_profiles_to_skip+1
     print *,"i_output_profile = ",i_output_profile
     
     ! Transfer from raw profiles to AMD_DataStructure
     ! If AMD_DataStructure is an array for many profiles, then
     ! transfer should be to the i-th where i=(num_profiles_to_skip+1).
     
     fill_off_nadir_flag=.true.
     call RawProfile_to_AMD_DataStructure(fill_off_nadir_flag,profiles(1),AMD(iBRC),error_flag)
     fill_off_nadir_flag=.false.
     call RawProfile_to_AMD_DataStructure(fill_off_nadir_flag,profiles(1),AMD(iBRC),error_flag)
     
!
!    Activate the following if AMD can contain multiple profiles
!    call RawProfile_to_AMD_DataStructure(profiles(1),AMD(i_output_profile),error_flag)

!    Additional prints for debugging
!    print *,"convertor output:"
!    print *,"REALACC(6)"
!    print *,"profiles(1)%DateTime               = ", profiles(1)%DateTime
!    print *,"AMD%Geoloc_ADS_off_nadir%DateTime  = ", AMD%Geoloc_ADS_off_nadir%DateTime
!    print *,"profiles(1)%lat                    = ", profiles(1)%lat
!    print *,"AMD%Geoloc_ADS_off_nadir%Latitude  = ", AMD%Geoloc_ADS_off_nadir%Latitude
!    print *,"profiles(1)%lon                    = ", profiles(1)%lon
!    print *,"AMD%Geoloc_ADS_off_nadir%Longitude = ", AMD%Geoloc_ADS_off_nadir%Longitude
!    print *,""
!    print *,"profiles(1)%us                     = ", profiles(1)%us
!    print *,"AMD%Met_MDS_off_nadir%us           = ", AMD%Met_MDS_off_nadir%us
!    print *,"profiles(1)%vs                     = ", profiles(1)%vs
!    print *,"AMD%Met_MDS_off_nadir%vs           = ", AMD%Met_MDS_off_nadir%vs
!    print *,"profiles(1)%ps                     = ", profiles(1)%ps
!    print *,"AMD%Met_MDS_off_nadir%ps           = ", AMD%Met_MDS_off_nadir%ps
!    print *,"profiles(1)%err_ps                 = ", profiles(1)%err_ps
!    print *,"AMD%Met_MDS_off_nadir%err_ps       = ", AMD%Met_MDS_off_nadir%err_ps
!    print *,"profiles(1)%zs                     = ", profiles(1)%zs
!    print *,"AMD%Met_MDS_off_nadir%zs           = ", AMD%Met_MDS_off_nadir%zs
!
!    do i_layer = 1, size(AMD%Met_MDS_off_nadir%Met_Layer)
!      print *, "AMD%Met_MDS_off_nadir%Met_Layer(", i_layer, " )%Validity_Flag = ", AMD%Met_MDS_off_nadir%Met_Layer(i_layer)%Validity_Flag
!
!      print *, "profiles(1)%P_base(", i_layer, " )  = ", profiles%P_base(i_layer)
!      print *, "AMD%Met_MDS_off_nadir%Met_Layer(", i_layer, " )%pbase = ", AMD%Met_MDS_off_nadir%Met_Layer(i_layer)%pbase
!      print *, "profiles(1)%P_top (", i_layer, " )  = ", profiles%P_top(i_layer)
!      print *, "AMD%Met_MDS_off_nadir%Met_Layer(", i_layer, " )%ptop  = ", AMD%Met_MDS_off_nadir%Met_Layer(i_layer)%ptop
!      print *, "profiles(1)%P_nom (", i_layer, " )  = ", profiles%P_nom(i_layer)
!      print *, "AMD%Met_MDS_off_nadir%Met_Layer(", i_layer, " )%pnom  = ", AMD%Met_MDS_off_nadir%Met_Layer(i_layer)%pnom
!
!      print *, "profiles(1)%zbase (", i_layer, " )   = ", profiles%z_base(i_layer)
!      print *, "AMD%Met_MDS_off_nadir%Met_Layer(", i_layer, " )%zbase = ", AMD%Met_MDS_off_nadir%Met_Layer(i_layer)%zbase
!      print *, "profiles(1)%ztop  (", i_layer, " )   = ", profiles%z_top(i_layer)
!      print *, "AMD%Met_MDS_off_nadir%Met_Layer(", i_layer, " )%ztop  = ", AMD%Met_MDS_off_nadir%Met_Layer(i_layer)%ztop
!      print *, "profiles(1)%znom  (", i_layer, " )   = ", profiles%z(i_layer)
!      print *, "AMD%Met_MDS_off_nadir%Met_Layer(", i_layer, " )%znom  = ", AMD%Met_MDS_off_nadir%Met_Layer(i_layer)%znom
!
!      print *, "profiles(1)%T_nom (", i_layer, " )  = ", profiles%T_nom(i_layer)
!      print *, "AMD%Met_MDS_off_nadir%Met_Layer(", i_layer, " )%T     = ", AMD%Met_MDS_off_nadir%Met_Layer(i_layer)%T
!      print *, "profiles(1)%err_T (", i_layer, " )  = ", profiles%err_T(i_layer)
!      print *, "AMD%Met_MDS_off_nadir%Met_Layer(", i_layer, " )%err_T = ", AMD%Met_MDS_off_nadir%Met_Layer(i_layer)%err_T
!
!      print *, "profiles(1)%u     (", i_layer, " )  = ", profiles%u(i_layer)
!      print *, "AMD%Met_MDS_off_nadir%Met_Layer(", i_layer, " )%u     = ", AMD%Met_MDS_off_nadir%Met_Layer(i_layer)%u
!      print *, "profiles(1)%v     (", i_layer, " )  = ", profiles%v(i_layer)
!      print *, "AMD%Met_MDS_off_nadir%Met_Layer(", i_layer, " )%v     = ", AMD%Met_MDS_off_nadir%Met_Layer(i_layer)%v
!
!      print *, "profiles(1)%rh    (", i_layer, " )   = ", profiles%rh(i_layer)
!      print *, "AMD%Met_MDS_off_nadir%Met_Layer(", i_layer, " )%rh    = ", AMD%Met_MDS_off_nadir%Met_Layer(i_layer)%rh
!      print *, "profiles(1)%err_rh(", i_layer, " )   = ", profiles%err_rh(i_layer)
!      print *, "AMD%Met_MDS_off_nadir%Met_Layer(", i_layer, " )%err_rh= ", AMD%Met_MDS_off_nadir%Met_Layer(i_layer)%err_rh
!      print *, "profiles(1)%q     (", i_layer, " )   = ", profiles%q(i_layer)
!      print *, "AMD%Met_MDS_off_nadir%Met_Layer(", i_layer, " )%q     = ", AMD%Met_MDS_off_nadir%Met_Layer(i_layer)%q
!      print *, "profiles(1)%cc    (", i_layer, " )   = ", profiles%cc(i_layer)
!      print *, "AMD%Met_MDS_off_nadir%Met_Layer(", i_layer, " )%cc    = ", AMD%Met_MDS_off_nadir%Met_Layer(i_layer)%cc
!      print *, "profiles(1)%clwc  (", i_layer, " )   = ", profiles%clwc(i_layer)
!      print *, "AMD%Met_MDS_off_nadir%Met_Layer(", i_layer, " )%clwc  = ", AMD%Met_MDS_off_nadir%Met_Layer(i_layer)%clwc
!      print *, "profiles(1)%ciwc    (", i_layer, " )   = ", profiles%ciwc(i_layer)
!      print *, "AMD%Met_MDS_off_nadir%Met_Layer(", i_layer, " )%ciwc    = ", AMD%Met_MDS_off_nadir%Met_Layer(i_layer)%ciwc
!    end do ! layer
!
!    print *,"ENDREALACC"

     ! Print after conversion has been applied
     print *,"Post-conversion result:"
     call Print_AMD_DataStructure(AMD(iBRC), error_flag)
     IF (error_flag .ne. no_error) &
          & call program_abort(error_flag,"Print_AMD_DataStructure")
     ! allow errors in the printing routine for now ...
     !error_flag = no_error
     
     ! free allocated memory when done
     nprofiles = nprofiles + 1 ! change it to test the check on nprofiles
     
     !  print *,"first deallocation call"
     call DeallocAuxiliaryData(profiles)
     !
     !  print *,"second deallocation call"
     !  ! call it again to test the robustness
     !  call DeallocAuxiliaryData(profiles,error_flag)
!  enddo ! num_profiles_to_skip
  
  ! Handle Headers
  ! (should not be done inside the profile loop !
  IF (iBRC .eq. 1) THEN
     print *,'TestWriteAMDdata: initializing AMD(1) headers'
     call InitWriteAMDfileModule(error_flag)
     IF (error_flag .ne. no_error) &
          & call program_abort(error_flag,"InitWriteAMDfile")
     call Handle_AMDHeaders(AMD(1), AMD(1), &
          error_flag, &
          60, 1, 1, 1, 1, 1, &
          switch_init=.true.)
     IF (error_flag .ne. no_error) &
          & call program_abort(error_flag,"Handle_AMDHeaders")
     print *,'TestWriteAMDdata: initialized AMD(1) Headers'
  ELSE
    print *,'TestWriteAMDdata: updating AMD(1) Headers after BRC #',iBRC
    call Handle_AMDHeaders(AMD(1), AMD(iBRC), &
         error_flag, &
         60, 1, 1, 1, 1, 1, &
         switch_update=.true.)
    IF (error_flag .ne. no_error) &
         & call program_abort(error_flag,"Handle_AMDHeaders")
    print *,'TestWriteAMDdata: updated AMD(1) Headers'
  ENDIF

  !  #]
  end do BRC_loop ! iBRC

  ! Write AMD DataStructure to EE file

  print *,'TestWriteAMDdata: finished processing BRCs'
  print *,'=========================================='

  print *,'TestWriteAMDdata: calling WriteAMDfile'
  call WriteAMDfile(Num_BRC, AMD, error_flag)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"WriteAMDfile")

  ! clean the used memory
  DO iBRC=1,size(AMD)
     call Delete_AMD_DataStructure(AMD(iBRC))
  END DO
  deallocate(AMD)

  !  #]
end program TestWriteAMDdata
