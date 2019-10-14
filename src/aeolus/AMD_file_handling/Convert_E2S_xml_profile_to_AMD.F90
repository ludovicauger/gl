program Convert_E2S_xml_profile_to_AMD
  !  #[ documentation
  !
  ! a little tool to convert E2S atmosphereProfileParameters.xml
  ! files to AUX_MET files.
  ! (mainly for testing purposes inside the L2B team)
  !
  ! Written by:  J. de Kloe, KNMI
  !
  ! Modifications:
  ! 14-Sep-2016 J. de Kloe  initial version
  ! 17-Nov-2016 J. de Kloe  add some simple commandline handling
  ! 20-Jun-2017 J. de Kloe  fix memory leak
  !
  !  #]
  !  #[ imported modules
  USE AuxiliaryModule, only: InitAuxiliaryModule, Init_Profile, &
       profile_type, RawProfile_to_AMD_DataStructure, DeallocAuxiliaryData, &
       Delete_Profile
  USE AMD_DataStructure, only: AMD_HDR_DataType, AMD_BRC_DataType, &
       Init_AMD_HDR_DataStructure, Init_AMD_BRC_DataStructure, &
       Delete_AMD_HDR_DataStructure, Delete_AMD_BRC_DataStructure,&
       Handle_AMDHeaders
  !       Print_AMD_HDR_DataStructure,  Print_AMD_BRC_DataStructure
  USE AMD_Geoloc_ADS, only: Init_AMD_Geoloc_ADS
  USE AMD_Met_MDS, only: Init_AMD_Met_MDS
  USE WriteAMDdata, only: InitWriteAMDfileModule, WriteAMDfile
  USE ee_cfi_datatypes, only: FAdoxy, GetFAdoxy_from_xml_tree, &
       missing_indicator_FAdoxy, IntAl, IntAus, &
       DateTimeType, SetDateTime
  use xml_module, only: xml_node_type, max_str_len, xml_node_get_string, &
       xml_check_node_exists, &
       Init_XML, xml_load_file, xml_tree_print, delete_xml_tree
  USE Logging, only: Init_Logging, logmsg, log_info, program_abort, &
       resetFatalErrorOccurredFlag
  USE ErrorHandler, only: no_error, error_programming, error_allocate
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  !  #]
  !  #[ variables
  implicit none
  
  ! variables
  character(len=256)           :: filename!, filename_without_path, path
  integer                      :: error_flag, AllocStatus
  integer                      :: i, num_profiles
  integer                      :: nlevels_nadir, nlevels_offnadir
  TYPE(profile_type) :: profile
  !TYPE(profile_type), dimension(:), pointer :: profiles

  TYPE(AMD_HDR_DataType)                            :: AMD_Headers
  TYPE(AMD_BRC_DataType), dimension(:), allocatable :: AMD
  logical :: fill_off_nadir_flag
  TYPE(DateTimeType) :: ProfileDateTime ! struct(YYYY,MM,DD)
  TYPE(DateTimeType) :: ProfileDateTimeStart ! struct(YYYY,MM,DD)
  TYPE(DateTimeType) :: ProfileDateTimeStop ! struct(YYYY,MM,DD)
  integer            :: nr_of_arguments
  !  #]
  !  #[ main program
  call InitAuxiliaryModule(error_flag=error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitAuxiliaryModule")

  call InitWriteAMDfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitWriteAMDfileModule()")

  filename(:) = ' '
  nr_of_arguments = iargc_aeolus()
  if (nr_of_arguments .ne. 1) then
     print *,"ERROR: this program expects the filename of the profile"
     print *,"to be converted as commandline argument."
     stop 1
  end if
  call getarg_aeolus(1, filename)
  
  call SetDateTime(ProfileDateTimeStart,2016,01,02,03,04,0.0_FAdoxy)
  call SetDateTime(ProfileDateTime,2016,01,02,03,04,05.678_FAdoxy)
  call SetDateTime(ProfileDateTimeStop,2016,01,02,03,04,59.999_FAdoxy)
  
  ! TODO: add some commandline handling to set the filename
  ! (see example in ConvertKnmiAscToAMD.F90)
  
  !filename = "./01_atmosphereProfileParameters.xml"
  !filename = "../input_data/e2sv307_tds/01_atmosphereProfileParameters.xml"
  !filename = "/nobackup/users/kloedej/temp_ectrans/"//&
  !     "L2BP_Datapack_and_Installtest/installtest_files/input_data/"//&
  !     "e2sv307_tds/01_atmosphereProfileParameters.xml"
  !call Split_path_and_filename(filename,path,filename_without_path)

  ! need to load a file list if we wish to get more profiles in the AMD
  num_profiles = 1
  
  allocate(AMD(num_profiles),stat=AllocStatus)
  IF (AllocStatus .ne. 0) &
       call program_abort(error_allocate, "Convert_E2S_xml_profile_to_AMD")
  
  call conv_e2s_atm_prof_xml_to_prof(filename, profile, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag, "convert_e2s_atm_prof_xml_to_profile")

  i = 1
  
  call Init_AMD_BRC_DataStructure(AMD(i), profile%nlevels, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_AMD_BRC_DataStructure")
  
  ! note that the amd_geoloc_ads has to be initialised for both
  ! nadir and off-nadir, even if you just use one of them.
  ! The not used one will just contain missing values.
  call Init_AMD_Geoloc_ADS(AMD(i)%Geoloc_ADS_off_nadir)
  call Init_AMD_Geoloc_ADS(AMD(i)%Geoloc_ADS_nadir)

  ! note that the amd_met_ads has to be initialised for both
  ! nadir and off-nadir, even if you just use one of them.
  ! The not used one will just contain missing values for the
  ! surface elements, and a nullified pointer to the list of layers.
  
  nlevels_nadir = 0
  call Init_AMD_Met_MDS(AMD(i)%Met_MDS_nadir, &
                        nlevels_nadir, error_flag)
  if (error_flag .ne. no_error) &
       call Program_Abort(error_flag,"Init_AMD_Met_MDS")

  nlevels_offnadir = profile%nlevels
  
  call Init_AMD_Met_MDS(AMD(i)%Met_MDS_off_nadir, &
                        nlevels_offnadir, error_flag)
  if (error_flag .ne. no_error) &
       call Program_Abort(error_flag,"Init_AMD_Met_MDS")

  fill_off_nadir_flag=.true.
  call RawProfile_to_AMD_DataStructure(fill_off_nadir_flag, profile,&
                                       AMD(i), error_flag)

  ! note: the E2S xml files do not contain any geolocation
  !       so we may need to pass some fake values to get things working
  AMD(i)%Geoloc_ADS_off_nadir%DateTime     = ProfileDateTime
  AMD(i)%Geoloc_ADS_off_nadir%Latitude     = 0_IntAl ! lat [10^-6 degN]
  AMD(i)%Geoloc_ADS_off_nadir%Longitude    = 0_IntAl ! lon [10^-6 degE]
  AMD(i)%Geoloc_ADS_off_nadir%geoid_height = 0_IntAl ! [cm]
  
  ! Handle Headers
  print *,'ConvertKnmiAscToAmd: initializing AMD_Headers'
  call Init_AMD_HDR_DataStructure(AMD_Headers, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_AMD_HDR_DataStructure")

  call Handle_AMDHeaders(AMD_Headers, error_flag, &
       '0001',                      & ! Baseline
       int(profile%nlevels,IntAus), & ! Num_of_Model_Layers
       int(num_profiles, IntAl),    & ! Num_Records_in_DS1 (offnadir)
       0_IntAl,                     & ! Num_Records_in_DS2 (nadir)
       int(num_profiles, IntAl),    & ! Num_Avail_L1B_Obs
       0_IntAl,                     & ! Num_Missing_L1B_Obs
       int(num_profiles, IntAl),    & ! Num_Computed_Locations
       switch_init=.true., &
       ForceDateTimeStart     = ProfileDateTimeStart,     &
       ForceDateTimeStop      = ProfileDateTimeStop)

  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Handle_AMDHeaders")
  print *,'Convert_E2S_xml_profile_to_AMD: initialized AMD_Headers'

  ! Write AMD DataStructure to EE file
  print *,'Convert_E2S_xml_profile_to_AMD: calling WriteAMDfile'
  call WriteAMDfile(num_profiles, AMD_Headers, AMD, error_flag)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"WriteAMDfile")

  ! clean the used memory
  DO i=1,size(AMD)
     call Delete_AMD_BRC_DataStructure(AMD(i))
  END DO
  deallocate(AMD)
  call Delete_AMD_HDR_DataStructure(AMD_Headers)

  !call DeallocAuxiliaryData(profiles) 

  call Delete_Profile(profile)
  
  call logmsg(log_info,"conversion finished")
  !  #]
contains
  !---------------
  subroutine conv_e2s_atm_prof_xml_to_prof(filename, profile, error_flag)
    !  #[ convert an E2S xml file to a profile struct
    character(len=*),   intent(in)  :: filename
    TYPE(profile_type), intent(out) :: profile
    integer,            intent(out) :: error_flag

    ! local variables
    TYPE(xml_node_type), pointer :: xml_tree
    character(len=max_str_len)   :: path, this_path
    !character(len=max_str_len)   :: node_value
    character(len=50)            :: level_text
    integer                      :: num_levels, level
    real(FAdoxy)                 :: rvalue
    logical                      :: node_exists
    
    nullify(xml_tree)
    call xml_load_file(filename, xml_tree, error_flag)
    if (error_flag .ne. no_error) return

    level = 1
    profile_scan: do
       !  #[ scan xml file to get num_levels
       write(level_text, *, err=999) level
       path = "/atmosphereProfileParameters/profileData["//&
            trim(adjustl(level_text))//"]"
       
       this_path = trim(path)//"/altitude"
       !node_value(:) = ' '
       call xml_check_node_exists(xml_tree, this_path, node_exists, &
                                  error_flag)
       if (error_flag .ne. no_error) return

       if (.not. node_exists) exit profile_scan
       
       level = level + 1
       !  #]
    end do profile_scan
    num_levels = level - 1
    print *,"this xml file contains ", num_levels, "levels"

    call Init_Profile(profile, num_levels, error_flag)
    if (error_flag .ne. no_error) return

    ! no values available to fill these
    !profile%lat
    !profile%lon
    !profile%datetime
    
    ! the actual work
    profile_loop: do level = 1, num_levels
       !  #[ scan xml file to get num_levels
       write(level_text, *, err=999) level
       path = "/atmosphereProfileParameters/profileData["//&
            trim(adjustl(level_text))//"]"
       
       this_path = trim(path)//"/altitude"
       call GetFAdoxy_from_xml_tree(xml_tree, this_path, rvalue, error_flag)
       if (error_flag .ne. no_error) return
       profile%z(level) = rvalue*1000 ! convert [km] to [m]

       this_path = trim(path)//"/pressure"
       call GetFAdoxy_from_xml_tree(xml_tree, this_path, rvalue, error_flag)
       if (error_flag .ne. no_error) return
       profile%P_nom(level) = rvalue*100 ! convetr [hPa] to [Pa]

       this_path = trim(path)//"/temperature"
       call GetFAdoxy_from_xml_tree(xml_tree, this_path, rvalue, error_flag)
       if (error_flag .ne. no_error) return
       profile%T_nom(level) = rvalue+273.15_FAdoxy ! convert [C] to [K]
       
       this_path = trim(path)//"/hlosWindVelocity"
       call GetFAdoxy_from_xml_tree(xml_tree, this_path, rvalue, error_flag)
       if (error_flag .ne. no_error) return

       ! store the HLOSD velocity in the u component
       profile%u(level) = rvalue ! [m/s]
       profile%v(level) = missing_indicator_FAdoxy
       
       ! these 4 items from the xml file cannot be stored in the AUX_MET file
       !this_path = trim(path)//"/molExtinction"
       !this_path = trim(path)//"/molBackscatter"
       !this_path = trim(path)//"/aerExtinction"
       !this_path = trim(path)//"/aerBackscatter"

       ! we have no data to fill the next 11 items in the AMD file
       !profile%z_base(level) = 
       !profile%z_top(level) = 
       !profile%P_base(level) = 
       !profile%P_top(level) = 
       !profile%err_T(level) =
       !profile%rh(level) =
       !profile%err_rh(level) =
       !profile%q(level) =
       !profile%cc(level) =
       !profile%clwc(level) =
       !profile%ciwc(level) =
       
       !  #]
    end do profile_loop
    
    ! take items from level 1 to be surface level items
    profile%us      = profile%u(1)
    profile%vs      = profile%v(1)
    profile%ps      = profile%P_nom(1)
    !profile%err_ps  = missing_indicator_real
    profile%zs      = profile%z(1)
    
    call delete_xml_tree(xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    return

999 print *,"ERROR: could not convert level index to string: ", level
    error_flag = error_programming
    return
  
  end subroutine conv_e2s_atm_prof_xml_to_prof
    !  #]
  !---------------
end program Convert_E2S_xml_profile_to_AMD
