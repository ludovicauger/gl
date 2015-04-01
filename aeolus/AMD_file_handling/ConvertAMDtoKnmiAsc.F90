program ConvertAMDtoKnmiAsc
  !  #[ Documentation
  !     a program to convert meteo fles in the Earth Explorer AuxMet format,
  !     to the KNMI ASCII format
  !
  !  written by: J. de Kloe (KNMI)
  !  created:    05-Sep-2013
  !
  !  Modifications:
  !  05-Sep-2013  J. de Kloe  Initial prototype version
  !  11-Sep-2013  J. de Kloe  first working version
  !  13-Nov-2013  M. Rennie   Calculate molecular scattering
  !  19-Nov-2013  M. Rennie   Calculate cloud extinction and scattering
  !  15-Jan-2015  J. de Kloe  initialise MolScat only once
  !  17-Feb-2014  J. de Kloe  call Delete_AMD_HDR_DataStructure
  !                           to prevent memory allocation warnings in g95
  !  27-Feb-2014  J. de Kloe  adapt to changes in DirectBinary module
  !  02-May-2014  J. de Kloe  fix rounding issues in output ascii file
  !
  !  #]
  !  #[ Modules used

  USE AMD_DataStructure, only: AMD_HDR_DataType, &
                               AMD_BRC_DataType, &
                               Init_AMD_HDR_DataStructure, &
                               Init_AMD_BRC_DataStructure, &
                               Delete_AMD_HDR_DataStructure, &
                               Delete_AMD_BRC_DataStructure, &
                               Print_AMD_HDR_DataStructure, &
                               Print_AMD_BRC_DataStructure
  USE ReadAMDdata, only: ReadAMDfile, InitReadAMDfileModule
  USE write_knmi_ascii_data, only: Open_KNMI_ASCII_data_file, &
       close_KNMI_ASCII_data_file, Add_SurfaceItems, Add_ProfileItems, &
       above_sea !, above_land, above_ice !, print_definitions
  USE EE_CFI_Datatypes, only: IntAus, GetIntAus, &
       IntAl, GetIntAl, FAdoxy, Get_Date_from_DateTime, Get_Time_from_DateTime
  USE amd_met_mds, only: AMD_Met_Layer_type, AMD_Met_MDS_type
  USE amd_geoloc_ads, only: AMD_Geoloc_ADS_type
  

  ! support modules
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE VerbosityControl, only: VerbosityError
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE ErrorHandler, only: no_error, error_cmdline_options, &
                          request_program_to_stop !, error_allocate
  USE Logging, only: program_abort
  USE DateTimeMod, only: time_type, date_type, get_current_date_time, &
                         date2string_sep, time2string_sep
  USE MolScat, only: calc_molecular_backscatter3, InitMolScatModule, &
                     calc_cloud_extinction
  USE numerics, only: r8_
  !  #]
  !  #[ local variables and parameters

  implicit none
  TYPE(AMD_HDR_DataType) :: AMD_Headers
  TYPE(AMD_BRC_DataType) :: AMD_nadir
  TYPE(AMD_BRC_DataType) :: AMD_offnadir
  
  integer            :: error_flag
  integer            :: nr_of_arguments, current_argument_nr
  character(len=256) :: current_argument
  character(len=256) :: amd_file, knmi_file
  character(len=256) :: scene_description
  character(len=256) :: creation_date_time
  character(len=256) :: creator
  character(len=256) :: purpose
  character(len=256) :: origin_of_atm_data
  character(len=256) :: origin_of_backsc_data
  integer :: nr_of_profiles, ilayer
  integer :: nr_of_height_steps
  type(time_type) :: time
  type(date_type) :: date
  integer         :: iDSR !,AllocStatus
  integer(IntAl)  :: num_AMD_DSR1, num_AMD_DSR2
  integer(IntAus) :: Num_model_layers
  logical         :: export_nadir_profiles
  logical         :: export_offnadir_profiles
  !  #]
  !  #[ program code
  
  print *,"starting ConvertAMDtoKnmiAsc"

  !*** initialisations ***
  error_flag = no_error
  amd_file = 'undefined'
  knmi_file = 'knmi_file.asc'
  export_nadir_profiles    = .true.
  export_offnadir_profiles = .true.

  ! init the MolScat module
  call InitMolScatModule

  call Init_AMD_HDR_DataStructure(AMD_Headers, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_AMD_HDR_DataStructure")  

  call InitReadAMDfileModule(error_flag=error_flag,&
                             ChoosenVerbosity=VerbosityError)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadAMDfileModule")

  ! handle commandline arguments
  nr_of_arguments = iargc_aeolus()
  current_argument_nr = 0
  argloop: DO WHILE (current_argument_nr .lt. nr_of_arguments)
     !  #[ process the given commandline arguments
     current_argument_nr = current_argument_nr+1
     call getarg_aeolus(current_argument_nr,current_argument)
     SELECT CASE (trim(current_argument))
     CASE("-f","--inputfile")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"filename is missing after "//&
                trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,amd_file)
        print *,'setting input file to: '//trim(amd_file)
        !  #]
     CASE("-o","--outputfile")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"filename is missing after "//&
                trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,knmi_file)
        print *,'setting output file to: '//trim(knmi_file)
        !  #]
     CASE("-1","--export-only-nadir-profiles")
        !  #[
        export_nadir_profiles    = .true.
        export_offnadir_profiles = .false.
        !  #]
     CASE("-2","--export-only-offnadir-profiles")
        !  #[
        export_nadir_profiles    = .false.
        export_offnadir_profiles = .true.
        !  #]
     CASE("-a","--export-both-nadir-and-offnadir-profiles")
        !  #[
        export_nadir_profiles    = .true.
        export_offnadir_profiles = .true.
        !  #]
     CASE("-h","--help")
        !  #[
        CALL Print_Usage
        call program_abort(request_program_to_stop,"ConvertAMDtoKnmiAsc")
        !  #]
     CASE DEFAULT
        !  #[
        
        print *,"============================================"
        print *,"unrecognised commandline option: ",trim(current_argument)
        IF (current_argument(1:1) .ne. '-') THEN
           print *,"This argument does not start with: -"
           print *,"Maybe you forgot the - character to indicate that this"
           print *,"is an option, or maybe you supplied the wrong number"
           print *,"of items to an option."
        END IF
        print *,"============================================"
        goto 999
        
        !  #]
     END SELECT
     !  #]
  END DO argloop

  ! sanity check
  if (trim(amd_file) .eq. 'undefined') then
     print *,""
     print *,"It seems you forgot to specify an input file!"
     print *,""
     call Print_Usage
     call program_abort(error_cmdline_options,"ConvertAMDtoKnmiAsc")
  end if

  print *,'Selected export options:'
  if (export_nadir_profiles) then
     print *,"export_nadir_profiles    = True"
  else
     print *,"export_nadir_profiles    = False"
  end if
  if (export_offnadir_profiles) then
     print *,"export_offnadir_profiles = True"
  else
     print *,"export_offnadir_profiles = False"
  end if

  ! load the EE_CFI formatted AMD file
  
  ! loading the AMD headers
    
  ! read the header only from AUX_MET file in EE-format
  ! to extract the nr of available profiles
  call ReadAMDfile(AMD_Headers, amd_file, error_flag, &
                  ReadHeaders=.true.)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"ReadAMDfile headers")
  
  ! get the nr of off-nadir profiles in this file
  call GetIntAl(AMD_Headers%SPH%Num_Records_in_DS1,num_AMD_DSR1,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"GetIntAl 1")
  
  ! get the nr of nadir profiles in this file
  call GetIntAl(AMD_Headers%SPH%Num_Records_in_DS2,num_AMD_DSR2,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"GetIntAl 2")

  call GetIntAus(AMD_Headers%SPH%Num_of_Model_Layers,Num_model_layers,&
                 error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"GetIntAus")
 
  print *,"nr of off-nadir profiles in this file: num_AMD_DSR1 = ",num_AMD_DSR1
  print *,"nr of nadir profiles in this file: num_AMD_DSR2 = ",num_AMD_DSR2
  print *,"nr of model layers in this file: Num_model_layers = ",&
       Num_model_layers

  nr_of_profiles = 0
  if (export_nadir_profiles) then
     nr_of_profiles = nr_of_profiles + num_AMD_DSR2
  end if
  if (export_offnadir_profiles) then
     nr_of_profiles = nr_of_profiles + num_AMD_DSR1
  end if

  ! collect some inputs needed for KNMI ASCII file header
  call get_current_date_time(date, time, use_UTC=.true.)
  scene_description     = 'not yet defined' ! could be an input
  creation_date_time    = date2string_sep(date,'-')//' '//&
                          time2string_sep(time,':')
  creator               = 'ConvertAMDtoKnmiAsc conversion tool'
  purpose               = '[not defined]' ! could be an input
  origin_of_atm_data    = 'AuxMet file: '//trim(amd_file)
  origin_of_backsc_data = '[no backscatter data used]'
  nr_of_height_steps    = Num_model_layers ! dummy

  ! open the KNMI ASCII output file
  call Open_KNMI_ASCII_data_file(knmi_file, scene_description, &
       creation_date_time, creator, purpose, origin_of_atm_data, &
       origin_of_backsc_data, nr_of_profiles, nr_of_height_steps, error_flag)
   IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Open_KNMI_ASCII_data_file")

  ! note that each AMD structure actually may hold 2 profiles,
  ! one for off-nadir and one for nadir. However, in the code below, 
  ! the data is read, exported to ascii and deleted again in each iteration
  ! of both DO loops, so this will never happen.

  IF (export_offnadir_profiles) THEN
     !  #[ export off-nadir data
     DO iDSR=1,num_AMD_DSR1
        ! init this AMD DSR
        call Init_AMD_BRC_DataStructure(AMD_offnadir, 0, error_flag)
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"Init_AMD_BRC_DataStructure")  
     
        ! read this AMD DSR from the off-nadir dataset
        call ReadAMDfile(AMD_Headers, amd_file, error_flag, &
                         AMD = AMD_offnadir,         &
                         Which_DSR = iDSR,           &
                         ReadHeaders=.false.,        &
                         ReadGeoloc_offnadir=.true., &
                         ReadGeoloc_nadir=.false.,   & 
                         ReadMet_offnadir=.true.,    &
                         ReadMet_nadir=.false.        )
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"ReadAMDfile off-nadir")

        ! write to KNMI ASCII format
        call add_surface_data(AMD_offnadir%Geoloc_ADS_off_nadir, &
                              AMD_offnadir%Met_MDS_off_nadir, &
                              error_flag)
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"add_surface_data")

        ! copy in reverse order since AMD files seem to have highest layer
        ! first while KNMI files usually have the lowest layer first
        DO ilayer=Num_model_layers,1,-1
           call add_profile_layer(AMD_offnadir%Met_MDS_off_nadir%&
                                  Met_Layer(ilayer), error_flag)
           IF (error_flag .ne. no_error) &
                call program_abort(error_flag,"add_profile_layer")
        END DO
        
        call Delete_AMD_BRC_DataStructure(AMD_offnadir)

     END DO
     !  #]
  END IF

  IF (export_nadir_profiles) THEN
     !  #[ export nadir data
     DO iDSR=1,num_AMD_DSR2
        ! init this AMD DSR
        call Init_AMD_BRC_DataStructure(AMD_nadir, 0, error_flag)
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"Init_AMD_BRC_DataStructure")  
        ! read this AMD DSR from the nadir dataset
        call ReadAMDfile(AMD_Headers, amd_file, error_flag, &
                         AMD = AMD_nadir,             &
                         Which_DSR = iDSR,            &
                         ReadHeaders=.false.,         &
                         ReadGeoloc_offnadir=.false., &
                         ReadGeoloc_nadir=.true.,     & 
                         ReadMet_offnadir=.false.,    &
                         ReadMet_nadir=.true.          )
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"ReadAMDfile nadir")

        ! TODO: write to KNMI ASCII format
        ! write to KNMI ASCII format
        call add_surface_data(AMD_nadir%Geoloc_ADS_nadir, &
                              AMD_nadir%Met_MDS_nadir, &
                              error_flag)
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"add_surface_data")

        ! copy in reverse order since AMD files seem to have highest layer
        ! first while KNMI files usually have the lowest layer first
        DO ilayer=Num_model_layers,1,-1
           call add_profile_layer(AMD_nadir%Met_MDS_nadir%&
                                  Met_Layer(ilayer), error_flag)
           IF (error_flag .ne. no_error) &
                call program_abort(error_flag,"add_profile_layer")
        END DO

        call Delete_AMD_BRC_DataStructure(AMD_nadir)
     END DO
     !  #]
  END IF

  call Delete_AMD_HDR_DataStructure(AMD_Headers)

  call close_KNMI_ASCII_data_file(error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"close_KNMI_ASCII_data_file")

  !  #]
  !  #[ Error handlers
  goto 111
  ! error handler for commandline handling problems
999 CALL Print_Usage
  !call program_abort(error_cmdline_options,"ConvertKnmiAscToAMD")
  
111 continue
  print *,"done"
  ! the end
  !  #]
contains
  !-----------------------------
  subroutine Print_Usage
    !  #[
    print *,""
    print *,"Possible commandline options for the ConvertAMDtoKnmiAsc "//&
         "conversion tool are:"
    print *,""
    print *,"ConvertAMDtoKnmiAsc"
    print *,"   [-f/--inputfile <AMDfile without extension>]"
    print *,"   [-o/--outputfile <KnmiAsciiFileName.asc> "//&
         "(default:knmi_file.asc)]"
    print *,"   [-1/--export-only-nadir-profiles]"
    print *,"   [-2/--export-only-offnadir-profiles]"
    print *,"   [-a/--export-both-nadir-and-offnadir-profiles] "//&
         "(this is the default)"

  end subroutine Print_Usage
    !  #]
  !-----------------------------
  subroutine add_surface_data(Geoloc_ADS, Met_MDS, error_flag)
    !  #[ hand surface data over to ascii file handler

    ! interface
    type(AMD_Geoloc_ADS_type), intent(in) :: Geoloc_ADS
    type(AMD_Met_MDS_type), intent(in) :: Met_MDS
    integer, intent(out) :: error_flag
    
    ! local variables
    type(time_type) :: time
    type(date_type) :: date
    real(FAdoxy) :: lat, lon, orography ! beta_g, B, 
    real(FAdoxy) :: albedo
    integer      :: land_ice_mask

    ! now calcutate "modified" real values from the integer inputs
    ! by adding a small number that is stripped again in the
    ! format used when writing to file. This should ensure we are
    ! not bothered by numerical rounding issues in the process.
    ! (which may differ from machine to machine and lets the automatic
    !  test runs fails)
    lat = (real(Geoloc_ADS%Latitude,FAdoxy)+0.1)*1.e-6_FAdoxy ! [deg]
    lon = (real(Geoloc_ADS%Longitude,FAdoxy)+0.1)*1.e-6_FAdoxy ! [deg]
    orography = real(Met_MDS%zs,FAdoxy)*1.e-2_FAdoxy ! [m]
    ! beta_g, B, [not implemented]
    albedo = 0._FAdoxy ! [fraction] ! not available in AuxMet file
    land_ice_mask = above_sea ! [flag] ! not available in AuxMet file
    !must be one of: above_land, above_sea, above_ice
    date = Get_Date_from_DateTime(Geoloc_ADS%DateTime)
    time = Get_Time_from_DateTime(Geoloc_ADS%DateTime)
    call Add_SurfaceItems(lat, lon, orography, & ! beta_g, B, 
                          albedo, land_ice_mask, date, time, error_flag)

  end subroutine add_surface_data
    !  #]
  subroutine add_profile_layer(MetLayer, error_flag)
    !  #[ hand profile layer data over to ascii file handler

    ! interface
    TYPE(AMD_Met_Layer_type), intent(in) :: MetLayer
    integer, intent(out) :: error_flag

    ! local variables
    integer      :: height_start, height_end
    real(FAdoxy) :: pressure, temperature
    real(FAdoxy) :: wind_u, wind_v, wind_w, prec_speed_w_p
    real(FAdoxy) :: beta_a, sigma_a, beta_c, sigma_c, beta_m
    real(r8_)    :: tmp, lidar_ratio    

    ! calculate exact real values from the integer inputs
    pressure    = real(MetLayer%pnom, FAdoxy)*1.e-2_FAdoxy ! [hPa]
    temperature = real(MetLayer%T,FAdoxy)*1.e-2_FAdoxy  ! [K]

    ! Derive atmospheric volume molecular backscattering coefficient
    ! from temperature and pressure of AuxMet file
    tmp  = calc_molecular_backscatter3(real(pressure,r8_),&
                                       real(temperature,r8_)) ! [1/(m.sr)]
    beta_m=real(tmp,FAdoxy)


    ! Derive cloud extinction coefficient from the CLWC and CIWC

    tmp = calc_cloud_extinction(real(pressure,r8_),&
                                real(temperature,r8_), &
                                real(MetLayer%clwc,FAdoxy), &
                                real(MetLayer%ciwc,FAdoxy)) ![1/m]
    sigma_c=real(tmp,FAdoxy)

    !if (((real(MetLayer%clwc,FAdoxy) .gt. 0.0_r8_) .and. &
    !     (real(MetLayer%ciwc,FAdoxy) .gt. 0.0_r8_)) .or. &
    !     (sigma_c .lt. 0.0_r8_)) then
    !  print *, 'calc_cloud inputs',real(pressure,r8_),&
    !                               real(temperature,r8_), &
    !                               real(MetLayer%clwc,FAdoxy),&
    !                               real(MetLayer%ciwc,FAdoxy)
    !
    !  print *, 'sigma_c',sigma_c
    !end if 

    ! now calcutate "modified" real values from the integer inputs
    ! by adding a small number that is stripped again in the
    ! format used when writing to file. This should ensure we are
    ! not bothered by numerical rounding issues in the process.
    ! (which may differ from machine to machine and lets the automatic
    !  test runs fails)
    height_start = int(MetLayer%zbase/100) ! [m]
    height_end   = int(MetLayer%ztop/100)  ! [m]
    pressure    = (real(MetLayer%pnom, FAdoxy)+0.1)*1.e-2_FAdoxy ! [hPa]
    temperature = (real(MetLayer%T,FAdoxy)+0.1)*1.e-2_FAdoxy  ! [K]
    wind_u = (real(MetLayer%u,FAdoxy)+0.1)*1.e-2_FAdoxy ! [m/s]
    wind_v = (real(MetLayer%v,FAdoxy)+0.1)*1.e-2_FAdoxy ! [m/s]
    wind_w = 0._FAdoxy       ! [m/s]      ! not available in AuxMet file
    prec_speed_w_p = 0._FAdoxy ! [m/s]    ! not available in AuxMet file
    beta_a  = 0._FAdoxy      ! [1/(m.sr)] ! not available in AuxMet file
    sigma_a = 0._FAdoxy      ! [1/m]      ! not available in AuxMet file
    beta_c  = 0._FAdoxy      ! [1/(m.sr)] ! not available in AuxMet file
    
    lidar_ratio=20._FAdoxy  !assume this, units sr  i.e. m-1/(m-1.sr-1)=extinction/backscatter
    beta_c=sigma_c/lidar_ratio  ! [1/(m.sr)]

    call Add_ProfileItems(height_start, height_end, pressure, temperature,&
                          wind_u, wind_v, wind_w, prec_speed_w_p, &
                          beta_a, sigma_a, beta_c, sigma_c, beta_m, &
                          error_flag)
    
  end subroutine add_profile_layer
    !  #]
  !-----------------------------
end program ConvertAMDtoKnmiAsc
