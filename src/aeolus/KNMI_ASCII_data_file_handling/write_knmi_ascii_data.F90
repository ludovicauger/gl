module write_knmi_ascii_data
  !---------------------------------------------
  !  #[ Description
  !---------------------------------------------------
  ! a program to produce profiles for ADM
  !---------------------------------------------------
  !    Written by:  Jos de Kloe.
  !
  ! Modifications:
  ! 10-Sep-2013 J. de Kloe   Initial version, based on the older
  !                          make_atm_db_profiles.F90 tool
  !                          created by me 21-Oct-2004
  ! 11-Sep-2013 J. de Kloe   introduce proper error_flag handling
  !
  !---------------------------------------------------
  !  #]
  !  #[ Used modules

  ! the ascii module
  USE adm_write_ascii_data, only: open_ascii_file, close_ascii_file
  USE adm_write_ascii_data, only: asciidata_file_descriptor, &
                                  init_asciidata_file_descriptor
  USE adm_write_ascii_data, only: init_adm_write_module
  USE adm_write_ascii_data, only: write_list_header, write_all_list_items
  USE adm_write_ascii_data, only: write_text
  USE adm_write_ascii_data, only: output_list_type, init_output_list
  USE adm_write_ascii_data, only: destroy_output_list
  USE adm_write_ascii_data, only: add_item_to_list, fill_list_item
  USE adm_write_ascii_data, only: print_list_item, print_all_list_items
  USE adm_write_ascii_data, only: sep_comma

  USE DateTimeMod, only: date_type, set_date
  USE DateTimeMod, only: time_type, set_time, print_time, test_time
  USE DateTimeMod, only: increment_datetime

  ! support modules
  USE numerics,         only: r8_, missing_indicator_real, missing_real
  USE LunManager,       only: get_lun, free_lun
  USE ErrorHandler, only: no_error, error_opening_file, error_programming
  !  #]
  !  #[ Parameter/Variable/Type declarations
  implicit none

  TYPE(asciidata_file_descriptor), save :: fd
  logical, save :: file_is_open = .false.

  TYPE(output_list_type), save :: filecontents_list
  TYPE(output_list_type), save :: surface_list
  TYPE(output_list_type), save :: profile_list

  ! some settings to define the database files
  integer, parameter :: max_nr_of_profile_items = 16
  integer, parameter :: max_nr_of_surface_items = 16
  character(len=*), parameter :: file_format_version_nr = "0.3"

  ! position of these items in the general list
  integer, parameter :: pos_nprofiles = 1
  integer, parameter :: pos_nsteps    = 2

  ! position of these items in the surface list
  integer, parameter :: pos_lat    =  1
  integer, parameter :: pos_lon    =  2
  integer, parameter :: pos_orogr  =  3
  integer, parameter :: pos_beta_g =  4
  integer, parameter :: pos_B      =  5
  integer, parameter :: pos_albedo =  6
  integer, parameter :: pos_mask   =  7
  integer, parameter :: pos_year   =  8
  integer, parameter :: pos_month  =  9
  integer, parameter :: pos_day    =  10
  integer, parameter :: pos_hour   =  11
  integer, parameter :: pos_minute =  12
  integer, parameter :: pos_second =  13

  ! position of these items in the profile list
  integer, parameter :: pos_hs      =  1
  integer, parameter :: pos_he      =  2
  integer, parameter :: pos_p       =  3
  integer, parameter :: pos_t       =  4
  integer, parameter :: pos_u       =  5
  integer, parameter :: pos_v       =  6
  integer, parameter :: pos_w       =  7
  integer, parameter :: pos_w_p     =  8
  integer, parameter :: pos_beta_a  =  9
  integer, parameter :: pos_sigma_a = 10
  integer, parameter :: pos_beta_c  = 11
  integer, parameter :: pos_sigma_c = 12
  integer, parameter :: pos_beta_m  = 13
  integer, parameter :: pos_beta_pr = 14
  
  integer, parameter :: above_land = 0
  integer, parameter :: above_sea  = 1
  integer, parameter :: above_ice  = 2

  ! make all module contents public, unless explicitely stated otherwise
  public
  !  #]
contains
  !---------------------------------------------
  subroutine Open_KNMI_ASCII_data_file(filename, scene_description, &
       creation_date_time, creator, purpose, origin_of_atm_data, &
       origin_of_backsc_data, nr_of_profiles, nr_of_height_steps, error_flag)
    !  #[ open a KNMI ASCII file for writing
    
    ! interface
    character(len=*), intent(in) :: filename
    character(len=*), intent(in) :: scene_description
    character(len=*), intent(in) :: creation_date_time
    character(len=*), intent(in) :: creator
    character(len=*), intent(in) :: purpose
    character(len=*), intent(in) :: origin_of_atm_data
    character(len=*), intent(in) :: origin_of_backsc_data
    integer, intent(in) :: nr_of_profiles
    integer, intent(in) :: nr_of_height_steps

    integer, intent(out) :: error_flag

    ! local variables
    character(len=256) :: text

    error_flag = no_error

    if (file_is_open) then
       print *,'ERROR: file is already open!'
       error_flag = error_programming
       return
    end if

    call init_adm_write_module(set_verbose=.false.,&
                               set_separator=sep_comma)
    
    call init_asciidata_file_descriptor(fd)
    call open_ascii_file(fd, filename, error_flag, &
                         writemode=.true., overwrite=.true.)
    if (error_flag .ne. no_error) return
    file_is_open = .true.

    !  the filecontents_list definition will be:
    call init_output_list(filecontents_list, 2)
    
    call add_item_to_list(filecontents_list,pos_nprofiles,&
         "max_nr_of_surface_items","nprofiles","nr","i4",&
         error_flag, missing_int=-1)
    if (error_flag .ne. no_error) return

    call add_item_to_list(filecontents_list,pos_nsteps,&
         "nr of height steps in a profile", "nsteps","nr","i3",&
         error_flag, missing_int=-1)
    if (error_flag .ne. no_error) return

    ! the surface_list definition will be:
    call init_output_list(surface_list, max_nr_of_surface_items)
    
    call add_item_to_list(surface_list, pos_lat,"latitude","Lat","1 deg",&
         "f8.2", error_flag, missing_real=999._r8_)
    if (error_flag .ne. no_error) return
    call add_item_to_list(surface_list, pos_lon,"longitude","Lon","1 deg",&
         "f8.2", error_flag, missing_real=999._r8_)
    if (error_flag .ne. no_error) return
    call add_item_to_list(surface_list, pos_orogr,"orography","orogr","1 m",&
         "f6.1", error_flag, missing_real=-999._r8_)
    if (error_flag .ne. no_error) return
    call add_item_to_list(surface_list, pos_beta_g,"ground backscatter",&
         "beta_g","1/sr","es10.3e2", error_flag, missing_real=-1._r8_)
    if (error_flag .ne. no_error) return
    call add_item_to_list(surface_list, pos_B,"background radiance","B",&
         "1 W/m^2","f6.3", error_flag, missing_real=-1._r8_)
    if (error_flag .ne. no_error) return
    call add_item_to_list(surface_list, pos_albedo,"total albedo","albedo",&
         "fraction","f6.3", error_flag, missing_real=-1._r8_)
    if (error_flag .ne. no_error) return
    call add_item_to_list(surface_list, pos_mask,"land/ice mask","mask","flag",&
         "i1", error_flag, missing_int=9)
    if (error_flag .ne. no_error) return
    call add_item_to_list(surface_list, pos_year,"year","CCYY","1 year", &
         "i4", error_flag, missing_int=-999)
    if (error_flag .ne. no_error) return
    call add_item_to_list(surface_list, pos_month,"month","MM","1 month",&
         "i2", error_flag, missing_int=99)
    if (error_flag .ne. no_error) return
    call add_item_to_list(surface_list, pos_day,"day","DD","1 day", &
         "i2", error_flag, missing_int=99)
    if (error_flag .ne. no_error) return
    call add_item_to_list(surface_list, pos_hour,"hour","h","1 h (utc)",&
         "i2", error_flag, missing_int=99)
    if (error_flag .ne. no_error) return
    call add_item_to_list(surface_list, pos_minute,"minute","m","1 min",  &
         "i2", error_flag, missing_int=99)
    if (error_flag .ne. no_error) return
    call add_item_to_list(surface_list, pos_second,"second","s","1 sec",  &
         "f5.2", error_flag, missing_real=-9.99_r8_)
    if (error_flag .ne. no_error) return
    
    ! the profile_list definition will be:
    call init_output_list(profile_list, max_nr_of_profile_items)
    
    call add_item_to_list(profile_list,pos_hs,"start height",    "hs", "1 m",  &
         "i6", error_flag, missing_int=-9999)
    if (error_flag .ne. no_error) return
    call add_item_to_list(profile_list,pos_he,"end height",      "he", "1 m",  &
         "i6", error_flag, missing_int=-9999)
    if (error_flag .ne. no_error) return
    call add_item_to_list(profile_list,pos_p,"pressure",        "p",  "1 hPa",&
         "f6.1", error_flag, missing_real=-999._r8_)
    if (error_flag .ne. no_error) return
    call add_item_to_list(profile_list,pos_t,"temperature",     "T",  "1 K",  &
         "f5.1", error_flag, missing_real=-99._r8_)
    if (error_flag .ne. no_error) return
    call add_item_to_list(profile_list,pos_u,"west-to-east wind component",   &
         "u","1 m/s","f6.1", error_flag, missing_real=999._r8_)
    if (error_flag .ne. no_error) return
    call add_item_to_list(profile_list,pos_v,"south-to-north wind component", &
         "v","1 m/s","f6.1", error_flag, missing_real=999._r8_)
    if (error_flag .ne. no_error) return
    call add_item_to_list(profile_list,pos_w,"upward wind component",         &
         "w","1 m/s","f5.1", error_flag, missing_real=999._r8_)
    if (error_flag .ne. no_error) return
    call add_item_to_list(profile_list,pos_w_p,"upward precipitation speed",  &
         "w_p","1 m/s","f5.1", error_flag, missing_real=999._r8_)
    if (error_flag .ne. no_error) return
    call add_item_to_list(profile_list, pos_beta_a,"aerosol backscatter",     &
         "beta_a", "1/(m.sr)","es10.3e2", error_flag, missing_real=-1._r8_)
    if (error_flag .ne. no_error) return
    ! remark: beta_a could include snow and sand close to the surface
    call add_item_to_list(profile_list,pos_sigma_a,"aerosol extinction",      &
         "sigma_a", "1/m", "es10.3e2", error_flag, missing_real=-1._r8_)
    if (error_flag .ne. no_error) return
    call add_item_to_list(profile_list,pos_beta_c,"cloud backscatter",        &
         "beta_c", "1/(m.sr)", "es10.3e2", error_flag, missing_real=-1._r8_)
    if (error_flag .ne. no_error) return
    call add_item_to_list(profile_list,pos_sigma_c,"cloud extinction",        &
         "sigma_c", "1/m", "es10.3e2", error_flag, missing_real=-1._r8_)
    if (error_flag .ne. no_error) return
    call add_item_to_list(profile_list,pos_beta_m,"molecular backscatter",    &
         "beta_m",  "1/(m.sr)","es10.3e2", error_flag, missing_real=-1._r8_)
    if (error_flag .ne. no_error) return
    call add_item_to_list(profile_list,pos_beta_pr,"precipitation backscatter",&
         "beta_pr", "1/(m.sr)","es10.3e2", error_flag, missing_real=-1._r8_)
    if (error_flag .ne. no_error) return


    ! compose the file header
    
    text = "# file format version number: "//trim(file_format_version_nr)
    call write_text(fd,text, error_flag)
    if (error_flag .ne. no_error) return
    text = "# scene description: "//trim(scene_description)
    call write_text(fd,text, error_flag)
    if (error_flag .ne. no_error) return
    text = "# creation date and time: "//trim(creation_date_time)
    call write_text(fd,text, error_flag)
    if (error_flag .ne. no_error) return
    text = "# creator: "//trim(creator)
    call write_text(fd,text, error_flag)
    if (error_flag .ne. no_error) return
    text = "# purpose: "//trim(purpose)
    call write_text(fd,text, error_flag)
    if (error_flag .ne. no_error) return
    text = "# origin of atmospheric data: "//trim(origin_of_atm_data)
    call write_text(fd,text, error_flag)
    if (error_flag .ne. no_error) return
    text = "# origin of backscatter data: "//trim(origin_of_backsc_data)
    call write_text(fd,text, error_flag)
    if (error_flag .ne. no_error) return
    
    call write_text(fd,"#", error_flag) ! separator
    if (error_flag .ne. no_error) return
    
    text = "# line definition 1: nr of profiles and "//&
         "nr of height steps per profile"
    call write_text(fd,text, error_flag)
    if (error_flag .ne. no_error) return
    call write_list_header(fd, filecontents_list, error_flag)
    if (error_flag .ne. no_error) return
    call write_text(fd,"#", error_flag) ! separator
    if (error_flag .ne. no_error) return
    
    write(text,"(a,i4)",err=998) &
         "# nr of profiles in this track:", nr_of_profiles
    call write_text(fd,text, error_flag)
    if (error_flag .ne. no_error) return
    call write_text(fd,"#", error_flag) ! separator
    if (error_flag .ne. no_error) return
    
    text = "# line definition 2: surface and ancillary information"
    call write_text(fd,text, error_flag)
    if (error_flag .ne. no_error) return
    call write_list_header(fd, surface_list, error_flag)
    if (error_flag .ne. no_error) return
    call write_text(fd,"#", error_flag) ! separator
    if (error_flag .ne. no_error) return
    
    write(text,"(a,i4)", err=999) &
         "# nr of bins in this profile: ", nr_of_height_steps
    call write_text(fd,text, error_flag)
    if (error_flag .ne. no_error) return
    call write_text(fd,"#", error_flag) ! separator
    if (error_flag .ne. no_error) return
    
    text = "# line definition 3: profile definition"
    call write_text(fd,text, error_flag)
    if (error_flag .ne. no_error) return
    call write_list_header(fd, profile_list, error_flag)
    if (error_flag .ne. no_error) return
    call write_text(fd,"#", error_flag) ! separator
    if (error_flag .ne. no_error) return
    
    ! fill the file contents list
    call fill_list_item(filecontents_list, pos_nprofiles, &
                        nr_of_profiles, error_flag)
    if (error_flag .ne. no_error) return
    call fill_list_item(filecontents_list, pos_nsteps, &
                        nr_of_height_steps, error_flag)
    if (error_flag .ne. no_error) return

    ! write this surface info to the ascii output file
    call write_all_list_items(fd, filecontents_list, error_flag)
    if (error_flag .ne. no_error) return

    return

998 print *,"could not convert nr_of_profiles from integer to text"
    error_flag = error_programming
    return

999 print *,"could not convert nr_of_height_steps from integer to text"
    error_flag = error_programming
    return

  end subroutine Open_KNMI_ASCII_data_file
    !  #]
  subroutine close_KNMI_ASCII_data_file(error_flag)
    !  #[ close a KNMI ASCII file
    ! interface
    integer, intent(out) :: error_flag

    error_flag = no_error
    
    if (.not. file_is_open) then
       print *,'ERROR: file seems not open, so it cannot be closed!'
       error_flag = error_programming
       return
    end if

    call close_ascii_file(fd, error_flag)
    if (error_flag .ne. no_error) return
    file_is_open = .false.

  call destroy_output_list(filecontents_list)
  call destroy_output_list(surface_list)
  call destroy_output_list(profile_list)

  end subroutine close_KNMI_ASCII_data_file
    !  #]
  subroutine Add_SurfaceItems(lat, lon, orography, & ! beta_g, B, 
                              albedo, land_ice_mask, date, time, &
                              error_flag)
    !  #[ define and write surface and ancillary info

    ! interface
    real(r8_), intent(in)        :: lat
    real(r8_), intent(in)        :: lon
    real(r8_), intent(in)        :: orography
    !real(r8_), intent(in)        :: beta_g
    !real(r8_), intent(in)        :: B
    real(r8_), intent(in)        :: albedo
    integer,   intent(in)        :: land_ice_mask
    ! note: land_ice_mask must be one of these constant parameters:
    !       above_land, above_sea or above_ice (as defined above)
    TYPE(date_type), intent(in)  :: date 
    TYPE(time_type), intent(in)  :: time 

    integer, intent(out) :: error_flag

    ! local variables
    real(r8_) :: beta_g, B
    
    error_flag = no_error

    call fill_list_item(surface_list, pos_lat, lat, error_flag)
    if (error_flag .ne. no_error) return
    call fill_list_item(surface_list, pos_lon, lon, error_flag)
    if (error_flag .ne. no_error) return
    call fill_list_item(surface_list, pos_orogr, orography, error_flag)
    if (error_flag .ne. no_error) return
    call fill_list_item(surface_list, pos_mask,  land_ice_mask, error_flag)
    if (error_flag .ne. no_error) return
    ! unimplemented: beta_g
    beta_g    = 1.0e-5 ! unknown
    call fill_list_item(surface_list, pos_beta_g, beta_g, error_flag)
    if (error_flag .ne. no_error) return
    ! unimplemented: B (background radiance)
    ! B to be replaced by a function that takes daylight 
    ! and laserwavelength into account
    B = 0. ! night
    call fill_list_item(surface_list, pos_B, B, error_flag)
    if (error_flag .ne. no_error) return
    ! albedo of the surface
    call fill_list_item(surface_list, pos_albedo, albedo, error_flag)
    if (error_flag .ne. no_error) return
    !  fill datetime items
    call fill_list_item(surface_list, pos_year,   date%year, error_flag)
    if (error_flag .ne. no_error) return
    call fill_list_item(surface_list, pos_month,  date%month, error_flag)
    if (error_flag .ne. no_error) return
    call fill_list_item(surface_list, pos_day,    date%day, error_flag)
    if (error_flag .ne. no_error) return
    call fill_list_item(surface_list, pos_hour,   time%hour, error_flag)
    if (error_flag .ne. no_error) return
    call fill_list_item(surface_list, pos_minute, time%minute, error_flag)
    if (error_flag .ne. no_error) return
    call fill_list_item(surface_list, pos_second, time%second, error_flag)
    if (error_flag .ne. no_error) return
    
    ! write this surface info to the ascii output file
    call write_all_list_items(fd, surface_list, error_flag)     
    if (error_flag .ne. no_error) return
    
  end subroutine Add_SurfaceItems
    !  #]
  subroutine Add_ProfileItems(height_start, height_end, pressure, temperature,&
                              wind_u, wind_v, wind_w, prec_speed_w_p, &
                              beta_a, sigma_a, beta_c, sigma_c, beta_m, &
                              error_flag)
    !, beta_pr)
    !  #[ define and write data for a single level

    ! interface
    integer,   intent(in) :: height_start ! [m]
    integer,   intent(in) :: height_end   ! [m]
    real(r8_), intent(in) :: pressure     ! [hPa]
    real(r8_), intent(in) :: temperature  ! [K]
    real(r8_), intent(in) :: wind_u       ! [m/s]
    real(r8_), intent(in) :: wind_v       ! [m/s]
    real(r8_), intent(in) :: wind_w       ! [m/s]
    real(r8_), intent(in) :: prec_speed_w_p  ! [m/s]
    real(r8_), intent(in) :: beta_a       ! [1/(m.sr)]
    real(r8_), intent(in) :: sigma_a      ! [1/m]
    real(r8_), intent(in) :: beta_c       ! [1/(m.sr)]
    real(r8_), intent(in) :: sigma_c      ! [1/m]
    real(r8_), intent(in) :: beta_m       ! [1/(m.sr)]
    !real(r8_), intent(in) :: beta_pr      ! [1/(m.sr)] (unimplemented)

    integer, intent(out) :: error_flag

    ! local variables
    real(r8_) :: beta_pr

    error_flag = no_error

    ! level start and end
    call fill_list_item(profile_list,pos_hs,height_start, error_flag)
    if (error_flag .ne. no_error) return
    call fill_list_item(profile_list,pos_he,height_end, error_flag)
    if (error_flag .ne. no_error) return

    ! pressure
    call fill_list_item(profile_list,pos_p,pressure, error_flag)
    if (error_flag .ne. no_error) return
    
    ! temperature
    call fill_list_item(profile_list,pos_t,temperature, error_flag)
    if (error_flag .ne. no_error) return
    
    ! windspeed uv components
    call fill_list_item(profile_list,pos_u,wind_u, error_flag)
    if (error_flag .ne. no_error) return
    call fill_list_item(profile_list,pos_v,wind_v, error_flag)
    if (error_flag .ne. no_error) return
    
    ! windspeed w component (vertical wind)
    call fill_list_item(profile_list,pos_w,wind_w, error_flag)
    if (error_flag .ne. no_error) return
    
    !  precipitation speed (unimplemented)
    call fill_list_item(profile_list,pos_w_p,prec_speed_w_p, error_flag)
    if (error_flag .ne. no_error) return
    
    ! molecular backscatter
    call fill_list_item(profile_list,pos_beta_m,beta_m, error_flag)
    if (error_flag .ne. no_error) return
    
    ! aerosol backscatter
    call fill_list_item(profile_list,pos_beta_a,beta_a, error_flag)
    if (error_flag .ne. no_error) return
    
    ! aerosol extinction
    call fill_list_item(profile_list,pos_sigma_a,sigma_a, error_flag)
    if (error_flag .ne. no_error) return
    
    ! cloud backscatter
    call fill_list_item(profile_list,pos_beta_c,beta_c, error_flag)
    if (error_flag .ne. no_error) return
    
    ! cloud extinction
    call fill_list_item(profile_list,pos_sigma_c,sigma_c, error_flag)
    if (error_flag .ne. no_error) return
    
    ! precipatation backscatter (unimplemented)
    beta_pr = 0.0 ! no idea yet how to get numbers for this
    call fill_list_item(profile_list,pos_beta_pr,beta_pr, error_flag)
    if (error_flag .ne. no_error) return
    
    ! write this profile to the ascii output file
    call write_all_list_items(fd, profile_list, error_flag)
    if (error_flag .ne. no_error) return

  end subroutine Add_ProfileItems
    !  #]
  subroutine print_definitions(error_flag)
    !  #[ print all definitions set in Open_KNMI_ASCII_data_file

    integer, intent(out) :: error_flag

    error_flag = no_error
    
    print *,"-----------------------------------"
    print *,"filecontents_list"
    call print_all_list_items(filecontents_list, error_flag)
    if (error_flag .ne. no_error) return
    print *,"-----------------------------------"
    print *,"surface_list"
    call print_all_list_items(surface_list, error_flag)
    if (error_flag .ne. no_error) return
    print *,"-----------------------------------"
    print *,"profile_list"
    call print_all_list_items(profile_list, error_flag)
    if (error_flag .ne. no_error) return
    print *,"-----------------------------------"

  end subroutine print_definitions
    !  #]

!  subroutine Write_KNMI_ASCII_data_to_file() !filename, profiles, ...)
!
!  track_loop: DO prof_nr = 1,nr_of_profiles
!     prof_loop: DO i=0,settings%profile%nr_of_height_steps-1
!        ...
!     END DO prof_loop
!  END DO track_loop
!  endsubroutine Write_KNMI_ASCII_data_to_file
  !---------------------------------------------
end module write_knmi_ascii_data
