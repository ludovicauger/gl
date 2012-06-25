module bufr_l2b_geoloc
  !  #[ Documentation
  !
  ! a module to define, encode and decode the l2b geolocation items 
  ! Implemented according to the definition in:
  !    AE-TN-ECMWF-L2BP-0072-TEMPLATE_20080229_BufrDefn_Iss1.1.pdf
  !
  ! Written by: J. de Kloe, KNMI
  !
  ! Modifications:
  ! 10-Aug-2009 J. de Kloe  Initial version
  !
  !  #]
  !  #[ modules used
  use bufrwrapper, only: BufrMessageType, AddBufrDescriptor, &
                         fill_one_element, skip_filling_items
  use ErrorHandler, only: no_error, error_programming
  use Numerics, only : r8_, missing_indicator_real
  use latlon_handling, only: ensure_lon_range_180_180

  ! generic entries
  use adm_bufr_descr_codes, only: &
       DD_latitude_high_accuracy, &  ! 005001
       DD_bearing_or_azimuth, &      ! 005021
       DD_longitude_high_accuracy, & ! 006001
       get_replication_code

  ! ADM specific entries
  USE adm_bufr_descr_codes, only: &
       ADM_receiver_channel, &            ! 017001
       ADM_height_bin_index, &            ! 017003
       ADM_data_section, &                ! 017002
       ADM_instrum_target_pos_signific, & ! 017005 
       ADM_height_bin_altitude            ! 017010

  ! D-table entries
  USE adm_bufr_descr_codes, only: &
       ADM_D_geoloc_of_height_bin         ! 331003

  use bufr_ee_code_tables, only: BCODE_DATA_GEO, BCODE_CHANNEL_MIE, &
       BCODE_CHANNEL_RAY, BCODE_POS_START_BIN, BCODE_POS_END_BIN, &
       BCODE_POS_BOTTOM_BIN, BCODE_POS_TOP_BIN, BCODE_POS_CENTROID_BIN

  use l2b_geoloc_ads, only: L2B_Geoloc_ADS_type, Geolocation_type
  
  use ee_cfi_datatypes, only: IntAl, missing_indicator_IntAl

  !  #]
  !  #[ variables and parameters
  implicit none 

  ! some parameters to indicate which type of profile we are fiiling
  integer, parameter, private :: mie_channel      = 1
  integer, parameter, private :: rayleigh_channel = 2

  ! conversion constants
  real(r8_), parameter :: micro_degree_to_degree = 1.e-6_r8_

  !  #]
contains
  !--------
  function get_num_descr_l2b_geoloc_1prof(num_rangebins) result(num_descr)
    !  #[
    integer, intent(in) :: num_rangebins
    integer             :: num_descr

    ! after descriptor expansion !
    num_descr = 16*num_rangebins

  end function get_num_descr_l2b_geoloc_1prof
    !  #]
  subroutine def_descr_list_l2b_geoloc_1prof(BufrMsg, num_rangebins, &
                                             num_defined_descr, error_flag)
    !  #[ define descr. list for one channel only (Mie or Rayleigh)
    !interface

    ! descriptor list will be modified after execution of this subroutine
    type(BufrMessageType), intent(inout) :: BufrMsg
    integer,               intent(in)    :: num_rangebins
    integer,               intent(out)   :: num_defined_descr
    integer,               intent(out)   :: error_flag

    ! local variables and parameters
    integer :: repl_code
    
    ! init
    error_flag        = no_error
    num_defined_descr = 0

    ! replicate the range bins
    repl_code = get_replication_code(num_descriptors=2,&
                                     num_repeats=num_rangebins)
    call AddBufrDescriptor(BufrMsg,repl_code,error_flag)
    if (error_flag .ne. no_error) return

    ! ADM HEIGHT BIN INDEX [NUMERIC]
    call AddBufrDescriptor(BufrMsg,ADM_height_bin_index,error_flag)
    if (error_flag .ne. no_error) return

    num_defined_descr = num_defined_descr + 1

    ! contains all parameters needed for an individual range bin
    call AddBufrDescriptor(BufrMsg,ADM_D_geoloc_of_height_bin,error_flag)
    if (error_flag .ne. no_error) return

    ! ADM_D_geoloc_of_height_bin = 331003: will be unpacked as:
    !
    ! 017005 = ADM_instrum_target_pos_signific
    ! 207001 = change scale
    ! 005001 = DD_latitude_high_accuracy
    ! 006001 = DD_longitude_high_accuracy
    ! 207000 = cancel change scale
    ! 017005 = ADM_instrum_target_pos_signific
    ! 207001 = change scale
    ! 005001 = DD_latitude_high_accuracy
    ! 006001 = DD_longitude_high_accuracy
    ! 207000 = cancel change scale
    ! 017005 = ADM_instrum_target_pos_signific
    ! 017010 = ADM_height_bin_altitude
    ! 017005 = ADM_instrum_target_pos_signific
    ! 017010 = ADM_height_bin_altitude
    ! 017005 = ADM_instrum_target_pos_signific
    ! 207001 = change scale
    ! 005001 = DD_latitude_high_accuracy
    ! 006001 = DD_longitude_high_accuracy
    ! 207000 = cancel change scale
    ! 017010 = ADM_height_bin_altitude
    ! 005021 = DD_bearing_or_azimuth
    ! (total of 15 items, excluding scale change elements)

    ! after descriptor expansion !
    num_defined_descr = num_defined_descr + 15
    num_defined_descr = num_defined_descr*num_rangebins
    ! = get_num_descr_l2b_geoloc_1prof(num_rangebins)

  end subroutine def_descr_list_l2b_geoloc_1prof
    !  #]
  subroutine bufr_fill_l2b_geoloc_1prof(BufrMsg, num_rangebins, Geolocation,&
                                        error_flag)
    !  #[
    ! values array will be modified after execution of this subroutine
    type(BufrMessageType),  intent(inout) :: BufrMsg
    integer,                intent(in)    :: num_rangebins
    type(Geolocation_type), intent(in)    :: Geolocation
    integer,                intent(out)   :: error_flag

    ! local variables
    real(r8_) :: val
    integer :: i
    integer(IntAl) :: val_IntAl

    ! init
    error_flag = no_error

    bin_loop: do i=1,num_rangebins
       !print *,"filling bin: ",i

       val = real(i,r8_)
       call fill_one_element(BufrMsg, val, ADM_height_bin_index, &
                             "ADM_height_bin_index", error_flag, &
                             int_encode=.true.)
       if (error_flag .ne. no_error) return

       val = real(BCODE_POS_START_BIN,r8_)
       call fill_one_element(BufrMsg, val, ADM_instrum_target_pos_signific, &
                             "ADM_instrum_target_pos_signific", error_flag,&
                             int_encode=.true.)
       if (error_flag .ne. no_error) return
       
       ! NOTE that "int_encode=.true." tells the fill_one_element() to check the 
       ! missing integer value, even though the input value is passed on as a real.
       ! For lat,lon values we have to do a scale change, so this will not work
       ! Therefore explicitely add a check for missing here.
       
       val_IntAl = Geolocation%Height_Bin(i)%Latitude_Start
       if (val_IntAl .eq. missing_indicator_IntAl) then
          val = missing_indicator_real
       else
          val = real(val_IntAL,r8_)*micro_degree_to_degree
       end if
       call fill_one_element(BufrMsg, val, DD_latitude_high_accuracy, &
                             "latitude_start", error_flag)
       if (error_flag .ne. no_error) return
       
       val_IntAl = Geolocation%Height_Bin(i)%Longitude_Start
       if (val_IntAl .eq. missing_indicator_IntAl) then
          val = missing_indicator_real
       else
          val = real(val_IntAL,r8_)*micro_degree_to_degree
          val = ensure_lon_range_180_180(val)
       end if
       call fill_one_element(BufrMsg, val, DD_longitude_high_accuracy, &
                             "longitude_start", error_flag)
       if (error_flag .ne. no_error) return
       
       val = real(BCODE_POS_END_BIN,r8_)
       call fill_one_element(BufrMsg, val, ADM_instrum_target_pos_signific, &
                             "ADM_instrum_target_pos_signific", error_flag,&
                             int_encode=.true.)
       if (error_flag .ne. no_error) return
       
       val_IntAl = Geolocation%Height_Bin(i)%Latitude_Stop
       if (val_IntAl .eq. missing_indicator_IntAl) then
          val = missing_indicator_real
       else
          val = real(val_IntAl,r8_)*micro_degree_to_degree
       end if
       call fill_one_element(BufrMsg, val, DD_latitude_high_accuracy, &
                             "latitude_stop", error_flag)
       if (error_flag .ne. no_error) return
       
       val_IntAl = Geolocation%Height_Bin(i)%Longitude_Stop
       if (val_IntAl .eq. missing_indicator_IntAl) then
          val = missing_indicator_real
       else
          val = real(val_IntAl,r8_)*micro_degree_to_degree
          val = ensure_lon_range_180_180(val)
       end if
       call fill_one_element(BufrMsg, val, DD_longitude_high_accuracy, &
                             "longitude_stop", error_flag)
       if (error_flag .ne. no_error) return
       
       val = real(BCODE_POS_BOTTOM_BIN,r8_)
       call fill_one_element(BufrMsg, val, ADM_instrum_target_pos_signific, &
                             "ADM_instrum_target_pos_signific", error_flag,&
                             int_encode=.true.)
       if (error_flag .ne. no_error) return
       
       val = real(Geolocation%Height_Bin(i)%Altitude_Bottom,r8_)
       call fill_one_element(BufrMsg, val, ADM_height_bin_altitude, &
                             "altitude_bottom", error_flag,int_encode=.true.)
       if (error_flag .ne. no_error) return
       
       val = real(BCODE_POS_TOP_BIN,r8_)
       call fill_one_element(BufrMsg, val, ADM_instrum_target_pos_signific, &
                             "ADM_instrum_target_pos_signific", error_flag,&
                             int_encode=.true.)
       if (error_flag .ne. no_error) return
       
       val = real(Geolocation%Height_Bin(i)%Altitude_Top,r8_)
       call fill_one_element(BufrMsg, val, ADM_height_bin_altitude, &
                             "altitude_top", error_flag,int_encode=.true.)
       if (error_flag .ne. no_error) return
       
       val = real(BCODE_POS_CENTROID_BIN,r8_)
       call fill_one_element(BufrMsg, val, ADM_instrum_target_pos_signific, &
                             "ADM_instrum_target_pos_signific", error_flag,&
                             int_encode=.true.)
       if (error_flag .ne. no_error) return
       
       val_IntAl = Geolocation%Height_Bin(i)%Latitude_COG
       if (val_IntAl .eq. missing_indicator_IntAl) then
          val = missing_indicator_real
       else
          val = real(val_IntAl,r8_)*micro_degree_to_degree
       end if
       call fill_one_element(BufrMsg, val, DD_latitude_high_accuracy, &
                             "latitude_COG", error_flag)
       if (error_flag .ne. no_error) return
       
       val_IntAl = Geolocation%Height_Bin(i)%Longitude_COG
       if (val_IntAl .eq. missing_indicator_IntAl) then
          val = missing_indicator_real
       else
          val = real(val_IntAl,r8_)*micro_degree_to_degree
          val = ensure_lon_range_180_180(val)
       end if
       call fill_one_element(BufrMsg, val, DD_longitude_high_accuracy, &
                             "longitude_COG", error_flag)
       if (error_flag .ne. no_error) return
       
       val = real(Geolocation%Height_Bin(i)%Altitude_COG,r8_)
       call fill_one_element(BufrMsg, val, ADM_height_bin_altitude, &
                             "altitude_COG", error_flag,int_encode=.true.)
       if (error_flag .ne. no_error) return
       
       val = Geolocation%Height_Bin(i)%LOS_Azimuth
       call fill_one_element(BufrMsg, val, DD_bearing_or_azimuth, &
                             "LOS_Azimuth", error_flag)
       if (error_flag .ne. no_error) return
       
    end do bin_loop

  end subroutine bufr_fill_l2b_geoloc_1prof
    !  #]
  subroutine skip_fill_l2b_geoloc_1prof(BufrMsg, num_rangebins, error_flag)
    !  #[
    ! values array will be modified after execution of this subroutine
    type(BufrMessageType),  intent(inout) :: BufrMsg
    integer,                intent(in)    :: num_rangebins
    integer,                intent(out)   :: error_flag

    ! local variable
    integer :: i

    ! init
    error_flag = no_error

    bin_loop: do i=1,num_rangebins
       !print *,"skipping bin: ",i

       ! skip a total of 16 items, excluding scale change elements
       call skip_filling_items(BufrMsg,16,error_flag)
       if (error_flag .ne. no_error) return

    end do bin_loop

  end subroutine skip_fill_l2b_geoloc_1prof
    !  #]
  !--------
  function get_num_descr_l2b_geoloc_1chan(max_num_profiles, num_rangebins) &
                                          result(num_descr)
    !  #[
    integer, intent(in) :: max_num_profiles
    integer, intent(in) :: num_rangebins
    integer             :: num_descr

    ! after descriptor expansion !
    num_descr = 1 + &
                get_num_descr_l2b_geoloc_1prof(num_rangebins)*max_num_profiles

  end function get_num_descr_l2b_geoloc_1chan
    !  #]
  subroutine def_descr_list_l2b_geoloc_1chan(BufrMsg, max_num_profiles,&
                                             num_rangebins, num_defined_descr,&
                                             error_flag)
    !  #[ define descr. list for one channel only (Mie or Rayleigh)
    !interface

    ! descriptor list will be modified after execution of this subroutine
    type(BufrMessageType), intent(inout) :: BufrMsg
    integer,               intent(in)    :: max_num_profiles
    integer,               intent(in)    :: num_rangebins
    integer,               intent(out)   :: num_defined_descr
    integer,               intent(out)   :: error_flag

    ! local variables and parameters
    integer :: repl_code, num_descr
    
    ! init
    error_flag        = no_error
    num_defined_descr = 0

    ! ADM RECEIVER CHANNEL [CODE TABLE 017001]
    call AddBufrDescriptor(BufrMsg,ADM_receiver_channel,error_flag)
    if (error_flag .ne. no_error) return

    num_defined_descr = num_defined_descr + 1

    ! replicate the profiles
    repl_code = get_replication_code(num_descriptors=3,&
                                     num_repeats=max_num_profiles)
    call AddBufrDescriptor(BufrMsg,repl_code,error_flag)
    if (error_flag .ne. no_error) return

    ! this one will add 2 unexpanded descriptors
    call def_descr_list_l2b_geoloc_1prof(BufrMsg, num_rangebins, &
                                         num_descr, error_flag)
    if (error_flag .ne. no_error) return

    ! after descriptor expansion !
    num_defined_descr = num_defined_descr + max_num_profiles* num_descr
    ! = get_num_descr_l2b_geoloc_1chan(max_num_profiles, num_rangebins) 

  end subroutine def_descr_list_l2b_geoloc_1chan
    !  #]
  subroutine bufr_fill_l2b_geoloc_1chan(BufrMsg,Geolocation,&
                                        channel,num_profiles,max_num_profiles,&
                                        num_rangebins,error_flag)
    !  #[
    ! values array will be modified after execution of this subroutine
    type(BufrMessageType),  intent(inout) :: BufrMsg
    type(Geolocation_type), &
              dimension(:), intent(in)    :: Geolocation
    integer,                intent(in)    :: channel
    integer,                intent(in)    :: num_profiles
    integer,                intent(in)    :: max_num_profiles
    integer,                intent(in)    :: num_rangebins
    integer,                intent(out)   :: error_flag

    ! local variable
    real(r8_) :: val
    integer   :: i

    ! init
    error_flag = no_error

    select case (channel)
    case(mie_channel)
       print *,"filling Mie channel:"
    val = real(BCODE_CHANNEL_MIE,r8_)
    case(rayleigh_channel)
       print *,"filling Rayleigh channel:"
    val = real(BCODE_CHANNEL_RAY,r8_)
    case default
       print *,"ERROR in bufr_fill_l2b_geoloc_1chan:"
       print *,"unknown value for channel: ",channel
       error_flag = error_programming
       return
    end select

    call fill_one_element(BufrMsg, val, ADM_receiver_channel, &
                          "ADM_receiver_channel", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return

    prof_loop: do i=1,max_num_profiles
       if (i .le. num_profiles) then
          print *,"filling profile nr. ",i
          call bufr_fill_l2b_geoloc_1prof(BufrMsg, num_rangebins, &
                                          Geolocation(i),error_flag)
          if (error_flag .ne. no_error) return
       else
          print *,"skip filling profile nr. ",i
          ! this profile is not in use, but still the index to the values
          ! array must be incremented, which is done by this subroutine
          call skip_fill_l2b_geoloc_1prof(BufrMsg,num_rangebins,error_flag)
          if (error_flag .ne. no_error) return
       end if
    end do prof_loop

  end subroutine bufr_fill_l2b_geoloc_1chan
    !  #]
  !--------
  function get_num_descr_l2b_geoloc(max_num_profiles, num_rangebins) &
                                    result(num_descr)
    !  #[
    integer, intent(in) :: max_num_profiles
    integer, intent(in) :: num_rangebins
    integer             :: num_descr

    ! after descriptor expansion !
    num_descr = 1+2*get_num_descr_l2b_geoloc_1chan(max_num_profiles,num_rangebins)

  end function get_num_descr_l2b_geoloc
    !  #]
  subroutine define_descr_list_l2b_geoloc(BufrMsg, max_num_profiles,&
                                          num_rangebins, num_defined_descr, &
                                          error_flag)
    !  #[ define descr. list for both channels
    !interface

    ! descriptor list will be modified after execution of this subroutine
    type(BufrMessageType), intent(inout) :: BufrMsg
    integer,               intent(in)    :: max_num_profiles
    integer,               intent(in)    :: num_rangebins
    integer,               intent(out)   :: num_defined_descr
    integer,               intent(out)   :: error_flag

    ! local variables
    integer :: num_descr

    ! init
    error_flag = no_error
    num_defined_descr = 0

    print *,"defining descriptor list for L2B geolocation section"

    ! ADM DATA SECTION TYPE WHICH FOLLOWS [CODE TABLE 017002]
    call AddBufrDescriptor(BufrMsg,ADM_data_section,error_flag)
    if (error_flag .ne. no_error) return

    num_defined_descr = 1

    ! definie Mie geolocation descriptors
    call def_descr_list_l2b_geoloc_1chan(BufrMsg, max_num_profiles,&
                                         num_rangebins, num_descr, &
                                         error_flag)
    if (error_flag .ne. no_error) return

    num_defined_descr = num_defined_descr + num_descr

    ! definie Rayleigh geolocation descriptors
    call def_descr_list_l2b_geoloc_1chan(BufrMsg, max_num_profiles,&
                                         num_rangebins, num_descr, &
                                         error_flag)
    if (error_flag .ne. no_error) return    

    num_defined_descr = num_defined_descr + num_descr

    !print *,"num_defined_descr = ",num_defined_descr
    !print *,"get() result: ",get_num_descr_l2b_geoloc(max_num_profiles, &
    !                                                  num_rangebins)
    !stop 1

  end subroutine define_descr_list_l2b_geoloc
    !  #]
  subroutine bufr_fill_l2b_geoloc(BufrMsg,L2B_Geoloc_ADS,&
                                  max_num_profiles,num_rangebins,error_flag)
    !  #[
    ! values array will be modified after execution of this subroutine
    type(BufrMessageType),     intent(inout) :: BufrMsg
    type(L2B_Geoloc_ADS_type), intent(in)    :: L2B_Geoloc_ADS
    integer,                   intent(in)    :: max_num_profiles
    integer,                   intent(in)    :: num_rangebins
    integer,                   intent(out)   :: error_flag

    ! local variable
    real(r8_) :: val

    ! init
    error_flag = no_error

    print *,"*** filling Geolocation section ***"

    val = real(BCODE_DATA_GEO,r8_)
    call fill_one_element(BufrMsg, val, ADM_data_section, "ADM_data_section", &
                          error_flag)
    if (error_flag .ne. no_error) return

    call bufr_fill_l2b_geoloc_1chan(BufrMsg,&
                   L2B_Geoloc_ADS%Mie_Geolocation,&
                   channel          = mie_channel,&
                   num_profiles     = int(L2B_Geoloc_ADS%N_Obs_Mie_Actual),&
                   max_num_profiles = max_num_profiles, &
                   num_rangebins    = num_rangebins, &
                   error_flag       = error_flag)
    if (error_flag .ne. no_error) return

    call bufr_fill_l2b_geoloc_1chan(BufrMsg,&
                   L2B_Geoloc_ADS%Mie_Geolocation,&
                   channel          = rayleigh_channel,&
                   num_profiles     = int(L2B_Geoloc_ADS%N_Obs_Rayleigh_Actual),&
                   max_num_profiles = max_num_profiles, &
                   num_rangebins    = num_rangebins, &
                   error_flag       = error_flag)
    if (error_flag .ne. no_error) return

  end subroutine bufr_fill_l2b_geoloc
    !  #]
  !--------
end module bufr_l2b_geoloc
