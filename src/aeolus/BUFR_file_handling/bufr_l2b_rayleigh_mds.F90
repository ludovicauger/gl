module bufr_l2b_rayleigh_mds
  !  #[ Documentation
  !
  ! a module to define, encode and decode the l2b rayleigh mds items 
  ! Implemented according to the definition in:
  !    AE-TN-ECMWF-L2BP-0072-TEMPLATE_20080229_BufrDefn_Iss1.1.pdf
  !
  ! Written by: J. de Kloe, KNMI
  !
  ! Modifications:
  ! 11-Aug-2009 J. de Kloe  Initial version
  ! 12-Aug-2009 J. de Kloe  In working order now
  ! 14-Sep-2009 J. de Kloe  Bugfix in bufr_fill_l2b_ray_mds_1prof
  ! 22-Mar-2010 J. de Kloe  phase out Rayleigh_Error_Quantifier
  !
  !  #]
  !  #[ modules used
  use bufrwrapper, only: BufrMessageType, AddBufrDescriptor, &
                         fill_one_element, skip_filling_items
  use ErrorHandler, only: no_error
  use Numerics, only : r8_, missing_indicator_real

  ! generic entries
  use adm_bufr_descr_codes, only: &
       DD_pressure, &       ! 007004
       DD_temperature, &    ! 012001
       get_replication_code

  ! ADM specific entries
  USE adm_bufr_descr_codes, only: &
       ADM_receiver_channel, &            ! 017001
       ADM_height_bin_index, &            ! 017003
       ADM_wind_velocity, &               ! 017122
       ADM_wind_velocity_error, &         ! 017123
       ADM_wind_validity_code, &          ! 017124
       ADM_bin_integration_length, &      ! 017042
       ADM_deriv_wind_to_pressure, &      ! 017130
       ADM_deriv_wind_to_temperature, &   ! 017131
       ADM_deriv_wind_to_backscatter, &   ! 017132
       ADM_backscatter_high_accuracy      ! 017020

  use bufr_ee_code_tables, only: &
       BCODE_CHANNEL_RAY, L2B_WIND_VALID, L2B_WIND_INVALID

  use l2b_rayleigh_mds, only: L2B_Rayleigh_MDS_type, Rayleigh_Profile_type

  use ee_cfi_datatypes, only: &
       IntAs,  missing_indicator_IntAs,  &
       IntAus, missing_indicator_IntAus, &
       IntAul, missing_indicator_IntAul

  !  #]
  !  #[ variables and parameters
  implicit none 

  !  #]
contains
  !--------
  function get_num_descr_l2b_ray_mds_1prof(num_rangebins) &
                                           result(num_descr)
    !  #[
    integer, intent(in) :: num_rangebins
    integer             :: num_descr
    
    num_descr = 11*num_rangebins

  end function get_num_descr_l2b_ray_mds_1prof
    !  #]
  subroutine def_descrlist_l2b_ray_mds_1prof(BufrMsg, num_rangebins, &
                                             num_defined_descr, error_flag)
    !  #[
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
    repl_code = get_replication_code(num_descriptors=11,&
                                     num_repeats=num_rangebins)

    call AddBufrDescriptor(BufrMsg,repl_code,error_flag)
    if (error_flag .ne. no_error) return

    ! ADM HEIGHT BIN INDEX [NUMERIC]
    call AddBufrDescriptor(BufrMsg,ADM_height_bin_index,error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + 1

    call AddBufrDescriptor(BufrMsg,ADM_wind_validity_code,error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + 1

    call AddBufrDescriptor(BufrMsg,ADM_wind_velocity,error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + 1

    call AddBufrDescriptor(BufrMsg,ADM_wind_velocity_error,error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + 1

    call AddBufrDescriptor(BufrMsg,ADM_bin_integration_length,error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + 1

    call AddBufrDescriptor(BufrMsg,ADM_deriv_wind_to_pressure,error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + 1

    call AddBufrDescriptor(BufrMsg,ADM_deriv_wind_to_temperature,error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + 1

    call AddBufrDescriptor(BufrMsg,ADM_deriv_wind_to_backscatter,error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + 1

    call AddBufrDescriptor(BufrMsg,DD_pressure,error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + 1

    call AddBufrDescriptor(BufrMsg,DD_temperature,error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + 1

    call AddBufrDescriptor(BufrMsg,ADM_backscatter_high_accuracy,error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + 1

    ! account for the replication
    num_defined_descr = num_defined_descr*num_rangebins

  end subroutine def_descrlist_l2b_ray_mds_1prof
    !  #]
  subroutine bufr_fill_l2b_ray_mds_1prof(BufrMsg, num_rangebins, &
                                         Rayleigh_Profile, error_flag,&
                                         workaround_zero_rho)
    !  #[
    type(BufrMessageType),       intent(inout) :: BufrMsg
    integer,                     intent(in)    :: num_rangebins
    type(Rayleigh_Profile_Type), intent(in)    :: Rayleigh_Profile
    integer,                     intent(out)   :: error_flag
    logical, optional,           intent(in)    :: workaround_zero_rho

    ! local variables
    integer(IntAs)  :: val_IntAs
    integer(IntAus) :: val_IntAus
    integer(IntAul) :: val_IntAul
    integer        :: i
    real(r8_)      :: val

    ! init
    error_flag = no_error

    bin_loop: do i=1,num_rangebins
       !print *,"filling bin: ",i

       val = real(i,r8_)
       call fill_one_element(BufrMsg, val, ADM_height_bin_index, &
                             "ADM_height_bin_index", error_flag, &
                             int_encode=.true.)
       if (error_flag .ne. no_error) return

       val_IntAs = Rayleigh_Profile%Height_Bin(i)%Rayleigh_Wind_Velocity
       ! since we have not filled most of our pcd flags the most
       ! usefull way to retrieve the wind validity is just to 
       ! check for missing:
       val = L2B_WIND_VALID
       if (val_IntAs .eq. missing_indicator_IntAs) val = L2B_WIND_INVALID

       call fill_one_element(BufrMsg, val, ADM_wind_validity_code, &
                             "ADM_los_validity_code", error_flag, &
                             int_encode=.true.)
       if (error_flag .ne. no_error) return      

       val_IntAs = Rayleigh_Profile%Height_Bin(i)%Rayleigh_Wind_Velocity
       if (val_IntAs .eq. missing_indicator_IntAs) then
          val = missing_indicator_real
       else
          val = val_IntAs ! in [cm/s]
       end if
       call fill_one_element(BufrMsg, val, ADM_wind_velocity, &
                             "ADM_wind_velocity", error_flag)
       if (error_flag .ne. no_error) return  
       
       ! this item has been phased out, so the template need
       ! to be modified to reflect this as well

       !val_IntAus = Rayleigh_Profile%Height_Bin(i)%Rayleigh_Error_Quantifier
       !if (val_IntAus .eq. missing_indicator_IntAus) then
          val = missing_indicator_real
       !else
       !   val = val_IntAus ! in [cm/s]
       !end if
       call fill_one_element(BufrMsg, val, ADM_wind_velocity_error, &
                             "ADM_wind_velocity_error", error_flag)
       if (error_flag .ne. no_error) return  

       val_IntAul = Rayleigh_Profile%Height_Bin(i)%Integration_Length
       if (val_IntAul .eq. missing_indicator_IntAul) then
          val = missing_indicator_real
       else
          val = val_IntAul
       end if
       call fill_one_element(BufrMsg, val, ADM_bin_integration_length, &
                             "ADM_bin_integration_length", error_flag)
       if (error_flag .ne. no_error) return  

       val_IntAs = Rayleigh_Profile%Height_Bin(i)%Rayleigh_Wind_to_Pressure
       if (val_IntAs .eq. missing_indicator_IntAs) then
          val = missing_indicator_real
       else
          val = val_IntAs ! in [10^-6 m/s/Pa]
       end if
       call fill_one_element(BufrMsg, val, ADM_deriv_wind_to_pressure, &
                             "ADM_deriv_wind_to_pressure", error_flag)
       if (error_flag .ne. no_error) return

       val_IntAs = Rayleigh_Profile%Height_Bin(i)%Rayleigh_Wind_to_Temperature
       if (val_IntAs .eq. missing_indicator_IntAs) then
          val = missing_indicator_real
       else
          val = val_IntAs ! in [cm/s/K]
       end if
       call fill_one_element(BufrMsg, val, ADM_deriv_wind_to_temperature, &
                             "ADM_deriv_wind_to_temperature", error_flag)
       if (error_flag .ne. no_error) return

       val_IntAs = Rayleigh_Profile%Height_Bin(i)%Rayleigh_Wind_to_Backscat_Ratio
       if (val_IntAs .eq. missing_indicator_IntAs) then
          val = missing_indicator_real
       else
          val = val_IntAs ! in [cm/s]
       end if
       call fill_one_element(BufrMsg, val, ADM_deriv_wind_to_backscatter, &
                             "ADM_deriv_wind_to_backscatter", error_flag)
       if (error_flag .ne. no_error) return

       val_IntAul = Rayleigh_Profile%Height_Bin(i)%Reference_Pressure
       if (val_IntAs .eq. missing_indicator_IntAul) then
          val = missing_indicator_real
       else
          val = val_IntAul ! in [Pa]
       end if
       call fill_one_element(BufrMsg, val, DD_pressure, &
                             "DD_pressure", error_flag)
       if (error_flag .ne. no_error) return

       val_IntAus = Rayleigh_Profile%Height_Bin(i)%Reference_Temperature
       if (val_IntAs .eq. missing_indicator_IntAus) then
          val = missing_indicator_real
       else
          val = val_IntAus*1.e-2_r8_ ! convert [10^-2 K] to [K]
       end if
       call fill_one_element(BufrMsg, val, DD_temperature, &
                             "DD_temperature", error_flag)
       if (error_flag .ne. no_error) return

       val_IntAul = Rayleigh_Profile%Height_Bin(i)%Reference_Backscatter_Ratio
       if (val_IntAul .eq. missing_indicator_IntAul) then
          val = missing_indicator_real
       else
          val = val_IntAul*1.e-6_r8_ ! convert [10^-6] to [10^0]
       end if

       if (present(workaround_zero_rho)) then
          if (workaround_zero_rho) then
             ! it seems we have some zero backscatter values filled in here
             ! so use this workaround to allow this for now....
             if (val .le. 0._r8_) then
                print *,"WARNING: convert non-positive rho to missing, "//&
                     "to allow dB encoding for bin ",i
                val = missing_indicator_real
             end if
          end if
       end if

       ! store using [dB]
       call fill_one_element(BufrMsg, val, ADM_backscatter_high_accuracy, &
                             "ADM_backscatter_high_accuracy", error_flag, &
                             dB_encode=.true.)
       if (error_flag .ne. no_error) return

    end do bin_loop

  end subroutine bufr_fill_l2b_ray_mds_1prof
    !  #]
  subroutine skip_fill_l2b_ray_mds_1prof(BufrMsg,num_rangebins,error_flag)
    !  #[
    type(BufrMessageType),  intent(inout) :: BufrMsg
    integer,                intent(in)    :: num_rangebins
    integer,                intent(out)   :: error_flag

    ! local variables
    integer :: i

    ! init
    error_flag = no_error

    bin_loop: do i=1,num_rangebins
       !print *,"skipping bin: ",i

       ! skip a total of 11 items
       call skip_filling_items(BufrMsg,11,error_flag)
       if (error_flag .ne. no_error) return

    end do bin_loop

  end subroutine skip_fill_l2b_ray_mds_1prof
    !  #]
  !--------
  function get_num_descr_l2b_ray_mds(max_num_profiles,num_rangebins) &
                                     result(num_descr)
    !  #[
        integer, intent(in) :: max_num_profiles
    integer, intent(in) :: num_rangebins
    integer             :: num_descr

    ! after descriptor expansion !
    num_descr = 1 + &
                get_num_descr_l2b_ray_mds_1prof(num_rangebins)*&
                max_num_profiles

  end function get_num_descr_l2b_ray_mds
    !  #]
  subroutine def_descr_list_l2b_ray_mds(BufrMsg, max_num_profiles,&
                                        num_rangebins, num_defined_descr, &
                                        error_flag)
    !  #[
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

    print *,"defining descriptor list for L2B Rayleigh MDS section"

    ! ADM RECEIVER CHANNEL [CODE TABLE 017001]
    call AddBufrDescriptor(BufrMsg,ADM_receiver_channel,error_flag)
    if (error_flag .ne. no_error) return

    num_defined_descr = num_defined_descr + 1

    ! WARNING:
    ! if you have the num_descriptors wrong, and the first replication
    ! has less elements than the second one (I had 6,11 in stead of 12,11
    ! by mistake) than the BUFR library will be trapped in an ENDLESS
    ! loop when expanding the descriptor list, and no warning whatsoever
    ! on this condition will be issued .....
    ! (note that the second replication is hidden inside
    !  def_descrlist_l2b_ray_mds_1prof here)

    ! replicate the profiles
    repl_code = get_replication_code(num_descriptors=12,&
                                     num_repeats=max_num_profiles)
    call AddBufrDescriptor(BufrMsg,repl_code,error_flag)
    if (error_flag .ne. no_error) return

    ! this one will add 5 unexpanded descriptors
    call def_descrlist_l2b_ray_mds_1prof(BufrMsg, num_rangebins, &
                                         num_descr, error_flag)
    if (error_flag .ne. no_error) return

    ! account for the replication
    num_defined_descr = num_defined_descr + max_num_profiles*num_descr

    !print *,"num_defined_descr = ",num_defined_descr
    !print *,"get() result: ",get_num_descr_l2b_ray_mds(max_num_profiles,&
    !                                                   num_rangebins)
    !stop 1

  end subroutine def_descr_list_l2b_ray_mds
    !  #]
  subroutine bufr_fill_l2b_rayleigh_mds(BufrMsg, L2B_Rayleigh_MDS, &
                                        max_num_profiles, num_rangebins, &
                                        error_flag,workaround_zero_rho)
    !  #[
    type(BufrMessageType),       intent(inout) :: BufrMsg
    type(L2B_Rayleigh_MDS_type), intent(in)    :: L2B_Rayleigh_MDS
    integer,                     intent(in)    :: max_num_profiles
    integer,                     intent(in)    :: num_rangebins
    integer,                     intent(out)   :: error_flag
    logical, optional,           intent(in)    :: workaround_zero_rho

    ! local variable
    real(r8_) :: val
    integer   :: i, num_profiles

    ! init
    error_flag = no_error

    print *,"* filling Rayleigh MDS section *"

    val = real(BCODE_CHANNEL_RAY,r8_)
    call fill_one_element(BufrMsg, val, ADM_receiver_channel, &
                          "ADM_receiver_channel", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return

    num_profiles     = int(L2B_Rayleigh_MDS%N_Obs_Rayleigh_Actual)
    
    prof_loop: do i=1,max_num_profiles
       if (i .le. num_profiles) then
          print *,"filling profile nr. ",i
          call bufr_fill_l2b_ray_mds_1prof(BufrMsg, num_rangebins, &
                                           L2B_Rayleigh_MDS%Rayleigh_Profile(i),&
                                           error_flag,workaround_zero_rho)
          if (error_flag .ne. no_error) return
       else
          print *,"skip filling profile nr. ",i
          ! this profile is not in use, but still the index to the values
          ! array must be incremented, which is done by this subroutine
          call skip_fill_l2b_ray_mds_1prof(BufrMsg,num_rangebins,error_flag)
          if (error_flag .ne. no_error) return
       end if
    end do prof_loop

  end subroutine bufr_fill_l2b_rayleigh_mds
    !  #]
  !--------
end module bufr_l2b_rayleigh_mds
