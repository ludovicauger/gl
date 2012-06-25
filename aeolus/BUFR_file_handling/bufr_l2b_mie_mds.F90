module bufr_l2b_mie_mds
  !  #[ Documentation
  !
  ! a module to define, encode and decode the l2b mie mds items 
  ! Implemented according to the definition in:
  !    AE-TN-ECMWF-L2BP-0072-TEMPLATE_20080229_BufrDefn_Iss1.1.pdf
  !
  ! Written by: J. de Kloe, KNMI
  !
  ! Modifications:
  ! 11-Aug-2009 J. de Kloe  Initial version
  ! 12-Aug-2009 J. de Kloe  In working order now
  ! 14-Sep-2009 J. de Kloe  Bugfix in bufr_fill_l2b_mie_mds_1prof
  ! 22-Mar-2010 J. de Kloe  phase out Mie_Error_Quantifier
  !
  !  #]
  !  #[ modules used
  use bufrwrapper, only: BufrMessageType, AddBufrDescriptor, &
                         fill_one_element, skip_filling_items
  use ErrorHandler, only: no_error
  use Numerics, only : r8_, missing_indicator_real

  ! generic entries
  use adm_bufr_descr_codes, only: &
       get_replication_code

  ! ADM specific entries
  USE adm_bufr_descr_codes, only: &
       ADM_receiver_channel, &            ! 017001
       ADM_height_bin_index, &            ! 017003
       ADM_wind_velocity, &               ! 017122
       ADM_wind_velocity_error, &         ! 017123
       ADM_wind_validity_code, &          ! 017124
       ADM_bin_integration_length         ! 017042

  use bufr_ee_code_tables, only: &
       BCODE_CHANNEL_MIE, L2B_WIND_VALID, L2B_WIND_INVALID

  use l2b_mie_mds, only: L2B_Mie_MDS_type, Mie_Profile_type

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
  function get_num_descr_l2b_mie_mds_1prof(num_rangebins) &
                                           result(num_descr)
    !  #[
    integer, intent(in) :: num_rangebins
    integer             :: num_descr
    
    num_descr = 5*num_rangebins

  end function get_num_descr_l2b_mie_mds_1prof
    !  #]
  subroutine def_descrlist_l2b_mie_mds_1prof(BufrMsg, num_rangebins, &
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
    repl_code = get_replication_code(num_descriptors=5,&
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

   ! account for the replication
    num_defined_descr = num_defined_descr*num_rangebins

  end subroutine def_descrlist_l2b_mie_mds_1prof
    !  #]
  subroutine bufr_fill_l2b_mie_mds_1prof(BufrMsg, num_rangebins, &
                                         Mie_Profile, error_flag)
    !  #[
    type(BufrMessageType),  intent(inout) :: BufrMsg
    integer,                intent(in)    :: num_rangebins
    type(Mie_Profile_Type), intent(in)    :: Mie_Profile
    integer,                intent(out)   :: error_flag

    ! local variables
    integer(IntAs)  :: val_IntAs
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

       val_IntAs = Mie_Profile%Height_Bin(i)%Mie_Wind_Velocity
       ! since we have not filled most of our pcd flags the most
       ! usefull way to retrieve the wind validity is just to 
       ! check for missing:
       val = L2B_WIND_VALID
       if (val_IntAs .eq. missing_indicator_IntAs) val = L2B_WIND_INVALID

       call fill_one_element(BufrMsg, val, ADM_wind_validity_code, &
                             "ADM_los_validity_code", error_flag, &
                             int_encode=.true.)
       if (error_flag .ne. no_error) return      

       val_IntAs = Mie_Profile%Height_Bin(i)%Mie_Wind_Velocity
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

       !val_IntAus = Mie_Profile%Height_Bin(i)%Mie_Error_Quantifier
       !if (val_IntAus .eq. missing_indicator_IntAus) then
          val = missing_indicator_real
       !else
       !   val = val_IntAus ! in [cm/s]
       !end if
       call fill_one_element(BufrMsg, val, ADM_wind_velocity_error, &
                             "ADM_wind_velocity_error", error_flag)
       if (error_flag .ne. no_error) return  

       val_IntAul = Mie_Profile%Height_Bin(i)%Integration_Length
       if (val_IntAul .eq. missing_indicator_IntAul) then
          val = missing_indicator_real
       else
          val = val_IntAul
       end if
       call fill_one_element(BufrMsg, val, ADM_bin_integration_length, &
                             "ADM_bin_integration_length", error_flag)
       if (error_flag .ne. no_error) return  

    end do bin_loop

  end subroutine bufr_fill_l2b_mie_mds_1prof
    !  #]
  subroutine skip_fill_l2b_mie_mds_1prof(BufrMsg,num_rangebins,error_flag)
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

       ! skip a total of 5 items
       call skip_filling_items(BufrMsg,5,error_flag)
       if (error_flag .ne. no_error) return

    end do bin_loop

  end subroutine skip_fill_l2b_mie_mds_1prof
    !  #]
  !--------
  function get_num_descr_l2b_mie_mds(max_num_profiles,num_rangebins) &
                                     result(num_descr)
    !  #[
        integer, intent(in) :: max_num_profiles
    integer, intent(in) :: num_rangebins
    integer             :: num_descr

    ! after descriptor expansion !
    num_descr = 1 + &
                get_num_descr_l2b_mie_mds_1prof(num_rangebins)*&
                max_num_profiles

  end function get_num_descr_l2b_mie_mds
    !  #]
  subroutine def_descr_list_l2b_mie_mds(BufrMsg, max_num_profiles,&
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

    print *,"defining descriptor list for L2B Mie MDS section"

    ! ADM RECEIVER CHANNEL [CODE TABLE 017001]
    call AddBufrDescriptor(BufrMsg,ADM_receiver_channel,error_flag)
    if (error_flag .ne. no_error) return

    num_defined_descr = num_defined_descr + 1

    ! replicate the profiles
    repl_code = get_replication_code(num_descriptors=6,&
                                     num_repeats=max_num_profiles)
    call AddBufrDescriptor(BufrMsg,repl_code,error_flag)
    if (error_flag .ne. no_error) return

    ! this one will add 5 unexpanded descriptors
    call def_descrlist_l2b_mie_mds_1prof(BufrMsg, num_rangebins, &
                                         num_descr, error_flag)
    if (error_flag .ne. no_error) return

    ! account for the replication
    num_defined_descr = num_defined_descr + max_num_profiles*num_descr

    !print *,"num_defined_descr = ",num_defined_descr
    !print *,"get() result: ",get_num_descr_l2b_mie_mds(max_num_profiles,&
    !                                                   num_rangebins)
    !stop 1

  end subroutine def_descr_list_l2b_mie_mds
    !  #]
  subroutine bufr_fill_l2b_mie_mds(BufrMsg, L2B_Mie_MDS, &
                                   max_num_profiles, num_rangebins, &
                                   error_flag)
    !  #[
    type(BufrMessageType),       intent(inout) :: BufrMsg
    type(L2B_Mie_MDS_type),      intent(in)    :: L2B_Mie_MDS
    integer,                     intent(in)    :: max_num_profiles
    integer,                     intent(in)    :: num_rangebins
    integer,                     intent(out)   :: error_flag

    ! local variable
    real(r8_) :: val
    integer   :: i, num_profiles

    ! init
    error_flag = no_error

    print *,"* filling Mie MDS section *"

    val = real(BCODE_CHANNEL_MIE,r8_)
    call fill_one_element(BufrMsg, val, ADM_receiver_channel, &
                          "ADM_receiver_channel", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return

    num_profiles     = int(L2B_Mie_MDS%N_Obs_Mie_Actual)
    
    prof_loop: do i=1,max_num_profiles
       if (i .le. num_profiles) then
          print *,"filling profile nr. ",i
          call bufr_fill_l2b_mie_mds_1prof(BufrMsg, num_rangebins, &
                                           L2B_Mie_MDS%Mie_Profile(i),&
                                           error_flag)
          if (error_flag .ne. no_error) return
       else
          print *,"skip filling profile nr. ",i
          ! this profile is not in use, but still the index to the values
          ! array must be incremented, which is done by this subroutine
          call skip_fill_l2b_mie_mds_1prof(BufrMsg,num_rangebins,error_flag)
          if (error_flag .ne. no_error) return
       end if
    end do prof_loop

  end subroutine bufr_fill_l2b_mie_mds
    !  #]
  !--------
end module bufr_l2b_mie_mds
