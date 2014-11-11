module bufr_l2b_pcd
  !  #[ Documentation
  !
  ! a module to define, encode and decode the l2b pcd items
  ! Implemented according to the definition in:
  !    AE-TN-ECMWF-L2BP-0072-TEMPLATE_20080229_BufrDefn_Iss1.1.pdf
  ! NOTE however the deviation from this document
  ! as explained in subroutine: define_descr_list_l2b_pcd
  !
  ! Written by: J. de Kloe, KNMI
  !
  ! Modifications:
  ! 11-Aug-2009 J. de Kloe  Initial version
  ! 22-Mar-2010 J. de Kloe  phase out Mie/Rayleigh_Error_Quantifier
  !                         and replace them by the corresponding
  !                         PCD fields
  ! 06-Jan-2012 J. de Kloe  adapt to renaming of l2b_pcd structure
  !  #]
  !  #[ modules used
  use bufrwrapper, only: BufrMessageType, AddBufrDescriptor, &
                         fill_one_element, skip_filling_items
  use ErrorHandler, only: no_error, error_writing_file
  !, error_programming
  use Numerics, only : r8_, missing_indicator_real

  ! generic entries
  use adm_bufr_descr_codes, only: &
       get_replication_code

  ! ADM specific entries
  USE adm_bufr_descr_codes, only: &
       ADM_receiver_channel, &            ! 017001
       ADM_data_section, &                ! 017002
       ADM_height_bin_index, &            ! 017003
       ADM_instrum_target_pos_signific, & ! 017005
       ADM_los_velocity_error, &          ! 017063
       ADM_L2B_bin_classification_flag, & ! 017145
       ADM_L2B_background_flag            ! 017149

  use bufr_ee_code_tables, only: BCODE_DATA_PCD, BCODE_CHANNEL_MIE, &
       BCODE_CHANNEL_RAY, L2B_CLASS_CLEAR, L2B_CLASS_CLOUD, &
       L2B_NO_BACKGROUND, L2B_HIGH_BACKGROUND

  !use l2b_pcd_ads, only: L2B_PCD_ADS_type
  ! this one is now split into 3 parts (first 2 not exported to BUFR):
  !use l2b_amd_pcd_ads, only: L2B_AMD_PCD_ADS_type
  !use l2b_brc_pcd_ads, only: L2B_BRC_PCD_ADS_type
  use l2b_wind_pcd_ads, only: L2B_Wind_PCD_ADS_type, &
       Obs_Mie_QC_Type, Obs_Rayleigh_QC_Type

  use l2b_mie_mds, only: L2B_Mie_MDS_type, Mie_Profile_type
  use l2b_rayleigh_mds, only: L2B_Rayleigh_MDS_type, Rayleigh_Profile_type
  use l2b_parameters, only: Obs_Type_clear_returns, Obs_Type_cloudy_returns
  use ee_cfi_datatypes, only: IntAus, missing_indicator_IntAus
  !  #]
  !  #[ variables and parameters
  implicit none

  !  #]
contains
  !--------
  function get_num_descr_l2bpcdclass_1prof(num_rangebins) result(num_descr)
    !  #[
    integer, intent(in) :: num_rangebins
    integer             :: num_descr

    num_descr = 2*num_rangebins
  end function get_num_descr_l2bpcdclass_1prof
    !  #]
  subroutine def_descrlist_l2bpcdclass_1prof(BufrMsg, num_rangebins, &
                                             num_defined_descr, error_flag)
    !  #[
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

    ! classification flag
    call AddBufrDescriptor(BufrMsg,ADM_L2B_bin_classification_flag,error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + 1

    ! account for the replication
    num_defined_descr = num_defined_descr*num_rangebins
    ! = get_num_descr_l2b_pcd_class_1prof(num_rangebins)

  end subroutine def_descrlist_l2bpcdclass_1prof
    !  #]
  subroutine bufr_fill_l2bpcdclass_1profmie(BufrMsg, num_rangebins, &
                                            Mie_Profile,error_flag)
    !  #[
    type(BufrMessageType),  intent(inout) :: BufrMsg
    integer,                intent(in)    :: num_rangebins
    type(Mie_Profile_type), intent(in)    :: Mie_Profile
    integer,                intent(out)   :: error_flag

    ! local variables
    real(r8_) :: val
    integer :: i

    ! init
    error_flag = no_error

    bin_loop: do i=1,num_rangebins
       !print *,"filling bin: ",i
       
       val = real(i,r8_)
       call fill_one_element(BufrMsg, val, ADM_height_bin_index, &
                             "ADM_height_bin_index", error_flag, &
                             int_encode=.true.)
       if (error_flag .ne. no_error) return
       ! Note that this obs_type is identical for all rangebins
       ! within a given profile, so this "val" could be filled
       ! outside the bin_loop.
       select case (Mie_Profile%Obs_Type)
       case(Obs_Type_clear_returns)  ; val = real(L2B_CLASS_CLEAR,r8_)
       case(Obs_Type_cloudy_returns) ; val = real(L2B_CLASS_CLOUD,r8_)
       ! NOT YET DEFINED CASES:
       !case() ; val = real(L2B_CLASS_CLOUD_ABOVE,r8_)
       !case() ; val = real(L2B_CLASS_MAYBE_CLOUD,r8_)
       !case() ; val = real(L2B_CLASS_AEROSOL,r8_)
       !case() ; val = real(L2B_CLASS_PRECIPITATION,r8_)
       !case() ; val = real(L2B_CLASS_NO_EXTINCTION,r8_)
       !case() ; val = real(L2B_CLASS_UNKNOWN_SCATTERER,r8_)
       !case() ; val = real(L2B_CLASS_BROKEN_CLOUDS,r8_)
       case default
          print *,"ERROR in bufr_fill_l2bpcdclass_1profmie: "
          print *,"Unknown classification type: ",Mie_Profile%Obs_Type
          error_flag = error_writing_file
          return
       end select
       call fill_one_element(BufrMsg, val, ADM_L2B_bin_classification_flag, &
                             "ADM_L2B_bin_classification_flag", error_flag,&
                             int_encode=.true.)
       if (error_flag .ne. no_error) return

    end do bin_loop

  end subroutine bufr_fill_l2bpcdclass_1profmie
    !  #]
  subroutine bufr_fill_l2bpcdclass_1profray(BufrMsg, num_rangebins, &
                                            Rayleigh_Profile,error_flag)
    !  #[
    type(BufrMessageType),       intent(inout) :: BufrMsg
    integer,                     intent(in)    :: num_rangebins
    type(Rayleigh_Profile_type), intent(in)    :: Rayleigh_Profile
    integer,                     intent(out)   :: error_flag

    ! local variables
    real(r8_) :: val
    integer :: i

    ! init
    error_flag = no_error

    bin_loop: do i=1,num_rangebins
       !print *,"filling bin: ",i

       val = real(i,r8_)
       call fill_one_element(BufrMsg, val, ADM_height_bin_index, &
                             "ADM_height_bin_index", error_flag, &
                             int_encode=.true.)
       if (error_flag .ne. no_error) return

       ! Note that this obs_type is identical for all rangebins
       ! within a given profile, so this "val" could be filled
       ! outside the bin_loop.
       select case (Rayleigh_Profile%Obs_Type)
       case(Obs_Type_clear_returns)  ; val = real(L2B_CLASS_CLEAR,r8_)
       case(Obs_Type_cloudy_returns) ; val = real(L2B_CLASS_CLOUD,r8_)
       ! NOT YET DEFINED CASES:
       !case() ; val = real(L2B_CLASS_CLOUD_ABOVE,r8_)
       !case() ; val = real(L2B_CLASS_MAYBE_CLOUD,r8_)
       !case() ; val = real(L2B_CLASS_AEROSOL,r8_)
       !case() ; val = real(L2B_CLASS_PRECIPITATION,r8_)
       !case() ; val = real(L2B_CLASS_NO_EXTINCTION,r8_)
       !case() ; val = real(L2B_CLASS_UNKNOWN_SCATTERER,r8_)
       !case() ; val = real(L2B_CLASS_BROKEN_CLOUDS,r8_)
       case default
          print *,"ERROR in bufr_fill_l2bpcdclass_1profray: "
          print *,"Unknown classification type: ",Rayleigh_Profile%Obs_Type
          error_flag = error_writing_file
          return
       end select
       call fill_one_element(BufrMsg, val, ADM_L2B_bin_classification_flag, &
                             "ADM_L2B_bin_classification_flag", error_flag,&
                             int_encode=.true.)
       if (error_flag .ne. no_error) return
    end do bin_loop

  end subroutine bufr_fill_l2bpcdclass_1profray
    !  #]
  subroutine skip_fill_l2b_pcdclass_1prof(BufrMsg,num_rangebins,error_flag)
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
       ! skip a total of 2 items
       call skip_filling_items(BufrMsg,2,error_flag)
       if (error_flag .ne. no_error) return
    end do bin_loop

  end subroutine skip_fill_l2b_pcdclass_1prof
    !  #]
  !--------
  function get_num_descr_l2b_pcd_class(max_num_profiles, num_rangebins) &
                                       result(num_descr)
    !  #[
    integer, intent(in) :: max_num_profiles
    integer, intent(in) :: num_rangebins
    integer             :: num_descr

    ! after descriptor expansion !
    num_descr = 1 + &
                get_num_descr_l2bpcdclass_1prof(num_rangebins)*&
                max_num_profiles

  end function get_num_descr_l2b_pcd_class
    !  #]
  subroutine def_descr_list_l2b_pcd_class(BufrMsg, max_num_profiles,&
                                          num_rangebins, num_defined_descr, &
                                          error_flag)
    !  #[ define L2B PCD Classification type for 1 channel only (Mie/Rayl)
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

    ! item added by JK:
    ! ADM RECEIVER CHANNEL [CODE TABLE 017001]
    call AddBufrDescriptor(BufrMsg,ADM_receiver_channel,error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + 1

    ! replicate the profiles
    repl_code = get_replication_code(num_descriptors=3,&
                                     num_repeats=max_num_profiles)
    call AddBufrDescriptor(BufrMsg,repl_code,error_flag)
    if (error_flag .ne. no_error) return

    ! this one will add 3 unexpanded descriptors
    call def_descrlist_l2bpcdclass_1prof(BufrMsg, num_rangebins, &
                                         num_descr, error_flag)
    if (error_flag .ne. no_error) return
    ! account for the replication
    num_defined_descr = num_defined_descr + max_num_profiles* num_descr
    ! = get_num_descr_l2b_pcd_class(max_num_profiles, num_rangebins)

   end subroutine def_descr_list_l2b_pcd_class
    !  #]
  subroutine bufr_fill_l2b_pcd_mie_class(BufrMsg,Mie_Profile,&
                               num_profiles, max_num_profiles, &
                               num_rangebins, error_flag)
    !  #[
    type(BufrMessageType),  intent(inout) :: BufrMsg
    type(Mie_Profile_type), &
              dimension(:), intent(in)    :: Mie_Profile
    integer,                intent(in)    :: num_profiles
    integer,                intent(in)    :: max_num_profiles
    integer,                intent(in)    :: num_rangebins
    integer,                intent(out)   :: error_flag

    ! local variable
    real(r8_) :: val
    integer   :: i

    ! init
    error_flag = no_error
    print *,"filling class for Mie channel:"
    val = real(BCODE_CHANNEL_MIE,r8_)
    call fill_one_element(BufrMsg, val, ADM_receiver_channel, &
                          "ADM_receiver_channel", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return

    prof_loop: do i=1,max_num_profiles
       if (i .le. num_profiles) then
          print *,"filling profile nr. ",i
          call bufr_fill_l2bpcdclass_1profmie(BufrMsg, num_rangebins, &
                                              Mie_Profile(i),error_flag)
          if (error_flag .ne. no_error) return
       else
          print *,"skip filling profile nr. ",i
          ! this profile is not in use, but still the index to the values
          ! array must be incremented, which is done by this subroutine
          call skip_fill_l2b_pcdclass_1prof(BufrMsg,num_rangebins,error_flag)
          if (error_flag .ne. no_error) return
       end if
    end do prof_loop

  end subroutine bufr_fill_l2b_pcd_mie_class
    !  #]
  subroutine bufr_fill_l2b_pcd_ray_class(BufrMsg,Rayleigh_Profile,&
                               num_profiles, max_num_profiles, &
                               num_rangebins, error_flag)
    !  #[
    type(BufrMessageType),  intent(inout) :: BufrMsg
    type(Rayleigh_Profile_type), &
              dimension(:), intent(in)    :: Rayleigh_Profile
    integer,                intent(in)    :: num_profiles
    integer,                intent(in)    :: max_num_profiles
    integer,                intent(in)    :: num_rangebins
    integer,                intent(out)   :: error_flag

    ! local variable
    real(r8_) :: val
    integer   :: i

    ! init
    error_flag = no_error
    print *,"filling class for Rayleigh channel:"

    val = real(BCODE_CHANNEL_RAY,r8_)
    call fill_one_element(BufrMsg, val, ADM_receiver_channel, &
                          "ADM_receiver_channel", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return

    prof_loop: do i=1,max_num_profiles
       if (i .le. num_profiles) then
          print *,"filling profile nr. ",i
          call bufr_fill_l2bpcdclass_1profray(BufrMsg, num_rangebins, &
                                              Rayleigh_Profile(i),error_flag)
          if (error_flag .ne. no_error) return
       else
          print *,"skip filling profile nr. ",i
          ! this profile is not in use, but still the index to the values
          ! array must be incremented, which is done by this subroutine
          call skip_fill_l2b_pcdclass_1prof(BufrMsg,num_rangebins,error_flag)
          if (error_flag .ne. no_error) return
       end if
    end do prof_loop

  end subroutine bufr_fill_l2b_pcd_ray_class
    !  #]
  !--------
  function get_num_descr_l2b_pcd_1prof_qc(num_rangebins) result(num_descr)
    !  #[
    integer, intent(in) :: num_rangebins
    integer             :: num_descr

    num_descr = 2*num_rangebins

  end function get_num_descr_l2b_pcd_1prof_qc
    !  #]
  subroutine def_descrlist_l2b_pcd_1prof_qc(BufrMsg, num_rangebins, &
                                            num_defined_descr, error_flag)
    !  #[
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

    ! LOS velocity error
    call AddBufrDescriptor(BufrMsg,ADM_los_velocity_error,error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + 1

    ! account for the replication
    num_defined_descr = num_defined_descr*num_rangebins
    ! = get_num_descr_l2b_pcd_1prof_qc(num_rangebins)

  end subroutine def_descrlist_l2b_pcd_1prof_qc
    !  #]
  subroutine bufr_fill_l2b_pcd_1mieprof(BufrMsg, num_rangebins, &
                                        Obs_Mie_QC,error_flag)
    !  #[
    type(BufrMessageType), intent(inout) :: BufrMsg
    integer,               intent(in)    :: num_rangebins
    type(Obs_Mie_QC_Type), intent(in)    :: Obs_Mie_QC
    integer,               intent(out)   :: error_flag

    ! local variables
    real(r8_) :: val
    integer   :: i

    ! init
    error_flag = no_error

    bin_loop: do i=1,num_rangebins
       !print *,"filling bin: ",i
       val = real(i,r8_)
       call fill_one_element(BufrMsg, val, ADM_height_bin_index, &
                             "ADM_height_bin_index", error_flag, &
                             int_encode=.true.)
       if (error_flag .ne. no_error) return

       val = Obs_Mie_QC%Obs_Mie_Bin_QC(i)%Hlos_Error_Estimate
       !this one replaces the phased out variable:
       !Mie_Profile%Height_Bin(i)%Mie_Error_Quantifier

       call fill_one_element(BufrMsg, val, ADM_los_velocity_error, &
                             "ADM_los_velocity_error", error_flag)
       if (error_flag .ne. no_error) return
          end do bin_loop

  end subroutine bufr_fill_l2b_pcd_1mieprof
    !  #]
  subroutine bufr_fill_l2b_pcd_1rayprof(BufrMsg, num_rangebins, &
                                        Obs_Rayleigh_QC,error_flag)
    !  #[    
    type(BufrMessageType),      intent(inout) :: BufrMsg
    integer,                    intent(in)    :: num_rangebins
    type(Obs_Rayleigh_QC_Type), intent(in)    :: Obs_Rayleigh_QC
    integer,                    intent(out)   :: error_flag

    ! local variables
    real(r8_) :: val
    integer   :: i

    ! init
    error_flag = no_error

    bin_loop: do i=1,num_rangebins
       !print *,"filling bin: ",i
       val = real(i,r8_)
       call fill_one_element(BufrMsg, val, ADM_height_bin_index, &
                             "ADM_height_bin_index", error_flag, &
                             int_encode=.true.)
       if (error_flag .ne. no_error) return 

       val = Obs_Rayleigh_QC%Obs_Rayleigh_Bin_QC(i)%Hlos_Error_Estimate
       !this one replaces the phased out variable:
       !Rayleigh_Profile%Height_Bin(i)%Rayleigh_Error_Quantifier

       call fill_one_element(BufrMsg, val, ADM_los_velocity_error, &
                             "ADM_los_velocity_error", error_flag)
       if (error_flag .ne. no_error) return
    end do bin_loop

  end subroutine bufr_fill_l2b_pcd_1rayprof
    !  #]
  subroutine skip_fill_l2b_pcd_1prof(BufrMsg,num_rangebins,error_flag)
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
       ! skip a total of 2 items
       call skip_filling_items(BufrMsg,2,error_flag)
       if (error_flag .ne. no_error) return
    end do bin_loop

  end subroutine skip_fill_l2b_pcd_1prof
    !  #]
  !--------
  function get_num_descr_l2b_pcd_1chan_qc(max_num_profiles, num_rangebins) &
                                          result(num_descr)
    !  #[
    integer, intent(in) :: max_num_profiles
    integer, intent(in) :: num_rangebins
    integer             :: num_descr

    ! after descriptor expansion !
    num_descr = 1 + &
                get_num_descr_l2b_pcd_1prof_qc(num_rangebins)*&
                max_num_profiles + &
                1

  end function get_num_descr_l2b_pcd_1chan_qc
    !  #]
  subroutine def_descr_list_l2b_pcd_1chan_qc(BufrMsg, max_num_profiles,&
                                             num_rangebins, num_defined_descr,&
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

    ! ADM RECEIVER CHANNEL [CODE TABLE 017001]
    call AddBufrDescriptor(BufrMsg,ADM_receiver_channel,error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + 1
    ! replicate the profiles
    repl_code = get_replication_code(num_descriptors=3,&
                                     num_repeats=max_num_profiles)
    call AddBufrDescriptor(BufrMsg,repl_code,error_flag)
    if (error_flag .ne. no_error) return
    ! this one will add 3 unexpanded descriptors
    call def_descrlist_l2b_pcd_1prof_qc(BufrMsg, num_rangebins, &
                                        num_descr, error_flag)
    if (error_flag .ne. no_error) return
    ! account for the replication
    num_defined_descr = num_defined_descr + max_num_profiles* num_descr

    call AddBufrDescriptor(BufrMsg,ADM_L2B_background_flag,error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + 1

    ! = get_num_descr_l2b_pcd_mie_qc(max_num_profiles, num_rangebins)

   end subroutine def_descr_list_l2b_pcd_1chan_qc
    !  #]
  subroutine bufr_fill_l2b_pcd_mie_chan_qc(BufrMsg,Obs_Mie_QC,&
                               num_profiles, max_num_profiles, &
                               num_rangebins, error_flag)
    !  #[
    type(BufrMessageType),  intent(inout) :: BufrMsg
    type(Obs_Mie_QC_Type), &
              dimension(:), intent(in)    :: Obs_Mie_QC
    integer,                intent(in)    :: num_profiles
    integer,                intent(in)    :: max_num_profiles
    integer,                intent(in)    :: num_rangebins
    integer,                intent(out)   :: error_flag

    ! local variable
    real(r8_) :: val
    integer   :: i

    ! init
    error_flag = no_error
    print *,"filling pcd Mie channel:"
    val = real(BCODE_CHANNEL_MIE,r8_)
    call fill_one_element(BufrMsg, val, ADM_receiver_channel, &
                          "ADM_receiver_channel", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return

    prof_loop: do i=1,max_num_profiles
       if (i .le. num_profiles) then
          print *,"filling profile nr. ",i
          call bufr_fill_l2b_pcd_1mieprof(BufrMsg, num_rangebins, &
                                          Obs_Mie_QC(i),error_flag)
          if (error_flag .ne. no_error) return
       else
          print *,"skip filling profile nr. ",i
          ! this profile is not in use, but still the index to the values
          ! array must be incremented, which is done by this subroutine
          call skip_fill_l2b_pcd_1prof(BufrMsg,num_rangebins,error_flag)
          if (error_flag .ne. no_error) return
       end if
    end do prof_loop

    ! REMARK:
    ! this is the element:
    ! L1B%Geoloc%Obs_Geoloc%Mie_Rangebin_Geoloc%Target_to_Sun_Visib_Flag
    ! and is currently not exported to the L2B product file
    ! We could reserve a bit in:
    ! L2BC%Mie_Processing_QC%Obs_Mie_QC(i)%Obs_Mie_Bin_QC(j)%flags
    ! to store this data item, but the L2BP needs to be adapted for that.
    ! JK, 11-Aug-2009
    val = real(L2B_NO_BACKGROUND,r8_)
    ! not yet available in L2B data structure !
    ! fill with: L2B_HIGH_BACKGROUND if sunlight is present
    call fill_one_element(BufrMsg, val, ADM_L2B_background_flag, &
                          "ADM_L2B_background_flag", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return

  end subroutine bufr_fill_l2b_pcd_mie_chan_qc
  !  #]
  subroutine bufr_fill_l2b_pcd_ray_chan_qc(BufrMsg,Obs_Rayleigh_QC,&
                               num_profiles, max_num_profiles, &
                               num_rangebins, error_flag)
    !  #[
    type(BufrMessageType),  intent(inout) :: BufrMsg
    type(Obs_Rayleigh_QC_type), &
              dimension(:), intent(in)    :: Obs_Rayleigh_QC
    integer,                intent(in)    :: num_profiles
    integer,                intent(in)    :: max_num_profiles
    integer,                intent(in)    :: num_rangebins
    integer,                intent(out)   :: error_flag

    ! local variable
    real(r8_) :: val
    integer   :: i

    ! init
    error_flag = no_error

    print *,"filling pcd Rayleigh channel:"
    val = real(BCODE_CHANNEL_RAY,r8_)
    call fill_one_element(BufrMsg, val, ADM_receiver_channel, &
                          "ADM_receiver_channel", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    prof_loop: do i=1,max_num_profiles
       if (i .le. num_profiles) then
          print *,"filling profile nr. ",i
          call bufr_fill_l2b_pcd_1rayprof(BufrMsg, num_rangebins, &
                                          Obs_Rayleigh_QC(i),error_flag)
          if (error_flag .ne. no_error) return
       else
          print *,"skip filling profile nr. ",i
          ! this profile is not in use, but still the index to the values
          ! array must be incremented, which is done by this subroutine
          call skip_fill_l2b_pcd_1prof(BufrMsg,num_rangebins,error_flag)
          if (error_flag .ne. no_error) return
       end if
    end do prof_loop

    ! REMARK:
    ! this is the element:
    ! L1B%Geoloc%Obs_Geoloc%Rayleigh_Rangebin_Geoloc%Target_to_Sun_Visib_Flag
    ! this one is currently not exported to the L2B product file
    ! We could reserve a bit in:
    ! L2BC%Rayleigh_Processing_QC%Obs_Rayleigh_QC(i)%Obs_Rayleigh_Bin_QC(j)%flags
    ! to store this data item, but the L2BP needs to be adapted for that.
    ! JK, 11-Aug-2009
    
    val = real(L2B_NO_BACKGROUND,r8_)
    ! not yet available in L2B data structure !
    ! fill with: L2B_HIGH_BACKGROUND if sunlight is present
    call fill_one_element(BufrMsg, val, ADM_L2B_background_flag, &
                          "ADM_L2B_background_flag", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
  end subroutine bufr_fill_l2b_pcd_ray_chan_qc
    !  #]
  !--------
  function get_num_descr_l2b_pcd(max_num_profiles, num_rangebins) &
                                 result(num_descr)
    !  #[
    integer, intent(in) :: max_num_profiles
    integer, intent(in) :: num_rangebins
    integer             :: num_descr

    ! after descriptor expansion !
    num_descr = 1 + &
         2*get_num_descr_l2b_pcd_class(max_num_profiles,num_rangebins) + &
         2*get_num_descr_l2b_pcd_1chan_qc(max_num_profiles,num_rangebins)

  end function get_num_descr_l2b_pcd
    !  #]
  subroutine define_descr_list_l2b_pcd(BufrMsg, max_num_profiles,&
                                       num_rangebins, num_defined_descr, &
                                       error_flag)
    !  #[ define L2B PCD Classification types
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
    print *,"defining descriptor list for L2B PCD section"
    ! ADM DATA SECTION TYPE WHICH FOLLOWS [CODE TABLE 017002]
    call AddBufrDescriptor(BufrMsg,ADM_data_section,error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = 1

    ! REMARK1:
    ! looking at this template, there is no room to store the full
    ! classification result on measurement level, so I will use this
    ! section to store the profile type (cloudy/clear) on observation
    ! level, to indicate the meaning of the wind profiles that follow.
    ! Currently we have only 1 profile type per profile, so storing
    ! the same thing for all rangebins is not usefull, but maybe in the future
    ! we will combine for example a cloudy and possibly_cloudy classification
    ! into a single profile, and in that case it would be usefull to
    ! store this for all range bin levels.
    ! REMARK2:
    ! Classification may be different for Mie and Rayleigh, depending on
    ! the different range bin definitions of both channels and the
    ! classification algorithm used, so in violation of the
    ! template document I decided to store this structure twice,
    ! one for Mie and once for Rayleigh. JK, 11-Aug-2009.

    ! define L2B PCD Mie profile Classification
    call def_descr_list_l2b_pcd_class(BufrMsg, max_num_profiles,&
                                      num_rangebins, num_descr, & 
                                      error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + num_descr

    ! item added by JK:
    ! define L2B PCD Rayleigh profile Classification
     call def_descr_list_l2b_pcd_class(BufrMsg, max_num_profiles,&
                                      num_rangebins, num_descr, &
                                      error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + num_descr

    ! define L2B PCD Mie Processing QC descriptors
    call def_descr_list_l2b_pcd_1chan_qc(BufrMsg, max_num_profiles,&
                                         num_rangebins, num_descr, &
                                         error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + num_descr

    ! define L2B PCD Rayleigh Processing QC descriptors
    call def_descr_list_l2b_pcd_1chan_qc(BufrMsg, max_num_profiles,&
                                         num_rangebins, num_descr, &
                                         error_flag)
    if (error_flag .ne. no_error) return
    num_defined_descr = num_defined_descr + num_descr

    !print *,"num_defined_descr = ",num_defined_descr
    !print *,"get() result: ",get_num_descr_l2b_pcd(max_num_profiles,&
    !                                               num_rangebins)
    !stop 1

  end subroutine define_descr_list_l2b_pcd
    !  #]
  subroutine bufr_fill_l2b_pcd(BufrMsg, L2B_Wind_PCD_ADS, &
       L2B_Mie_MDS, L2B_Rayleigh_MDS,max_num_profiles,&
       num_rangebins,error_flag)
    !  #[
    type(BufrMessageType),       intent(inout) :: BufrMsg
    type(L2B_Wind_PCD_ADS_type), intent(in)    :: L2B_Wind_PCD_ADS
    type(L2B_Mie_MDS_type),      intent(in)    :: L2B_Mie_MDS
    type(L2B_Rayleigh_MDS_type), intent(in)    :: L2B_Rayleigh_MDS
    integer,                     intent(in)    :: max_num_profiles
    integer,                     intent(in)    :: num_rangebins
    integer,                     intent(out)   :: error_flag

    ! local variable
    real(r8_) :: val

    ! init
    error_flag = no_error
    print *,"*** filling PCD section ***"
    val = real(BCODE_DATA_PCD,r8_)
    call fill_one_element(BufrMsg, val, ADM_data_section, "ADM_data_section", &
                          error_flag)
    if (error_flag .ne. no_error) return

    call bufr_fill_l2b_pcd_mie_class(BufrMsg,&
                   L2B_Mie_MDS%Mie_Profile,&
                   num_profiles     = int(L2B_Mie_MDS%N_Obs_Mie_Actual),&
                   max_num_profiles = max_num_profiles, &
                   num_rangebins    = num_rangebins, &
                   error_flag       = error_flag)
    if (error_flag .ne. no_error) return

    call bufr_fill_l2b_pcd_ray_class(BufrMsg,&
                   L2B_Rayleigh_MDS%Rayleigh_Profile,&
                   num_profiles     = &
                       int(L2B_Rayleigh_MDS%N_Obs_Rayleigh_Actual),&
                   max_num_profiles = max_num_profiles, &
                   num_rangebins    = num_rangebins, &
                   error_flag       = error_flag)
    if (error_flag .ne. no_error) return

    call bufr_fill_l2b_pcd_mie_chan_qc(BufrMsg,&
                   L2B_Wind_PCD_ADS%Mie_Processing_QC%Obs_Mie_QC,&
                   num_profiles     = int(L2B_Wind_PCD_ADS%N_Obs_Mie_Actual),&
                   max_num_profiles = max_num_profiles, &
                   num_rangebins    = num_rangebins, &
                   error_flag       = error_flag)
    if (error_flag .ne. no_error) return

    call bufr_fill_l2b_pcd_ray_chan_qc(BufrMsg,&
               L2B_Wind_PCD_ADS%Rayleigh_Processing_QC%Obs_Rayleigh_QC,&
               num_profiles     = int(L2B_Wind_PCD_ADS%N_Obs_Rayleigh_Actual),&
               max_num_profiles = max_num_profiles, &
               num_rangebins    = num_rangebins, &
               error_flag       = error_flag)
    if (error_flag .ne. no_error) return

  end subroutine bufr_fill_l2b_pcd
    !  #]
  !--------
end module bufr_l2b_pcd
