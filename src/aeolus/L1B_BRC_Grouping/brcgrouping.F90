module BrcGrouping
  !  #[ Documentation
  !
  !     This module implements code that tries to group several
  !     BRCs into "super" BRCs.
  !
  !     written by: J. de Kloe (KNMI)
  !
  ! Modifications:
  !  24-Aug-2011 J. de Kloe  initial version 
  !                          (code extracted from CreateSuperBRCs.F90)
  !  26-Aug-2011 J. de Kloe  added extra sanity checks
  !  29-Aug-2011 J. de Kloe  move latlon/datetime start/stop related code
  !                          from l1b_datastructure.F90 to here
  !  29-Aug-2011 J. de Kloe  move Copy_L1B_fields2WorkingArrays subroutine
  !                          here from workingdatastructure.F90
  !  01-Sep-2011 J. de Kloe  change handling of nr_of_pulses
  !  07-Sep-2011 J. de Kloe  add filling of the new Which_L1B_BRC and
  !                          Which_L1B_Meas_within_this_BRC fields
  !  09-Sep-2011 J. de Kloe  add get_next_L1B_brc_and_meas, 
  !                          asciiwrite_group and print_group subroutines
  !  21-Sep-2011 J. de Kloe  add new function get_maxnum_meas_in_all_groups
  !  22-Sep-2011 J. de Kloe  move routine get_grouping_method_text to
  !                          the L2B AuxPar datastructure module
  !  18-Nov-2011 J. de Kloe  move bit handling to the helper routines
  !                          ee_bit_set, ee_bit_clear, ee_bit_test
  !  22-Nov-2011 J. de Kloe  disable some L1B quality flags since they
  !                          should not block data to be used by L2B (I think)
  !  08-Dec-2011 J. de Kloe  totally restructured (removed BRC concept)
  !  04-Jan-2012 J. de Kloe  adapted to workingdata changes
  !  18-Jan-2012 J. de Kloe  add _from_geoid to altitude field names
  !  26-Jan-2012 J. de Kloe  adapted to workingdata changes
  !  27-Feb-2012 J. de Kloe  cleanup L2B_AuxPar usage
  !  20-Mar-2012 J. de Kloe  added reason_to_end_this_group and
  !                          rangebin_causing_group_to_end fields
  !  19-Apr-2012 J. de Kloe  fix a small typo
  !  18-Jun-2013 M. Rennie   add method to accumulate integer numbers
  !                          of BRCs, hard-coded for now
  !  06-Feb-2014 M. Rennie   option to control prints
  !  09-Mar-2017 J. de Kloe  added get_group_id_for_meas routine
  !
  !  #]
  !  #[ Modules used
  USE Working_Datastructure, only: WorkingDataType, Meas_Level_Data_Type

  ! TODO: rename BRC_Grouping_Params_type to Meas_grouping_Params_type
  !       in the L2B_AuxPar_DataStructure definition
  USE L2B_AuxPar_DataStructure, only: L2B_AuxPar_Type, &
       Meas_grouping_Params_type=>BRC_Grouping_Params_type,&
       grouping_method_classic, &
       grouping_method_undefined, grouping_method_advanced, &
       Get_BRC_Grouping_Method_Text
  USE EE_CFI_Datatypes, only: &
       FAdoxy, missing_indicator_FAdoxy, &
       missing_real, IntAl, missing_indicator_IntAl, missing_IntAl, &
       IntAuc

  ! support modules
  USE ErrorHandler, only: no_error, error_allocate, error_programming, &
                          error_out_of_valid_range, error_writing_file
  USE Logging, only: Init_Logging, logmsg, log_debug, log_info, log_progress,&
                     log_warn, log_error
  USE latlon_handling, only: get_distance
  USE AeolusConstants, only: N_range_gates, Undefined_Channel, &
       Mie_Channel, Rayleigh_Channel, &
       ENDGRP_no_end_reached_yet, ENDGRP_Rangebin_Misaligned, &
       ENDGRP_datagap_too_large, ENDGRP_BRC_end_reached, &
       ENDGRP_LATLON_missing, ENDGRP_hor_acc_length, &
       ENDGRP_end_of_L1B_file, ENDGRP_undefined
  USE LunManager, only: fileunit_stdout
  USE L2B_Proc_Settings, only: scientific_debug

  !  #]
  !  #[ variables and parameters
  implicit none

  ! a data type forming a linked list
  ! to store in a dynamic way which measurements can be combined
  ! with which other measurements
  TYPE meas_group_type
     integer :: channel
     integer :: first_Meas
     integer :: last_Meas
     integer :: reason_to_end_this_group
     integer :: rangebin_causing_group_to_end
     TYPE(meas_group_type), pointer :: next_meas_group
  END type meas_group_type

  TYPE(meas_group_type), save, pointer :: first_meas_group_Mie
  TYPE(meas_group_type), save, pointer :: first_meas_group_Rayleigh
  TYPE(meas_group_type), save, pointer :: current_meas_group_Mie
  TYPE(meas_group_type), save, pointer :: current_meas_group_Rayleigh
  logical, save :: Mie_group_iteration_started
  logical, save :: Rayl_group_iteration_started

  ! these definitions have been moved to ../support/aeolusconstants.F90
  ! values used to indicate why a group was ended
  !integer, parameter :: ENDGRP_no_end_reached_yet  = 0 
  !integer, parameter :: ENDGRP_Rangebin_Misaligned = 1
  !integer, parameter :: ENDGRP_datagap_too_large   = 2
  !integer, parameter :: ENDGRP_BRC_end_reached     = 3 ! only for classic mode
  !integer, parameter :: ENDGRP_LATLON_missing      = 4
  !integer, parameter :: ENDGRP_hor_acc_length      = 5
  !integer, parameter :: ENDGRP_end_of_L1B_file     = 6
  !integer, parameter :: ENDGRP_undefined           = 99 ! for init only

  ! variable to store the grouping method
  integer(IntAuc), save :: grouping_method

  ! moved these into the l2b_auxpar_datastructure module now
  ! possible grouping methods are
  !integer, parameter :: grouping_method_undefined = 0
  !integer, parameter :: grouping_method_classic   = 1
  !integer, parameter :: grouping_method_advanced  = 2

  ! variables to store the thresholds to be used
  real(FAdoxy), save :: max_vert_rangebin_misalignm_Mie ! [m]
  real(FAdoxy), save :: max_vert_rangebin_misalignm_Ray ! [m]
  real(FAdoxy), save :: max_horiz_acc_length_Mie      ! [km]
  real(FAdoxy), save :: max_horiz_acc_length_Rayleigh ! [km]
  real(FAdoxy), save :: max_all_gap_between_Mie_meas  ! [km]
  real(FAdoxy), save :: max_all_gap_between_Rayl_meas ! [km]

  ! variable to check for proper initialisation
  logical, save :: module_is_initialised = .false.

  !  #]
  !  #[ example use

!  call init_meas_grouping(Meas_grouping_Params, error_flag)
!
!  [insert here the reading code for the array of L1B measurements
!   and L2B_AuxPar]
!
!  call find_grouping_possibilities(WorkingData, L2B_AuxPar, &
!                     Mie_channel, first_meas_group_Mie)
!  call find_grouping_possibilities(WorkingData, L2B_AuxPar, &
!                     Rayleigh_channel, first_meas_group_Rayleigh)
!
!  [insert here code to process the groups]
!
!  call delete_group_definitions(first_meas_group_Mie)
!  call delete_group_definitions(first_meas_group_Rayleigh)
  !  #]
contains
  !-----------------------------
  subroutine init_meas_grouping(Meas_grouping_Params, error_flag)
    !  #[
    type(Meas_grouping_Params_type), &
             intent(in)  :: Meas_grouping_Params     ! input
    integer, intent(out) :: error_flag              ! output

    ! local variables
    character(len=256) :: grouping_method_text

    ! normal inits
    error_flag = no_error
    nullify(first_meas_group_Mie)
    nullify(first_meas_group_Rayleigh)
    nullify(current_meas_group_Mie)
    nullify(current_meas_group_Rayleigh)
    Mie_group_iteration_started  = .false.
    Rayl_group_iteration_started = .false.

    ! copy the following settings from the L2B_AuxPar settings file
    ! so we don't have to pass the L2B_AuxPar again and again
    ! for each call to a function/subroutine in this module

    grouping_method = Meas_grouping_Params%grouping_method
    ! todo: rename this one to: Get_Meas_grouping_Method_Text
    call Get_BRC_grouping_Method_Text(grouping_method, &
                                      grouping_method_text, error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_debug,"init_meas_grouping: switching to grouping "//&
         "method: "//trim(grouping_method_text))

    max_vert_rangebin_misalignm_Mie = &
         Meas_grouping_Params%max_vert_rangebin_misalignm_mie ! [m]
    max_vert_rangebin_misalignm_Ray = &
         Meas_grouping_Params%max_vert_rangebin_misalignm_ray ! [m]

    max_horiz_acc_length_Mie = &
         Meas_grouping_Params%max_Horiz_acc_length_mie ! [km]
    max_horiz_acc_length_Rayleigh = &
         Meas_grouping_Params%max_Horiz_acc_length_rayleigh ! [km]

    max_all_gap_between_Mie_meas = &
         Meas_grouping_Params%max_all_gap_between_mie_meas ! [km]

    max_all_gap_between_Rayl_meas = &
         Meas_grouping_Params%max_all_gap_between_rayl_meas ! [km]

    ! NOTE: for testing with BM data, gaps of around 130km occur,
    ! if warmup pulses are used, or 150 km if they are not used,
    ! so setting this to 160 km would disable this check for BM data.
    ! However, switching the check of can also be done by setting the
    ! threshold to missing (and this is easier to interpret).
    ! Setting it to a small value like 10 km would force classic 
    ! 1 BRC per group behaviour for BM.
    ! However, CM has no gaps, so for that case the grouping_method
    ! has been introduced
    ! NOTE2: the L2B_AuxPar module converts the code '-1' used to
    ! signal missing in the L2B AuxPar xml file to
    ! a proper missing_indicator_FAdoxy value

    module_is_initialised = .true.

  end subroutine init_meas_grouping
    !  #]
  subroutine get_next_group(channel, next_meas_group)
    !  #[
    integer,               intent(in) :: channel        ! input
    TYPE(meas_group_type), pointer    :: next_meas_group ! output

    ! note: a nullified next_meas_group pointer signals the
    !       end of the linked-list is reached

    ! init
    nullify(next_meas_group)

    if (channel .eq. Mie_channel) then
       if (.not. Mie_group_iteration_started) then
          current_meas_group_Mie => first_meas_group_Mie
          Mie_group_iteration_started = .true.
       else
          if (associated(current_meas_group_Mie)) then
             current_meas_group_Mie => current_meas_group_Mie%next_meas_group
          end if
       end if
       next_meas_group => current_meas_group_Mie
    end if

    if (channel .eq. Rayleigh_channel) then
       if (.not. Rayl_group_iteration_started) then
          current_meas_group_Rayleigh => first_meas_group_Rayleigh
          Rayl_group_iteration_started = .true.
       else
          if (associated(current_meas_group_Rayleigh)) then
             current_meas_group_Rayleigh => &
                  current_meas_group_Rayleigh%next_meas_group
          end if
       end if
       next_meas_group => current_meas_group_Rayleigh
    end if

  end subroutine get_next_group
    !  #]
  subroutine get_next_Mie_group(next_meas_group)
    !  #[
    TYPE(meas_group_type), pointer :: next_meas_group ! output

    ! note: a nullified next_meas_group pointer signals the
    !       end of the linked-list is reached

    call get_next_group(Mie_channel, next_meas_group)

  end subroutine get_next_Mie_group
    !  #]
  subroutine get_next_Rayleigh_group(next_meas_group)
    !  #[
    TYPE(meas_group_type), pointer :: next_meas_group ! output

    ! note: a nullified next_meas_group pointer signals the
    !       end of the linked-list is reached

    call get_next_group(Rayleigh_channel, next_meas_group)

  end subroutine get_next_Rayleigh_group
    !  #]
  subroutine rewind_Mie_grouplist()
    !  #[
    Mie_group_iteration_started = .false.
    nullify(current_meas_group_Mie)

  end subroutine rewind_Mie_grouplist
    !  #]
  subroutine rewind_Rayleigh_grouplist()
    !  #[
    Rayl_group_iteration_started = .false.
    nullify(current_meas_group_Rayleigh)

  end subroutine rewind_Rayleigh_grouplist
    !  #]
  function get_nr_of_defined_groups(channel) result(count)
    !  #[
    integer, intent(in) :: channel ! input
    integer             :: count   ! result

    ! local variables
    type(meas_group_type), pointer :: current_meas_group

    select case(channel)
    case(Mie_channel)
       current_meas_group => first_meas_group_Mie
    case(Rayleigh_channel)
       current_meas_group => first_meas_group_Rayleigh
    case default
       ! this case should never happen!
       count = 0
       return
    end select

    count = 0
    do while (associated(current_meas_group))
       count = count + 1
       current_meas_group => current_meas_group%next_meas_group
    end do

  end function get_nr_of_defined_groups
    !  #]
  function get_nr_of_defined_Mie_groups() result(count)
    !  #[
    integer :: count   ! result

    count = get_nr_of_defined_groups(Mie_channel)

  end function get_nr_of_defined_Mie_groups
    !  #]
  function get_nr_of_defined_Rayl_groups() result(count)
    !  #[
    integer :: count   ! result

    count = get_nr_of_defined_groups(Rayleigh_channel)

  end function get_nr_of_defined_Rayl_groups
    !  #]
  function get_num_meas_in_group(meas_group) result(count)
    !  #[
    TYPE(meas_group_type) :: meas_group ! input
    integer               :: count     ! result

    count = (meas_group%last_Meas - meas_group%first_Meas) + 1
    
  end function get_num_meas_in_group
    !  #]
  function get_maxnum_meas_in_all_groups() result(count)
    !  #[
    integer :: count ! result

    ! local variables
    integer :: count_this_meas_group
    TYPE(meas_group_type), pointer :: this_meas_group  

    count = 0

    this_meas_group => first_meas_group_Mie
    DO WHILE (associated(this_meas_group))
       count_this_meas_group = get_num_meas_in_group(this_meas_group)
       if (count_this_meas_group .gt. count) count = count_this_meas_group
       this_meas_group => this_meas_group%next_meas_group
    END DO

    this_meas_group => first_meas_group_Rayleigh
    DO WHILE (associated(this_meas_group))
       count_this_meas_group = get_num_meas_in_group(this_meas_group)
       if (count_this_meas_group .gt. count) count = count_this_meas_group
       this_meas_group => this_meas_group%next_meas_group
    END DO

  end function get_maxnum_meas_in_all_groups
    !  #]
  subroutine asciiwrite_group(fileunit,meas_group,prefix,error_flag)
    !  #[
    integer,              intent(in)  :: fileunit   ! input
    TYPE(meas_group_type), intent(in)  :: meas_group  ! input
    character(len=*),     intent(in)  :: prefix     ! input
    integer,              intent(out) :: error_flag ! output

    ! local variables
    character(len=30) :: text

    select case(meas_group%channel)
    case(Mie_Channel)
       write(fileunit,*,err=999) &
            trim(prefix)//"%channel        = Mie_Channel"
    case(Rayleigh_Channel)
       write(fileunit,*,err=999) &
            trim(prefix)//"%channel        = Rayleigh_Channel"
    end select

    write(text,*,err=998) meas_group%first_Meas
    write(fileunit,*,err=999) trim(prefix)//"%first_Meas     = "//&
         trim(adjustl(text))
    write(text,*,err=998) meas_group%last_Meas
    write(fileunit,*,err=999) trim(prefix)//"%last_Meas      = "//&
         trim(adjustl(text))

    if (associated(meas_group%next_meas_group)) then
       write(fileunit,*,err=999) trim(prefix)//"%next_meas_group = "//&
            "[is associated]"
    else
       write(fileunit,*,err=999) trim(prefix)//"%next_meas_group = "//&
            "[is NOT associated]"
    end if

    return

998 call logmsg(log_error,"error in asciiwrite_group: could not convert "//&
         "integer to string.")
    error_flag = error_programming
    return

999 call logmsg(log_error,"error in asciiwrite_group: could not convert "//&
         "write to outputfile.")
    error_flag = error_writing_file
    return

  end subroutine asciiwrite_group
    !  #]
  subroutine print_group(meas_group,prefix,error_flag)
    !  #[
    TYPE(meas_group_type), intent(in)  :: meas_group  ! input
    character(len=*),      intent(in)  :: prefix     ! input
    integer,               intent(out) :: error_flag ! output

    call asciiwrite_group(fileunit_stdout,meas_group,prefix,error_flag)

  end subroutine print_group
    !  #]
  subroutine check_if_merge_is_possible(WorkingData,m1,m2,m3,&
       channel, merge_is_possible, reason_to_end_this_group, &
       rangebin_causing_group_to_end, error_flag)
    !  #[
    ! take max. allowed distance into account
    TYPE(WorkingDataType), intent(in) :: WorkingData
    integer, intent(in)  :: m1 ! reference Meas
    integer, intent(in)  :: m2 ! Meas to be tested
    integer, intent(in)  :: m3 ! prev Meas passing the merge criteria
    integer, intent(in)  :: channel ! Mie or Rayleigh ?
    logical, intent(out) :: merge_is_possible ! output
    integer, intent(out) :: reason_to_end_this_group ! ouput
    integer, intent(out) :: rangebin_causing_group_to_end ! ouput
    integer, intent(out) :: error_flag        ! output

    ! This subroutine examines the geolocation data on L1B measurement
    ! level in order to decide whether grouping is possible or not.
    !
    ! Grouping is NOT possible in these 5 cases:
    ! A-if the on board terrain model shifts range bins more than
    !   a given threshold (settings in AuxPar file, they may be
    !   different for the 2 channels)
    ! B-if the range bin definition changes
    !   NOTE: the above 2 can be combined in a single check using 
    !         the same thresholds
    ! C-if the maximum accumulation length is reached (settings in AuxPar file,
    !   they may be different for the 2 channels)
    !   NOTE: setting max_horiz_accumulation_length to missing is a signal
    !         that this check should be skipped
    !   NOTE that this criterium may cut a BRC halfway
    ! D-if there is a gap between two subsequent measurements, for example
    !   in case one or more BRC's are missing in the file
    !   NOTE: setting max_allowed_gap_between_meas to missing is a signal
    !         that this check should be skipped
    ! E-if the BRC is outside the valid AMD data range
    !   NOTE: this one is implemented in the main L2BP_processor
    !         and not in this subroutine

    ! The thresholds controlling this algorithm are copied over
    ! by the init_meas_grouping routine from the L2B AuxPar file
    ! to global module variables.
    !
    ! Currently avaibale thresholds are:

    ! max_vert_rangebin_misalignm_Mie
    ! max_vert_rangebin_misalignm_Ray
    ! max_horiz_acc_length_Mie
    ! max_horiz_acc_length_Rayleigh
    ! max_all_gap_between_Mie_meas
    ! max_all_gap_between_Rayl_meas

    ! local variables
    type(Meas_Level_Data_Type), pointer :: meas1
    type(Meas_Level_Data_Type), pointer :: meas2
    type(Meas_Level_Data_Type), pointer :: meas3
    real(FAdoxy) :: distance, alt_diff1, alt_diff2
    real(FAdoxy) :: max_horiz_accumulation_length
    real(FAdoxy) :: max_allowed_gap_between_meas
    real(FAdoxy) :: max_vert_rangebin_misalignment
    integer :: r
    integer :: num_BRCs_to_merge
    character(len=30) :: txt1

    ! init
    error_flag = no_error
    reason_to_end_this_group = ENDGRP_no_end_reached_yet
    rangebin_causing_group_to_end = 0

    ! first assume merging is possible.
    ! if the following criteria are not met, merge_is_possible will
    ! be set to false.
    merge_is_possible = .true.

    ! sanity checks
    if (grouping_method .eq. grouping_method_undefined) then
       call logmsg(log_error,"ERROR in check_if_merge_is_possible: "//&
            "grouping method seems set to undefined !!")
       error_flag = error_out_of_valid_range
       return
    end if

    if ( (grouping_method .ne. grouping_method_undefined) .and. &
         (grouping_method .ne. grouping_method_classic)   .and. &
         (grouping_method .ne. grouping_method_advanced)        ) then
       write(txt1,*,err=995) grouping_method
       call logmsg(log_error,"ERROR in check_if_merge_is_possible: "//&
            "grouping method is set to an unknown value: "//&
            trim(adjustl(txt1)))
       error_flag = error_out_of_valid_range
       return
    end if

    ! point to the meas. geoloc structs for shorter notation
    meas1 => WorkingData%Meas_Level_Data(m1)
    meas2 => WorkingData%Meas_Level_Data(m2)
    meas3 => WorkingData%Meas_Level_Data(m3)

    ! first implement the classic grouping method
    if (grouping_method .eq. grouping_method_classic) then
       merge_is_possible = .true.

       ! M. Rennie
       ! Group by an integer number of BRCs.
       ! Should be implemented in input L2B parameters
       ! Leave hardcoded to one BRC for now.
       num_BRCs_to_merge=1
       
       if ( (meas2%Which_L1B_BRC - meas1%Which_L1B_BRC) .eq. num_BRCs_to_merge) then
          merge_is_possible = .false.
          reason_to_end_this_group = ENDGRP_BRC_end_reached
       end if
       return
    end if

    ! at this point, we know we have:
    !    grouping_method .eq. grouping_method_advanced

    max_horiz_accumulation_length = missing_indicator_FAdoxy
    if (channel .eq. Mie_channel) then
       max_horiz_accumulation_length  = max_horiz_acc_length_Mie
       max_allowed_gap_between_meas   = max_all_gap_between_Mie_meas
       max_vert_rangebin_misalignment = max_vert_rangebin_misalignm_Mie
    end if
    if (channel .eq. Rayleigh_channel) then
       max_horiz_accumulation_length  = max_horiz_acc_length_Rayleigh
       max_allowed_gap_between_meas   = max_all_gap_between_Rayl_meas
       max_vert_rangebin_misalignment = max_vert_rangebin_misalignm_Ray
    end if

    ! A-if the on board terrain model shifts range bins more than
    !   a given threshold (settings in AuxPar file, they may be
    !   different for the 2 channels)
    ! B-if the range bin definition changes
    !   NOTE: the above 2 can be combined in a single check using 
    !         the same thresholds
    if (.not. missing_real(max_vert_rangebin_misalignment)) then
       ! compare every rangebin start/stop altitude for iMeas1 and iMeas2
       ! using the max_vert_rangebin_misalignment as max allowed difference
       
       if (channel .eq. Mie_Channel) then
          do r=1,N_range_gates
             alt_diff1 = &
                  abs(meas1%MieMeas%RangeGate(r)%alt_bottom_from_geoid - &
                      meas2%MieMeas%RangeGate(r)%alt_bottom_from_geoid   )
             alt_diff2 = &
                  abs(meas1%MieMeas%RangeGate(r)%alt_top_from_geoid - &
                      meas2%MieMeas%RangeGate(r)%alt_top_from_geoid   )
             if ( (alt_diff1 .gt. max_vert_rangebin_misalignment) .or. &
                  (alt_diff2 .gt. max_vert_rangebin_misalignment) ) then
                IF (scientific_debug) THEN
                  print *,"REALACC(12)"
                  print *,"RANGEBIN MISALIGNMENT criterium failed for "//&
                     "Mie channel: difference alt_bottom_from_geoid = ",&
                     alt_diff1," or"
                  print *,"RANGEBIN MISALIGNMENT criterium failed for "//&
                     "Mie channel: difference alt_top_from_geoid    = ",&
                     alt_diff2
                  print *,"ENDREALACC"
                END IF
                merge_is_possible = .false.
                reason_to_end_this_group = ENDGRP_Rangebin_Misaligned
                rangebin_causing_group_to_end = r
             end if
          end do
       end if

       if (channel .eq. Rayleigh_Channel) then
          do r=1,N_range_gates
             alt_diff1 = &
                  abs(meas1%Rayleighmeas%RangeGate(r)%alt_bottom_from_geoid - &
                      meas2%Rayleighmeas%RangeGate(r)%alt_bottom_from_geoid   )
             alt_diff2 = &
                  abs(meas1%Rayleighmeas%RangeGate(r)%alt_top_from_geoid - &
                      meas2%Rayleighmeas%RangeGate(r)%alt_top_from_geoid   )
              if ( (alt_diff1 .gt. max_vert_rangebin_misalignment) .or. &
                   (alt_diff2 .gt. max_vert_rangebin_misalignment) ) then
                IF (scientific_debug) THEN
                  print *,"REALACC(12)"
                  print *,"RANGEBIN MISALIGNMENT criterium failed for "//&
                     "Rayleigh channel: difference alt_bottom = ",&
                     alt_diff1," or"
                  print *,"RANGEBIN MISALIGNMENT criterium failed for "//&
                     "Rayleigh channel: difference alt_top    = ",&
                     alt_diff2
                  print *,"ENDREALACC"
                END IF
                merge_is_possible = .false.
                reason_to_end_this_group = ENDGRP_Rangebin_Misaligned
                rangebin_causing_group_to_end = r
             end if
          end do
       end if

    end if

    ! C-if the maximum accumulation length is reached (settings in AuxPar file,
    !   they may be different for the 2 channels)
    !   NOTE: setting max_horiz_accumulation_length to missing is a signal
    !         that this check should be skipped

    if (.not. missing_real(max_horiz_accumulation_length)) then
       ! do the max distance check
       distance = calc_dist_between_measurements(meas1,meas2)
       !print *,'distance = ',distance,' m1=',m1,' m2=',m2
       if (missing_real(distance)) then
          ! Decision on merging is impossible this way
          ! Fall back to the standard BRC grouping of measurements
          ! and disable any merging of measurements from
          ! different BRCs
          if ( meas1%Which_L1B_BRC .ne. meas2%Which_L1B_BRC) then
             IF (scientific_debug) print *,"DISTANCE criterium failed due to missing lat-lon"
             merge_is_possible = .false.
             reason_to_end_this_group = ENDGRP_LATLON_missing
          end if
       else
          if (distance .gt. max_horiz_accumulation_length) then
             ! disable merging because distance criterium is not met
             ! note: to allow comparing the 2 different latlon handlers
             ! the accuracy is reduced here to REALACC(2) since the typical
             ! differences seen between both algorithms are around 0.5 km
             ! for a 200 km distance calculation.
             IF (scientific_debug) THEN
               print *,"REALACC(2)"
               print *,"DISTANCE criterium failed: distance = ",distance
               print *,"ENDREALACC"
             END IF
             merge_is_possible = .false.
             reason_to_end_this_group = ENDGRP_hor_acc_length
          end if
       end if
    end if

    ! D-if there is a gap between two subsequent measurements, for example
    !   in case one or more BRC's are missing in the file
    !   NOTE: setting max_allowed_gap_between_meas to missing is a signal
    !         that this check should be skipped

    if (.not. missing_real(max_allowed_gap_between_meas)) then
       distance = calc_dist_between_measurements(meas3,meas2)
       if (missing_real(distance)) then
          ! Decision on merging is impossible this way
          ! Fall back to the standard BRC grouping of measurements
          ! and disable any merging of measurements from
          ! different BRCs
          if ( meas1%Which_L1B_BRC .ne. meas2%Which_L1B_BRC) then
             IF (scientific_debug) print *,"GAP criterium failed due to missing lat-lon"
             merge_is_possible = .false.
          end if
       else
          if (distance .gt. max_allowed_gap_between_meas) then
             IF (scientific_debug) THEN
               print *,"REALACC(12)"
               print *,"GAP criterium failed: distance = ",distance
               print *,"ENDREALACC"
             END IF
             merge_is_possible = .false.
             reason_to_end_this_group = ENDGRP_datagap_too_large
          end if
       end if
    end if

    return

995 call logmsg(log_error,"ERROR in check_if_merge_is_possible: "//&
         "could not convert integer grouping_method to a string")
    error_flag = error_programming
    return

  end subroutine check_if_merge_is_possible
    !  #]
  function calc_dist_between_measurements(meas1,meas2) result(distance)
    !  #[
    type(Meas_Level_Data_Type), pointer :: meas1 ! input
    type(Meas_Level_Data_Type), pointer :: meas2 ! input
    real(FAdoxy) :: distance ! result
    
    ! local variables
    real(FAdoxy) :: lat1,lon1,lat2,lon2

    ! copy to have shorter notation
    ! use a rangebin halfway to get an average lat,lon position 
    ! that should be close to all bin locations
    ! (actually this is not very important since the distance considered
    !  here is perpendicular to the line of sight)
    lat1 = meas1%MieMeas%RangeGate(12)%lat
    lon1 = meas1%MieMeas%RangeGate(12)%lon
    lat2 = meas2%MieMeas%RangeGate(12)%lat
    lon2 = meas2%MieMeas%RangeGate(12)%lon

    ! DONT USE THIS! since these are identical for all measurements in a BRC!
    !lat1 = meas1%copied_BRC_level_data%lat_of_DEM_intersection
    !lon1 = meas1%copied_BRC_level_data%lon_of_DEM_intersection
    !lat2 = meas2%copied_BRC_level_data%lat_of_DEM_intersection
    !lon2 = meas2%copied_BRC_level_data%lon_of_DEM_intersection
    
    if ( missing_real(lat1) .or. missing_real(lon1) .or. &
         missing_real(lat2) .or. missing_real(lon2)      ) then
       call logmsg(log_warn,"WARNING in calc_distance_between_measurements: "//&
            "lat-lon information for DEM intersections "//&
            "seems missing in this L1B file !!!"//&
            "Distance calculations are not possible.")
       distance = missing_indicator_FAdoxy
       return
    end if
    
    ! calculate the distance in km between 
    !the 2 measurement DEM intersections
    distance = get_distance(lat1,lon1,lat2,lon2)
    
  end function calc_dist_between_measurements
    !  #]
  subroutine find_grouping_possibilities(WorkingData, &
                                         channel, first_meas_group, error_flag)
    !  #[
    TYPE(WorkingDataType), intent(in)  :: WorkingData
    integer,               intent(in)  :: channel          ! Mie or Rayleigh ? 
    TYPE(meas_group_type), pointer     :: first_meas_group ! result
    integer,               intent(out) :: error_flag       ! output

    ! local variables
    logical  :: merge_is_possible
    integer  :: reference_meas_index, meas_index_to_test
    integer  :: meas_index_that_can_be_merged
    integer  :: max_meas_index
    integer  :: AllocStatus
    integer  :: reason_to_end_this_group
    integer  :: rangebin_causing_group_to_end 

    TYPE(meas_group_type), pointer :: last_meas_group
    TYPE(meas_group_type), pointer :: this_meas_group
    type(Meas_Level_Data_Type), pointer :: meas1
    type(Meas_Level_Data_Type), pointer :: meas2

    logical, parameter :: show_last_list_item = .false.
    
    ! init
    error_flag = no_error

    nullify(first_meas_group)
    nullify(last_meas_group)

    merge_is_possible = .false.

    if (.not. module_is_initialised) then
       call logmsg(log_error,"ERROR: the BrcGrouping module should be "//&
            "initialised before use !")
       error_flag = error_programming
       return
    end if

    max_meas_index = size(WorkingData%Meas_Level_Data)
    reference_meas_index = 1
    IF (scientific_debug) print *,"max_meas_index = ",max_meas_index

    if (max_meas_index .eq. 0) then
       ! nothing to do, so just return the 2 nullified pointers
       return
    end if
    
    meas_loop2: DO WHILE (reference_meas_index .le. max_meas_index)
       ! compare this meas with a next meas, then increment the
       ! index and then compare again etc,
       ! and continue this as long as they can be combined
       meas_index_to_test = reference_meas_index+1
       meas_index_that_can_be_merged = reference_meas_index
       
       meas_loop3: DO WHILE (meas_index_to_test .le. max_meas_index)
          
          call check_if_merge_is_possible(WorkingData,&
               reference_meas_index, meas_index_to_test, &
               meas_index_that_can_be_merged, &
               channel, merge_is_possible, reason_to_end_this_group, &
               rangebin_causing_group_to_end, error_flag)
          if (error_flag .ne. no_error) return

          if (merge_is_possible) then
             !print *,'merge is possible'
             meas_index_that_can_be_merged = meas_index_to_test
             meas_index_to_test = meas_index_to_test+1
          else
             !print *,'reference_meas_index ',reference_meas_index,&
             !  ' meas_index_to_test ',meas_index_to_test, &
             !  ' meas_index_that_can_be_merged ',meas_index_that_can_be_merged
             
             IF (scientific_debug) print *,'merge NOT possible'
             exit meas_loop3
          end if
          
       END DO meas_loop3
       ! now meas_to_test points to a meas that cannot be merged
 
       if (reason_to_end_this_group .eq. ENDGRP_no_end_reached_yet) then
          reason_to_end_this_group = ENDGRP_end_of_L1B_file
       end if

       ! store the result
       allocate(this_meas_group,stat=AllocStatus)
       if (AllocStatus .ne. 0) then
          call logmsg(log_error,"ERROR: allocation problem in "//&
               "find_grouping_possibilities")
          error_flag = error_allocate
          return
       end if
       
       this_meas_group%channel    = channel
       this_meas_group%first_Meas = reference_meas_index
       this_meas_group%last_Meas  = meas_index_that_can_be_merged
       this_meas_group%reason_to_end_this_group = &
            reason_to_end_this_group
       this_meas_group%rangebin_causing_group_to_end = &
            rangebin_causing_group_to_end
       nullify(this_meas_group%next_meas_group)
       
       ! add the result to the linked list
       if (.not. associated(first_meas_group)) then
          first_meas_group => this_meas_group
          last_meas_group  => this_meas_group
       else
          last_meas_group%next_meas_group => this_meas_group
          last_meas_group => this_meas_group
       end if
       
       ! now set the reference to the failing meas index and loop again
       reference_meas_index = meas_index_to_test
       
    END DO meas_loop2
    
    if (channel .eq. Mie_channel) then
       IF (scientific_debug) print *,'meas_groups for the Mie channel: '
    else
       IF (scientific_debug) print *,'meas_groups for the Rayleigh channel: '
    end if

    this_meas_group => first_meas_group
    DO WHILE (associated(this_meas_group))
       meas1 => WorkingData%Meas_Level_Data(this_meas_group%first_Meas)
       meas2 => WorkingData%Meas_Level_Data(this_meas_group%last_Meas)
       IF (scientific_debug) THEN
         print *,'it is safe to combine overal meas index ',&
            this_meas_group%first_Meas,&
            ' (BRC/Meas:',&
            meas1%Which_L1B_BRC,&
            meas1%Which_L1B_Meas_within_this_BRC,&
            ') upto ',&
            this_meas_group%last_Meas,&
            ' (BRC/Meas:',&
            meas2%Which_L1B_BRC,&
            meas2%Which_L1B_Meas_within_this_BRC, &
            ')'
       END IF

       this_meas_group => this_meas_group%next_meas_group
    END DO
    
    ! this print is to suppres a g95 warning on last_meas_group
    ! being set but never used.
    if (show_last_list_item) then
       if (associated(last_meas_group) .AND. (scientific_debug)) print *,'dummy'
    end if

  end subroutine find_grouping_possibilities
  !  #]
  subroutine find_grouping_possibilities_Mie(WorkingData, error_flag)
    !  #[
    TYPE(WorkingDataType), intent(in)  :: WorkingData ! input
    integer,               intent(out) :: error_flag ! output

    call find_grouping_possibilities(WorkingData, Mie_channel, &
                                     first_meas_group_Mie, error_flag)

  end subroutine find_grouping_possibilities_Mie
    !  #]
  subroutine find_grouping_possibilities_Ray(WorkingData, error_flag)
    !  #[
    TYPE(WorkingDataType), intent(in)  :: WorkingData ! input
    integer,               intent(out) :: error_flag ! output

    call find_grouping_possibilities(WorkingData, Rayleigh_channel, &
                                     first_meas_group_Rayleigh, error_flag)

  end subroutine find_grouping_possibilities_Ray
    !  #]
  subroutine get_group_id_for_meas(WorkingData, channel, meas_index, &
                                   group_index, error_flag)
    !  #[ search index for group that contains a given measurement
    TYPE(WorkingDataType), intent(in)  :: WorkingData ! input
    integer,               intent(in)  :: channel     ! input
    integer,               intent(in)  :: meas_index  ! input
    integer,               intent(out) :: group_index ! output
    integer,               intent(out) :: error_flag  ! output

    ! local variables
    error_flag = no_error
    
    if (channel .eq. Mie_channel) then
       call get_group_id_for_mie_meas(WorkingData, meas_index, &
                                      group_index, error_flag)
    end if
    if (channel .eq. Rayleigh_channel) then
       call get_group_id_for_rayl_meas(WorkingData, meas_index, &
                                       group_index, error_flag)
    end if

  end subroutine get_group_id_for_meas
    !  #]
  subroutine get_group_id_for_mie_meas(WorkingData, meas_index, &
                                       group_index, error_flag)
    !  #[ search id for mie group that contains a given measurement
    TYPE(WorkingDataType), intent(in)  :: WorkingData ! input
    integer,               intent(in)  :: meas_index  ! input
    integer,               intent(out) :: group_index ! output
    integer,               intent(out) :: error_flag  ! output

    ! local variables
    integer :: i, num_groups
    
    error_flag = no_error
    group_index = -1
    
    num_groups = WorkingData%nr_of_Mie_groups
    searchloop: do i=1,num_groups
       if ( (meas_index .ge. &
             WorkingData%Mie_Group_Results(i)%first_Meas) .and. &
            (meas_index .le. &
             WorkingData%Mie_Group_Results(i)%last_Meas)        ) then
          group_index = i
          exit searchloop
       end if
    end do searchloop

    if (group_index .eq. -1) then
       call logmsg(log_error, &
            "ERROR in get_group_id_for_mie_meas. Could not find group "//&
            "that holds this measurement...")
       error_flag = error_programming
    end if
    
  end subroutine get_group_id_for_mie_meas
    !  #]
  subroutine get_group_id_for_rayl_meas(WorkingData, meas_index, &
                                        group_index, error_flag)
    !  #[ search id for rayl. group that contains a given measurement
    TYPE(WorkingDataType), intent(in)  :: WorkingData ! input
    integer,               intent(in)  :: meas_index  ! input
    integer,               intent(out) :: group_index ! output
    integer,               intent(out) :: error_flag  ! output

    ! local variables
    integer :: i, num_groups
    
    error_flag = no_error
    group_index = -1
    
    num_groups = WorkingData%nr_of_Rayleigh_groups
    searchloop: do i=1,num_groups
       if ( (meas_index .ge. &
             WorkingData%Rayleigh_Group_Results(i)%first_Meas) .and. &
            (meas_index .le. &
             WorkingData%Rayleigh_Group_Results(i)%last_Meas)        ) then
          group_index = i
          exit searchloop
       end if
    end do searchloop

    if (group_index .eq. -1) then
       call logmsg(log_error, &
            "ERROR in get_group_id_for_rayl_meas. Could not find group "//&
            "that holds this measurement...")
       error_flag = error_programming
    end if
    
  end subroutine get_group_id_for_rayl_meas
    !  #]
  subroutine delete_group_definitions(first_meas_group)
    !  #[
    ! points to the linked list that is to be deleted
    TYPE(meas_group_type),  pointer :: first_meas_group

    ! local variables
    TYPE(meas_group_type), pointer :: this_meas_group  
    TYPE(meas_group_type), pointer :: meas_group_to_delete

    ! NOTE: for now, the L1B array that is referenced by the L1B
    ! pointer is this struct is not deleted or deallocated
    ! by this call. This needs to be done in a separate step in the
    ! main program (as is done for example in L2B_processor.F90)

    this_meas_group => first_meas_group
    DO WHILE (associated(this_meas_group))
       meas_group_to_delete => this_meas_group
       this_meas_group => this_meas_group%next_meas_group
       deallocate(meas_group_to_delete)
    END DO

  end subroutine delete_group_definitions
    !  #]
  subroutine delete_group_definitions_Mie()
    !  #[

    call delete_group_definitions(first_meas_group_Mie)

  end subroutine delete_group_definitions_Mie
    !  #]
  subroutine delete_group_definitions_Rayl()
    !  #[

    call delete_group_definitions(first_meas_group_Rayleigh)

  end subroutine delete_group_definitions_Rayl
    !  #]
  !-----------------------------
end module BrcGrouping
