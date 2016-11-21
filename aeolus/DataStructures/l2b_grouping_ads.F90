module L2B_Grouping_ADS
  !  #[ Documentation
  !
  ! a module to handle storage for the L2B Grouping data
  ! as defined in L2BC IODD, version ...
  ! sec...., p. ..., tables ...
  !
  ! Written by J. de Kloe, KNMI, 2012
  !
  ! Modifications:
  !  01-Mar-2012  J. de Kloe Initial version
  !  19-Apr-2012  J. de Kloe correct 2 mistakes in AsciiWrite_L2B_Grouping_ADS
  !  06-Dec-2012  J. de Kloe move ENDGRP definitions to aeolusconstants
  !  03-Mar-2014  J. de Kloe move to buffering file IO for binary files
  !  02-Jun-2016  J. de Kloe add 2 elements produced by Opt.Properties code
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type
  USE EE_CFI_Datatypes, only: &
       IntAuc, maxlen_IntAuc, SetIntAuc_or_missing, c_bytelen_IntAuc,  &
       IntAus, maxlen_IntAus, SetIntAus_or_missing, c_bytelen_IntAus, &
       write_IntAuc_to_bin_file,     read_IntAuc_from_bin_file, &
       write_IntAus_to_bin_file,     read_IntAus_from_bin_file, &
       write_SpareBytes_to_bin_file, read_SpareBytes_from_bin_file, &
       DateTimeType,Construct_KVT_DateTime, DateTimeMissing, &
       InitDateTime, maxlen_DateTime_KVT, c_bytelen_DateTime, &
       write_DateTime_to_bin_file, read_DateTime_from_bin_file, &
       FAdoxy, missing_indicator_FAdoxy, maxlen_FAdoxy_full, &
       SetFAdoFull_or_missing, write_FAdoxy_to_bin_file, &
       read_FAdoxy_from_bin_file, c_bytelen_FAdoxy
  USE AeolusConstants, only: ENDGRP_to_text, ENDGRP_undefined
  USE LunManager, only: fileunit_stdout
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
                          error_writing_file
  USE Logging, only: Init_Logging, logmsg, &
                     log_debug,log_info,log_progress,log_warn,log_error
  !  #]
  !  #[ type definitions

  implicit none

  TYPE L2B_Grouping_ADS_type 
     !  #[
     ! unique group id for this L2B file
     integer(IntAus) :: grouping_result_id

     ! we have a requirement to have this field in each DSR!
     type(DateTimeType) :: Start_of_Obs_DateTime ! UTC
     !
     ! measurement at which this group starts
     integer(IntAus) :: which_L1B_BRC1
     integer(IntAus) :: which_L1B_meas_within_this_BRC1
     !
     ! measurement at which this group end
     integer(IntAus) :: which_L1B_BRC2
     integer(IntAus) :: which_L1B_meas_within_this_BRC2
     !                  1234567890123456789012345678901
     !
     ! what criterium was used to end this group?
     integer(IntAuc) :: reason_to_end_this_group

     ! at which rangebin was the misalignment detected?
     ! -code 0 signals undefined
     ! -code 25 could be used to signal a terrain model shift
     ! -only used if reason_to_end_this_group equals rangebin_misalignment
     integer(IntAuc) :: rangebin_causing_group_to_end

     ! Note: these Opt.Prop. results are needed on Rayleigh group level
     !      FP_On_Upper_Bin_mean, FP_On_Upper_Bin_stdv
     ! so they can not be stored in l2b_meas_pcd_ads
     ! (that would lead to unneeded double storage of the same item)
     real(FAdoxy) :: FP_On_Upper_Bin_mean
     real(FAdoxy) :: FP_On_Upper_Bin_stdv
     
     !
     ! 6 spare bytes
     !
  END TYPE L2B_Grouping_ADS_type
     !  #]

  ! possible reasons to end grouping measurements together
  ! these definitions have been moved to ../support/aeolusconstants.F90
  ! and have been renumbered.
  !
  ! undefined_end_of_grouping      = 0 !now: ENDGRP_undefined           = 99
  ! end_of_file_reached            = 1 !now: ENDGRP_end_of_L1B_file     = 6
  ! rangebin_misalignment          = 2 !now: ENDGRP_Rangebin_Misaligned = 1
  ! max_Horiz_acc_length_reached   = 3 !now: ENDGRP_hor_acc_length      = 5
  ! max_allowed_gap_betw_meas_rchd = 4 !now: ENDGRP_datagap_too_large   = 2

  ! special codes to use for the rangebin_causing_group_to_end field
  integer(IntAuc), parameter :: rangebin_undefined           = 0
  integer(IntAuc), parameter :: terrain_model_shift_detected = 25

  !  #]
contains
  !---------------------------------------------------------------------
  subroutine Init_L2B_Grouping_ADS(L2B_Grouping_ADS)
    !  #[
    TYPE(L2B_Grouping_ADS_type), intent(out) :: L2B_Grouping_ADS ! output

    L2B_Grouping_ADS%grouping_result_id = 0
    call InitDateTime(L2B_Grouping_ADS%Start_of_Obs_DateTime)
    L2B_Grouping_ADS%which_L1B_BRC1 = 0
    L2B_Grouping_ADS%which_L1B_meas_within_this_BRC1 = 0
    L2B_Grouping_ADS%which_L1B_BRC2 = 0
    L2B_Grouping_ADS%which_L1B_meas_within_this_BRC2 = 0
    L2B_Grouping_ADS%reason_to_end_this_group = ENDGRP_undefined
    L2B_Grouping_ADS%rangebin_causing_group_to_end = rangebin_undefined

    ! Rayleigh channel only:
    L2B_Grouping_ADS%FP_On_Upper_Bin_mean = missing_indicator_FAdoxy
    L2B_Grouping_ADS%FP_On_Upper_Bin_stdv = missing_indicator_FAdoxy

  end subroutine Init_L2B_Grouping_ADS
    !  #]
  subroutine Print_L2B_Grouping_ADS(L2B_Grouping_ADS,prefix,error_flag)
    !  #[
    TYPE(L2B_Grouping_ADS_type), intent(in)  :: L2B_Grouping_ADS ! input
    character(len=*),       intent(in)  :: prefix     ! input
    integer,                intent(out) :: error_flag ! output

    call AsciiWrite_L2B_Grouping_ADS(L2B_Grouping_ADS,fileunit_stdout,&
                                     prefix,error_flag)

  end subroutine Print_L2B_Grouping_ADS
    !  #]
  subroutine AsciiWrite_L2B_Grouping_ADS(L2B_Grouping_ADS,fileunit,&
                                         prefix,error_flag)
    !  #[
    TYPE(L2B_Grouping_ADS_type), intent(in)  :: L2B_Grouping_ADS ! input
    integer,                intent(in)  :: fileunit   ! input
    character(len=*),       intent(in)  :: prefix     ! input
    integer,                intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_DateTime_KVT) :: str_DateTime
    character(len=maxlen_IntAus) :: str_IntAus
    character(len=maxlen_IntAuc) :: str_IntAuc
    character(len=256) :: text
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy

    error_flag = no_error

    call SetIntAus_or_missing(L2B_Grouping_ADS%grouping_result_id,&
                              str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%grouping_result_id = "//trim(str_IntAus)

    if (DateTimeMissing(L2B_Grouping_ADS%Start_of_Obs_DateTime)) then
       str_DateTime = "[missing]"
    else
       str_DateTime = &
            Construct_KVT_DateTime(L2B_Grouping_ADS%Start_of_Obs_DateTime)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_of_obs_datetime = "//trim(str_DateTime)

    call SetIntAus_or_missing(L2B_Grouping_ADS%which_L1B_BRC1,&
                              str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%which_L1B_BRC1 = "//trim(str_IntAus)

    call SetIntAus_or_missing(L2B_Grouping_ADS%which_L1B_meas_within_this_BRC1,&
                              str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%which_L1B_meas_within_this_BRC1 = "//trim(str_IntAus)

    call SetIntAus_or_missing(L2B_Grouping_ADS%which_L1B_BRC2,&
                              str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%which_L1B_BRC2 = "//trim(str_IntAus)

    call SetIntAus_or_missing(L2B_Grouping_ADS%which_L1B_meas_within_this_BRC2,&
                              str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%which_L1B_meas_within_this_BRC2 = "//trim(str_IntAus)

    text = ENDGRP_to_text(int(L2B_Grouping_ADS%reason_to_end_this_group))
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%reason_to_end_this_group = "//trim(text)

    call SetIntAuc_or_missing(L2B_Grouping_ADS%rangebin_causing_group_to_end,&
                              str_IntAuc,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%rangebin_causing_group_to_end = "//trim(str_IntAuc)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(L2B_Grouping_ADS%FP_On_Upper_Bin_mean,&
                                str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%FP_On_Upper_Bin_mean = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(L2B_Grouping_ADS%FP_On_Upper_Bin_stdv,&
                                str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%FP_On_Upper_Bin_stdv = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"
    
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_Grouping_ADS: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_Grouping_ADS
    !  #]
  subroutine Write_L2B_Grouping_ADS(fileunit, L2B_Grouping_ADS, error_flag)
    !  #[
    !integer,                intent(in)  :: fileunit   ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Grouping_ADS_type), intent(in)  :: L2B_Grouping_ADS ! input
    integer,                intent(out) :: error_flag ! output

    ! local variables
    integer :: nr_of_zero_bytes

    error_flag = no_error

    call write_IntAus_to_bin_file(fileunit, &
         L2B_Grouping_ADS%grouping_result_id, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_DateTime_to_bin_file(fileunit, &
         L2B_Grouping_ADS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_IntAus_to_bin_file(fileunit, &
         L2B_Grouping_ADS%which_L1B_BRC1, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_IntAus_to_bin_file(fileunit, &
         L2B_Grouping_ADS%which_L1B_meas_within_this_BRC1, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_IntAus_to_bin_file(fileunit, &
         L2B_Grouping_ADS%which_L1B_BRC2, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_IntAus_to_bin_file(fileunit, &
         L2B_Grouping_ADS%which_L1B_meas_within_this_BRC2, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_IntAuc_to_bin_file(fileunit, &
         L2B_Grouping_ADS%reason_to_end_this_group, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_IntAuc_to_bin_file(fileunit, &
         L2B_Grouping_ADS%rangebin_causing_group_to_end, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_FAdoxy_to_bin_file(fileunit, &
         L2B_Grouping_ADS%FP_On_Upper_Bin_mean, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_FAdoxy_to_bin_file(fileunit, &
         L2B_Grouping_ADS%FP_On_Upper_Bin_stdv, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 6 spare bytes
    nr_of_zero_bytes = 6
    call write_SpareBytes_to_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_L2B_Grouping_ADS")
    return

  end subroutine Write_L2B_Grouping_ADS
    !  #]
  subroutine Read_L2B_Grouping_ADS(fileunit,L2B_Grouping_ADS,error_flag)
    !  #[
    !integer,                intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Grouping_ADS_type), intent(out) :: L2B_Grouping_ADS
    integer,                intent(out) :: error_flag

    ! local variables
    integer :: nr_of_zero_bytes

    error_flag = no_error

    call read_IntAus_from_bin_file(fileunit, &
         L2B_Grouping_ADS%grouping_result_id, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_DateTime_from_bin_file(fileunit, &
         L2B_Grouping_ADS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAus_from_bin_file(fileunit, &
         L2B_Grouping_ADS%which_L1B_BRC1, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAus_from_bin_file(fileunit, &
         L2B_Grouping_ADS%which_L1B_meas_within_this_BRC1, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAus_from_bin_file(fileunit, &
         L2B_Grouping_ADS%which_L1B_BRC2, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAus_from_bin_file(fileunit, &
         L2B_Grouping_ADS%which_L1B_meas_within_this_BRC2, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAuc_from_bin_file(fileunit, &
         L2B_Grouping_ADS%reason_to_end_this_group, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAuc_from_bin_file(fileunit, &
         L2B_Grouping_ADS%rangebin_causing_group_to_end, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_FAdoxy_from_bin_file(fileunit, &
         L2B_Grouping_ADS%FP_On_Upper_Bin_mean, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_FAdoxy_from_bin_file(fileunit, &
         L2B_Grouping_ADS%FP_On_Upper_Bin_stdv, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 6 spare bytes
    nr_of_zero_bytes = 6
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine L2B_Grouping_ADS")
    return

  end subroutine Read_L2B_Grouping_ADS
    !  #]
  function Get_ByteSize_L2B_Grouping_ADS() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result
    
    c_bytesize = 1*c_bytelen_IntAus + &
                 1*c_bytelen_DateTime + &
                 4*c_bytelen_IntAus + &
                 2*c_bytelen_IntAuc + &
                 2*c_bytelen_FAdoxy + &
                 6 ! spare bytes

    ! typical sizes:
    ! memory size = 4 +20 +4*4 +2*2 +2*8    = 60 bytes
    ! file   size = 2 +12 +4*2 +2*1 +2*8 +6 = 46 bytes

    return

  end function Get_ByteSize_L2B_Grouping_ADS
    !  #]
  !---------------------------------------------------------------------
end module L2B_Grouping_ADS
