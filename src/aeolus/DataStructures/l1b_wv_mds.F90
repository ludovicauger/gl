module L1B_WV_MDS
  !  #[ Documentation
  !
  !     a module to handle the L1B Wind Velocity (WV) Measurement dataset
  !
  !     See also the L1BP files: 
  !          L1bP_Draft_1/aeolus/common/PFR/src/
  !             PFR_LevelOneBProduct???WindVelocity???DSR.cc/.hh
  !
  !     for the code that defines this datablock in the L1BP
  !
  !     Written by J. de Kloe, KNMI 
  !     created:     04-08-2005
  !
  ! Modifications:
  !  05-Sep-2005 D. Tan     Upgrade to DLR TDS v1.2
  !                         Ref AE.TN.DLR.IODD-L1B.050705 (draft).
  !  10-Jan-2006 J. de Kloe new DateTime type
  !  28-Mar-2006 P. Poli    Upgrade to DLR IODD AE.TN.DLR.APM-L1B.150206
  !  12-May-2006 D. Tan     Null use of ParKind1 module
  !  03-Nov-2006 P. Poli    moved and cleaned-up reading part
  !  03-Jan-2008 J. de Kloe added nullify statements to make the code
  !                         more robust
  !  16-Jan-2008 J. de Kloe phase out integer kind i_ 
  !  07-Oct-2008 J. de Kloe force input parameters of the btest() function
  !                         to have identical integer type, to prevent 
  !                         44 ANSI warnings on SUNOS
  !  20-Mar-2009 J. de Kloe change i1_ and r8_ to IntAc and FAdoxy to make
  !                         the module more in line with the rest of our 
  !                         code
  !  25-Jun-2010 J. de Kloe added workaround to enforce checking bits 
  !                         4 upto 8 of the Mie_ref_pulse_quality_flag
  !                         to always be zero in Read_Wind_Profile()
  !  18-Nov-2010 J. de Kloe adapted to IODD v3.11, used by L1B v5.06
  !  04-Jan-2011 J. de Kloe corrected a remark to express a clarification
  !                         made in L1B IODD v3.12 
  !                         (see sec. 6.3.8, p.117, table 6-102)
  !  10-Mar-2011 J. de Kloe added AsciiWrite and Write subroutines
  !                         and GetByteSize functions
  !  10-mar-2011 J. de Kloe replaced all print statements by logmsg() calls
  !  06-Apr-2011 J. de Kloe reordered some parameter lists to make them more
  !                         consistent with the other datasets
  !  08-Apr-2011 J. de Kloe added a few forgotten initialisations
  !  12-Apr-2011 J. de Kloe init flags to 0 in stead of missing
  !  29-Apr-2011 J. de Kloe fix integer kinds in btest() calls
  !  07-Jul-2011 J. de Kloe remove workarounds to read old L1B file versions
  !  03-Nov-2011 J. de Kloe temporary disable flag checks to allow reading
  !                         of L1B v6.00 products and
  !                         remove double consistency checks
  !  18-Nov-2011 J. de Kloe move bit handling to the helper routines
  !                         ee_bit_set, ee_bit_clear, ee_bit_test
  !  18-Nov-2011 J. de Kloe add 2 forgotten inits for PrintingRayleigh
  !  16-Feb-2012 J. de kloe simplify Get_ByteSize* functions
  !  15-Jan-2014 J. de Kloe adapted to L1B v6.02
  !  06-Mar-2014 J. de Kloe move to buffering file IO for binary files
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Numerics, only: real2txt
  USE DataSetDescriptor, only: DSD_type, get_start_of_dsr, get_end_of_dsr
  USE DataSetDescriptor, only: Print_DSD ! for debugging
  USE EE_CFI_Datatypes, only: ee_bit_set, ee_bit_clear, ee_bit_test, &
       DateTimeType,Construct_KVT_DateTime,&
       InitDateTime, write_DateTime_to_bin_file, &
       read_DateTime_from_bin_file, maxlen_DateTime_KVT, &
       maxlen_IntAc, &
       read_IntAuc_from_bin_file, SetIntAc_or_missing, &
       read_IntAus_from_bin_file, &
       IntAuc, IntAc, IntAus, IntAd, IntAl, &
       read_FAdoxy_from_bin_file, FAdoxy, missing_indicator_FAdoxy, &
       read_IntAc_from_bin_file, &
       write_IntAus_to_bin_file, write_FAdoxy_to_bin_file, &
       write_IntAuc_to_bin_file, write_IntAc_to_bin_file, &
       maxlen_IntAusFlags, maxlen_Fadoxy_full, SetIntAusFlags, &
       maxlen_IntAucFlags, SetIntAucFlags, &
       SetFAdoFull_or_Missing, c_bytelen_IntAus, & 
       c_bytelen_FAdoxy, c_bytelen_IntAuc, c_bytelen_IntAc, &
       c_bytelen_DateTime, DateTimeMissing, missing_indicator_IntAc, &
       missing_indicator_IntAuc
  USE DirectBinaryIO, only: SetFilePointer, AdvanceFilePointer, &
       DirectBinaryIO_fileunit_type
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
       error_reading_file, error_writing_file
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE LunManager, only: fileunit_stdout, get_filename
  !  #]
  !  #[ type definitions

  implicit none

  TYPE Alt_bin_wind_info_type ! see sec. 6.3.8, table 6-55, of L1B_iodd 4.02
     integer(IntAus) :: bin_quality_flag
     real(FAdoxy)    :: wind_velocity    ! [m/s]
  END TYPE Alt_bin_wind_info_type

  TYPE Obs_Wind_Profile_type ! see sec. 6.3.8, table 6-53, of L1B_iodd 4.02
     integer(IntAuc) :: Mie_ref_pulse_quality_flag
     integer(IntAuc) :: Rayleigh_ref_pulse_quality_flag
     TYPE(Alt_bin_wind_info_type), &
          dimension(:), pointer :: Mie_alt_bin_wind_info
     TYPE(Alt_bin_wind_info_type), &
          dimension(:), pointer :: Rayleigh_alt_bin_wind_info
  END TYPE Obs_Wind_Profile_type

  TYPE Meas_Wind_Profile_type ! see sec. 6.3.8, table 6-54, of L1B_iodd 4.02
     integer(IntAuc) :: Mie_ref_pulse_quality_flag
     integer(IntAuc) :: Rayleigh_ref_pulse_quality_flag
     TYPE(Alt_bin_wind_info_type), &
          dimension(:), pointer :: Mie_alt_bin_wind_info
     integer(IntAus) :: Mie_ground_quality_flag
     real(FAdoxy)    :: Mie_ground_wind_velocity ! [m/2]
     TYPE(Alt_bin_wind_info_type), &
          dimension(:), pointer :: Rayleigh_alt_bin_wind_info
     integer(IntAus) :: Rayleigh_ground_quality_flag
     real(FAdoxy)    :: Rayleigh_ground_wind_velocity ! [m/2]
  END TYPE Meas_Wind_Profile_type

  ! Line_of_Sight_wind_flag is a 1-byte enum field and can have
  ! the numerical values "0": indicates a HLOS wind is computed
  ! and                  "1": indicates a LOS wind is computed

  TYPE L1B_WV_MDS_type ! see sec. 6.3.8, table 6-52, of L1B_iodd 4.02
     type(DateTimeType)  :: start_of_obs_datetime    ! UTC
     integer(IntAc)      :: Line_of_Sight_wind_flag  ! Enum of 1 byte
     TYPE(Obs_Wind_Profile_type)                         :: Obs_Wind_Profile
     TYPE(Meas_WInd_Profile_type), dimension(:), pointer :: Meas_Wind_Profile
  END TYPE L1B_WV_MDS_type

  !  #]
contains
  !---------------------------------------------------------------------
  subroutine Init_alt_bin_wind_info(Alt_bin_wind_info)
    !  #[
    TYPE(Alt_bin_wind_info_type), intent(out) :: Alt_bin_wind_info

    Alt_bin_wind_info%bin_quality_flag = 0_IntAus
    Alt_bin_wind_info%wind_velocity = missing_indicator_FAdoxy

  end subroutine Init_alt_bin_wind_info
    !  #]
  subroutine Print_alt_bin_wind_info(Alt_bin_wind_info, PrintingRayleigh, &
                                     prefix, error_flag)
    !  #[
    TYPE(Alt_bin_wind_info_type), intent(in) :: Alt_bin_wind_info ! input
    logical,          intent(in)  :: PrintingRayleigh    ! input
    character(len=*), intent(in)  :: prefix              ! input
    integer,          intent(out) :: error_flag          ! output

    call AsciiWrite_alt_bin_wind_info(Alt_bin_wind_info, PrintingRayleigh,&
                                      fileunit_stdout, prefix, error_flag)

  end subroutine Print_alt_bin_wind_info
    !  #]
  subroutine AsciiWrite_alt_bin_Quality_Flgs(Flags, PrintingRayleigh, &
                  fileunit, prefix, error_flag)
    !  #[
    integer(IntAus),  intent(in)  :: Flags            ! input
    logical,          intent(in)  :: PrintingRayleigh ! input
    integer,          intent(in)  :: fileunit         ! input
    character(len=*), intent(in)  :: prefix           ! input
    integer,          intent(out) :: error_flag       ! output

    error_flag = no_error
    
    ! The L1B IODD description for these flags is:
    ! (see table 6-55 in L1B IODD v4.02)

    ! bit 1: overall validity. Data invalid 1, otherwise 0
    ! bit 2: SNR below SNR threshold 1, default 0
    ! bit 3: Data saturation found 1, otherwise 0
    ! bit 4: Data spike found 1, otherwise 0
    ! bit 5: Reference pulse invalid 1, otherwise 0
    ! bit 6: Source packet invalid 1, otherwise 0
    ! bit 7: num. valid pulses is below meas_cavity_lock_status_threshold 1,
    !        otherwise 0
    ! bit 8: Spacecraft attitude not on target 1, otherwise 0
    ! bit 9: for Mie: peak not found 1, otherwise 0;
    !        for Rayleigh: rayleigh response not found 1, otherwise 0
    ! bit 10: absolute wind above wind velocity threshold 1, default 0
    ! bit 11: For Rayleigh set to 1 if polynomialfit of errors responses
    !         was used but no valid root of the polynomial was found,
    !         otherwise 0.
    !         For Mie: spare, set to 0.
    ! bit 12: Bin was detected as ground bin, otherwise 0.
    ! bits 13-16: reserved for later use

    IF (ee_bit_test(Flags, 1)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 1: overall validity. Data invalid"
    END IF
    IF (ee_bit_test(Flags, 2)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 2: over SNR below SNR threshold"
    END IF
    IF (ee_bit_test(Flags, 3)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 3: data saturation found"
    END IF
    IF (ee_bit_test(Flags, 4)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 4: data spike found"
    END IF
    IF (ee_bit_test(Flags, 5)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 5: ref. pulse invalid"
    END IF
    IF (ee_bit_test(Flags, 6)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 6: source packet invalid"
    END IF
    IF (ee_bit_test(Flags, 7)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 7: num. valid pulses is below "//&
            "meas_cavity_lock_status_threshold"
    END IF
    IF (ee_bit_test(Flags, 8)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 8: spacecraft attitude not on target"
    END IF

    IF (ee_bit_test(Flags, 9)) THEN
       if (PrintingRayleigh) then
          write(fileunit,"(a)",err=999) trim(prefix)//&
               "==>flag 9: Rayleigh response not found"
       else
          write(fileunit,"(a)",err=999) trim(prefix)//&
               "==>flag 9: Mie peak not found"
       end if
    END IF
    IF (ee_bit_test(Flags, 10)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 10: absolute wind above wind velocity threshold"
    END IF
    IF (ee_bit_test(Flags, 11)) THEN
       if (PrintingRayleigh) then
          write(fileunit,"(a)",err=999) trim(prefix)//&
               "==>flag 11: polynomialfit of errors responses was used "//&
               "but no valid root of the polynomial was found"
       !else
          ! for Mie this is supposed to be a spare bit !
          ! checking for it to be zero has already been done during reading
          ! of the L1B product, so its no use to repeat that here.
       end if
    END IF
    IF (ee_bit_test(Flags, 12)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 12:  Bin was detected as ground bin"
    END IF

    ! flags/bits 13-16: reserved for later use
    ! checking for them to be zero has already been done during reading
    ! of the L1B product, so its no use to repeat that here.
    
    return

    999 call logmsg(log_error,"ERROR in AsciiWrite_Data_Quality_Flags: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_alt_bin_Quality_Flgs
    !  #]
  subroutine AsciiWrite_alt_bin_wind_info(Alt_bin_wind_info, PrintingRayleigh,&
                                          fileunit, prefix, error_flag)
    !  #[
    TYPE(Alt_bin_wind_info_type), intent(in) :: Alt_bin_wind_info
    logical,          intent(in)  :: PrintingRayleigh ! input
    integer,          intent(in)  :: fileunit         ! input
    character(len=*), intent(in)  :: prefix           ! input
    integer,          intent(out) :: error_flag       ! output

    ! local variable
    character(len=maxlen_IntAusFlags) :: str_IntAusFlags
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy

    error_flag = no_error

    call SetIntAusFlags(Alt_bin_wind_info%bin_quality_flag,&
                        str_IntAusFlags,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Bin_Quality_Flag = "//trim(str_IntAusFlags)

    IF (Alt_bin_wind_info%bin_quality_flag .ne. 0) THEN
       call AsciiWrite_alt_bin_Quality_Flgs(Alt_bin_wind_info%bin_quality_flag,&
                  PrintingRayleigh, fileunit, prefix, error_flag)
    END IF

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Alt_bin_wind_info%wind_velocity,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%wind_velocity    = "//&
         trim(str_FAdoxy)//" [m/s]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_alt_bin_wind_info: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_alt_bin_wind_info
    !  #]
  subroutine Read_Alt_Bin_Wind_Info(alt_bin_wind_info, fileunit, &
                                    ReadingRayleigh, error_flag)
    !  #[
    TYPE(Alt_bin_wind_info_type), intent(out) :: alt_bin_wind_info ! result
    !integer, intent(in)  :: fileunit        ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input

    logical, intent(in)  :: ReadingRayleigh ! input
    integer, intent(out) :: error_flag      ! result

    ! local variables
    integer(IntAus) :: value_IntAus
    real(FAdoxy)    :: value_FAdoxy
    logical         :: invalid_flag_found
    character(len=maxlen_IntAusFlags) :: str_IntAusFlags

    error_flag = no_error

    ! read the 2 bytes holding the 16 data quality flags
    call read_IntAus_from_bin_file(fileunit,value_IntAus,error_flag)
    IF (error_flag .ne. no_error) return
    alt_bin_wind_info%bin_quality_flag = value_IntAus

    ! The L1B IODD description for these flags is:
    ! (see table 6-55 in L1B IODD v4.02)

    ! bit 1: overall validity. Data invalid 1, otherwise 0
    ! bit 2: SNR below SNR threshold 1, default 0
    ! bit 3: Data saturation found 1, otherwise 0
    ! bit 4: Data spike found 1, otherwise 0
    ! bit 5: Reference pulse invalid 1, otherwise 0
    ! bit 6: Source packet invalid 1, otherwise 0
    ! bit 7: num. valid pulses is below meas_cavity_lock_status_threshold 1,
    !        otherwise 0
    ! bit 8: Spacecraft attitude not on target 1, otherwise 0
    ! bit 9: for Mie: peak not found 1, otherwise 0;
    !        for Rayleigh: rayleigh response not found 1, otherwise 0
    ! bit 10: absolute wind above wind velocity threshold 1, default 0
    ! bit 11: For Rayleigh set to 1 if polynomialfit of errors responses
    !         was used but no valid root of the polynomial was found,
    !         otherwise 0.
    !         For Mie: spare, set to 0.
    ! bit 12: Bin was detected as ground bin, otherwise 0.
    ! bits 13-16: reserved for later use

    IF (value_IntAus .ne. 0) THEN
       ! Check to make sure that bits 13 upto 16 are zero
       ! since these are unused according to the L1B IODD.
       ! Same for bit 11 in case of Mie results.
       invalid_flag_found = .false.

       IF (.not. ReadingRayleigh) THEN
          IF (ee_bit_test(value_IntAus, 11)) invalid_flag_found = .true.
       END IF
       IF (ee_bit_test(value_IntAus, 13)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAus, 14)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAus, 15)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAus, 16)) invalid_flag_found = .true.

       IF (invalid_flag_found) THEN
          call SetIntAusFlags(value_IntAus,str_IntAusFlags,error_flag)
          if (error_flag .ne. no_error) return
          call logmsg(log_error,"Error in Read_Alt_Bin_Wind_Info: "//&
               "invalid bit value found in: "//&
               "alt_bin_wind_info%bin_quality_flag; flags 13 to 16 "//&
               "should be zero (and 11 for Mie results), but actual "//&
               "values are: "//&
               trim(str_IntAusFlags))
          error_flag = error_reading_file
          return
       END IF
    END IF

    ! read the wind velocity
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    alt_bin_wind_info%wind_velocity = value_FAdoxy

  end subroutine Read_Alt_Bin_Wind_Info
    !  #]
  subroutine Write_Alt_Bin_Wind_Info(alt_bin_wind_info, fileunit, error_flag)
    !  #[
    TYPE(Alt_bin_wind_info_type), intent(in) :: alt_bin_wind_info ! input
    !integer, intent(in)  :: fileunit        ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag      ! result

    error_flag = no_error

    call write_IntAus_to_bin_file(fileunit,&
         alt_bin_wind_info%bin_quality_flag,error_flag)
    IF (error_flag .ne. no_error) return
    
    call write_FAdoxy_to_bin_file(fileunit,&
         alt_bin_wind_info%wind_velocity,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Alt_Bin_Wind_Info
    !  #]
  function GetByteSize_Alt_Bin_Wind_Info() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_IntAus + c_bytelen_FAdoxy

    ! typical sizes
    ! memory size = 4+8 = 12 bytes
    ! file   size = 2+8 = 10 bytes

  end function GetByteSize_Alt_Bin_Wind_Info
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_Obs_Wind_Profile(Wind_Profile, N_range_gates, error_flag)
    !  #[
    TYPE(Obs_Wind_Profile_type), intent(out) :: Wind_Profile ! output
    integer,   intent(in)  :: N_range_gates ! input
    integer,   intent(out) :: error_flag    ! output

        ! local variable
    integer :: r, AllocStatus

    error_flag = no_error

    Wind_Profile%Mie_ref_pulse_quality_flag      = 0_IntAuc
    Wind_Profile%Rayleigh_ref_pulse_quality_flag = 0_IntAuc

    IF (N_range_gates .eq. 0) THEN
       ! init them to be empty
       nullify(Wind_Profile%Mie_alt_bin_wind_info)
       nullify(Wind_Profile%Rayleigh_alt_bin_wind_info)
    ELSE
       allocate(Wind_Profile%Mie_alt_bin_wind_info(N_range_gates),&
            STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Init_Obs_Wind_Profile")
          error_flag = error_allocate
          return
       END IF
       
       allocate(Wind_Profile%Rayleigh_alt_bin_wind_info(N_range_gates),&
            STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Init_Obs_Wind_Profile")
          error_flag = error_allocate
          return
       END IF

       DO r=1,N_range_gates
          call Init_Alt_Bin_Wind_Info(Wind_Profile%Mie_alt_bin_wind_info(r))
          call Init_Alt_Bin_Wind_Info(Wind_Profile%Rayleigh_alt_bin_wind_info(r))
       END DO
    END IF

  end subroutine Init_Obs_Wind_Profile
    !  #]
  subroutine Delete_Obs_Wind_Profile(Wind_Profile)
    !  #[
    TYPE(Obs_Wind_Profile_type), intent(inout) :: Wind_Profile

    IF ( associated(Wind_Profile%Mie_alt_bin_wind_info)) THEN
       deallocate(Wind_Profile%Mie_alt_bin_wind_info)
       nullify(Wind_Profile%Mie_alt_bin_wind_info)
    END IF

    IF ( associated(Wind_Profile%Rayleigh_alt_bin_wind_info)) THEN
       deallocate(Wind_Profile%Rayleigh_alt_bin_wind_info)
       nullify(Wind_Profile%Rayleigh_alt_bin_wind_info)
    END IF

  end subroutine Delete_Obs_Wind_Profile
    !  #]
  subroutine Print_Obs_Wind_Profile(Wind_Profile, prefix, PrintAll, &
                                error_flag)
    !  #[
    TYPE(Obs_Wind_Profile_type), intent(in)  :: Wind_Profile
    character(len=*),        intent(in)  :: prefix       ! input
    logical,                 intent(in)  :: PrintAll     ! input
    integer,                 intent(out) :: error_flag   ! output

    call AsciiWrite_Obs_Wind_Profile(Wind_Profile, fileunit_stdout, prefix, &
                                     PrintAll, error_flag)

  end subroutine Print_Obs_Wind_Profile
    !  #]
  subroutine AsciiWr_Ref_Pulse_Quality_Flags(Flags, PrintingRayleigh, &
                                             fileunit, prefix, error_flag)
    !  #[
    integer(IntAuc),  intent(in)  :: Flags      ! input
    logical,          intent(in)  :: PrintingRayleigh ! input
    integer,          intent(in)  :: fileunit   ! input
    character(len=*), intent(in)  :: prefix     ! input
    integer,          intent(out) :: error_flag ! output

    ! bit 1: overall validity. Data invalid 1, otherwise 0
    ! bit 2: for Mie: peak not found 1, otherwise 0; for Rayleigh always 0
    ! bit 3: all reference pulses corresponding to the current measurement
    !        eliminated (source packet invalid, data corruption or
    !        laser frequency unlucked) 1, otherwise 0
    ! bits 4-8: reserved for later use

    IF (ee_bit_test(Flags, 1)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 1: overall validity. Data invalid"
    END IF
    IF (ee_bit_test(Flags, 2)) THEN
       if (.not. PrintingRayleigh) then
          write(fileunit,"(a)",err=999) trim(prefix)//&
               "==>flag 2: Mie peak not found"
       !else
          ! for Rayleigh this is supposed to be a allways 0.
          ! checking for it to be zero has already been done during reading
          ! of the L1B product, so its no use to repeat that here.
       end if
    END IF
    IF (ee_bit_test(Flags, 3)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 3: all ref. pulses are eliminated"
    END IF

    return

    999 call logmsg(log_error,"ERROR in AsciiWr_Ref_Pulse_Quality_Flags: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWr_Ref_Pulse_Quality_Flags
    !  #]
  subroutine AsciiWrite_Obs_Wind_Profile(Wind_Profile, fileunit, prefix, &
                                     PrintAll, error_flag)
    !  #[
    TYPE(Obs_Wind_Profile_type), intent(in)  :: Wind_Profile ! input
    integer,                 intent(in)  :: fileunit     ! input
    character(len=*),        intent(in)  :: prefix       ! input
    logical,                 intent(in)  :: PrintAll     ! input
    integer,                 intent(out) :: error_flag   ! output

    ! local variables
    integer :: r, s, step
    logical :: PrintingRayleigh
    character(len=2) :: str_cntr
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags

    call SetIntAucFlags(Wind_Profile%Mie_ref_pulse_quality_flag,&
                        str_IntAucFlags,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_ref_pulse_quality_flag      = "//&
         trim(str_IntAucFlags)

    IF (Wind_Profile%Mie_ref_pulse_quality_flag .ne. 0) THEN
       PrintingRayleigh = .false.
       call AsciiWr_Ref_Pulse_Quality_Flags(&
            Wind_Profile%Mie_ref_pulse_quality_flag, &
            PrintingRayleigh, fileunit,&
            trim(prefix)//"%Mie_ref_pulse_quality_flag",error_flag)
       if (error_flag .ne. no_error) return
    END IF

    call SetIntAucFlags(Wind_Profile%Rayleigh_ref_pulse_quality_flag,&
                        str_IntAucFlags,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_ref_pulse_quality_flag = "//&
         trim(str_IntAucFlags)

    IF (Wind_Profile%Rayleigh_ref_pulse_quality_flag .ne. 0) THEN
       PrintingRayleigh = .true.
       call AsciiWr_Ref_Pulse_Quality_Flags(&
            Wind_Profile%Rayleigh_ref_pulse_quality_flag, &
            PrintingRayleigh, fileunit,&
            trim(prefix)//"%Rayleigh_ref_pulse_quality_flag",error_flag)
       if (error_flag .ne. no_error) return
    END IF

    IF (associated(Wind_Profile%Mie_alt_bin_wind_info)) THEN
       s = size(Wind_Profile%Mie_alt_bin_wind_info)
       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF

       DO r=1,s,step
          write(str_cntr,"(i2.2)",err=998) r
          PrintingRayleigh = .false.
          call AsciiWrite_Alt_bin_wind_info(&
                    Wind_Profile%Mie_alt_bin_wind_info(r),&
                    PrintingRayleigh, fileunit, &
                    trim(prefix)//"%Mie_alt_bin_wind_info("//&
                    trim(adjustl(str_cntr))//")", error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
        write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_alt_bin_wind_info [seems not associated]"
    END IF

    IF (associated(Wind_Profile%Rayleigh_alt_bin_wind_info)) THEN
       s = size(Wind_Profile%Rayleigh_alt_bin_wind_info)
       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF

       DO r=1,s,step
          write(str_cntr,"(i2.2)",err=998) r
          PrintingRayleigh = .true.
          call AsciiWrite_Alt_bin_wind_info(&
                    Wind_Profile%Rayleigh_alt_bin_wind_info(r),&
                    PrintingRayleigh, fileunit, &
                    trim(prefix)//"%Rayleigh_alt_bin_wind_info("//&
                    trim(adjustl(str_cntr))//")", error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
        write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayleigh_alt_bin_wind_info [seems not associated]"
    END IF

    return

998 call logmsg(log_error,"conversion error in AsciiWrite_Obs_Wind_Profile: "//&
         "could not convert the counter r to a string ..")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Obs_Wind_Profile: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Obs_Wind_Profile
    !  #]
  subroutine Read_Obs_Wind_Profile(Wind_Profile,fileunit,N_range_gates,&
                                   error_flag)
    !  #[
    TYPE(Obs_Wind_Profile_type), intent(inout) :: Wind_Profile ! result
    !integer,   intent(in)  :: fileunit            ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,   intent(in)  :: N_range_gates       ! input
    integer,   intent(out) :: error_flag          ! result

    ! local variables
    logical         :: invalid_flag_found, ReadingRayleigh
    integer         :: r
    integer(IntAuc) :: value_IntAuc
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags
    character(len=2)  :: txt1, txt2

    error_flag = no_error

    IF (.not. associated(Wind_Profile%Mie_alt_bin_wind_info)) THEN
       call logmsg(log_error,"ERROR in Read_Wind_Profile: "//&
            "the datastructure Obs_Wind_Profile%Mie_alt_bin_wind_info(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF
    IF (.not. associated(Wind_Profile%Rayleigh_alt_bin_wind_info)) THEN
       call logmsg(log_error,"ERROR in Read_Wind_Profile: "//&
            "the datastructure Obs_Wind_Profile%Mie_alt_bin_wind_info(:) "//&
            "seems to be not associated...")
       error_flag = error_programming
    END IF

    ! bit 1: overall validity. Data invalid 1, otherwise 0
    ! bit 2: for Mie: peak not found 1, otherwise 0; for Rayleigh always 0
    ! bit 3: all reference pulses corresponding to the current measurement
    !        eliminated (source packet invalid, data corruption or
    !        laser frequency unlucked) 1, otherwise 0
    ! bit 4: always 0
    ! bit 5: always 0
    ! bit 6: always 0
    ! bit 7: always 0
    ! bit 8: always 0

    call read_IntAuc_from_bin_file(fileunit,value_IntAuc,error_flag)
    IF (error_flag .ne. no_error) return
    Wind_Profile%Mie_ref_pulse_quality_flag = value_IntAuc

    IF (value_IntAuc .ne. 0) THEN
       ! check to make sure that bits 4 upto 8 are zero
       invalid_flag_found = .false.

       IF (ee_bit_test(value_IntAuc, 4)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAuc, 5)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAuc, 6)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAuc, 7)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAuc, 8)) invalid_flag_found = .true.

       IF (invalid_flag_found) THEN
          call SetIntAucFlags(value_IntAuc,str_IntAucFlags,error_flag)
          if (error_flag .ne. no_error) return
          call logmsg(log_error,"Error in read_Obs_Wind_Profile: "//&
               "invalid bit value found in: "//&
               "Obs_Wind_Profile%Mie_ref_pulse_quality_flag; flags 4 to 8 "//&
               "should be zero, but actual values are: "//&
               trim(str_IntAucFlags))
          error_flag = error_reading_file
          return
       END IF
    END IF

    call read_IntAuc_from_bin_file(fileunit,value_IntAuc,error_flag)
    IF (error_flag .ne. no_error) return
    Wind_Profile%Rayleigh_ref_pulse_quality_flag = value_IntAuc

    IF (value_IntAuc .ne. 0) THEN
       ! check to make sure that bits 4 upto 8 are zero
       invalid_flag_found = .false.
       IF (ee_bit_test(value_IntAuc, 4)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAuc, 5)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAuc, 6)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAuc, 7)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAuc, 8)) invalid_flag_found = .true.

       IF (invalid_flag_found) THEN
          call SetIntAucFlags(Wind_Profile%Rayleigh_ref_pulse_quality_flag,&
                              str_IntAucFlags,error_flag)
          if (error_flag .ne. no_error) return
          call logmsg(log_error,"Error in read_Obs_Wind_Profile: "//&
               "invalid bit value found in: "//&
               "Obs_Wind_Profile%Rayleigh_ref_pulse_quality_flag; flags "//&
               "4 to 8 should be zero, but actual values are: "//&
               trim(str_IntAucFlags))
          error_flag = error_reading_file
          return
       END IF
    END IF

    ! check if the struct was initialised with the correct nr of rangegates
    IF (N_range_gates .ne. size(Wind_Profile%Mie_alt_bin_wind_info)) THEN
       write(txt1,*,err=998) size(Wind_Profile%Mie_alt_bin_wind_info)
       write(txt2,*,err=999) N_range_gates
       call logmsg(log_error,"ERROR in Read_Obs_Wind_Profile: "//&
            "the datastructure Obs_Wind_Profile%Mie_alt_bin_wind_info(:) "//&
            "has room for"//trim(adjustl(txt1))//&
            "rangegates, but the nr of rangegates in the current "//&
            "datafile seems to be "//trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF

    ! read the alt_bin_wind_info structure for the 24 Mie rangegates
    DO r=1,N_range_gates ! 24
       ReadingRayleigh = .false.
       call read_Alt_Bin_Wind_Info(Wind_Profile%Mie_alt_bin_wind_info(r),&
                                   fileunit,ReadingRayleigh,error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! check if the struct was initialised with the correct nr of rangegates
    IF (N_range_gates .ne. size(Wind_Profile%Rayleigh_alt_bin_wind_info)) THEN
       write(txt1,*,err=997) size(Wind_Profile%Rayleigh_alt_bin_wind_info)
       write(txt2,*,err=999) N_range_gates
       call logmsg(log_error,"ERROR in Read_Obs_Wind_Profile: "//&
            "the datastructure Obs_Wind_Profile%Rayleigh_alt_bin_wind_info(:) "//&
            "has room for"//trim(adjustl(txt1))//&
            "rangegates, but the nr of rangegates in the current "//&
            "datafile seems to be "//trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF

    ! read the alt_bin_wind_info structure for the 24 Rayleigh rangegates
    DO r=1,N_range_gates ! 24
       ReadingRayleigh = .true.
       call read_Alt_Bin_Wind_Info(Wind_Profile%Rayleigh_alt_bin_wind_info(r),&
                                   fileunit,ReadingRayleigh,error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    
    return

997 call logmsg(log_error,"ERROR in Read_Obs_Wind_Profile: could not convert "//&
         "size(Obs_Wind_Profile%Rayleigh_alt_bin_wind_info) from integer to string")
    error_flag = error_programming
    return

998 call logmsg(log_error,"ERROR in Read_Obs_Wind_Profile: could not convert "//&
         "size(Obs_Wind_Profile%Mie_alt_bin_wind_info) from integer to string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in Read_Obs_Wind_Profile: could not convert "//&
         "N_range_gates from integer to string")
    error_flag = error_programming
    return

  end subroutine Read_Obs_Wind_Profile
    !  #]
  subroutine Write_Obs_Wind_Profile(Wind_Profile,fileunit,error_flag)
    !  #[
    TYPE(Obs_Wind_Profile_type), intent(in) :: Wind_Profile ! input
    !integer,   intent(in)  :: fileunit            ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,   intent(out) :: error_flag          ! output

    ! local variables
    integer         :: r

    error_flag = no_error

    IF (.not. associated(Wind_Profile%Mie_alt_bin_wind_info)) THEN
       call logmsg(log_error,"ERROR in Write_Obs_Wind_Profile: "//&
            "the datastructure Obs_Wind_Profile%Mie_alt_bin_wind_info(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF
    IF (.not. associated(Wind_Profile%Rayleigh_alt_bin_wind_info)) THEN
       call logmsg(log_error,"ERROR in Write_Obs_Wind_Profile: "//&
            "the datastructure Obs_Wind_Profile%Mie_alt_bin_wind_info(:) "//&
            "seems to be not associated...")
       error_flag = error_programming
    END IF

    call write_IntAuc_to_bin_file(fileunit,&
         Wind_Profile%Mie_ref_pulse_quality_flag,error_flag)
    IF (error_flag .ne. no_error) return

    call write_IntAuc_to_bin_file(fileunit,&
         Wind_Profile%Rayleigh_ref_pulse_quality_flag,error_flag)
    IF (error_flag .ne. no_error) return

    
    DO r=1,size(Wind_Profile%Mie_alt_bin_wind_info) ! 24
       call write_Alt_Bin_Wind_Info(Wind_Profile%Mie_alt_bin_wind_info(r),&
                                    fileunit,error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    DO r=1,size(Wind_Profile%Rayleigh_alt_bin_wind_info) ! 24
       call write_Alt_Bin_Wind_Info(Wind_Profile%Rayleigh_alt_bin_wind_info(r),&
                                    fileunit,error_flag)
       IF (error_flag .ne. no_error) return
    END DO

  end subroutine Write_Obs_Wind_Profile
    !  #]
  function GetByteSize_Obs_Wind_Profile(Wind_Profile) result(c_bytesize)
    !  #[
    TYPE(Obs_Wind_Profile_type), intent(in) :: Wind_Profile ! input
    integer :: c_bytesize ! result

    c_bytesize = 2*c_bytelen_IntAuc
    if (associated(Wind_Profile%Mie_alt_bin_wind_info)) then
       c_bytesize = c_bytesize + &
            size(Wind_Profile%Mie_alt_bin_wind_info) * &
            GetByteSize_Alt_Bin_Wind_Info()
    end if
    if (associated(Wind_Profile%Rayleigh_alt_bin_wind_info)) then
       c_bytesize = c_bytesize + &
            size(Wind_Profile%Rayleigh_alt_bin_wind_info) * &
            GetByteSize_Alt_Bin_Wind_Info()
    end if

    ! typical sizes
    ! memory size = 2*2 + 24*12 + 24*12 = 580 bytes
    ! file   size = 2*1 + 24*10 + 24*10 = 482 bytes

  end function GetByteSize_Obs_Wind_Profile
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_Meas_Wind_Profile(Wind_Profile, N_range_gates, error_flag)
    !  #[
    TYPE(Meas_Wind_Profile_type), intent(out) :: Wind_Profile ! output
    integer,   intent(in)  :: N_range_gates ! input
    integer,   intent(out) :: error_flag    ! output

    ! local variable
    integer :: r, AllocStatus

    error_flag = no_error

    Wind_Profile%Mie_ref_pulse_quality_flag      = 0_IntAuc
    Wind_Profile%Rayleigh_ref_pulse_quality_flag = 0_IntAuc

    IF (N_range_gates .eq. 0) THEN
       ! init the array to be empty
       nullify(Wind_Profile%Mie_alt_bin_wind_info)
    ELSE
       allocate(Wind_Profile%Mie_alt_bin_wind_info(N_range_gates),&
            STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Init_Meas_Wind_Profile")
          error_flag = error_allocate
          return
       END IF
       DO r=1,N_range_gates
          call Init_Alt_Bin_Wind_Info(Wind_Profile%Mie_alt_bin_wind_info(r))
       END DO
    END IF

    Wind_Profile%Mie_ground_quality_flag  = 0_IntAus
    Wind_Profile%Mie_ground_wind_velocity = missing_indicator_FAdoxy

    IF (N_range_gates .eq. 0) THEN
       ! init the array to be empty
       nullify(Wind_Profile%Rayleigh_alt_bin_wind_info)
    ELSE
       allocate(Wind_Profile%Rayleigh_alt_bin_wind_info(N_range_gates),&
            STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Init_Meas_Wind_Profile")
          error_flag = error_allocate
          return
       END IF
       DO r=1,N_range_gates
          call Init_Alt_Bin_Wind_Info(&
                    Wind_Profile%Rayleigh_alt_bin_wind_info(r))
       END DO
    END IF

    Wind_Profile%Rayleigh_ground_quality_flag  = 0_IntAus
    Wind_Profile%Rayleigh_ground_wind_velocity = missing_indicator_FAdoxy

  end subroutine Init_Meas_Wind_Profile
    !  #]
  subroutine Delete_Meas_Wind_Profile(Wind_Profile)
    !  #[
    TYPE(Meas_Wind_Profile_type), intent(inout) :: Wind_Profile

    IF ( associated(Wind_Profile%Mie_alt_bin_wind_info)) THEN
       deallocate(Wind_Profile%Mie_alt_bin_wind_info)
       nullify(Wind_Profile%Mie_alt_bin_wind_info)
    END IF

    IF ( associated(Wind_Profile%Rayleigh_alt_bin_wind_info)) THEN
       deallocate(Wind_Profile%Rayleigh_alt_bin_wind_info)
       nullify(Wind_Profile%Rayleigh_alt_bin_wind_info)
    END IF

  end subroutine Delete_Meas_Wind_Profile
    !  #]
  subroutine Print_Meas_Wind_Profile(Wind_Profile, prefix, PrintAll, &
                                     error_flag)
    !  #[
    TYPE(Meas_Wind_Profile_type), intent(in)  :: Wind_Profile
    character(len=*),        intent(in)  :: prefix       ! input
    logical,                 intent(in)  :: PrintAll     ! input
    integer,                 intent(out) :: error_flag   ! output

    call AsciiWrite_Meas_Wind_Profile(Wind_Profile, fileunit_stdout, prefix, &
                                 PrintAll, error_flag)

  end subroutine Print_Meas_Wind_Profile
    !  #]
!  subroutine AsciiWr_Ref_Pulse_Quality_Flags(Flags, PrintingRayleigh, &
!                                             fileunit, prefix, error_flag)
    !  #[
    ! definition is identical to the one used by Obs_Wind_Profile_type
    ! above so use that subroutine in stead
    !
!  end subroutine AsciiWr_Ref_Pulse_Quality_Flags
    !  #]

!  subroutine AsciiWrite_Ground_Quality_Flag(Flags, PrintingRayleigh, &
!                                            fileunit, prefix, error_flag)
    !  #[
    ! definition is identical to the one used by Alt_bin_wind_info_type
    ! above so use AsciiWrite_alt_bin_Quality_Flgs in stead
    !
!  end subroutine AsciiWrite_Ground_Quality_Flag
    !  #]
  subroutine AsciiWrite_Meas_Wind_Profile(Wind_Profile, fileunit, prefix, &
                                          PrintAll, error_flag)
    !  #[
    TYPE(Meas_Wind_Profile_type), intent(in)  :: Wind_Profile ! input
    integer,                 intent(in)  :: fileunit     ! input
    character(len=*),        intent(in)  :: prefix       ! input
    logical,                 intent(in)  :: PrintAll     ! input
    integer,                 intent(out) :: error_flag   ! output

    ! local variables
    integer :: r, s, step
    logical :: PrintingRayleigh
    character(len=2) :: str_cntr
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags
    character(len=maxlen_IntAusFlags) :: str_IntAusFlags
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy

    call SetIntAucFlags(Wind_Profile%Mie_ref_pulse_quality_flag,&
                        str_IntAucFlags,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_ref_pulse_quality_flag      = "//&
         trim(str_IntAucFlags)

    IF (Wind_Profile%Mie_ref_pulse_quality_flag .ne. 0) THEN
       PrintingRayleigh = .false.
       call AsciiWr_Ref_Pulse_Quality_Flags(&
            Wind_Profile%Mie_ref_pulse_quality_flag, &
            PrintingRayleigh, fileunit,&
            trim(prefix)//"%Mie_ref_pulse_quality_flag",error_flag)
       if (error_flag .ne. no_error) return
    END IF

    call SetIntAucFlags(Wind_Profile%Rayleigh_ref_pulse_quality_flag,&
                        str_IntAucFlags,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_ref_pulse_quality_flag = "//&
         trim(str_IntAucFlags)

    IF (Wind_Profile%Rayleigh_ref_pulse_quality_flag .ne. 0) THEN
       PrintingRayleigh = .true.
       call AsciiWr_Ref_Pulse_Quality_Flags(&
            Wind_Profile%Rayleigh_ref_pulse_quality_flag, &
            PrintingRayleigh, fileunit,&
            trim(prefix)//"%Rayleigh_ref_pulse_quality_flag",error_flag)
       if (error_flag .ne. no_error) return
    END IF

    IF (associated(Wind_Profile%Mie_alt_bin_wind_info)) THEN
       s = size(Wind_Profile%Mie_alt_bin_wind_info)
       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF

       DO r=1,s,step
          write(str_cntr,"(i2.2)",err=998) r
          PrintingRayleigh = .false.
          call AsciiWrite_Alt_bin_wind_info(&
                    Wind_Profile%Mie_alt_bin_wind_info(r),&
                    PrintingRayleigh, fileunit, &
                    trim(prefix)//"%Mie_alt_bin_wind_info("//&
                    trim(adjustl(str_cntr))//")", error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
        write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_alt_bin_wind_info [seems not associated]"
    END IF

    call SetIntAusFlags(Wind_Profile%Mie_ground_quality_flag,&
                        str_IntAusFlags,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_ground_quality_flag = "//&
         trim(str_IntAusFlags)

    IF (Wind_Profile%Mie_ground_quality_flag .ne. 0) THEN
       PrintingRayleigh = .false.
       call AsciiWrite_alt_bin_Quality_Flgs(&
            Wind_Profile%Mie_ground_quality_flag, &
            PrintingRayleigh, fileunit,&
            trim(prefix)//"%Mie_ground_quality_flag",error_flag)
       if (error_flag .ne. no_error) return
    END IF

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Wind_Profile%Mie_ground_wind_velocity,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_ground_wind_velocity = "//&
         trim(str_FAdoxy)//" [m/s]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    IF (associated(Wind_Profile%Rayleigh_alt_bin_wind_info)) THEN
       s = size(Wind_Profile%Rayleigh_alt_bin_wind_info)
       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF

       DO r=1,s,step
          write(str_cntr,"(i2.2)",err=998) r
          PrintingRayleigh = .true.
          call AsciiWrite_Alt_bin_wind_info(&
                    Wind_Profile%Rayleigh_alt_bin_wind_info(r),&
                    PrintingRayleigh, fileunit, &
                    trim(prefix)//"%Rayleigh_alt_bin_wind_info("//&
                    trim(adjustl(str_cntr))//")", error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
        write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayleigh_alt_bin_wind_info [seems not associated]"
    END IF

    call SetIntAusFlags(Wind_Profile%Rayleigh_ground_quality_flag,&
                        str_IntAusFlags,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_ground_quality_flag = "//&
         trim(str_IntAusFlags)

    IF (Wind_Profile%Rayleigh_ground_quality_flag .ne. 0) THEN
       PrintingRayleigh = .true.
       call AsciiWrite_alt_bin_Quality_Flgs(&
            Wind_Profile%Rayleigh_ground_quality_flag, &
            PrintingRayleigh, fileunit,&
            trim(prefix)//"%Rayleigh_ground_quality_flag",error_flag)
       if (error_flag .ne. no_error) return
    END IF

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Wind_Profile%Rayleigh_ground_wind_velocity,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_ground_wind_velocity = "//&
         trim(str_FAdoxy)//" [m/s]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

998 call logmsg(log_error,"conversion error in AsciiWrite_Meas_Wind_Profile: "//&
         "could not convert the counter r to a string ..")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Meas_Wind_Profile: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Meas_Wind_Profile
    !  #]
  subroutine Read_Meas_Wind_Profile(Wind_Profile,fileunit,N_range_gates,&
                               error_flag)
    !  #[
    TYPE(Meas_Wind_Profile_type), intent(inout) :: Wind_Profile ! result
    !integer,   intent(in)  :: fileunit            ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,   intent(in)  :: N_range_gates       ! input
    integer,   intent(out) :: error_flag          ! result

    ! local variables
    logical         :: invalid_flag_found, ReadingRayleigh
    integer         :: r
    integer(IntAuc) :: value_IntAuc
    integer(IntAus) :: value_IntAus
    real(FAdoxy)    :: value_FAdoxy
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags
    character(len=maxlen_IntAusFlags) :: str_IntAusFlags
    character(len=2)  :: txt1, txt2

    error_flag = no_error

    IF (.not. associated(Wind_Profile%Mie_alt_bin_wind_info)) THEN
       call logmsg(log_error,"ERROR in Read_Meas_Wind_Profile: "//&
            "the datastructure Meas_Wind_Profile%Mie_alt_bin_wind_info(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF
    IF (.not. associated(Wind_Profile%Rayleigh_alt_bin_wind_info)) THEN
       call logmsg(log_error,"ERROR in Read_Meas_Wind_Profile: "//&
            "the datastructure Meas_Wind_Profile%Mie_alt_bin_wind_info(:) "//&
            "seems to be not associated...")
       error_flag = error_programming
    END IF

    ! bit 1: overall validity. Data invalid 1, otherwise 0
    ! bit 2: for Mie: peak not found 1, otherwise 0; for Rayleigh always 0
    ! bit 3: all reference pulses corresponding to the current measurement
    !        eliminated (source packet invalid, data corruption or
    !        laser frequency unlucked) 1, otherwise 0
    ! bit 4: always 0
    ! bit 5: always 0
    ! bit 6: always 0
    ! bit 7: always 0
    ! bit 8: always 0

    call read_IntAuc_from_bin_file(fileunit,value_IntAuc,error_flag)
    IF (error_flag .ne. no_error) return
    Wind_Profile%Mie_ref_pulse_quality_flag = value_IntAuc

    IF (value_IntAuc .ne. 0) THEN
       ! check to make sure that bits 4 upto 8 are zero
       invalid_flag_found = .false.

       IF (ee_bit_test(value_IntAuc, 4)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAuc, 5)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAuc, 6)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAuc, 7)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAuc, 8)) invalid_flag_found = .true.

       IF (invalid_flag_found) THEN
          call SetIntAucFlags(value_IntAuc,str_IntAucFlags,error_flag)
          if (error_flag .ne. no_error) return
          call logmsg(log_error,"Error in read_Meas_Wind_Profile: "//&
               "invalid bit value found in: "//&
               "Meas_Wind_Profile%Mie_ref_pulse_quality_flag; flags 4 to 8 "//&
               "should be zero, but actual values are: "//&
               trim(str_IntAucFlags))
          error_flag = error_reading_file
          return
       END IF
    END IF

    call read_IntAuc_from_bin_file(fileunit,value_IntAuc,error_flag)
    IF (error_flag .ne. no_error) return
    Wind_Profile%Rayleigh_ref_pulse_quality_flag = value_IntAuc

    IF (value_IntAuc .ne. 0) THEN
       ! check to make sure that bits 4 upto 8 are zero
       invalid_flag_found = .false.
       IF (ee_bit_test(value_IntAuc, 4)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAuc, 5)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAuc, 6)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAuc, 7)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAuc, 8)) invalid_flag_found = .true.

       IF (invalid_flag_found) THEN
          call SetIntAucFlags(Wind_Profile%Rayleigh_ref_pulse_quality_flag,&
                              str_IntAucFlags,error_flag)
          if (error_flag .ne. no_error) return
          call logmsg(log_error,"Error in read_Meas_Wind_Profile: "//&
               "invalid bit value found in: "//&
               "Meas_Wind_Profile%Rayleigh_ref_pulse_quality_flag; flags 4 to 8 "//&
               "should be zero, but actual values are: "//&
               trim(str_IntAucFlags))
!          error_flag = error_reading_file
!          return
       END IF
    END IF

    ! check if the struct was initialised with the correct nr of rangegates
    IF (N_range_gates .ne. size(Wind_Profile%Mie_alt_bin_wind_info)) THEN
       write(txt1,*,err=998) size(Wind_Profile%Mie_alt_bin_wind_info)
       write(txt2,*,err=999) N_range_gates
       call logmsg(log_error,"ERROR in Read_Meas_Wind_Profile: "//&
            "the datastructure Meas_Wind_Profile%Mie_alt_bin_wind_info(:) "//&
            "has room for"//trim(adjustl(txt1))//&
            "rangegates, but the nr of rangegates in the current "//&
            "datafile seems to be "//trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF

    ! read the alt_bin_wind_info structure for the 24 Mie rangegates
    DO r=1,N_range_gates ! 24
       ReadingRayleigh = .false.
       call read_Alt_Bin_Wind_Info(Wind_Profile%Mie_alt_bin_wind_info(r),&
                                   fileunit,ReadingRayleigh,error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    call read_IntAus_from_bin_file(fileunit,value_IntAus,error_flag)
    IF (error_flag .ne. no_error) return
    Wind_Profile%Mie_ground_quality_flag = value_IntAus

    IF (value_IntAus .ne. 0) THEN
       ! Check to make sure that bits 11 and 13 upto 16 are zero
       ! since these are unused according to the L1B IODD.
       invalid_flag_found = .false.

       IF (ee_bit_test(value_IntAus, 11)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAus, 13)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAus, 14)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAus, 15)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAus, 16)) invalid_flag_found = .true.

       IF (invalid_flag_found) THEN
          call SetIntAusFlags(value_IntAus,str_IntAusFlags,error_flag)
          if (error_flag .ne. no_error) return
          call logmsg(log_error,"Error in Read_Meas_Wind_Profile: "//&
               "invalid bit value found in: "//&
               "Wind_Profile%Mie_ground_quality_flag; flags 11 and "//&
               "13 to 16 should be zero, but actual values are: "//&
               trim(str_IntAusFlags))
          error_flag = error_reading_file
          return
       END IF
    END IF
    
    ! read the Mie ground wind velocity
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Wind_Profile%Mie_ground_wind_velocity = value_FAdoxy

    ! check if the struct was initialised with the correct nr of rangegates
    IF (N_range_gates .ne. size(Wind_Profile%Rayleigh_alt_bin_wind_info)) THEN
       write(txt1,*,err=997) size(Wind_Profile%Rayleigh_alt_bin_wind_info)
       write(txt2,*,err=999) N_range_gates
       call logmsg(log_error,"ERROR in Read_Meas_Wind_Profile: "//&
            "the datastructure Meas_Wind_Profile%Rayleigh_alt_bin_wind_info(:) "//&
            "has room for"//trim(adjustl(txt1))//&
            "rangegates, but the nr of rangegates in the current "//&
            "datafile seems to be "//trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF

    ! read the alt_bin_wind_info structure for the 24 Rayleigh rangegates
    DO r=1,N_range_gates ! 24
       ReadingRayleigh = .true.
       call read_Alt_Bin_Wind_Info(Wind_Profile%Rayleigh_alt_bin_wind_info(r),&
                                   fileunit,ReadingRayleigh,error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    
    call read_IntAus_from_bin_file(fileunit,value_IntAus,error_flag)
    IF (error_flag .ne. no_error) return
    Wind_Profile%Rayleigh_ground_quality_flag = value_IntAus

    IF (value_IntAus .ne. 0) THEN
       ! Check to make sure that bits 13 upto 16 are zero
       ! since these are unused according to the L1B IODD.
       invalid_flag_found = .false.

       IF (ee_bit_test(value_IntAus, 13)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAus, 14)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAus, 15)) invalid_flag_found = .true.
       IF (ee_bit_test(value_IntAus, 16)) invalid_flag_found = .true.

       IF (invalid_flag_found) THEN
          call SetIntAusFlags(value_IntAus,str_IntAusFlags,error_flag)
          if (error_flag .ne. no_error) return
          call logmsg(log_error,"Error in Read_Meas_Wind_Profile: "//&
               "invalid bit value found in: "//&
               "Wind_Profile%Rayleigh_ground_quality_flag; flags "//&
               "13 to 16 should be zero, but actual values are: "//&
               trim(str_IntAusFlags))
          error_flag = error_reading_file
          return
       END IF
    END IF

    ! read the Rayleigh ground wind velocity
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Wind_Profile%Rayleigh_ground_wind_velocity = value_FAdoxy
    
    return

997 call logmsg(log_error,"ERROR in Read_Meas_Wind_Profile: could not convert "//&
         "size(Meas_Wind_Profile%Rayleigh_alt_bin_wind_info) from integer to string")
    error_flag = error_programming
    return

998 call logmsg(log_error,"ERROR in Read_Meas_Wind_Profile: could not convert "//&
         "size(Meas_Wind_Profile%Mie_alt_bin_wind_info) from integer to string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in Read_Meas_Wind_Profile: could not convert "//&
         "N_range_gates from integer to string")
    error_flag = error_programming
    return

  end subroutine Read_Meas_Wind_Profile
    !  #]
  subroutine Write_Meas_Wind_Profile(Wind_Profile,fileunit,error_flag)
    !  #[
    TYPE(Meas_Wind_Profile_type), intent(in) :: Wind_Profile ! input
    !integer,   intent(in)  :: fileunit            ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,   intent(out) :: error_flag          ! output

    ! local variables
    integer         :: r

    error_flag = no_error

    IF (.not. associated(Wind_Profile%Mie_alt_bin_wind_info)) THEN
       call logmsg(log_error,"ERROR in Write_Meas_Wind_Profile: "//&
            "the datastructure Meas_Wind_Profile%Mie_alt_bin_wind_info(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF
    IF (.not. associated(Wind_Profile%Rayleigh_alt_bin_wind_info)) THEN
       call logmsg(log_error,"ERROR in Write_Meas_Wind_Profile: "//&
            "the datastructure Meas_Wind_Profile%Mie_alt_bin_wind_info(:) "//&
            "seems to be not associated...")
       error_flag = error_programming
    END IF

    call write_IntAuc_to_bin_file(fileunit,&
         Wind_Profile%Mie_ref_pulse_quality_flag,error_flag)
    IF (error_flag .ne. no_error) return

    call write_IntAuc_to_bin_file(fileunit,&
         Wind_Profile%Rayleigh_ref_pulse_quality_flag,error_flag)
    IF (error_flag .ne. no_error) return

    
    DO r=1,size(Wind_Profile%Mie_alt_bin_wind_info) ! 24
       call write_Alt_Bin_Wind_Info(Wind_Profile%Mie_alt_bin_wind_info(r),&
                                    fileunit,error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    call write_IntAus_to_bin_file(fileunit,&
         Wind_Profile%Mie_ground_quality_flag,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         Wind_Profile%Mie_ground_wind_velocity,error_flag)
    IF (error_flag .ne. no_error) return

    DO r=1,size(Wind_Profile%Rayleigh_alt_bin_wind_info) ! 24
       call write_Alt_Bin_Wind_Info(Wind_Profile%Rayleigh_alt_bin_wind_info(r),&
                                    fileunit,error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    call write_IntAus_to_bin_file(fileunit,&
         Wind_Profile%Rayleigh_ground_quality_flag,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         Wind_Profile%Rayleigh_ground_wind_velocity,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Meas_Wind_Profile
    !  #]
  function GetByteSize_Meas_Wind_Profile(Wind_Profile) result(c_bytesize)
    !  #[
    TYPE(Meas_Wind_Profile_type), intent(in) :: Wind_Profile ! input
    integer :: c_bytesize ! result

    c_bytesize = 2*c_bytelen_IntAuc

    if (associated(Wind_Profile%Mie_alt_bin_wind_info)) then
       c_bytesize = c_bytesize + &
            size(Wind_Profile%Mie_alt_bin_wind_info) * &
            GetByteSize_Alt_Bin_Wind_Info()
    end if
    c_bytesize = c_bytesize + c_bytelen_IntAus
    c_bytesize = c_bytesize + c_bytelen_FAdoxy

    if (associated(Wind_Profile%Rayleigh_alt_bin_wind_info)) then
       c_bytesize = c_bytesize + &
            size(Wind_Profile%Rayleigh_alt_bin_wind_info) * &
            GetByteSize_Alt_Bin_Wind_Info()
    end if
    c_bytesize = c_bytesize + c_bytelen_IntAus
    c_bytesize = c_bytesize + c_bytelen_FAdoxy

    ! typical sizes
    ! memory size = 2*2 + 24*12 + 4 + 8 + 24*12 + 4 + 8 = 604 bytes
    ! file   size = 2*1 + 24*10 + 2 + 8 + 24*10 + 2 + 8 = 502 bytes

  end function GetByteSize_Meas_Wind_Profile
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_L1B_WV_MDS(WV_MDS, N_meas, N_range_gates, error_flag)
    !  #[
    TYPE(L1B_WV_MDS_type), pointer     :: WV_MDS
    integer,               intent(in)  :: N_meas        ! input
    integer,               intent(in)  :: N_range_gates ! input
    integer,               intent(out) :: error_flag    ! output

    ! local variable
    integer :: m, AllocStatus

    error_flag = no_error

    IF (.not. associated(WV_MDS)) THEN
       call logmsg(log_error,"ERROR in Init_L1B_WV_MDS: "//&
            "pointer WV_MDS seems not associated !!!")
       error_flag = error_programming
       return
    END IF
    
    call InitDateTime(WV_MDS%start_of_obs_datetime)

    WV_MDS%Line_of_Sight_wind_flag = missing_indicator_IntAc

    call Init_Obs_Wind_Profile(WV_MDS%Obs_Wind_Profile, N_range_gates, error_flag)
    IF (error_flag .ne. no_error) return

    IF (N_meas .eq. 0) THEN
       ! init it to be empty
       nullify(WV_MDS%Meas_Wind_Profile)
    ELSE
       allocate(WV_MDS%Meas_Wind_Profile(N_meas),STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Init_L1B_WV_MDS")
          error_flag = error_allocate
          return
       END IF
       
       DO m=1,N_meas
          call Init_Meas_Wind_Profile(WV_MDS%Meas_Wind_Profile(m), &
               N_range_gates, error_flag)
          IF (error_flag .ne. no_error) return
       END DO
    END IF

  end subroutine Init_L1B_WV_MDS
    !  #]
  subroutine Delete_L1B_WV_MDS(WV_MDS)
    !  #[
    TYPE(L1B_WV_MDS_type), pointer     :: WV_MDS

    ! local variable
    integer :: m

    IF (.not. associated(WV_MDS)) return
    
    call Delete_Obs_Wind_Profile(WV_MDS%Obs_Wind_Profile)

    IF (associated(WV_MDS%Meas_Wind_Profile)) THEN
       DO m=1,size(WV_MDS%Meas_Wind_Profile) 
          call Delete_Meas_Wind_Profile(WV_MDS%Meas_Wind_Profile(m))
       END DO
       deallocate(WV_MDS%Meas_Wind_Profile)
       nullify(WV_MDS%Meas_Wind_Profile)
    END IF

  end subroutine Delete_L1B_WV_MDS
    !  #]
  subroutine Print_L1B_WV_MDS(WV_MDS, prefix, PrintAll, error_flag)
    !  #[
    TYPE(L1B_WV_MDS_type), pointer     :: WV_MDS     ! input
    character(len=*),      intent(in)  :: prefix     ! input
    logical,               intent(in)  :: PrintAll   ! input
    integer,               intent(out) :: error_flag ! output

    call AsciiWrite_L1B_WV_MDS(WV_MDS, fileunit_stdout, prefix, &
                               PrintAll, error_flag)

  end subroutine Print_L1B_WV_MDS
    !  #]
  subroutine AsciiWrite_L1B_WV_MDS(WV_MDS, fileunit, prefix, &
                                   PrintAll, error_flag)
    !  #[
    TYPE(L1B_WV_MDS_type), pointer     :: WV_MDS     ! input
    integer,               intent(in)  :: fileunit   ! input
    character(len=*),      intent(in)  :: prefix     ! input
    logical,               intent(in)  :: PrintAll   ! input
    integer,               intent(out) :: error_flag ! output

    ! local variables
    integer          :: m, s, step
    character(len=2) :: str_cntr
    character(len=maxlen_DateTime_KVT) :: DateTimeString
    character(len=maxlen_IntAc) :: str_IntAc

    error_flag = no_error

    IF (.not. associated(WV_MDS)) THEN
       call logmsg(log_error,"ERROR in AsciiWrite_L1B_WV_MDS: "//&
            "WV_MDS seems not associated. This should never happen")
       error_flag = error_programming
       return
    END IF

    ! print the date and time
    if (DateTimeMissing(WV_MDS%start_of_obs_datetime)) then
       DateTimeString = "[missing]"
    else
       DateTimeString = Construct_KVT_DateTime(WV_MDS%start_of_obs_datetime)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_of_obs_datetime: "//trim(DateTimeString)

    call SetIntAc_or_missing(WV_MDS%Line_of_Sight_wind_flag,&
                             str_IntAc,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Line_of_Sight_wind_flag = "//trim(str_IntAc)

    call AsciiWrite_Obs_Wind_Profile(WV_MDS%Obs_Wind_Profile, fileunit, &
         trim(prefix)//"%Obs_Wind_Profile", PrintAll, error_flag)
    if (error_flag .ne. no_error) return

    IF (associated(WV_MDS%Meas_Wind_Profile)) THEN
       s = size(WV_MDS%Meas_Wind_Profile)
       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF
       DO m=1,s,step
          write(str_cntr,"(i2.2)",err=998) m
          call AsciiWrite_Meas_Wind_Profile(WV_MDS%Meas_Wind_Profile(m),&
               fileunit,&
               trim(prefix)//"%Meas_Wind_Profile("//&
               trim(adjustl(str_cntr))//")", PrintAll, error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Meas_Wind_Profile(:) = [NOT ASSOCIATED]"
    END IF

    return

998 call logmsg(log_error,"conversion error in AsciiWrite_L1B_WV_MDS: "//&
         "could not convert the counter m to a string ..")
    error_flag = error_programming
    return
    
999 call logmsg(log_error,"ERROR in AsciiWrite_L1B_WV_MDS: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L1B_WV_MDS
    !  #]
  subroutine Read_L1B_WV_MDS(WV_DSD,fileunit,N_Meas_Max,&
                             N_range_gates,WV_MDS, error_flag)
    !  #[

    TYPE(DSD_type),        pointer     :: WV_DSD       ! input
    !integer,               intent(in)  :: fileunit     ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,               intent(in)  :: N_Meas_Max   ! input 
    !                      (used for checking validity of the dataset !)
    integer,               intent(in)  :: N_range_gates ! input
    !                      (used for checking validity of the dataset !)
    TYPE(L1B_WV_MDS_type), pointer     :: WV_MDS       ! result
    integer,               intent(out) :: error_flag   ! result    

    ! local variables
    integer(IntAc)    :: value_IntAc
    integer           :: m
    character(len=2)  :: txt1, txt2

    error_flag = no_error

    ! See the files: L1bP_Draft_1/aeolus/common/PFR/src/
    !        PFR_LevelOneBProduct???WindVelocityDSR.cc/.hh       
    ! for the code that defines this datablock in the L1BP

    IF (.not. associated(WV_DSD)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_WV_MDS: "//&
            "the pointer WV_DSD seems not associated")
       error_flag = error_programming
       return
    END IF

    IF (.not. associated(WV_MDS)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_WV_MDS: "//&
            "the pointer wv_MDS seems not associated")
       error_flag = error_programming
       return
    END IF

    ! read the 12 byte datetime field
    call read_DateTime_from_bin_file(fileunit,&
         WV_MDS%start_of_obs_datetime,error_flag)

    call read_IntAc_from_bin_file(fileunit,value_IntAc,error_flag)
    IF (error_flag .ne. no_error) return
    WV_MDS%Line_of_Sight_wind_flag = value_IntAc

    call Read_Obs_Wind_Profile(WV_MDS%Obs_Wind_Profile, fileunit, &
                           N_range_gates, error_flag)
    IF (error_flag .ne. no_error) return

    IF (.not. associated(WV_MDS%Meas_Wind_Profile)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_WV_MDS: "//&
            "the datastructure WV_MDS%Meas_Wind_Profile(:) seems to be "//&
            "not associated ....")
       error_flag = error_programming
       return
    END IF

    ! check if the struct was initialised with the correct nr of measurements
    IF (N_meas_Max .ne. size(WV_MDS%Meas_Wind_Profile)) THEN
       write(txt1,*,err=998) size(WV_MDS%Meas_Wind_Profile)
       write(txt2,*,err=999) N_meas_Max
       call logmsg(log_error,"ERROR in Read_L1B_WV_MDS: "//&
            "the datastructure L1B%WV_MDS%Meas_Wind_Profile(:) "//&
            "has room for "//trim(adjustl(txt1))//&
            " measurements, but the nr of measurements in the current "//&
            "datafile seems to be "//trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF

    DO m=1,size(WV_MDS%Meas_Wind_Profile)
      call Read_Meas_Wind_Profile(WV_MDS%Meas_Wind_Profile(m), fileunit, &
                              N_range_gates, error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    return

998 call logmsg(log_error,"ERROR in Read_L1B_WV_MDS: could not convert "//&
         "size(WV_MDS%Meas_Wind_Profile) from integer to string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in Read_L1B_WV_MDS: could not convert "//&
         "N_meas_Max from integer to string")
    error_flag = error_programming
    return

  end subroutine Read_L1B_WV_MDS
    !  #]
  subroutine Write_L1B_WV_MDS(WV_MDS, fileunit, error_flag)
    !  #[
    TYPE(L1B_WV_MDS_type), pointer     :: WV_MDS       ! result
    !integer,               intent(in)  :: fileunit     ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,               intent(out) :: error_flag   ! result    

    ! local variables
    integer           :: m

    error_flag = no_error

    IF (.not. associated(WV_MDS)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_WV_MDS: "//&
            "the pointer wv_MDS seems not associated")
       error_flag = error_programming
       return
    END IF

    call logmsg(log_debug,"writing the binary WV_MDS")

    ! write the 12 byte datetime field
    call write_DateTime_to_bin_file(fileunit,&
         WV_MDS%start_of_obs_datetime,error_flag)

    call write_IntAc_to_bin_file(fileunit,&
         WV_MDS%Line_of_Sight_wind_flag,error_flag)
    IF (error_flag .ne. no_error) return
    
    call Write_Obs_Wind_Profile(WV_MDS%Obs_Wind_Profile, fileunit, error_flag)
    IF (error_flag .ne. no_error) return

    IF (.not. associated(WV_MDS%Meas_Wind_Profile)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_WV_MDS: "//&
            "the datastructure WV_MDS%Meas_Wind_Profile(:) seems to be "//&
            "not associated ....")
       error_flag = error_programming
       return
    END IF

    DO m=1,size(WV_MDS%Meas_Wind_Profile)
       call Write_Meas_Wind_Profile(WV_MDS%Meas_Wind_Profile(m), fileunit, &
                               error_flag)
       IF (error_flag .ne. no_error) return
    END DO

  end subroutine Write_L1B_WV_MDS
    !  #]
  function GetByteSize_L1B_WV_MDS(WV_MDS) result(c_bytesize)
    !  #[
    TYPE(L1B_WV_MDS_type), pointer :: WV_MDS ! input
    integer :: c_bytesize ! result

    c_bytesize = 0

    if (.not. associated(WV_MDS)) return

    !                                     file (mem)
    c_bytesize = c_bytelen_DateTime + & ! 12 (20)
                 c_bytelen_IntAc    + & !  1  (1)
                 GetByteSize_Obs_Wind_Profile(WV_MDS%Obs_Wind_Profile)

    if (associated(WV_MDS%Meas_Wind_Profile)) then
       c_bytesize = c_bytesize + &
            size(WV_MDS%Meas_Wind_Profile) * &
            GetByteSize_Meas_Wind_Profile(WV_MDS%Meas_Wind_Profile(1))
    end if

    ! typical sizes
    ! memory size = 20 + 1 + 580 + 30*604 = 18721 bytes
    ! file   size = 12 + 1 + 482 + 30*502 = 15555 bytes

  end function GetByteSize_L1B_WV_MDS
    !  #]
  !---------------------------------------------------------------------
end module L1B_WV_MDS
