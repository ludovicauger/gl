module l2b_wind_profiles_mds
  !  #[ Documentation
  !
  ! a module to store profile definitions which map the individual wind 
  ! results in the l2b_mie_mds and l2b_rayleigh_mds datasets to full or
  ! partial profiles (depending on user settings and availability of
  ! wind results on each rangebin level)
  !
  ! as defined in L2BC IODD, version ...
  ! sec...., p. ..., tables ...
  !
  ! Written by J. de Kloe, KNMI 
  !
  ! Modifications:
  !  25-Nov-2011 J. de Kloe  Initial version
  !  12-Jan-2012 J. de Kloe  added lat/lon fields
  !  15-Feb-2012 J. de Kloe  adapt to changes in l2bc_datastructure
  !                          and add some routines for printing hlos profiles
  !                          (commented out for now)
  !  16-Feb-2012 J. de kloe  simplify Get_ByteSize* functions
  !  29-Feb-2012 J. de Kloe  adapt to changed l2bc_datastructure
  !  14-Mar-2012 J. de Kloe  bugfix in GetByteSize_L2B_WindProfile_MDS
  !  22-Mar-2012 J. de Kloe  add (END)REALABSACC commands in AsciiWrite
  !  18-Apr-2012 J. de Kloe  rename num_valid_winds_in_profile variable
  !                          to num_winds_in_profile
  !  03-Mar-2014 J. de Kloe  move to buffering file IO for binary files
  !  26-Feb-2014 J. de Kloe  change wind/profile id's to IntAul type to
  !                          ensure they can have values larger than 65535
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type
  USE EE_CFI_Datatypes, only: &
       IntAuc, IntAul, IntAl, missing_indicator_IntAl, &
       maxlen_IntAuc, maxlen_IntAul, maxlen_IntAl, &
       SetIntAuc, SetIntAul, SetIntAl_or_missing, &
       c_bytelen_IntAuc, c_bytelen_IntAul, c_bytelen_IntAl, &
       write_IntAl_to_bin_file,  read_IntAl_from_bin_file,  &
       read_IntAuc_from_bin_file, read_IntAul_from_bin_file, &
       read_SpareBytes_from_bin_file, &
       write_IntAuc_to_bin_file, write_IntAul_to_bin_file, &
       write_SpareBytes_to_bin_file, &
       DateTimeType,Construct_KVT_DateTime, DateTimeMissing, &
       InitDateTime, maxlen_DateTime_KVT, c_bytelen_DateTime, &
       write_DateTime_to_bin_file, read_DateTime_from_bin_file
  USE LunManager, only: fileunit_stdout
  USE ErrorHandler, only: no_error, error_programming, error_writing_file
  USE Logging, only: Init_Logging, logmsg, &
                     log_debug,log_info,log_progress,log_warn,log_error

  USE L2B_Parameters, only: Obs_Type_undefined, &
       Obs_Type_cloudy_returns, Obs_Type_clear_returns, &
       GetObsTypeText
  USE AeolusConstants, only: N_range_gates, &
       Undefined_Channel, Mie_Channel, Rayleigh_Channel
  !  #]
  !  #[ type definitions

  implicit none

  ! make all module contents public
  public

  TYPE L2B_Wind_Profile_type
     !  #[
     ! Mie or Rayleigh channel?
     integer(IntAuc) :: Channel

     ! a cloud or no-cloud profile (or any other type we define)
     integer(IntAuc) :: Obs_Type

     ! number of windresults included in this profile
     integer(IntAuc) :: num_winds_in_profile

     ! profile id number (to allow individual winds to refer to their profile)
     integer(IntAul) :: profile_id_number

     ! this id number uniquely identifies individual wind results
     ! for each channel. We use the mie_obs_rangebin_count
     ! and rayl_obs_rangebin_count variables on our working_datastructure
     ! to define these id numbers. An id of 0 means no result.
     integer(IntAul), dimension(N_range_gates) :: wind_result_id_number

     ! 1 spare byte

  END TYPE L2B_Wind_Profile_type
     !  #]

  TYPE L2B_Wind_Profile_MDS_type 
     !  #[
     
     ! we have a requirement to have this field in each DSR!
     type(DateTimeType) :: Start_of_Obs_DateTime ! UTC

     ! location associated with this profile
     integer(IntAl) :: Profile_lat_start   ! [10^-6 degN]
     integer(IntAl) :: Profile_lat_average ! [10^-6 degN]
     integer(IntAl) :: Profile_lat_stop    ! [10^-6 degN]
     integer(IntAl) :: Profile_lon_start   ! [10^-6 degE]
     integer(IntAl) :: Profile_lon_average ! [10^-6 degE]
     integer(IntAl) :: Profile_lon_stop    ! [10^-6 degE]

     ! datetimes associated with this profile
     type(DateTimeType)  :: Profile_DateTime_Start   ! UTC
     type(DateTimeType)  :: Profile_DateTime_Average ! UTC     
     type(DateTimeType)  :: Profile_DateTime_Stop    ! UTC
     !
     ! each MDS contains a single Mie or Rayleigh profile
     TYPE(L2B_Wind_Profile_type) :: L2B_Wind_Profile
     !
     ! Remember that we can have as many datasetrecords of this
     ! type as we like, as long as they are all the same length
     ! Summary values like total number of valid Mie winds and other
     ! such statistics belong in the SPH is we decide this is useful.
     !
  END TYPE L2B_Wind_Profile_MDS_type
     !  #]

  !  #]
contains
  !---------------------------------------------------------------------
  subroutine Init_L2B_Wind_Profile(L2B_Wind_Profile)
    !  #[
    TYPE(L2B_Wind_Profile_type), intent(out) :: L2B_Wind_Profile

    L2B_Wind_Profile%Channel  = int(Undefined_Channel, IntAuc)
    L2B_Wind_Profile%Obs_Type = int(Obs_Type_undefined, IntAuc)
    L2B_Wind_Profile%num_winds_in_profile = 0
    L2B_Wind_Profile%profile_id_number = 0
    L2B_Wind_Profile%wind_result_id_number(:) = 0

  end subroutine Init_L2B_Wind_Profile
    !  #]
  subroutine Set_Channel_L2B_Wind_Profile(L2B_Wind_Profile, Channel, &
                                          error_flag)
    !  #[
    TYPE(L2B_Wind_Profile_type), intent(out) :: L2B_Wind_Profile
    integer, intent(in)  :: Channel
    integer, intent(out) :: error_flag

    ! local variables
    character(len=35) :: strvalue

    ! init
    error_flag = no_error

    ! sanity check
    if ( (Channel .ne. Mie_Channel)     .and. &
         (Channel .ne. Rayleigh_channel)      ) then
       write(strvalue,*,err=999) Channel
       call logmsg(log_error,"ERROR in Set_Channel_L2B_Wind_Profile: "//&
            "Channel should be set to either Mie_Channel or "//&
            "Rayleigh_Channel, but currently seems to have a different "//&
            "value: "//trim(adjustl(strvalue)))
       error_flag = error_programming
       return
    end if

    L2B_Wind_Profile%Channel  = int(Channel, IntAuc)

    return

999 call logmsg(log_error,"ERROR in Set_Channel_L2B_Wind_Profile: "//&
         "could not convert Channel from integer to string")
    error_flag = error_programming
    return

  end subroutine Set_Channel_L2B_Wind_Profile
    !  #]
  subroutine Set_ObsType_L2B_Wind_Profile(L2B_Wind_Profile, Obs_Type, &
                                          error_flag)
    !  #[
    TYPE(L2B_Wind_Profile_type), intent(out) :: L2B_Wind_Profile
    integer, intent(in)  :: Obs_Type
    integer, intent(out) :: error_flag

    ! local variables
    character(len=35) :: strvalue

    ! init
    error_flag = no_error

    ! sanity checks
    if ( (Obs_Type .ne. Obs_Type_cloudy_returns) .and. &
         (Obs_Type .ne. Obs_Type_clear_returns)        ) then 
       write(strvalue,*,err=999) Obs_Type
       call logmsg(log_error, "ERROR in Set_ObsType_L2B_Wind_Profile: "//&
            "Obs_Type should be set to either Obs_Type_cloudy_returns or "//&
            "Obs_Type_clear_returns, but currently seems to have a "//&
            "different value: "//trim(adjustl(strvalue)))
       error_flag = error_programming
       return
    end if

    L2B_Wind_Profile%Obs_Type = int(Obs_Type, IntAuc)

    return

999 call logmsg(log_error,"ERROR in Set_ObsType_L2B_Wind_Profile: "//&
         "could not convert Obs_Type from integer to string")
    error_flag = error_programming
    return

  end subroutine Set_ObsType_L2B_Wind_Profile
    !  #]
  subroutine Print_L2B_Wind_Profile(L2B_Wind_Profile, &
                                    prefix, PrintAll, error_flag)
    !  #[
    TYPE(L2B_Wind_Profile_type), intent(in)  :: L2B_Wind_Profile ! input
    character(len=*),            intent(in)  :: prefix           ! input
    logical,                     intent(in)  :: PrintAll         ! input
    integer,                     intent(out) :: error_flag       ! output

    call AsciiWrite_L2B_Wind_Profile(L2B_Wind_Profile, fileunit_stdout, &
                                     prefix, PrintAll, error_flag)

  end subroutine Print_L2B_Wind_Profile
    !  #]
  subroutine AsciiWrite_L2B_Wind_Profile(L2B_Wind_Profile, fileunit, &
                                         prefix, PrintAll, error_flag)
    !  #[
    TYPE(L2B_Wind_Profile_type), intent(in)  :: L2B_Wind_Profile ! input
    integer,                     intent(in)  :: fileunit         ! input
    character(len=*),            intent(in)  :: prefix           ! input
    logical,                     intent(in)  :: PrintAll         ! input
    integer,                     intent(out) :: error_flag       ! output
    
    ! local variables                                                           
    character(len=maxlen_IntAuc) :: str_IntAuc
    character(len=maxlen_IntAul) :: str_IntAul
    character(len=256)           :: ObsTypeText
    integer            :: r, step
    character(len=2)   :: str_cntr

    ! Mie_Channel or Rayleigh_Channel ?
    if (L2B_Wind_Profile%Channel .eq. Mie_Channel) then
       write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Channel                    = Mie_Channel"
    else
       write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Channel                    = Rayleigh_Channel"
    end if

    ObsTypeText = GetObsTypeText(int(L2B_Wind_Profile%Obs_Type))
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Obs_Type                   = "//trim(ObsTypeText)
    
    call SetIntAuc(L2B_Wind_Profile%num_winds_in_profile, &
                   str_IntAuc,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%num_winds_in_profile = "//trim(str_IntAuc)

    call SetIntAul(L2B_Wind_Profile%profile_id_number, &
                   str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%profile_id_number          = "//trim(str_IntAul)

    IF (PrintAll) THEN
       step = 1
    ELSE
       step = N_range_gates-1
    END IF
    do r=1,N_range_gates,step
       write(str_cntr,"(i2.2)",err=998) r
       call SetIntAul(L2B_Wind_Profile%wind_result_id_number(r), &
                      str_IntAul,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%wind_result_id_number("//&
            trim(str_cntr)//") = "//trim(str_IntAul)
    end do

    return

998 call logmsg(log_error,"Error in AsciiWrite_L2B_Wind_Profile: "//&
                "could not convert the counter r to a string ..")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_Wind_Profile: "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_Wind_Profile
    !  #]
  subroutine Read_L2B_Wind_Profile(fileunit, L2B_Wind_Profile, error_flag)
    !  #[
    !integer,                     intent(in)  :: fileunit         ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Wind_Profile_type), intent(out) :: L2B_Wind_Profile ! output
    integer,                     intent(out) :: error_flag       ! output

    ! local variables
    integer :: r, nr_of_zero_bytes

    ! init
    error_flag = no_error

    call read_IntAuc_from_bin_file(fileunit, &
         L2B_Wind_Profile%Channel, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call read_IntAuc_from_bin_file(fileunit, &
         L2B_Wind_Profile%Obs_Type, error_flag)    
    IF (error_flag .ne. no_error) goto 999

    call read_IntAuc_from_bin_file(fileunit, &
         L2B_Wind_Profile%num_winds_in_profile, error_flag)    
    IF (error_flag .ne. no_error) goto 999

    call read_IntAul_from_bin_file(fileunit, &
         L2B_Wind_Profile%profile_id_number, error_flag)    
    IF (error_flag .ne. no_error) goto 999

    do r=1,N_range_gates
       call read_IntAul_from_bin_file(fileunit, &
            L2B_Wind_Profile%wind_result_id_number(r), error_flag)    
       IF (error_flag .ne. no_error) goto 999
    end do

    ! 1 spare byte
    nr_of_zero_bytes = 1
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 999

    !------------------------------
    ! done
    !------------------------------
    return

999 call logmsg(log_error,"ABORTING subroutine Read_L2B_Wind_Profile")
    return

  end subroutine Read_L2B_Wind_Profile
    !  #]
  subroutine Write_L2B_Wind_Profile(fileunit, L2B_Wind_Profile, error_flag)
    !  #[
    !integer,                     intent(in)  :: fileunit         ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Wind_Profile_type), intent(in)  :: L2B_Wind_Profile ! input
    integer,                     intent(out) :: error_flag       ! output

    ! local variables
    integer :: r, nr_of_zero_bytes

    ! init
    error_flag = no_error

    call write_IntAuc_to_bin_file(fileunit, &
         L2B_Wind_Profile%Channel, error_flag)    
    IF (error_flag .ne. no_error) goto 999

    call write_IntAuc_to_bin_file(fileunit, &
         L2B_Wind_Profile%Obs_Type, error_flag)    
    IF (error_flag .ne. no_error) goto 999

    call write_IntAuc_to_bin_file(fileunit, &
         L2B_Wind_Profile%num_winds_in_profile, error_flag)    
    IF (error_flag .ne. no_error) goto 999

    call write_IntAul_to_bin_file(fileunit, &
         L2B_Wind_Profile%profile_id_number, error_flag)    
    IF (error_flag .ne. no_error) goto 999

    do r=1,N_range_gates
       call write_IntAul_to_bin_file(fileunit, &
            L2B_Wind_Profile%wind_result_id_number(r), error_flag)    
       IF (error_flag .ne. no_error) goto 999
    end do

    ! 1 spare byte
    nr_of_zero_bytes = 1
    call write_SpareBytes_to_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 999

    !------------------------------
    ! done
    !------------------------------
    return

999 call logmsg(log_error,"ABORTING subroutine Write_L2B_Wind_Profile")
    return

  end subroutine Write_L2B_Wind_Profile
    !  #]
  function Get_ByteSize_L2B_Wind_Profile() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_IntAuc * 3 + &
                 c_bytelen_IntAul * 1 + &
                 c_bytelen_IntAul * N_range_gates + &
                 1  ! 27 items in total and 1 spare byte

    ! typical sizes
    ! memory size = 2*3+8*1+8*24   = 206 bytes
    ! file   size = 1*3+4*1+4*24+1 = 104 bytes

  end function Get_ByteSize_L2B_Wind_Profile
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_L2B_Wind_Profile_MDS(L2B_Wind_Profile_MDS)
    !  #[
    type(L2B_Wind_Profile_MDS_type), intent(out) :: L2B_Wind_Profile_MDS

    ! init
    call InitDateTime(L2B_Wind_Profile_MDS%Start_of_Obs_DateTime)
    L2B_Wind_Profile_MDS%Profile_lat_start   = missing_indicator_IntAl
    L2B_Wind_Profile_MDS%Profile_lat_average = missing_indicator_IntAl
    L2B_Wind_Profile_MDS%Profile_lat_stop    = missing_indicator_IntAl
    L2B_Wind_Profile_MDS%Profile_lon_start   = missing_indicator_IntAl
    L2B_Wind_Profile_MDS%Profile_lon_average = missing_indicator_IntAl
    L2B_Wind_Profile_MDS%Profile_lon_stop    = missing_indicator_IntAl

    call InitDateTime(L2B_Wind_Profile_MDS%Profile_DateTime_Start)
    call InitDateTime(L2B_Wind_Profile_MDS%Profile_DateTime_Average)
    call InitDateTime(L2B_Wind_Profile_MDS%Profile_DateTime_Stop)

    ! TODO: add profile geoloc items

    call Init_L2B_Wind_Profile(L2B_Wind_Profile_MDS%L2B_Wind_Profile)

  end subroutine Init_L2B_Wind_Profile_MDS
    !  #]
  subroutine Print_L2B_Wind_Profile_MDS(L2B_Wind_Profile_MDS, &
                                        prefix,PrintAll,error_flag)
    !  #[
    TYPE(L2B_Wind_Profile_MDS_type), &
                      intent(in)  :: L2B_Wind_Profile_MDS ! input
    character(len=*), intent(in)  :: prefix     ! input
    logical,          intent(in)  :: PrintAll   ! input
    integer,          intent(out) :: error_flag ! output

    call AsciiWrite_L2B_Wind_Profile_MDS(L2B_Wind_Profile_MDS, &
                        fileunit_stdout,prefix,PrintAll,error_flag)

  end subroutine Print_L2B_Wind_Profile_MDS
    !  #]
  subroutine AsciiWrite_L2B_Wind_Profile_MDS(L2B_Wind_Profile_MDS, &
                            fileunit,prefix,PrintAll,error_flag)
    !  #[
    TYPE(L2B_Wind_Profile_MDS_type), &
                      intent(in)  :: L2B_Wind_Profile_MDS ! input
    integer,          intent(in)  :: fileunit   ! input
    character(len=*), intent(in)  :: prefix     ! input
    logical,          intent(in)  :: PrintAll   ! input
    integer,          intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_DateTime_KVT) :: str_DateTime
    character(len=maxlen_IntAl)        :: str_IntAl

    ! init
    error_flag = no_error

    if (DateTimeMissing(L2B_Wind_Profile_MDS%Start_of_Obs_DateTime)) then
       str_DateTime = "[missing]"
    else
       str_DateTime = &
            Construct_KVT_DateTime(L2B_Wind_Profile_MDS%Start_of_Obs_DateTime)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_of_obs_datetime = "//trim(str_DateTime)

    write(fileunit,"(a)",err=999) "REALABSACC(1.1)"

    call SetIntAl_or_missing(L2B_Wind_Profile_MDS%Profile_lat_start,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Profile_lat_start = "//trim(str_IntAl)
    
    call SetIntAl_or_missing(L2B_Wind_Profile_MDS%Profile_lat_average,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Profile_lat_average = "//trim(str_IntAl)
    
    call SetIntAl_or_missing(L2B_Wind_Profile_MDS%Profile_lat_stop,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Profile_lat_stop = "//trim(str_IntAl)
    
    call SetIntAl_or_missing(L2B_Wind_Profile_MDS%Profile_lon_start,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Profile_lon_start = "//trim(str_IntAl)
    
    call SetIntAl_or_missing(L2B_Wind_Profile_MDS%Profile_lon_average,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Profile_lon_average = "//trim(str_IntAl)
    
    call SetIntAl_or_missing(L2B_Wind_Profile_MDS%Profile_lon_stop,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Profile_lon_stop = "//trim(str_IntAl)
    
    write(fileunit,"(a)",err=999) "ENDREALABSACC"

    if (DateTimeMissing(L2B_Wind_Profile_MDS%Profile_DateTime_Start)) then
       str_DateTime = "[missing]"
    else
       str_DateTime = Construct_KVT_DateTime(&
                               L2B_Wind_Profile_MDS%Profile_DateTime_Start)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Profile_DateTime_Start   = "//trim(str_DateTime)

    if (DateTimeMissing(L2B_Wind_Profile_MDS%Profile_DateTime_Average)) then
       str_DateTime = "[missing]"
    else
       str_DateTime = Construct_KVT_DateTime(&
                               L2B_Wind_Profile_MDS%Profile_DateTime_Average)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Profile_DateTime_Average = "//trim(str_DateTime)

    if (DateTimeMissing(L2B_Wind_Profile_MDS%Profile_DateTime_Stop)) then
       str_DateTime = "[missing]"
    else
       str_DateTime = Construct_KVT_DateTime(&
                               L2B_Wind_Profile_MDS%Profile_DateTime_Stop)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Profile_DateTime_Stop    = "//trim(str_DateTime)

    call AsciiWrite_L2B_Wind_Profile(L2B_Wind_Profile_MDS%L2B_Wind_Profile, &
         fileunit, trim(prefix)//"%L2B_Wind_Profile", PrintAll, error_flag)
    IF (error_flag .ne. no_error) goto 999

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_Wind_Profile_MDS: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_Wind_Profile_MDS
    !  #]
  subroutine Write_L2B_Wind_Profile_MDS(fileunit, L2B_Wind_Profile_MDS, &
                                        error_flag)
    !  #[
    !integer, intent(in)  :: fileunit ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Wind_Profile_MDS_type), &
             intent(in)  :: L2B_Wind_Profile_MDS ! input
    integer, intent(out) :: error_flag ! output

    ! init
    error_flag = no_error

    call write_DateTime_to_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_IntAl_to_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Profile_lat_start,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_IntAl_to_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Profile_lat_average,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_IntAl_to_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Profile_lat_stop,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_IntAl_to_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Profile_lon_start,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_IntAl_to_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Profile_lon_average,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_IntAl_to_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Profile_lon_stop,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_DateTime_to_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Profile_DateTime_Start,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_DateTime_to_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Profile_DateTime_Average,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_DateTime_to_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Profile_DateTime_Stop,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call Write_L2B_Wind_Profile(fileunit, &
         L2B_Wind_Profile_MDS%L2B_Wind_Profile, error_flag)
    IF (error_flag .ne. no_error) goto 999

    !------------------------------
    ! done
    !------------------------------
    return

999 call logmsg(log_error,"ABORTING subroutine Write_L2B_Wind_Profile_MDS")
    return

  end subroutine Write_L2B_Wind_Profile_MDS
    !  #]
  subroutine Read_L2B_Wind_Profile_MDS(fileunit, L2B_Wind_Profile_MDS, &
                                       error_flag)
    !  #[
    !integer, intent(in)  :: fileunit ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Wind_Profile_MDS_type), &
             intent(out) :: L2B_Wind_Profile_MDS ! output
    integer, intent(out) :: error_flag ! output

    ! init
    error_flag = no_error

    call read_DateTime_from_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call read_IntAl_from_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Profile_lat_start,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call read_IntAl_from_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Profile_lat_average,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call read_IntAl_from_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Profile_lat_stop,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call read_IntAl_from_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Profile_lon_start,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call read_IntAl_from_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Profile_lon_average,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call read_IntAl_from_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Profile_lon_stop,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call read_DateTime_from_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Profile_DateTime_Start,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call read_DateTime_from_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Profile_DateTime_Average,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call read_DateTime_from_bin_file(fileunit, &
         L2B_Wind_Profile_MDS%Profile_DateTime_Stop,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call Read_L2B_Wind_Profile(fileunit, &
         L2B_Wind_Profile_MDS%L2B_Wind_Profile, error_flag)
    IF (error_flag .ne. no_error) goto 999

    !------------------------------
    ! done
    !------------------------------
    return

999 call logmsg(log_error,"ABORTING subroutine Read_L2B_Wind_Profile_MDS")
    return

  end subroutine Read_L2B_Wind_Profile_MDS
    !  #]
  function GetByteSize_L2B_WindProfile_MDS() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_DateTime   + &
                 6*c_bytelen_IntAl    + &
                 3*c_bytelen_DateTime + &
                 Get_ByteSize_L2B_Wind_Profile()
  
    ! typical sizes
    ! memory size = 20 +6*4 +20*3 +206 = 310 bytes
    ! file   size = 12 +6*4 +12*3 +104 = 176 bytes
  
  end function GetByteSize_L2B_WindProfile_MDS
    !  #]
  !---------------------------------------------------------------------
end module l2b_wind_profiles_mds
