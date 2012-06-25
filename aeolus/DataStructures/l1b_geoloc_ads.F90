module L1B_Geoloc_ADS
  !  #[ Documentation
  !     a module to handle the Geolocation annotation dataset
  !
  !     See also the L1BP files: 
  !          L1bP_Draft_1/aeolus/common/PFR/src/
  !             PFR_LevelOneBProductGeolocationDSR.cc
  !             PFR_LevelOneBProductGeolocationDSR.hh
  !     for the code that defines this datablock in the L1BP
  !
  !     Written by J. de Kloe, KNMI 
  !     created:     13-07-2005
  !
  !     Modifications:
  !      02-Sep-2005 D. Tan     Upgrade to DLR TDS v1.2
  !      10-Jan-2006 J. de Kloe new DateTime type
  !      21-Feb-2006 P. Poli    Upgrade to DLR IODD L1B-IODD.231105
  !      28-Mar-2006 P. Poli    Upgrade to DLR IODD AE.TN.DLR.APM-L1B.150206
  !      12-May-2006 D. Tan     Null use of ParKind1 module
  !      03-Nov-2006 P. Poli    use proper missing real/integer indicators;
  !                             moved and cleaned-up reading part
  !      03-Jan-2008 J. de Kloe added nullify statements to make the code
  !                             more robust
  !      16-Jan-2008 J. de Kloe phase out integer kind i_ 
  !      25-Sep-2008 J. de Kloe adapted to L1B v1.11
  !      07-Nov-2008 J. de Kloe rename Geoid_Separation_of_Height_Bin to 
  !                             Geoid_Separation to be follow what is used 
  !                             in the L1B IODD, v5.0
  !      08-Jul-2010 J. de Kloe added AsciiWrite subroutines
  !      15-Jul-2010 J. de Kloe added GetByteSize functions and
  !                             Write subroutines
  !      23-Jul-2010 J. de Kloe corrected some mistakes in the GetByteSize
  !                             functions and updated IODD reference comments
  !      02-Dec-2010 J. de Kloe make some integer conversions explicit
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Numerics, only: i8_, real2txt
  USE DataSetDescriptor, only: DSD_type
  USE EE_CFI_Datatypes, only: DateTimeType,Construct_KVT_DateTime, &
       InitDateTime,  read_DateTime_from_bin_file, &
       read_IntAl_from_bin_file, IntAl, missing_indicator_IntAl, &
       read_IntAs_from_bin_file, IntAs, missing_indicator_IntAs, &
       read_IntAus_from_bin_file,IntAus,missing_indicator_IntAus, &
       read_FAdoxy_from_bin_file,FAdoxy,missing_indicator_FAdoxy, &
       read_sparebytes_from_bin_file, write_sparebytes_to_bin_file, &
       write_DateTime_to_bin_file, write_FAdoxy_to_bin_file, &
       write_IntAs_to_bin_file, write_IntAus_to_bin_file, &
       write_IntAl_to_bin_file, &
       maxlen_DateTime_KVT, maxlen_fadoxy_full, maxlen_IntAl, &
       maxlen_IntAs, maxlen_IntAus, &
       SetIntAus_or_missing, SetFAdoFull_or_missing, &
       SetIntAl_or_missing, SetIntAs_or_missing, &
       c_bytelen_DateTime, c_bytelen_FAdoxy, c_bytelen_IntAl, &
       c_bytelen_IntAs, c_bytelen_IntAus
  USE DirectBinaryIO, only: SetFilePointer
  USE LunManager, only: fileunit_stdout
  USE Logging, only: Init_Logging, logmsg, &
                     log_debug,log_info,log_progress,log_warn,log_error
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
       error_reading_file, error_writing_file
  !  #]
  !  #[ type definitions
  implicit none

  TYPE Obs_AOCS_type ! see sec. 5.3.1, table 5-19, of L1B_iodd v3.10
     type(DateTimeType) :: obs_centroid_datetime ! UTC
     real(FAdoxy)       :: X_Position        ! m
     real(FAdoxy)       :: Y_Position        ! m
     real(FAdoxy)       :: Z_Position        ! m
     real(FAdoxy)       :: X_Velocity        ! m/s
     real(FAdoxy)       :: Y_Velocity        ! m/s
     real(FAdoxy)       :: Z_Velocity        ! m/s
     real(FAdoxy)       :: Roll_Angle        ! deg
     real(FAdoxy)       :: Pitch_Angle       ! deg
     real(FAdoxy)       :: Yaw_Angle         ! deg
     ! spare 8 bytes
  END TYPE Obs_AOCS_type

  TYPE Meas_AOCS_type ! see sec. 5.3.1, table and 5-20, of L1B_iodd v3.10
     type(DateTimeType) :: meas_centroid_datetime ! UTC
     real(FAdoxy)       :: X_Position        ! m
     real(FAdoxy)       :: Y_Position        ! m
     real(FAdoxy)       :: Z_Position        ! m
     real(FAdoxy)       :: X_Velocity        ! m/s
     real(FAdoxy)       :: Y_Velocity        ! m/s
     real(FAdoxy)       :: Z_Velocity        ! m/s
     real(FAdoxy)       :: Roll_Angle        ! deg
     real(FAdoxy)       :: Pitch_Angle       ! deg
     real(FAdoxy)       :: Yaw_Angle         ! deg
     ! spare 8 bytes
  END TYPE Meas_AOCS_type

  ! see sec. 5.3.1, table 5-24, of L1B_iodd v3.10
  TYPE Rangebin_Obs_Geoloc_type
     integer(IntAl) :: lon_of_height_bin ! 10^-6 deg E
     integer(IntAl) :: lat_of_height_bin ! 10^-6 deg N
     real(FAdoxy)   :: alt_of_height_bin ! m
     real(FAdoxy)   :: topoc_azim_of_height_bin ! deg
     real(FAdoxy)   :: topoc_elev_of_height_bin ! deg
     integer(IntAs) :: Target_to_Sun_Visib_Flag ! +1 if sun center visible, 
                                                ! -1 if not visible
     real(FAdoxy)   :: satellite_range_of_height_bin ! m
  END TYPE Rangebin_Obs_Geoloc_type

  ! introduced in files of L1B v.1.11, 
  ! see sec. 5.3.1, table 5-25, of L1B_iodd v3.10
  TYPE Geoloc_of_DEM_Intersect_type
     integer(IntAl) :: lat_of_DEM_intersection     ! 10^-6 deg N
     integer(IntAl) :: lon_of_DEM_intersection     ! 10^-6 deg E
     real(FAdoxy)   :: alt_of_DEM_intersection     ! m
     integer(IntAl) :: arg_of_lat_DEM_intersection ! 10^-6 deg N, w.r.t. ANX
  END TYPE Geoloc_of_DEM_Intersect_type

  ! see sec. 5.3.1, table 5-29, of L1B_iodd v3.10
  TYPE Rangebin_Meas_Geoloc_type
     integer(IntAl) :: lon_of_height_bin ! 10^-6 deg E
     integer(IntAl) :: lat_of_height_bin ! 10^-6 deg N
     real(FAdoxy)   :: alt_of_height_bin ! m
  END TYPE Rangebin_Meas_Geoloc_type

  ! see sec. 5.3.1, tables 5-21+5-22+5-23, of L1B_iodd v3.10
  TYPE Obs_Geolocation_type 
     TYPE(Rangebin_Obs_Geoloc_type),dimension(:),pointer:: Mie_Rangebin_Geoloc
     TYPE(Rangebin_Obs_Geoloc_type),dimension(:),pointer:: Rayleigh_Rangebin_Geoloc
     !
     ! in files of L1B version 1.10 and before these 3 elements occur
     integer(IntAl) :: lat_of_DEM_intersection ! 10^-6 deg N
     integer(IntAl) :: lon_of_DEM_intersection ! 10^-6 deg E
     real(FAdoxy)   :: alt_of_DEM_intersection ! m
     !
     ! in files of L1B version 1.11 and above, this is replaced by 
     ! the following type (holding 4 elements)
     TYPE(Geoloc_of_DEM_Intersect_type) :: Geoloc_of_DEM_Intersection
     !
     real(FAdoxy)   :: Line_of_Sight_Velocity  ! m/s
     real(FAdoxy)   :: Geoid_Separation        ! m
     ! spare: 8 bytes 
  END TYPE Obs_Geolocation_type

  ! see sec. 5.3.1, tables 5-26+5-27+5-28, of L1B_iodd v3.10
  TYPE Meas_Geolocation_type  
     TYPE(Rangebin_Meas_Geoloc_type),dimension(:),pointer:: Mie_Rangebin_Geoloc
     TYPE(Rangebin_Meas_Geoloc_type),dimension(:),pointer:: Rayleigh_Rangebin_Geoloc
     !
     ! in files of L1B version 1.10 and before these 3 elements occur
     integer(IntAl) :: lat_of_DEM_intersection ! 10^-6 deg N
     integer(IntAl) :: lon_of_DEM_intersection ! 10^-6 deg E
     real(FAdoxy)   :: alt_of_DEM_intersection ! m
     !
     ! in files of L1B version 1.11 and above, this is replaced by 
     ! the following type (holding 4 elements)
     TYPE(Geoloc_of_DEM_Intersect_type) :: Geoloc_of_DEM_Intersection
     !
     real(FAdoxy)   :: AOCS_LOS_Velocity  ! m/s
     ! spare: 8 bytes 
  END TYPE Meas_Geolocation_type

  ! see sec. 5.3.1, table 5-18, of L1B_iodd v3.10
  TYPE L1B_Geoloc_ADS_type
     type(DateTimeType)                          :: start_of_obs_datetime ! UTC
     integer(IntAus)                             :: Raw_Instrument_Function
     TYPE(Obs_AOCS_type)                         :: Obs_AOCS
     TYPE(Meas_AOCS_type), dimension(:), pointer :: Meas_AOCS
     TYPE(Obs_Geolocation_type)                         :: Obs_Geoloc
     TYPE(Meas_Geolocation_type), dimension(:), pointer :: Meas_Geoloc
  END TYPE L1B_Geoloc_ADS_type
  !  #]
contains
  !---------------------------------------------------------------------
  subroutine Init_Obs_AOCS(Obs_AOCS)
    !  #[
    TYPE(Obs_AOCS_type), intent(out) :: Obs_AOCS

    call InitDateTime(Obs_AOCS%obs_centroid_datetime)
    Obs_AOCS%X_Position  = missing_indicator_FAdoxy
    Obs_AOCS%Y_Position  = missing_indicator_FAdoxy
    Obs_AOCS%Z_Position  = missing_indicator_FAdoxy
    Obs_AOCS%X_Velocity  = missing_indicator_FAdoxy
    Obs_AOCS%Y_Velocity  = missing_indicator_FAdoxy
    Obs_AOCS%Z_Velocity  = missing_indicator_FAdoxy
    Obs_AOCS%Roll_Angle  = missing_indicator_FAdoxy
    Obs_AOCS%Pitch_Angle = missing_indicator_FAdoxy
    Obs_AOCS%Yaw_Angle   = missing_indicator_FAdoxy

  end subroutine Init_Obs_AOCS
    !  #]
  subroutine Print_Obs_AOCS(Obs_AOCS, prefix, error_flag)
    !  #[
    TYPE(Obs_AOCS_type), intent(in)  :: Obs_AOCS   ! input
    character(len=*),    intent(in)  :: prefix     ! input
    integer,             intent(out) :: error_flag ! output

    call AsciiWrite_Obs_AOCS(Obs_AOCS, fileunit_stdout, &
                             prefix, error_flag)

  end subroutine Print_Obs_AOCS
    !  #]
  subroutine AsciiWrite_Obs_AOCS(Obs_AOCS, fileunit, &
                                 prefix, error_flag)
    !  #[
    TYPE(Obs_AOCS_type), intent(in)  :: Obs_AOCS   ! input
    integer,             intent(in)  :: fileunit   ! input
    character(len=*),    intent(in)  :: prefix     ! input
    integer,             intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_DateTime_KVT) :: str_datetime
    character(len=maxlen_Fadoxy_full)  :: str_FAdoxy

    error_flag = no_error

    ! print the date and time
    str_datetime = Construct_KVT_DateTime(Obs_AOCS%obs_centroid_datetime)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%obs_centroid_datetime = "//trim(str_datetime)
    
    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Obs_AOCS%X_position, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%X_Position            = "//trim(str_FAdoxy)//" [m]"

    call SetFAdoFull_or_Missing(Obs_AOCS%Y_position, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Y_Position            = "//trim(str_FAdoxy)//" [m]"

    call SetFAdoFull_or_Missing(Obs_AOCS%Z_position, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Z_Position            = "//trim(str_FAdoxy)//" [m]"

    call SetFAdoFull_or_Missing(Obs_AOCS%X_velocity, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%X_velocity            = "//trim(str_FAdoxy)//" [m/s]"

    call SetFAdoFull_or_Missing(Obs_AOCS%Y_velocity, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Y_velocity            = "//trim(str_FAdoxy)//" [m/s]"

    call SetFAdoFull_or_Missing(Obs_AOCS%Z_velocity, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Z_velocity            = "//trim(str_FAdoxy)//" [m/s]"

    call SetFAdoFull_or_Missing(Obs_AOCS%Roll_Angle, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Roll_Angle            = "//trim(str_FAdoxy)//" [deg]"

    call SetFAdoFull_or_Missing(Obs_AOCS%Pitch_Angle, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Pitch_Angle           = "//trim(str_FAdoxy)//" [deg]"

    call SetFAdoFull_or_Missing(Obs_AOCS%Yaw_Angle, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Yaw_Angle             = "//trim(str_FAdoxy)//" [deg]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Obs_AOCS: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Obs_AOCS
    !  #]
  function GetByteSize_Obs_AOCS() result(c_bytesize)
    !  #[
    integer(IntAl) :: c_bytesize ! result

    c_bytesize = 1*c_bytelen_DateTime + &
                 9*c_bytelen_FAdoxy   + & ! 10 items in total
                 8 ! spare bytes

    ! typical sizes
    ! memory size = 1*12+9*8   = 84 bytes
    ! file   size = 1*12+9*8+8 = 92 bytes

  end function GetByteSize_Obs_AOCS
    !  #]
  subroutine Write_Obs_AOCS(fileunit,Obs_AOCS,error_flag)
    !  #[
    integer,             intent(in)  :: fileunit     ! input
    TYPE(Obs_AOCS_type), intent(in)  :: Obs_AOCS     ! input
    integer,             intent(out) :: error_flag   ! output

    error_flag = no_error

    ! write the 12 byte datetime field
    call write_DateTime_to_bin_file(fileunit,&
         Obs_AOCS%obs_centroid_datetime,error_flag)
    IF (error_flag .ne. no_error) return

    ! write X_Position
    call write_FAdoxy_to_bin_file(fileunit,Obs_AOCS%X_Position,error_flag)
    IF (error_flag .ne. no_error) return
    
    ! write Y_Position
    call write_FAdoxy_to_bin_file(fileunit,Obs_AOCS%Y_Position,error_flag)
    IF (error_flag .ne. no_error) return
    
    ! write Z_Position
    call write_FAdoxy_to_bin_file(fileunit,Obs_AOCS%Z_Position,error_flag)
    IF (error_flag .ne. no_error) return

    ! write X_Velocity
    call write_FAdoxy_to_bin_file(fileunit,Obs_AOCS%X_Velocity,error_flag)
    IF (error_flag .ne. no_error) return

    ! write Y_Velocity
    call write_FAdoxy_to_bin_file(fileunit,Obs_AOCS%Y_Velocity,error_flag)
    IF (error_flag .ne. no_error) return

    ! write Z_Velocity
    call write_FAdoxy_to_bin_file(fileunit,Obs_AOCS%Z_Velocity,error_flag)
    IF (error_flag .ne. no_error) return

    ! write Roll_Angle
    call write_FAdoxy_to_bin_file(fileunit,Obs_AOCS%Roll_Angle,error_flag)
    IF (error_flag .ne. no_error) return

    ! write Pitch_Angle
    call write_FAdoxy_to_bin_file(fileunit,Obs_AOCS%Pitch_Angle,error_flag)
    IF (error_flag .ne. no_error) return

    ! write Yaw_Angle
    call write_FAdoxy_to_bin_file(fileunit,Obs_AOCS%Yaw_Angle,error_flag)
    IF (error_flag .ne. no_error) return

    ! write the 8 spare bytes
    call write_SpareBytes_to_bin_file(fileunit,8,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Obs_AOCS
    !  #]
  subroutine Read_Obs_AOCS(fileunit,Obs_AOCS,error_flag)
    !  #[
    integer,             intent(in)  :: fileunit     ! input
    TYPE(Obs_AOCS_type), intent(out) :: Obs_AOCS     ! result
    integer,             intent(out) :: error_flag   ! result

    ! local variables
    real(FAdoxy)         :: value_FAdoxy

    error_flag = no_error

    ! read the 12 byte datetime field
    call read_DateTime_from_bin_file(fileunit,&
         Obs_AOCS%obs_centroid_datetime,error_flag)
    IF (error_flag .ne. no_error) return

    ! read X_Position
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_AOCS%X_Position = value_FAdoxy

    ! read Y_Position
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_AOCS%Y_Position = value_FAdoxy

    ! read Z_Position
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_AOCS%Z_Position = value_FAdoxy

    ! read X_Velocity
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_AOCS%X_Velocity = value_FAdoxy

    ! read Y_Velocity
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_AOCS%Y_Velocity = value_FAdoxy

    ! read Z_Velocity
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_AOCS%Z_Velocity = value_FAdoxy

    ! read Roll_Angle
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_AOCS%Roll_Angle = value_FAdoxy

    ! read Pitch_Angle
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_AOCS%Pitch_Angle = value_FAdoxy

    ! read Yaw_Angle
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_AOCS%Yaw_Angle = value_FAdoxy

    ! read the 8 spare bytes
    call read_SpareBytes_from_bin_file(fileunit,8,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Read_Obs_AOCS
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_Meas_AOCS(Meas_AOCS)
    !  #[
    TYPE(Meas_AOCS_type), intent(out) :: Meas_AOCS

    call InitDateTime(Meas_AOCS%meas_centroid_datetime)
    Meas_AOCS%X_Position  = missing_indicator_FAdoxy
    Meas_AOCS%Y_Position  = missing_indicator_FAdoxy
    Meas_AOCS%Z_Position  = missing_indicator_FAdoxy
    Meas_AOCS%X_Velocity  = missing_indicator_FAdoxy
    Meas_AOCS%Y_Velocity  = missing_indicator_FAdoxy
    Meas_AOCS%Z_Velocity  = missing_indicator_FAdoxy
    Meas_AOCS%Roll_Angle  = missing_indicator_FAdoxy
    Meas_AOCS%Pitch_Angle = missing_indicator_FAdoxy
    Meas_AOCS%Yaw_Angle   = missing_indicator_FAdoxy

  end subroutine Init_Meas_AOCS
    !  #]
  subroutine Print_Meas_AOCS(Meas_AOCS, prefix, error_flag)
    !  #[
    TYPE(Meas_AOCS_type), intent(in)  :: Meas_AOCS  ! input
    character(len=*),     intent(in)  :: prefix     ! input
    integer,              intent(out) :: error_flag ! output

    call AsciiWrite_Meas_AOCS(Meas_AOCS, fileunit_stdout, &
                              prefix, error_flag)

  end subroutine Print_Meas_AOCS
    !  #]
  subroutine AsciiWrite_Meas_AOCS(Meas_AOCS, fileunit, &
                                  prefix, error_flag)
    !  #[
    TYPE(Meas_AOCS_type), intent(in)  :: Meas_AOCS  ! input
    integer,              intent(in)  :: fileunit   ! input
    character(len=*),     intent(in)  :: prefix     ! input
    integer,              intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_DateTime_KVT) :: str_datetime
    character(len=maxlen_Fadoxy_full)  :: str_FAdoxy

    error_flag = no_error

    ! print the date and time
    str_datetime = Construct_KVT_DateTime(Meas_AOCS%meas_centroid_datetime)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%meas_centroid_datetime = "//trim(str_datetime)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Meas_AOCS%X_position, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%X_Position            = "//trim(str_FAdoxy)//" [m]"

    call SetFAdoFull_or_Missing(Meas_AOCS%Y_position, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Y_Position            = "//trim(str_FAdoxy)//" [m]"

    call SetFAdoFull_or_Missing(Meas_AOCS%Z_position, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Z_Position            = "//trim(str_FAdoxy)//" [m]"

    call SetFAdoFull_or_Missing(Meas_AOCS%X_velocity, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%X_velocity            = "//trim(str_FAdoxy)//" [m/s]"

    call SetFAdoFull_or_Missing(Meas_AOCS%Y_velocity, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Y_velocity            = "//trim(str_FAdoxy)//" [m/s]"

    call SetFAdoFull_or_Missing(Meas_AOCS%Z_velocity, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Z_velocity            = "//trim(str_FAdoxy)//" [m/s]"

    call SetFAdoFull_or_Missing(Meas_AOCS%Roll_Angle, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Roll_Angle            = "//trim(str_FAdoxy)//" [deg]"

    call SetFAdoFull_or_Missing(Meas_AOCS%Pitch_Angle, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Pitch_Angle           = "//trim(str_FAdoxy)//" [deg]"

    call SetFAdoFull_or_Missing(Meas_AOCS%Yaw_Angle, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Yaw_Angle             = "//trim(str_FAdoxy)//" [deg]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Meas_AOCS: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Meas_AOCS
    !  #]
  function GetByteSize_Meas_AOCS() result(c_bytesize)
    !  #[
    integer(IntAl) :: c_bytesize ! result

    c_bytesize = 1*c_bytelen_DateTime + &
                 9*c_bytelen_FAdoxy   + & ! 10 items in total
                 8 ! spare bytes

    ! typical sizes
    ! memory size = 1*12+9*8   = 84 bytes
    ! file   size = 1*12+9*8+8 = 92 bytes

  end function GetByteSize_Meas_AOCS
    !  #]
  subroutine Write_Meas_AOCS(fileunit,Meas_AOCS,error_flag)
    !  #[
    integer,              intent(in)  :: fileunit     ! input
    TYPE(Meas_AOCS_type), intent(in)  :: Meas_AOCS    ! input
    integer,              intent(out) :: error_flag   ! result

    error_flag = no_error

    ! write the 12 byte datetime field
    call write_DateTime_to_bin_file(fileunit,&
         Meas_AOCS%meas_centroid_datetime,error_flag)
    IF (error_flag .ne. no_error) return

    ! write X_Position
    call write_FAdoxy_to_bin_file(fileunit,Meas_AOCS%X_Position,error_flag)
    IF (error_flag .ne. no_error) return

    ! write Y_Position
    call write_FAdoxy_to_bin_file(fileunit,Meas_AOCS%Y_Position,error_flag)
    IF (error_flag .ne. no_error) return

    ! write Z_Position
    call write_FAdoxy_to_bin_file(fileunit,Meas_AOCS%Z_Position,error_flag)
    IF (error_flag .ne. no_error) return

    ! write X_Velocity
    call write_FAdoxy_to_bin_file(fileunit,Meas_AOCS%X_Velocity,error_flag)
    IF (error_flag .ne. no_error) return

    ! write Y_Velocity
    call write_FAdoxy_to_bin_file(fileunit,Meas_AOCS%Y_Velocity,error_flag)
    IF (error_flag .ne. no_error) return

    ! write Z_Velocity
    call write_FAdoxy_to_bin_file(fileunit,Meas_AOCS%Z_Velocity,error_flag)
    IF (error_flag .ne. no_error) return

    ! write Roll_Angle
    call write_FAdoxy_to_bin_file(fileunit,Meas_AOCS%Roll_Angle,error_flag)
    IF (error_flag .ne. no_error) return

    ! write Pitch_Angle
    call write_FAdoxy_to_bin_file(fileunit,Meas_AOCS%Pitch_Angle,error_flag)
    IF (error_flag .ne. no_error) return

    ! write Yaw_Angle
    call write_FAdoxy_to_bin_file(fileunit,Meas_AOCS%Yaw_Angle,error_flag)
    IF (error_flag .ne. no_error) return

    ! write the 8 spare bytes
    call write_SpareBytes_to_bin_file(fileunit,8,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Meas_AOCS
    !  #]
  subroutine Read_Meas_AOCS(fileunit,Meas_AOCS,error_flag)
    !  #[
    integer,             intent(in)  :: fileunit     ! input
    TYPE(Meas_AOCS_type), intent(out) :: Meas_AOCS     ! result
    integer,             intent(out) :: error_flag   ! result

    ! local variables
    real(FAdoxy)         :: value_FAdoxy

    error_flag = no_error

    ! read the 12 byte datetime field
    call read_DateTime_from_bin_file(fileunit,&
         Meas_AOCS%meas_centroid_datetime,error_flag)
    IF (error_flag .ne. no_error) return

    ! read X_Position
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Meas_AOCS%X_Position = value_FAdoxy

    ! read Y_Position
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Meas_AOCS%Y_Position = value_FAdoxy

    ! read Z_Position
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Meas_AOCS%Z_Position = value_FAdoxy

    ! read X_Velocity
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Meas_AOCS%X_Velocity = value_FAdoxy

    ! read Y_Velocity
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Meas_AOCS%Y_Velocity = value_FAdoxy

    ! read Z_Velocity
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Meas_AOCS%Z_Velocity = value_FAdoxy

    ! read Roll_Angle
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Meas_AOCS%Roll_Angle = value_FAdoxy

    ! read Pitch_Angle
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Meas_AOCS%Pitch_Angle = value_FAdoxy

    ! read Yaw_Angle
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Meas_AOCS%Yaw_Angle = value_FAdoxy

    ! read the 8 spare bytes
    call read_SpareBytes_from_bin_file(fileunit,8,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Read_Meas_AOCS
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_Rangebin_Obs_Geoloc(Rangebin_Obs_Geoloc)
    !  #[
    TYPE(Rangebin_Obs_Geoloc_type), intent(out) :: Rangebin_Obs_Geoloc

    Rangebin_Obs_Geoloc%lon_of_height_bin = missing_indicator_IntAl
    Rangebin_Obs_Geoloc%lat_of_height_bin = missing_indicator_IntAl
    Rangebin_Obs_Geoloc%alt_of_height_bin = missing_indicator_FAdoxy
    Rangebin_Obs_Geoloc%topoc_azim_of_height_bin = missing_indicator_FAdoxy
    Rangebin_Obs_Geoloc%topoc_elev_of_height_bin = missing_indicator_FAdoxy
!    Rangebin_Geoloc%tgt_ht_los_intersec_height_bin = missing_indicator_FAdoxy
    Rangebin_Obs_Geoloc%Target_to_Sun_Visib_Flag = missing_indicator_IntAs
    Rangebin_Obs_Geoloc%satellite_range_of_height_bin = missing_indicator_FAdoxy

  end subroutine Init_Rangebin_Obs_Geoloc
    !  #]
  subroutine Print_Rangebin_Obs_Geoloc(Rangebin_Obs_Geoloc, &
                                       prefix, error_flag)
    !  #[
    TYPE(Rangebin_Obs_Geoloc_type), intent(in)  :: Rangebin_Obs_Geoloc ! input
    character(len=*),               intent(in)  :: prefix              ! input
    integer,                        intent(out) :: error_flag          ! output

    call AsciiWrite_Rangebin_Obs_Geoloc(Rangebin_Obs_Geoloc, fileunit_stdout, &
                                        prefix, error_flag)

  end subroutine Print_Rangebin_Obs_Geoloc
    !  #]
  subroutine AsciiWrite_Rangebin_Obs_Geoloc(Rangebin_Obs_Geoloc, fileunit, &
                                            prefix, error_flag)
    !  #[
    TYPE(Rangebin_Obs_Geoloc_type), intent(in)  :: Rangebin_Obs_Geoloc ! input
    integer,                        intent(in)  :: fileunit            ! input
    character(len=*),               intent(in)  :: prefix              ! input
    integer,                        intent(out) :: error_flag          ! output

    ! local variables
    character(len=maxlen_IntAs)       :: str_IntAs
    character(len=maxlen_IntAl)       :: str_IntAl
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy
    character(len=45) :: txt

    error_flag = no_error

    call SetIntAl_or_Missing(Rangebin_Obs_Geoloc%lon_of_height_bin, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lon_of_height_bin             = "//&
         trim(str_IntAl)//" [10^-6 deg]"

    call SetIntAl_or_Missing(Rangebin_Obs_Geoloc%lat_of_height_bin, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lat_of_height_bin             = "//&
         trim(str_IntAl)//" [ 10^-6 deg]"

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Rangebin_Obs_Geoloc%alt_of_height_bin, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%alt_of_height_bin             = "//&
         trim(str_FAdoxy)//" [m]"
    
    call SetFAdoFull_or_Missing(Rangebin_Obs_Geoloc%topoc_azim_of_height_bin, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%topoc_azim_of_height_bin      = "//&
         trim(str_FAdoxy)//" [deg]"
    
    call SetFAdoFull_or_Missing(Rangebin_Obs_Geoloc%topoc_elev_of_height_bin, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%topoc_elev_of_height_bin      = "//&
         trim(str_FAdoxy)//" [deg]"
    
    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAs_or_Missing(Rangebin_Obs_Geoloc%Target_to_Sun_Visib_Flag, &
                             str_IntAs,error_flag)
    if (error_flag .ne. no_error) return

    select case(Rangebin_Obs_Geoloc%Target_to_Sun_Visib_Flag)
    case(-1)
       txt = " [sun center NOT visible]"
    case(1)
       txt = " [sun center visible]"
    case(missing_indicator_IntAs)
       txt = ""
    case default
       txt = " [unknown code, this should never happen]"
    end select

    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Target_to_Sun_Visib_Flag      = "//&
         trim(str_IntAs)//trim(txt)
    
    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Rangebin_Obs_Geoloc%satellite_range_of_height_bin, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%satellite_range_of_height_bin = "//&
         trim(str_FAdoxy)//" [m]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Rangebin_Obs_Geoloc: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return
    
  end subroutine AsciiWrite_Rangebin_Obs_Geoloc
    !  #]
  function GetByteSize_RangeBinObsGeoloc() result(c_bytesize)
    !  #[
    integer(IntAl) :: c_bytesize ! result

    c_bytesize = 2*c_bytelen_IntAl  + &
                 3*c_bytelen_FAdoxy + &
                 1*c_bytelen_IntAs  + &
                 1*c_bytelen_FAdoxy    ! 7 items in total

    ! typical sizes
    ! memory size = 2*4+3*8+1*2+1*8   = 42 bytes
    ! file   size = 2*4+3*8+1*2+1*8   = 42 bytes
    
  end function GetByteSize_RangeBinObsGeoloc
    !  #]
  subroutine Write_Rangebin_Obs_Geoloc(fileunit,Rangebin_Geoloc,error_flag)
    !  #[
    integer,                        intent(in)  :: fileunit        ! input
    TYPE(Rangebin_Obs_Geoloc_type), intent(in)  :: Rangebin_Geoloc ! input
    integer,                        intent(out) :: error_flag      ! result
    
    error_flag = no_error

    ! write lon_of_height_bin
    call write_IntAl_to_bin_file(fileunit,Rangebin_Geoloc%lon_of_height_bin,&
                                 error_flag)
    IF (error_flag .ne. no_error) return
    
    ! write lat_of_height_bin
    call write_IntAl_to_bin_file(fileunit,Rangebin_Geoloc%lat_of_height_bin,&
                                 error_flag)
    IF (error_flag .ne. no_error) return

    ! write alt_of_height_bin
    call write_FAdoxy_to_bin_file(fileunit,Rangebin_Geoloc%alt_of_height_bin,&
                                  error_flag)
    IF (error_flag .ne. no_error) return

    ! write topoc_azim_of_height_bin
    call write_FAdoxy_to_bin_file(fileunit,&
                                  Rangebin_Geoloc%topoc_azim_of_height_bin,&
                                  error_flag)
    IF (error_flag .ne. no_error) return

    ! write topoc_elev_of_height_bin
    call write_FAdoxy_to_bin_file(fileunit,&
                                  Rangebin_Geoloc%topoc_elev_of_height_bin,&
                                  error_flag)
    IF (error_flag .ne. no_error) return

    ! write Target_to_Sun_Visibility_Flag
    call write_IntAs_to_bin_file(fileunit, &
                                 Rangebin_Geoloc%Target_to_Sun_Visib_Flag, &
                                 error_flag)
    IF (error_flag .ne. no_error) return

    ! write satellite_range_of_height_bin
    call write_FAdoxy_to_bin_file(fileunit,&
                             Rangebin_Geoloc%satellite_range_of_height_bin,&
                                  error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Rangebin_Obs_Geoloc
    !  #]
  subroutine Read_Rangebin_Obs_Geoloc(fileunit,Rangebin_Geoloc,error_flag)
    !  #[
    integer,                        intent(in)  :: fileunit        ! input
    TYPE(Rangebin_Obs_Geoloc_type), intent(out) :: Rangebin_Geoloc ! result
    integer,                        intent(out) :: error_flag      ! result
    
    ! local variables
    integer(IntAl) :: value_IntAl
    integer(IntAs) :: value_IntAs
    real(FAdoxy)    :: value_FAdoxy

    error_flag = no_error

    ! read lon_of_height_bin
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Rangebin_Geoloc%lon_of_height_bin = value_IntAl

    ! read lat_of_height_bin
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Rangebin_Geoloc%lat_of_height_bin = value_IntAl

    ! read alt_of_height_bin
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Rangebin_Geoloc%alt_of_height_bin = value_FAdoxy

    ! read topoc_azim_of_height_bin
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Rangebin_Geoloc%topoc_azim_of_height_bin = value_FAdoxy

    ! read topoc_elev_of_height_bin
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Rangebin_Geoloc%topoc_elev_of_height_bin = value_FAdoxy

    ! read Target_to_Sun_Visibility_Flag
    call read_IntAs_from_bin_file(fileunit, value_IntAs, error_flag)
    IF (error_flag .ne. no_error) return
    Rangebin_Geoloc%Target_to_Sun_Visib_Flag = value_IntAs

    ! read satellite_range_of_height_bin
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Rangebin_Geoloc%satellite_range_of_height_bin = value_FAdoxy

  end subroutine Read_Rangebin_Obs_Geoloc
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_Geoloc_of_DEM_Intersect(Geoloc_of_DEM_Intersect)
    !  #[
    TYPE(Geoloc_of_DEM_Intersect_type), intent(out) :: Geoloc_of_DEM_Intersect

    Geoloc_of_DEM_Intersect%lat_of_DEM_intersection     = missing_indicator_IntAl
    Geoloc_of_DEM_Intersect%lon_of_DEM_intersection     = missing_indicator_IntAl
    Geoloc_of_DEM_Intersect%alt_of_DEM_intersection     = missing_indicator_FAdoxy
    Geoloc_of_DEM_Intersect%arg_of_lat_DEM_intersection = missing_indicator_IntAl

  end subroutine Init_Geoloc_of_DEM_Intersect
    !  #]
  subroutine Print_Geoloc_DEM_Intersect(Geoloc_of_DEM_Intersect, &
                                        prefix, error_flag)
    !  #[
    TYPE(Geoloc_of_DEM_Intersect_type), intent(in)  :: Geoloc_of_DEM_Intersect
    character(len=*),                   intent(in)  :: prefix      ! input 
    integer,                            intent(out) :: error_flag  ! output

    call AsciiWrite_Geoloc_DEM_Intersect(Geoloc_of_DEM_Intersect, &
                                         fileunit_stdout, prefix, error_flag)

  end subroutine Print_Geoloc_DEM_Intersect
    !  #]
  subroutine AsciiWrite_Geoloc_DEM_Intersect(Geoloc_of_DEM_Intersect, &
                                             fileunit, prefix, error_flag)
    !  #[
    TYPE(Geoloc_of_DEM_Intersect_type), intent(in)  :: Geoloc_of_DEM_Intersect
    integer,                            intent(in)  :: fileunit    ! input
    character(len=*),                   intent(in)  :: prefix      ! input 
    integer,                            intent(out) :: error_flag  ! output

    ! local variables
    character(len=maxlen_IntAl)       :: str_IntAl
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy

    error_flag = no_error

    call SetIntAl_or_missing(Geoloc_of_DEM_Intersect%lat_of_DEM_intersection,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lat_of_DEM_intersection     = "//&
         trim(str_IntAl)//" [10^-6 degN]"

    call SetIntAl_or_missing(Geoloc_of_DEM_Intersect%lon_of_DEM_intersection,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lon_of_DEM_intersection     = "//&
         trim(str_IntAl)//" [10^-6 degE]"

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_missing(Geoloc_of_DEM_Intersect%alt_of_DEM_intersection,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%alt_of_DEM_intersection     = "//&
         trim(str_FAdoxy)//" [m]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAl_or_missing(Geoloc_of_DEM_Intersect%arg_of_lat_DEM_intersection,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%arg_of_lat_DEM_intersection = "//trim(str_IntAl)//" [10^-6 degN]"


    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Geoloc_DEM_Intersect: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Geoloc_DEM_Intersect
    !  #]
  function GetByteSize_GeolocDEM_Intersect() result(c_bytesize)
    !  #[
    integer(IntAl) :: c_bytesize ! result

    c_bytesize = 2*c_bytelen_IntAl  + &
                 1*c_bytelen_FAdoxy + &
                 1*c_bytelen_IntAl    ! 4 items in total

    ! typical sizes
    ! memory size = 2*4+1*8+1*4   = 20 bytes
    ! file   size = 2*4+1*8+1*4   = 20 bytes
    
  end function GetByteSize_GeolocDEM_Intersect
    !  #]
  subroutine Write_Geoloc_of_DEM_Intersect(fileunit,Geoloc_of_DEM_Intersect,&
                                           error_flag)
    !  #[
    integer,                            intent(in)  :: fileunit        ! input
    TYPE(Geoloc_of_DEM_Intersect_type), intent(in)  :: Geoloc_of_DEM_Intersect ! input
    integer,                            intent(out) :: error_flag      ! result
    
    error_flag = no_error

    ! write lat of DEM intersection
    call write_IntAl_to_bin_file(fileunit,&
                           Geoloc_of_DEM_Intersect%lat_of_DEM_intersection, &
                           error_flag)
    IF (error_flag .ne. no_error) return

    ! write lon of DEM intersection
    call write_IntAl_to_bin_file(fileunit,&
                            Geoloc_of_DEM_Intersect%lon_of_DEM_intersection,&
                            error_flag)
    IF (error_flag .ne. no_error) return

    ! write alt of DEM intersection
    call write_FAdoxy_to_bin_file(fileunit,&
                             Geoloc_of_DEM_Intersect%alt_of_DEM_intersection,&
                             error_flag)
    IF (error_flag .ne. no_error) return

    ! write arg of lat of DEM intersection
    call write_IntAl_to_bin_file(fileunit,&
                           Geoloc_of_DEM_Intersect%arg_of_lat_DEM_intersection,&
                           error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Geoloc_of_DEM_Intersect
    !  #]
  subroutine Read_Geoloc_of_DEM_Intersect(fileunit,Geoloc_of_DEM_Intersect,&
                                          error_flag)
    !  #[
    integer,                            intent(in)  :: fileunit        ! input
    TYPE(Geoloc_of_DEM_Intersect_type), intent(out) :: Geoloc_of_DEM_Intersect ! result
    integer,                            intent(out) :: error_flag      ! result
    
    ! local variables
    integer(IntAl) :: value_IntAl
    real(FAdoxy)   :: value_FAdoxy

    error_flag = no_error

    ! read lat of DEM intersection
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Geoloc_of_DEM_Intersect%lat_of_DEM_intersection = value_IntAl

    ! read lon of DEM intersection
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Geoloc_of_DEM_Intersect%lon_of_DEM_intersection = value_IntAl

    ! read alt of DEM intersection
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Geoloc_of_DEM_Intersect%alt_of_DEM_intersection = value_FAdoxy

    ! read arg of lat of DEM intersection
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Geoloc_of_DEM_Intersect%arg_of_lat_DEM_intersection = value_IntAl

  end subroutine Read_Geoloc_of_DEM_Intersect
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_Rangebin_Meas_Geoloc(Rangebin_Meas_Geoloc)
    !  #[
    TYPE(Rangebin_Meas_Geoloc_type), intent(out) :: Rangebin_Meas_Geoloc

    Rangebin_Meas_Geoloc%lon_of_height_bin = missing_indicator_IntAl
    Rangebin_Meas_Geoloc%lat_of_height_bin = missing_indicator_IntAl
    Rangebin_Meas_Geoloc%alt_of_height_bin = missing_indicator_FAdoxy

  end subroutine Init_Rangebin_Meas_Geoloc
    !  #]
  subroutine Print_Rangebin_Meas_Geoloc(Rangebin_Meas_Geoloc, &
                                        prefix, error_flag)
    !  #[
    TYPE(Rangebin_Meas_Geoloc_type), intent(in)  :: Rangebin_Meas_Geoloc ! input
    character(len=*),                intent(in)  :: prefix            ! input
    integer,                         intent(out) :: error_flag        ! output

    call AsciiWrite_Rangebin_Meas_Geoloc(Rangebin_Meas_Geoloc, &
                                         fileunit_stdout, prefix, error_flag)

  end subroutine Print_Rangebin_Meas_Geoloc
    !  #]
  subroutine AsciiWrite_Rangebin_Meas_Geoloc(Rangebin_Meas_Geoloc, fileunit, &
                                             prefix, error_flag)
    !  #[
    TYPE(Rangebin_Meas_Geoloc_type), intent(in)  :: Rangebin_Meas_Geoloc ! input
    integer,                         intent(in)  :: fileunit          ! input
    character(len=*),                intent(in)  :: prefix            ! input
    integer,                         intent(out) :: error_flag        ! output

    ! local variables
    character(len=maxlen_IntAl)  :: str_IntAl
    character(len=25)            :: str_FAdoxy

    error_flag = no_error

    call SetIntAl_or_missing(Rangebin_Meas_Geoloc%lon_of_height_bin,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lon_of_height_bin = "//trim(str_IntAl)//" [10^-6 degE]"

    call SetIntAl_or_missing(Rangebin_Meas_Geoloc%lat_of_height_bin,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lat_of_height_bin = "//trim(str_IntAl)//" [10^-6 degN]"

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Rangebin_Meas_Geoloc%alt_of_height_bin,&
                                str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%alt_of_height_bin = "//trim(str_FAdoxy)//" [m]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Rangebin_Meas_Geoloc: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Rangebin_Meas_Geoloc
    !  #]
  function GetByteSize_RangebinMeasGeoloc() result(c_bytesize)
    !  #[
    integer(IntAl) :: c_bytesize ! result

    c_bytesize = 2*c_bytelen_IntAl  + &
                 1*c_bytelen_FAdoxy   ! 3 items in total

    ! typical sizes
    ! memory size = 2*4+1*8   = 16 bytes
    ! file   size = 2*4+1*8   = 16 bytes
    
  end function GetByteSize_RangebinMeasGeoloc
    !  #]
  subroutine Write_Rangebin_Meas_Geoloc(fileunit,Rangebin_Geoloc,error_flag)
    !  #[
    integer,                         intent(in)  :: fileunit        ! input
    TYPE(Rangebin_Meas_Geoloc_type), intent(in)  :: Rangebin_Geoloc ! input
    integer,                         intent(out) :: error_flag      ! result
    
    error_flag = no_error

    ! write lon_of_height_bin
    call write_IntAl_to_bin_file(fileunit,Rangebin_Geoloc%lon_of_height_bin,&
                                 error_flag)
    IF (error_flag .ne. no_error) return

    ! write lat_of_height_bin
    call write_IntAl_to_bin_file(fileunit,Rangebin_Geoloc%lat_of_height_bin,&
                                 error_flag)
    IF (error_flag .ne. no_error) return

    ! write alt_of_height_bin
    call write_FAdoxy_to_bin_file(fileunit,Rangebin_Geoloc%alt_of_height_bin,&
                                  error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Rangebin_Meas_Geoloc
    !  #]
  subroutine Read_Rangebin_Meas_Geoloc(fileunit,Rangebin_Geoloc,error_flag)
    !  #[
    integer,                         intent(in)  :: fileunit        ! input
    TYPE(Rangebin_Meas_Geoloc_type), intent(out) :: Rangebin_Geoloc ! result
    integer,                         intent(out) :: error_flag      ! result
    
    ! local variables
    integer(IntAl) :: value_IntAl
    real(FAdoxy)    :: value_FAdoxy

    error_flag = no_error

    ! read lon_of_height_bin
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Rangebin_Geoloc%lon_of_height_bin = value_IntAl

    ! read lat_of_height_bin
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Rangebin_Geoloc%lat_of_height_bin = value_IntAl

    ! read alt_of_height_bin
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Rangebin_Geoloc%alt_of_height_bin = value_FAdoxy

  end subroutine Read_Rangebin_Meas_Geoloc
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_Obs_Geolocation(Obs_Geoloc, N_range_gates, error_flag)
    !  #[
    TYPE(Obs_Geolocation_type), intent(out) :: Obs_Geoloc
    integer,                    intent(in)  :: N_range_gates
    integer,                    intent(out) :: error_flag

    ! local variables
    integer :: AllocStatus, r

    error_flag = no_error

    IF (N_range_gates .eq. 0) THEN
       ! initialise it to be empty
       nullify(Obs_Geoloc%Mie_Rangebin_Geoloc)
       nullify(Obs_Geoloc%Rayleigh_Rangebin_Geoloc)
    ELSE
       allocate(Obs_Geoloc%Mie_Rangebin_Geoloc(N_range_gates),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "Init_Obs_Geolocation")
          error_flag = error_allocate
          return
       END IF
       DO r=1,N_range_gates
          call Init_Rangebin_Obs_Geoloc(Obs_Geoloc%Mie_Rangebin_Geoloc(r))
       END DO

       allocate(Obs_Geoloc%Rayleigh_Rangebin_Geoloc(N_range_gates),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "Init_Obs_Geolocation")
          error_flag = error_allocate
          return
       END IF
       DO r=1,N_range_gates
          call Init_Rangebin_Obs_Geoloc(Obs_Geoloc%Rayleigh_Rangebin_Geoloc(r))
       END DO
    END IF

    ! only used for file versions 1.10 and before
    Obs_Geoloc%lat_of_DEM_intersection        = missing_indicator_IntAl
    Obs_Geoloc%lon_of_DEM_intersection        = missing_indicator_IntAl
    Obs_Geoloc%alt_of_DEM_intersection        = missing_indicator_FAdoxy

    ! only used for file versions 1.11 and later
    call Init_Geoloc_of_DEM_Intersect(Obs_Geoloc%Geoloc_of_DEM_Intersection)

    Obs_Geoloc%Line_of_Sight_Velocity = missing_indicator_FAdoxy
    Obs_Geoloc%Geoid_Separation       = missing_indicator_FAdoxy

  end subroutine Init_Obs_Geolocation
    !  #]
  subroutine Delete_Obs_Geolocation(Obs_Geoloc)
    !  #[
    TYPE(Obs_Geolocation_type), intent(inout) :: Obs_Geoloc

    IF (associated(Obs_Geoloc%Mie_Rangebin_Geoloc)) THEN
       deallocate(Obs_Geoloc%Mie_Rangebin_Geoloc)
       nullify(Obs_Geoloc%Mie_Rangebin_Geoloc)
    END IF

    IF (associated(Obs_Geoloc%Rayleigh_Rangebin_Geoloc)) THEN
       deallocate(Obs_Geoloc%Rayleigh_Rangebin_Geoloc)
       nullify(Obs_Geoloc%Rayleigh_Rangebin_Geoloc)
    END IF

  end subroutine Delete_Obs_Geolocation
    !  #]
  subroutine Print_Obs_Geolocation(Obs_Geoloc, &
                                   prefix, PrintAll, error_flag, &
                                   workaround_pre_1_11)
    !  #[
    TYPE(Obs_Geolocation_type), intent(in)  :: Obs_Geoloc  ! input
    character(len=*),           intent(in)  :: prefix      ! input
    logical,                    intent(in)  :: PrintAll    ! input
    integer,                    intent(out) :: error_flag  ! output
    ! temporary workaround (to be phased out)
    logical,                    intent(in) :: workaround_pre_1_11

    call AsciiWrite_Obs_Geolocation(Obs_Geoloc, fileunit_stdout, &
                                    prefix, PrintAll, error_flag, &
                                    workaround_pre_1_11)

  end subroutine Print_Obs_Geolocation
    !  #]
  subroutine AsciiWrite_Obs_Geolocation(Obs_Geoloc, fileunit, &
                                        prefix, PrintAll, error_flag, &
                                        workaround_pre_1_11)
    !  #[
    TYPE(Obs_Geolocation_type), intent(in)  :: Obs_Geoloc  ! input
    integer,                    intent(in)  :: fileunit    ! input
    character(len=*),           intent(in)  :: prefix      ! input
    logical,                    intent(in)  :: PrintAll    ! input
    integer,                    intent(out) :: error_flag  ! output
    ! temporary workaround (to be phased out)
    logical,                    intent(in) :: workaround_pre_1_11

    ! local variables
    integer                      :: s, r, step
    character(len=maxlen_IntAl)  :: str_IntAl
    character(len=25)            :: str_FAdoxy
    character(len=2)             :: str_cntr

    error_flag = no_error

    IF (associated(Obs_Geoloc%Mie_Rangebin_Geoloc)) THEN
       s = size(Obs_Geoloc%Mie_Rangebin_Geoloc)

       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF
       
       DO r=1,s,step
          write(str_cntr,"(i2.2)",err=998) r
          call AsciiWrite_Rangebin_Obs_Geoloc(&
                    Obs_Geoloc%Mie_Rangebin_Geoloc(r), fileunit, &
                    trim(prefix)//"%Mie_Rangebin_Geoloc("//&
                    trim(str_cntr)//")", error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_Rangebin_Geoloc(:) [not associated]"
    END IF

    IF (associated(Obs_Geoloc%Rayleigh_Rangebin_Geoloc)) THEN
       s = size(Obs_Geoloc%Rayleigh_Rangebin_Geoloc)
       
       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF

       DO r=1,s,step
          write(str_cntr,"(i2.2)",err=998) r
          call AsciiWrite_Rangebin_Obs_Geoloc(&
                    Obs_Geoloc%Rayleigh_Rangebin_Geoloc(r), fileunit, &
                    trim(prefix)//"%Rayleigh_Rangebin_Geoloc("//&
                    trim(str_cntr)//")", error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayleigh_Rangebin_Geoloc(:) [not associated]"
    END IF

    if (workaround_pre_1_11) then
       ! only used for file versions 1.10 and before

       call SetIntAl_or_missing(Obs_Geoloc%lat_of_DEM_intersection,&
                                str_IntAl,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%lat_of_DEM_intersection = "//&
            trim(str_IntAl)//" [10^-6 degN]"

       call SetIntAl_or_missing(Obs_Geoloc%lon_of_DEM_intersection,&
                                str_IntAl,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%lon_of_DEM_intersection = "//&
            trim(str_IntAl)//" [10^-6 degE]"

       write(fileunit,"(a)",err=999) "REALACC(12)"
       
       call SetFAdoFull_or_Missing(Obs_Geoloc%alt_of_DEM_intersection,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%alt_of_DEM_intersection = "//&
            trim(str_FAdoxy)//" [m]"

       write(fileunit,"(a)",err=999) "ENDREALACC"
    else
       ! only used for file versions 1.11 and later
       call AsciiWrite_Geoloc_DEM_Intersect(&
                    Obs_Geoloc%Geoloc_of_DEM_Intersection, fileunit, &
                    trim(prefix)//"%Geoloc_of_DEM_Intersection", error_flag)
       if (error_flag .ne. no_error) return
    end if

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Obs_Geoloc%Line_of_Sight_Velocity,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Line_of_Sight_Velocity = "//&
         trim(str_FAdoxy)//" [m/s]"

    call SetFAdoFull_or_Missing(Obs_Geoloc%Geoid_Separation,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Geoid_Separation = "//&
         trim(str_FAdoxy)//" [m]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

998 call logmsg(log_error,"conversion error in AsciiWrite_Obs_Geolocation: "//&
         "could not convert the counter r to a string ..")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Obs_Geolocation: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Obs_Geolocation
    !  #]
  function GetByteSize_Obs_Geolocation(Obs_Geoloc,&
                                       workaround_pre_1_11) result(c_bytesize)
    !  #[
    TYPE(Obs_Geolocation_type), intent(in) :: Obs_Geoloc  ! input
    ! temporary workaround (to be phased out)
    logical,                    intent(in) :: workaround_pre_1_11
    integer(IntAl)                         :: c_bytesize ! result

    c_bytesize = 0_IntAl

    if (associated(Obs_Geoloc%Mie_Rangebin_Geoloc)) then
       c_bytesize = c_bytesize + &
            int(size(Obs_Geoloc%Mie_Rangebin_Geoloc)*&
                GetByteSize_RangeBinObsGeoloc(),IntAl)
    end if

    if (associated(Obs_Geoloc%Rayleigh_Rangebin_Geoloc)) then
       c_bytesize = c_bytesize + &
            int(size(Obs_Geoloc%Rayleigh_Rangebin_Geoloc)*&
                GetByteSize_RangeBinObsGeoloc(),IntAl)
    end if
    
    if (workaround_pre_1_11) then
       ! only used for file versions 1.10 and before
       c_bytesize = c_bytesize + &
                    2_IntAl*c_bytelen_IntAl + &
                    1_IntAl*c_bytelen_FAdoxy
    else
       ! only used for file versions 1.11 and later
       c_bytesize = c_bytesize + &
                    GetByteSize_GeolocDEM_Intersect()
    end if

    c_bytesize = c_bytesize         + &
                 2_IntAl*c_bytelen_FAdoxy + &
                 8_IntAl ! spare bytes

    ! typical sizes (for file versions 1.10 and before)
    ! memory size = 25*42 + 25*42 + (2*4 + 1*8) + 2*8     = 2132 bytes
    ! file   size = 25*42 + 25*42 + (2*4 + 1*8) + 2*8 + 8 = 2140 bytes

    ! typical sizes (for file versions 1.11 and later)
    ! memory size = 25*42 + 25*42 + (20) + 2*8     = 2136 bytes
    ! file   size = 25*42 + 25*42 + (20) + 2*8 + 8 = 2144 bytes
    
  end function GetByteSize_Obs_Geolocation
    !  #]
  subroutine Write_Obs_Geolocation(fileunit, Obs_Geoloc, error_flag, &
                                   workaround_pre_1_11)
    !  #[
    integer,                    intent(in)  :: fileunit            ! input
    TYPE(Obs_Geolocation_type), intent(in)  :: Obs_Geoloc          ! result
    integer,                    intent(out) :: error_flag          ! result
    ! temporary workaround (to be phased out)
    logical,                    intent(in)  :: workaround_pre_1_11 ! input

    ! local variables
    integer        :: r

    error_flag = no_error

    IF (.not. associated(Obs_Geoloc%Mie_Rangebin_Geoloc)) THEN
       call logmsg(log_error,"ERROR in Write_Obs_Geolocation(): "//&
            "the datastructure Obs_Geoloc%Mie_Rangebin_Geoloc(:) seems to "//&
            "be not associated ....")
       error_flag = error_programming
       return
    END IF

    ! write the Rangebin_geoloc structure for the 24+1 Mie rangegates
    DO r=1, size(Obs_Geoloc%Mie_Rangebin_Geoloc) ! 24+1
       call Write_Rangebin_Obs_Geoloc(fileunit,&
                                      Obs_Geoloc%Mie_Rangebin_Geoloc(r),&
                                      error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! write the Rangebin_geoloc structure for the 24+1 Rayleigh rangegates
    DO r=1,size(Obs_Geoloc%Rayleigh_Rangebin_Geoloc) ! 24+1
       call Write_Rangebin_Obs_Geoloc(fileunit,&
                                      Obs_Geoloc%Rayleigh_Rangebin_Geoloc(r),&
                                      error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    if (workaround_pre_1_11) then
       ! write lat_of_DEM_intersection
       call write_IntAl_to_bin_file(fileunit,&
                           Obs_Geoloc%lat_of_DEM_intersection,error_flag)
       IF (error_flag .ne. no_error) return
       
       ! write lon_of_DEM_intersection
       call write_IntAl_to_bin_file(fileunit,&
                           Obs_Geoloc%lon_of_DEM_intersection,error_flag)
       IF (error_flag .ne. no_error) return
       
       ! write alt_of_DEM_intersection
       call write_FAdoxy_to_bin_file(fileunit,&
                            Obs_Geoloc%alt_of_DEM_intersection,error_flag)
       IF (error_flag .ne. no_error) return
    else
       call Write_Geoloc_of_DEM_Intersect(fileunit,&
                Obs_Geoloc%Geoloc_of_DEM_Intersection,error_flag)
       IF (error_flag .ne. no_error) return
    end if

    ! write Line_of_Sight_Velocity
    call write_FAdoxy_to_bin_file(fileunit,&
                         Obs_Geoloc%Line_of_Sight_Velocity,error_flag)
    IF (error_flag .ne. no_error) return

    ! write Geoid_Separation
    call write_FAdoxy_to_bin_file(fileunit,&
                         Obs_Geoloc%Geoid_Separation,error_flag)
    IF (error_flag .ne. no_error) return

    ! write the 8 spare bytes
    call write_SpareBytes_to_bin_file(fileunit,8,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Obs_Geolocation
    !  #]
  subroutine Read_Obs_Geolocation(fileunit, Obs_Geoloc, N_range_gates, &
                                  error_flag, workaround_pre_1_11)
    !  #[
    integer,                    intent(in)    :: fileunit            ! input
    TYPE(Obs_Geolocation_type), intent(inout) :: Obs_Geoloc          ! result
    integer,                    intent(in)    :: N_range_gates       ! input
    !                           (used for checking validity of the dataset !)
    integer,                    intent(out)   :: error_flag          ! result
    ! temporary workaround (to be phased out)
    logical,                    intent(in)    :: workaround_pre_1_11 ! input

    ! local variables
    integer           :: r
    integer(IntAl)    :: value_IntAl
    real(FAdoxy)      :: value_FAdoxy
    character(len=25) :: txt1, txt2

    error_flag = no_error

    IF (.not. associated(Obs_Geoloc%Mie_Rangebin_Geoloc)) THEN
       call logmsg(log_error,"ERROR in Read_Obs_Geolocation(): "//&
            "the datastructure Obs_Geoloc%Mie_Rangebin_Geoloc(:) seems to "//&
            "be not associated ....")
       error_flag = error_programming
       return
    END IF

    ! check if the struct was initialised with the correct nr of rangegates
    IF (N_range_gates .ne. size(Obs_Geoloc%Mie_Rangebin_Geoloc)) THEN
       write(txt1,*,err=998) size(Obs_Geoloc%Mie_Rangebin_Geoloc)
       write(txt2,*,err=999) N_range_gates
       call logmsg(log_error,"ERROR in Read_Obs_Geolocation(): "//&
            "the datastructure Obs_Geoloc%Mie_Rangebin_Geoloc(:) "//&
            "has room for"//trim(adjustl(txt1))//&
            " rangegates, but the nr of rangegates in the current "//&
            "datafile seems to be "//trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF

    ! read the Rangebin_geoloc structure for the 24+1 Mie rangegates
    DO r=1,N_range_gates ! 24+1
       call Read_Rangebin_Obs_Geoloc(fileunit,Obs_Geoloc%Mie_Rangebin_Geoloc(r),&
                                 error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! read the Rangebin_geoloc structure for the 24+1 Rayleigh rangegates
    DO r=1,N_range_gates ! 24+1
       call Read_Rangebin_Obs_Geoloc(fileunit,Obs_Geoloc%Rayleigh_Rangebin_Geoloc(r),&
                                 error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    if (workaround_pre_1_11) then
       ! read lat_of_DEM_intersection
       call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
       IF (error_flag .ne. no_error) return
       Obs_Geoloc%lat_of_DEM_intersection = value_IntAl
       
       ! read lon_of_DEM_intersection
       call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
       IF (error_flag .ne. no_error) return
       Obs_Geoloc%lon_of_DEM_intersection = value_IntAl
       
       ! read alt_of_DEM_intersection
       call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
       IF (error_flag .ne. no_error) return
       Obs_Geoloc%alt_of_DEM_intersection = value_FAdoxy
    else
       call Read_Geoloc_of_DEM_Intersect(fileunit,&
                Obs_Geoloc%Geoloc_of_DEM_Intersection,error_flag)
       IF (error_flag .ne. no_error) return
    end if

    ! read Line_of_Sight_Velocity
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_Geoloc%Line_of_Sight_Velocity = value_FAdoxy

    ! read Geoid_Separation
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_Geoloc%Geoid_Separation = value_FAdoxy

    ! read the 8 spare bytes
    call read_SpareBytes_from_bin_file(fileunit,8,error_flag)
    IF (error_flag .ne. no_error) return

    return

998 call logmsg(log_error,"ERROR in Read_Obs_Geolocation: "//&
         "could not convert size(Obs_Geoloc%Mie_Rangebin_Geoloc) to string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in Read_Obs_Geolocation: "//&
         "could not convert N_range_gates to string")
    error_flag = error_programming
    return

  end subroutine Read_Obs_Geolocation
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_Meas_Geolocation(Meas_Geoloc, N_range_gates, error_flag)
    !  #[
    TYPE(Meas_Geolocation_type), intent(out) :: Meas_Geoloc
    integer,                     intent(in)  :: N_range_gates
    integer,                     intent(out) :: error_flag

    ! local variables
    integer :: AllocStatus, r

    error_flag = no_error

    IF (N_range_gates .eq. 0) THEN
       ! initialise it to be empty
       nullify(Meas_Geoloc%Mie_Rangebin_Geoloc)
       nullify(Meas_Geoloc%Rayleigh_Rangebin_Geoloc)
    ELSE
       allocate(Meas_Geoloc%Mie_Rangebin_Geoloc(N_range_gates),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "Init_Meas_Geolocation")
          error_flag = error_allocate
          return
       END IF
       DO r=1,N_range_gates
          call Init_Rangebin_Meas_Geoloc(Meas_Geoloc%Mie_Rangebin_Geoloc(r))
       END DO

       allocate(Meas_Geoloc%Rayleigh_Rangebin_Geoloc(N_range_gates),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "Init_Meas_Geolocation")
          error_flag = error_allocate
          return
       END IF
       DO r=1,N_range_gates
          call Init_Rangebin_Meas_Geoloc(Meas_Geoloc%Rayleigh_Rangebin_Geoloc(r))
       END DO
    END IF

    ! only used for file versions 1.10 and before
    Meas_Geoloc%lat_of_DEM_intersection        = missing_indicator_IntAl
    Meas_Geoloc%lon_of_DEM_intersection        = missing_indicator_IntAl
    Meas_Geoloc%alt_of_DEM_intersection        = missing_indicator_FAdoxy

    ! only used for file versions 1.11 and later
    call Init_Geoloc_of_DEM_Intersect(Meas_Geoloc%Geoloc_of_DEM_Intersection)

    Meas_Geoloc%AOCS_LOS_Velocity              = missing_indicator_FAdoxy

  end subroutine Init_Meas_Geolocation
    !  #]
  subroutine Delete_Meas_Geolocation(Meas_Geoloc)
    !  #[
    TYPE(Meas_Geolocation_type), intent(inout) :: Meas_Geoloc

    IF (associated(Meas_Geoloc%Mie_Rangebin_Geoloc)) THEN
       deallocate(Meas_Geoloc%Mie_Rangebin_Geoloc)
       nullify(Meas_Geoloc%Mie_Rangebin_Geoloc)
    END IF

    IF (associated(Meas_Geoloc%Rayleigh_Rangebin_Geoloc)) THEN
       deallocate(Meas_Geoloc%Rayleigh_Rangebin_Geoloc)
       nullify(Meas_Geoloc%Rayleigh_Rangebin_Geoloc)
    END IF

  end subroutine Delete_Meas_Geolocation
    !  #]
  subroutine Print_Meas_Geolocation(Meas_Geoloc, &
                                    prefix, PrintAll, error_flag, &
                                    workaround_pre_1_11)
    !  #[
    TYPE(Meas_Geolocation_type), intent(in)  :: Meas_Geoloc ! input
    character(len=*),            intent(in)  :: prefix      ! input
    logical,                     intent(in)  :: PrintAll    ! input
    integer,                     intent(out) :: error_flag  ! output
    ! temporary workaround (to be phased out)
    logical,                     intent(in)  :: workaround_pre_1_11

    call AsciiWrite_Meas_Geolocation(Meas_Geoloc, fileunit_stdout, &
                                     prefix, PrintAll, error_flag, &
                                     workaround_pre_1_11)
    
  end subroutine Print_Meas_Geolocation
    !  #]
  subroutine AsciiWrite_Meas_Geolocation(Meas_Geoloc, fileunit, &
                                         prefix, PrintAll, error_flag, &
                                         workaround_pre_1_11)
    !  #[
    TYPE(Meas_Geolocation_type), intent(in)  :: Meas_Geoloc ! input
    integer,                     intent(in)  :: fileunit    ! input
    character(len=*),            intent(in)  :: prefix      ! input
    logical,                     intent(in)  :: PrintAll    ! input
    integer,                     intent(out) :: error_flag  ! output
    ! temporary workaround (to be phased out)
    logical,                     intent(in)  :: workaround_pre_1_11

    ! local variables
    integer                           :: s, r, step
    character(len=maxlen_IntAl)       :: str_IntAl
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy
    character(len=2)                  :: str_cntr

    IF (associated(Meas_Geoloc%Mie_Rangebin_Geoloc)) THEN
       s = size(Meas_Geoloc%Mie_Rangebin_Geoloc)

       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF
       
       DO r=1,s,step
          write(str_cntr,"(i2.2)",err=998) r
          call AsciiWrite_Rangebin_Meas_Geoloc(&
                    Meas_Geoloc%Mie_Rangebin_Geoloc(r), fileunit, &
                    trim(prefix)//"%Mie_Rangebin_Geoloc("//&
                    trim(str_cntr)//")", error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_Rangebin_Geoloc(:) [not associated]"
    END IF

    IF (associated(Meas_Geoloc%Rayleigh_Rangebin_Geoloc)) THEN
       s = size(Meas_Geoloc%Rayleigh_Rangebin_Geoloc)

       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF

       DO r=1,s,step
          write(str_cntr,"(i2.2)",err=998) r
          call AsciiWrite_Rangebin_Meas_Geoloc(&
                    Meas_Geoloc%Rayleigh_Rangebin_Geoloc(r), fileunit, &
                    trim(prefix)//"%Rayleigh_Rangebin_Geoloc("//&
                    trim(str_cntr)//")", error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayleigh_Rangebin_Geoloc(:) [not associated]"
    END IF

    if (workaround_pre_1_11) then
       ! only used for file versions 1.10 and before

       call SetIntAl_or_missing(Meas_Geoloc%lat_of_DEM_intersection,&
                                str_IntAl,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%lat_of_DEM_intersection = "//&
            trim(str_IntAl)//" [10^-6 degN]"

       call SetIntAl_or_missing(Meas_Geoloc%lon_of_DEM_intersection,&
                                str_IntAl,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%lon_of_DEM_intersection = "//&
            trim(str_IntAl)//" [10^-6 degE]"

       write(fileunit,"(a)",err=999) "REALACC(12)"
       
       call SetFAdoFull_or_Missing(Meas_Geoloc%alt_of_DEM_intersection,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%alt_of_DEM_intersection = "//&
            trim(str_FAdoxy)//" [m]"

       write(fileunit,"(a)",err=999) "ENDREALACC"
    else
       ! only used for file versions 1.11 and later
       call AsciiWrite_Geoloc_DEM_Intersect(&
                    Meas_Geoloc%Geoloc_of_DEM_Intersection, fileunit, &
                    trim(prefix)//"%Geoloc_of_DEM_Intersection", error_flag)
       if (error_flag .ne. no_error) return
    end if

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Meas_Geoloc%AOCS_LOS_Velocity,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%AOCS_LOS_Velocity = "//&
         trim(str_FAdoxy)//" [m/s]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

998 call logmsg(log_error,"conversion error in AsciiWrite_Meas_Geolocation: "//&
         "could not convert the counter r to a string ..")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Meas_Geolocation: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Meas_Geolocation
    !  #]
  function GetByteSize_Meas_Geolocation(Meas_Geoloc,&
                                        workaround_pre_1_11) result(c_bytesize)
    !  #[
    TYPE(Meas_Geolocation_type), intent(in) :: Meas_Geoloc  ! input
    ! temporary workaround (to be phased out)
    logical,                    intent(in) :: workaround_pre_1_11
    integer(IntAl)                         :: c_bytesize ! result

    c_bytesize = 0_IntAl

    if (associated(Meas_Geoloc%Mie_Rangebin_Geoloc)) then
       c_bytesize = c_bytesize + &
            int(size(Meas_Geoloc%Mie_Rangebin_Geoloc)*&
                GetByteSize_RangeBinMeasGeoloc(),IntAl)
    end if

    if (associated(Meas_Geoloc%Rayleigh_Rangebin_Geoloc)) then
       c_bytesize = c_bytesize + &
            int(size(Meas_Geoloc%Rayleigh_Rangebin_Geoloc)*&
                GetByteSize_RangeBinMeasGeoloc(),IntAl)
    end if
    
    if (workaround_pre_1_11) then
       ! only used for file versions 1.10 and before
       c_bytesize = c_bytesize + &
                    2_IntAl*c_bytelen_IntAl + &
                    1_IntAl*c_bytelen_FAdoxy
    else
       ! only used for file versions 1.11 and later
       c_bytesize = c_bytesize + &
                    GetByteSize_GeolocDEM_Intersect()
    end if

    c_bytesize = c_bytesize + &
                 1_IntAl*c_bytelen_FAdoxy + &
                 8_IntAl ! spare bytes

    ! typical sizes (for file versions 1.10 and before)
    ! memory size = 25*16 + 25*16 + (2*4 + 1*8) + 1*8     = 824 bytes
    ! file   size = 25*16 + 25*16 + (2*4 + 1*8) + 1*8 + 8 = 832 bytes

    ! typical sizes (for file versions 1.11 and later)
    ! memory size = 25*16 + 25*16 + (20) + 1*8     = 828 bytes
    ! file   size = 25*16 + 25*16 + (20) + 1*8 + 8 = 836 bytes
    
  end function GetByteSize_Meas_Geolocation
    !  #]
  subroutine Write_Meas_Geolocation(fileunit, Meas_Geoloc, error_flag, &
                                    workaround_pre_1_11)
    !  #[
    integer,                     intent(in)    :: fileunit       ! input
    TYPE(Meas_Geolocation_type), intent(inout) :: Meas_Geoloc    ! result
    integer,                     intent(out)   :: error_flag          ! result
    ! temporary workaround (to be phased out)
    logical,                     intent(in)    :: workaround_pre_1_11 ! input
    
    ! local variables
    integer        :: r

    error_flag = no_error

    IF (.not. associated(Meas_Geoloc%Mie_Rangebin_Geoloc)) THEN
       call logmsg(log_error,"ERROR in Write_Meas_Geolocation(): "//&
            "the datastructure Meas_Geoloc%Mie_Rangebin_Geoloc(:) seems "//&
            "to be not associated ....")
       error_flag = error_programming
       return
    END IF

    ! write the Rangebin_geoloc structure for the 24+1 Mie rangegates
    DO r=1,size(Meas_Geoloc%Mie_Rangebin_Geoloc) ! 24+1
       call Write_Rangebin_Meas_Geoloc(fileunit, &
                                 Meas_Geoloc%Mie_Rangebin_Geoloc(r),&
                                 error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! write the Rangebin_geoloc structure for the 24+1 Rayleigh rangegates
    DO r=1,size(Meas_Geoloc%Rayleigh_Rangebin_Geoloc) ! 24+1
       call Write_Rangebin_Meas_Geoloc(fileunit, &
                                 Meas_Geoloc%Rayleigh_Rangebin_Geoloc(r),&
                                 error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    if (workaround_pre_1_11) then
       ! write lat_of_DEM_intersection
       call write_IntAl_to_bin_file(fileunit,&
                           Meas_Geoloc%lat_of_DEM_intersection,error_flag)
       IF (error_flag .ne. no_error) return
       
       ! write lon_of_DEM_intersection
       call write_IntAl_to_bin_file(fileunit,&
                           Meas_Geoloc%lon_of_DEM_intersection,error_flag)
       IF (error_flag .ne. no_error) return
       
       ! write alt_of_DEM_intersection
       call write_FAdoxy_to_bin_file(fileunit,&
                           Meas_Geoloc%alt_of_DEM_intersection,error_flag)
       IF (error_flag .ne. no_error) return
    else
       call Write_Geoloc_of_DEM_Intersect(fileunit,&
                      Meas_Geoloc%Geoloc_of_DEM_Intersection,error_flag)
       IF (error_flag .ne. no_error) return
    end if

    ! write AOCS_LOS_Velocity
    call write_FAdoxy_to_bin_file(fileunit,&
                         Meas_Geoloc%AOCS_LOS_Velocity,error_flag)
    IF (error_flag .ne. no_error) return

    ! write the 8 spare bytes
    call write_SpareBytes_to_bin_file(fileunit,8,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Meas_Geolocation
    !  #]
  subroutine Read_Meas_Geolocation(fileunit, Meas_Geoloc, N_range_gates, &
                                   error_flag, workaround_pre_1_11)
    !  #[
    integer,                     intent(in)    :: fileunit       ! input
    TYPE(Meas_Geolocation_type), intent(inout) :: Meas_Geoloc    ! result
    integer,                     intent(in)    :: N_range_gates  ! input
    !                            (used for checking validity of the dataset !)
    integer,                     intent(out)   :: error_flag          ! result
    ! temporary workaround (to be phased out)
    logical,                     intent(in)    :: workaround_pre_1_11 ! input
    
    ! local variables
    integer           :: r
    integer(IntAl)    :: value_IntAl
    real(FAdoxy)      :: value_FAdoxy
    character(len=25) :: txt1, txt2

    error_flag = no_error

    IF (.not. associated(Meas_Geoloc%Mie_Rangebin_Geoloc)) THEN
       call logmsg(log_error,"ERROR in Read_Meas_Geolocation(): "//&
            "the datastructure Meas_Geoloc%Mie_Rangebin_Geoloc(:) seems to "//&
            "be not associated ....")
       error_flag = error_programming
       return
    END IF

    ! check if the struct was initialised with the correct nr of rangegates
    IF (N_range_gates .ne. size(Meas_Geoloc%Mie_Rangebin_Geoloc)) THEN
       write(txt1,*,err=998) size(Meas_Geoloc%Mie_Rangebin_Geoloc)
       write(txt2,*,err=999) N_range_gates

       call logmsg(log_error,"ERROR in Read_Meas_Geolocation(): "//&
            "the datastructure Meas_Geoloc%Mie_Rangebin_Geoloc(:) "//&
            "has room for "//trim(adjustl(txt1))//&
            " rangegates, but the nr of rangegates in the current "//&
            "datafile seems to be "//trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF

    ! read the Rangebin_geoloc structure for the 24+1 Mie rangegates
    DO r=1,N_range_gates ! 24+1
       call Read_Rangebin_Meas_Geoloc(fileunit, &
                                 Meas_Geoloc%Mie_Rangebin_Geoloc(r),&
                                 error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! read the Rangebin_geoloc structure for the 24+1 Rayleigh rangegates
    DO r=1,N_range_gates ! 24+1
       call Read_Rangebin_Meas_Geoloc(fileunit, &
                                 Meas_Geoloc%Rayleigh_Rangebin_Geoloc(r),&
                                 error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    if (workaround_pre_1_11) then
       ! read lat_of_DEM_intersection
       call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
       IF (error_flag .ne. no_error) return
       Meas_Geoloc%lat_of_DEM_intersection = value_IntAl
       
       ! read lon_of_DEM_intersection
       call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
       IF (error_flag .ne. no_error) return
       Meas_Geoloc%lon_of_DEM_intersection = value_IntAl
       
       ! read alt_of_DEM_intersection
       call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
       IF (error_flag .ne. no_error) return
       Meas_Geoloc%alt_of_DEM_intersection = value_FAdoxy
    else
       call Read_Geoloc_of_DEM_Intersect(fileunit,&
                      Meas_Geoloc%Geoloc_of_DEM_Intersection,error_flag)
       IF (error_flag .ne. no_error) return
    end if

    ! read AOCS_LOS_Velocity
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Meas_Geoloc%AOCS_LOS_Velocity = value_FAdoxy

    ! read the 8 spare bytes
    call read_SpareBytes_from_bin_file(fileunit,8,error_flag)
    IF (error_flag .ne. no_error) return

    return

998 call logmsg(log_error,"ERROR in Read_Meas_Geolocation: "//&
         "could not convert size(Meas_Geoloc%Mie_Rangebin_Geoloc) to string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in Read_Meas_Geolocation: "//&
         "could not convert N_range_gates to string")
    error_flag = error_programming
    return

  end subroutine Read_Meas_Geolocation
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_L1B_Geoloc_ADS(Geoloc_ADS, N_meas, N_range_gates, error_flag)
    !  #[
    TYPE(L1B_Geoloc_ADS_type), pointer     :: Geoloc_ADS
    integer,                   intent(in)  :: N_meas        ! input
    integer,                   intent(in)  :: N_range_gates ! input
    integer,                   intent(out) :: error_flag    ! output

    ! local variable
    integer :: m, AllocStatus

    error_flag = no_error

    IF (.not. associated(Geoloc_ADS)) THEN
       call logmsg(log_error,"ERROR in Init_L1B_Geoloc_ADS: "//&
            "pointer Geoloc_ADS seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    call InitDateTime(Geoloc_ADS%start_of_obs_datetime)

    Geoloc_ADS%Raw_Instrument_Function = missing_indicator_IntAus

    call Init_Obs_AOCS(Geoloc_ADS%Obs_AOCS)

    IF (N_meas .eq. 0) THEN
       ! initialise it to be empty
       nullify(Geoloc_ADS%Meas_AOCS)
    ELSE
       allocate(Geoloc_ADS%Meas_AOCS(N_meas),STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "Init_L1B_Geoloc_ADS")
          error_flag = error_allocate
          return
       END IF
    
       DO m=1,N_meas
          call Init_Meas_AOCS(Geoloc_ADS%Meas_AOCS(m))
       END DO
    END IF

    call Init_Obs_Geolocation(Geoloc_ADS%Obs_Geoloc, N_range_gates, error_flag)
    IF (error_flag .ne. no_error) return

    IF (N_meas .eq. 0) THEN
       ! initialise it to be empty
       nullify(Geoloc_ADS%Meas_Geoloc)
    ELSE
       allocate(Geoloc_ADS%Meas_Geoloc(N_meas),STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "Init_L1B_Geoloc_ADS")
          error_flag = error_allocate
          return
       END IF
       
       DO m=1,N_meas
          call Init_Meas_Geolocation(Geoloc_ADS%Meas_Geoloc(m), N_range_gates, &
                                error_flag)
          IF (error_flag .ne. no_error) return
       END DO
    END IF

  end subroutine Init_L1B_Geoloc_ADS
    !  #]
  subroutine Delete_L1B_Geoloc_ADS(Geoloc_ADS)
    !  #[
    TYPE(L1B_Geoloc_ADS_type), pointer :: Geoloc_ADS

    ! local variable
    integer :: m

    IF (.not. associated(Geoloc_ADS)) return

    IF (associated(Geoloc_ADS%Meas_AOCS)) THEN
       deallocate(Geoloc_ADS%Meas_AOCS)
       nullify(Geoloc_ADS%Meas_AOCS)
    END IF

    call Delete_Obs_Geolocation(Geoloc_ADS%Obs_Geoloc)

    IF (associated(Geoloc_ADS%Meas_Geoloc)) THEN
       DO m=1,size(Geoloc_ADS%Meas_Geoloc) 
          call Delete_Meas_Geolocation(Geoloc_ADS%Meas_Geoloc(m))
       END DO
       deallocate(Geoloc_ADS%Meas_Geoloc)
       nullify(Geoloc_ADS%Meas_Geoloc)
    END IF

  end subroutine Delete_L1B_Geoloc_ADS
    !  #]
  subroutine Print_L1B_Geoloc_ADS(Geoloc_ADS, prefix,&
                                  PrintAll, error_flag, &
                                  workaround_pre_1_11)
    !  #[
    TYPE(L1B_Geoloc_ADS_type), pointer    :: Geoloc_ADS ! input
    character(len=*),          intent(in) :: prefix     ! input
    logical,                   intent(in) :: PrintAll   ! input
    integer,                   intent(out) :: error_flag ! output
    ! temporary workaround (to be phased out)
    logical,                   intent(in) :: workaround_pre_1_11 ! input

    call AsciiWrite_L1B_Geoloc_ADS(Geoloc_ADS, fileunit_stdout, prefix,&
                                   PrintAll, error_flag, &
                                   workaround_pre_1_11)
    
  end subroutine Print_L1B_Geoloc_ADS
    !  #]
  subroutine AsciiWrite_L1B_Geoloc_ADS(Geoloc_ADS, fileunit, prefix,&
                                       PrintAll, error_flag, &
                                       workaround_pre_1_11)
    !  #[
    TYPE(L1B_Geoloc_ADS_type), pointer    :: Geoloc_ADS ! input
    integer,                   intent(in) :: fileunit   ! input
    character(len=*),          intent(in) :: prefix     ! input
    logical,                   intent(in) :: PrintAll   ! input
    integer,                   intent(out) :: error_flag ! output
    ! temporary workaround (to be phased out)
    logical,                   intent(in) :: workaround_pre_1_11 ! input

    ! local variables
    integer :: m, s, step
    character(len=maxlen_DateTime_KVT) :: DateTimeString
    character(len=maxlen_IntAus)       :: str_IntAus
    character(len=2)                   :: str_cntr

    IF (.not. associated(Geoloc_ADS)) THEN
       call logmsg(log_error,"ERROR: Geoloc_ADS [seems not associated] "//&
            "This should never happen")
       error_flag = error_programming
       return
    END IF

    ! print the date and time
    DateTimeString = Construct_KVT_DateTime(Geoloc_ADS%start_of_obs_datetime)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_of_obs_datetime   = "//trim(DateTimeString)

    call SetIntAus_or_missing(Geoloc_ADS%Raw_Instrument_Function, &
                              str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Raw_Instrument_Function = "//trim(str_IntAus)

    call AsciiWrite_Obs_AOCS(Geoloc_ADS%Obs_AOCS, fileunit, &
                             trim(prefix)//"%Obs_AOCS", error_flag)
    if (error_flag .ne. no_error) return

    IF (associated(Geoloc_ADS%Meas_AOCS)) THEN
       s = size(Geoloc_ADS%Meas_AOCS)

       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF

       DO m=1,s,step
          write(str_cntr,"(i2.2)",err=998) m
          call AsciiWrite_Meas_AOCS(Geoloc_ADS%Meas_AOCS(m), fileunit, &
                         trim(prefix)//"%Meas_AOCS("//trim(str_cntr)//&
                         ")", error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Meas_AOCS(:) [not associated]"
    END IF

    call AsciiWrite_Obs_Geolocation(Geoloc_ADS%Obs_Geoloc, fileunit, &
                   trim(prefix)//"%Obs_Geoloc", PrintAll, error_flag, &
                   workaround_pre_1_11)
    if (error_flag .ne. no_error) return

    IF (associated(Geoloc_ADS%Meas_Geoloc)) THEN
       s = size(Geoloc_ADS%Meas_Geoloc)

       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF

       DO m=1,s,s-1
          write(str_cntr,"(i2.2)",err=998) m
          call AsciiWrite_Meas_Geolocation(Geoloc_ADS%Meas_Geoloc(m),&
                          fileunit, &
                          trim(prefix)//"%Meas_Geoloc("//trim(str_cntr)//")", &
                          PrintAll, error_flag, &
                          workaround_pre_1_11)
          if (error_flag .ne. no_error) return
       END DO

    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Meas_Geoloc(:) = [not associated]"
    END IF

    return

998 call logmsg(log_error,"conversion error in AsciiWrite_L1B_Geoloc_ADS: "//&
         "could not convert the counter m to a string ..")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L1B_Geoloc_ADS: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L1B_Geoloc_ADS
    !  #]
  function GetByteSize_L1B_Geoloc_ADS(Geoloc_ADS,&
                                      workaround_pre_1_11) result(c_bytesize)
    !  #[
    TYPE(L1B_Geoloc_ADS_type), pointer    :: Geoloc_ADS ! input
    ! temporary workaround (to be phased out)
    logical,                   intent(in) :: workaround_pre_1_11
    integer(IntAl)                        :: c_bytesize ! result

    ! local variable
    integer(IntAl) :: s
    
    c_bytesize = c_bytelen_DateTime

    if (.not. workaround_pre_1_11) then
       c_bytesize = c_bytesize + c_bytelen_IntAus
    end if
    
    c_bytesize = c_bytesize + GetByteSize_Obs_AOCS()

    if (associated(Geoloc_ADS%Meas_AOCS)) then
       s = int(size(Geoloc_ADS%Meas_AOCS),IntAl)
       c_bytesize = c_bytesize + s*GetByteSize_Meas_AOCS()
    end if
    
    c_bytesize = c_bytesize + &
                 GetByteSize_Obs_Geolocation(Geoloc_ADS%Obs_Geoloc,&
                                             workaround_pre_1_11)
    
    if (associated(Geoloc_ADS%Meas_Geoloc)) then
       s = int(size(Geoloc_ADS%Meas_Geoloc),IntAl)
       c_bytesize = c_bytesize + &
            s * GetByteSize_Meas_Geolocation(Geoloc_ADS%Meas_Geoloc(1),&
                                             workaround_pre_1_11)
    end if

    ! typical sizes (for file versions 1.10 and before)
    ! memory size = 1*12 +       84 + 20*84 + 2132 + 20*824 = 20388
    ! file   size = 1*12 +       92 + 20*92 + 2140 + 20*832 = 20724

    ! typical sizes (for file versions 1.11 and later)
    ! memory size = 1*12 + 1*4 + 84 + 20*84 + 2136 + 20*828 = 20476
    ! file   size = 1*12 + 1*2 + 92 + 20*92 + 2144 + 20*836 = 20810
    
  end function GetByteSize_L1B_Geoloc_ADS
    !  #]
  subroutine Write_L1B_Geoloc_ADS(fileunit, Geoloc_ADS, error_flag, &
                                  workaround_pre_1_11)
    !  #[
    integer,                   intent(in)  :: fileunit      ! input
    TYPE(L1B_Geoloc_ADS_type), pointer     :: Geoloc_ADS    ! input
    integer,                   intent(out) :: error_flag    ! result
    ! temporary workaround (to be phased out)
    logical,                   intent(in)  :: workaround_pre_1_11

    ! local variables
    integer           :: m

    IF (.not. associated(Geoloc_ADS)) THEN
       call logmsg(log_error,"ERROR in Write_L1B_Geoloc_ADS: "//&
            "the pointer Geoloc_ADS seems not associated")
       error_flag = error_programming
       return
    END IF

    call logmsg(log_debug,"writing the binary Geoloc_ADS")

    ! write the 12 byte datetime field
    call write_DateTime_to_bin_file(fileunit,&
         Geoloc_ADS%start_of_obs_datetime,error_flag)
    IF (error_flag .ne. no_error) return

    ! this element was added in L1BP v1.11
    if (.not. workaround_pre_1_11) then
       call write_IntAus_to_bin_file(fileunit,&
                            Geoloc_ADS%Raw_Instrument_Function,error_flag)
       IF (error_flag .ne. no_error) return
    end if

    ! write the AOCS structure for the observation
    call Write_Obs_AOCS(fileunit,Geoloc_ADS%Obs_AOCS,error_flag)
    IF (error_flag .ne. no_error) return

    IF (.not. associated(Geoloc_ADS%Meas_AOCS)) THEN
       call logmsg(log_error,"ERROR in Write_L1B_Geoloc_ADS(): "//&
            "the datastructure L1B%Geoloc_ADS%Meas_AOCS(:) seems to be "//&
            "not associated ....")
       error_flag = error_programming
       return
    END IF

    ! write the AOCS structure for the 67 measurements
    DO m=1,size(Geoloc_ADS%Meas_AOCS) ! 67
       call Write_Meas_AOCS(fileunit,Geoloc_ADS%Meas_AOCS(m),error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! write the Obs_Geoloc: 848/1306 bytes
    call Write_Obs_Geolocation(fileunit, Geoloc_ADS%Obs_Geoloc, &
                               error_flag, workaround_pre_1_11)
    IF (error_flag .ne. no_error) return

     IF (.not. associated(Geoloc_ADS%Meas_Geoloc)) THEN
        call logmsg(log_error,"ERROR in Write_L1B_Geoloc_ADS(): "//&
             "the datastructure L1B%Geoloc_ADS%Meas_Geoloc(:) seems to be "//&
             "not associated ....")
       error_flag = error_programming
       return
    END IF

    ! write the Meas_Geoloc structure for the 67 measurements
    DO m=1, size(Geoloc_ADS%Meas_Geoloc) ! 67
       call Write_Meas_Geolocation(fileunit,Geoloc_ADS%Meas_Geoloc(m), &
                                   error_flag, workaround_pre_1_11)
       IF (error_flag .ne. no_error) return
    END DO

  end subroutine Write_L1B_Geoloc_ADS
    !  #]
  subroutine Read_L1B_Geoloc_ADS(fileunit, N_Meas_Max,&
                                 N_range_gates, Geoloc_ADS, error_flag, &
                                 workaround_pre_1_11)
    !  #[
    integer,                   intent(in)  :: fileunit      ! input
    integer,                   intent(in)  :: N_Meas_Max    ! input
    !                       (used for checking validity of the dataset !)
    integer,                   intent(in)  :: N_range_gates ! input
    !                       (used for checking validity of the dataset !)
    TYPE(L1B_Geoloc_ADS_type), pointer     :: Geoloc_ADS    ! result
    integer,                   intent(out) :: error_flag    ! result
    ! temporary workaround (to be phased out)
    logical,                   intent(in)  :: workaround_pre_1_11

    ! local variables
    integer           :: m
    integer(IntAus)   :: value_IntAus
    character(len=25) :: txt1, txt2

    IF (.not. associated(Geoloc_ADS)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_Geoloc_ADS: "//&
            "the pointer Geoloc_ADS seems not associated")
       error_flag = error_programming
       return
    END IF

    ! read the 12 byte datetime field
    call read_DateTime_from_bin_file(fileunit,&
         Geoloc_ADS%start_of_obs_datetime,error_flag)
    IF (error_flag .ne. no_error) return

    ! this element was added in L1BP v1.11
    if (.not. workaround_pre_1_11) then
       call read_IntAus_from_bin_file(fileunit,value_IntAus,error_flag)
       IF (error_flag .ne. no_error) return
       Geoloc_ADS%Raw_Instrument_Function = value_IntAus
    end if

    ! read the AOCS structure for the observation
    call Read_Obs_AOCS(fileunit,Geoloc_ADS%Obs_AOCS,error_flag)
    IF (error_flag .ne. no_error) return

    IF (.not. associated(Geoloc_ADS%Meas_AOCS)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_Geoloc_ADS(): "//&
            "the datastructure L1B%Geoloc_ADS%Meas_AOCS(:) seems to be "//&
            "not associated ....")
       error_flag = error_programming
       return
    END IF

    ! check if the struct was initialised with the correct nr of measurements
    IF (N_meas_Max .ne. size(Geoloc_ADS%Meas_AOCS)) THEN
       write(txt1,*,err=991) size(Geoloc_ADS%Meas_AOCS)
       write(txt2,*,err=992) N_meas_Max
       call logmsg(log_error,"ERROR in Read_L1B_Geoloc_ADS(): "//&
            "the datastructure L1B%Geoloc_ADS%Meas_AOCS(:) has room for "//&
            trim(adjustl(txt1))//&
            "measurements, but the nr of measurements in the current "//&
            "datafile seems to be "//trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF

    ! read the AOCS structure for the 67 measurements
    DO m=1,N_Meas_Max ! 67
       call Read_Meas_AOCS(fileunit,Geoloc_ADS%Meas_AOCS(m),error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! read the Obs_Geoloc: 848/1306 bytes
    call Read_Obs_Geolocation(fileunit, Geoloc_ADS%Obs_Geoloc, &
                          N_range_gates, error_flag, workaround_pre_1_11)
    IF (error_flag .ne. no_error) return

     IF (.not. associated(Geoloc_ADS%Meas_Geoloc)) THEN
        call logmsg(log_error,"ERROR in Read_L1B_Geoloc_ADS(): "//&
             "the datastructure L1B%Geoloc_ADS%Meas_Geoloc(:) seems to be "//&
             "not associated ....")
       error_flag = error_programming
       return
    END IF

    ! check if the struct was initialised with the correct nr of measurements
    IF (N_meas_Max .ne. size(Geoloc_ADS%Meas_Geoloc)) THEN
       write(txt1,*,err=993) size(Geoloc_ADS%Meas_Geoloc)
       write(txt2,*,err=994) N_meas_Max
       call logmsg(log_error,"ERROR in Read_L1B_Geoloc_ADS(): "//&
            "the datastructure L1B%Geoloc_ADS%Meas_Geoloc(:) has room for "//&
            trim(adjustl(txt1))//&
            "measurements, but the nr of measurements in the current "//&
            "datafile seems to be "//trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF

    ! read the Meas_Geoloc structure for the 67 measurements
    DO m=1,N_Meas_Max ! 67
       call Read_Meas_Geolocation(fileunit,Geoloc_ADS%Meas_Geoloc(m), &
                             N_range_gates, error_flag, workaround_pre_1_11)
       IF (error_flag .ne. no_error) return
    END DO

    return

991 call logmsg(log_error,"ERROR in Read_L1B_Geoloc_ADS: "//&
         "could not convert integer size(Geoloc_ADS%Meas_AOCS) to string")
    error_flag = error_programming
    return

992 call logmsg(log_error,"ERROR in Read_L1B_Geoloc_ADS: "//&
         "could not convert integer N_meas_Max to string")
    error_flag = error_programming
    return

993 call logmsg(log_error,"ERROR in Read_L1B_Geoloc_ADS: "//&
         "could not convert integer size(Geoloc_ADS%Meas_Geoloc) to string")
    error_flag = error_programming
    return

994 call logmsg(log_error,"ERROR in Read_L1B_Geoloc_ADS: "//&
         "could not convert integer N_meas_Max to string")
    error_flag = error_programming
    return

  end subroutine Read_L1B_Geoloc_ADS
    !  #]
  !---------------------------------
end module L1B_Geoloc_ADS
