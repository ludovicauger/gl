module L2B_Geoloc_ADS
  !  #[ Documentation
  !
  !     a module to handle the L2B Geolocation and AOCS ADS dataset
  !     as defined in TN2.1, version 1.2 (06-09-2005), 
  !     sec. 5.2, p. 18-19, tables 12-14.
  !
  !     Written by J. de Kloe, KNMI 
  !     created:   20-01-2006
  ! 
  !  Modifications:
  !   20-Jan-2006  J. de Kloe   Original version
  !   30-Jan-2006  P. Poli      added Update_L2B_Geoloc_N_Obs_Actual
  !   12-May-2006  D. Tan       Null use of ParKind1 module
  !   14-Nov-2006  J. de Kloe   reintroduced the old AsciiWrite routines
  !                             originally written for the L2BtoTXT
  !                             branch of 15-Mar-2006
  !   12-Mar-2007  J. de Kloe   updated GetByteSize routine
  !   15-Mar-2007  J. de Kloe   removed use of SummaryVars
  !   23-Apr-2007  J. de Kloe   removed fillwithzeros code
  !   09-Jan-2007  J. de Kloe   changed all print routines in calls
  !                             to the corresponding AsciiWrite routine
  !   16-Jan-2008  J. de Kloe   phase out integer kind i_ 
  !   19-Aug-2008  J. de Kloe   adapted to allow N_Obs_Rayleigh_to_write=0
  !                             or N_Obs_Mie_to_write during the writing 
  !                             stage
  !   22-Jul-2009  J. de Kloe   added REALABSACC commands the the AsciiWrite
  !                             routines where needed, and many clean-ups
  !   12-Jul-2010  J. de Kloe   a few small cleanups in error handling
  !   15-Jul-2010  J. de Kloe   convert print statements to logmsg calls
  !   24-Jan-2011  J. de Kloe   replace size(Geoloc_ADS%Mie_Geolocation) by
  !                             Geoloc_ADS%N_Obs_Mie_Actual and 
  !                             size(Geoloc_ADS%Rayleigh_Geolocation) by
  !                             Geoloc_ADS%N_Obs_Rayleigh_Actual in 
  !                             AsciiWrite_L2B_Geoloc_ADS()
  !   01-Sep-2011  J. de Kloe   more consistent use of N_range_gates constant
  !   13-Sep-2011  J. de Kloe   change counters for meas. and obs. to IntAus
  !   15-Feb-2012  J. de Kloe   adapt to changes in l2bc_datastructure
  !   16-Feb-2012  J. de Kloe   adapted to continuous mode
  !   21-Mar-2012  J. de Kloe   add a forgotten initialisation for 
  !                             the WGS84_to_Geoid_Altitude field
  !   29-Mar-2012  J. de Kloe   add some units to the AsciiWrite routines
  !   20-Jun-2012  J. de Kloe   fix typo in comment on unit of the
  !                             Lat_of_DEM_Intersection field
  !   06-Dec-2012  J. de Kloe   fix typo in AsciiWrite_WindResult_Geoloc
  !   03-Mar-2014  J. de Kloe   move to buffering file IO for binary files
  !   16-Apr-2014  J. de Kloe   add SatRange variables and rename 
  !                             Altitude_COG to Altitude_VCOG
  !   29-Apr-2014  J. de Kloe   split LOS_Elevation parameter in 3 parameters
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type
  USE EE_CFI_Datatypes, only: IntAuc, &
       IntAus,  maxlen_IntAus,  SetIntAus_or_missing, &
       minval_IntAus, c_bytelen_IntAus,  &
       IntAl,  maxlen_IntAl,  SetIntAl_or_missing, &
       minval_IntAl, c_bytelen_IntAl,  &
       IntAul,  maxlen_IntAul,  SetIntAul_or_missing, &
       minval_IntAul, c_bytelen_IntAul,  &
       FAdoxy, maxlen_FAdo32, SetFAdo32, c_bytelen_FAdoxy, &
       missing_indicator_IntAl, missing_indicator_FAdoxy, &
       missing_indicator_IntAul, &
       write_IntAs_to_bin_file,  read_IntAs_from_bin_file,  &
       write_IntAus_to_bin_file, read_IntAus_from_bin_file,  &
       write_IntAl_to_bin_file,  read_IntAl_from_bin_file,  &
       write_IntAul_to_bin_file, read_IntAul_from_bin_file,  &
       write_FAdoxy_to_bin_file, read_FAdoxy_from_bin_file, &
       DateTimeType,Construct_KVT_DateTime, InitDateTime,  &
       write_DateTime_to_bin_file, read_DateTime_from_bin_file, &
       c_bytelen_DateTime, SetFAdoFull_or_Missing, maxlen_DateTime_KVT, &
       write_SpareBytes_to_bin_file, read_SpareBytes_from_bin_file, &
       DateTimeMissing, maxlen_FAdoxy_full

  USE LunManager, only: fileunit_stdout
  USE Numerics, only: missing_indicator_real, missing_real
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
                          error_writing_file
  USE Logging, only: Init_Logging, logmsg, &
                     log_debug,log_info,log_progress,log_warn,log_error
  USE AeolusConstants, only: N_range_gates
  !  #]
  !  #[ type definitions

  implicit none

  TYPE WindResult_Geolocation_type
     !  #[
     ! see sec. 5.2, table 14 of TN2.1, vers. 1.2, 06-09-2005

     ! vertical properties
     integer(IntAl) :: Altitude_Bottom       ! [m] from Geoid!
     integer(IntAl) :: Altitude_VCOG         ! [m] from Geoid!
     integer(IntAl) :: Altitude_Top          ! [m] from Geoid!

     integer(IntAul) :: SatRange_Bottom      ! [m] satellite-to-rangebin
     integer(IntAul) :: SatRange_VCOG        ! [m] satellite-to-rangebin
     integer(IntAul) :: SatRange_Top         ! [m] satellite-to-rangebin

     ! horizontal/time properties
     integer(IntAl) :: Latitude_Start        ! [10^-6 degN]
     integer(IntAl) :: Latitude_COG          ! [10^-6 degN]
     integer(IntAl) :: Latitude_Stop         ! [10^-6 degN]

     integer(IntAl) :: Longitude_Start       ! [10^-6 degE]
     integer(IntAl) :: Longitude_COG         ! [10^-6 degE]
     integer(IntAl) :: Longitude_Stop        ! [10^-6 degE]

     type(DateTimeType) :: DateTime_Start    ! UTC
     type(DateTimeType) :: DateTime_COG      ! UTC
     type(DateTimeType) :: DateTime_Stop     ! UTC

     ! these are cog values for the current wind result
     real(FAdoxy)   :: LOS_Azimuth           ! [deg]
     real(FAdoxy)   :: LOS_Elevation_Bottom  ! [deg]
     real(FAdoxy)   :: LOS_Elevation_VCOG    ! [deg]
     real(FAdoxy)   :: LOS_Elevation_Top     ! [deg]
     real(FAdoxy)   :: LOS_Sat_Velocity      ! [m/s]

     ! these next 4 are cog values for the current obs
     ! so they may be different for different rangebins 
     ! within the same observation/profile!
     ! POSSIBLE todo:
     ! take the location of measurement
     ! that has maximum altitude, within the set of used measurements,     
     integer(IntAl) :: Lat_of_DEM_Intersection ! [10^-6 degN]
     integer(IntAl) :: Lon_of_DEM_Intersection ! [10^-6 degE]
     integer(IntAl) :: Alt_of_DEM_Intersection ! [m] from Geoid!

     ! the difference between the geoid and WGS84 surface
     integer(IntAl) :: WGS84_to_Geoid_Altitude ! [m]
     !
     ! 3 spare bytes
     !
  END TYPE WindResult_Geolocation_type
     !  #]

  TYPE L2B_Geoloc_ADS_type 
     !  #[
     ! unique L2B wind result id for this L2B file                              
     integer(IntAul) :: wind_result_id

     ! we have a requirement to have this field in each DSR!
     type(DateTimeType) :: Start_of_Obs_DateTime ! UTC
     !
     TYPE(WindResult_Geolocation_type) :: WindResult_Geolocation
     !
  END TYPE L2B_Geoloc_ADS_type
     !  #]

  !  #]
contains
  !---------------------------------------------------------------------
  subroutine Init_WindResult_Geolocation(WindResult_Geolocation)
    !  #[
    TYPE(WindResult_Geolocation_type), intent(out) :: WindResult_Geolocation

    WindResult_Geolocation%Altitude_Bottom  = missing_indicator_IntAl
    WindResult_Geolocation%Altitude_VCOG    = missing_indicator_IntAl
    WindResult_Geolocation%Altitude_Top     = missing_indicator_IntAl

    WindResult_Geolocation%SatRange_Bottom  = missing_indicator_IntAul
    WindResult_Geolocation%SatRange_VCOG    = missing_indicator_IntAul
    WindResult_Geolocation%SatRange_Top     = missing_indicator_IntAul

    WindResult_Geolocation%Latitude_Start   = missing_indicator_IntAl
    WindResult_Geolocation%Latitude_COG     = missing_indicator_IntAl
    WindResult_Geolocation%Latitude_Stop    = missing_indicator_IntAl

    WindResult_Geolocation%Longitude_Start  = missing_indicator_IntAl
    WindResult_Geolocation%Longitude_COG    = missing_indicator_IntAl
    WindResult_Geolocation%Longitude_Stop   = missing_indicator_IntAl

    call InitDateTime(WindResult_Geolocation%DateTime_Start)
    call InitDateTime(WindResult_Geolocation%DateTime_COG)
    call InitDateTime(WindResult_Geolocation%DateTime_Stop)

    WindResult_Geolocation%LOS_Azimuth      = missing_indicator_FAdoxy

    WindResult_Geolocation%LOS_Elevation_Bottom = missing_indicator_FAdoxy
    WindResult_Geolocation%LOS_Elevation_VCOG   = missing_indicator_FAdoxy
    WindResult_Geolocation%LOS_Elevation_Top    = missing_indicator_FAdoxy

    WindResult_Geolocation%LOS_Sat_Velocity = missing_indicator_FAdoxy

    WindResult_Geolocation%Lat_of_DEM_Intersection = missing_indicator_IntAl
    WindResult_Geolocation%Lon_of_DEM_Intersection = missing_indicator_IntAl
    WindResult_Geolocation%Alt_of_DEM_Intersection = missing_indicator_IntAl

    WindResult_Geolocation%WGS84_to_Geoid_Altitude = missing_indicator_IntAl

  end subroutine Init_WindResult_Geolocation
    !  #]
  subroutine Print_WindResult_Geolocation(WindResult_Geolocation, &
                                          prefix, error_flag)
    !  #[
    TYPE(WindResult_Geolocation_type), &
                      intent(in)  :: WindResult_Geolocation ! input
    character(len=*), intent(in)  :: prefix                 ! input
    integer,          intent(out) :: error_flag             ! output

    call AsciiWrite_WindResult_Geoloc(WindResult_Geolocation, &
                                      fileunit_stdout, prefix, error_flag)

  end subroutine Print_WindResult_Geolocation
    !  #]
  subroutine AsciiWrite_WindResult_Geoloc(WindResult_Geolocation, fileunit, &
                                          prefix, error_flag)
    !  #[
    TYPE(WindResult_Geolocation_type), &
                      intent(in)  :: WindResult_Geolocation ! input
    integer,          intent(in)  :: fileunit          ! input
    character(len=*), intent(in)  :: prefix            ! input
    integer,          intent(out) :: error_flag        ! output

    ! local variables
    character(len=maxlen_IntAl)        :: str_IntAl
    character(len=maxlen_IntAul)       :: str_IntAul
    character(len=maxlen_FAdoxy_full)  :: str_FAdoxy
    character(len=maxlen_DateTime_KVT) :: str_DateTime

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALABSACC(1.1)"

    ! altitude handling
    call SetIntAl_or_missing(WindResult_Geolocation%Altitude_Bottom,&
         str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Altitude_Bottom  = "//trim(str_IntAl)//" [m]"

    call SetIntAl_or_missing(WindResult_Geolocation%Altitude_VCOG,&
         str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Altitude_VCOG    = "//trim(str_IntAl)//" [m]"

    call SetIntAl_or_missing(WindResult_Geolocation%Altitude_Top,&
         str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Altitude_Top     = "//trim(str_IntAl)//" [m]"

    ! satrange handling
    call SetIntAul_or_missing(WindResult_Geolocation%SatRange_Top,&
         str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%SatRange_Top     = "//trim(str_IntAul)//" [m]"

    call SetIntAul_or_missing(WindResult_Geolocation%SatRange_VCOG,&
         str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%SatRange_VCOG    = "//trim(str_IntAul)//" [m]"

    call SetIntAul_or_missing(WindResult_Geolocation%SatRange_Bottom,&
         str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%SatRange_Bottom  = "//trim(str_IntAul)//" [m]"

    ! latitude handling
    call SetIntAl_or_missing(WindResult_Geolocation%Latitude_Start,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Latitude_Start   = "//trim(str_IntAl)//" [10^-6 degN]"

    call SetIntAl_or_missing(WindResult_Geolocation%Latitude_COG,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Latitude_COG     = "//trim(str_IntAl)//" [10^-6 degN]"

    call SetIntAl_or_missing(WindResult_Geolocation%Latitude_Stop,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Latitude_Stop    = "//trim(str_IntAl)//" [10^-6 degN]"

    ! longitude handling
    call SetIntAl_or_missing(WindResult_Geolocation%Longitude_Start,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Longitude_Start  = "//trim(str_IntAl)//" [10^-6 degE]"

    call SetIntAl_or_missing(WindResult_Geolocation%Longitude_COG,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Longitude_COG    = "//trim(str_IntAl)//" [10^-6 degE]"

    call SetIntAl_or_missing(WindResult_Geolocation%Longitude_Stop,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Longitude_Stop   = "//trim(str_IntAl)//" [10^-6 degE]"

    write(fileunit,"(a)",err=999) "ENDREALABSACC"

    ! NOTE: this warning is rather old, but lets keep it here as a
    ! reminder in case anythin like this pops up again...
    ! WARNING: my version of the portland pgf90 compiler has a bug here.
    ! if you give the Construct_KVT_DateTime() result directly to the 
    ! write statement the executable program crashes with a segmentation
    ! fault or sometimes a deallocation/not allocated error.....

    if (DateTimeMissing(WindResult_Geolocation%DateTime_Start)) then
       str_DateTime = "[missing]"
    else
       str_DateTime = &
            Construct_KVT_DateTime(WindResult_Geolocation%DateTime_Start)
    end if
    ! print the date and time
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%DateTime_Start = "//trim(str_DateTime)//" [UTC]"
! so don't use the next line with pgf90 !
!         trim(Construct_KVT_DateTime(Geoloc_ADS%Start_of_Obs_DateTime))

    if (DateTimeMissing(WindResult_Geolocation%DateTime_COG)) then
       str_DateTime = "[missing]"
    else
       str_DateTime = &
            Construct_KVT_DateTime(WindResult_Geolocation%DateTime_COG)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%DateTime_COG   = "//trim(str_DateTime)//" [UTC]"

    if (DateTimeMissing(WindResult_Geolocation%DateTime_Stop)) then
       str_DateTime = "[missing]"
    else
       str_DateTime = &
            Construct_KVT_DateTime(WindResult_Geolocation%DateTime_Stop)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%DateTime_Stop  = "//trim(str_DateTime)//" [UTC]"

    ! LOS handling
    write(fileunit,"(a)",err=999) "REALACC(12)"

    ! SetFAdoFull_or_Missing already takes care of filling in the string
    ! "[missing]" for missing numbers, so no extra code needed for that
    call SetFAdoFull_or_Missing(WindResult_Geolocation%LOS_Azimuth,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%LOS_Azimuth      = "//trim(str_FAdoxy)//" [deg]"

    call SetFAdoFull_or_Missing(WindResult_Geolocation%LOS_Elevation_Bottom,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%LOS_Elevation_Bottom = "//trim(str_FAdoxy)//" [deg]"

    call SetFAdoFull_or_Missing(WindResult_Geolocation%LOS_Elevation_VCOG,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%LOS_Elevation_VCOG   = "//trim(str_FAdoxy)//" [deg]"

    call SetFAdoFull_or_Missing(WindResult_Geolocation%LOS_Elevation_Top,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%LOS_Elevation_Top    = "//trim(str_FAdoxy)//" [deg]"

    call SetFAdoFull_or_Missing(WindResult_Geolocation%LOS_Sat_Velocity,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%LOS_Sat_Velocity = "//trim(str_FAdoxy)//" [m/s]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    write(fileunit,"(a)",err=999) "REALABSACC(1.1)"

    call SetIntAl_or_missing(WindResult_Geolocation%Lat_of_DEM_Intersection,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Lat_of_DEM_Intersection  = "//&
         trim(str_IntAl)//" [10^-6 degN]"

    call SetIntAl_or_missing(WindResult_Geolocation%Lon_of_DEM_Intersection,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Lon_of_DEM_Intersection  = "//&
         trim(str_IntAl)//" [10^-6 degE]"

    call SetIntAl_or_missing(WindResult_Geolocation%Alt_of_DEM_Intersection,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Alt_of_DEM_Intersection  = "//trim(str_IntAl)//" [m]"

    call SetIntAl_or_missing(WindResult_Geolocation%WGS84_to_Geoid_Altitude,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return

    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%WGS84_to_Geoid_Altitude  = "//trim(str_IntAl)//" [m]"

    write(fileunit,"(a)",err=999) "ENDREALABSACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Geoloc_Height_Bin: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_WindResult_Geoloc
    !  #]
  subroutine Write_WindResult_Geolocation(fileunit, WindResult_Geolocation, &
                                          error_flag)
    !  #[
    !integer, intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(WindResult_Geolocation_type), &
             intent(in)  :: WindResult_Geolocation
    integer, intent(out) :: error_flag

    ! local variable
    integer :: nr_of_zero_bytes

    error_flag = no_error

    ! handle altitudes
    call write_IntAl_to_bin_file(fileunit, &
         WindResult_Geolocation%Altitude_Bottom, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAl_to_bin_file(fileunit, &
         WindResult_Geolocation%Altitude_VCOG, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAl_to_bin_file(fileunit, &
         WindResult_Geolocation%Altitude_Top, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! handle satranges
     call write_IntAul_to_bin_file(fileunit, &
         WindResult_Geolocation%SatRange_Bottom, error_flag)
    IF (error_flag .ne. no_error) goto 998
     call write_IntAul_to_bin_file(fileunit, &
         WindResult_Geolocation%SatRange_VCOG, error_flag)
    IF (error_flag .ne. no_error) goto 998
     call write_IntAul_to_bin_file(fileunit, &
         WindResult_Geolocation%SatRange_Top, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! handle latitudes
    call write_IntAl_to_bin_file(fileunit, &
         WindResult_Geolocation%Latitude_Start, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAl_to_bin_file(fileunit, &
         WindResult_Geolocation%Latitude_COG, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAl_to_bin_file(fileunit, &
         WindResult_Geolocation%Latitude_Stop, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! handle longitudes
    call write_IntAl_to_bin_file(fileunit, &
         WindResult_Geolocation%Longitude_Start, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAl_to_bin_file(fileunit, &
         WindResult_Geolocation%Longitude_COG, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAl_to_bin_file(fileunit, &
         WindResult_Geolocation%Longitude_Stop, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! handle datetimes
    call write_DateTime_to_bin_file(fileunit, &
         WindResult_Geolocation%DateTime_Start, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_DateTime_to_bin_file(fileunit, &
         WindResult_Geolocation%DateTime_COG, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_DateTime_to_bin_file(fileunit, &
         WindResult_Geolocation%DateTime_Stop, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! handle LOS
    call write_FAdoxy_to_bin_file(fileunit, &
         WindResult_Geolocation%LOS_Azimuth, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_FAdoxy_to_bin_file(fileunit, &
         WindResult_Geolocation%LOS_Elevation_Bottom, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_FAdoxy_to_bin_file(fileunit, &
         WindResult_Geolocation%LOS_Elevation_VCOG, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_FAdoxy_to_bin_file(fileunit, &
         WindResult_Geolocation%LOS_Elevation_Top, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_FAdoxy_to_bin_file(fileunit, &
         WindResult_Geolocation%LOS_Sat_Velocity, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! handle DEM_Intersection results
    call write_IntAl_to_bin_file(fileunit, &
         WindResult_Geolocation%Lat_of_DEM_Intersection, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAl_to_bin_file(fileunit, &
         WindResult_Geolocation%Lon_of_DEM_Intersection, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAl_to_bin_file(fileunit, &
         WindResult_Geolocation%Alt_of_DEM_Intersection, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_IntAl_to_bin_file(fileunit, &
         WindResult_Geolocation%WGS84_to_Geoid_Altitude, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 3 spare bytes
    nr_of_zero_bytes = 3
    call write_SpareBytes_to_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    !------------------------------
    ! done
    !------------------------------
    return

998 call logmsg(log_error,"ABORTING subroutine Write_WindResult_Geolocation")
    return

  end subroutine Write_WindResult_Geolocation
    !  #]
  subroutine Read_WindResult_Geolocation(fileunit, WindResult_Geolocation, &
                                         error_flag)
    !  #[
    !integer, intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(WindResult_Geolocation_type), &
             intent(out) :: WindResult_Geolocation
    integer, intent(out) :: error_flag
    
    ! local variable
    integer :: nr_of_zero_bytes

    error_flag = no_error

    ! handle altitudes
    call read_IntAl_from_bin_file(fileunit, &
         WindResult_Geolocation%Altitude_Bottom, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAl_from_bin_file(fileunit, &
         WindResult_Geolocation%Altitude_VCOG, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAl_from_bin_file(fileunit, &
         WindResult_Geolocation%Altitude_Top, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! handle satranges
    call read_IntAul_from_bin_file(fileunit, &
         WindResult_Geolocation%SatRange_Bottom, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAul_from_bin_file(fileunit, &
         WindResult_Geolocation%SatRange_VCOG, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAul_from_bin_file(fileunit, &
         WindResult_Geolocation%SatRange_Top, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! handle latitudes
    call read_IntAl_from_bin_file(fileunit, &
         WindResult_Geolocation%Latitude_Start, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAl_from_bin_file(fileunit, &
         WindResult_Geolocation%Latitude_COG, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAl_from_bin_file(fileunit, &
         WindResult_Geolocation%Latitude_Stop, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! handle longitudes
    call read_IntAl_from_bin_file(fileunit, &
         WindResult_Geolocation%Longitude_Start, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAl_from_bin_file(fileunit, &
         WindResult_Geolocation%Longitude_COG, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAl_from_bin_file(fileunit, &
         WindResult_Geolocation%Longitude_Stop, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! handle datetimes
    call read_DateTime_from_bin_file(fileunit,&
         WindResult_Geolocation%DateTime_Start,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_DateTime_from_bin_file(fileunit,&
         WindResult_Geolocation%DateTime_COG,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_DateTime_from_bin_file(fileunit,&
         WindResult_Geolocation%DateTime_Stop,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! handle LOS
    call read_FAdoxy_from_bin_file(fileunit, &
         WindResult_Geolocation%LOS_Azimuth, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_FAdoxy_from_bin_file(fileunit, &
         WindResult_Geolocation%LOS_Elevation_Bottom, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_FAdoxy_from_bin_file(fileunit, &
         WindResult_Geolocation%LOS_Elevation_VCOG, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_FAdoxy_from_bin_file(fileunit, &
         WindResult_Geolocation%LOS_Elevation_Top, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_FAdoxy_from_bin_file(fileunit, &
         WindResult_Geolocation%LOS_Sat_Velocity, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! handle REM_Intersection results
    call read_IntAl_from_bin_file(fileunit, &
         WindResult_Geolocation%Lat_of_DEM_Intersection, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAl_from_bin_file(fileunit, &
         WindResult_Geolocation%Lon_of_DEM_Intersection, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAl_from_bin_file(fileunit, &
         WindResult_Geolocation%Alt_of_DEM_Intersection, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAl_from_bin_file(fileunit, &
         WindResult_Geolocation%WGS84_to_Geoid_Altitude, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 3 spare bytes
    nr_of_zero_bytes = 3
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    !------------------------------
    ! done
    !------------------------------
    return

998 call logmsg(log_error,"ABORTING subroutine Read_WindResult_Geolocation")
    return

  end subroutine Read_WindResult_Geolocation
    !  #]
  function GetByteSize_WindResult_Geoloc() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 13*c_bytelen_IntAl + &
                 3*c_bytelen_IntAul + &
                 3*c_bytelen_DateTime + &
                 5*c_bytelen_FAdoxy + &
                 3 ! spare bytes

    ! typical sizes
    ! memory size = 13*4+3*8+3*20+5*8   = 176 bytes
    ! file   size = 13*4+3*4+3*12+5*8+3 = 143 bytes

  end function GetByteSize_WindResult_Geoloc
    !  #]                                           
  !---------------------------------------------------------------------
  subroutine Init_L2B_Geoloc_ADS(Geoloc_ADS)
    !  #[
    TYPE(L2B_Geoloc_ADS_type),  intent(out) :: Geoloc_ADS ! input/output

    Geoloc_ADS%wind_result_id = 0
    call InitDateTime(Geoloc_ADS%Start_of_Obs_DateTime)
    call Init_WindResult_Geolocation(Geoloc_ADS%WindResult_Geolocation)

  end subroutine Init_L2B_Geoloc_ADS
    !  #]
  subroutine Print_L2B_Geoloc_ADS(Geoloc_ADS,prefix,error_flag)
    !  #[
    TYPE(L2B_Geoloc_ADS_type), intent(in)  :: Geoloc_ADS
    character(len=*),          intent(in)  :: prefix
    integer,                   intent(out) :: error_flag       ! output

    call AsciiWrite_L2B_Geoloc_ADS(Geoloc_ADS, fileunit_stdout, prefix,&
                                   error_flag)

  end subroutine Print_L2B_Geoloc_ADS
    !  #]
  subroutine AsciiWrite_L2B_Geoloc_ADS(Geoloc_ADS, fileunit, prefix,error_flag)
    !  #[
    TYPE(L2B_Geoloc_ADS_type), intent(in)  :: Geoloc_ADS
    integer,                   intent(in)  :: fileunit
    character(len=*),          intent(in)  :: prefix
    integer,                   intent(out) :: error_flag       ! output

    ! local variable
    character(len=maxlen_IntAul) :: str_IntAul
    character(len=maxlen_DateTime_KVT) :: str_DateTime

    error_flag = no_error

    call SetIntAul_or_missing(Geoloc_ADS%wind_result_id,&
                              str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%wind_result_id     = "//trim(str_IntAul)

    if (DateTimeMissing(Geoloc_ADS%Start_of_Obs_DateTime)) then
       str_DateTime = "[missing]"
    else
       str_DateTime = &
            Construct_KVT_DateTime(Geoloc_ADS%Start_of_Obs_DateTime)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_of_obs_datetime = "//trim(str_DateTime)//" [UTC]"

    call AsciiWrite_WindResult_Geoloc(Geoloc_ADS%WindResult_Geolocation,&
         fileunit, trim(prefix)//"%WindResult_Geolocation",error_flag)
    if (error_flag .ne. no_error) return

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_Geoloc_ADS: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_Geoloc_ADS
    !  #]
  subroutine Write_L2B_Geoloc_ADS(fileunit, Geoloc_ADS, error_flag)
    !  #[
    !integer,                   intent(in)  :: fileunit     ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Geoloc_ADS_type), intent(in)  :: Geoloc_ADS   ! input
    integer,                   intent(out) :: error_flag   ! output

    error_flag = no_error

    call write_IntAul_to_bin_file(fileunit, &
         Geoloc_ADS%wind_result_id, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_DateTime_to_bin_file(fileunit, &
         Geoloc_ADS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Write_WindResult_Geolocation(fileunit, &
               Geoloc_ADS%WindResult_Geolocation, error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_L2B_Geoloc_ADS")
    return

  end subroutine Write_L2B_Geoloc_ADS
    !  #]
  subroutine Read_L2B_Geoloc_ADS(fileunit,Geoloc_ADS,error_flag)
    !  #[
    !integer,                   intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Geoloc_ADS_type), intent(out) :: Geoloc_ADS
    integer,                   intent(out) :: error_flag

    error_flag = no_error

    call read_IntAul_from_bin_file(fileunit, &
         Geoloc_ADS%wind_result_id,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_DateTime_from_bin_file(fileunit, &
         Geoloc_ADS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Read_WindResult_Geolocation(fileunit, &
              Geoloc_ADS%WindResult_Geolocation, error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_L2B_Geoloc_ADS")
    return

  end subroutine Read_L2B_Geoloc_ADS
    !  #]
  function GetByteSize_L2B_Geoloc_ADS() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result
 
    c_bytesize = c_bytelen_IntAul + &
                 c_bytelen_DateTime + &
                 GetByteSize_WindResult_Geoloc()
    
    ! typical sizes
    ! memory size = 8 +20+160 = 188 bytes
    ! file   size = 4 +12+127 = 143 bytes
    
  end function GetByteSize_L2B_Geoloc_ADS
    !  #]  
  !---------------------------------------------------------------------
end module L2B_Geoloc_ADS
