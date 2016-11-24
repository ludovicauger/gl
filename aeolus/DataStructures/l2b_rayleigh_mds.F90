module L2B_Rayleigh_MDS
  !  #[ Documentation
  !
  !     a module to handle the L2B Rayleigh Measurement dataset
  !     as defined in TN2.1, version 1.1 (14-2-2005), 
  !     sec.5.6, p. 23, tables 19-23
  !
  !     Written by J. de Kloe, KNMI 
  !     created:     06-10-2005
  !
  !  Modifications:
  !  30-Nov-2005 P. Poli Rayleigh MDS as in TN2.1 v1.2 06-09-2005
  !  30-Nov-2005 P. Poli Added Update_L2B_Rayleigh_SummaryVars
  !  01-Dec-2005 P. Poli Added Write_L2B_Rayleigh_MDS, 
  !                      Write_L2B_Rayleigh_Profile,
  !                      Write L2B_Rayleigh_Height_Bin
  !  19-Dec-2005 J. de Kloe small correction in USE statements
  !  06-Jan-2006 J. de Kloe adapted to seconds of type r8_
  !  06-Jan-2006 J. de Kloe added the Get_ByteSize routines
  !  06-Jan-2006 J. de Kloe added the new DateTime type
  !  10-Jan-2006 P. Poli    Added reading routines (NOT tested yet)
  !  26-Jan-2006 P. Poli    Removed N_Obs_Max from Rayleigh_MDS
  !  12-May-2006 D. Tan     Null use of ParKind1 module
  !  23-Feb-2007 J. de Kloe reintroduced the old AsciiWrite routines
  !                         originally written for the L2BtoTXT
  !                         branch of 15-Mar-2006. Removed all 
  !                         fillwithzero code, added N_*_to_write
  !                         variables to the write routines that need it
  !  28-Feb-2007 D. Tan     Re-introduce one print in Write_L2B_Rayleigh_MDS
  !  02-Mar-2007 J. de Kloe adapted to IODD change, and some cleaning up
  !  12-Mar-2007 J. de Kloe updated GetByteSize routine
  !  15-Mar-2007 J. de Kloe removed use of SummaryVars
  !  23-Apr-2007 J. de Kloe phase out fillwithzero code
  !  09-Jan-2008 J. de Kloe added DateTimeMissing tests
  !  16-Jan-2008 J. de Kloe phase out integer kind i_  
  !  19-Aug-2008 J. de Kloe adapted to allow N_Obs_Rayleigh_to_write=0
  !                         or N_Obs_Mie_to_write during the writing stage
  !  23-Feb-2010 J. de Kloe phase out Rayleigh_Error_Quantifier
  !  28-Mar-2011 J. de Kloe replace print statements by logmsg calls
  !  01-Sep-2011 J. de Kloe more consistent use of N_range_gates constant
  !  07-Sep-2011 J. de Kloe move P field to meas_map data structure
  !  13-Sep-2011 J. de Kloe change counters for meas. and obs. to IntAus
  !  14-Nov-2011 J. de Kloe change name of N_Meas in N_Meas_in_group
  !  07-Feb-2012 J. de Kloe more consistent handling of missing in init and
  !                         print routines
  !  15-Feb-2012 J. de Kloe adapt to changes in l2bc_datastructure
  !  17-Feb-2012 J. de Kloe relocate wind_result_id field and clean up
  !  01-Mar-2012 J. de Kloe clean-up use of logical1 from DirectBinaryIO
  !  06-Mar-2012 J. de Kloe added new N_Meas_in_class field
  !  03-Mar-2014 J. de Kloe move to buffering file IO for binary files
  !  20-Jan-2016 J. de Kloe add REALABSACC around the integration_length print
  !  16-Jun-2016 J. de Kloe reduce precision of Scattering_Ratio test print
  !                         to allow the tests to pass on all compilers
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type
  USE EE_CFI_Datatypes, only:            c_bytelen_Bool,   &
       IntAuc, maxlen_IntAuc, SetIntAuc_or_missing, c_bytelen_IntAuc, &
       IntAc,                                       c_bytelen_IntAc,  &
       IntAs,  maxlen_IntAs,  SetIntAs_or_missing,  c_bytelen_IntAs,  &
       IntAus, maxlen_IntAus, SetIntAus_or_missing, c_bytelen_IntAus, & 
       IntAul, maxlen_IntAul, SetIntAul_or_missing, c_bytelen_IntAul, &
       IntAl,                                       c_bytelen_IntAl,  &
       DateTimeType, InitDateTime, maxlen_DateTime_XML, maxlen_DateTime_KVT, &
       c_bytelen_DateTime, Construct_XML_DateTime, Construct_KVT_DateTime, &
       write_DateTime_to_bin_file, read_DateTime_from_bin_file, &
       write_IntAuc_to_bin_file, read_IntAuc_from_bin_file, &
       write_IntAs_to_bin_file,  read_IntAs_from_bin_file,  &
       write_IntAus_to_bin_file, read_IntAus_from_bin_file, &
       write_IntAul_to_bin_file, read_IntAul_from_bin_file, &
       write_SpareBytes_to_bin_file, read_SpareBytes_from_bin_file, &
       DateTimeMissing, missing_indicator_IntAl, missing_indicator_IntAs, &
       missing_indicator_IntAul, missing_indicator_IntAus, &
       write_Boolean_to_bin_file, read_Boolean_from_bin_file
  USE L2B_parameters, only: Obs_Type_undefined, Obs_Type_cloudy_returns, &
                            Obs_Type_clear_returns, GetObsTypeText
  USE LunManager, only: fileunit_stdout, get_filename
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
                          error_writing_file
  USE Logging, only: Init_Logging, logmsg, &
                     log_debug,log_info,log_progress,log_warn,log_error
  USE AeolusConstants, only: N_range_gates
  !  #]
  !  #[ type definitions

  implicit none

  TYPE L2B_RayleighWindResult_type
     !  #[ see table ... in section ... of the L2BC IODD
     !
     ! store the range bin number this wind result belongs to
     integer(IntAuc) :: which_range_bin
     ! note1: if we ever decide to do vertical accumulations as well
     !        this parameter becomes ambiguous. In that case just fill
     !        it with a code like '99' which signals that this range_bin
     !        value should not be used. Any algorithm (plotting or other)
     !        that needs a range_bin index should retrieve it from
     !        the measurement map information in this case.
     ! note2: also if we ever decide that we wish to combine different
     !        rangebins on both sides of a rangebin definition change,
     !        than this parameter becomes confusing.
     !        A similar solution is possible in that case.

     ! remember if this was a cloud or no-cloud profile 
     ! (or any other type we define)
     integer(IntAuc) :: observation_type
     !
     logical         :: Validity_Flag                   ! .true. = valid = 1
     integer(IntAs)  :: Rayleigh_Wind_Velocity          ! [cm/s]
     integer(IntAs)  :: Rayleigh_Wind_to_Pressure       ! [10^-6 m/s/Pa]
     integer(IntAs)  :: Rayleigh_Wind_to_Temperature    ! [cm/s/K]
     integer(IntAs)  :: Rayleigh_Wind_to_Backscat_Ratio ! [cm/s]
     integer(IntAul) :: Reference_Pressure              ! [Pa]
     integer(IntAus) :: Reference_Temperature           ! [10^-2 K]
     integer(IntAul) :: Reference_Backscatter_Ratio     ! [10^-6]
     ! phased out (moved to l2b_wind_pcd_ads):
     !integer(IntAus) :: Rayleigh_Error_Quantifier       ! [cm/s]
     integer(IntAul) :: Integration_Length              ! [m]
     integer(IntAus) :: N_Meas_in_class
     ! 2 spare bytes
     !                  1234567890123456789012345678901
  END TYPE L2B_RayleighWindResult_type
     !  #]

  TYPE L2B_Rayleigh_MDS_type 
     !  #[
     ! unique L2B wind result id for this L2B file
     integer(IntAul) :: wind_result_id
     !
     ! we have a requirement to have this field in each DSR!
     type(DateTimeType) :: Start_of_Obs_DateTime ! UTC
     !
     ! POSSIBLE TODO: add Geolocation_Bin_type and Mie_Processing_QC_Type here
     !
     TYPE(L2B_RayleighWindResult_type) :: WindResult
     !
     ! 5 spare bytes
     !
  END TYPE L2B_Rayleigh_MDS_type
     !  #]

  !  #]
contains
  !---------------------------------------------------------------------
  subroutine Init_L2B_RayleighWindResult(RayleighWindResult)
    !  #[
    TYPE(L2B_RayleighWindResult_type), intent(out) :: RayleighWindResult

    RayleighWindResult%which_range_bin  = 0
    RayleighWindResult%observation_type = Obs_Type_undefined
    
    RayleighWindResult%Validity_Flag                   =.false.
    RayleighWindResult%Rayleigh_Wind_Velocity          = &
         missing_indicator_IntAs
    RayleighWindResult%Rayleigh_Wind_to_Pressure       = &
         missing_indicator_IntAs
    RayleighWindResult%Rayleigh_Wind_to_Temperature    = &
         missing_indicator_IntAs
    RayleighWindResult%Rayleigh_Wind_to_Backscat_Ratio = &
         missing_indicator_IntAs
    RayleighWindResult%Reference_Pressure              = &
         missing_indicator_IntAul
    RayleighWindResult%Reference_Temperature           = &
         missing_indicator_IntAus
    RayleighWindResult%Reference_Backscatter_Ratio     = &
         missing_indicator_IntAul
    !RayleighWindResult%Rayleigh_Error_Quantifier       = &
    !     missing_indicator_IntAus
    RayleighWindResult%Integration_Length              = &
         missing_indicator_IntAul
    RayleighWindResult%N_Meas_in_class = 0

  end subroutine Init_L2B_RayleighWindResult
    !  #]
  subroutine Print_L2B_RayleighWindResult(RayleighWindResult, &
                                          prefix, error_flag)
    !  #[
    TYPE(L2B_RayleighWindResult_type), &
                      intent(in)  :: RayleighWindResult ! input
    character(len=*), intent(in)  :: prefix        ! input
    integer,          intent(out) :: error_flag    ! output

    call AsciiWrite_L2B_RaylWindResult(RayleighWindResult, fileunit_stdout, &
                                        prefix, error_flag)

  end subroutine Print_L2B_RayleighWindResult
    !  #]
  subroutine AsciiWrite_L2B_RaylWindResult(RayleighWindResult, fileunit, &
                                            prefix, error_flag)
    !  #[
    TYPE(L2B_RayleighWindResult_type), intent(in)  :: RayleighWindResult
    integer,          intent(in)  :: fileunit       ! input
    character(len=*), intent(in)  :: prefix         ! input
    integer,          intent(out) :: error_flag     ! output

    ! local variables
    character(len=maxlen_IntAs)  :: str_IntAs
    character(len=maxlen_IntAus) :: str_IntAus
    character(len=maxlen_IntAul) :: str_IntAul
    character(len=maxlen_IntAuc) :: str_IntAuc
    character(len=10)            :: str_Valid
    character(len=256)           :: ObsTypeText

    error_flag = no_error

    call SetIntAuc_or_missing(RayleighWindResult%which_range_bin,&
                              str_IntAuc,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%which_range_bin    = "//trim(str_IntAuc)

    ObsTypeText = GetObsTypeText(int(RayleighWindResult%observation_type))
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%observation_type   = "//trim(ObsTypeText)

    if (RayleighWindResult%Validity_Flag) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Validity_Flag                   = "//trim(str_Valid)

    call SetIntAs_or_missing(RayleighWindResult%Rayleigh_Wind_Velocity,&
                  str_IntAS,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_Wind_Velocity          = "//&
         trim(str_IntAs)//" [cm/s]"

    call SetIntAs_or_missing(RayleighWindResult%Rayleigh_Wind_to_Pressure,&
                  str_IntAS,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_Wind_to_Pressure       = "//&
         trim(str_IntAs)//" [10-6m/s/Pa]"

    call SetIntAs_or_missing(RayleighWindResult%Rayleigh_Wind_to_Temperature,&
                  str_IntAS,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_Wind_to_Temperature    = "//&
         trim(str_IntAs)//" [cm/s/K]"

    call SetIntAs_or_missing(&
                  RayleighWindResult%Rayleigh_Wind_to_Backscat_Ratio,&
                  str_IntAS,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_Wind_to_Backscat_Ratio = "//&
         trim(str_IntAs)//" [cm/s]"

    call SetIntAul_or_missing(RayleighWindResult%Reference_Pressure,&
                   str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Reference_Pressure              = "//&
         trim(str_IntAul)//" [Pa]"

    call SetIntAus_or_missing(RayleighWindResult%Reference_Temperature,&
                   str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Reference_Temperature           = "//&
         trim(str_IntAus)//" [10-2K]"

    ! the OptProp. algorithm to estimate backscatter_ratio has
    ! limited convergence, and is only reproducible upto 4 digits precision
    ! when run with identical input and different fortran compilers ...
    write(fileunit,"(a)",err=999) 'REALACC(4)'
    call SetIntAul_or_missing(RayleighWindResult%Reference_Backscatter_Ratio,&
                   str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Reference_Backscatter_Ratio     = "//&
         trim(str_IntAul)//" [10-6]"
    write(fileunit,"(a)",err=999) 'ENDREALACC'

    !call SetIntAus_or_missing(RayleighWindResult%Rayleigh_Error_Quantifier,&
    !               str_IntAus,error_flag)
    !if (error_flag .ne. no_error) return
    !write(fileunit,"(a)",err=999) &
    !     trim(prefix)//"%Rayleigh_Error_Quantifier       = "//&
    !     trim(str_IntAus)//" [cm/s]"

    call SetIntAul_or_missing(RayleighWindResult%Integration_Length,&
                   str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) 'REALABSACC(1.1)'
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Integration_Length              = "//&
         trim(str_IntAul)//" [m]"
    write(fileunit,"(a)",err=999) 'ENDREALABSACC'
    
    call SetIntAus_or_missing(RayleighWindResult%N_Meas_in_class,&
                              str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%N_Meas_in_class = "//trim(str_IntAus)

    ! 1 spare byte

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_RayleighWindResult: "//&
         "error while writing to outputfile: "//&
         trim(get_filename(fileunit)))

    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_RaylWindResult
    !  #]
  subroutine Write_L2B_RayleighWindResult(fileunit, &
             RayleighWindResult, error_flag)
    !  #[
    !integer,                           intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_RayleighWindResult_type), intent(in)  :: RayleighWindResult
    integer,                           intent(out) :: error_flag

    ! local variables
    integer :: nr_of_zero_bytes

    error_flag = no_error

    ! which_range_bin
    call write_IntAuc_to_bin_file(fileunit, &
         RayleighWindResult%which_range_bin, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Obs_Type
    call write_IntAuc_to_bin_file(fileunit, &
         RayleighWindResult%observation_type,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_Boolean_to_bin_file(fileunit, &
         RayleighWindResult%Validity_Flag, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAs_to_bin_file(fileunit, &
         RayleighWindResult%Rayleigh_Wind_Velocity, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAs_to_bin_file(fileunit, &
         RayleighWindResult%Rayleigh_Wind_to_Pressure, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAs_to_bin_file(fileunit, &
         RayleighWindResult%Rayleigh_Wind_to_Temperature, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAs_to_bin_file(fileunit, &
         RayleighWindResult%Rayleigh_Wind_to_Backscat_Ratio, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAul_to_bin_file(fileunit, &
         RayleighWindResult%Reference_Pressure, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAus_to_bin_file(fileunit, &
         RayleighWindResult%Reference_Temperature, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAul_to_bin_file(fileunit, &
         RayleighWindResult%Reference_Backscatter_Ratio, error_flag)
    IF (error_flag .ne. no_error) goto 998
    !call write_IntAus_to_bin_file(fileunit, &
    !     RayleighWindResult%Rayleigh_Error_Quantifier, error_flag)
    !IF (error_flag .ne. no_error) goto 998
    call write_IntAul_to_bin_file(fileunit, &
         RayleighWindResult%Integration_Length, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAus_to_bin_file(fileunit, &
         RayleighWindResult%N_Meas_in_class, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 2 spare bytes
    nr_of_zero_bytes = 2
    call write_SpareBytes_to_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    !------------------------------
    ! done
    !------------------------------
    return

998 call logmsg(log_error,"ABORTING subroutine Write_L2B_RayleighWindResult")
    return

  end subroutine Write_L2B_RayleighWindResult
    !  #]
  subroutine Read_L2B_RayleighWindResult(fileunit, &
             RayleighWindResult, error_flag)
    !  #[
    !integer,                           intent(in)   :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_RayleighWindResult_type), intent(inout):: RayleighWindResult
    integer,                           intent(out)  :: error_flag

    ! local variables
    integer :: nr_of_zero_bytes

    error_flag = no_error

    call read_IntAuc_from_bin_file(fileunit, &
         RayleighWindResult%which_range_bin, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAuc_from_bin_file(fileunit,&
         RayleighWindResult%observation_type,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_Boolean_from_bin_file(fileunit, &
         RayleighWindResult%Validity_Flag, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAs_from_bin_file(fileunit, &
         RayleighWindResult%Rayleigh_Wind_Velocity, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAs_from_bin_file(fileunit, &
         RayleighWindResult%Rayleigh_Wind_to_Pressure, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAs_from_bin_file(fileunit, &
         RayleighWindResult%Rayleigh_Wind_to_Temperature, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAs_from_bin_file(fileunit, &
         RayleighWindResult%Rayleigh_Wind_to_Backscat_Ratio, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAul_from_bin_file(fileunit, &
         RayleighWindResult%Reference_Pressure, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAus_from_bin_file(fileunit, &
         RayleighWindResult%Reference_Temperature, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAul_from_bin_file(fileunit, &
         RayleighWindResult%Reference_Backscatter_Ratio, error_flag)
    IF (error_flag .ne. no_error) goto 998
    !call read_IntAus_from_bin_file(fileunit, &
    !     RayleighWindResult%Rayleigh_Error_Quantifier, error_flag)
    !IF (error_flag .ne. no_error) goto 998
    call read_IntAul_from_bin_file(fileunit, &
         RayleighWindResult%Integration_Length, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAus_from_bin_file(fileunit, &
         RayleighWindResult%N_Meas_in_class, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 2 spare bytes
    nr_of_zero_bytes = 2
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    !------------------------------
    ! done
    !------------------------------
    return

998 call logmsg(log_error,"ABORTING subroutine Read_L2B_RayleighWindResult")
    return

  end subroutine Read_L2B_RayleighWindResult
    !  #]
  function Get_ByteSize_L2B_RaylWindResult() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result
    
    c_bytesize = 2*c_bytelen_IntAuc + &
                 1*c_bytelen_Bool   + &
                 4*c_bytelen_IntAs  + &
                 1*c_bytelen_IntAul + &
                 1*c_bytelen_IntAus + &
                 2*c_bytelen_IntAul + &
                 1*c_bytelen_IntAus + &
                 2 ! 12 items in total and 2 spare bytes
    
    ! fortran size = 2*2+4+4*2+8+4+2*8+4   = 48 bytes
    ! c       size = 2*1+1+4*2+4+2+2*4+2+2 = 29 bytes
    
  end function Get_ByteSize_L2B_RaylWindResult
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_L2B_Rayleigh_MDS(Rayleigh_MDS)
    !  #[
    TYPE(L2B_Rayleigh_MDS_type), intent(out) :: Rayleigh_MDS  ! input/output

    Rayleigh_MDS%wind_result_id = 0
    call InitDateTime(Rayleigh_MDS%Start_of_Obs_DateTime)
    call Init_L2B_RayleighWindResult(Rayleigh_MDS%WindResult)

  end subroutine Init_L2B_Rayleigh_MDS
    !  #]
  subroutine Print_L2B_Rayleigh_MDS(Rayleigh_MDS,prefix,error_flag)
    !  #[

    TYPE(L2B_Rayleigh_MDS_type), intent(in)  :: Rayleigh_MDS ! input
    character(len=*),            intent(in)  :: prefix       ! input
    integer,                     intent(out) :: error_flag   ! output

    call AsciiWrite_L2B_Rayleigh_MDS(Rayleigh_MDS,fileunit_stdout,&
                                     prefix,error_flag)

  end subroutine Print_L2B_Rayleigh_MDS
    !  #]
  subroutine AsciiWrite_L2B_Rayleigh_MDS(Rayleigh_MDS,fileunit,&
                                         prefix,error_flag)
    !  #[
    TYPE(L2B_Rayleigh_MDS_type), intent(in)  :: Rayleigh_MDS     ! input
    integer,                     intent(in)  :: fileunit         ! input
    character(len=*),            intent(in)  :: prefix           ! input
    integer,                     intent(out) :: error_flag       ! output

    ! local variables
    character(len=maxlen_IntAul) :: str_IntAul
    character(len=maxlen_DateTime_KVT) :: str_DateTime

    error_flag = no_error

    call SetIntAul_or_missing(Rayleigh_MDS%wind_result_id,str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%wind_result_id     = "//trim(str_IntAul)

    if (DateTimeMissing(Rayleigh_MDS%Start_of_Obs_DateTime)) then
       str_DateTime = "[missing]"
    else
       str_DateTime = &
            Construct_KVT_DateTime(Rayleigh_MDS%Start_of_Obs_DateTime)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_of_obs_datetime = "//trim(str_DateTime)

    call AsciiWrite_L2B_RaylWindResult(&
         Rayleigh_MDS%WindResult, fileunit, &
         trim(prefix)//"%WindResult",error_flag)
    IF (error_flag .ne. no_error) goto 999          

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_Rayleigh_MDS: "//&
         "error while writing to outputfile: "//&
         trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_Rayleigh_MDS
    !  #]
  subroutine Write_L2B_Rayleigh_MDS(fileunit, Rayleigh_MDS, error_flag)
    !  #[
    !integer,                     intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Rayleigh_MDS_type), intent(in)  :: Rayleigh_MDS
    integer,                     intent(out) :: error_flag

    ! local variables
    integer :: nr_of_zero_bytes

    !-----------------------------------
    ! writing the Rayleigh MDS elements
    !-----------------------------------

    error_flag = no_error

    ! wind_result_id
    call write_IntAul_to_bin_file(fileunit, &
         Rayleigh_MDS%wind_result_id, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_DateTime_to_bin_file(fileunit, &
         Rayleigh_MDS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Write_L2B_RayleighWindResult(fileunit, &
         Rayleigh_MDS%WindResult, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 5 spare bytes
    nr_of_zero_bytes = 5
    call write_SpareBytes_to_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_L2B_Rayleigh_MDS")
    return

  end subroutine Write_L2B_Rayleigh_MDS
    !  #]
  subroutine Read_L2B_Rayleigh_MDS(fileunit, Rayleigh_MDS,error_flag)
    !  #[
    !integer,                     intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Rayleigh_MDS_type), intent(out) :: Rayleigh_MDS
    integer,                     intent(out) :: error_flag

    ! local variable
    integer :: nr_of_zero_bytes

    !-----------------------------------
    ! reading the Rayleigh MDS elements
    !-----------------------------------

    error_flag = no_error

    call read_IntAul_from_bin_file(fileunit, &
         Rayleigh_MDS%wind_result_id, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_DateTime_from_bin_file(fileunit, &
         Rayleigh_MDS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Read_L2B_RayleighWindResult(fileunit, &
                          Rayleigh_MDS%WindResult, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 5 spare bytes
    nr_of_zero_bytes = 5
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_L2B_Rayleigh_MDS")
    return

  end subroutine Read_L2B_Rayleigh_MDS
    !  #]
  function Get_ByteSize_L2B_Rayleigh_MDS() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_IntAul + &
                 c_bytelen_DateTime + &
                 Get_ByteSize_L2B_RaylWindResult() + &
                 5 ! spare bytes
    ! typical size:
    ! fortran size = 8 +20 +48    = 76 bytes
    ! c       size = 4 +12 +29 +5 = 50 bytes

  end function Get_ByteSize_L2B_Rayleigh_MDS
    !  #]
  !---------------------------------------------------------------------
end module L2B_Rayleigh_MDS
