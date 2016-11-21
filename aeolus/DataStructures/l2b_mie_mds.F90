module L2B_Mie_MDS
  !  #[ Documentation
  !
  ! a module to handle the L2B Mie Measurement dataset
  ! as defined in L2BC IODD, version ...
  ! sec...., p. ..., tables ...
  !
  ! Written by J. de Kloe, KNMI 
  !            p. Poli,    Meteo-France
  ! created:   10-11-2005
  !
  ! Modifications:
  !  15-Nov-2005 J. de Kloe Original version (Copy of the Rayleigh_MDS,
  !          find and replace to change all Rayleigh strings into Mie.)
  !  24-Nov-2005 P. Poli    Added Write_L2B_Mie_MDS
  !  25-Nov-2005 P. Poli    Added Write_L2B_Mie_Profile
  !  28-Nov-2005 P. Poli    Added Write L2B_Mie_Height_Bin
  !  28-Nov-2005 P. Poli    Mie MDS as in TN2.1 v1.2 06-09-2005
  !  30-Nov-2005 P. Poli    Added Update_L2B_Mie_SummaryVars
  !  19-Dec-2005 J. de Kloe small correction in USE statements
  !  06-Jan-2006 J. de Kloe adapted to seconds of type r8_
  !  10-Jan-2006 P. Poli    Added reading routines (NOT tested yet)
  !  11-Jan-2006 J. de Kloe introduced use of the new DateTime type
  !  26-Jan-2006 P. Poli    Removed N_Obs_Max from Mie_MDS
  !  12-May-2006 D. Tan     Null use of ParKind1 module
  !  23-Feb-2007 J. de Kloe reintroduced the old AsciiWrite routines
  !                         originally written for the L2BtoTXT
  !                         branch of 15-Mar-2006
  !  02-Mar-2007 J. de Kloe adapted to IODD change, and some cleaning up
  !  12-Mar-2007 J. de Kloe updated GetByteSize routine
  !  15-Mar-2007 J. de Kloe remove use of SummaryVars
  !  23-Apr-2007 J. de Kloe phase out fillwithzero code
  !  10-Oct-2007 J. de Kloe use AsciiWrite within Print routines
  !  10-Oct-2007 J. de Kloe replaced all print statements with logmsg calls
  !  09-Jan-2008 J. de Kloe added missing checks for DateTime in 
  !                         AsciiWrite_L2B_Mie_MDS
  !  16-Jan-2008 J. de Kloe phase out integer kind i_ 
  !  19-Aug-2008 J. de Kloe adapted to allow N_Obs_Rayleigh_to_write=0
  !                         or N_Obs_Mie_to_write during the writing stage
  !  23-Feb-2010 J. de Kloe phase out Mie_Error_Quantifier
  !  24-Jan-2011 J. de Kloe replace size(Mie_MDS%Mie_Profile) by Mie_MDS%
  !                         N_Obs_Mie_Actual in AsciiWrite_L2B_Mie_MDS
  !  24-May-2011 J. de Kloe init Mie_Wind_Velocity with missing in stead
  !                         of zeros (as suggested by Blazej)
  !  01-Sep-2011 J. de Kloe more consistent use of N_range_gates constant
  !  07_sep_2011 J. de Kloe move P field to meas_map data structure
  !  13-Sep-2011 J. de Kloe change counters for meas. and obs. to IntAus
  !  14-Nov-2011 J. de Kloe change name of N_Meas in N_Meas_in_group
  !  09-Feb-2012 J. de Kloe move meas_map to l2b_mie_meas_map_ads,
  !                         remove profile definition from this dataset, and
  !                         rename Mie_Height_Bin_type to L2B_MieWindResult_type
  !  16-Feb-2012 J. de kloe simplify Get_ByteSize* functions
  !  01-Mar-2012 J. de Kloe clean-up use of logical1 from DirectBinaryIO
  !  05-Mar-2012 J. de Kloe added new N_Meas_in_class field
  !  03-Mar-2014 J. de Kloe move to buffering file IO for binary files
  !  20-Jan-2016 J. de Kloe add REALABSACC around the integration_length print
  ! 
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type
  USE EE_CFI_Datatypes, only: &
       IntAuc, maxlen_IntAuc, SetIntAuc_or_missing, c_bytelen_IntAuc, &
       IntAc,  &
       IntAs,  maxlen_IntAs,  SetIntAs_or_missing,  c_bytelen_IntAs,  &
       IntAus, maxlen_IntAus, SetIntAus_or_missing, c_bytelen_IntAus, &
       IntAul, maxlen_IntAul, SetIntAul_or_missing, c_bytelen_IntAul, &
       IntAl, missing_indicator_IntAs, missing_indicator_IntAul, &
       c_bytelen_Bool,   &
       DateTimeType,Construct_KVT_DateTime, DateTimeMissing, &
       InitDateTime, maxlen_DateTime_KVT, c_bytelen_DateTime, &
       write_DateTime_to_bin_file, read_DateTime_from_bin_file, &
       write_IntAuc_to_bin_file, read_IntAuc_from_bin_file, &
       write_IntAs_to_bin_file,  read_IntAs_from_bin_file,  &
       write_IntAus_to_bin_file, read_IntAus_from_bin_file, &
       write_IntAul_to_bin_file, read_IntAul_from_bin_file, &
       write_IntAl_to_bin_file,  read_IntAl_from_bin_file,  &
       write_SpareBytes_to_bin_file,   read_SpareBytes_from_bin_file, &
       write_Boolean_to_bin_file, read_Boolean_from_bin_file
  USE L2B_parameters, only: Obs_Type_undefined, Obs_Type_cloudy_returns, &
                            Obs_Type_clear_returns, GetObsTypeText
  USE LunManager, only: fileunit_stdout
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
                          error_writing_file
  USE Logging, only: Init_Logging, logmsg, &
                     log_debug,log_info,log_progress,log_warn,log_error
  USE AeolusConstants, only: N_range_gates
  !  #]
  !  #[ type definitions

  implicit none

  TYPE L2B_MieWindResult_type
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
     ! valid or not? Details on the reasons why a result is invalid
     ! can be found in the l2b_wind_pcd_ads dataset
     logical         :: Validity_Flag        ! .true. = valid = 1
     integer(IntAs)  :: Mie_Wind_Velocity    ! [cm/s]
     ! phased out (moved to l2b_wind_pcd_ads):
     ! integer(IntAus) :: Mie_Error_Quantifier ! [cm/s]
     integer(IntAul) :: Integration_Length   ! [m]
     integer(IntAus) :: N_Meas_in_class
     !
     ! 2 spare bytes
     !
  END TYPE L2B_MieWindResult_type
     !  #]

  TYPE L2B_Mie_MDS_type 
     !  #[
     ! unique L2B wind result id for this L2B file
     integer(IntAul) :: wind_result_id
     !
     ! we have a requirement to have this field in each DSR!
     type(DateTimeType) :: Start_of_Obs_DateTime ! UTC
     !
     ! POSSIBLE TODO: add Geolocation_Bin_type and Mie_Processing_QC_Type here
     !
     TYPE(L2B_MieWindResult_type) :: WindResult
     !
     ! 5 spare bytes
     !
  END TYPE L2B_Mie_MDS_type
     !  #]

  !  #]
contains
  !---------------------------------------------------------------------
  subroutine Init_L2B_MieWindResult(MieWindResult)
    !  #[
    TYPE(L2B_MieWindResult_type), intent(out) :: MieWindResult

    MieWindResult%which_range_bin      = 0
    MieWindResult%observation_type     = Obs_Type_undefined

    MieWindResult%Validity_Flag        =.false.
    MieWindResult%Mie_Wind_Velocity    = missing_indicator_IntAs
    !MieWindResult%Mie_Error_Quantifier = 0
    MieWindResult%Integration_Length   = missing_indicator_IntAul
    MieWindResult%N_Meas_in_class      = 0

  end subroutine Init_L2B_MieWindResult
    !  #]
  subroutine Print_L2B_MieWindResult(MieWindResult, prefix, error_flag)
    !  #[
    TYPE(L2B_MieWindResult_type), intent(in)  :: MieWindResult ! input
    character(len=*),             intent(in)  :: prefix        ! input
    integer,                      intent(out) :: error_flag    ! output

    call AsciiWrite_L2B_MieWindResult(MieWindResult, fileunit_stdout, prefix,&
                                      error_flag)

  end subroutine Print_L2B_MieWindResult
    !  #]
  subroutine AsciiWrite_L2B_MieWindResult(MieWindResult, fileunit, prefix,&
                                          error_flag)
    !  #[
    TYPE(L2B_MieWindResult_type), intent(in)  :: MieWindResult ! input
    integer,                      intent(in)  :: fileunit      ! input
    character(len=*),             intent(in)  :: prefix        ! input
    integer,                      intent(out) :: error_flag    ! output

    ! local variables
    character(len=maxlen_IntAs)  :: str_IntAs
    character(len=maxlen_IntAus) :: str_IntAus
    character(len=maxlen_IntAuc) :: str_IntAuc
    character(len=maxlen_IntAul) :: str_IntAul
    character(len=10)            :: str_Valid
    character(len=256)           :: ObsTypeText

    error_flag = no_error

    call SetIntAuc_or_missing(MieWindResult%which_range_bin,&
                              str_IntAuc,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%which_range_bin    = "//trim(str_IntAuc)

    ObsTypeText = GetObsTypeText(int(MieWindResult%observation_type))
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%observation_type   = "//trim(ObsTypeText)

    if (MieWindResult%Validity_Flag) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Validity_Flag      = "//trim(str_Valid)

    call SetIntAs_or_missing(MieWindResult%Mie_Wind_Velocity,&
                  str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Wind_Velocity  = "//trim(str_IntAs)//&
         " [cm/s]"

    !call SetIntAus(MieWindResult%Mie_Error_Quantifier,&
    !              str_IntAus,error_flag)
    !if (error_flag .ne. no_error) return
    !write(fileunit,"(a)",err=999) &
    !     trim(prefix)//"%Mie_Error_Quantifier = "//trim(str_IntAus)//&
    !     " [cm/s]"

    call SetIntAul_or_missing(MieWindResult%Integration_Length,&
                  str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) 'REALABSACC(1.1)'
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Integration_Length = "//trim(str_IntAul)//&
         " [m]"
    write(fileunit,"(a)",err=999) 'ENDREALABSACC'

    call SetIntAus_or_missing(MieWindResult%N_Meas_in_class,&
                  str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%N_Meas_in_class = "//trim(str_IntAus)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_MieWindResult: "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_MieWindResult
    !  #]
  subroutine Write_L2B_MieWindResult(fileunit, MieWindResult, error_flag)
    !  #[
    !integer,                      intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_MieWindResult_type), intent(in)  :: MieWindResult
    integer,                      intent(out) :: error_flag

    ! local variables
    integer :: nr_of_zero_bytes

    error_flag = no_error

    call write_IntAuc_to_bin_file(fileunit, &
         MieWindResult%which_range_bin, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_IntAuc_to_bin_file(fileunit, &
         MieWindResult%observation_type,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_Boolean_to_bin_file(fileunit, &
         MieWindResult%Validity_Flag, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_IntAs_to_bin_file(fileunit, &
         MieWindResult%Mie_Wind_Velocity, error_flag)
    IF (error_flag .ne. no_error) goto 998

    !call write_IntAus_to_bin_file(fileunit, &
    !     MieWindResult%Mie_Error_Quantifier, error_flag)
    !IF (error_flag .ne. no_error) goto 998

    call write_IntAul_to_bin_file(fileunit, &
         MieWindResult%Integration_Length, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_IntAus_to_bin_file(fileunit, &
         MieWindResult%N_Meas_in_class, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 2 spare bytes
    nr_of_zero_bytes = 2
    call write_SpareBytes_to_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_L2B_MieWindResult")
    return

  end subroutine Write_L2B_MieWindResult
    !  #]
  subroutine Read_L2B_MieWindResult(fileunit, MieWindResult, error_flag)
    !  #[
    !integer,                      intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_MieWindResult_type), intent(inout) :: MieWindResult
    integer,                      intent(out)   :: error_flag

    ! local variables
    integer :: nr_of_zero_bytes
    
    error_flag = no_error

    call read_IntAuc_from_bin_file(fileunit, &
         MieWindResult%which_range_bin, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAuc_from_bin_file(fileunit,&
         MieWindResult%observation_type,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_Boolean_from_bin_file(fileunit, &
         MieWindResult%Validity_Flag, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAs_from_bin_file(fileunit, &
         MieWindResult%Mie_Wind_Velocity, error_flag)
    IF (error_flag .ne. no_error) goto 998

    !call read_IntAus_from_bin_file(fileunit, &
    !     MieWindResult%Mie_Error_Quantifier, error_flag)
    !IF (error_flag .ne. no_error) goto 998

    call read_IntAul_from_bin_file(fileunit, &
         MieWindResult%Integration_Length, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAus_from_bin_file(fileunit, &
         MieWindResult%N_Meas_in_class, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 2 spare bytes
    nr_of_zero_bytes = 2
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_L2B_MieWindResult")
    return

  end subroutine Read_L2B_MieWindResult
  !  #]
  function Get_ByteSize_L2B_MieWindResult() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 2*c_bytelen_IntAuc + &
                 1*c_bytelen_Bool   + &
                 1*c_bytelen_IntAs  + &
                 1*c_bytelen_IntAul + &
                 1*c_bytelen_IntAus + &
                 2 ! 2 spare bytes

    ! typical sizes
    ! memory size = 2+2+4+2+8+4   = 22 bytes
    ! file   size = 1+1+1+2+4+2+2 = 13 bytes

  end function Get_ByteSize_L2B_MieWindResult
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_L2B_Mie_MDS(Mie_MDS)
    !  #[
    TYPE(L2B_Mie_MDS_type), intent(out) :: Mie_MDS        ! output

    Mie_MDS%wind_result_id = 0
    call InitDateTime(Mie_MDS%Start_of_Obs_DateTime)
    call Init_L2B_MieWindResult(Mie_MDS%WindResult)

  end subroutine Init_L2B_Mie_MDS
    !  #]
  subroutine Print_L2B_Mie_MDS(Mie_MDS,prefix,error_flag)
    !  #[
    TYPE(L2B_Mie_MDS_type), intent(in)  :: Mie_MDS    ! input
    character(len=*),       intent(in)  :: prefix     ! input
    integer,                intent(out) :: error_flag ! output

    call AsciiWrite_L2B_Mie_MDS(Mie_MDS,fileunit_stdout,prefix,error_flag)

  end subroutine Print_L2B_Mie_MDS
    !  #]
  subroutine AsciiWrite_L2B_Mie_MDS(Mie_MDS,fileunit,prefix,error_flag)
    !  #[
    TYPE(L2B_Mie_MDS_type), intent(in)  :: Mie_MDS    ! input
    integer,                intent(in)  :: fileunit   ! input
    character(len=*),       intent(in)  :: prefix     ! input
    integer,                intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_IntAul) :: str_IntAul
    character(len=maxlen_DateTime_KVT) :: str_DateTime

    error_flag = no_error

    call SetIntAul_or_missing(Mie_MDS%wind_result_id,str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%wind_result_id     = "//trim(str_IntAul)

    if (DateTimeMissing(Mie_MDS%Start_of_Obs_DateTime)) then
       str_DateTime = "[missing]"
    else
       str_DateTime = &
            Construct_KVT_DateTime(Mie_MDS%Start_of_Obs_DateTime)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_of_obs_datetime = "//trim(str_DateTime)

    call AsciiWrite_L2B_MieWindResult(Mie_MDS%WindResult, fileunit, &
         trim(prefix)//"%WindResult", error_flag)
    IF (error_flag .ne. no_error) goto 999          

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_Mie_MDS: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_Mie_MDS
    !  #]
  subroutine Write_L2B_Mie_MDS(fileunit, Mie_MDS, error_flag)
    !  #[
    !integer,                intent(in)  :: fileunit   ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Mie_MDS_type), intent(in)  :: Mie_MDS    ! input
    integer,                intent(out) :: error_flag ! output

    ! local variables
    integer :: nr_of_zero_bytes

    error_flag = no_error

    call write_IntAul_to_bin_file(fileunit, &
         Mie_MDS%wind_result_id, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_DateTime_to_bin_file(fileunit, &
         Mie_MDS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Write_L2B_MieWindResult(fileunit,Mie_MDS%WindResult,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 5 spare bytes
    nr_of_zero_bytes = 5
    call write_SpareBytes_to_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_L2B_Mie_MDS")
    return

  end subroutine Write_L2B_Mie_MDS
    !  #]
  subroutine Read_L2B_Mie_MDS(fileunit,Mie_MDS,error_flag)
    !  #[
    !integer,                intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Mie_MDS_type), intent(out) :: Mie_MDS
    integer,                intent(out) :: error_flag

    ! local variables
    integer :: nr_of_zero_bytes

    error_flag = no_error

    call read_IntAul_from_bin_file(fileunit, &
         Mie_MDS%wind_result_id, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_DateTime_from_bin_file(fileunit, &
         Mie_MDS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Read_L2B_MieWindResult(fileunit,Mie_MDS%WindResult,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 5 spare bytes
    nr_of_zero_bytes = 5
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_L2B_Mie_MDS")
    return

  end subroutine Read_L2B_Mie_MDS
    !  #]
  function Get_ByteSize_L2B_Mie_MDS() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result
    
    c_bytesize = c_bytelen_IntAul + &
                 c_bytelen_DateTime + &
                 Get_ByteSize_L2B_MieWindResult() + &
                 5 ! spare bytes

    ! typical sizes:
    ! memory size = 8 +20 +22    = 50 bytes
    ! file   size = 4 +12 +13 +5 = 34 bytes

    return

  end function Get_ByteSize_L2B_Mie_MDS
    !  #]
  !---------------------------------------------------------------------
end module L2B_Mie_MDS
