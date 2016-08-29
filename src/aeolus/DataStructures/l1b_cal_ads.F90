module L1B_Cal_ADS
  !  #[ Documentation
  !
  !     a module to handle the Calibration Annotated dataset
  !
  !     See DLR IODD AE.TN.DLR.IODD-L1B.231105
  !
  !     Written by P. Poli, Meteo France
  !     created:     17-02-2006
  !
  ! Modifications:
  !  28-Mar-2006 P. Poli    Upgrade to DLR IODD AE.TN.DLR.APM-L1B.150206
  !  12-May-2006 D. Tan     Null use of ParKind1 module
  !  03-Nov-2006 P. Poli    upgrade to L1BP v1.04 ;
  !                         moved and cleaned-up reading part
  !  16-Jan-2008 J. de Kloe phase out integer kind i_ 
  !  23-Oct-2008 J. de Kloe general cleanup, addition of AsciiWrite,
  !                         GetByteSize and Write routines
  !  31-Oct-2008 J. de Kloe adjust stringlength in 
  !                         AsciiWrite_Freq_Step_Data_Stat() to prevent
  !                         printing uninitialised characters in the 
  !                         AsciiWrite result
  !  06-Jan-2009 J. de Kloe make some default int (which may be 8 bytes)
  !                         to 4 byte int conversions explicit
  !  19-Feb-2009 J. de Kloe make 2 integer constants IntAl type to prevent
  !                         implicit conversion warnings with g95
  !  20-Jul-2010 J. de Kloe changed all print statements into calls
  !                         to logmsg()
  !  18-Nov-2010 J. de Kloe updated IODD referencing in comments
  !  24-Mar-2011 J. de Kloe adapt to changed datasetdescriptor interface
  !  06-Apr-2011 J. de Kloe reordered some parameter lists to make them more
  !                         consistent with the other datasets
  !  12-Apr-2011 J. de Kloe bugfix in 2 AsciiWrite routines
  !  16-May-2011 J. de Kloe added several missing REALACC commands
  !  03-Nov-2011 J. de Kloe adapted to L1B v6.00
  !  16-Feb-2012 J. de kloe simplify Get_ByteSize* functions
  !  14-Mar-2012 J. de Kloe bugfix in GetByteSize_L1B_Cal_ADS
  !  20-Jun-2012 J. de Kloe make freq. step results more flexible
  !  15-Jan-2014 J. de Kloe adapted to L1B v6.02
  !  06-Mar-2014 J. de Kloe move to buffering file IO for binary files
  !  23-Feb-2015 M. Rennie  apdated to L1B v6.04
  !  02-Mar-2015 J. de Kloe fix usage of REALACC commands
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Numerics, only: i8_, real2txt
  USE DataSetDescriptor, only: DSD_type, get_start_of_dsr, get_end_of_dsr
  USE EE_CFI_Datatypes, &
       only: DateTimeType,Construct_KVT_DateTime, InitDateTime,  &
             read_Boolean_from_bin_file,  write_Boolean_to_bin_file, &
             read_IntAus_from_bin_file,   write_IntAus_to_bin_file, &
             read_IntAl_from_bin_file,    write_IntAl_to_bin_file, &
             read_IntAul_from_bin_file,   write_IntAul_to_bin_file, &
             read_FAdoxy_from_bin_file,   write_FAdoxy_to_bin_file, &
             read_DateTime_from_bin_file, write_DateTime_to_bin_file, &
             IntAus, missing_indicator_IntAus, SetIntAus_or_Missing, missing_IntAus, &
             IntAl,  missing_indicator_IntAl,  SetIntAl_or_Missing, missing_IntAl, &
             IntAul, missing_indicator_IntAul, SetIntAul_or_Missing, missing_IntAul, &
             FAdoxy, missing_indicator_FAdoxy, SetFAdoFull_or_Missing, &
             c_bytelen_Bool,  &
             c_bytelen_IntAus,   maxlen_IntAus, &
             c_bytelen_IntAl,    maxlen_IntAl, &
             c_bytelen_IntAul,   maxlen_IntAul, &
             c_bytelen_FAdoxy,   maxlen_FAdoxy_full, &
             c_bytelen_DateTime, maxlen_DateTime_KVT

  USE DirectBinaryIO, only: SetFilePointer, AdvanceFilePointer, &
       DirectBinaryIO_fileunit_type
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
                          error_reading_file, error_writing_file
  USE Logging, only: Init_Logging, logmsg, &
                     log_debug,log_info,log_progress,log_warn,log_error
  USE LunManager, only: fileunit_stdout
  !  #]
  !  #[ type definitions

  implicit none

  ! Convention:
  ! types mentioned in the IODD containing ONLY a single element
  ! of one subtype (FAdoxy, Int*, TYPE(*) ) are replaced by
  ! using just one element of this subtype (which simplifies the code a lot)

  ! the following datatypes are identical for the Rayleigh and Mie channel
  ! only the names differ, so it should be possible to use common code for them
  ! however, since they might start to differ in the future, the same
  ! code is added twice in this module

  TYPE Ref_Pulse_Calib_Valid_type ! see L1B IODD v4.02, sec. 6.3.6, table 6-46
     !  #[
     logical :: Mean_Sensitivity_Valid
     logical :: Error_Resp_Stdev_Valid
     logical :: Zero_Freq_Resp_Valid
     logical :: Data_Monotonic
  END TYPE Ref_Pulse_Calib_Valid_type
     !  #]

  TYPE Meas_Calib_Valid_type ! see L1B IODD v4.02, sec. 6.3.6, table 6-45
     !  #[
     logical :: Mean_Sensitivity_Valid
     logical :: Error_Resp_Stdev_Valid
     logical :: Zero_Freq_Resp_Valid
     logical :: Data_Monotonic
  END TYPE Meas_Calib_Valid_type
     !  #]

  TYPE Rayl_Ref_Pulse_Resp_Calib_type ! see L1B IODD v4.02, sec. 6.3.6, table 6-44
     !  #[
     real(FAdoxy)    :: Ref_Pulse_Mean_Sensitivity    ! [PixelIndex/GHz]
     real(FAdoxy)    :: Ref_Pulse_Zero_Freq           ! [PixelIndex]
     real(FAdoxy)    :: Ref_Pulse_Err_Rayl_Resp_Stdev ! [a.u.]
     real(FAdoxy)    :: Ref_Pulse_Offset_Frequency    ! [GHz]
     ! NOTE: this one is not properly defined in the IODD
     ! but according to the file:
     ! L1bP_Source_6.02/aeolus/common/PFR/src/PFR_AuxCalRRCDSR.hh
     ! it has datatype std::vector<double>
     ! so I guess this is an array of FAdoxy type.
     ! The IODD gives a total size of 48 bytes, so I assume
     ! it has a fixed length of 6 for now.
     real(FAdoxy), dimension(6) :: Ref_Pulse_Error_Fit_Coeff
  END TYPE Rayl_Ref_Pulse_Resp_Calib_type
     !  #]

  TYPE Mie_Ref_Pulse_Resp_Calib_type ! see L1B IODD v4.02, sec. 6.3.6, table 6-43
     !  #[
     real(FAdoxy)    :: Ref_Pulse_Mean_Sensitivity   ! [PixelIndex/GHz]
     real(FAdoxy)    :: Ref_Pulse_Zero_Freq          ! [PixelIndex]
     real(FAdoxy)    :: Ref_Pulse_Err_Mie_Resp_Stdev ! [a.u.]
     real(FAdoxy)    :: Ref_Pulse_Offset_Frequency   ! [GHz]
  END TYPE Mie_Ref_Pulse_Resp_Calib_type
     !  #]

  TYPE Rayl_Grnd_Meas_Resp_Calib_type ! see L1B IODD v4.02, sec. 6.3.6, table 6-42
     !  #[
     !               1234567890123456789012345678901 
     real(FAdoxy) :: Ground_Meas_Mean_Sensitivity    ! [PixelIndex/GHz]
     real(FAdoxy) :: Ground_Meas_Zero_Freq           ! [PixelIndex]
     real(FAdoxy) :: Ground_MeasError_RaylResp_StdDv ! [a.u.]
     real(FAdoxy) :: Ground_Meas_Offset_Frequency    ! [GHz]
     ! NOTE: this one is not properly defined in the IODD
     ! but according to the file:
     ! L1bP_Source_6.02/aeolus/common/PFR/src/PFR_AuxCalRRCDSR.hh
     ! it has datatype std::vector<double>
     ! so I guess this is an array of FAdoxy type.
     ! The IODD gives a total size of 48 bytes, so I assume
     ! it has a fixed length of 6 for now.
     real(FAdoxy), dimension(6) :: Ground_Meas_Error_Fit_Coeff
  END type Rayl_Grnd_Meas_Resp_Calib_type
     !  #]

  TYPE Rayl_Meas_Resp_Calib_type ! see L1B IODD v4.02, sec. 6.3.6, table 6-41
     !  #[
     real(FAdoxy)    :: Meas_Mean_Sensitivity    ! [PixelIndex/GHz]
     real(FAdoxy)    :: Meas_Zero_Freq           ! [PixelIndex]
     real(FAdoxy)    :: Meas_Err_Rayl_Resp_Stdev ! [a.u.]
     real(FAdoxy)    :: Meas_Offset_Frequency    ! [GHz]
     ! NOTE: this one is not properly defined in the IODD
     ! but according to the file:
     ! L1bP_Source_6.02/aeolus/common/PFR/src/PFR_AuxCalRRCDSR.hh
     ! it has datatype std::vector<double>
     ! so I guess this is an array of FAdoxy type.
     ! The IODD gives a total size of 48 bytes, so I assume
     ! it has a fixed length of 6 for now.
     real(FAdoxy), dimension(6) :: Meas_Error_Fit_Coeff
  END TYPE Rayl_Meas_Resp_Calib_type
     !  #]

  TYPE Mie_Meas_Resp_Calib_type ! see L1B IODD v4.02, sec. 6.3.6, table 6-40
     !  #[
     real(FAdoxy)    :: Meas_Mean_Sensitivity   ! [PixelIndex/GHz]
     real(FAdoxy)    :: Meas_Zero_Freq          ! [PixelIndex]
     real(FAdoxy)    :: Meas_Err_Mie_Resp_Stdev ! [a.u.]
     real(FAdoxy)    :: Meas_Offset_Frequency   ! [GHz]
  END TYPE Mie_Meas_Resp_Calib_type
     !  #]

  TYPE Rayl_Freq_Step_Data_Stat_type ! see L1B IODD v4.02, sec. 6.3.6, table 6-39
     !  #[

     integer(IntAl) :: Num_Valid_Meas
     integer(IntAl) :: Num_Meas_Usable
     integer(IntAl) :: Num_Measurements_Valid_Ground
     integer(IntAl) :: Num_Ref_Pulse_Usable
     integer(IntAl) :: Num_Meas_Freq_Unlock
     integer(IntAl) :: Num_Ref_Pulse_Freq_Unlock
     integer(IntAl) :: Num_Sat_Not_On_Target_Meas
     integer(IntAl) :: Num_Corrupt_Meas
     integer(IntAl) :: Num_Corrupt_Ref_Pulse
  END TYPE Rayl_Freq_Step_Data_Stat_type

     !  #]

  TYPE Mie_Freq_Step_Data_Stat_type ! see L1B IODD v4.02, sec. 6.3.6, table 6-38
     !  #[
     integer(IntAl) :: Num_Valid_Meas
     integer(IntAl) :: Num_Meas_Usable
     integer(IntAl) :: Num_Ref_Pulse_Usable
     integer(IntAl) :: Num_Meas_Freq_Unlock
     integer(IntAl) :: Num_Ref_Pulse_Freq_Unlock
     integer(IntAl) :: Num_Sat_Not_On_Target_Meas
     integer(IntAl) :: Num_Corrupt_Meas
     integer(IntAl) :: Num_Corrupt_Ref_Pulse
  END TYPE Mie_Freq_Step_Data_Stat_type
     !  #]

  TYPE Rayl_Freq_Step_Res_type ! see L1B IODD v4.02, sec. 6.3.6, table 6-37
     !  #[
     real(FAdoxy) :: Freq_Offset             ! [GHz]
     logical      :: Freq_Valid
     logical      :: Ground_Freq_Valid
     logical      :: Meas_Resp_Valid
     logical      :: Ground_Meas_Resp_Valid
     logical      :: Ref_Pulse_Resp_Valid
     real(FAdoxy) :: Meas_Resp               ! [PixelIndex]
     real(FAdoxy) :: Meas_Err_Rayl_Resp      ! [PixelIndex]
     real(FAdoxy) :: Ground_Meas_Response    ! [PixelIndex]
     real(FAdoxy) :: Ground_Meas_Err_Rayl_Resp ! [PixelIndex]
     real(FAdoxy) :: Ref_Pulse_Resp          ! [PixelIndex]
     real(FAdoxy) :: Ref_Pulse_Err_Rayl_Resp ! [PixelIndex]
     type(Rayl_Freq_Step_Data_Stat_type) :: Rayl_Freq_Step_Data_Stat ! see table 6-39
  END TYPE Rayl_Freq_Step_Res_type
     !  #]

  TYPE Mie_Freq_Step_Res_type ! see L1B IODD v4.02, sec. 6.3.6, table 6-36
     !  #[
     real(FAdoxy) :: Freq_Offset            ! [GHz]
     logical      :: Freq_Valid
     logical      :: Meas_Resp_Valid
     logical      :: Ref_Pulse_Resp_Valid
     real(FAdoxy) :: Meas_Resp              ! [PixelIndex]
     real(FAdoxy) :: Meas_Err_Mie_Resp      ! [PixelIndex]
     real(FAdoxy) :: Ref_Pulse_Resp         ! [PixelIndex]
     real(FAdoxy) :: Ref_Pulse_Err_Mie_Resp ! [PixelIndex]
     type(Mie_Freq_Step_Data_Stat_type) :: Mie_Freq_Step_Data_Stat ! see table 6-38
  END TYPE Mie_Freq_Step_Res_type
     !  #]

  ! increased from 40 to 60 with L1B v6.00
  integer, parameter :: maxnumRRCFreqSteps = 60

  TYPE Rayl_Resp_Calib_Data_type ! see L1B IODD v4.02, sec. 6.3.6, table 6-35
     !  #[
     logical                              :: Calib_Valid
     logical                              :: Ground_Calibration_Valid
     integer(IntAus)                      :: Num_Rayleigh_Results
     integer(IntAus)                      :: Num_Rayleigh_Ground_Results
     type(Rayl_Freq_Step_Res_type), &
          dimension(:), pointer           :: Rayl_Freq_Step_Res        ! see table 6-37
     integer(IntAus)                      :: Num_Fit_Coefficients
     type(Rayl_Meas_Resp_Calib_type)      :: Rayl_Meas_Resp_Calib      ! see table 6-41
     type(Rayl_Grnd_Meas_Resp_Calib_type) :: Rayl_Grnd_Meas_Resp_Calib ! see table 6-42
     type(Rayl_Ref_Pulse_Resp_Calib_type) :: Rayl_Ref_Pulse_Resp_Calib ! see table 6-44
     type(Meas_Calib_Valid_type)          :: Meas_Calib_Valid          ! see table 6-45
     type(Meas_Calib_Valid_type)          :: Ground_Meas_Calib_Valid   ! see table 6-45
     type(Ref_Pulse_Calib_Valid_type)     :: Ref_Pulse_Calib_Valid     ! see table 6-46
  END TYPE Rayl_Resp_Calib_Data_type
     !  #]

  ! increased from 40 to 60 with L1B v6.00
  integer, parameter :: maxnumMRCFreqSteps = 60

  TYPE Mie_Resp_Calib_Data_type ! see L1B IODD v4.02, sec. 6.3.6, table 6-34
     !  #[
     logical                             :: Calib_Valid
     integer(IntAus)                     :: Num_Mie_Results
     type(Mie_Freq_Step_Res_type), &
          dimension(:), pointer          :: Mie_Freq_Step_Res         ! see table 6-36
     type(Mie_Meas_Resp_Calib_type)      :: Mie_Meas_Resp_Calib       ! see table 6-40
     type(Mie_Ref_Pulse_Resp_Calib_type) :: Mie_Ref_Pulse_Resp_Calib  ! see table 6-43
     type(Meas_Calib_Valid_type)         :: Meas_Calib_Valid          ! see table 6-45
     type(Ref_Pulse_Calib_Valid_type)    :: Ref_Pulse_Calib_Valid     ! see table 6-46
  END TYPE Mie_Resp_Calib_Data_type
     !  #]

  TYPE Err_Quant_type ! see L1B IODD v4.02, sec. 6.3.6, table 6-30
     !  #[
     real(FAdoxy) :: Mie_Err_Quant_K1
     real(FAdoxy) :: Mie_Err_Quant_K2
     real(FAdoxy) :: Mie_Err_Quant_K3
     real(FAdoxy) :: Rayl_Err_Quant_Ka2
     real(FAdoxy) :: Rayl_Err_Quant_Ka3
     real(FAdoxy) :: Rayl_Err_Quant_Kb2
     real(FAdoxy) :: Rayl_Err_Quant_Kb3
  END TYPE Err_Quant_type
     !  #]

  ! this is required because the structure found in the file cannot hold more
  ! than 1024 elements
  integer, parameter :: max_nr_of_harmonic_bias_coeff = 1024

  TYPE Sat_Char_Data_type ! see L1B IODD v4.04, sec. 6.3.6, table 6-45
     !  #[
     real(FAdoxy)                    :: Laser_Wavelength ! [nm]
     type(Err_Quant_type)            :: Err_Quant ! see table 6-30
     real(FAdoxy), dimension(1:16)   :: Tripod_Obscur_Corr ! see table 6-31
     real(FAdoxy)                    :: Radiometric_Gain_Mie ! [LSB/electron]
     real(FAdoxy)                    :: Radiometric_Gain_Rayleigh ! [LSB/electron]
     real(FAdoxy)                    :: Mie_Time_In_Memory_Zone ! [s]
     real(FAdoxy)                    :: Rayleigh_Time_In_Memory_Zone ! [s]
  END TYPE Sat_Char_Data_type
     !  #]

  TYPE HBE_Char_Data_type ! see L1B IODD v4.04, sec. 6.3.6, table 6-46
     !  #[
     integer(IntAul)                 :: NF_Order
     real(FAdoxy), dimension(:), &
          pointer :: Mie_harmonic_bias_coeff_A  ! see table 6-32
     real(FAdoxy), dimension(:), &
          pointer :: Mie_harmonic_bias_coeff_B  ! see table 6-33
     real(FAdoxy), dimension(:), &
          pointer :: Rayl_harmonic_bias_coeff_A ! see table 6-32
     real(FAdoxy), dimension(:), &
          pointer :: Rayl_harmonic_bias_coeff_B ! see table 6-33
  END TYPE HBE_Char_Data_type
     !  #]

  TYPE RDB_Char_Data_type ! see L1B IODD v4.04, sec. 6.3.6, table 6-47
     !  #[
     real(FAdoxy)                    :: Rayleigh_Slope_OffNadir ! [MHz/km]
     real(FAdoxy)                    :: Mie_Slope_OffNadir      ! [MHz/km] 
     real(FAdoxy)                    :: Rayleigh_Slope_Nadir    ! [MHz/km]
     real(FAdoxy)                    :: Mie_Slope_Nadir         ! [MHz/km]
     real(FAdoxy)                    :: Zero_Reference_Range_OffNadir ! [km]
     real(FAdoxy)                    :: Zero_Reference_Range_Nadir    ! [km]
  END TYPE RDB_Char_Data_type
     !  #]

  TYPE L1B_Char_Data_type ! see L1B IODD v4.04, sec. 6.3.6, table 6-44
     !  #[
     type(Sat_Char_Data_type)        :: Sat_Char_Data        ! see table 6-45
     type(HBE_Char_Data_type)        :: HBE_Char_Data        ! see table 6-46
     type(RDB_Char_Data_type)        :: RDB_Char_Data        ! see table 6-47
     type(Mie_Resp_Calib_Data_type)  :: Mie_Resp_Calib_Data  ! see table 6-??
     type(Rayl_Resp_Calib_Data_type) :: Rayl_Resp_Calib_Data ! see table 6-??
  END TYPE L1B_Char_Data_type
     !  #]

  TYPE L1B_Cal_ADS_type ! see L1B IODD v4.02, sec. 6.3.6, table 6-27
     !  #[
     type(DateTimeType) :: MRC_First_Start_of_Obs_DateTime
     type(DateTimeType) :: MRC_Last_Start_of_Obs_DateTime
     type(DateTimeType) :: RRC_First_Start_of_Obs_DateTime
     type(DateTimeType) :: RRC_Last_Start_of_Obs_DateTime
     type(L1B_Char_Data_type) :: L1B_Char_Data
  END TYPE L1B_Cal_ADS_type
     !  #]

  !  #]
contains
  !---------------------------------------------------------------------
  subroutine Init_Ref_Pulse_Calib_Valid(Ref_Pulse_Calib_Valid)
    !  #[
    TYPE(Ref_Pulse_Calib_Valid_type), intent(out) :: Ref_Pulse_Calib_Valid
    
    Ref_Pulse_Calib_Valid%Mean_Sensitivity_Valid = .FALSE.
    Ref_Pulse_Calib_Valid%Error_Resp_Stdev_Valid = .FALSE.
    Ref_Pulse_Calib_Valid%Zero_Freq_Resp_Valid   = .FALSE.
    Ref_Pulse_Calib_Valid%Data_Monotonic         = .FALSE.

  end subroutine Init_Ref_Pulse_Calib_Valid
    !  #]
  subroutine Print_Ref_Pulse_Calib_Valid(Ref_Pulse_Calib_Valid, &
                                         prefix,error_flag)
    !  #[
    TYPE(Ref_Pulse_Calib_Valid_type), &
                      intent(in)  :: Ref_Pulse_Calib_Valid ! input
    character(len=*), intent(in)  :: prefix                ! input
    integer,          intent(out) :: error_flag            ! output

    call AsciiWrite_Ref_Pulse_Cal_Valid(Ref_Pulse_Calib_Valid, &
                                        fileunit_stdout, prefix, error_flag)

  end subroutine Print_Ref_Pulse_Calib_Valid
    !  #]
  subroutine AsciiWrite_Ref_Pulse_Cal_Valid(Ref_Pulse_Calib_Valid, &
                                            fileunit, prefix, error_flag)
    !  #[
    TYPE(Ref_Pulse_Calib_Valid_type), &
                      intent(in)  :: Ref_Pulse_Calib_Valid ! input
    integer,          intent(in)  :: fileunit              ! input
    character(len=*), intent(in)  :: prefix                ! input
    integer,          intent(out) :: error_flag            ! output

    ! local variables
    character(len=10) :: str_Valid, str_Bool

    error_flag = no_error

    if (Ref_Pulse_Calib_Valid%Mean_Sensitivity_Valid) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mean_Sensitivity_Valid = "//trim(str_Valid)

    if (Ref_Pulse_Calib_Valid%Error_Resp_Stdev_Valid) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Error_Resp_Stdev_Valid = "//trim(str_Valid)

    if (Ref_Pulse_Calib_Valid%Zero_Freq_Resp_Valid) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Zero_Freq_Resp_Valid   = "//trim(str_Valid)

    if (Ref_Pulse_Calib_Valid%Data_Monotonic) then
       str_Bool = "True"
    else
       str_Bool = "False"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Data_Monotonic         = "//trim(str_Bool)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Ref_Pulse_Calib_Valid: "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Ref_Pulse_Cal_Valid
    !  #]
  subroutine Read_Ref_Pulse_Calib_Valid(Ref_Pulse_Calib_Valid, &
                                        fileunit, error_flag)
    !  #[
    TYPE(Ref_Pulse_Calib_Valid_type), &
             intent(out) :: Ref_Pulse_Calib_Valid ! output
    !integer, intent(in)  :: fileunit              ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag            ! output

    ! local variable
    logical :: value_logical

    error_flag = no_error

    ! Mean_Sensitivity_Valid
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Ref_Pulse_Calib_Valid%Mean_Sensitivity_Valid = value_logical

    ! Error_Response_Std_Dev_Valid
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Ref_Pulse_Calib_Valid%Error_Resp_Stdev_Valid = value_logical

    ! Zero_Freq_Response_Valid
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Ref_Pulse_Calib_Valid%Zero_Freq_Resp_Valid = value_logical

    ! Data_Monotonic
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Ref_Pulse_Calib_Valid%Data_Monotonic = value_logical

  end subroutine Read_Ref_Pulse_Calib_Valid
    !  #]
  subroutine Write_Ref_Pulse_Calib_Valid(Ref_Pulse_Calib_Valid, &
                                         fileunit, error_flag)
    !  #[
    TYPE(Ref_Pulse_Calib_Valid_type), &
             intent(in)  :: Ref_Pulse_Calib_Valid ! input
    !integer, intent(in)  :: fileunit              ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag            ! output

    error_flag = no_error

    ! Mean_Sensitivity_Valid
    call write_Boolean_to_bin_file(fileunit, &
              Ref_Pulse_Calib_Valid%Mean_Sensitivity_Valid, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Error_Response_Std_Dev_Valid
    call write_Boolean_to_bin_file(fileunit, &
              Ref_Pulse_Calib_Valid%Error_Resp_Stdev_Valid, error_flag)
    IF (error_flag .ne. no_error) return

    ! Zero_Freq_Response_Valid
    call write_Boolean_to_bin_file(fileunit, &
              Ref_Pulse_Calib_Valid%Zero_Freq_Resp_Valid, error_flag)
    IF (error_flag .ne. no_error) return

    ! Data_Monotonic
    call write_Boolean_to_bin_file(fileunit, &
              Ref_Pulse_Calib_Valid%Data_Monotonic, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Ref_Pulse_Calib_Valid
    !  #]
  function Get_ByteSize_RefPulseCalibValid() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_Bool*4 ! 4 items in total

    ! typical sizes
    ! memory size = 4*4 = 16 bytes
    ! file   size = 4*1 =  4 bytes
    
  end function Get_ByteSize_RefPulseCalibValid
    !  #]                
  !---------------------------------
  subroutine Init_Meas_Calib_Valid(Meas_Calib_Valid)
    !  #[
    TYPE(Meas_Calib_Valid_type), intent(out) :: Meas_Calib_Valid

     Meas_Calib_Valid%Mean_Sensitivity_Valid = .FALSE.
     Meas_Calib_Valid%Error_Resp_Stdev_Valid = .FALSE.
     Meas_Calib_Valid%Zero_Freq_Resp_Valid   = .FALSE.
     Meas_Calib_Valid%Data_Monotonic         = .FALSE.

  end subroutine Init_Meas_Calib_Valid
    !  #]
  subroutine Print_Meas_Calib_Valid(Meas_Calib_Valid,prefix,error_flag)
    !  #[
    TYPE(Meas_Calib_Valid_type), intent(in)  :: Meas_Calib_Valid ! input
    character(len=*),            intent(in)  :: prefix           ! input
    integer,                     intent(out) :: error_flag       ! output

    call AsciiWrite_Meas_Calib_Valid(Meas_Calib_Valid, &
                                     fileunit_stdout, prefix, error_flag)

  end subroutine Print_Meas_Calib_Valid
    !  #]
  subroutine AsciiWrite_Meas_Calib_Valid(Meas_Calib_Valid, &
                                         fileunit, prefix, error_flag)
    !  #[
    TYPE(Meas_Calib_Valid_type), intent(in)  :: Meas_Calib_Valid ! input
    integer,                     intent(in)  :: fileunit         ! input
    character(len=*),            intent(in)  :: prefix           ! input
    integer,                     intent(out) :: error_flag       ! output

    ! local variables
    character(len=10) :: str_Valid, str_Bool

    error_flag = no_error

    if (Meas_Calib_Valid%Mean_Sensitivity_Valid) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mean_Sensitivity_Valid = "//trim(str_Valid)

    if (Meas_Calib_Valid%Error_Resp_Stdev_Valid) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Error_Resp_Stdev_Valid = "//trim(str_Valid)

    if (Meas_Calib_Valid%Zero_Freq_Resp_Valid) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Zero_Freq_Resp_Valid   = "//trim(str_Valid)

    if (Meas_Calib_Valid%Data_Monotonic) then
       str_Bool = "True"
    else
       str_Bool = "False"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Data_Monotonic         = "//trim(str_Bool)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Meas_Calib_Valid: "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Meas_Calib_Valid
    !  #]
  subroutine Read_Meas_Calib_Valid(Meas_Calib_Valid, fileunit, error_flag)
    !  #[
    TYPE(Meas_Calib_Valid_type), intent(out) :: Meas_Calib_Valid
    !integer,                     intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,                     intent(out) :: error_flag

    logical :: value_logical

    error_flag = no_error

    ! Mean_Sensitivity_Valid
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Meas_Calib_Valid%Mean_Sensitivity_Valid = value_logical

    ! Error_Response_Std_Dev_Valid
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Meas_Calib_Valid%Error_Resp_Stdev_Valid = value_logical

    ! Zero_Freq_Response_Valid
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Meas_Calib_Valid%Zero_Freq_Resp_Valid = value_logical

    ! Data_Monotonic
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Meas_Calib_Valid%Data_Monotonic = value_logical

  end subroutine Read_Meas_Calib_Valid
    !  #]
  subroutine Write_Meas_Calib_Valid(Meas_Calib_Valid, fileunit, error_flag)
    !  #[
    TYPE(Meas_Calib_Valid_type), &
             intent(in)  :: Meas_Calib_Valid ! input
    !integer, intent(in)  :: fileunit         ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag       ! output

    error_flag = no_error

    ! Mean_Sensitivity_Valid
    call write_Boolean_to_bin_file(fileunit, &
              Meas_Calib_Valid%Mean_Sensitivity_Valid, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Error_Response_Std_Dev_Valid
    call write_Boolean_to_bin_file(fileunit, &
              Meas_Calib_Valid%Error_Resp_Stdev_Valid, error_flag)
    IF (error_flag .ne. no_error) return

    ! Zero_Freq_Response_Valid
    call write_Boolean_to_bin_file(fileunit, &
              Meas_Calib_Valid%Zero_Freq_Resp_Valid, error_flag)
    IF (error_flag .ne. no_error) return

    ! Data_Monotonic
    call write_Boolean_to_bin_file(fileunit, &
              Meas_Calib_Valid%Data_Monotonic, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Meas_Calib_Valid
    !  #]
  function Get_ByteSize_Meas_Calib_Valid() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_Bool*4 ! 4 items in total

    ! typical sizes
    ! memory size = 4*4 = 16 bytes
    ! file   size = 4*1 =  4 bytes
    
  end function Get_ByteSize_Meas_Calib_Valid
    !  #]
  !---------------------------------
  subroutine Init_Rayl_Ref_Pulse_Resp_Calib(Rayl_Ref_Pulse_Resp_Calib)
    !  #[
    TYPE(Rayl_Ref_Pulse_Resp_Calib_type), &
         intent(out) :: Rayl_Ref_Pulse_Resp_Calib

    Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Mean_Sensitivity    = &
         missing_indicator_FAdoxy
    Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Zero_Freq           = &
         missing_indicator_FAdoxy
    Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Err_Rayl_Resp_Stdev = &
         missing_indicator_FAdoxy
    Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Offset_Frequency    = &
         missing_indicator_FAdoxy
    Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Error_Fit_Coeff(:)  = &
         missing_indicator_FAdoxy

  end subroutine Init_Rayl_Ref_Pulse_Resp_Calib
    !  #]
  subroutine Print_Rayl_Ref_Pulse_Resp_Calib(Rayl_Ref_Pulse_Resp_Calib,&
                                             prefix, error_flag)
    !  #[
    TYPE(Rayl_Ref_Pulse_Resp_Calib_type), &
                      intent(in)  :: Rayl_Ref_Pulse_Resp_Calib ! input
    character(len=*), intent(in)  :: prefix                    ! input
    integer,          intent(out) :: error_flag                ! output

    call AsciiWrite_RaylRefPulseRespCal(Rayl_Ref_Pulse_Resp_Calib,&
                                        fileunit_stdout, prefix, error_flag)

  end subroutine Print_Rayl_Ref_Pulse_Resp_Calib
    !  #]
  subroutine AsciiWrite_RaylRefPulseRespCal(Rayl_Ref_Pulse_Resp_Calib,&
                                            fileunit, prefix, error_flag)
    !  #[
    TYPE(Rayl_Ref_Pulse_Resp_Calib_type), &
                      intent(in)  :: Rayl_Ref_Pulse_Resp_Calib ! input
    integer,          intent(in)  :: fileunit                  ! input
    character(len=*), intent(in)  :: prefix                    ! input
    integer,          intent(out) :: error_flag                ! output

    ! local variables
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy
    character(len=26) :: txt_i
    integer :: i

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(&
              Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Mean_Sensitivity,&
              str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Mean_Sensitivity    = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Zero_Freq,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Zero_Freq           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Err_Rayl_Resp_Stdev,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Err_Rayl_Resp_Stdev = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Offset_Frequency,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Offset_Frequency = "//trim(str_FAdoxy)

    do i=1,6
       write(txt_i,*,err=998) i
       call SetFAdoFull_or_Missing(&
            Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Error_Fit_Coeff(i),&
            str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Ref_Pulse_Error_Fit_Coeff("//&
            trim(adjustl(txt_i))//") = "//trim(str_FAdoxy)
    end do

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

998 call logmsg(log_error,"ERROR in AsciiWrite_RaylRefPulseRespCal: "//&
                          "could not convert integer i to string")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_RaylRefPulseRespCal: "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_RaylRefPulseRespCal
    !  #]
  subroutine Read_Rayl_Ref_Pulse_Resp_Calib(Rayl_Ref_Pulse_Resp_Calib,&
                                            fileunit,error_flag)
    !  #[
    TYPE(Rayl_Ref_Pulse_Resp_Calib_type), &
             intent(out) :: Rayl_Ref_Pulse_Resp_Calib ! result
    !integer, intent(in)  :: fileunit                  ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag                ! result

    ! local variable
    real(FAdoxy) :: value_FAdoxy
    integer :: i

    error_flag = no_error

    ! Reference_Pulse_Mean_Sensitivity
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Mean_Sensitivity = value_FAdoxy
    
    ! Reference_Pulse_Zero_Frequency
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Zero_Freq = value_FAdoxy
    
    ! Reference_Pulse_Error_Rayl_Response_Std_Dev
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Err_Rayl_Resp_Stdev = value_FAdoxy

    ! Ref_Pulse_Offset_Frequency
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Offset_Frequency = value_FAdoxy

    do i=1,6
       ! Ref_Pulse_Error_Fit_Coeff
       call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
       IF (error_flag .ne. no_error) return
       Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Error_Fit_Coeff(i) = value_FAdoxy
    end do
    
  end subroutine Read_Rayl_Ref_Pulse_Resp_Calib
    !  #]
  subroutine Write_Rayl_Ref_Pulse_Resp_Cal(Rayl_Ref_Pulse_Resp_Calib,&
                                           fileunit,error_flag)
    !  #[
    TYPE(Rayl_Ref_Pulse_Resp_Calib_type), &
             intent(in) :: Rayl_Ref_Pulse_Resp_Calib ! input
    !integer, intent(in)  :: fileunit                 ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag               ! result

    ! local variable
    integer :: i

    error_flag = no_error

    ! Reference_Pulse_Mean_Sensitivity
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Mean_Sensitivity, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Reference_Pulse_Zero_Frequency
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Zero_Freq, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Reference_Pulse_Error_Rayl_Response_Std_Dev
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Err_Rayl_Resp_Stdev, error_flag)
    IF (error_flag .ne. no_error) return

    ! Ref_Pulse_Offset_Frequency
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Offset_Frequency, error_flag)
    IF (error_flag .ne. no_error) return

    do i=1,6
       ! Ref_Pulse_Error_Fit_Coeff
       call write_FAdoxy_to_bin_file(fileunit, &
            Rayl_Ref_Pulse_Resp_Calib%Ref_Pulse_Error_Fit_Coeff(i), error_flag)
       IF (error_flag .ne. no_error) return
    end do
    
  end subroutine Write_Rayl_Ref_Pulse_Resp_Cal
    !  #]
  function GetByteSize_RaylRefPulseRespCal() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_FAdoxy*10 ! 10 items in total

    ! typical sizes
    ! memory size = 10*8 = 80 bytes
    ! file   size = 10*8 = 80 bytes
    
  end function GetByteSize_RaylRefPulseRespCal
    !  #]
  !---------------------------------
  subroutine Init_Mie_Ref_Pulse_Resp_Calib(Mie_Ref_Pulse_Resp_Calib)
    !  #[
    TYPE(Mie_Ref_Pulse_Resp_Calib_type), intent(out) :: Mie_Ref_Pulse_Resp_Calib

    Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Mean_Sensitivity   = &
         missing_indicator_FAdoxy
    Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Zero_Freq          = &
         missing_indicator_FAdoxy
    Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Err_Mie_Resp_Stdev = &
         missing_indicator_FAdoxy
    Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Offset_Frequency   = &
         missing_indicator_FAdoxy

  end subroutine Init_Mie_Ref_Pulse_Resp_Calib
    !  #]
  subroutine Print_Mie_Ref_Pulse_Resp_Calib(Mie_Ref_Pulse_Resp_Calib, &
                                            prefix, error_flag)
    !  #[
    TYPE(Mie_Ref_Pulse_Resp_Calib_type), &
                      intent(in)  :: Mie_Ref_Pulse_Resp_Calib ! input
    character(len=*), intent(in)  :: prefix                    ! input
    integer,          intent(out) :: error_flag                ! output

    call AsciiWrite_Mie_RefPulseRespCal(Mie_Ref_Pulse_Resp_Calib,&
                                        fileunit_stdout, prefix, error_flag)

  end subroutine Print_Mie_Ref_Pulse_Resp_Calib
    !  #]
  subroutine AsciiWrite_Mie_RefPulseRespCal(Mie_Ref_Pulse_Resp_Calib,&
                                            fileunit, prefix, error_flag)
    !  #[
    TYPE(Mie_Ref_Pulse_Resp_Calib_type), &
                      intent(in)  :: Mie_Ref_Pulse_Resp_Calib ! input
    integer,          intent(in)  :: fileunit                 ! input
    character(len=*), intent(in)  :: prefix                   ! input
    integer,          intent(out) :: error_flag               ! output

    ! local variables
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(&
              Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Mean_Sensitivity,&
              str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Mean_Sensitivity    = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Zero_Freq,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Zero_Freq           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Err_Mie_Resp_Stdev,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Err_Mie_Resp_Stdev  = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Offset_Frequency,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Offset_Frequency    = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Mie_RefPulseRespCal: "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Mie_RefPulseRespCal
    !  #]
  subroutine Read_Mie_Ref_Pulse_Resp_Calib(Mie_Ref_Pulse_Resp_Calib,&
                                           fileunit,error_flag)
    !  #[
    TYPE(Mie_Ref_Pulse_Resp_Calib_type), &
             intent(out) :: Mie_Ref_Pulse_Resp_Calib ! result
    !integer, intent(in)  :: fileunit                 ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag               ! result

    ! local variable
    real(FAdoxy) :: value_FAdoxy

    error_flag = no_error

    ! Reference_Pulse_Mean_Sensitivity
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Mean_Sensitivity = value_FAdoxy
    
    ! Reference_Pulse_Zero_Frequency
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Zero_Freq = value_FAdoxy
    
    ! Reference_Pulse_Error_Mie_Response_Std_Dev
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Err_Mie_Resp_Stdev = value_FAdoxy

    ! Ref_Pulse_Offset_Frequency
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Offset_Frequency = value_FAdoxy

  end subroutine Read_Mie_Ref_Pulse_Resp_Calib
    !  #]
  subroutine Write_Mie_Ref_Pulse_Resp_Calib(Mie_Ref_Pulse_Resp_Calib,&
                                            fileunit,error_flag)
    !  #[
    TYPE(Mie_Ref_Pulse_Resp_Calib_type), &
             intent(in)  :: Mie_Ref_Pulse_Resp_Calib ! input
    !integer, intent(in)  :: fileunit                 ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag               ! result

    error_flag = no_error

    ! Reference_Pulse_Mean_Sensitivity
    call write_FAdoxy_to_bin_file(fileunit, &
              Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Mean_Sensitivity, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Reference_Pulse_Zero_Frequency
    call write_FAdoxy_to_bin_file(fileunit, &
              Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Zero_Freq, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Reference_Pulse_Error_Mie_Response_Std_Dev
    call write_FAdoxy_to_bin_file(fileunit, &
              Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Err_Mie_Resp_Stdev, error_flag)
    IF (error_flag .ne. no_error) return

    ! Ref_Pulse_Offset_Frequency
    call write_FAdoxy_to_bin_file(fileunit, &
              Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Offset_Frequency, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Mie_Ref_Pulse_Resp_Calib
    !  #]
  function GetByteSize_MieRefPulseRespCal() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_FAdoxy*4 ! 4 items in total

    ! typical sizes
    ! memory size = 4*8 = 32 bytes
    ! file   size = 4*8 = 32 bytes
    
  end function GetByteSize_MieRefPulseRespCal
    !  #]
  !---------------------------------
  subroutine Init_Rayl_Grnd_Meas_Resp_Calib(Rayl_Grnd_Meas_Resp_Calib)
    !  #[
    type(Rayl_Grnd_Meas_Resp_Calib_type), intent(out) :: Rayl_Grnd_Meas_Resp_Calib

    Rayl_Grnd_Meas_Resp_Calib%Ground_Meas_Mean_Sensitivity    = missing_indicator_FAdoxy
    Rayl_Grnd_Meas_Resp_Calib%Ground_Meas_Zero_Freq           = missing_indicator_FAdoxy
    Rayl_Grnd_Meas_Resp_Calib%Ground_MeasError_RaylResp_StdDv = missing_indicator_FAdoxy
    Rayl_Grnd_Meas_Resp_Calib%Ground_Meas_Offset_Frequency    = missing_indicator_FAdoxy
    Rayl_Grnd_Meas_Resp_Calib%Ground_Meas_Error_Fit_Coeff(:)  = missing_indicator_FAdoxy

  end subroutine Init_Rayl_Grnd_Meas_Resp_Calib
    !  #]
  subroutine Print_Rayl_Grnd_Meas_Resp_Calib(Rayl_Grnd_Meas_Resp_Calib, &
                                             prefix, error_flag)
    !  #[
    TYPE(Rayl_Grnd_Meas_Resp_Calib_type), &
                      intent(in)  :: Rayl_Grnd_Meas_Resp_Calib ! input
    character(len=*), intent(in)  :: prefix               ! input
    integer,          intent(out) :: error_flag           ! output

    call AscWr_Rayl_Grnd_Meas_Resp_Calib(Rayl_Grnd_Meas_Resp_Calib,&
                                         fileunit_stdout, prefix, error_flag)

  end subroutine Print_Rayl_Grnd_Meas_Resp_Calib
    !  #]
  subroutine AscWr_Rayl_Grnd_Meas_Resp_Calib(Rayl_Grnd_Meas_Resp_Calib,&
                                             fileunit, prefix, error_flag)
    !  #[
    TYPE(Rayl_Grnd_Meas_Resp_Calib_type), &
                      intent(in)  :: Rayl_Grnd_Meas_Resp_Calib ! input
    integer,          intent(in)  :: fileunit             ! input
    character(len=*), intent(in)  :: prefix               ! input
    integer,          intent(out) :: error_flag           ! output

    ! local variables
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy
    character(len=26) :: txt_i
    integer :: i

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(&
              Rayl_Grnd_Meas_Resp_Calib%Ground_Meas_Mean_Sensitivity,&
              str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ground_Meas_Mean_Sensitivity    = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Rayl_Grnd_Meas_Resp_Calib%Ground_Meas_Zero_Freq,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ground_Meas_Zero_Frequency      = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         Rayl_Grnd_Meas_Resp_Calib%Ground_MeasError_RaylResp_StdDv,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ground_MeasError_RaylResp_StdDv = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         Rayl_Grnd_Meas_Resp_Calib%Ground_Meas_Offset_Frequency,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ground_Meas_Offset_Freq         = "//trim(str_FAdoxy)

    do i=1,6
       write(txt_i,*,err=998) i
       call SetFAdoFull_or_Missing(&
            Rayl_Grnd_Meas_Resp_Calib%Ground_Meas_Error_Fit_Coeff(i),&
            str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Ground_Meas_Error_Fit_Coeff("//&
            trim(adjustl(txt_i))//") = "//trim(str_FAdoxy)
    end do

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

998 call logmsg(log_error,"ERROR in AsciiWrite_Rayl_Meas_Resp_Calib: "//&
                          "could not convert integer i to string")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Rayl_Meas_Resp_Calib: "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AscWr_Rayl_Grnd_Meas_Resp_Calib
    !  #]
  subroutine Read_Rayl_Grnd_Meas_Resp_Calib(Rayl_Grnd_Meas_Resp_Calib,&
                                            fileunit,error_flag)
    !  #[
    TYPE(Rayl_Grnd_Meas_Resp_Calib_type), &
             intent(out) :: Rayl_Grnd_Meas_Resp_Calib ! result
    !integer, intent(in)  :: fileunit             ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag           ! result

    ! local variable
    real(FAdoxy) :: value_FAdoxy
    integer :: i

    error_flag = no_error

    ! Ground_Meas_Mean_Sensitivity
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Grnd_Meas_Resp_Calib%Ground_Meas_Mean_Sensitivity = value_FAdoxy
    
    ! Ground_Meas_Zero_Frequency
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Grnd_Meas_Resp_Calib%Ground_Meas_Zero_Freq = value_FAdoxy
    
    ! Ground_MeasError_RaylResp_StdDv
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Grnd_Meas_Resp_Calib%Ground_MeasError_RaylResp_StdDv = value_FAdoxy

    ! Ground_Meas_Offset_Frequency
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Grnd_Meas_Resp_Calib%Ground_Meas_Offset_Frequency = value_FAdoxy

    do i=1,6
       ! Ground_Meas_Error_Fit_Coeff
       call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
       IF (error_flag .ne. no_error) return
       Rayl_Grnd_Meas_Resp_Calib%Ground_Meas_Error_Fit_Coeff(i) = value_FAdoxy
    end do

  end subroutine Read_Rayl_Grnd_Meas_Resp_Calib
    !  #]
  subroutine Write_Rayl_Grnd_Meas_Resp_Calib(Rayl_Grnd_Meas_Resp_Calib,&
                                             fileunit,error_flag)
    !  #[
    TYPE(Rayl_Grnd_Meas_Resp_Calib_type), &
             intent(in)  :: Rayl_Grnd_Meas_Resp_Calib ! result
    !integer, intent(in)  :: fileunit             ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag           ! result

    ! local variable
    integer :: i

    error_flag = no_error

    ! Ground_Meas_Mean_Sensitivity
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Grnd_Meas_Resp_Calib%Ground_Meas_Mean_Sensitivity, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Ground_Meas_Zero_Frequency
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Grnd_Meas_Resp_Calib%Ground_Meas_Zero_Freq, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Ground_MeasError_RaylResp_StdDv
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Grnd_Meas_Resp_Calib%Ground_MeasError_RaylResp_StdDv, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Ground_Meas_Offset_Frequency
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Grnd_Meas_Resp_Calib%Ground_Meas_Offset_Frequency, error_flag)
    IF (error_flag .ne. no_error) return

    do i=1,6
       ! Ground_Meas_Error_Fit_Coeff
       call write_FAdoxy_to_bin_file(fileunit, &
            Rayl_Grnd_Meas_Resp_Calib%Ground_Meas_Error_Fit_Coeff(i), error_flag)
       IF (error_flag .ne. no_error) return
    end do
    
  end subroutine Write_Rayl_Grnd_Meas_Resp_Calib
    !  #]
  function GetByteSize_RaylGrndMeasRespCal() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_FAdoxy*4 + & ! 32 bytes
                 c_bytelen_FAdoxy*6     ! 48 bytes

    ! typical sizes
    ! memory size = 4*8 + 6*8 = 80 bytes
    ! file   size = 4*8 + 6*8 = 80 bytes
    
  end function GetByteSize_RaylGrndMeasRespCal
    !  #]
  !---------------------------------
  subroutine Init_Rayl_Meas_Resp_Calib(Rayl_Meas_Resp_Calib)
    !  #[
    TYPE(Rayl_Meas_Resp_Calib_type), intent(out) :: Rayl_Meas_Resp_Calib

    Rayl_Meas_Resp_Calib%Meas_Mean_Sensitivity    = missing_indicator_FAdoxy
    Rayl_Meas_Resp_Calib%Meas_Zero_Freq           = missing_indicator_FAdoxy
    Rayl_Meas_Resp_Calib%Meas_Err_Rayl_Resp_Stdev = missing_indicator_FAdoxy
    Rayl_Meas_Resp_Calib%Meas_Offset_Frequency    = missing_indicator_FAdoxy
    Rayl_Meas_Resp_Calib%Meas_Error_Fit_Coeff(:)  = missing_indicator_FAdoxy

  end subroutine Init_Rayl_Meas_Resp_Calib
    !  #]
  subroutine Print_Rayl_Meas_Resp_Calib(Rayl_Meas_Resp_Calib, &
                                        prefix, error_flag)
    !  #[
    TYPE(Rayl_Meas_Resp_Calib_type), &
                      intent(in)  :: Rayl_Meas_Resp_Calib ! input
    character(len=*), intent(in)  :: prefix               ! input
    integer,          intent(out) :: error_flag           ! output

    call AsciiWrite_Rayl_Meas_Resp_Calib(Rayl_Meas_Resp_Calib,&
                                         fileunit_stdout, prefix, error_flag)

  end subroutine Print_Rayl_Meas_Resp_Calib
    !  #]
  subroutine AsciiWrite_Rayl_Meas_Resp_Calib(Rayl_Meas_Resp_Calib,&
                                             fileunit, prefix, error_flag)
    !  #[
    TYPE(Rayl_Meas_Resp_Calib_type), &
                      intent(in)  :: Rayl_Meas_Resp_Calib ! input
    integer,          intent(in)  :: fileunit             ! input
    character(len=*), intent(in)  :: prefix               ! input
    integer,          intent(out) :: error_flag           ! output

    ! local variables
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy
    character(len=26) :: txt_i
    integer :: i

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(&
              Rayl_Meas_Resp_Calib%Meas_Mean_Sensitivity,&
              str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Mean_Sensitivity    = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Rayl_Meas_Resp_Calib%Meas_Zero_Freq,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Zero_Freq           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         Rayl_Meas_Resp_Calib%Meas_Err_Rayl_Resp_Stdev,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Err_Rayl_Resp_Stdev = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         Rayl_Meas_Resp_Calib%Meas_Offset_Frequency,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Offset_Frequency    = "//trim(str_FAdoxy)

    do i=1,6
       write(txt_i,*,err=998) i
       call SetFAdoFull_or_Missing(&
            Rayl_Meas_Resp_Calib%Meas_Error_Fit_Coeff(i),&
            str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Meas_Error_Fit_Coeff("//&
            trim(adjustl(txt_i))//") = "//trim(str_FAdoxy)
    end do

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

998 call logmsg(log_error,"ERROR in AsciiWrite_Rayl_Meas_Resp_Calib: "//&
                          "could not convert integer i to string")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Rayl_Meas_Resp_Calib: "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Rayl_Meas_Resp_Calib
    !  #]
  subroutine Read_Rayl_Meas_Resp_Calib(Rayl_Meas_Resp_Calib,&
                                       fileunit,error_flag)
    !  #[
    TYPE(Rayl_Meas_Resp_Calib_type), &
             intent(out) :: Rayl_Meas_Resp_Calib ! result
    !integer, intent(in)  :: fileunit             ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag           ! result

    ! local variable
    real(FAdoxy) :: value_FAdoxy
    integer :: i

    error_flag = no_error

    ! Measurement_Mean_Sensitivity
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Meas_Resp_Calib%Meas_Mean_Sensitivity = value_FAdoxy
    
    ! Measurement_Zero_Frequency
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Meas_Resp_Calib%Meas_Zero_Freq = value_FAdoxy
    
    ! Measurement_Error_Rayl_Response_Std_Dev
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Meas_Resp_Calib%Meas_Err_Rayl_Resp_Stdev = value_FAdoxy

    ! Meas_Offset_Frequency
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Meas_Resp_Calib%Meas_Offset_Frequency = value_FAdoxy

    do i=1,6
       ! Meas_Error_Fit_Coeff
       call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
       IF (error_flag .ne. no_error) return
       Rayl_Meas_Resp_Calib%Meas_Error_Fit_Coeff(i) = value_FAdoxy
    end do

  end subroutine Read_Rayl_Meas_Resp_Calib
    !  #]
  subroutine Write_Rayl_Meas_Resp_Calib(Rayl_Meas_Resp_Calib,&
                                        fileunit,error_flag)
    !  #[
    TYPE(Rayl_Meas_Resp_Calib_type), &
             intent(in)  :: Rayl_Meas_Resp_Calib ! result
    !integer, intent(in)  :: fileunit             ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag           ! result

    ! local variable
    integer :: i

    error_flag = no_error

    ! Measurement_Mean_Sensitivity
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Meas_Resp_Calib%Meas_Mean_Sensitivity, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Measurement_Zero_Frequency
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Meas_Resp_Calib%Meas_Zero_Freq, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Measurement_Error_Rayl_Response_Std_Dev
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Meas_Resp_Calib%Meas_Err_Rayl_Resp_Stdev, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Meas_Offset_Frequency
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Meas_Resp_Calib%Meas_Offset_Frequency, error_flag)
    IF (error_flag .ne. no_error) return

    do i=1,6
       ! Meas_Error_Fit_Coeff
       call write_FAdoxy_to_bin_file(fileunit, &
            Rayl_Meas_Resp_Calib%Meas_Error_Fit_Coeff(i), error_flag)
       IF (error_flag .ne. no_error) return
    end do
    
  end subroutine Write_Rayl_Meas_Resp_Calib
    !  #]
  function GetByteSize_Rayl_MeasResp_Calib() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_FAdoxy*10 ! 10 items in total

    ! typical sizes
    ! memory size = 10*8 = 80 bytes
    ! file   size = 10*8 = 80 bytes
    
  end function GetByteSize_Rayl_MeasResp_Calib

    !  #]
  !---------------------------------
  subroutine Init_Mie_Meas_Resp_Calib(Mie_Meas_Resp_Calib)
    !  #[
    TYPE(Mie_Meas_Resp_Calib_type), intent(out) :: Mie_Meas_Resp_Calib

    Mie_Meas_Resp_Calib%Meas_Mean_Sensitivity   = missing_indicator_FAdoxy
    Mie_Meas_Resp_Calib%Meas_Zero_Freq          = missing_indicator_FAdoxy
    Mie_Meas_Resp_Calib%Meas_Err_Mie_Resp_Stdev = missing_indicator_FAdoxy
    Mie_Meas_Resp_Calib%Meas_Offset_Frequency   = missing_indicator_FAdoxy

  end subroutine Init_Mie_Meas_Resp_Calib
    !  #]
  subroutine Print_Mie_Meas_Resp_Calib(Mie_Meas_Resp_Calib, &
                                       prefix, error_flag)
    !  #[
    TYPE(Mie_Meas_Resp_Calib_type), &
                      intent(in)  :: Mie_Meas_Resp_Calib ! input
    character(len=*), intent(in)  :: prefix              ! input
    integer,          intent(out) :: error_flag          ! output

    call AsciiWrite_Mie_Meas_Resp_Calib(Mie_Meas_Resp_Calib,&
                                        fileunit_stdout, prefix, error_flag)

  end subroutine Print_Mie_Meas_Resp_Calib
    !  #]
  subroutine AsciiWrite_Mie_Meas_Resp_Calib(Mie_Meas_Resp_Calib,&
                                            fileunit, prefix, error_flag)
    !  #[
    TYPE(Mie_Meas_Resp_Calib_type), &
                      intent(in)  :: Mie_Meas_Resp_Calib ! input
    integer,          intent(in)  :: fileunit            ! input
    character(len=*), intent(in)  :: prefix              ! input
    integer,          intent(out) :: error_flag          ! output

    ! local variables
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(&
              Mie_Meas_Resp_Calib%Meas_Mean_Sensitivity,&
              str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Mean_Sensitivity    = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Meas_Resp_Calib%Meas_Zero_Freq,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Zero_Freq           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         Mie_Meas_Resp_Calib%Meas_Err_Mie_Resp_Stdev,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Err_Mie_Resp_Stdev = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         Mie_Meas_Resp_Calib%Meas_Offset_Frequency,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Offset_Frequency   = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Mie_Meas_Resp_Calib: "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Mie_Meas_Resp_Calib
    !  #]
  subroutine Read_Mie_Meas_Resp_Calib(Mie_Meas_Resp_Calib,&
                                      fileunit,error_flag)
    !  #[
    TYPE(Mie_Meas_Resp_Calib_type), &
             intent(out) :: Mie_Meas_Resp_Calib ! result
    !integer, intent(in)  :: fileunit            ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag          ! result

    ! local variable
    real(FAdoxy) :: value_FAdoxy

    error_flag = no_error

    ! Measurement_Mean_Sensitivity
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Meas_Resp_Calib%Meas_Mean_Sensitivity = value_FAdoxy
    
    ! Measurement_Zero_Frequency
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Meas_Resp_Calib%Meas_Zero_Freq = value_FAdoxy
    
    ! Measurement_Error_Mie_Response_Std_Dev
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Meas_Resp_Calib%Meas_Err_Mie_Resp_Stdev = value_FAdoxy

    ! Meas_Offset_Frequency
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Meas_Resp_Calib%Meas_Offset_Frequency = value_FAdoxy
    
  end subroutine Read_Mie_Meas_Resp_Calib
    !  #]
  subroutine Write_Mie_Meas_Resp_Calib(Mie_Meas_Resp_Calib,&
                                       fileunit,error_flag)
    !  #[
    TYPE(Mie_Meas_Resp_Calib_type), &
             intent(in)  :: Mie_Meas_Resp_Calib ! result
    !integer, intent(in)  :: fileunit            ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag          ! result

    error_flag = no_error

    ! Measurement_Mean_Sensitivity
    call write_FAdoxy_to_bin_file(fileunit, &
              Mie_Meas_Resp_Calib%Meas_Mean_Sensitivity, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Measurement_Zero_Frequency
    call write_FAdoxy_to_bin_file(fileunit, &
              Mie_Meas_Resp_Calib%Meas_Zero_Freq, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Measurement_Error_Mie_Response_Std_Dev
    call write_FAdoxy_to_bin_file(fileunit, &
              Mie_Meas_Resp_Calib%Meas_Err_Mie_Resp_Stdev, error_flag)
    IF (error_flag .ne. no_error) return

    ! Meas_Offset_Frequency
    call write_FAdoxy_to_bin_file(fileunit, &
              Mie_Meas_Resp_Calib%Meas_Offset_Frequency, error_flag)
    IF (error_flag .ne. no_error) return
    
  end subroutine Write_Mie_Meas_Resp_Calib
    !  #]
  function GetByteSize_Mie_Meas_Resp_Calib() result(c_bytesize)
    !  #[

    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_FAdoxy*4 ! 4 items in total

    ! typical sizes
    ! memory size = 4*8 = 32 bytes
    ! file   size = 4*8 = 32 bytes
    
  end function GetByteSize_Mie_Meas_Resp_Calib

    !  #]
  !---------------------------------
  subroutine Init_Rayl_Freq_Step_Data_Stat(Rayl_Freq_Step_Data_Stat)
    !  #[
    TYPE(Rayl_Freq_Step_Data_Stat_type), intent(out) :: Rayl_Freq_Step_Data_Stat

    Rayl_Freq_Step_Data_Stat%Num_Valid_Meas             = missing_indicator_IntAl
    Rayl_Freq_Step_Data_Stat%Num_Meas_Usable            = missing_indicator_IntAl
    Rayl_Freq_Step_Data_Stat%Num_Measurements_Valid_Ground = missing_indicator_IntAl
    Rayl_Freq_Step_Data_Stat%Num_Ref_Pulse_Usable       = missing_indicator_IntAl
    Rayl_Freq_Step_Data_Stat%Num_Meas_Freq_Unlock       = missing_indicator_IntAl
    Rayl_Freq_Step_Data_Stat%Num_Ref_Pulse_Freq_Unlock  = missing_indicator_IntAl
    Rayl_Freq_Step_Data_Stat%Num_Sat_Not_On_Target_Meas = missing_indicator_IntAl
    Rayl_Freq_Step_Data_Stat%Num_Corrupt_Meas           = missing_indicator_IntAl
    Rayl_Freq_Step_Data_Stat%Num_Corrupt_Ref_Pulse      = missing_indicator_IntAl

  end subroutine Init_Rayl_Freq_Step_Data_Stat
    !  #]
  subroutine Print_Rayl_Freq_Step_Data_Stat(Rayl_Freq_Step_Data_Stat, &
                                            prefix, error_flag)
    !  #[
    TYPE(Rayl_Freq_Step_Data_Stat_type), &
                      intent(in)  :: Rayl_Freq_Step_Data_Stat ! input
    character(len=*), intent(in)  :: prefix              ! input
    integer,          intent(out) :: error_flag          ! output

    call AscWr_Rayl_Freq_Step_Data_Stat(Rayl_Freq_Step_Data_Stat,&
                                        fileunit_stdout, prefix, error_flag)

  end subroutine Print_Rayl_Freq_Step_Data_Stat
    !  #]  
  subroutine AscWr_Rayl_Freq_Step_Data_Stat( &
     Rayl_Freq_Step_Data_Stat, fileunit, prefix, error_flag)
    !  #[
    TYPE(Rayl_Freq_Step_Data_Stat_type), &
                      intent(in)  :: Rayl_Freq_Step_Data_Stat ! input
    integer,          intent(in)  :: fileunit            ! input
    character(len=*), intent(in)  :: prefix              ! input
    integer,          intent(out) :: error_flag          ! output

    ! local variables
    character(len=maxlen_IntAl) :: str_IntAl

    error_flag = no_error

    call SetIntAl_or_Missing(Rayl_Freq_Step_Data_Stat%Num_Valid_Meas, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Valid_Meas             = "//trim(str_IntAl)

    call SetIntAl_or_Missing(Rayl_Freq_Step_Data_Stat%Num_Meas_Usable, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Meas_Usable            = "//trim(str_IntAl)

    call SetIntAl_or_Missing(Rayl_Freq_Step_Data_Stat%Num_Measurements_Valid_Ground, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Measurements_Valid_Ground = "//trim(str_IntAl)

    call SetIntAl_or_Missing(Rayl_Freq_Step_Data_Stat%Num_Ref_Pulse_Usable, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Ref_Pulse_Usable       = "//trim(str_IntAl)

    call SetIntAl_or_Missing(Rayl_Freq_Step_Data_Stat%Num_Meas_Freq_Unlock, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Meas_Freq_Unlock       = "//trim(str_IntAl)

    call SetIntAl_or_Missing(Rayl_Freq_Step_Data_Stat%Num_Ref_Pulse_Freq_Unlock, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Ref_Pulse_Freq_Unlock  = "//trim(str_IntAl)

    call SetIntAl_or_Missing(Rayl_Freq_Step_Data_Stat%Num_Sat_Not_On_Target_Meas, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Sat_Not_On_Target_Meas = "//trim(str_IntAl)

    call SetIntAl_or_Missing(Rayl_Freq_Step_Data_Stat%Num_Corrupt_Meas, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Corrupt_Meas           = "//trim(str_IntAl)

    call SetIntAl_or_Missing(Rayl_Freq_Step_Data_Stat%Num_Corrupt_Ref_Pulse, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Corrupt_Ref_Pulse      = "//trim(str_IntAl)

   return

999 call logmsg(log_error,"ERROR in AsciiWrite_Rayl_Freq_Step_Data_Stat: "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AscWr_Rayl_Freq_Step_Data_Stat
    !  #]  
  subroutine Read_Rayl_Freq_Step_Data_Stat( &
       Rayl_Freq_Step_Data_Stat,fileunit,error_flag)
    !  #[
    TYPE(Rayl_Freq_Step_Data_Stat_type), &
             intent(out) :: Rayl_Freq_Step_Data_Stat
    !integer, intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag

    ! local variable
    integer(IntAl) :: value_IntAl
    
    error_flag = no_error

    ! Num_Valid_Measurements
    call read_IntAl_from_bin_file(fileunit, value_IntAl, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Data_Stat%Num_Valid_Meas = value_IntAl

    ! Num_Measurements_Usable
    call read_IntAl_from_bin_file(fileunit, value_IntAl, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Data_Stat%Num_Meas_Usable = value_IntAl

    ! Num_Measurements_Valid_Ground
    call read_IntAl_from_bin_file(fileunit, value_IntAl, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Data_Stat%Num_Measurements_Valid_Ground = value_IntAl

    ! Num_Reference_Pulses_Usable
    call read_IntAl_from_bin_file(fileunit, value_IntAl, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Data_Stat%Num_Ref_Pulse_Usable = value_IntAl

    ! Num_Measurement_Laser_Freq_Unlocked
    call read_IntAl_from_bin_file(fileunit, value_IntAl, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Data_Stat%Num_Meas_Freq_Unlock = value_IntAl

    ! Num_Reference_Pulse_Laser_Freq_Unlocked
    call read_IntAl_from_bin_file(fileunit, value_IntAl, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Data_Stat%Num_Ref_Pulse_Freq_Unlock = value_IntAl

    ! Num_Sat_Not_on_Target_Measurements
    call read_IntAl_from_bin_file(fileunit, value_IntAl, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Data_Stat%Num_Sat_Not_On_Target_Meas = value_IntAl

    ! Num_Corrupt_Measurements
    call read_IntAl_from_bin_file(fileunit, value_IntAl, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Data_Stat%Num_Corrupt_Meas = value_IntAl

    ! Num_Corrupt_Reference_Pulses
    call read_IntAl_from_bin_file(fileunit, value_IntAl, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Data_Stat%Num_Corrupt_Ref_Pulse = value_IntAl

  end subroutine Read_Rayl_Freq_Step_Data_Stat
    !  #]
  subroutine Write_Rayl_Freq_Step_Data_Stat( &
       Rayl_Freq_Step_Data_Stat,fileunit,error_flag)
    !  #[
    TYPE(Rayl_Freq_Step_Data_Stat_type), &
             intent(in)  :: Rayl_Freq_Step_Data_Stat
    !integer, intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag

    error_flag = no_error

    ! Num_Valid_Measurements
    call write_IntAl_to_bin_file(fileunit, &
              Rayl_Freq_Step_Data_Stat%Num_Valid_Meas, error_flag)
    IF (error_flag .ne. no_error) return

    ! Num_Measurements_Usable
    call write_IntAl_to_bin_file(fileunit, &
              Rayl_Freq_Step_Data_Stat%Num_Meas_Usable, error_flag)
    IF (error_flag .ne. no_error) return

    ! Num_Measurements_Valid_Ground
    call write_IntAl_to_bin_file(fileunit, &
              Rayl_Freq_Step_Data_Stat%Num_Measurements_Valid_Ground, error_flag)
    IF (error_flag .ne. no_error) return

    ! Num_Reference_Pulses_Usable
    call write_IntAl_to_bin_file(fileunit, &
              Rayl_Freq_Step_Data_Stat%Num_Ref_Pulse_Usable, error_flag)
    IF (error_flag .ne. no_error) return

    ! Num_Measurement_Laser_Freq_Unlocked
    call write_IntAl_to_bin_file(fileunit, &
              Rayl_Freq_Step_Data_Stat%Num_Meas_Freq_Unlock, error_flag)
    IF (error_flag .ne. no_error) return

    ! Num_Reference_Pulse_Laser_Freq_Unlocked
    call write_IntAl_to_bin_file(fileunit, &
              Rayl_Freq_Step_Data_Stat%Num_Ref_Pulse_Freq_Unlock, error_flag)
    IF (error_flag .ne. no_error) return

    ! Num_Sat_Not_on_Target_Measurements
    call write_IntAl_to_bin_file(fileunit, &
              Rayl_Freq_Step_Data_Stat%Num_Sat_Not_On_Target_Meas, error_flag)
    IF (error_flag .ne. no_error) return

    ! Num_Corrupt_Measurements
    call write_IntAl_to_bin_file(fileunit, &
              Rayl_Freq_Step_Data_Stat%Num_Corrupt_Meas, error_flag)
    IF (error_flag .ne. no_error) return

    ! Num_Corrupt_Reference_Pulses
    call write_IntAl_to_bin_file(fileunit, &
              Rayl_Freq_Step_Data_Stat%Num_Corrupt_Ref_Pulse, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Rayl_Freq_Step_Data_Stat
    !  #]
  function GetByteSizeRaylFreqStepDataStat() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_IntAl*9 ! 9 items in total

    ! typical sizes
    ! memory size = 4*9 = 36 bytes
    ! file   size = 4*9 = 36 bytes
    
  end function GetByteSizeRaylFreqStepDataStat
    !  #]
  !---------------------------------
  subroutine Init_Mie_Freq_Step_Data_Stat(Mie_Freq_Step_Data_Stat)
    !  #[
    TYPE(Mie_Freq_Step_Data_Stat_type), intent(out) :: Mie_Freq_Step_Data_Stat

    Mie_Freq_Step_Data_Stat%Num_Valid_Meas             = missing_indicator_IntAl
    Mie_Freq_Step_Data_Stat%Num_Meas_Usable            = missing_indicator_IntAl
    Mie_Freq_Step_Data_Stat%Num_Ref_Pulse_Usable       = missing_indicator_IntAl
    Mie_Freq_Step_Data_Stat%Num_Meas_Freq_Unlock       = missing_indicator_IntAl
    Mie_Freq_Step_Data_Stat%Num_Ref_Pulse_Freq_Unlock  = missing_indicator_IntAl
    Mie_Freq_Step_Data_Stat%Num_Sat_Not_On_Target_Meas = missing_indicator_IntAl
    Mie_Freq_Step_Data_Stat%Num_Corrupt_Meas           = missing_indicator_IntAl
    Mie_Freq_Step_Data_Stat%Num_Corrupt_Ref_Pulse      = missing_indicator_IntAl

  end subroutine Init_Mie_Freq_Step_Data_Stat
    !  #]
  subroutine Print_Mie_Freq_Step_Data_Stat(Mie_Freq_Step_Data_Stat, &
                                           prefix, error_flag)
    !  #[
    TYPE(Mie_Freq_Step_Data_Stat_type), &
                      intent(in)  :: Mie_Freq_Step_Data_Stat ! input
    character(len=*), intent(in)  :: prefix              ! input
    integer,          intent(out) :: error_flag          ! output

    call AsciiWrite_MieFreqStepDataStat(Mie_Freq_Step_Data_Stat,&
                                        fileunit_stdout, prefix, error_flag)

  end subroutine Print_Mie_Freq_Step_Data_Stat
    !  #]  
  subroutine AsciiWrite_MieFreqStepDataStat(Mie_Freq_Step_Data_Stat, fileunit, &
                                            prefix, error_flag)
    !  #[
    TYPE(Mie_Freq_Step_Data_Stat_type), &
                      intent(in)  :: Mie_Freq_Step_Data_Stat ! input
    integer,          intent(in)  :: fileunit            ! input
    character(len=*), intent(in)  :: prefix              ! input
    integer,          intent(out) :: error_flag          ! output

    ! local variables
    character(len=maxlen_IntAl) :: str_IntAl

    error_flag = no_error

    call SetIntAl_or_Missing(Mie_Freq_Step_Data_Stat%Num_Valid_Meas, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Valid_Meas             = "//trim(str_IntAl)

    call SetIntAl_or_Missing(Mie_Freq_Step_Data_Stat%Num_Meas_Usable, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Meas_Usable            = "//trim(str_IntAl)

    call SetIntAl_or_Missing(Mie_Freq_Step_Data_Stat%Num_Ref_Pulse_Usable, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Ref_Pulse_Usable       = "//trim(str_IntAl)

    call SetIntAl_or_Missing(Mie_Freq_Step_Data_Stat%Num_Meas_Freq_Unlock, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Meas_Freq_Unlock       = "//trim(str_IntAl)

    call SetIntAl_or_Missing(Mie_Freq_Step_Data_Stat%Num_Ref_Pulse_Freq_Unlock, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Ref_Pulse_Freq_Unlock  = "//trim(str_IntAl)

    call SetIntAl_or_Missing(Mie_Freq_Step_Data_Stat%Num_Sat_Not_On_Target_Meas, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Sat_Not_On_Target_Meas = "//trim(str_IntAl)

    call SetIntAl_or_Missing(Mie_Freq_Step_Data_Stat%Num_Corrupt_Meas, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Corrupt_Meas           = "//trim(str_IntAl)

    call SetIntAl_or_Missing(Mie_Freq_Step_Data_Stat%Num_Corrupt_Ref_Pulse, &
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Corrupt_Ref_Pulse      = "//trim(str_IntAl)

   return

999 call logmsg(log_error,"ERROR in AsciiWrite_Freq_Step_Data_Stat: "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_MieFreqStepDataStat
    !  #]  
  subroutine Read_Mie_Freq_Step_Data_Stat(Mie_Freq_Step_Data_Stat,fileunit,error_flag)
    !  #[
    TYPE(Mie_Freq_Step_Data_Stat_type), &
             intent(out) :: Mie_Freq_Step_Data_Stat
    !integer, intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag

    ! local variable
    integer(IntAl) :: value_IntAl
    
    error_flag = no_error

    ! Num_Valid_Measurements
    call read_IntAl_from_bin_file(fileunit, value_IntAl, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Freq_Step_Data_Stat%Num_Valid_Meas = value_IntAl

    ! Num_Measurements_Usable
    call read_IntAl_from_bin_file(fileunit, value_IntAl, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Freq_Step_Data_Stat%Num_Meas_Usable = value_IntAl

    ! Num_Reference_Pulses_Usable
    call read_IntAl_from_bin_file(fileunit, value_IntAl, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Freq_Step_Data_Stat%Num_Ref_Pulse_Usable = value_IntAl

    ! Num_Measurement_Laser_Freq_Unlocked
    call read_IntAl_from_bin_file(fileunit, value_IntAl, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Freq_Step_Data_Stat%Num_Meas_Freq_Unlock = value_IntAl

    ! Num_Reference_Pulse_Laser_Freq_Unlocked
    call read_IntAl_from_bin_file(fileunit, value_IntAl, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Freq_Step_Data_Stat%Num_Ref_Pulse_Freq_Unlock = value_IntAl

    ! Num_Sat_Not_on_Target_Measurements
    call read_IntAl_from_bin_file(fileunit, value_IntAl, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Freq_Step_Data_Stat%Num_Sat_Not_On_Target_Meas = value_IntAl

    ! Num_Corrupt_Measurements
    call read_IntAl_from_bin_file(fileunit, value_IntAl, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Freq_Step_Data_Stat%Num_Corrupt_Meas = value_IntAl

    ! Num_Corrupt_Reference_Pulses
    call read_IntAl_from_bin_file(fileunit, value_IntAl, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Freq_Step_Data_Stat%Num_Corrupt_Ref_Pulse = value_IntAl

  end subroutine Read_Mie_Freq_Step_Data_Stat
    !  #]
  subroutine Write_Mie_Freq_Step_Data_Stat(Mie_Freq_Step_Data_Stat,fileunit,error_flag)
    !  #[
    TYPE(Mie_Freq_Step_Data_Stat_type), &
             intent(in)  :: Mie_Freq_Step_Data_Stat
    !integer, intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag

    error_flag = no_error

    ! Num_Valid_Measurements
    call write_IntAl_to_bin_file(fileunit, &
              Mie_Freq_Step_Data_Stat%Num_Valid_Meas, error_flag)
    IF (error_flag .ne. no_error) return

    ! Num_Measurements_Usable
    call write_IntAl_to_bin_file(fileunit, &
              Mie_Freq_Step_Data_Stat%Num_Meas_Usable, error_flag)
    IF (error_flag .ne. no_error) return

    ! Num_Reference_Pulses_Usable
    call write_IntAl_to_bin_file(fileunit, &
              Mie_Freq_Step_Data_Stat%Num_Ref_Pulse_Usable, error_flag)
    IF (error_flag .ne. no_error) return

    ! Num_Measurement_Laser_Freq_Unlocked
    call write_IntAl_to_bin_file(fileunit, &
              Mie_Freq_Step_Data_Stat%Num_Meas_Freq_Unlock, error_flag)
    IF (error_flag .ne. no_error) return

    ! Num_Reference_Pulse_Laser_Freq_Unlocked
    call write_IntAl_to_bin_file(fileunit, &
              Mie_Freq_Step_Data_Stat%Num_Ref_Pulse_Freq_Unlock, error_flag)
    IF (error_flag .ne. no_error) return

    ! Num_Sat_Not_on_Target_Measurements
    call write_IntAl_to_bin_file(fileunit, &
              Mie_Freq_Step_Data_Stat%Num_Sat_Not_On_Target_Meas, error_flag)
    IF (error_flag .ne. no_error) return

    ! Num_Corrupt_Measurements
    call write_IntAl_to_bin_file(fileunit, &
              Mie_Freq_Step_Data_Stat%Num_Corrupt_Meas, error_flag)
    IF (error_flag .ne. no_error) return

    ! Num_Corrupt_Reference_Pulses
    call write_IntAl_to_bin_file(fileunit, &
              Mie_Freq_Step_Data_Stat%Num_Corrupt_Ref_Pulse, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Mie_Freq_Step_Data_Stat
    !  #]
  function GetByteSize_MieFreqStepDataStat() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_IntAl*8 ! 8 items in total

    ! typical sizes
    ! memory size = 4*8 = 32 bytes
    ! file   size = 4*8 = 32 bytes
    
  end function GetByteSize_MieFreqStepDataStat
    !  #]
  !---------------------------------
  subroutine Init_Rayl_Freq_Step_Res(Rayl_Freq_Step_Res)
    !  #[
    TYPE(Rayl_Freq_Step_Res_type), intent(out) :: Rayl_Freq_Step_Res

    Rayl_Freq_Step_Res%Freq_Offset             = missing_indicator_FAdoxy
    Rayl_Freq_Step_Res%Freq_Valid              = .FALSE.
    Rayl_Freq_Step_Res%Ground_Freq_Valid       = .FALSE.
    Rayl_Freq_Step_Res%Meas_Resp_Valid         = .FALSE.
    Rayl_Freq_Step_Res%Ground_Meas_Resp_Valid  = .FALSE.
    Rayl_Freq_Step_Res%Ref_Pulse_Resp_Valid    = .FALSE.
    Rayl_Freq_Step_Res%Meas_Resp               = missing_indicator_FAdoxy
    Rayl_Freq_Step_Res%Meas_Err_Rayl_Resp      = missing_indicator_FAdoxy
    Rayl_Freq_Step_Res%Ground_Meas_Response    = missing_indicator_FAdoxy
    Rayl_Freq_Step_Res%Ground_Meas_Err_Rayl_Resp = missing_indicator_FAdoxy
    Rayl_Freq_Step_Res%Ref_Pulse_Resp          = missing_indicator_FAdoxy
    Rayl_Freq_Step_Res%Ref_Pulse_Err_Rayl_Resp = missing_indicator_FAdoxy
    call Init_Rayl_Freq_Step_Data_Stat(Rayl_Freq_Step_Res%Rayl_Freq_Step_Data_Stat)

  end subroutine Init_Rayl_Freq_Step_Res
    !  #]
  subroutine Print_Rayl_Freq_Step_Res(Rayl_Freq_Step_Res, &
                                      prefix, error_flag)
    !  #[
    TYPE(Rayl_Freq_Step_Res_type), &
                      intent(in)  :: Rayl_Freq_Step_Res ! input
    character(len=*), intent(in)  :: prefix             ! input
    integer,          intent(out) :: error_flag         ! output

    call AsciiWrite_Rayl_Freq_Step_Res(Rayl_Freq_Step_Res, &
                              fileunit_stdout, prefix, error_flag)

  end subroutine Print_Rayl_Freq_Step_Res
    !  #]
  subroutine AsciiWrite_Rayl_Freq_Step_Res(Rayl_Freq_Step_Res, fileunit, &
                                           prefix, error_flag)
    !  #[
    TYPE(Rayl_Freq_Step_Res_type), &
                      intent(in)  :: Rayl_Freq_Step_Res ! input
    integer,          intent(in)  :: fileunit           ! input
    character(len=*), intent(in)  :: prefix             ! input
    integer,          intent(out) :: error_flag         ! output

    ! local variables
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy
    character(len=10)                 :: str_Valid

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Rayl_Freq_Step_Res%Freq_Offset, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Freq_Offset             = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    if (Rayl_Freq_Step_Res%Freq_Valid) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Freq_Valid              = "//trim(str_Valid)

    if (Rayl_Freq_Step_Res%Ground_Freq_Valid) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ground_Freq_Valid       = "//trim(str_Valid)

    if (Rayl_Freq_Step_Res%Meas_Resp_Valid) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Resp_Valid         = "//trim(str_Valid)

    if (Rayl_Freq_Step_Res%Ground_Meas_Resp_Valid) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ground_Meas_Resp_Valid  = "//trim(str_Valid)

    if (Rayl_Freq_Step_Res%Ref_Pulse_Resp_Valid) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Resp_Valid    = "//trim(str_Valid)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Rayl_Freq_Step_Res%Meas_Resp, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Resp               = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Rayl_Freq_Step_Res%Meas_Err_Rayl_Resp, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Err_Rayl_Resp      = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Rayl_Freq_Step_Res%Ground_Meas_Response, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ground_Meas_Response    = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Rayl_Freq_Step_Res%Ground_Meas_Err_Rayl_Resp, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ground_Meas_Err_Rayl_Resp = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Rayl_Freq_Step_Res%Ref_Pulse_Resp, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Resp          = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Rayl_Freq_Step_Res%Ref_Pulse_Err_Rayl_Resp, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Err_Rayl_Resp = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call AscWr_Rayl_Freq_Step_Data_Stat( &
         Rayl_Freq_Step_Res%Rayl_Freq_Step_Data_Stat,&
         fileunit,trim(prefix)//"%Rayl_Freq_Step_Data_Stat",error_flag)
    if (error_flag .ne. no_error) return

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Rayl_Freq_Step_Res: "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Rayl_Freq_Step_Res
    !  #]
  subroutine Read_Rayl_Freq_Step_Res(Rayl_Freq_Step_Res,fileunit,error_flag)
    !  #[
    TYPE(Rayl_Freq_Step_Res_type), &
             intent(out) :: Rayl_Freq_Step_Res
    !integer, intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag

    ! local variable
    real(FAdoxy) :: value_FAdoxy
    logical      :: value_logical

    error_flag = no_error

    ! Frequency_Offset
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Res%Freq_Offset = value_FAdoxy
           
    ! Frequency_Valid
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Res%Freq_Valid = value_logical

    ! Ground_Frequency_Valid
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Res%Ground_Freq_Valid = value_logical
    
    ! Measurement_Response_Valid
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Res%Meas_Resp_Valid = value_logical

    ! Ground_Meas_Resp_Valid
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Res%Ground_Meas_Resp_Valid = value_logical
       
    ! Reference_Pulse_Response_Valid
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Res%Ref_Pulse_Resp_Valid = value_logical
       
    ! Measurement_Response
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Res%Meas_Resp = value_FAdoxy
       
    ! Measurement_Error_Rayl_Response
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Res%Meas_Err_Rayl_Resp = value_FAdoxy
          
    ! Ground_Meas_Response
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Res%Ground_Meas_Response = value_FAdoxy
    
    ! Ground_Meas_Err_Rayl_Resp
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Res%Ground_Meas_Err_Rayl_Resp = value_FAdoxy

    ! Reference_Pulse_Response
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Res%Ref_Pulse_Resp = value_FAdoxy
    
    ! Reference_Pulse_Error_Rayl_Response
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Freq_Step_Res%Ref_Pulse_Err_Rayl_Resp = value_FAdoxy

    ! Rayl_Frequency_Step_Data_Statistics
    call Read_Rayl_Freq_Step_Data_Stat( & 
            Rayl_Freq_Step_Res%Rayl_Freq_Step_Data_Stat, &
            fileunit, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Read_Rayl_Freq_Step_Res
    !  #]
  subroutine Write_Rayl_Freq_Step_Res(Rayl_Freq_Step_Res,fileunit,error_flag)
    !  #[
    TYPE(Rayl_Freq_Step_Res_type), &
             intent(in)  :: Rayl_Freq_Step_Res
    !integer, intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag

    error_flag = no_error

    ! Frequency_Offset
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Freq_Step_Res%Freq_Offset, error_flag)
    IF (error_flag .ne. no_error) return
           
    ! Frequency_Valid
    call write_Boolean_to_bin_file(fileunit, &
              Rayl_Freq_Step_Res%Freq_Valid, error_flag)
    IF (error_flag .ne. no_error) return

    ! Ground_Freq_Valid
    call write_Boolean_to_bin_file(fileunit, &
              Rayl_Freq_Step_Res%Ground_Freq_Valid, error_flag)
    IF (error_flag .ne. no_error) return
       
    ! Measurement_Response_Valid
    call write_Boolean_to_bin_file(fileunit, &
              Rayl_Freq_Step_Res%Meas_Resp_Valid, error_flag)
    IF (error_flag .ne. no_error) return
       
    ! Ground_Meas_Resp_Valid
    call write_Boolean_to_bin_file(fileunit, &
              Rayl_Freq_Step_Res%Ground_Meas_Resp_Valid, error_flag)
    IF (error_flag .ne. no_error) return
       
    ! Reference_Pulse_Response_Valid
    call write_Boolean_to_bin_file(fileunit, &
              Rayl_Freq_Step_Res%Ref_Pulse_Resp_Valid, error_flag)
    IF (error_flag .ne. no_error) return
       
    ! Measurement_Response
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Freq_Step_Res%Meas_Resp, error_flag)
    IF (error_flag .ne. no_error) return
       
    ! Measurement_Error_Rayl_Response
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Freq_Step_Res%Meas_Err_Rayl_Resp, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Ground_Meas_Response
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Freq_Step_Res%Ground_Meas_Response, error_flag)
    IF (error_flag .ne. no_error) return

    ! Ground_Meas_Err_Rayl_Resp
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Freq_Step_Res%Ground_Meas_Err_Rayl_Resp, error_flag)
    IF (error_flag .ne. no_error) return

    ! Reference_Pulse_Response
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Freq_Step_Res%Ref_Pulse_Resp, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Reference_Pulse_Error_Rayl_Response
    call write_FAdoxy_to_bin_file(fileunit, &
              Rayl_Freq_Step_Res%Ref_Pulse_Err_Rayl_Resp, error_flag)
    IF (error_flag .ne. no_error) return

    ! Rayl_Freq_Step_Data_Stat
    call Write_Rayl_Freq_Step_Data_Stat( & 
            Rayl_Freq_Step_Res%Rayl_Freq_Step_Data_Stat, &
            fileunit, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Rayl_Freq_Step_Res
    !  #]
  function GetByteSize_Rayl_Freq_Step_Res() result(c_bytesize)
    !  #[

    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_FAdoxy   + &
                 c_bytelen_Bool*5   + & 
                 c_bytelen_FAdoxy*6 + &
                 GetByteSizeRaylFreqStepDataStat() ! 36 bytes

    ! typical sizes
    ! memory size = 8 + 4*5 + 8*6 +36 = 112 bytes
    ! file   size = 8 + 1*5 + 8*6 +36 =  97 bytes
    
  end function GetByteSize_Rayl_Freq_Step_Res
    !  #]
  !---------------------------------
  subroutine Init_Mie_Freq_Step_Res(Mie_Freq_Step_Res)
    !  #[
    TYPE(Mie_Freq_Step_Res_type), intent(out) :: Mie_Freq_Step_Res

    Mie_Freq_Step_Res%Freq_Offset             = missing_indicator_FAdoxy
    Mie_Freq_Step_Res%Freq_Valid              = .FALSE.
    Mie_Freq_Step_Res%Meas_Resp_Valid         = .FALSE.
    Mie_Freq_Step_Res%Ref_Pulse_Resp_Valid    = .FALSE.
    Mie_Freq_Step_Res%Meas_Resp               = missing_indicator_FAdoxy
    Mie_Freq_Step_Res%Meas_Err_Mie_Resp       = missing_indicator_FAdoxy
    Mie_Freq_Step_Res%Ref_Pulse_Resp          = missing_indicator_FAdoxy
    Mie_Freq_Step_Res%Ref_Pulse_Err_Mie_Resp  = missing_indicator_FAdoxy
    call Init_Mie_Freq_Step_Data_Stat(Mie_Freq_Step_Res%Mie_Freq_Step_Data_Stat)

  end subroutine Init_Mie_Freq_Step_Res
    !  #]
  subroutine Print_Mie_Freq_Step_Res(Mie_Freq_Step_Res, prefix, error_flag)
    !  #[
    TYPE(Mie_Freq_Step_Res_type), &
                      intent(in)  :: Mie_Freq_Step_Res  ! input
    character(len=*), intent(in)  :: prefix             ! input
    integer,          intent(out) :: error_flag         ! output

    call AsciiWrite_Mie_Freq_Step_Res(Mie_Freq_Step_Res, fileunit_stdout, &
                                      prefix, error_flag)

  end subroutine Print_Mie_Freq_Step_Res
    !  #]
  subroutine AsciiWrite_Mie_Freq_Step_Res(Mie_Freq_Step_Res, fileunit, &
                                          prefix, error_flag)
    !  #[
    TYPE(Mie_Freq_Step_Res_type), &
                      intent(in)  :: Mie_Freq_Step_Res ! input
    integer,          intent(in)  :: fileunit           ! input
    character(len=*), intent(in)  :: prefix             ! input
    integer,          intent(out) :: error_flag         ! output

    ! local variables
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy
    character(len=10)                 :: str_Valid

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Mie_Freq_Step_Res%Freq_Offset, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Freq_Offset             = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    if (Mie_Freq_Step_Res%Freq_Valid) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Freq_Valid              = "//trim(str_Valid)

    if (Mie_Freq_Step_Res%Meas_Resp_Valid) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Resp_Valid         = "//trim(str_Valid)

    if (Mie_Freq_Step_Res%Ref_Pulse_Resp_Valid) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Resp_Valid    = "//trim(str_Valid)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Mie_Freq_Step_Res%Meas_Resp, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Resp               = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Freq_Step_Res%Meas_Err_Mie_Resp, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Err_Mie_Resp       = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Freq_Step_Res%Ref_Pulse_Resp, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Resp          = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Freq_Step_Res%Ref_Pulse_Err_Mie_Resp, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Err_Mie_Resp  = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call AsciiWrite_MieFreqStepDataStat( &
         Mie_Freq_Step_Res%Mie_Freq_Step_Data_Stat,&
         fileunit, trim(prefix)//"%Freq_Step_Data_Stat",error_flag)
    if (error_flag .ne. no_error) return

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Mie_Freq_Step_Res: "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Mie_Freq_Step_Res
    !  #]
  subroutine Read_Mie_Freq_Step_Res(Mie_Freq_Step_Res,fileunit,error_flag)
    !  #[
    TYPE(Mie_Freq_Step_Res_type), &
             intent(out) :: Mie_Freq_Step_Res
    !integer, intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag

    ! local variable
    real(FAdoxy) :: value_FAdoxy
    logical      :: value_logical

    error_flag = no_error

    ! Frequency_Offset
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Freq_Step_Res%Freq_Offset = value_FAdoxy
           
    ! Frequency_Valid
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Freq_Step_Res%Freq_Valid = value_logical
       
    ! Measurement_Response_Valid
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Freq_Step_Res%Meas_Resp_Valid = value_logical
       
    ! Reference_Pulse_Response_Valid
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Freq_Step_Res%Ref_Pulse_Resp_Valid = value_logical
       
    ! Measurement_Response
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Freq_Step_Res%Meas_Resp = value_FAdoxy
       
    ! Measurement_Error_Mie_Response
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Freq_Step_Res%Meas_Err_Mie_Resp = value_FAdoxy
    
    ! Reference_Pulse_Response
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Freq_Step_Res%Ref_Pulse_Resp = value_FAdoxy
    
    ! Reference_Pulse_Error_Mie_Response
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Freq_Step_Res%Ref_Pulse_Err_Mie_Resp = value_FAdoxy

    ! Mie_Frequency_Step_Data_Statistics
    call Read_Mie_Freq_Step_Data_Stat( & 
         Mie_Freq_Step_Res%Mie_Freq_Step_Data_Stat, &
         fileunit, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Read_Mie_Freq_Step_Res
    !  #]
  subroutine Write_Mie_Freq_Step_Res(Mie_Freq_Step_Res,fileunit,error_flag)
    !  #[
    TYPE(Mie_Freq_Step_Res_type), &
             intent(in)  :: Mie_Freq_Step_Res
    !integer, intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag

    error_flag = no_error

    ! Frequency_Offset
    call write_FAdoxy_to_bin_file(fileunit, &
              Mie_Freq_Step_Res%Freq_Offset, error_flag)
    IF (error_flag .ne. no_error) return
           
    ! Frequency_Valid
    call write_Boolean_to_bin_file(fileunit, &
              Mie_Freq_Step_Res%Freq_Valid, error_flag)
    IF (error_flag .ne. no_error) return
       
    ! Measurement_Response_Valid
    call write_Boolean_to_bin_file(fileunit, &
              Mie_Freq_Step_Res%Meas_Resp_Valid, error_flag)
    IF (error_flag .ne. no_error) return
       
    ! Reference_Pulse_Response_Valid
    call write_Boolean_to_bin_file(fileunit, &
              Mie_Freq_Step_Res%Ref_Pulse_Resp_Valid, error_flag)
    IF (error_flag .ne. no_error) return
       
    ! Measurement_Response
    call write_FAdoxy_to_bin_file(fileunit, &
              Mie_Freq_Step_Res%Meas_Resp, error_flag)
    IF (error_flag .ne. no_error) return
       
    ! Measurement_Error_Mie_Response
    call write_FAdoxy_to_bin_file(fileunit, &
              Mie_Freq_Step_Res%Meas_Err_Mie_Resp, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Reference_Pulse_Response
    call write_FAdoxy_to_bin_file(fileunit, &
              Mie_Freq_Step_Res%Ref_Pulse_Resp, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Reference_Pulse_Error_Mie_Response
    call write_FAdoxy_to_bin_file(fileunit, &
              Mie_Freq_Step_Res%Ref_Pulse_Err_Mie_Resp, error_flag)
    IF (error_flag .ne. no_error) return

    ! Mie_Frequency_Step_Data_Statistics
    call Write_Mie_Freq_Step_Data_Stat( & 
            Mie_Freq_Step_Res%Mie_Freq_Step_Data_Stat, &
            fileunit, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Mie_Freq_Step_Res
    !  #]
  function GetByteSize_Mie_Freq_Step_Res() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_FAdoxy   + &
                 c_bytelen_Bool*3   + & 
                 c_bytelen_FAdoxy*4 + &
                 GetByteSize_MieFreqStepDataStat() ! 32 bytes

    ! typical sizes
    ! memory size = 8 + 4*3 + 8*4 +32 = 84 bytes
    ! file   size = 8 + 1*3 + 8*4 +32 = 75 bytes
    
  end function GetByteSize_Mie_Freq_Step_Res
    !  #]
  !---------------------------------
  subroutine Init_Rayl_Resp_Calib_Data(Rayl_Resp_Calib_Data)
    !  #[

    TYPE(Rayl_Resp_Calib_Data_type), intent(out) :: Rayl_Resp_Calib_Data

    Rayl_Resp_Calib_Data%Calib_Valid = .FALSE.
    Rayl_Resp_Calib_Data%Ground_Calibration_Valid = .FALSE.
    Rayl_Resp_Calib_Data%Num_Rayleigh_Results = missing_indicator_IntAus
    Rayl_Resp_Calib_Data%Num_Rayleigh_Ground_Results = missing_indicator_IntAus
    nullify(Rayl_Resp_Calib_Data%Rayl_Freq_Step_Res)
    Rayl_Resp_Calib_Data%Num_Fit_Coefficients = 0
    call Init_Rayl_Meas_Resp_Calib(Rayl_Resp_Calib_Data%Rayl_Meas_Resp_Calib)
    call Init_Rayl_Grnd_Meas_Resp_Calib(Rayl_Resp_Calib_Data%Rayl_Grnd_Meas_Resp_Calib)
    call Init_Rayl_Ref_Pulse_Resp_Calib(Rayl_Resp_Calib_Data%Rayl_Ref_Pulse_Resp_Calib)
    call Init_Meas_Calib_Valid(Rayl_Resp_Calib_Data%Meas_Calib_Valid)
    call Init_Meas_Calib_Valid(Rayl_Resp_Calib_Data%Ground_Meas_Calib_Valid)
    call Init_Ref_Pulse_Calib_Valid(Rayl_Resp_Calib_Data%Ref_Pulse_Calib_Valid)

  end subroutine Init_Rayl_Resp_Calib_Data

    !  #]
  subroutine Allocate_Rayl_Resp_Calib_Data(Rayl_Resp_Calib_Data, &
                                           NumFreqSteps, error_flag)
    !  #[

    TYPE(Rayl_Resp_Calib_Data_type), intent(inout) :: Rayl_Resp_Calib_Data
    integer,                         intent(in)    :: NumFreqSteps ! input
    integer,                         intent(out)   :: error_flag ! output

    ! local variables
    integer :: i, AllocStatus

    ! allocate and init the frequency array
    ! (mainly to allow the testprogram to create a dummy L1B datastructure)
    
    error_flag = no_error

    if (NumFreqSteps .gt. maxnumRRCFreqSteps) then
       call logmsg(log_error,"Error in Allocate_Rayl_Resp_Calib_Data: "//&
            "NumFreqSteps must not be larger than maxnumRRCFreqSteps!")
       error_flag = error_programming
       return
    end if

    Rayl_Resp_Calib_Data%Num_Rayleigh_Results = int(NumFreqSteps,IntAus)

    if (NumFreqSteps .gt. 0) then
       ! allocate the Rayl_Freq_Step_Res array
       allocate(Rayl_Resp_Calib_Data%Rayl_Freq_Step_Res(NumFreqSteps),&
            stat=AllocStatus)
       if (AllocStatus .ne. 0) then
          call logmsg(log_error,"Allocation error in Allocate_Rayl_Freq_Steps")
          error_flag = error_allocate
          return
       end if
       
       ! initialise the frequency array
       do i = 1, NumFreqSteps
          call Init_Rayl_Freq_Step_Res(&
                    Rayl_Resp_Calib_Data%Rayl_Freq_Step_Res(i))
       end do
    else
       nullify(Rayl_Resp_Calib_Data%Rayl_Freq_Step_Res)
    end if
  end subroutine Allocate_Rayl_Resp_Calib_Data

    !  #]
  subroutine Delete_Rayl_Resp_Calib_Data(Rayl_Resp_Calib_Data)
    !  #[
    TYPE(Rayl_Resp_Calib_Data_type), intent(inout) :: Rayl_Resp_Calib_Data

    if (associated(Rayl_Resp_Calib_Data%Rayl_Freq_Step_Res)) then
       deallocate(Rayl_Resp_Calib_Data%Rayl_Freq_Step_Res)
    end if

  end subroutine Delete_Rayl_Resp_Calib_Data
    !  #]
  subroutine Print_Rayl_Resp_Calib_Data(Rayl_Resp_Calib_Data, &
                                        prefix, PrintAll, error_flag)
    !  #[
    TYPE(Rayl_Resp_Calib_Data_type), &
                      intent(in)  :: Rayl_Resp_Calib_Data ! input
    character(len=*), intent(in)  :: prefix               ! input
    logical,          intent(in)  :: PrintAll             ! input
    integer,          intent(out) :: error_flag           ! output


    call AsciiWrite_Rayl_Resp_Calib_Data(Rayl_Resp_Calib_Data, &
                     fileunit_stdout, prefix, PrintAll, error_flag)

  end subroutine Print_Rayl_Resp_Calib_Data
    !  #]
  subroutine AsciiWrite_Rayl_Resp_Calib_Data(Rayl_Resp_Calib_Data, fileunit, &
                                             prefix, PrintAll, error_flag)
    !  #[
    TYPE(Rayl_Resp_Calib_Data_type), &
                      intent(in)  :: Rayl_Resp_Calib_Data ! input
    integer,          intent(in)  :: fileunit             ! input
    character(len=*), intent(in)  :: prefix               ! input
    logical,          intent(in)  :: PrintAll             ! input
    integer,          intent(out) :: error_flag           ! output

    ! local variables
    integer           :: i,s,step
    character(len=10) :: str_Valid
    character(len=2)  :: str_cntr
    character(len=maxlen_IntAus) :: str_IntAus

    error_flag = no_error

    if (Rayl_Resp_Calib_Data%Calib_Valid) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Calib_Valid = "//trim(str_Valid)

    if (Rayl_Resp_Calib_Data%Ground_Calibration_Valid) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ground_Calibration_Valid = "//trim(str_Valid)

    call SetIntAus_or_Missing(Rayl_Resp_Calib_Data%Num_Rayleigh_Results,&
                              str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Rayleigh_Results = "//trim(str_IntAus)

    call SetIntAus_or_Missing(Rayl_Resp_Calib_Data%Num_Rayleigh_Ground_Results,&
                              str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Rayleigh_Ground_Results = "//trim(str_IntAus)

    if (associated(Rayl_Resp_Calib_Data%Rayl_Freq_Step_Res)) then
       s = Rayl_Resp_Calib_Data%Num_Rayleigh_Results
       IF (PrintAll .or. (s .le. 1) ) THEN
          step = 1
       ELSE
          step = s-1
       END IF
       DO i=1,s,step
          write(str_cntr,"(i2.2)",err=998) i
          call AsciiWrite_Rayl_Freq_Step_Res(&
               Rayl_Resp_Calib_Data%Rayl_Freq_Step_Res(i),&
               fileunit,trim(prefix)//"%Rayl_Freq_Step_Res("//trim(str_cntr)//")",&
               error_flag)
          if (error_flag .ne. no_error) return
       ENDDO
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayl_Freq_Step_Res [seems not associated]"
    end if
    
    call SetIntAus_or_Missing(Rayl_Resp_Calib_Data%Num_Fit_Coefficients,&
                              str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Fit_Coefficients = "//trim(str_IntAus)

    call AsciiWrite_Rayl_Meas_Resp_Calib(&
              Rayl_Resp_Calib_Data%Rayl_Meas_Resp_Calib,fileunit,&
              trim(prefix)//"%Rayl_Meas_Resp_Calib",error_flag)
    if (error_flag .ne. no_error) return

    call AscWr_Rayl_Grnd_Meas_Resp_Calib(&
         Rayl_Resp_Calib_Data%Rayl_Grnd_Meas_Resp_Calib,fileunit,&
         trim(prefix)//"Rayl_Grnd_Meas_Resp_Calib",error_flag)
    if (error_flag .ne. no_error) return

    call AsciiWrite_RaylRefPulseRespCal(&
              Rayl_Resp_Calib_Data%Rayl_Ref_Pulse_Resp_Calib,fileunit,&
              trim(prefix)//"Rayl_Ref_Pulse_Resp_Calib",error_flag)
    if (error_flag .ne. no_error) return

    call AsciiWrite_Meas_Calib_Valid(&
              Rayl_Resp_Calib_Data%Meas_Calib_Valid,fileunit,&
              trim(prefix)//"%Meas_Calib_Valid",error_flag)
    if (error_flag .ne. no_error) return

    call AsciiWrite_Meas_Calib_Valid(&
              Rayl_Resp_Calib_Data%Ground_Meas_Calib_Valid,fileunit,&
              trim(prefix)//"%Ground_Meas_Calib_Valid",error_flag)
    if (error_flag .ne. no_error) return

    call AsciiWrite_Ref_Pulse_Cal_Valid(&
              Rayl_Resp_Calib_Data%Ref_Pulse_Calib_Valid,fileunit,&
              trim(prefix)//"%Ref_Pulse_Calib_Valid",error_flag)
    if (error_flag .ne. no_error) return

    return

998 call logmsg(log_error,"conversion error in "//&
         "AsciiWrite_Rayl_Resp_Calib_Data: "//&
         "could not convert the counter i to a 2 char string ..")
    error_flag = error_writing_file
    return
    
999 call logmsg(log_error,"ERROR in AsciiWrite_Rayl_Resp_Calib_Data: "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Rayl_Resp_Calib_Data
    !  #]
  subroutine Read_Rayl_Resp_Calib_Data(Rayl_Resp_Calib_Data,fileunit,error_flag)
    !  #[
    TYPE(Rayl_Resp_Calib_Data_type), &
             intent(out) :: Rayl_Resp_Calib_Data ! result
    !integer, intent(in)  :: fileunit             ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag           ! result

    ! local variables
    integer      :: i,s,AllocStatus
    logical      :: value_logical
    character(len=35) :: txt1, txt2

    error_flag = no_error

    ! Calibration_Valid
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Resp_Calib_Data%Calib_Valid = value_logical

    ! Ground_Calibration_Valid
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Rayl_Resp_Calib_Data%Ground_Calibration_Valid = value_logical

    ! Num_Rayleigh_Results
    call read_IntAus_from_bin_file(fileunit, &
         Rayl_Resp_Calib_Data%Num_Rayleigh_Results, error_flag)
    IF (error_flag .ne. no_error) return

    ! Num_Rayleigh_Ground_Results
    call read_IntAus_from_bin_file(fileunit, &
         Rayl_Resp_Calib_Data%Num_Rayleigh_Ground_Results, error_flag)
    IF (error_flag .ne. no_error) return

    ! Rayl_Frequency_Step_Results
    s = Rayl_Resp_Calib_Data%Num_Rayleigh_Results ! type is IntAus

    ! sanity check
    if (s .ne. missing_indicator_IntAus) then
       if (s .gt. maxnumRRCFreqSteps) then
          write(txt1,*,err=998) maxnumRRCFreqSteps
          write(txt2,*,err=999) Rayl_Resp_Calib_Data%Num_Rayleigh_Results
          call logmsg(log_error,"Error in Read_Rayl_Resp_Calib_Data: "//&
               "Rayl_Resp_Calib_Data%Num_Rayleigh_Results too large. "//&
               "maximum allowed value is "//trim(txt1)//" but its current "//&
               "value seems to be "//trim(txt2))
          error_flag = error_reading_file
          return
       end if
    end if

    ! allocate the Rayl_Freq_Step_Res array
    allocate(Rayl_Resp_Calib_Data%Rayl_Freq_Step_Res(s),&
             stat=AllocStatus)
    if (AllocStatus .ne. 0) then
       call logmsg(log_error,"Allocation error in Read_Rayl_Resp_Calib_Data")
       error_flag = error_allocate
       return
    end if

    ! initialise the frequency array
    do i = 1, s
       call Init_Rayl_Freq_Step_Res(Rayl_Resp_Calib_Data%Rayl_Freq_Step_Res(i))
    end do

    ! read the frequency array
    do i = 1, s
       call Read_Rayl_Freq_Step_Res(Rayl_Resp_Calib_Data%Rayl_Freq_Step_Res(i),&
                                    fileunit,error_flag)
       IF (error_flag .ne. no_error) return
    enddo

    ! Num_Fit_Coefficients
    call read_IntAus_from_bin_file(fileunit, &
         Rayl_Resp_Calib_Data%Num_Fit_Coefficients, error_flag)
    IF (error_flag .ne. no_error) return

    ! Rayl_Measurement_Response_Calibration
    call Read_Rayl_Meas_Resp_Calib(&
                        Rayl_Resp_Calib_Data%Rayl_Meas_Resp_Calib,&
                        fileunit,error_flag)
    IF (error_flag .ne. no_error) return

    ! Rayl_Grnd_Meas_Resp_Calib
    call Read_Rayl_Grnd_Meas_Resp_Calib(&
                        Rayl_Resp_Calib_Data%Rayl_Grnd_Meas_Resp_Calib,&
                        fileunit,error_flag)
    IF (error_flag .ne. no_error) return

    ! Rayl_Ref_Pulse_Resp_Calib
    call Read_Rayl_Ref_Pulse_Resp_Calib(&
                        Rayl_Resp_Calib_Data%Rayl_Ref_Pulse_Resp_Calib,&
                        fileunit,error_flag)
    IF (error_flag .ne. no_error) return

    ! Measurement_Calibration_Validity
    call Read_Meas_Calib_Valid(Rayl_Resp_Calib_Data%Meas_Calib_Valid, &
         fileunit, error_flag)
    IF (error_flag .ne. no_error) return

    ! Ground_Meas_Calib_Valid
    call Read_Meas_Calib_Valid(Rayl_Resp_Calib_Data%Ground_Meas_Calib_Valid, &
         fileunit, error_flag)
    IF (error_flag .ne. no_error) return

    ! Reference_Pulse_Calibration_Validity
    call Read_Ref_Pulse_Calib_Valid(Rayl_Resp_Calib_Data%Ref_Pulse_Calib_Valid, &
         fileunit, error_flag)
    IF (error_flag .ne. no_error) return

    return

998 call logmsg(log_error,"Error in Read_Rayl_Resp_Calib_Data: "//&
         "could not convert integer maxnumRRCFreqSteps to a string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"Error in Read_Rayl_Resp_Calib_Data: could not "//&
         "convert integer Rayl_Resp_Calib_Data%Num_Rayleigh_Results "//&
         "to a string")
    error_flag = error_programming
    return

  end subroutine Read_Rayl_Resp_Calib_Data
    !  #]
  subroutine Write_Rayl_Resp_Calib_Data(Rayl_Resp_Calib_Data,fileunit,error_flag)
    !  #[
    TYPE(Rayl_Resp_Calib_Data_type), &
             intent(in)  :: Rayl_Resp_Calib_Data ! input
    !integer, intent(in)  :: fileunit             ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag           ! result

    ! local variables
    integer      :: i,s

    error_flag = no_error

    ! Calibration_Valid
    call write_Boolean_to_bin_file(fileunit, &
              Rayl_Resp_Calib_Data%Calib_Valid, error_flag)
    IF (error_flag .ne. no_error) return

    ! Ground_Calibration_Valid
    call write_Boolean_to_bin_file(fileunit, &
              Rayl_Resp_Calib_Data%Ground_Calibration_Valid, error_flag)
    IF (error_flag .ne. no_error) return

    ! Num_Rayleigh_Results
    call write_IntAus_to_bin_file(fileunit, &
              Rayl_Resp_Calib_Data%Num_Rayleigh_Results, error_flag)
    IF (error_flag .ne. no_error) return

    ! Num_Rayleigh_Ground_Results
    call write_IntAus_to_bin_file(fileunit, &
              Rayl_Resp_Calib_Data%Num_Rayleigh_Ground_Results, error_flag)
    IF (error_flag .ne. no_error) return

    ! Rayl_Frequency_Step_Results
    s = size(Rayl_Resp_Calib_Data%Rayl_Freq_Step_Res) ! type is IntAus
    
    ! sanity checks
    if (Rayl_Resp_Calib_Data%Num_Rayleigh_Results .eq. &
         missing_indicator_IntAus) then
       call logmsg(log_error,"ERROR in Write_Rayl_Resp_Calib_Data: "//&
            "Rayl_Resp_Calib_Data%Num_Rayleigh_Results seems not yet "//&
            "defined! Cannot write this datastructure to file...")
       error_flag = error_programming
       return
    end if

    if (s .ne. Rayl_Resp_Calib_Data%Num_Rayleigh_Results) then
       call logmsg(log_error,"ERROR in Write_Rayl_Resp_Calib_Data: "//&
            "datastructure seems inconsistent! "//&
            "size(Rayl_Resp_Calib_Data%Rayl_Freq_Step_Res) should be "//&
            "equal to Rayl_Resp_Calib_Data%Num_Rayleigh_Results but "//&
            "this is currently not the case")
       error_flag = error_programming
       return
    end if

    do i = 1, s
       call Write_Rayl_Freq_Step_Res(Rayl_Resp_Calib_Data%Rayl_Freq_Step_Res(i),&
                                     fileunit,error_flag)
       IF (error_flag .ne. no_error) return
    enddo

    ! Num_Fit_Coefficients
    call write_IntAus_to_bin_file(fileunit, &
              Rayl_Resp_Calib_Data%Num_Fit_Coefficients, error_flag)
    IF (error_flag .ne. no_error) return

    ! Rayl_Measurement_Response_Calibration
    call Write_Rayl_Meas_Resp_Calib(&
                        Rayl_Resp_Calib_Data%Rayl_Meas_Resp_Calib,&
                        fileunit, error_flag)
    IF (error_flag .ne. no_error) return

    ! Rayl_Grnd_Meas_Resp_Calib
    call Write_Rayl_Grnd_Meas_Resp_Calib(&
                        Rayl_Resp_Calib_Data%Rayl_Grnd_Meas_Resp_Calib,&
                        fileunit, error_flag)
    IF (error_flag .ne. no_error) return

    ! Rayl_Ref_Pulse_Resp_Calib
    call Write_Rayl_Ref_Pulse_Resp_Cal(&
                        Rayl_Resp_Calib_Data%Rayl_Ref_Pulse_Resp_Calib,&
                        fileunit, error_flag)
    IF (error_flag .ne. no_error) return

    ! Measurement_Calibration_Validity
    call Write_Meas_Calib_Valid(Rayl_Resp_Calib_Data%Meas_Calib_Valid, &
                        fileunit, error_flag)
    IF (error_flag .ne. no_error) return

    ! Ground_Meas_Calib_Valid
    call Write_Meas_Calib_Valid(Rayl_Resp_Calib_Data%Ground_Meas_Calib_Valid, &
                        fileunit, error_flag)
    IF (error_flag .ne. no_error) return

    ! Reference_Pulse_Calibration_Validity
    call Write_Ref_Pulse_Calib_Valid(Rayl_Resp_Calib_Data%Ref_Pulse_Calib_Valid, &
                        fileunit, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Rayl_Resp_Calib_Data
    !  #]
  function GetByteSize_Rayl_Resp_Cal_Data(Rayl_Resp_Calib_Data) result(c_bytesize)
    !  #[

    TYPE(Rayl_Resp_Calib_Data_type), &
         intent(in) :: Rayl_Resp_Calib_Data ! input
    integer         :: c_bytesize           ! result

    c_bytesize = c_bytelen_Bool*2           + & !  2  (8) bytes
         c_bytelen_IntAus*2                 + & !  4  (8) bytes
         size(Rayl_Resp_Calib_Data%Rayl_Freq_Step_Res)*&  ! max. 60*
             GetByteSize_Rayl_Freq_Step_Res()   + & ! 97 (112) bytes
         c_bytelen_IntAus                   + & !  2  (4) bytes
         GetByteSize_Rayl_MeasResp_Calib()  + & ! 80 (80) bytes
         GetByteSize_RaylGrndMeasRespCal()  + & ! 80 (80) bytes
         GetByteSize_RaylRefPulseRespCal()  + & ! 80 (80) bytes
         Get_ByteSize_Meas_Calib_Valid()    + & !  4 (16) bytes
         Get_ByteSize_Meas_Calib_Valid()    + & !  4 (16) bytes
         Get_ByteSize_RefPulseCalibValid()      !  4 (16) bytes
    !    1234567890123456789012345678901
    
    ! typical sizes
    ! memory size = 8+8+40*112+4+80+80+80+16+16+16 = 4788 bytes
    ! file   size = 2+4+40* 97+2+80+80+80+ 4+ 4 +4 = 4140 bytes
    
  end function GetByteSize_Rayl_Resp_Cal_Data
    !  #]
  !---------------------------------
  subroutine Init_Mie_Resp_Calib_Data(Mie_Resp_Calib_Data)
    !  #[
    TYPE(Mie_Resp_Calib_Data_type), intent(out) :: Mie_Resp_Calib_Data

    Mie_Resp_Calib_Data%Calib_Valid = .FALSE.
    Mie_Resp_Calib_Data%Num_Mie_Results = missing_indicator_IntAus
    nullify(Mie_Resp_Calib_Data%Mie_Freq_Step_Res)
    call Init_Mie_Meas_Resp_Calib(Mie_Resp_Calib_Data%Mie_Meas_Resp_Calib)
    call Init_Mie_Ref_Pulse_Resp_Calib(Mie_Resp_Calib_Data%Mie_Ref_Pulse_Resp_Calib)
    call Init_Meas_Calib_Valid(Mie_Resp_Calib_Data%Meas_Calib_Valid)
    call Init_Ref_Pulse_Calib_Valid(Mie_Resp_Calib_Data%Ref_Pulse_Calib_Valid)

  end subroutine Init_Mie_Resp_Calib_Data
    !  #]
  subroutine Allocate_Mie_Resp_Calib_Data(Mie_Resp_Calib_Data, &
                                          NumFreqSteps, error_flag)
    !  #[
    TYPE(Mie_Resp_Calib_Data_type), intent(inout) :: Mie_Resp_Calib_Data
    integer,                        intent(in)    :: NumFreqSteps ! input
    integer,                        intent(out)   :: error_flag ! output

    ! local variables
    integer :: i, AllocStatus

    ! allocate and init the frequency array
    ! (mainly to allow the testprogram to create a dummy L1B datastructure)
    
    error_flag = no_error

    if (NumFreqSteps .gt. maxnumMRCFreqSteps) then
       call logmsg(log_error,"Error in Allocate_Mie_Resp_Calib_Data: "//&
            "NumFreqSteps must not be larger than maxnumMRCFreqSteps!")
       error_flag = error_programming
       return
    end if

    Mie_Resp_Calib_Data%Num_Mie_Results = int(NumFreqSteps,IntAus)

    if (NumFreqSteps .gt. 0) then
       ! allocate the Mie_Freq_Step_Res array
       allocate(Mie_Resp_Calib_Data%Mie_Freq_Step_Res(NumFreqSteps),&
            stat=AllocStatus)
       if (AllocStatus .ne. 0) then
          call logmsg(log_error,"Allocation error in Allocate_Mie_Freq_Steps")
          error_flag = error_allocate
          return
       end if
       
       ! initialise the frequency array
       do i = 1, NumFreqSteps
          call Init_Mie_Freq_Step_Res(Mie_Resp_Calib_Data%Mie_Freq_Step_Res(i))
       end do
    else
       nullify(Mie_Resp_Calib_Data%Mie_Freq_Step_Res)
    end if
  end subroutine Allocate_Mie_Resp_Calib_Data
    !  #]
  subroutine Delete_Mie_Resp_Calib_Data(Mie_Resp_Calib_Data)
    !  #[
    TYPE(Mie_Resp_Calib_Data_type), intent(inout) :: Mie_Resp_Calib_Data

    if (associated(Mie_Resp_Calib_Data%Mie_Freq_Step_Res)) then
       deallocate(Mie_Resp_Calib_Data%Mie_Freq_Step_Res)
    end if

  end subroutine Delete_Mie_Resp_Calib_Data
    !  #]
  subroutine Print_Mie_Resp_Calib_Data(Mie_Resp_Calib_Data, &
                                       prefix, PrintAll, error_flag)
    !  #[
    TYPE(Mie_Resp_Calib_Data_type), &
                      intent(in)  :: Mie_Resp_Calib_Data ! input
    character(len=*), intent(in)  :: prefix              ! input
    logical,          intent(in)  :: PrintAll            ! input
    integer,          intent(out) :: error_flag          ! output

    call AsciiWrite_Mie_Resp_Calib_Data(Mie_Resp_Calib_Data, fileunit_stdout, &
              prefix, PrintAll, error_flag)

  end subroutine Print_Mie_Resp_Calib_Data
    !  #]
  subroutine AsciiWrite_Mie_Resp_Calib_Data(Mie_Resp_Calib_Data, fileunit, &
                                            prefix, PrintAll, error_flag)
    !  #[
    TYPE(Mie_Resp_Calib_Data_type), &
                      intent(in)  :: Mie_Resp_Calib_Data ! input
    integer,          intent(in)  :: fileunit            ! input
    character(len=*), intent(in)  :: prefix              ! input
    logical,          intent(in)  :: PrintAll            ! input
    integer,          intent(out) :: error_flag          ! output

    ! local variables
    integer           :: i,s,step
    character(len=10) :: str_Valid
    character(len=2)  :: str_cntr
    character(len=maxlen_IntAus) :: str_IntAus

    error_flag = no_error

    if (Mie_Resp_Calib_Data%Calib_Valid) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Calib_Valid = "//trim(str_Valid)

    call SetIntAus_or_Missing(Mie_Resp_Calib_Data%Num_Mie_Results,&
                              str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Mie_Results = "//trim(str_IntAus)

    if (associated(Mie_Resp_Calib_Data%Mie_Freq_Step_Res)) then
       s = Mie_Resp_Calib_Data%Num_Mie_Results
       IF (PrintAll .or. (s .le. 1) ) THEN
          step = 1
       ELSE
          step = s-1
       END IF
       DO i=1,s,step
          write(str_cntr,"(i2.2)",err=998) i
          call AsciiWrite_Mie_Freq_Step_Res(&
               Mie_Resp_Calib_Data%Mie_Freq_Step_Res(i),&
               fileunit,trim(prefix)//"%Mie_Freq_Step_Res("//trim(str_cntr)//")",&
               error_flag)
          if (error_flag .ne. no_error) return
       ENDDO
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_Freq_Step_Res [seems not associated]"
    end if

    call AsciiWrite_Mie_Meas_Resp_Calib(&
              Mie_Resp_Calib_Data%Mie_Meas_Resp_Calib,fileunit,&
              trim(prefix)//"%Mie_Meas_Resp_Calib",error_flag)
    if (error_flag .ne. no_error) return

    call AsciiWrite_Mie_RefPulseRespCal(&
              Mie_Resp_Calib_Data%Mie_Ref_Pulse_Resp_Calib,fileunit,&
              trim(prefix)//"Mie_Ref_Pulse_Resp_Calib",error_flag)
    if (error_flag .ne. no_error) return

    call AsciiWrite_Meas_Calib_Valid(&
              Mie_Resp_Calib_Data%Meas_Calib_Valid,fileunit,&
              trim(prefix)//"%Meas_Calib_Valid",error_flag)
    if (error_flag .ne. no_error) return

    call AsciiWrite_Ref_Pulse_Cal_Valid(&
              Mie_Resp_Calib_Data%Ref_Pulse_Calib_Valid,fileunit,&
              trim(prefix)//"%Ref_Pulse_Calib_Valid",error_flag)
    if (error_flag .ne. no_error) return

    return

998 call logmsg(log_error,"conversion error in "//&
         "AsciiWrite_Mie_Resp_Calib_Data: "//&
         "could not convert the counter i to a 2 char string ..")
    error_flag = error_writing_file
    return
    
999 call logmsg(log_error,"ERROR in AsciiWrite_Mie_Resp_Calib_Data: "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Mie_Resp_Calib_Data
    !  #]
  subroutine Read_Mie_Resp_Calib_Data(Mie_Resp_Calib_Data,fileunit,error_flag)
    !  #[
    TYPE(Mie_Resp_Calib_Data_type), &
             intent(out) :: Mie_Resp_Calib_Data ! result
    !integer, intent(in)  :: fileunit            ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag          ! result

    ! local variables
    integer      :: i,s,AllocStatus
    logical      :: value_logical
    character(len=35) :: txt1, txt2

    error_flag = no_error

    ! Calibration_Valid
    call read_Boolean_from_bin_file(fileunit, value_logical, error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Resp_Calib_Data%Calib_Valid = value_logical

    call read_IntAus_from_bin_file(fileunit, &
         Mie_Resp_Calib_Data%Num_Mie_Results, error_flag)
    IF (error_flag .ne. no_error) return

    ! Mie_Frequency_Step_Results
    s = Mie_Resp_Calib_Data%Num_Mie_Results ! type is IntAus

    ! sanity check
    if (s .gt. maxnumMRCFreqSteps) then
       write(txt1,*,err=998) maxnumMRCFreqSteps
       write(txt2,*,err=999) Mie_Resp_Calib_Data%Num_Mie_Results
       call logmsg(log_error,"Error in Read_Mie_Resp_Calib_Data: "//&
            "Mie_Resp_Calib_Data%Num_Mie_Results too large. Maximum "//&
            "allowed value is "//trim(txt1)//" but its current value "//&
            "seems to be "//trim(txt2))
       error_flag = error_reading_file
       return
    end if

    ! allocate the Mie_Freq_Step_Res array
    allocate(Mie_Resp_Calib_Data%Mie_Freq_Step_Res(s),&
             stat=AllocStatus)
    if (AllocStatus .ne. 0) then
       call logmsg(log_error,"Allocation error in Read_Mie_Resp_Calib_Data")
       error_flag = error_allocate
       return
    end if
    
    ! initialise the frequency array
    do i = 1, s
       call Init_Mie_Freq_Step_Res(Mie_Resp_Calib_Data%Mie_Freq_Step_Res(i))
    end do

    do i = 1, s
       call Read_Mie_Freq_Step_Res(Mie_Resp_Calib_Data%Mie_Freq_Step_Res(i),&
                                   fileunit,error_flag)
       IF (error_flag .ne. no_error) return
    enddo

    ! Mie_Measurement_Response_Calibration
    call Read_Mie_Meas_Resp_Calib(Mie_Resp_Calib_Data%Mie_Meas_Resp_Calib,&
                                  fileunit,error_flag)
    IF (error_flag .ne. no_error) return

    ! Mie_Reference_Pulse_Response_Calibration
    call Read_Mie_Ref_Pulse_Resp_Calib(&
                        Mie_Resp_Calib_Data%Mie_Ref_Pulse_Resp_Calib,&
                        fileunit,error_flag)
    IF (error_flag .ne. no_error) return

    ! Measurement_Calibration_Validity
    call Read_Meas_Calib_Valid(Mie_Resp_Calib_Data%Meas_Calib_Valid, &
         fileunit, error_flag)
    IF (error_flag .ne. no_error) return

    ! Reference_Pulse_Calibration_Validity
    call Read_Ref_Pulse_Calib_Valid(Mie_Resp_Calib_Data%Ref_Pulse_Calib_Valid, &
         fileunit, error_flag)
    IF (error_flag .ne. no_error) return

    return

998 call logmsg(log_error,"Error in Read_Mie_Resp_Calib_Data: "//&
         "could not convert integer maxnumMRCFreqSteps to a string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"Error in Read_Mie_Resp_Calib_Data: could not "//&
         "convert integer Mie_Resp_Calib_Data%Num_Mie_Results "//&
         "to a string")
    error_flag = error_programming
    return

  end subroutine Read_Mie_Resp_Calib_Data
    !  #]
  subroutine Write_Mie_Resp_Calib_Data(Mie_Resp_Calib_Data,fileunit,error_flag)
    !  #[
    TYPE(Mie_Resp_Calib_Data_type), &
             intent(in)  :: Mie_Resp_Calib_Data ! result
    !integer, intent(in)  :: fileunit            ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag          ! result

    ! local variables
    integer      :: i,s

    error_flag = no_error

    ! Calibration_Valid
    call write_Boolean_to_bin_file(fileunit, &
              Mie_Resp_Calib_Data%Calib_Valid, error_flag)
    IF (error_flag .ne. no_error) return

    call write_IntAus_to_bin_file(fileunit, &
              Mie_Resp_Calib_Data%Num_Mie_Results, error_flag)
    IF (error_flag .ne. no_error) return

    ! Mie_Frequency_Step_Results
    s = size(Mie_Resp_Calib_Data%Mie_Freq_Step_Res) ! type is IntAus

    ! sanity checks
    if (Mie_Resp_Calib_Data%Num_Mie_Results .eq. &
         missing_indicator_IntAus) then
       call logmsg(log_error,"ERROR in Write_Mie_Resp_Calib_Data: "//&
            "Mie_Resp_Calib_Data%Num_Mie_Results seems not yet "//&
            "defined! Cannot write this datastructure to file...")
       error_flag = error_programming
       return
    end if
    
    if (s .ne. missing_indicator_IntAus) then
       if (s .ne. Mie_Resp_Calib_Data%Num_Mie_Results) then
          call logmsg(log_error,"ERROR in Write_Mie_Resp_Calib_Data: "//&
               "datastructure seems inconsistent! "//&
               "size(Mie_Resp_Calib_Data%Mie_Freq_Step_Res) should be equal "//&
               "to Mie_Resp_Calib_Data%Num_Mie_Results but this is "//&
               "currently not the case")
          error_flag = error_programming
          return
       end if
    end if

    do i = 1, s
       call Write_Mie_Freq_Step_Res(Mie_Resp_Calib_Data%Mie_Freq_Step_Res(i),&
                                    fileunit,error_flag)
       IF (error_flag .ne. no_error) return
    enddo

    ! Mie_Measurement_Response_Calibration
    call Write_Mie_Meas_Resp_Calib(Mie_Resp_Calib_Data%Mie_Meas_Resp_Calib,&
                                   fileunit,error_flag)
    IF (error_flag .ne. no_error) return

    ! Mie_Reference_Pulse_Response_Calibration
    call Write_Mie_Ref_Pulse_Resp_Calib(&
                        Mie_Resp_Calib_Data%Mie_Ref_Pulse_Resp_Calib,&
                        fileunit,error_flag)
    IF (error_flag .ne. no_error) return

    ! Measurement_Calibration_Validity
    call Write_Meas_Calib_Valid(Mie_Resp_Calib_Data%Meas_Calib_Valid, &
                        fileunit, error_flag)
    IF (error_flag .ne. no_error) return

    ! Reference_Pulse_Calibration_Validity
    call Write_Ref_Pulse_Calib_Valid(Mie_Resp_Calib_Data%Ref_Pulse_Calib_Valid, &
                        fileunit, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Mie_Resp_Calib_Data
    !  #]
  function GetByteSize_Mie_Resp_Cal_Data(Mie_Resp_Calib_Data) result(c_bytesize)
    !  #[
    TYPE(Mie_Resp_Calib_Data_type), &
         intent(in) :: Mie_Resp_Calib_Data ! input
    integer         :: c_bytesize          ! result

    c_bytesize = c_bytelen_Bool                            + & !  1 (4) bytes
                 c_bytelen_IntAus                          + & !  2 (4) bytes
                 size(Mie_Resp_Calib_Data%Mie_Freq_Step_Res)*& ! 40*
                     GetByteSize_Mie_Freq_Step_Res()       + & ! 75 (84) bytes
                 GetByteSize_Mie_Meas_Resp_Calib()         + & ! 32 (32) bytes
                 GetByteSize_MieRefPulseRespCal()          + & ! 32 (32) bytes
                 Get_ByteSize_Meas_Calib_Valid()           + & !  4 (16) bytes
                 Get_ByteSize_RefPulseCalibValid()             !  4 (16) bytes

    ! typical sizes
    ! memory size = 4+4+40*84+32+32+16+16 = 3464 bytes
    ! file   size = 1+2+40*75+32+32+ 4+ 4 = 3075 bytes
    
  end function GetByteSize_Mie_Resp_Cal_Data
    !  #]
  !---------------------------------
  subroutine Init_Err_Quant(Err_Quant)
    !  #[
    TYPE(Err_Quant_type), intent(out) :: Err_Quant

    Err_Quant%Mie_Err_Quant_K1 = missing_indicator_FAdoxy
    Err_Quant%Mie_Err_Quant_K2 = missing_indicator_FAdoxy
    Err_Quant%Mie_Err_Quant_K3 = missing_indicator_FAdoxy
    Err_Quant%Rayl_Err_Quant_Ka2 = missing_indicator_FAdoxy
    Err_Quant%Rayl_Err_Quant_Ka3 = missing_indicator_FAdoxy
    Err_Quant%Rayl_Err_Quant_Kb2 = missing_indicator_FAdoxy
    Err_Quant%Rayl_Err_Quant_Kb3 = missing_indicator_FAdoxy

  end subroutine Init_Err_Quant
    !  #]
  subroutine print_Err_Quant(Err_Quant, prefix, error_flag)
    !  #[
    TYPE(Err_Quant_type), intent(in)  :: Err_Quant  ! input
    character(len=*),     intent(in)  :: prefix     ! input
    integer,              intent(out) :: error_flag ! output

    call AsciiWrite_Err_Quant(Err_Quant, fileunit_stdout, &
                              prefix, error_flag)

  end subroutine print_Err_Quant
    !  #]
  subroutine AsciiWrite_Err_Quant(Err_Quant, fileunit, &
                                  prefix, error_flag)
    !  #[
    TYPE(Err_Quant_type), intent(in)  :: Err_Quant  ! input
    integer,              intent(in)  :: fileunit   ! input
    character(len=*),     intent(in)  :: prefix     ! input
    integer,              intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Err_Quant%Mie_Err_Quant_K1, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Err_Quant_K1   = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Err_Quant%Mie_Err_Quant_K2, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Err_Quant_K2   = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Err_Quant%Mie_Err_Quant_K3, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Err_Quant_K3   = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Err_Quant%Rayl_Err_Quant_Ka2, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayl_Err_Quant_Ka2 = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Err_Quant%Rayl_Err_Quant_Ka3, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayl_Err_Quant_Ka3 = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Err_Quant%Rayl_Err_Quant_Kb2, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayl_Err_Quant_Kb2 = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Err_Quant%Rayl_Err_Quant_Kb3, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayl_Err_Quant_Kb3 = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Err_Quant: "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return    

  end subroutine AsciiWrite_Err_Quant
    !  #]
  subroutine Read_Err_Quant(Err_Quant,fileunit,error_flag)
    !  #[
    TYPE(Err_Quant_type), intent(out) :: Err_Quant  ! output
    !integer,              intent(in)  :: fileunit   ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,              intent(out) :: error_flag ! result

    ! local variable
    real(FAdoxy)    :: value_FAdoxy
    
    error_flag = no_error

    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Err_Quant%Mie_Err_Quant_K1 = value_FAdoxy

    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Err_Quant%Mie_Err_Quant_K2 = value_FAdoxy

    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Err_Quant%Mie_Err_Quant_K3 = value_FAdoxy

    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Err_Quant%Rayl_Err_Quant_Ka2 = value_FAdoxy

    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Err_Quant%Rayl_Err_Quant_Ka3 = value_FAdoxy

    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Err_Quant%Rayl_Err_Quant_Kb2 = value_FAdoxy

    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Err_Quant%Rayl_Err_Quant_Kb3 = value_FAdoxy

  end subroutine Read_Err_Quant
    !  #]
  subroutine Write_Err_Quant(Err_Quant,fileunit,error_flag)
    !  #[
    TYPE(Err_Quant_type), intent(in)  :: Err_Quant  ! output
    !integer,              intent(in)  :: fileunit   ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,              intent(out) :: error_flag ! result

    error_flag = no_error

    call write_FAdoxy_to_bin_file(fileunit, &
              Err_Quant%Mie_Err_Quant_K1, error_flag)
    IF (error_flag .ne. no_error) return
 
    call write_FAdoxy_to_bin_file(fileunit, &
              Err_Quant%Mie_Err_Quant_K2, error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit, &
              Err_Quant%Mie_Err_Quant_K3, error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit, &
              Err_Quant%Rayl_Err_Quant_Ka2, error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit, &
              Err_Quant%Rayl_Err_Quant_Ka3, error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit, &
              Err_Quant%Rayl_Err_Quant_Kb2, error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit, &
              Err_Quant%Rayl_Err_Quant_Kb3, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_Err_Quant
    !  #]
  function GetByteSize_Err_Quant() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_FAdoxy*7 ! 7 items in total

    ! typical sizes
    ! memory size = 7*8 = 56 bytes
    ! file   size = 7*8 = 56 bytes
    
  end function GetByteSize_Err_Quant
    !  #]
  !---------------------------------
  subroutine Init_Sat_Char_Data(Sat_Char_Data,error_flag)
    !  #[
    TYPE(Sat_Char_Data_type), intent(out) :: Sat_Char_Data
    integer,                  intent(out) :: error_flag

    error_flag = no_error

    Sat_Char_Data%Laser_Wavelength = missing_indicator_FAdoxy
    call Init_Err_Quant(Sat_Char_Data%Err_Quant)
    Sat_Char_Data%Tripod_Obscur_Corr(:) = missing_indicator_FAdoxy
    Sat_Char_Data%Radiometric_Gain_Mie = missing_indicator_FAdoxy
    Sat_Char_Data%Radiometric_Gain_Rayleigh = missing_indicator_FAdoxy
    Sat_Char_Data%Mie_Time_In_Memory_Zone = missing_indicator_FAdoxy
    Sat_Char_Data%Rayleigh_Time_In_Memory_Zone = missing_indicator_FAdoxy
        
    return

  end subroutine Init_Sat_Char_Data
    !  #]
  subroutine Print_Sat_Char_Data(Sat_Char_Data, prefix, PrintAll, error_flag)
    !  #[
    TYPE(Sat_Char_Data_type), intent(in)  :: Sat_Char_Data ! input
    character(len=*),         intent(in)  :: prefix        ! input
    logical,                  intent(in)  :: PrintAll      ! input
    integer,                  intent(out) :: error_flag    ! output

    call AsciiWrite_Sat_Char_Data(Sat_Char_Data, fileunit_stdout, &
                                  prefix, PrintAll, error_flag)

  end subroutine Print_Sat_Char_Data
    !  #]
  subroutine AsciiWrite_Sat_Char_Data(Sat_Char_Data, fileunit, &
                                      prefix, PrintAll, error_flag)
    !  #[
    TYPE(Sat_Char_Data_type), intent(in)  :: Sat_Char_Data ! input
    integer,                  intent(in)  :: fileunit      ! input
    character(len=*),         intent(in)  :: prefix        ! input
    logical,                  intent(in)  :: PrintAll      ! input
    integer,                  intent(out) :: error_flag    ! output

    ! local variables
    integer                           :: i,s,step
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy
    character(len=2)                  :: str_cntr2

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Sat_Char_Data%Laser_Wavelength, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Laser_Wavelength = "//trim(str_FAdoxy)//" [nm]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call AsciiWrite_Err_Quant(Sat_Char_Data%Err_Quant, fileunit, &
                              trim(prefix)//"%Err_Quant", error_flag)
    if (error_flag .ne. no_error) return

    write(fileunit,"(a)",err=999) "REALACC(12)"

    ! get the size of the array
    s = size(Sat_Char_Data%Tripod_Obscur_Corr)
    IF (PrintAll .or. (s .le. 1) ) THEN
       step = 1
    ELSE
       step = s-1
    END IF
    do i=1,s,step
       write(str_cntr2,"(i2.2)",err=998) i
       call SetFAdoFull_or_Missing(Sat_Char_Data%Tripod_Obscur_Corr(i), &
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Tripod_Obscur_Cor("//&
            trim(str_cntr2)//") = "//trim(str_FAdoxy)
    enddo

    call SetFAdoFull_or_Missing(Sat_Char_Data%Radiometric_Gain_Mie, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Radiometric_Gain_Mie = "//trim(str_FAdoxy)//" [LSB/electron]"

    call SetFAdoFull_or_Missing(Sat_Char_Data%Radiometric_Gain_Rayleigh, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Radiometric_Gain_Rayleigh = "//trim(str_FAdoxy)//" [LSB/electron]"

    call SetFAdoFull_or_Missing(Sat_Char_Data%Mie_Time_In_Memory_Zone, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Time_In_Memory_Zone = "//trim(str_FAdoxy)//" [s]"

    call SetFAdoFull_or_Missing(Sat_Char_Data%Rayleigh_Time_In_Memory_Zone, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_Time_In_Memory_Zone = "//trim(str_FAdoxy)//" [s]"

    write(fileunit,"(a)",err=999) "ENDREALACC"    
    
    return

998 call logmsg(log_error,"conversion error in AsciiWrite_Sat_Char_Data: "//&
                "could not convert the counter i to a 2 char string ..")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Sat_Char_Data: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Sat_Char_Data
    !  #]
  subroutine Read_Sat_Char_Data(Sat_Char_Data,fileunit,error_flag)
    !  #[
    TYPE(Sat_Char_Data_type), &
                     intent(out) :: Sat_Char_Data ! result
    !integer,         intent(in)  :: fileunit      ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,         intent(out) :: error_flag    ! result

    ! local variables
    integer           :: i,s
    real(FAdoxy)      :: value_FAdoxy

    error_flag = no_error

    ! Laser_Wavelength
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Sat_Char_Data%Laser_Wavelength = value_FAdoxy

    ! Error_Quantifiers
    call Read_Err_Quant(Sat_Char_Data%Err_Quant,fileunit,error_flag)
    IF (error_flag .ne. no_error) return

    ! List_of_Tripod_Obscuration_Corrections 
    s = size(Sat_Char_Data%Tripod_Obscur_Corr)
    do i = 1, s
      call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
      IF (error_flag .ne. no_error) return
      Sat_Char_Data%Tripod_Obscur_Corr(i) = value_FAdoxy
    enddo

    ! Radiometric_Gain_Mie
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Sat_Char_Data%Radiometric_Gain_Mie = value_FAdoxy
    
    ! Radiometric_Gain_Rayleigh
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Sat_Char_Data%Radiometric_Gain_Rayleigh = value_FAdoxy
    
    ! Mie_Time_In_Memory_Zone    
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Sat_Char_Data%Mie_Time_In_Memory_Zone = value_FAdoxy
    
    ! Rayleigh_Time_In_Memory_Zone    
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    Sat_Char_Data%Rayleigh_Time_In_Memory_Zone = value_FAdoxy    

    return

  end subroutine Read_Sat_Char_Data
    !  #]
  subroutine Write_Sat_Char_Data(Sat_Char_Data,fileunit,error_flag)
    !  #[
    TYPE(Sat_Char_Data_type), &
                     intent(in)  :: Sat_Char_Data ! input
    !integer,         intent(in)  :: fileunit      ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,         intent(out) :: error_flag    ! result

    ! local variables
    integer         :: i,s

    error_flag = no_error

    ! Laser_Wavelength
    call write_FAdoxy_to_bin_file(fileunit, &
              Sat_Char_Data%Laser_Wavelength, error_flag)
    IF (error_flag .ne. no_error) return

    ! Error_Quantifiers
    call Write_Err_Quant(Sat_Char_Data%Err_Quant,fileunit,error_flag)
    IF (error_flag .ne. no_error) return

    ! List_of_Tripod_Obscuration_Corrections 
    s = size(Sat_Char_Data%Tripod_Obscur_Corr)
    do i = 1, s
      call write_FAdoxy_to_bin_file(fileunit, &
                Sat_Char_Data%Tripod_Obscur_Corr(i), error_flag)
      IF (error_flag .ne. no_error) return
    enddo

    ! Radiometric_Gain_Mie
    call write_FAdoxy_to_bin_file(fileunit, &
              Sat_Char_Data%Radiometric_Gain_Mie, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Radiometric_Gain_Rayleigh
    call write_FAdoxy_to_bin_file(fileunit, &
              Sat_Char_Data%Radiometric_Gain_Rayleigh, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Mie_Time_In_Memory_Zone
    call write_FAdoxy_to_bin_file(fileunit, &
              Sat_Char_Data%Mie_Time_In_Memory_Zone, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Rayleigh_Time_In_Memory_Zone
    call write_FAdoxy_to_bin_file(fileunit, &
              Sat_Char_Data%Rayleigh_Time_In_Memory_Zone, error_flag)
    IF (error_flag .ne. no_error) return
        
  end subroutine Write_Sat_Char_Data
    !  #]
  function GetByteSize_Sat_Char_Data(Sat_Char_Data) result(c_bytesize)
    !  #[
    TYPE(Sat_Char_Data_type), intent(in) :: Sat_Char_Data ! result
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_FAdoxy + &                                  !  8 (8)
                 GetByteSize_Err_Quant() + &                           ! 56 (56)
                 c_bytelen_FAdoxy*&                                    !  8*
                    size(Sat_Char_Data%Tripod_Obscur_Corr) + &         ! 16
                 c_bytelen_FAdoxy*4                                    ! 32

    ! typical sizes
    ! memory size = 8+56+8*16+8*4 = 224 bytes
    ! file   size = 8+56+8*16+8*4 = 224 bytes
    
  end function GetByteSize_Sat_Char_Data
    !  #]
  !---------------------------------
  subroutine Init_HBE_Char_Data(HBE_Char_Data,NF_Order,error_flag)
    !  #[
    TYPE(HBE_Char_Data_type), intent(out) :: HBE_Char_Data
    integer(IntAul),          intent(in)  :: NF_Order
    integer,                  intent(out) :: error_flag

    ! local variables
    integer :: AllocStat, size
    character(len=30) :: txt1, txt2

    error_flag = no_error

    HBE_Char_Data%NF_Order = missing_indicator_IntAul

    if (NF_Order+1 .gt. max_nr_of_harmonic_bias_coeff) then
       write(txt1,*,err=998) max_nr_of_harmonic_bias_coeff-1
       write(txt2,*,err=999) NF_Order
       call logmsg(log_error,"ERROR in Init_HBE_Char_Data: "//&
            "value of NF_Order should never be larger than: "//&
            trim(adjustl(txt1))//" but it seems to be: "//trim(adjustl(txt2)))
       error_flag = error_programming
       return
    end if

    if (NF_Order .gt. 0 ) then
       size = int(NF_Order+1_IntAul)
       allocate(HBE_Char_Data%Mie_harmonic_bias_coeff_A( size),&
                HBE_Char_Data%Mie_harmonic_bias_coeff_B( size),&
                HBE_Char_Data%Rayl_harmonic_bias_coeff_A(size),&
                HBE_Char_Data%Rayl_harmonic_bias_coeff_B(size),&
                stat=AllocStat)
       if (AllocStat .ne. 0) then
          call logmsg(log_error,"Allocation error in Init_HBE_Char_Data")
          error_flag = error_allocate
          return
       end if

       HBE_Char_Data%Mie_harmonic_bias_coeff_A(:)  = missing_indicator_FAdoxy
       HBE_Char_Data%Mie_harmonic_bias_coeff_B(:)  = missing_indicator_FAdoxy
       HBE_Char_Data%Rayl_harmonic_bias_coeff_A(:) = missing_indicator_FAdoxy
       HBE_Char_Data%Rayl_harmonic_bias_coeff_B(:) = missing_indicator_FAdoxy
    else
       nullify(HBE_Char_Data%Mie_harmonic_bias_coeff_A, &
               HBE_Char_Data%Mie_harmonic_bias_coeff_B, &
               HBE_Char_Data%Rayl_harmonic_bias_coeff_A, &
               HBE_Char_Data%Rayl_harmonic_bias_coeff_B)
    end if
    
    return

998 call logmsg(log_error,"ERROR in Init_HBE_Char_Data: could not convert "//&
         "the integer 'max_nr_of_harmonic_bias_coeff-1' to string.")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in Init_HBE_Char_Data: could not convert "//&
         "the integer NF_Order to string.")
    error_flag = error_programming
    return

  end subroutine Init_HBE_Char_Data
    !  #]
  subroutine Delete_HBE_Char_Data(HBE_Char_Data)
    !  #[
    TYPE(HBE_Char_Data_type), intent(inout) :: HBE_Char_Data

    if (associated(HBE_Char_Data%Mie_harmonic_bias_coeff_A)) &
         deallocate(HBE_Char_Data%Mie_harmonic_bias_coeff_A)
    if (associated(HBE_Char_Data%Mie_harmonic_bias_coeff_B)) &
         deallocate(HBE_Char_Data%Mie_harmonic_bias_coeff_B)
    if (associated(HBE_Char_Data%Rayl_harmonic_bias_coeff_A)) &
         deallocate(HBE_Char_Data%Rayl_harmonic_bias_coeff_A)
    if (associated(HBE_Char_Data%Rayl_harmonic_bias_coeff_B)) &
         deallocate(HBE_Char_Data%Rayl_harmonic_bias_coeff_B)

  end subroutine Delete_HBE_Char_Data
    !  #]
  subroutine Print_HBE_Char_Data(HBE_Char_Data, prefix, PrintAll, error_flag)
    !  #[
    TYPE(HBE_Char_Data_type), intent(in)  :: HBE_Char_Data ! input
    character(len=*),         intent(in)  :: prefix        ! input
    logical,                  intent(in)  :: PrintAll      ! input
    integer,                  intent(out) :: error_flag    ! output

    call AsciiWrite_HBE_Char_Data(HBE_Char_Data, fileunit_stdout, &
                                  prefix, PrintAll, error_flag)

  end subroutine Print_HBE_Char_Data
    !  #]
  subroutine AsciiWrite_HBE_Char_Data(HBE_Char_Data, fileunit, &
                                      prefix, PrintAll, error_flag)
    !  #[
    TYPE(HBE_Char_Data_type), intent(in)  :: HBE_Char_Data ! input
    integer,                  intent(in)  :: fileunit      ! input
    character(len=*),         intent(in)  :: prefix        ! input
    logical,                  intent(in)  :: PrintAll      ! input
    integer,                  intent(out) :: error_flag    ! output

    ! local variables
    integer                           :: i,s,step
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy
    character(len=maxlen_IntAul)      :: str_IntAul
    character(len=4)                  :: str_cntr4

    error_flag = no_error

    call SetIntAul_or_Missing(HBE_Char_Data%NF_Order, &
                              str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%NF_Order         = "//trim(str_IntAul)

    ! the safety check, to ensure the amount of fourier oders
    ! never exceeds a value of max_nr_of_harmonic_bias_coeff=1024
    ! has been moved to Init_HBE_Char_Data

    write(fileunit,"(a)",err=999) "REALACC(12)"

    !  #[ asciiwrite Mie_harmonic_bias_coeff_A
    s = size(HBE_Char_Data%Mie_harmonic_bias_coeff_A)
    IF (PrintAll .or. (s .le. 1) ) THEN
       step = 1
    ELSE
       step = s-1
    END IF
    do i=1,s,step
       write(str_cntr4,"(i4.4)",err=997) i
       call SetFAdoFull_or_Missing(HBE_Char_Data%Mie_harmonic_bias_coeff_A(i), &
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_harmonic_bias_coeff_A("//&
            trim(str_cntr4)//") = "//trim(str_FAdoxy)
    enddo
    !  #]
    !  #[ asciiwrite Mie_harmonic_bias_coeff_B
    s = size(HBE_Char_Data%Mie_harmonic_bias_coeff_B)
    IF (PrintAll .or. (s .le. 1) ) THEN
       step = 1
    ELSE
       step = s-1
    END IF
    do i=1,s,step
       write(str_cntr4,"(i4.4)",err=997) i
       call SetFAdoFull_or_Missing(HBE_Char_Data%Mie_harmonic_bias_coeff_B(i), &
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_harmonic_bias_coeff_B("//&
            trim(str_cntr4)//") = "//trim(str_FAdoxy)
    enddo
    !  #]
    !  #[ asciiwrite Rayl_harmonic_bias_coeff_A
    s = size(HBE_Char_Data%Rayl_harmonic_bias_coeff_A)
    IF (PrintAll .or. (s .le. 1) ) THEN
       step = 1
    ELSE
       step = s-1
    END IF
    do i=1,s,step
       write(str_cntr4,"(i4.4)",err=997) i
       call SetFAdoFull_or_Missing(HBE_Char_Data%Rayl_harmonic_bias_coeff_A(i), &
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayl_harmonic_bias_coeff_A("//&
            trim(str_cntr4)//") = "//trim(str_FAdoxy)
    enddo
    !  #]
    !  #[ asciiwrite Rayl_harmonic_bias_coeff_B
    s = size(HBE_Char_Data%Rayl_harmonic_bias_coeff_B)
    IF (PrintAll .or. (s .le. 1) ) THEN
       step = 1
    ELSE
       step = s-1
    END IF
    do i=1,s,step
       write(str_cntr4,"(i4.4)",err=997) i
       call SetFAdoFull_or_Missing(HBE_Char_Data%Rayl_harmonic_bias_coeff_B(i), &
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayl_harmonic_bias_coeff_B("//&
            trim(str_cntr4)//") = "//trim(str_FAdoxy)
    enddo
    !  #]

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

997 call logmsg(log_error,"conversion error in AsciiWrite_HBE_Char_Data: "//&
                "could not convert the counter i to a 4 char string ..")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_HBE_Char_Data: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_HBE_Char_Data
    !  #]
  subroutine Read_HBE_Char_Data(HBE_Char_Data,fileunit,NF_Order_Max,error_flag)
    !  #[
    TYPE(HBE_Char_Data_type), &
                     intent(out) :: HBE_Char_Data ! result
    !integer,         intent(in)  :: fileunit      ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer(IntAul), intent(in)  :: NF_Order_Max  ! input (found in SPH)
    integer,         intent(out) :: error_flag    ! result

    ! local variables
    integer(IntAul)   :: value_IntAul
    integer           :: i,s
    real(FAdoxy)      :: value_FAdoxy
    character(len=30) :: txt1, txt2

    error_flag = no_error

    call read_IntAul_from_bin_file(fileunit, value_IntAul, error_flag)
    IF (error_flag .ne. no_error) return
    HBE_Char_Data%NF_Order = value_IntAul
    IF (HBE_Char_Data%NF_Order .ne. NF_Order_Max) THEN
       write(txt1,*,err=996) HBE_Char_Data%NF_Order
       write(txt2,*,err=997) NF_Order_Max
       call logmsg(log_error,"ERROR in Read_HBE_Char_Data: "//&
            "NF_Order found in HBE_Char_Data differs from SPH "//&
            "HBE_Char_Data%NF_Order = "//trim(adjustl(txt1))//&
            " SPH%NF_Order_Max       = "//trim(adjustl(txt2)))
       error_flag = error_reading_file
       return
    END IF

    ! this is required because the structure found in the file cannot hold more
    ! than 1024 elements
    if (HBE_Char_Data%NF_Order .gt. max_nr_of_harmonic_bias_coeff) then
       write(txt1,*,err=998) max_nr_of_harmonic_bias_coeff
       write(txt2,*,err=999) HBE_Char_Data%NF_Order
       call logmsg(log_error,"ERROR in HBE_Sat_Char_Data: "//&
            "NF_Order may never exceed max_nr_of_harmonic_bias_coeff = "//&
            trim(adjustl(txt1))//&
            "but the current value seems to be: "//trim(adjustl(txt2)))
       error_flag = error_reading_file
       return
    end if

    s = int(NF_Order_Max+1_IntAul)
    do i = 1, s
      call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
      IF (error_flag .ne. no_error) return
      HBE_Char_Data%Mie_harmonic_bias_coeff_A(i) = value_FAdoxy
    enddo
    do i = 1, s
      call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
      IF (error_flag .ne. no_error) return
      HBE_Char_Data%Mie_harmonic_bias_coeff_B(i) = value_FAdoxy
    enddo
    do i = 1, s
      call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
      IF (error_flag .ne. no_error) return
      HBE_Char_Data%Rayl_harmonic_bias_coeff_A(i) = value_FAdoxy
    enddo
    do i = 1, s
      call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
      IF (error_flag .ne. no_error) return
      HBE_Char_Data%Rayl_harmonic_bias_coeff_B(i) = value_FAdoxy
    enddo

    return

996 call logmsg(log_error,"ERROR in Read_HBE_Char_Data: could not convert "//&
         "the integer HBE_Char_Data%NF_Order to string.")
    error_flag = error_programming
    return

997 call logmsg(log_error,"ERROR in Read_HBE_Char_Data: could not convert "//&
         "the integer NF_Order_Max to string.")
    error_flag = error_programming
    return

998 call logmsg(log_error,"ERROR in Read_HBE_Char_Data: could not convert "//&
         "the integer HBE_Char_Data%NF_Order to string.")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in Read_HBE_Char_Data: could not convert "//&
         "the integer HBE_Char_Data%NF_Order to string.")
    error_flag = error_programming
    return

  end subroutine Read_HBE_Char_Data 
    !  #]
  subroutine Write_HBE_Char_Data(HBE_Char_Data,fileunit,error_flag)
    !  #[
    TYPE(HBE_Char_Data_type), &
                     intent(in)  :: HBE_Char_Data ! input
    !integer,         intent(in)  :: fileunit      ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,         intent(out) :: error_flag    ! result

    ! local variables
    integer         :: i,s

    error_flag = no_error

    call write_IntAul_to_bin_file(fileunit, &
              HBE_Char_Data%NF_Order, error_flag)
    IF (error_flag .ne. no_error) return

    s = size(HBE_Char_Data%Mie_harmonic_bias_coeff_A)
    do i = 1, s
      call write_FAdoxy_to_bin_file(fileunit, &
                HBE_Char_Data%Mie_harmonic_bias_coeff_A(i), error_flag)
      IF (error_flag .ne. no_error) return
    enddo
    do i = 1, s
      call write_FAdoxy_to_bin_file(fileunit, &
                HBE_Char_Data%Mie_harmonic_bias_coeff_B(i), error_flag)
      IF (error_flag .ne. no_error) return
    enddo
    do i = 1, s
      call write_FAdoxy_to_bin_file(fileunit, &
                HBE_Char_Data%Rayl_harmonic_bias_coeff_A(i), error_flag)
      IF (error_flag .ne. no_error) return
    enddo
    do i = 1, s
      call write_FAdoxy_to_bin_file(fileunit, &
                HBE_Char_Data%Rayl_harmonic_bias_coeff_B(i), error_flag)
      IF (error_flag .ne. no_error) return
    enddo

  end subroutine Write_HBE_Char_Data
    !  #]
  function GetByteSize_HBE_Char_Data(HBE_Char_Data) result(c_bytesize)
    !  #[
    TYPE(HBE_Char_Data_type), intent(in) :: HBE_Char_Data ! result
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_IntAul + &                                  !  4 (8)
                 c_bytelen_FAdoxy*&                                    !  8*
                    size(HBE_Char_Data%Mie_harmonic_bias_coeff_A) + &  !  1024
                 c_bytelen_FAdoxy*&                                    !  8*
                    size(HBE_Char_Data%Mie_harmonic_bias_coeff_B) + &  !  1024
                 c_bytelen_FAdoxy*&                                    !  8*
                    size(HBE_Char_Data%Rayl_harmonic_bias_coeff_A) + & !  1024
                 c_bytelen_FAdoxy*&                                    !  8*
                    size(HBE_Char_Data%Rayl_harmonic_bias_coeff_B)     !  1024

    ! typical sizes
    ! memory size = 8+4*8*1024 = 32776 bytes
    ! file   size = 4+4*8*1024 = 32772 bytes
    
  end function GetByteSize_HBE_Char_Data    
    !  #]
  !---------------------------------
  subroutine Init_RDB_Char_Data(RDB_Char_Data)
    !  #[
    TYPE(RDB_Char_Data_type), intent(out) :: RDB_Char_Data

    RDB_Char_Data%Rayleigh_Slope_OffNadir = missing_indicator_FAdoxy
    RDB_Char_Data%Mie_Slope_OffNadir = missing_indicator_FAdoxy 
    RDB_Char_Data%Rayleigh_Slope_Nadir = missing_indicator_FAdoxy
    RDB_Char_Data%Mie_Slope_Nadir = missing_indicator_FAdoxy
    RDB_Char_Data%Zero_Reference_Range_OffNadir = missing_indicator_FAdoxy
    RDB_Char_Data%Zero_Reference_Range_Nadir = missing_indicator_FAdoxy   
        
    return

  end subroutine Init_RDB_Char_Data  
    !  #]
  subroutine Print_RDB_Char_Data(RDB_Char_Data, prefix, error_flag)
    !  #[
    TYPE(RDB_Char_Data_type), intent(in)  :: RDB_Char_Data ! input
    character(len=*),         intent(in)  :: prefix        ! input
    integer,                  intent(out) :: error_flag    ! output

    call AsciiWrite_RDB_Char_Data(RDB_Char_Data, fileunit_stdout, &
                                  prefix, error_flag)

  end subroutine Print_RDB_Char_Data
    !  #]
  subroutine AsciiWrite_RDB_Char_Data(RDB_Char_Data, fileunit, &
                                      prefix, error_flag)
    !  #[
    TYPE(RDB_Char_Data_type), intent(in)  :: RDB_Char_Data ! input
    integer,                  intent(in)  :: fileunit      ! input
    character(len=*),         intent(in)  :: prefix        ! input
    integer,                  intent(out) :: error_flag    ! output

    ! local variables
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(RDB_Char_Data%Rayleigh_Slope_OffNadir, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_Slope_OffNadir = "//trim(str_FAdoxy)//" [MHz/km]"

    call SetFAdoFull_or_Missing(RDB_Char_Data%Mie_Slope_OffNadir, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Slope_OffNadir = "//trim(str_FAdoxy)//" [MHz/km]"

    call SetFAdoFull_or_Missing(RDB_Char_Data%Rayleigh_Slope_Nadir, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_Slope_Nadir = "//trim(str_FAdoxy)//" [MHz/km]"

    call SetFAdoFull_or_Missing(RDB_Char_Data%Mie_Slope_Nadir, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Slope_Nadir = "//trim(str_FAdoxy)//" [MHz/km]"

    call SetFAdoFull_or_Missing(RDB_Char_Data%Zero_Reference_Range_OffNadir, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Zero_Reference_Range_OffNadir = "//trim(str_FAdoxy)//" [km]"

    call SetFAdoFull_or_Missing(RDB_Char_Data%Zero_Reference_Range_Nadir, &
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Zero_Reference_Range_Nadir = "//trim(str_FAdoxy)//" [km]"

    write(fileunit,"(a)",err=999) "ENDREALACC"   
    
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Sat_Char_Data: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_RDB_Char_Data 
    !  #]
  subroutine Read_RDB_Char_Data(RDB_Char_Data,fileunit,error_flag)
    !  #[
    TYPE(RDB_Char_Data_type), &
                     intent(out) :: RDB_Char_Data ! result
    !integer,         intent(in)  :: fileunit      ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,         intent(out) :: error_flag    ! result

    ! local variables
    real(FAdoxy)      :: value_FAdoxy

    error_flag = no_error
    
    ! Rayleigh_Slope_OffNadir
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    RDB_Char_Data%Rayleigh_Slope_OffNadir = value_FAdoxy
    
    ! Mie_Slope_OffNadir
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    RDB_Char_Data%Mie_Slope_OffNadir = value_FAdoxy  
    
    ! Rayleigh_Slope_Nadir
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    RDB_Char_Data%Rayleigh_Slope_Nadir = value_FAdoxy
    
    ! Mie_Slope_Nadir
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    RDB_Char_Data%Mie_Slope_Nadir = value_FAdoxy
    
     ! Zero_Reference_Range_OffNadir
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    RDB_Char_Data%Zero_Reference_Range_OffNadir = value_FAdoxy     
    
    ! Zero_Reference_Range_Nadir
    call read_FAdoxy_from_bin_file(fileunit, value_FAdoxy, error_flag)
    IF (error_flag .ne. no_error) return
    RDB_Char_Data%Zero_Reference_Range_Nadir = value_FAdoxy  

    return

  end subroutine Read_RDB_Char_Data 
    !  #]
  subroutine Write_RDB_Char_Data(RDB_Char_Data,fileunit,error_flag)
    !  #[
    TYPE(RDB_Char_Data_type), &
                     intent(in)  :: RDB_Char_Data ! input
    !integer,         intent(in)  :: fileunit      ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,         intent(out) :: error_flag    ! result

    error_flag = no_error
    
    ! Rayleigh_Slope_OffNadir
    call write_FAdoxy_to_bin_file(fileunit, &
              RDB_Char_Data%Rayleigh_Slope_OffNadir, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Mie_Slope_OffNadir
    call write_FAdoxy_to_bin_file(fileunit, &
              RDB_Char_Data%Mie_Slope_OffNadir, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Rayleigh_Slope_Nadir
    call write_FAdoxy_to_bin_file(fileunit, &
              RDB_Char_Data%Rayleigh_Slope_Nadir, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Mie_Slope_Nadir
    call write_FAdoxy_to_bin_file(fileunit, &
              RDB_Char_Data%Mie_Slope_Nadir, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! Zero_Reference_Range_OffNadir
    call write_FAdoxy_to_bin_file(fileunit, &
              RDB_Char_Data%Zero_Reference_Range_OffNadir, error_flag)
    IF (error_flag .ne. no_error) return 
    
    ! Zero_Reference_Range_Nadir
    call write_FAdoxy_to_bin_file(fileunit, &
              RDB_Char_Data%Zero_Reference_Range_Nadir, error_flag)
    IF (error_flag .ne. no_error) return    

  end subroutine Write_RDB_Char_Data
    !  #]
  function GetByteSize_RDB_Char_Data() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_FAdoxy*6 !  6 items in total

    ! typical sizes
    ! memory size = 6*8 = 48 bytes
    ! file   size = 6*8 = 48 bytes
    
  end function GetByteSize_RDB_Char_Data
    !  #]
  !---------------------------------
  subroutine Init_L1B_Char_Data(L1B_Char_Data,NF_Order,error_flag)
    !  #[
    TYPE(L1B_Char_Data_type), intent(out) :: L1B_Char_Data
    integer(IntAul),          intent(in)  :: NF_Order
    integer,                  intent(out) :: error_flag

    call Init_Sat_Char_Data(L1B_Char_Data%Sat_Char_Data,error_flag)
    if (error_flag .ne. no_error) return
    
    call Init_HBE_Char_Data(L1B_Char_Data%HBE_Char_Data,NF_Order,error_flag)
    if (error_flag .ne. no_error) return

    call Init_RDB_Char_Data(L1B_Char_Data%RDB_Char_Data)
    
    call Init_Mie_Resp_Calib_Data(L1B_Char_Data%Mie_Resp_Calib_Data)
    call Init_Rayl_Resp_Calib_Data(L1B_Char_Data%Rayl_Resp_Calib_Data)

  end subroutine Init_L1B_Char_Data
    !  #]
  subroutine Allocate_L1B_Char_Data(L1B_Char_Data, NumFreqStepsMRC,&
                                   NumFreqStepsRRC, error_flag)
    !  #[
    TYPE(L1B_Char_Data_type), intent(inout) :: L1B_Char_Data
    integer,                  intent(in)    :: NumFreqStepsMRC
    integer,                  intent(in)    :: NumFreqStepsRRC
    integer,                  intent(out)   :: error_flag

    error_flag = no_error

    call Allocate_Mie_Resp_Calib_Data(L1B_Char_Data%Mie_Resp_Calib_Data, &
                                      NumFreqStepsMRC, error_flag)
    if (error_flag .ne. no_error) return

    call Allocate_Rayl_Resp_Calib_Data(L1B_Char_Data%Rayl_Resp_Calib_Data, &
                                       NumFreqStepsRRC, error_flag)
    if (error_flag .ne. no_error) return

  end subroutine Allocate_L1B_Char_Data
    !  #]
  subroutine Delete_L1B_Char_Data(L1B_Char_Data)
    !  #[
    TYPE(L1B_Char_Data_type), intent(inout) :: L1B_Char_Data

    call Delete_HBE_Char_Data(L1B_Char_Data%HBE_Char_Data)
    call Delete_Mie_Resp_Calib_Data(L1B_Char_Data%Mie_Resp_Calib_Data)
    call Delete_Rayl_Resp_Calib_Data(L1B_Char_Data%Rayl_Resp_Calib_Data)

  end subroutine Delete_L1B_Char_Data
    !  #]
  subroutine Print_L1B_Char_Data(L1B_Char_Data, &
                                 prefix, PrintAll, error_flag)
    !  #[
    TYPE(L1B_Char_Data_type), intent(in)  :: L1B_Char_Data ! input
    character(len=*),         intent(in)  :: prefix        ! input
    logical,                  intent(in)  :: PrintAll      ! input
    integer,                  intent(out) :: error_flag    ! output

    call AsciiWrite_L1B_Char_Data(L1B_Char_Data, fileunit_stdout, &
                                  prefix, PrintAll, error_flag)

  end subroutine Print_L1B_Char_Data
    !  #]
  subroutine AsciiWrite_L1B_Char_Data(L1B_Char_Data, fileunit, &
                                      prefix, PrintAll, error_flag)
    !  #[
    TYPE(L1B_Char_Data_type), intent(in)  :: L1B_Char_Data ! input
    integer,                  intent(in)  :: fileunit      ! input
    character(len=*),         intent(in)  :: prefix        ! input
    logical,                  intent(in)  :: PrintAll      ! input
    integer,                  intent(out) :: error_flag    ! output
    
    call AsciiWrite_Sat_Char_Data(L1B_Char_Data%Sat_Char_Data, fileunit, &
              trim(prefix)//"%Sat_Char_Data", PrintAll, error_flag)
    if (error_flag .ne. no_error) return
    
    call AsciiWrite_HBE_Char_Data(L1B_Char_Data%HBE_Char_Data, fileunit, &
              trim(prefix)//"%HBE_Char_Data", PrintAll, error_flag)
    if (error_flag .ne. no_error) return
    
    call AsciiWrite_RDB_Char_Data(L1B_Char_Data%RDB_Char_Data, fileunit, &
              trim(prefix)//"%RDB_Char_Data", error_flag)
    if (error_flag .ne. no_error) return    

    call AsciiWrite_Mie_Resp_Calib_Data(L1B_Char_Data%Mie_Resp_Calib_Data,&
              fileunit, trim(prefix)//"%Mie_Resp_Calib_Data", PrintAll, error_flag)
    if (error_flag .ne. no_error) return

    call AsciiWrite_Rayl_Resp_Calib_Data(L1B_Char_Data%Rayl_Resp_Calib_Data,&
              fileunit, trim(prefix)//"%Rayl_Resp_Calib_Data", PrintAll, error_flag)
    if (error_flag .ne. no_error) return

  end subroutine AsciiWrite_L1B_Char_Data
    !  #]
  subroutine Read_L1B_Char_Data(L1B_Char_Data,fileunit,NF_Order_Max,error_flag)
    !  #[
    TYPE(L1B_Char_Data_type), &
                     intent(out) :: L1B_Char_Data ! result
    !integer,         intent(in)  :: fileunit      ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer(IntAul), intent(in)  :: NF_Order_Max  ! input (found in SPH)
    integer,         intent(out) :: error_flag    ! result    

    error_flag = no_error
    call Read_Sat_Char_Data(L1B_Char_Data%Sat_Char_Data, &
                            fileunit,error_flag)
    IF (error_flag .ne. no_error) return
    
    call Read_HBE_Char_Data(L1B_Char_Data%HBE_Char_Data, &
                            fileunit,NF_Order_Max,error_flag)
    IF (error_flag .ne. no_error) return 
    
    call Read_RDB_Char_Data(L1B_Char_Data%RDB_Char_Data, &
                            fileunit,error_flag)
    IF (error_flag .ne. no_error) return    

    call Read_Mie_Resp_Calib_Data(L1B_Char_Data%Mie_Resp_Calib_Data, &
                                  fileunit,error_flag)
    IF (error_flag .ne. no_error) return

    call Read_Rayl_Resp_Calib_Data(L1B_Char_Data%Rayl_Resp_Calib_Data, &
                                   fileunit,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Read_L1B_Char_Data
    !  #]
  subroutine Write_L1B_Char_Data(L1B_Char_Data,fileunit,error_flag)
    !  #[
    TYPE(L1B_Char_Data_type), &
             intent(in)  :: L1B_Char_Data ! input
    !integer, intent(in)  :: fileunit      ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag    ! result    

    error_flag = no_error
    call Write_Sat_Char_Data(L1B_Char_Data%Sat_Char_Data, &
                             fileunit,error_flag)
    IF (error_flag .ne. no_error) return
    
    call Write_HBE_Char_Data(L1B_Char_Data%HBE_Char_Data, &
                             fileunit,error_flag)
    IF (error_flag .ne. no_error) return
    
    call Write_RDB_Char_Data(L1B_Char_Data%RDB_Char_Data, &
                             fileunit,error_flag)
    IF (error_flag .ne. no_error) return  

    call Write_Mie_Resp_Calib_Data(L1B_Char_Data%Mie_Resp_Calib_Data, &
                                   fileunit,error_flag)
    IF (error_flag .ne. no_error) return

    call Write_Rayl_Resp_Calib_Data(L1B_Char_Data%Rayl_Resp_Calib_Data, &
                                    fileunit,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_L1B_Char_Data
    !  #]
  function GetByteSize_L1B_Char_Data(L1B_Char_Data) result(c_bytesize)
    !  #[
    TYPE(L1B_Char_Data_type), intent(in) :: L1B_Char_Data ! result
    integer :: c_bytesize ! result

    c_bytesize = &
         GetByteSize_Sat_Char_Data(&
                     L1B_Char_Data%Sat_Char_Data) + &       ! 224 (224)
         GetByteSize_HBE_Char_Data(&
                     L1B_Char_Data%HBE_Char_Data) + &       ! 32772 (32776)                     
         GetByteSize_RDB_Char_Data() + &                    !    48 (48)                     
         GetByteSize_Mie_Resp_Cal_Data(&
                     L1B_Char_Data%Mie_Resp_Calib_Data) + & !  3075 (3464)
         GetByteSize_Rayl_Resp_Cal_Data(&
                     L1B_Char_Data%Rayl_Resp_Calib_Data)    !  4140 (4788)

    ! typical sizes
    ! memory size = 224 + 32776 + 48 +3464 + 4788 = 41300
    ! file   size = 224 + 32772 + 48+ 3075 + 4140 = 40259
    
  end function GetByteSize_L1B_Char_Data
    !  #]
  !---------------------------------
  subroutine Init_L1B_Cal_ADS(Cal_ADS, NF_Order, NumFreqStepsMRC,&
                              NumFreqStepsRRC, error_flag)
    !  #[
    TYPE(L1B_Cal_ADS_type), pointer     :: Cal_ADS
    integer(IntAul),        intent(in)  :: NF_Order
    integer,                intent(in)  :: NumFreqStepsMRC
    integer,                intent(in)  :: NumFreqStepsRRC
    integer,                intent(out) :: error_flag

    error_flag = no_error
    IF (.not. associated(Cal_ADS)) THEN
       call logmsg(log_error,"ERROR in Init_L1B_Cal_ADS: "//&
            "pointer Cal_ADS seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    call InitDateTime(Cal_ADS%MRC_First_Start_of_Obs_DateTime)
    call InitDateTime(Cal_ADS%MRC_Last_Start_of_Obs_DateTime)
    call InitDateTime(Cal_ADS%RRC_First_Start_of_Obs_DateTime)
    call InitDateTime(Cal_ADS%RRC_Last_Start_of_Obs_DateTime)

    call Init_L1B_Char_Data(Cal_ADS%L1B_Char_Data,NF_Order,error_flag)
    if (error_flag .ne. no_error) return

    call Allocate_L1B_Char_Data(Cal_ADS%L1B_Char_Data, NumFreqStepsMRC,&
                                NumFreqStepsRRC, error_flag)
    if (error_flag .ne. no_error) return

  end subroutine Init_L1B_Cal_ADS
    !  #]
  subroutine Print_L1B_Cal_ADS(Cal_ADS, prefix, PrintAll, error_flag)
    !  #[
    TYPE(L1B_Cal_ADS_type), pointer     :: Cal_ADS    ! input
    character(len=*),       intent(in)  :: prefix     ! input
    logical,                intent(in)  :: PrintAll   ! input
    integer,                intent(out) :: error_flag ! output

    call AsciiWrite_L1B_Cal_ADS(Cal_ADS, fileunit_stdout, &
                                prefix, PrintAll, error_flag)

  end subroutine Print_L1B_Cal_ADS
    !  #]
  subroutine AsciiWrite_L1B_Cal_ADS(Cal_ADS, fileunit, &
                                    prefix, PrintAll, error_flag)
    !  #[
    TYPE(L1B_Cal_ADS_type), pointer     :: Cal_ADS       ! input
    integer,                intent(in)  :: fileunit      ! input
    character(len=*),       intent(in)  :: prefix        ! input
    logical,                intent(in)  :: PrintAll      ! input
    integer,                intent(out) :: error_flag    ! output

    ! local variable
    character(len=maxlen_DateTime_KVT) :: DateTimeString

    error_flag = no_error
    IF (.not. associated(Cal_ADS)) THEN
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Cal_ADS [seems not associated]"
       return
    END IF

    DateTimeString = Construct_KVT_DateTime(Cal_ADS%MRC_First_Start_of_Obs_DateTime)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%MRC_First_Start_of_Obs_DateTime = "//trim(DateTimeString)

    DateTimeString = Construct_KVT_DateTime(Cal_ADS%MRC_Last_Start_of_Obs_DateTime)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%MRC_Last_Start_of_Obs_DateTime  = "//trim(DateTimeString)

    DateTimeString = Construct_KVT_DateTime(Cal_ADS%RRC_First_Start_of_Obs_DateTime)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%RRC_First_Start_of_Obs_DateTime = "//trim(DateTimeString)

    DateTimeString = Construct_KVT_DateTime(Cal_ADS%RRC_Last_Start_of_Obs_DateTime)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%RRC_Last_Start_of_Obs_DateTime  = "//trim(DateTimeString)

    call AsciiWrite_L1B_Char_Data(Cal_ADS%L1B_Char_Data, fileunit, &
                    trim(prefix)//"%L1B_Char_Data",PrintAll,error_flag)
    if (error_flag .ne. no_error) return

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Sat_Char_Data: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L1B_Cal_ADS
    !  #]
  subroutine Delete_L1B_Cal_ADS(Cal_ADS)
    !  #[
    TYPE(L1B_Cal_ADS_type), pointer :: Cal_ADS

    IF (associated(Cal_ADS)) &
         call Delete_L1B_Char_Data(Cal_ADS%L1B_Char_Data)

  end subroutine Delete_L1B_Cal_ADS
    !  #]
  subroutine Read_L1B_Cal_ADS(Cal_DSD,fileunit, & !which_DS,&
                              NF_Order_Max, Cal_ADS,error_flag)
    !  #[
    ! There will always be just 1 DSR for this DS type
    ! so passing which_DS is not needed here

    TYPE(DSD_type),         pointer     :: Cal_DSD      ! input
    !integer,                intent(in)  :: fileunit     ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
!    integer,                intent(in)  :: which_DS     ! input
    integer(IntAul),        intent(in)  :: NF_Order_Max ! input (found in SPH)
    TYPE(L1B_Cal_ADS_type), pointer     :: Cal_ADS      ! result
    integer,                intent(out) :: error_flag   ! result    

    ! no local variables

    error_flag = no_error

    IF (.not. associated(Cal_DSD)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_Cal_ADS(): "//&
            "the pointer Cal_DSD seems not associated")
       error_flag = error_programming
       return
    END IF

    IF (.not. associated(Cal_ADS)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_Cal_ADS: "//&
            "the pointer Cal_ADS seems not associated")
       error_flag = error_programming
       return
    END IF

    ! read the 4 12 byte datetime fields
    call read_DateTime_from_bin_file(fileunit,&
         Cal_ADS%MRC_First_Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) return
    call read_DateTime_from_bin_file(fileunit,&
         Cal_ADS%MRC_Last_Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) return
    call read_DateTime_from_bin_file(fileunit,&
         Cal_ADS%RRC_First_Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) return
    call read_DateTime_from_bin_file(fileunit,&
         Cal_ADS%RRC_Last_Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) return

    call Read_L1B_Char_Data(Cal_ADS%L1B_Char_Data, fileunit, &
                            NF_Order_Max, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Read_L1B_Cal_ADS
    !  #]
  subroutine Write_L1B_Cal_ADS(Cal_ADS, fileunit, error_flag)
    !  #[
    ! There will always be just 1 DSR for this DS type
    ! so passing which_DS is not needed here

    TYPE(L1B_Cal_ADS_type), pointer     :: Cal_ADS    ! input
    !integer,                intent(in)  :: fileunit   ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,                intent(out) :: error_flag ! output
!    integer,                intent(in)  :: which_DS     ! input

    error_flag = no_error

    IF (.not. associated(Cal_ADS)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_Cal_ADS: "//&
            "the pointer Cal_ADS seems not associated")
       error_flag = error_programming
       return
    END IF

    ! write the 4 12 byte datetime fields
    call write_DateTime_to_bin_file(fileunit,&
              Cal_ADS%MRC_First_Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) return
    call write_DateTime_to_bin_file(fileunit,&
              Cal_ADS%MRC_Last_Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) return
    call write_DateTime_to_bin_file(fileunit,&
              Cal_ADS%RRC_First_Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) return
    call write_DateTime_to_bin_file(fileunit,&
              Cal_ADS%RRC_Last_Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) return

    call Write_L1B_Char_Data(Cal_ADS%L1B_Char_Data, fileunit, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_L1B_Cal_ADS
    !  #]
  function GetByteSize_L1B_Cal_ADS(Cal_ADS) result(c_bytesize)
    !  #[
    TYPE(L1B_Cal_ADS_type), pointer :: Cal_ADS ! input
    integer :: c_bytesize ! result

    c_bytesize = 0
    IF (.not. associated(Cal_ADS)) return

    c_bytesize = &
         c_bytelen_DateTime*4 + &                         ! 4*12 = 48 (4*20 = 80)
         GetByteSize_L1B_Char_Data(Cal_ADS%L1B_Char_Data) ! 40179 (41220)


    ! typical sizes
    ! memory size = 80+41220 = 41300 bytes
    ! file   size = 48+40179 = 40227 bytes
    
  end function GetByteSize_L1B_Cal_ADS
    !  #]
  !---------------------------------------------------------------------
end module L1B_Cal_ADS
