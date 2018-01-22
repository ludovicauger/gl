module L1B_PCD_ADS ! L1B Product Confidence Data ADS
  !  #[ Documentation
  !     a module to handle the product confidence data annotation dataset
  !
  !     See also the L1BP files: 
  !          L1bP_Draft_1/aeolus/common/PFR/src/
  !             PFR_LevelOneBProductConfidenceDSR.cc
  !             PFR_LevelOneBProductConfidenceDSR.hh
  !     for the code that defines this datablock in the L1BP
  !
  !     Written by J. de Kloe, KNMI
  !     created:     07-07-2005
  !
  ! Modifications:
  !  02-Sep-2005 D. Tan     Upgrade to DLR TDS v1.2
  !                         Ref AE.TN.DLR.IODD-L1B.050705 (draft).
  !  28-Sep-2005 P. Poli    fixed incorrect intent in Observation_PCD
  !  25-Oct-2005 J. de Kloe corrected some more wrong intent statements
  !                         and introduced a 1 byte missing int number
  !  10-Jan-2006 J. de Kloe new DateTime type
  !  21-Feb-2006 P. Poli    Upgrade to DLR IODD L1B-IODD.231105
  !  22-Feb-2006 P. Poli    Upgrade to DLR IODD AE.TN.DLR.APM-L1B.121205
  !  28-Mar-2006 P. Poli    Upgrade to DLR IODD AE.TN.DLR.APM-L1B.150206
  !  03-Nov-2006 P. Poli    upgrade to L1BP v1.04 ;
  !                         moved and cleaned-up reading part
  !  06-Nov-2006 P. Poli    removed Mie_Emitted_Std_Dev listed in table 6.7
  !                         but not contained in L1B files
  !  20-Nov-2006 D. Tan     Re-introduce Mie_Emitted_Std_Dev, now in 
  !                         post-FAT TDS
  !  21-Nov-2006 D. Tan     Read_*_Alt_Bin_PCD workaround for all 
  !                         range gates
  !  20-Mar-2007 J. de Kloe changed workarounds to issue warnings in stead
  !                         of errors, as was requested by ESA, as long
  !                         as we don't have proper L1B files that do no
  !                         longer need any workarounds ....
  !  08-May-2007 J. de Kloe added code to recognise the -1 used by MDA
  !                         as missing indicator for scattering_ratio
  !                         and Mie_snr/Rayleigh_snr
  !  09-May-2007 J. de Kloe add some debugging prints to demonstrate that
  !                         the problem described in SPR 63, point 6, 
  !                         (non-boolean values for boolean elements) 
  !                         still exist.
  !  03-Jan-2008 J. de Kloe added nullify statements to make the code
  !                         more robust
  !  16-Jan-2008 J. de Kloe phase out integer kind i_ 
  !  22-Sep-2008 D. Tan     Allow non-zero init of PCD_ADS%nmeas
  !  25-Sep-2008 J. de Kloe adapted to L1B v1.11
  !  07-Oct-2008 J. de Kloe make integer conversion explicit to prevent
  !                         warnings with gfortran
  !  07-Nov-2008 J. de Kloe updated to Dorits L1B product version 5.00
  !  15-Jun-2009 J. de Kloe added Nan/Inf checks in Read_Obs_Alt_Bin_PCD
  !                         to prevent these conditions to enter a numerical
  !                         calculation (which causes reporting of errors 
  !                         at the NEC machine at MF)
  !  18-Nov-2010 J. de Kloe adapted to L1B v5.06, IODD v3.11
  !  01-Dec-2010 J. de Kloe implemented AsciiWrite subroutines
  !  02-Dec-2010 J. de Kloe implemented Write and GetByteSize subroutines
  !  24-Mar-2011 J. de Kloe adapt to changed datasetdescriptor interface
  !  09-May-2011 J. de Kloe fix a little REALACC bug discovered by
  !                             Christophe Payan.
  !  07-Jul-2011 J. de Kloe remove workarounds to read old L1B file versions
  !  03-Nov-2011 J. de Kloe remove double consistency checks
  !  16-Feb-2012 J. de kloe simplify Get_ByteSize* functions
  !  15-Jan-2014 J. de Kloe adapted to L1B v6.02
  !  06-Mar-2014 J. de Kloe move to buffering file IO for binary files
  !  08-Apr-2014 J. de Kloe remove workaround_allow_nonzerocontent
  !  24-Jul-2017 M. Rennie  Adapt to L1B v7.00, IODD v4.07
  !
  !  #]
  !  #[ Modules used
  USE Numerics, only: i8_, real2txt, is_NaN, is_NegInf, is_PosInf, &
                      missing_real
  USE DataSetDescriptor, only: DSD_type, get_start_of_dsr, get_end_of_dsr
  USE EE_CFI_Datatypes, only: DateTimeType,Construct_KVT_DateTime, &
       InitDateTime, read_DateTime_from_bin_file, &
       write_DateTime_to_bin_file, DateTimeMissing, &
       read_IntAs_from_bin_file, missing_indicator_IntAs, IntAs, &
       read_IntAuc_from_bin_file, missing_indicator_IntAuc, IntAuc, &
       read_IntAl_from_bin_file, missing_indicator_IntAl, IntAl, &
       read_FAdoxy_from_bin_file, missing_indicator_FAdoxy, FAdoxy, &
       read_Boolean_from_bin_file, write_Boolean_to_bin_file,&
       maxlen_DateTime_KVT, c_bytelen_DateTime, &
       read_SpareBytes_from_bin_file, write_SpareBytes_to_bin_file, &
       maxlen_FAdoxy_full, SetFAdoFull_or_Missing, maxlen_IntAucFlags, &
       maxlen_IntAuc, SetIntAuc_or_missing, SetIntAucFlags, &
       maxlen_IntAl, SetIntAl_or_missing, maxlen_IntAs, SetIntAs_or_missing, &
       c_bytelen_IntAs, c_bytelen_IntAuc, c_bytelen_IntAl, c_bytelen_FAdoxy, &
       Write_IntAs_to_bin_file, Write_IntAuc_to_bin_file, &
       Write_IntAl_to_bin_file, Write_FAdoxy_to_bin_file, c_bytelen_Bool
  USE DirectBinaryIO, only: SetFilePointer, DirectBinaryIO_fileunit_type
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
       error_reading_file, error_writing_file
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE LunManager, only: fileunit_stdout, get_filename
  !  #]
  !  #[ type definitions
  implicit none

  integer,      parameter :: N_quality_quantifiers = 20

  !real(FAdoxy), parameter :: minus_one = -1._FAdoxy
  real(FAdoxy), parameter :: delta     =  1.e-10_FAdoxy

  TYPE ErrorQuantifierType ! see sec. 6.3.2, table 6-6, of L1B_iodd v4.02
     real(FAdoxy) :: error_quant_Mie                ! [m/s]
     real(FAdoxy) :: error_quant_Rayleigh           ! [m/s]
     real(FAdoxy) :: error_quant_Rayleigh_channel_A ! [a.u.]
     real(FAdoxy) :: error_quant_Rayleigh_channel_B ! [a.u.]
  END TYPE ErrorQuantifierType

  TYPE Mie_Core_Char_type  ! see sec. 6.3.2, table 6-9, of L1B_iodd v4.02
     real(FAdoxy)    :: Peak_Position   ! [ACCD pixel index]
     real(FAdoxy)    :: FWHM            ! [ACCD pixel] or [ACCD pixel index]?
     real(FAdoxy)    :: Amplitude       ! [ACCD counts]
     real(FAdoxy)    :: Offset          ! [ACCD counts]
     integer(IntAuc) :: Error_flag ! changed in L1B v5.0 bool=>intauc
     real(FAdoxy)    :: Residual_Error  ! [a.u.]
     integer(IntAuc) :: Num_Iterations
  END TYPE Mie_Core_Char_type

  TYPE Obs_Alt_Bin_PCD_type ! see sec. 6.3.2, table 6-5, of L1B_iodd v4.02
     TYPE(ErrorQuantifierType) :: error_quantifier
     real(FAdoxy) :: Mie_wind_velocity_std_dev      ! [m/s]
     real(FAdoxy) :: Rayleigh_wind_velocity_std_dev ! [m/s]
     real(FAdoxy) :: Mie_useful_signal_std_dev      ! [a.u.]
     real(FAdoxy) :: Rayleigh_useful_signal_stdev_A ! [a.u.]
     real(FAdoxy) :: Rayleigh_useful_signal_stdev_B ! [a.u.]
     TYPE(Mie_Core_Char_type) :: Mie_Core_Char
     real(FAdoxy) :: scattering_ratio               ! [a.u.]
     real(FAdoxy) :: refined_scattering_ratio       ! [a.u.]
     real(FAdoxy) :: Mie_snr                        ! [a.u.]
     real(FAdoxy) :: refined_Mie_snr                ! [a.u.]
     real(FAdoxy) :: Rayleigh_snr_channel_A         ! [a.u.]
     real(FAdoxy) :: Rayleigh_snr_channel_B         ! [a.u.]
  END TYPE Obs_Alt_Bin_PCD_type

  TYPE RSPT_Temperature_type ! see sec. 6.3.2, table 6-6, of L1B_iodd v4.07
     real(FAdoxy) :: TC_8_RSPT_1                    ! [Celsius]
     real(FAdoxy) :: TC_9_RSPT_2                    ! [Celsius]
     real(FAdoxy) :: TC_10_RSPT_3                   ! [Celsius]
     real(FAdoxy) :: TC_11_RSPT_4                   ! [Celsius]
  END TYPE RSPT_Temperature_type

  ! define the missing value used in the L1B file for both
  ! the scattering_ratio and refined_scattering_ratio fields
  ! to enable translation to our missing_indicator_FAdoxy value
  real(FAdoxy), parameter :: missing_scattering_ratio = -1.0_FAdoxy

  ! define the missing value used in the L1B file for both
  ! the Mie_snr and refined_Mie_snr fields
  ! to enable translation to our missing_indicator_FAdoxy value
  real(FAdoxy), parameter :: missing_snr_ratio = -1.0_FAdoxy

  TYPE Meas_Alt_Bin_PCD_type ! see sec. 6.3.2, table 6-8, of L1B_iodd v4.02
     logical     :: Mie_meas_invalid
     logical     :: Rayleigh_meas_invalid
     logical     :: Invalid_Mie_peak
     TYPE(Mie_Core_Char_type) :: Mie_Core_Char
     real(FAdoxy):: scattering_ratio         ! [a.u.] set to -1.0 if missing
     real(FAdoxy):: refined_scattering_ratio ! [a.u.] dito
     real(FAdoxy):: Mie_snr                  ! [a.u.] set to -1.0 if missing
     real(FAdoxy):: refined_Mie_snr          ! [a.u.] dito
     real(FAdoxy):: Rayleigh_snr_channel_A   ! [a.u.] set to -1.0 if missing
     real(FAdoxy):: Rayleigh_snr_channel_B   ! [a.u.] set to -1.0 if missing
  END TYPE Meas_Alt_Bin_PCD_type

  TYPE Observation_PCD_type ! see sec. 6.3.2, table 6-4, of L1B_iodd v4.07
     integer(IntAl) :: nr_meas_laser_freq_unlocked
     integer(IntAl) :: nr_ref_laser_freq_unlocked
     integer(IntAl) :: nr_sat_not_on_target_meas
     integer(IntAl) :: nr_corrupt_mie_meas
     integer(IntAl) :: nr_corrupt_rayleigh_meas
     integer(IntAl) :: nr_corrupt_mie_ref_pulses
     integer(IntAl) :: nr_corrupt_rayleigh_ref_pulses
     real(FAdoxy)   :: avg_laser_freq_offset           ! [GHz]
     real(FAdoxy)   :: avg_UV_energy                   ! [mJ]
     real(FAdoxy)   :: laser_freq_offset_std_dev       ! [GHz]
     real(FAdoxy)   :: UV_energy_std_dev               ! [mJ]
     real(FAdoxy)   :: Mie_Ref_Pulse_SNR
     real(FAdoxy)   :: Mie_Ref_Pulse_Refined_SNR
     real(FAdoxy)   :: Rayl_Ref_Pulse_SNR_Channel_A
     real(FAdoxy)   :: Rayl_Ref_Pulse_SNR_Channel_B
     ! this one is named num_mie_peak_invalid in the L1B IODD
     integer(IntAl) :: nr_invalid_mie_peak
     logical        :: Polynomial_Fit_Data_Used 
     real(FAdoxy)   :: Corr_Mie_Ref_Pulse_Response
     real(FAdoxy)   :: Corr_Rayl_Ref_Pulse_Response
     TYPE(Obs_Alt_Bin_PCD_type), dimension(:), pointer :: Obs_Alt_Bin_PCD
     integer(IntAl) :: nr_mie_invalid_meas
     integer(IntAl) :: nr_mie_invalid_ref_pulses
     integer(IntAl) :: nr_rayleigh_invalid_meas
     integer(IntAl) :: nr_rayleigh_invalid_ref_pulses
     real(FAdoxy)   :: mie_mean_emitted_freq           ! [GHz]
     real(FAdoxy)   :: mie_emitted_freq_std_dev        ! [GHz]
     real(FAdoxy)   :: rayleigh_mean_emitted_freq      ! [GHz]
     real(FAdoxy)   :: rayleigh_emitted_freq_std_dev   ! [GHz]
     logical        :: multimode_ratio_quality_flag
     real(FAdoxy)   :: txa_frequency
     TYPE(RSPT_Temperature_type), dimension(:), pointer :: RSPT_Temperature
     ! 4-byte spare
  END TYPE Observation_PCD_type

  TYPE Measurement_PCD_type ! see sec. 6.3.2, table 6-7, of L1B_iodd v4.02
     integer(IntAl) :: num_mie_invalid_ref_pulses
     integer(IntAl) :: num_rayleigh_invalid_ref_pulses
     !
     real(FAdoxy)   :: mie_ref_pulse_DCO
     real(FAdoxy)   :: rayleigh_ref_pulse_DCO
     real(FAdoxy)   :: mie_meas_pulse_DCO      ! to be renamed to mie_meas_DCO
     real(FAdoxy)   :: rayleigh_meas_pulse_DCO ! and to rayleigh_meas_DCO
     !                                         ! to reflect L1B IODD naming
     !
     real(FAdoxy)   :: avg_laser_freq_offset         ! [GHz]
     real(FAdoxy)   :: avg_UV_energy                 ! [mJ]
     real(FAdoxy)   :: laser_freq_offset_std_dev     ! [GHz]
     real(FAdoxy)   :: UV_energy_std_dev             ! [mJ]
     !
     real(FAdoxy)   :: Mie_Ref_Pulse_SNR
     real(FAdoxy)   :: Mie_Ref_Pulse_Refined_SNR
     real(FAdoxy)   :: Rayl_Ref_Pulse_SNR_Channel_A
     real(FAdoxy)   :: Rayl_Ref_Pulse_SNR_Channel_B

     TYPE(Meas_Alt_Bin_PCD_type), dimension(:), pointer :: Meas_Alt_Bin_PCD
     real(FAdoxy)   :: vel_of_att_uncertainty_error  ! [m/s]
     real(FAdoxy)   :: mie_mean_emitted_freq         ! [GHz]
     real(FAdoxy)   :: mie_emitted_freq_std_dev      ! [GHz]
     real(FAdoxy)   :: reference_pulse_FWHM          ! [ACCD pixel ?index]
     real(FAdoxy)   :: rayleigh_mean_emitted_freq    ! [GHz]
     real(FAdoxy)   :: rayleigh_emitted_freq_std_dev ! [GHz]
     logical        :: uv_energy_quality_flag
     ! 8-byte spare
  END TYPE Measurement_PCD_type

  TYPE L1B_PCD_ADS_type ! see sec. 6.3.2, table 6-3, of L1B_iodd v4.02
     type(DateTimeType)    :: start_of_obs_datetime
     integer(IntAs)        :: nmeas
     integer(IntAs)        :: npulses
     ! 8-byte spare
     TYPE(Observation_PCD_type)                        :: Observation_PCD
     TYPE(Measurement_PCD_type), dimension(:), pointer :: Measurement_PCD
     ! 8-byte spare
  END TYPE L1B_PCD_ADS_type

  !  #]
contains
  !---------------------------------------------------
  subroutine Init_ErrorQuantifier(error_quantifier)
    !  #[
    TYPE(ErrorQuantifierType), intent(out) :: error_quantifier

    error_quantifier%error_quant_Mie                = missing_indicator_FAdoxy
    error_quantifier%error_quant_Rayleigh           = missing_indicator_FAdoxy
    error_quantifier%error_quant_Rayleigh_channel_A = missing_indicator_FAdoxy
    error_quantifier%error_quant_Rayleigh_channel_B = missing_indicator_FAdoxy

  end subroutine Init_ErrorQuantifier
    !  #]
  subroutine Print_ErrorQuantifier(error_quantifier, prefix, error_flag)
    !  #[
    TYPE(ErrorQuantifierType), intent(in)  :: error_quantifier ! input
    character(len=*),          intent(in)  :: prefix           ! input
    integer,                   intent(out) :: error_flag       ! output

    call AsciiWrite_ErrorQuantifier(error_quantifier, fileunit_stdout,&
                                    prefix, error_flag)

  end subroutine Print_ErrorQuantifier
    !  #]  
  subroutine AsciiWrite_ErrorQuantifier(error_quantifier, fileunit,&
                                        prefix, error_flag)
    !  #[
    TYPE(ErrorQuantifierType), intent(in)  :: error_quantifier ! input
    integer,                   intent(in)  :: fileunit         ! input
    character(len=*),          intent(in)  :: prefix           ! input
    integer,                   intent(out) :: error_flag       ! output

    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(error_quantifier%error_quant_Mie,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%error_quant_Mie                = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(error_quantifier%error_quant_Rayleigh,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%error_quant_Rayleigh           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(error_quantifier%&
                                error_quant_Rayleigh_channel_A,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%error_quant_Rayleigh_channel_A = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(error_quantifier%&
                                error_quant_Rayleigh_channel_B,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%error_quant_Rayleigh_channel_B = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_ErrorQuantifier "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_ErrorQuantifier
    !  #]  
  function GetByteSize_ErrorQuantifier() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 4*c_bytelen_FAdoxy
                 ! 4 items in total

    ! typical sizes
    ! memory size = 4*8 = 32 bytes
    ! file   size = 4*8 = 32 bytes
  end function GetByteSize_ErrorQuantifier
    !  #]
  subroutine Write_ErrorQuantifier(fileunit, Error_Quantifier, error_flag)
    !  #[
    !integer,                   intent(in)  :: fileunit         ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(ErrorQuantifierType), intent(in)  :: Error_Quantifier ! input
    integer,                   intent(out) :: error_flag       ! result

    error_flag = no_error

    call write_FAdoxy_to_bin_file(fileunit, &
         Error_Quantifier%error_quant_Mie, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Error_Quantifier%error_quant_Rayleigh, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Error_Quantifier%error_quant_Rayleigh_channel_A, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Error_Quantifier%error_quant_Rayleigh_channel_B, error_flag)
    IF (error_flag .ne. no_error) goto 999
   
    return

999 call logmsg(log_error,"ABORTING subroutine Write_ErrorQuantifier")
    return

  end subroutine Write_ErrorQuantifier
    !  #]
  subroutine Read_ErrorQuantifier(fileunit, Error_Quantifier, error_flag)
    !  #[
    !integer,                   intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(ErrorQuantifierType), intent(out) :: Error_Quantifier
    integer,                   intent(out) :: error_flag

    real(FAdoxy)       :: value_FAdoxy

    error_flag = no_error

    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Error_Quantifier%error_quant_Mie                = value_FAdoxy

    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Error_Quantifier%error_quant_Rayleigh           = value_FAdoxy

    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Error_Quantifier%error_quant_Rayleigh_channel_A = value_FAdoxy

    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Error_Quantifier%error_quant_Rayleigh_channel_B = value_FAdoxy
   
  end subroutine Read_ErrorQuantifier
    !  #]
  !---------------------------------------------------
  subroutine Init_Mie_Core_Char(Mie_Core_Char)
    !  #[
    TYPE(Mie_Core_Char_type), intent(out) :: Mie_Core_Char

    Mie_Core_Char%Peak_Position = missing_indicator_FAdoxy
    Mie_Core_Char%FWHM          = missing_indicator_FAdoxy
    Mie_Core_Char%Amplitude     = missing_indicator_FAdoxy
    Mie_Core_Char%Offset        = missing_indicator_FAdoxy
    Mie_Core_Char%Error_Flag    = 0_IntAuc
    Mie_Core_Char%Residual_Error= missing_indicator_FAdoxy
    Mie_Core_Char%Num_Iterations= missing_indicator_IntAuc
  end subroutine Init_Mie_Core_Char
    !  #]
  subroutine Print_Mie_Core_Char(Mie_Core_Char, prefix, error_flag)
    !  #[
    TYPE(Mie_Core_Char_type), intent(in)  :: Mie_Core_Char ! input
    character(len=*),         intent(in)  :: prefix        ! input
    integer,                  intent(out) :: error_flag    ! output

    call AsciiWrite_Mie_Core_Char(Mie_Core_Char, fileunit_stdout,&
                                  prefix, error_flag)

  end subroutine Print_Mie_Core_Char
    !  #]
  subroutine AsciiWrite_Mie_Core_Char(Mie_Core_Char, fileunit,&
                                      prefix, error_flag)
    !  #[
    TYPE(Mie_Core_Char_type), intent(in)  :: Mie_Core_Char ! input
    integer,                  intent(in)  :: fileunit      ! input
    character(len=*),         intent(in)  :: prefix        ! input
    integer,                  intent(out) :: error_flag    ! output

    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags
    character(len=maxlen_IntAuc)      :: str_IntAuc

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Mie_Core_Char%Peak_Position,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Peak_Position = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Core_Char%FWHM,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%FWHM           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Core_Char%Amplitude,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Amplitude      = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Core_Char%Offset,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Offset         = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAucFlags(Mie_Core_Char%Error_Flag,&
                        str_IntAucFlags,error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Error_Flag     = "//trim(str_IntAucFlags)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Mie_Core_Char%Residual_Error,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Residual_Error = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAuc_or_missing(Mie_Core_Char%Num_Iterations,&
                              str_IntAuc, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Iterations = "//trim(str_IntAuc)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Mie_Core_Char "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Mie_Core_Char
    !  #]
  function GetByteSize_Mie_Core_Char() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 5*c_bytelen_FAdoxy + &
                 2*c_bytelen_IntAuc
                 ! 7 items in total

    ! typical sizes
    ! memory size = 5*8 + 2*2 = 44 bytes
    ! file   size = 5*8 + 2*1 = 42 bytes
  end function GetByteSize_Mie_Core_Char
    !  #]
  subroutine Write_Mie_Core_Char(fileunit, Mie_Core_Char, error_flag)
    !  #[
    !integer,                  intent(in)  :: fileunit      ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(Mie_Core_Char_type), intent(in)  :: Mie_Core_Char ! input
    integer,                  intent(out) :: error_flag    ! result

    error_flag = no_error

    call write_FAdoxy_to_bin_file(fileunit, &
         Mie_Core_Char%Peak_Position, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Mie_Core_Char%FWHM, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Mie_Core_Char%Amplitude, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Mie_Core_Char%Offset, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_IntAuc_to_bin_file(fileunit, &
         Mie_Core_Char%Error_Flag, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Mie_Core_Char%Residual_Error, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_IntAuc_to_bin_file(fileunit, &
         Mie_Core_Char%Num_Iterations, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    return

999 call logmsg(log_error,"ABORTING subroutine Write_Mie_Core_Char")
    return

  end subroutine Write_Mie_Core_Char
    !  #]
  subroutine Read_Mie_Core_Char(fileunit, Mie_Core_Char, error_flag)
    !  #[
    !integer,                  intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(Mie_Core_Char_type), intent(out) :: Mie_Core_Char
    integer,                  intent(out) :: error_flag

    real(FAdoxy) :: value_FAdoxy
    integer(IntAuc) :: value_IntAuc

    error_flag = no_error

    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Core_Char%Peak_Position = value_FAdoxy

    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Core_Char%FWHM          = value_FAdoxy

    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Core_Char%Amplitude     = value_FAdoxy

    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Core_Char%Offset        = value_FAdoxy

    call read_IntAuc_from_bin_file(fileunit,value_IntAuc,error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Core_Char%Error_Flag    = value_IntAuc

    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Core_Char%Residual_Error= value_FAdoxy

    call read_IntAuc_from_bin_file(fileunit,value_IntAuc,error_flag)
    IF (error_flag .ne. no_error) return
    Mie_Core_Char%Num_Iterations= value_IntAuc

  end subroutine Read_Mie_Core_Char
    !  #]
  !---------------------------------------------------
  subroutine Init_Obs_Alt_Bin_PCD(Obs_Alt_Bin_PCD)
    !  #[
    TYPE(Obs_Alt_Bin_PCD_type), intent(out) :: Obs_Alt_Bin_PCD

    call Init_ErrorQuantifier(Obs_Alt_Bin_PCD%error_quantifier)
    Obs_Alt_Bin_PCD%Mie_wind_velocity_std_dev      = missing_indicator_FAdoxy
    Obs_Alt_Bin_PCD%Rayleigh_wind_velocity_std_dev = missing_indicator_FAdoxy
    Obs_Alt_Bin_PCD%Mie_useful_signal_std_dev      = missing_indicator_FAdoxy
    Obs_Alt_Bin_PCD%Rayleigh_useful_signal_stdev_A = missing_indicator_FAdoxy
    Obs_Alt_Bin_PCD%Rayleigh_useful_signal_stdev_B = missing_indicator_FAdoxy
    call Init_Mie_Core_Char(Obs_Alt_Bin_PCD%Mie_Core_Char)
    Obs_Alt_Bin_PCD%scattering_ratio               = missing_indicator_FAdoxy
    Obs_Alt_Bin_PCD%refined_scattering_ratio       = missing_indicator_FAdoxy
    Obs_Alt_Bin_PCD%Mie_snr                        = missing_indicator_FAdoxy
    Obs_Alt_Bin_PCD%refined_Mie_snr                = missing_indicator_FAdoxy
    Obs_Alt_Bin_PCD%Rayleigh_snr_channel_A         = missing_indicator_FAdoxy
    Obs_Alt_Bin_PCD%Rayleigh_snr_channel_B         = missing_indicator_FAdoxy

  end subroutine Init_Obs_Alt_Bin_PCD
    !  #]
  subroutine Print_Obs_Alt_Bin_PCD(Obs_Alt_Bin_PCD, prefix, error_flag)
    !  #[
    TYPE(Obs_Alt_Bin_PCD_type), intent(in)  :: Obs_Alt_Bin_PCD     ! input
    character(len=*),           intent(in)  :: prefix        ! input
    integer,                    intent(out) :: error_flag    ! output

    call AsciiWrite_Obs_Alt_Bin_PCD(Obs_Alt_Bin_PCD, &
                                    fileunit_stdout, prefix, error_flag)

  end subroutine Print_Obs_Alt_Bin_PCD
    !  #]  
  subroutine AsciiWrite_Obs_Alt_Bin_PCD(Obs_Alt_Bin_PCD, &
                                        fileunit, prefix, error_flag)
    !  #[
    TYPE(Obs_Alt_Bin_PCD_type), intent(in)  :: Obs_Alt_Bin_PCD     ! input
    integer,                    intent(in)  :: fileunit      ! input
    character(len=*),           intent(in)  :: prefix        ! input
    integer,                    intent(out) :: error_flag    ! output

    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy

    error_flag = no_error

    call AsciiWrite_ErrorQuantifier(Obs_Alt_Bin_PCD%error_quantifier, &
                                    fileunit,&
                                    prefix=trim(prefix)//"%error_quantifier", &
                                    error_flag=error_flag)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Obs_Alt_Bin_PCD%Mie_wind_velocity_std_dev,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_wind_velocity_std_dev      = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Obs_Alt_Bin_PCD%Rayleigh_wind_velocity_std_dev,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_wind_velocity_std_dev = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Obs_Alt_Bin_PCD%Mie_useful_signal_std_dev,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_useful_signal_std_dev      = "//trim(str_FAdoxy)
    
    call SetFAdoFull_or_Missing(Obs_Alt_Bin_PCD%Rayleigh_useful_signal_stdev_A,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_useful_signal_stdev_A = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Obs_Alt_Bin_PCD%Rayleigh_useful_signal_stdev_B,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_useful_signal_stdev_B = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call AsciiWrite_Mie_Core_Char(Obs_Alt_Bin_PCD%Mie_Core_Char, fileunit,&
                                  prefix=trim(prefix)//"%Mie_Core_Char", &
                                  error_flag=error_flag)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Obs_Alt_Bin_PCD%scattering_ratio,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%scattering_ratio               = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Obs_Alt_Bin_PCD%refined_scattering_ratio,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%refined_scattering_ratio       = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Obs_Alt_Bin_PCD%Mie_snr,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_snr                        = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Obs_Alt_Bin_PCD%refined_Mie_snr,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%refined_Mie_snr                = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Obs_Alt_Bin_PCD%Rayleigh_snr_channel_A,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_snr_channel_A         = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Obs_Alt_Bin_PCD%Rayleigh_snr_channel_B,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_snr_channel_B         = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Obs_Alt_Bin_PCD "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return
    
  end subroutine AsciiWrite_Obs_Alt_Bin_PCD
    !  #]  
  function GetByteSize_Obs_Alt_Bin_PCD() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = GetByteSize_ErrorQuantifier() + &
                 11*c_bytelen_FAdoxy + &
                 GetByteSize_Mie_Core_Char()
                 ! 13 items in total

    ! typical sizes
    ! memory size = 32 + 11*8 + 44 = 164 bytes
    ! file   size = 32 + 11*8 + 42 = 162 bytes
  end function GetByteSize_Obs_Alt_Bin_PCD
    !  #]
  subroutine Write_Obs_Alt_Bin_PCD(fileunit, Obs_Alt_Bin_PCD, error_flag)
    !  #[
    !integer,                    intent(in)  :: fileunit        ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(Obs_Alt_Bin_PCD_type), intent(in)  :: Obs_Alt_Bin_PCD ! input
    integer,                    intent(out) :: error_flag      ! result

    error_flag = no_error

    call Write_ErrorQuantifier(fileunit, &
         Obs_Alt_Bin_PCD%Error_Quantifier, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Obs_Alt_Bin_PCD%Mie_wind_velocity_std_dev, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &

         Obs_Alt_Bin_PCD%Rayleigh_wind_velocity_std_dev, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Obs_Alt_Bin_PCD%Mie_useful_signal_std_dev, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Obs_Alt_Bin_PCD%Rayleigh_useful_signal_stdev_A, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Obs_Alt_Bin_PCD%Rayleigh_useful_signal_stdev_B, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call Write_Mie_Core_Char(fileunit, &
         Obs_Alt_Bin_PCD%Mie_Core_Char, error_flag)
    IF (error_flag .ne. no_error) goto 999

    if (missing_real(Obs_Alt_Bin_PCD%scattering_ratio)) then
       ! exception: define -1 to be missing for this item
       call write_FAdoxy_to_bin_file(fileunit, &
            missing_scattering_ratio, error_flag)
       IF (error_flag .ne. no_error) goto 999
    else
       call write_FAdoxy_to_bin_file(fileunit, &
            Obs_Alt_Bin_PCD%scattering_ratio, error_flag)
       IF (error_flag .ne. no_error) goto 999
    end if

    if (missing_real(Obs_Alt_Bin_PCD%refined_scattering_ratio)) then
       ! exception: define -1 to be missing for this item
       call write_FAdoxy_to_bin_file(fileunit, &
            missing_scattering_ratio, error_flag)
       IF (error_flag .ne. no_error) goto 999
    else
       call write_FAdoxy_to_bin_file(fileunit, &
            Obs_Alt_Bin_PCD%refined_scattering_ratio, error_flag)
       IF (error_flag .ne. no_error) goto 999
    end if
    
    if (missing_real(Obs_Alt_Bin_PCD%Mie_snr)) then
       ! exception: define -1 to be missing for this item
       call write_FAdoxy_to_bin_file(fileunit, &
            missing_snr_ratio, error_flag)
       IF (error_flag .ne. no_error) goto 999
    else
       call write_FAdoxy_to_bin_file(fileunit, &
            Obs_Alt_Bin_PCD%Mie_snr, error_flag)
       IF (error_flag .ne. no_error) goto 999
    end if

    if (missing_real(Obs_Alt_Bin_PCD%refined_Mie_snr)) then
       ! exception: define -1 to be missing for this item
       call write_FAdoxy_to_bin_file(fileunit, &
            missing_snr_ratio, error_flag)
       IF (error_flag .ne. no_error) goto 999
    else
       call write_FAdoxy_to_bin_file(fileunit, &
            Obs_Alt_Bin_PCD%refined_Mie_snr, error_flag)
       IF (error_flag .ne. no_error) goto 999
    end if

    if (missing_real(Obs_Alt_Bin_PCD%Rayleigh_snr_channel_A)) then
       ! exception: define -1 to be missing for this item
       call write_FAdoxy_to_bin_file(fileunit, &
            missing_snr_ratio, error_flag)
       IF (error_flag .ne. no_error) goto 999
    else
       call write_FAdoxy_to_bin_file(fileunit, &
            Obs_Alt_Bin_PCD%Rayleigh_snr_channel_A, error_flag)
       IF (error_flag .ne. no_error) goto 999
    end if

    if (missing_real(Obs_Alt_Bin_PCD%Rayleigh_snr_channel_B)) then
       ! exception: define -1 to be missing for this item
       call write_FAdoxy_to_bin_file(fileunit, &
            missing_snr_ratio, error_flag)
       IF (error_flag .ne. no_error) goto 999
    else
       call write_FAdoxy_to_bin_file(fileunit, &
            Obs_Alt_Bin_PCD%Rayleigh_snr_channel_B, error_flag)
       IF (error_flag .ne. no_error) goto 999
    end if

    return

999 call logmsg(log_error,"ABORTING subroutine Write_Obs_Alt_Bin_PCD")
    return

  end subroutine Write_Obs_Alt_Bin_PCD
    !  #]
  subroutine Read_Obs_Alt_Bin_PCD(fileunit, Obs_Alt_Bin_PCD, error_flag)
    !  #[

    !integer,                    intent(in)  :: fileunit        ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(Obs_Alt_Bin_PCD_type), intent(out) :: Obs_Alt_Bin_PCD ! result
    integer,                    intent(out) :: error_flag      ! result

    ! local variables
    real(FAdoxy)   :: value_FAdoxy

    error_flag = no_error

    ! read Error_Quantifier
    call Read_ErrorQuantifier(fileunit, &
         Obs_Alt_Bin_PCD%Error_Quantifier, error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_Alt_Bin_PCD%Mie_wind_velocity_std_dev      = value_FAdoxy

    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_Alt_Bin_PCD%Rayleigh_wind_velocity_std_dev = value_FAdoxy

    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_Alt_Bin_PCD%Mie_useful_signal_std_dev      = value_FAdoxy

    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_Alt_Bin_PCD%Rayleigh_useful_signal_stdev_A = value_FAdoxy

    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_Alt_Bin_PCD%Rayleigh_useful_signal_stdev_B = value_FAdoxy

    ! read Mie_Core_Characteristics
    call Read_Mie_Core_Char(fileunit, &
         Obs_Alt_Bin_PCD%Mie_Core_Char, error_flag)
    IF (error_flag .ne. no_error) return

    ! read Scattering_Ratio
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_Alt_Bin_PCD%scattering_ratio               = value_FAdoxy

    ! exception: define -1 to be missing for this item
    if ( abs(value_FAdoxy-missing_scattering_ratio) .lt. delta) &
         Obs_Alt_Bin_PCD%scattering_ratio = missing_indicator_FAdoxy

    ! read refined_Scattering_Ratio
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_Alt_Bin_PCD%refined_scattering_ratio = value_FAdoxy
    
    ! exception: define -1 to be missing for this item
    if ( abs(value_FAdoxy-missing_scattering_ratio) .lt. delta) &
         Obs_Alt_Bin_PCD%refined_scattering_ratio = missing_indicator_FAdoxy

    ! read Mie_Signal_to_Noise_Ratio
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_Alt_Bin_PCD%Mie_snr                        = value_FAdoxy

    ! exception: define -1 to be missing for this item
    if ( abs(value_FAdoxy-missing_snr_ratio) .lt. delta) &
         Obs_Alt_Bin_PCD%Mie_snr = missing_indicator_FAdoxy

    ! read refined_Mie_Signal_to_Noise_Ratio
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_Alt_Bin_PCD%refined_Mie_snr = value_FAdoxy
    
    ! exception: define -1 to be missing for this item
    if ( abs(value_FAdoxy-missing_snr_ratio) .lt. delta) &
         Obs_Alt_Bin_PCD%refined_Mie_snr = missing_indicator_FAdoxy

    ! read Rayleigh_Signal_to_Noise_Ratio_Channel_A
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_Alt_Bin_PCD%Rayleigh_snr_channel_A         = value_FAdoxy

    ! exception: define -1 to be missing for this item
    if ( is_NaN(value_FAdoxy)    .or. &
         is_PosInf(value_FAdoxy) .or. &
         is_NegInf(value_FAdoxy)      ) then
       ! fill as missing
       Obs_Alt_Bin_PCD%Rayleigh_snr_channel_A = missing_indicator_FAdoxy
    else
       if ( abs(value_FAdoxy-missing_snr_ratio) .lt. delta) &
            ! fill as missing
            Obs_Alt_Bin_PCD%Rayleigh_snr_channel_A = missing_indicator_FAdoxy
    end if

    ! read Rayleigh_Signal_to_Noise_Ratio_Channel_B
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Obs_Alt_Bin_PCD%Rayleigh_snr_channel_B         = value_FAdoxy

    ! exception: define -1 to be missing for this item
    if ( is_NaN(value_FAdoxy)    .or. &
         is_PosInf(value_FAdoxy) .or. &
         is_NegInf(value_FAdoxy)      ) then
       ! fill as missing
       Obs_Alt_Bin_PCD%Rayleigh_snr_channel_B = missing_indicator_FAdoxy
    else
       if ( abs(value_FAdoxy-missing_snr_ratio) .lt. delta) &
            ! fill as missing
            Obs_Alt_Bin_PCD%Rayleigh_snr_channel_B = missing_indicator_FAdoxy
    end if

  end subroutine Read_Obs_Alt_Bin_PCD
    !  #]
  !---------------------------------------------------
  subroutine Init_RSPT_Temperature(RSPT_Temperature)
    !  #[
    TYPE(RSPT_Temperature_type), intent(out) :: RSPT_Temperature

    RSPT_Temperature%TC_8_RSPT_1    = missing_indicator_FAdoxy
    RSPT_Temperature%TC_9_RSPT_2    = missing_indicator_FAdoxy
    RSPT_Temperature%TC_10_RSPT_3   = missing_indicator_FAdoxy            
    RSPT_Temperature%TC_11_RSPT_4   = missing_indicator_FAdoxy

  end subroutine Init_RSPT_Temperature
    !  #]
  subroutine Print_RSPT_Temperature(RSPT_Temperature, prefix, error_flag)
    !  #[
    TYPE(RSPT_Temperature_type), intent(in) :: RSPT_Temperature     ! input
    character(len=*),           intent(in)  :: prefix        ! input
    integer,                    intent(out) :: error_flag    ! output

    call AsciiWrite_RSPT_Temperature(RSPT_Temperature, &
                                    fileunit_stdout, prefix, error_flag)

  end subroutine Print_RSPT_Temperature
    !  #]  
  subroutine AsciiWrite_RSPT_Temperature(RSPT_Temperature, &
                                        fileunit, prefix, error_flag)
    !  #[
    TYPE(RSPT_Temperature_type), intent(in) :: RSPT_Temperature     ! input
    integer,                    intent(in)  :: fileunit      ! input
    character(len=*),           intent(in)  :: prefix        ! input
    integer,                    intent(out) :: error_flag    ! output

    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(RSPT_Temperature%TC_8_RSPT_1,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%TC_8_RSPT_1      = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RSPT_Temperature%TC_9_RSPT_2,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%TC_9_RSPT_2      = "//trim(str_FAdoxy)
         
    call SetFAdoFull_or_Missing(RSPT_Temperature%TC_10_RSPT_3,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%TC_10_RSPT_3      = "//trim(str_FAdoxy)
         
    call SetFAdoFull_or_Missing(RSPT_Temperature%TC_11_RSPT_4,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%TC_11_RSPT_4      = "//trim(str_FAdoxy)         

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_RSPT_Temperature "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return
    
  end subroutine AsciiWrite_RSPT_Temperature
    !  #]  
  function GetByteSize_RSPT_Temperature() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 4*c_bytelen_FAdoxy
                 ! 4 items in total

    ! typical sizes
    ! memory size = 4*8  = 32 bytes
    ! file   size = 4*8  = 32 bytes
  end function GetByteSize_RSPT_Temperature
    !  #]
  subroutine Write_RSPT_Temperature(fileunit, RSPT_Temperature, error_flag)
    !  #[
    !integer,                    intent(in)  :: fileunit        ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(RSPT_Temperature_type), intent(in)  :: RSPT_Temperature ! input
    integer,                    intent(out) :: error_flag       ! result

    error_flag = no_error

    call write_FAdoxy_to_bin_file(fileunit, &
         RSPT_Temperature%TC_8_RSPT_1, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         RSPT_Temperature%TC_9_RSPT_2, error_flag)
    IF (error_flag .ne. no_error) goto 999    

    call write_FAdoxy_to_bin_file(fileunit, &
         RSPT_Temperature%TC_10_RSPT_3, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call write_FAdoxy_to_bin_file(fileunit, &
         RSPT_Temperature%TC_11_RSPT_4, error_flag)
    IF (error_flag .ne. no_error) goto 999    

    return

999 call logmsg(log_error,"ABORTING subroutine RSPT_Temperature")
    return

  end subroutine Write_RSPT_Temperature
    !  #]
  subroutine Read_RSPT_Temperature(fileunit, RSPT_Temperature, error_flag)
    !  #[

    !integer,                    intent(in)  :: fileunit        ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(RSPT_Temperature_type), intent(out) :: RSPT_Temperature ! result
    integer,                    intent(out) :: error_flag      ! result

    ! local variables
    real(FAdoxy)   :: value_FAdoxy

    error_flag = no_error

    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    RSPT_Temperature%TC_8_RSPT_1      = value_FAdoxy
    
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    RSPT_Temperature%TC_9_RSPT_2      = value_FAdoxy
    
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    RSPT_Temperature%TC_10_RSPT_3      = value_FAdoxy

    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    RSPT_Temperature%TC_11_RSPT_4      = value_FAdoxy


  end subroutine Read_RSPT_Temperature
    !  #]
  !---------------------------------------------------
  subroutine Init_Meas_Alt_Bin_PCD(Meas_Alt_Bin_PCD)
    !  #[
    TYPE(Meas_Alt_Bin_PCD_type), intent(out) :: Meas_Alt_Bin_PCD

    Meas_Alt_Bin_PCD%Mie_meas_invalid         = .false.
    Meas_Alt_Bin_PCD%Rayleigh_meas_invalid    = .false.
    Meas_Alt_Bin_PCD%Invalid_Mie_peak         = .false.
    call Init_Mie_Core_Char(Meas_Alt_Bin_PCD%Mie_Core_Char)
    Meas_Alt_Bin_PCD%scattering_ratio         = missing_indicator_FAdoxy
    Meas_Alt_Bin_PCD%refined_scattering_ratio = missing_indicator_FAdoxy
    Meas_Alt_Bin_PCD%Mie_snr                  = missing_indicator_FAdoxy
    Meas_Alt_Bin_PCD%refined_Mie_snr          = missing_indicator_FAdoxy
    Meas_Alt_Bin_PCD%Rayleigh_snr_channel_A   = missing_indicator_FAdoxy
    Meas_Alt_Bin_PCD%Rayleigh_snr_channel_B   = missing_indicator_FAdoxy

  end subroutine Init_Meas_Alt_Bin_PCD
    !  #]
  subroutine Print_Meas_Alt_Bin_PCD(Meas_Alt_Bin_PCD,prefix, error_flag)
    !  #[
    TYPE(Meas_Alt_Bin_PCD_type), intent(in)  :: Meas_Alt_Bin_PCD    ! input
    character(len=*),            intent(in)  :: prefix        ! input
    integer,                     intent(out) :: error_flag    ! output

    call AsciiWrite_Meas_Alt_Bin_PCD(Meas_Alt_Bin_PCD,&
                                     fileunit_stdout, prefix, error_flag)

  end subroutine Print_Meas_Alt_Bin_PCD
    !  #]
  subroutine AsciiWrite_Meas_Alt_Bin_PCD(Meas_Alt_Bin_PCD,&
                                         fileunit, prefix, error_flag)
    !  #[
    TYPE(Meas_Alt_Bin_PCD_type), intent(in)  :: Meas_Alt_Bin_PCD    ! input
    integer,                     intent(in)  :: fileunit      ! input
    character(len=*),            intent(in)  :: prefix        ! input
    integer,                     intent(out) :: error_flag    ! output

    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy

    error_flag = no_error

    if (Meas_Alt_Bin_PCD%Mie_meas_invalid) then
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_meas_invalid         = True"
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_meas_invalid         = False"
    end if

    if (Meas_Alt_Bin_PCD%Rayleigh_meas_invalid) then
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayleigh_meas_invalid    = True"
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayleigh_meas_invalid    = False"       
    end if

    if (Meas_Alt_Bin_PCD%Invalid_Mie_peak) then
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Invalid_Mie_peak         = True"
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Invalid_Mie_peak         = False"
    end if
    
    call AsciiWrite_Mie_Core_Char(Meas_Alt_Bin_PCD%Mie_Core_Char, fileunit,&
                                  prefix = trim(prefix)//"%Mie_Core_Char", &
                                  error_flag = error_flag)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Meas_Alt_Bin_PCD%scattering_ratio,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%scattering_ratio         = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Meas_Alt_Bin_PCD%refined_scattering_ratio,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%refined_scattering_ratio = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Meas_Alt_Bin_PCD%Mie_snr,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_snr                  = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Meas_Alt_Bin_PCD%refined_Mie_snr,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%refined_Mie_snr          = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Meas_Alt_Bin_PCD%Rayleigh_snr_channel_A,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_snr_channel_A   = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Meas_Alt_Bin_PCD%Rayleigh_snr_channel_B,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_snr_channel_B   = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Meas_Alt_Bin_PCD "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Meas_Alt_Bin_PCD
    !  #]
  function GetByteSize_Meas_Alt_Bin_PCD() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 3*c_bytelen_bool + &
                 GetByteSize_Mie_Core_Char() + &
                 6*c_bytelen_FAdoxy
                 ! 10 items in total

    ! typical sizes
    ! memory size = 3*4 + 44 + 6*8 = 104 bytes
    ! file   size = 3*1 + 42 + 6*8 =  93 bytes

  end function GetByteSize_Meas_Alt_Bin_PCD
    !  #]
  subroutine Write_Meas_Alt_Bin_PCD(fileunit,Meas_Alt_Bin_PCD, error_flag)
    !  #[
    !integer,                     intent(in)  :: fileunit            ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(Meas_Alt_Bin_PCD_type), intent(in)  :: Meas_Alt_Bin_PCD    ! input
    integer,                     intent(out) :: error_flag          ! result

    error_flag = no_error

    call write_Boolean_to_bin_file(fileunit, &
         Meas_Alt_Bin_PCD%Mie_meas_invalid, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_Boolean_to_bin_file(fileunit, &
         Meas_Alt_Bin_PCD%Rayleigh_meas_invalid, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_Boolean_to_bin_file(fileunit, &
         Meas_Alt_Bin_PCD%Invalid_Mie_peak, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call Write_Mie_Core_Char(fileunit, &
         Meas_Alt_Bin_PCD%Mie_Core_Char, error_flag)
    IF (error_flag .ne. no_error) goto 999

    if (missing_real(Meas_Alt_Bin_PCD%scattering_ratio)) then
       ! exception: define -1 to be missing for this item
       call write_FAdoxy_to_bin_file(fileunit, &
            missing_scattering_ratio, error_flag)
       IF (error_flag .ne. no_error) goto 999
    else
       call write_FAdoxy_to_bin_file(fileunit, &
            Meas_Alt_Bin_PCD%scattering_ratio, error_flag)
       IF (error_flag .ne. no_error) goto 999
    end if

    if (missing_real(Meas_Alt_Bin_PCD%refined_scattering_ratio)) then
       ! exception: define -1 to be missing for this item
       call write_FAdoxy_to_bin_file(fileunit, &
            missing_scattering_ratio, error_flag)
       IF (error_flag .ne. no_error) goto 999
    else
       call write_FAdoxy_to_bin_file(fileunit, &
            Meas_Alt_Bin_PCD%refined_scattering_ratio, error_flag)
       IF (error_flag .ne. no_error) goto 999
    end if
    
    if (missing_real(Meas_Alt_Bin_PCD%Mie_snr)) then
       ! exception: define -1 to be missing for this item
       call write_FAdoxy_to_bin_file(fileunit, &
            missing_snr_ratio, error_flag)
       IF (error_flag .ne. no_error) goto 999
    else
       call write_FAdoxy_to_bin_file(fileunit, &
            Meas_Alt_Bin_PCD%Mie_snr, error_flag)
       IF (error_flag .ne. no_error) goto 999
    end if

    if (missing_real(Meas_Alt_Bin_PCD%refined_Mie_snr)) then
       ! exception: define -1 to be missing for this item
       call write_FAdoxy_to_bin_file(fileunit, &
            missing_snr_ratio, error_flag)
       IF (error_flag .ne. no_error) goto 999
    else
       call write_FAdoxy_to_bin_file(fileunit, &
            Meas_Alt_Bin_PCD%refined_Mie_snr, error_flag)
       IF (error_flag .ne. no_error) goto 999
    end if
    
    if (missing_real(Meas_Alt_Bin_PCD%Rayleigh_snr_channel_A)) then
       ! exception: define -1 to be missing for this item
       call write_FAdoxy_to_bin_file(fileunit, &
            missing_snr_ratio, error_flag)
       IF (error_flag .ne. no_error) goto 999
    else
       call write_FAdoxy_to_bin_file(fileunit, &
            Meas_Alt_Bin_PCD%Rayleigh_snr_channel_A, error_flag)
       IF (error_flag .ne. no_error) goto 999
    end if

    if (missing_real(Meas_Alt_Bin_PCD%Rayleigh_snr_channel_B)) then
       ! exception: define -1 to be missing for this item
       call write_FAdoxy_to_bin_file(fileunit, &
            missing_snr_ratio, error_flag)
       IF (error_flag .ne. no_error) goto 999
    else
       call write_FAdoxy_to_bin_file(fileunit, &
            Meas_Alt_Bin_PCD%Rayleigh_snr_channel_B, error_flag)
       IF (error_flag .ne. no_error) goto 999
    end if

    return

999 call logmsg(log_error,"ABORTING subroutine Write_Meas_Alt_Bin_PCD")
    return

  end subroutine Write_Meas_Alt_Bin_PCD
    !  #]
  subroutine Read_Meas_Alt_Bin_PCD(fileunit,Meas_Alt_Bin_PCD, error_flag)
    !  #[
    !integer,                     intent(in)  :: fileunit            ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(Meas_Alt_Bin_PCD_type), intent(out) :: Meas_Alt_Bin_PCD    ! result
    integer,                     intent(out) :: error_flag          ! result

    ! local variables
    logical   :: value_l
    real(FAdoxy) :: value_FAdoxy

    error_flag = no_error

    ! read Mie_Measurement_Invalid
    call read_Boolean_from_bin_file(fileunit,value_l,error_flag,&
                description="Meas_Alt_Bin_PCD%Mie_meas_invalid")
    IF (error_flag .ne. no_error) return
    Meas_Alt_Bin_PCD%Mie_meas_invalid = value_l

    ! read Rayleigh_Measurement_Invalid
    call read_Boolean_from_bin_file(fileunit,value_l,error_flag,&
              description="Meas_Alt_Bin_PCD%Rayleigh_meas_invalid")
    IF (error_flag .ne. no_error) return
    Meas_Alt_Bin_PCD%Rayleigh_meas_invalid = value_l

    ! read Invalid_Mie_peak
    call read_Boolean_from_bin_file(fileunit,value_l,error_flag,&
              description="Meas_Alt_Bin_PCD%Invalid_Mie_peak")
    IF (error_flag .ne. no_error) return
    Meas_Alt_Bin_PCD%Invalid_Mie_peak = value_l

    ! read Mie_Core_Characteristics
    call Read_Mie_Core_Char(fileunit, &
         Meas_Alt_Bin_PCD%Mie_Core_Char, error_flag)
    IF (error_flag .ne. no_error) return

    ! read Scattering_Ratio
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Meas_Alt_Bin_PCD%scattering_ratio               = value_FAdoxy

    ! exception: define -1 to be missing for this item
    if ( abs(value_FAdoxy-missing_scattering_ratio) .lt. delta) &
         Meas_Alt_Bin_PCD%scattering_ratio = missing_indicator_FAdoxy

    ! read refined_Scattering_Ratio
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Meas_Alt_Bin_PCD%refined_scattering_ratio = value_FAdoxy
    
    ! exception: define -1 to be missing for this item
    if ( abs(value_FAdoxy-missing_scattering_ratio) .lt. delta) &
         Meas_Alt_Bin_PCD%refined_scattering_ratio = &
              missing_indicator_FAdoxy

    ! read Mie_Signal_to_Noise_Ratio
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Meas_Alt_Bin_PCD%Mie_snr                        = value_FAdoxy

    ! exception: define -1 to be missing for this item
    if ( abs(value_FAdoxy-missing_snr_ratio) .lt. delta) &
         Meas_Alt_Bin_PCD%Mie_snr = missing_indicator_FAdoxy

    ! read refined_Mie_Signal_to_Noise_Ratio
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Meas_Alt_Bin_PCD%refined_Mie_snr = value_FAdoxy
    
    ! exception: define -1 to be missing for this item
    if ( abs(value_FAdoxy-missing_snr_ratio) .lt. delta) &
         Meas_Alt_Bin_PCD%refined_Mie_snr = missing_indicator_FAdoxy

    ! read Rayleigh_Signal_to_Noise_Ratio_Channel_A
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Meas_Alt_Bin_PCD%Rayleigh_snr_channel_A         = value_FAdoxy

    ! exception: define -1 to be missing for this item
    if ( abs(value_FAdoxy-missing_snr_ratio) .lt. delta) &
         Meas_Alt_Bin_PCD%Rayleigh_snr_channel_A = missing_indicator_FAdoxy

    ! read Rayleigh_Signal_to_Noise_Ratio_Channel_B
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Meas_Alt_Bin_PCD%Rayleigh_snr_channel_B         = value_FAdoxy

    ! exception: define -1 to be missing for this item
    if ( abs(value_FAdoxy-missing_snr_ratio) .lt. delta) &
         Meas_Alt_Bin_PCD%Rayleigh_snr_channel_B = missing_indicator_FAdoxy

  end subroutine Read_Meas_Alt_Bin_PCD
    !  #]
  !---------------------------------------------------
  subroutine Init_Observation_PCD(Observation_PCD, N_range_gates, error_flag)
    !  #[

    TYPE(Observation_PCD_type), intent(out) :: Observation_PCD ! output
    integer,                    intent(in)  :: N_range_gates   ! input
    integer,                    intent(out) :: error_flag      ! output

    ! local variables
    integer :: AllocStatus, r, i
    integer, parameter :: N_sensors=6

    error_flag = no_error

    Observation_PCD%nr_meas_laser_freq_unlocked    = missing_indicator_IntAl
    Observation_PCD%nr_ref_laser_freq_unlocked     = missing_indicator_IntAl
    Observation_PCD%nr_sat_not_on_target_meas      = missing_indicator_IntAl
    Observation_PCD%nr_corrupt_mie_meas            = missing_indicator_IntAl
    Observation_PCD%nr_corrupt_rayleigh_meas       = missing_indicator_IntAl
    Observation_PCD%nr_corrupt_mie_ref_pulses      = missing_indicator_IntAl
    Observation_PCD%nr_corrupt_rayleigh_ref_pulses = missing_indicator_IntAl
    Observation_PCD%avg_laser_freq_offset          = missing_indicator_FAdoxy
    Observation_PCD%avg_UV_energy                  = missing_indicator_FAdoxy
    Observation_PCD%laser_freq_offset_std_dev      = missing_indicator_FAdoxy
    Observation_PCD%UV_energy_std_dev              = missing_indicator_FAdoxy
    Observation_PCD%Mie_Ref_Pulse_SNR              = missing_indicator_FAdoxy
    Observation_PCD%Mie_Ref_Pulse_Refined_SNR      = missing_indicator_FAdoxy
    Observation_PCD%Rayl_Ref_Pulse_SNR_Channel_A   = missing_indicator_FAdoxy
    Observation_PCD%Rayl_Ref_Pulse_SNR_Channel_B   = missing_indicator_FAdoxy
    Observation_PCD%nr_invalid_mie_peak            = missing_indicator_IntAl
    Observation_PCD%Polynomial_Fit_Data_Used       = .false.
    Observation_PCD%Corr_Mie_Ref_Pulse_Response    = missing_indicator_IntAl
    Observation_PCD%Corr_Rayl_Ref_Pulse_Response   = missing_indicator_IntAl

    IF (N_range_gates .eq. 0) THEN
       ! init it to be empty
       nullify(Observation_PCD%Obs_Alt_Bin_PCD)
    ELSE
       allocate(Observation_PCD%Obs_Alt_Bin_PCD(N_range_gates+1),&
            stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
                                "Init_Observation_PCD()")
          error_flag = error_allocate
          return
       END IF

       DO r=1,N_range_gates+1
          call Init_Obs_Alt_Bin_PCD(Observation_PCD%Obs_Alt_Bin_PCD(r))
       END DO
    END IF

    Observation_PCD%nr_mie_invalid_meas            = missing_indicator_IntAl
    Observation_PCD%nr_mie_invalid_ref_pulses      = missing_indicator_IntAl
    Observation_PCD%nr_rayleigh_invalid_meas       = missing_indicator_IntAl
    Observation_PCD%nr_rayleigh_invalid_ref_pulses = missing_indicator_IntAl

    Observation_PCD%mie_mean_emitted_freq          = missing_indicator_FAdoxy
    Observation_PCD%mie_emitted_freq_std_dev       = missing_indicator_FAdoxy
    Observation_PCD%rayleigh_mean_emitted_freq     = missing_indicator_FAdoxy
    Observation_PCD%rayleigh_emitted_freq_std_dev  = missing_indicator_FAdoxy
    Observation_PCD%multimode_ratio_quality_flag   = .FALSE.
    Observation_PCD%txa_frequency                  = missing_indicator_FAdoxy
    
    allocate(Observation_PCD%RSPT_Temperature(N_sensors), stat=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
      call logmsg(log_error,"Allocation failure in subroutine "//&
                            "Init_Observation_PCD()")
      error_flag = error_allocate
      return
    END IF

    DO i=1,N_sensors
      call Init_RSPT_Temperature(Observation_PCD%RSPT_Temperature(i))
    END DO  
  
  end subroutine Init_Observation_PCD
    !  #]
  subroutine Delete_Observation_PCD(Observation_PCD)
    !  #[
    TYPE(Observation_PCD_type), intent(inout) :: Observation_PCD

    IF (associated(Observation_PCD%Obs_Alt_Bin_PCD)) THEN
       deallocate(Observation_PCD%Obs_Alt_Bin_PCD)
       nullify(Observation_PCD%Obs_Alt_Bin_PCD)
    END IF

    IF (associated(Observation_PCD%RSPT_Temperature)) THEN
       deallocate(Observation_PCD%RSPT_Temperature)
       nullify(Observation_PCD%RSPT_Temperature)
    END IF


  end subroutine Delete_Observation_PCD
    !  #]
  subroutine Print_Observation_PCD(Observation_PCD, &
                                   prefix, PrintAll, error_flag)
    !  #[
    TYPE(Observation_PCD_type), intent(in)  :: Observation_PCD     ! input
    character(len=*),           intent(in)  :: prefix        ! input
    logical,                    intent(in)  :: PrintAll      ! input
    integer,                    intent(out) :: error_flag    ! output

    call AsciiWrite_Observation_PCD(Observation_PCD, &
                                    fileunit_stdout, prefix, PrintAll, &
                                    error_flag)

  end subroutine Print_Observation_PCD
    !  #]
  subroutine AsciiWrite_Observation_PCD(Observation_PCD, &
                                        fileunit, prefix, PrintAll, error_flag)
    !  #[
    TYPE(Observation_PCD_type), intent(in)  :: Observation_PCD     ! input
    integer,                    intent(in)  :: fileunit      ! input
    character(len=*),           intent(in)  :: prefix        ! input
    logical,                    intent(in)  :: PrintAll      ! input
    integer,                    intent(out) :: error_flag    ! output

    ! local variable
    integer :: s, r, step
    character(len=2)                  :: str_cntr
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=maxlen_IntAl)       :: str_IntAl

    error_flag = no_error

    call SetIntAl_or_missing(Observation_PCD%nr_meas_laser_freq_unlocked,&
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_meas_laser_freq_unlocked    = "//trim(str_IntAl)

    call SetIntAl_or_missing(Observation_PCD%nr_ref_laser_freq_unlocked,&
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_ref_laser_freq_unlocked     = "//trim(str_IntAl)

    call SetIntAl_or_missing(Observation_PCD%nr_sat_not_on_target_meas,&
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_sat_not_on_target_meas      = "//trim(str_IntAl)

    call SetIntAl_or_missing(Observation_PCD%nr_corrupt_mie_meas,&
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_corrupt_mie_meas            = "//trim(str_IntAl)

    call SetIntAl_or_missing(Observation_PCD%nr_corrupt_rayleigh_meas,&
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_corrupt_rayleigh_meas       = "//trim(str_IntAl)

    call SetIntAl_or_missing(Observation_PCD%nr_corrupt_mie_ref_pulses,&
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_corrupt_mie_ref_pulses      = "//trim(str_IntAl)

    call SetIntAl_or_missing(Observation_PCD%nr_corrupt_rayleigh_ref_pulses,&
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_corrupt_rayleigh_ref_pulses = "//trim(str_IntAl)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Observation_PCD%avg_laser_freq_offset,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%avg_laser_freq_offset          = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Observation_PCD%avg_UV_energy,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%avg_UV_energy                  = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Observation_PCD%laser_freq_offset_std_dev,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%laser_freq_offset_std_dev      = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Observation_PCD%UV_energy_std_dev,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%UV_energy_std_dev              = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Observation_PCD%Mie_Ref_Pulse_SNR,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Ref_Pulse_SNR              = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Observation_PCD%Mie_Ref_Pulse_Refined_SNR,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Ref_Pulse_Refined_SNR      = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Observation_PCD%Rayl_Ref_Pulse_SNR_Channel_A,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayl_Ref_Pulse_SNR_Channel_A   = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Observation_PCD%Rayl_Ref_Pulse_SNR_Channel_B,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayl_Ref_Pulse_SNR_Channel_B   = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAl_or_missing(Observation_PCD%nr_invalid_mie_peak,&
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_invalid_mie_peak            = "//trim(str_IntAl)

    if (Observation_PCD%Polynomial_Fit_Data_Used) then
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Polynomial_Fit_Data_Used       = True"
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Polynomial_Fit_Data_Used       = False"
    end if

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Observation_PCD%Corr_Mie_Ref_Pulse_Response,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Corr_Mie_Ref_Pulse_Response    = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Observation_PCD%Corr_Rayl_Ref_Pulse_Response,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Corr_Rayl_Ref_Pulse_Response   = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    IF (associated(Observation_PCD%Obs_Alt_Bin_PCD)) THEN
       ! get the size of the array
       s = size(Observation_PCD%Obs_Alt_Bin_PCD)
       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step=s-1
       END IF
       DO r=1,s,step
          write(str_cntr,"(i2.2)",err=998) r
          call AsciiWrite_Obs_Alt_Bin_PCD(Observation_PCD%Obs_Alt_Bin_PCD(r),&
               fileunit, &
               prefix=trim(prefix)//"%Obs_Alt_Bin_PCD("//trim(str_cntr)//")",&
               error_flag=error_flag)
       END DO
    ELSE
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "%Obs_Alt_Bin_PCD(:) [seems not associated]"
    END IF
 
    call SetIntAl_or_missing(Observation_PCD%nr_mie_invalid_meas,&
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_mie_invalid_meas            = "//trim(str_IntAl)

    call SetIntAl_or_missing(Observation_PCD%nr_mie_invalid_ref_pulses,&
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_mie_invalid_ref_pulses      = "//trim(str_IntAl)

    call SetIntAl_or_missing(Observation_PCD%nr_rayleigh_invalid_meas,&
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_rayleigh_invalid_meas       = "//trim(str_IntAl)

    call SetIntAl_or_missing(Observation_PCD%nr_rayleigh_invalid_ref_pulses,&
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_rayleigh_invalid_ref_pulses = "//trim(str_IntAl)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Observation_PCD%mie_mean_emitted_freq,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%mie_mean_emitted_freq          = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Observation_PCD%mie_emitted_freq_std_dev,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%mie_emitted_freq_std_dev       = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Observation_PCD%rayleigh_mean_emitted_freq,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%rayleigh_mean_emitted_freq     = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Observation_PCD%rayleigh_emitted_freq_std_dev,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%rayleigh_emitted_freq_std_dev  = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    if (Observation_PCD%multimode_ratio_quality_flag) then
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%multimode_ratio_quality_flag  = True"
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%multimode_ratio_quality_flag  = False"
    end if

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Observation_PCD%txa_frequency,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%txa_frequency          = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    IF (associated(Observation_PCD%RSPT_Temperature)) THEN
       ! get the size of the array
       s = size(Observation_PCD%RSPT_Temperature)
       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step=s-1
       END IF
       DO r=1,s,step
          write(str_cntr,"(i2.2)",err=998) r
          call AsciiWrite_RSPT_Temperature(Observation_PCD%RSPT_Temperature(r),&
               fileunit, &
               prefix=trim(prefix)//"%RSPT_Temperature("//trim(str_cntr)//")",&
               error_flag=error_flag)
       END DO
    ELSE
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "%RSPT_Temperature(:) [seems not associated]"
    END IF    
    
    
    return

998 call logmsg(log_error,"conversion error in "//&
         "AsciiWrite_Observation_PCD: "//&
         "could not convert the counter r to a string ..")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Observation_PCD "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Observation_PCD
    !  #]
  function GetByteSize_Observation_PCD(Observation_PCD) result(c_bytesize)
    !  #[
    TYPE(Observation_PCD_type), intent(in)  :: Observation_PCD ! input
    integer :: c_bytesize ! result

    c_bytesize = 7*c_bytelen_IntAl  + &
                 8*c_bytelen_FAdoxy + &
                 1*c_bytelen_IntAl  + &
                 1*c_bytelen_bool   + &
                 2*c_bytelen_FAdoxy + &
                 size(Observation_PCD%Obs_Alt_Bin_PCD) * & ! 25
                    GetByteSize_Obs_Alt_Bin_PCD() + & ! 25*164/162=4100/4050
                 4*c_bytelen_IntAl  + &
                 4*c_bytelen_FAdoxy + &
                 1*c_bytelen_bool   + &
                 1*c_bytelen_FAdoxy + &
                 size(Observation_PCD%RSPT_Temperature) * & ! 6
                   GetByteSize_RSPT_Temperature() + &  !6*32
                 4 ! spare_bytes
                 ! 35 items in total

    ! typical sizes
    ! memory size = 7*4 + 8*8 + 1*4 + 1*4 + 2*8 +
    !               4100 + 4*4 + 4*8 + 1*4 +1*8 + 6*32    = 4468 bytes
    !               (25*164)
    ! file   size = 7*4 + 8*8 + 1*4 + 1*1 + 2*8 +
    !               4050 + 4*4 + 4*8 + 1*1 + 1*8 +6*32    = 4416 bytes
    !               (25*162)

  end function GetByteSize_Observation_PCD
  !  #]
  subroutine Write_Observation_PCD(fileunit, Observation_PCD, error_flag)
    !  #[
    !integer,                    intent(in)  :: fileunit        ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(Observation_PCD_type), intent(in)  :: Observation_PCD ! input
    integer,                    intent(out) :: error_flag      ! result

    ! local variables
    integer        :: r, s
    integer        :: nr_of_zero_bytes

    error_flag = no_error

    call write_IntAl_to_bin_file(fileunit, &
         Observation_PCD%nr_meas_laser_freq_unlocked, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_IntAl_to_bin_file(fileunit, &
         Observation_PCD%nr_ref_laser_freq_unlocked, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_IntAl_to_bin_file(fileunit, &
         Observation_PCD%nr_sat_not_on_target_meas, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_IntAl_to_bin_file(fileunit, &
         Observation_PCD%nr_corrupt_mie_meas, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_IntAl_to_bin_file(fileunit, &
         Observation_PCD%nr_corrupt_rayleigh_meas, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call write_IntAl_to_bin_file(fileunit, &
         Observation_PCD%nr_corrupt_mie_ref_pulses, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_IntAl_to_bin_file(fileunit, &
         Observation_PCD%nr_corrupt_rayleigh_ref_pulses, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Observation_PCD%avg_laser_freq_offset, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Observation_PCD%avg_UV_energy, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Observation_PCD%laser_freq_offset_std_dev, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Observation_PCD%UV_energy_std_dev, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Observation_PCD%Mie_Ref_Pulse_SNR, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Observation_PCD%Mie_Ref_Pulse_Refined_SNR, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Observation_PCD%Rayl_Ref_Pulse_SNR_Channel_A, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Observation_PCD%Rayl_Ref_Pulse_SNR_Channel_B, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_IntAl_to_bin_file(fileunit, &
         Observation_PCD%nr_invalid_mie_peak, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_Boolean_to_bin_file(fileunit, &
         Observation_PCD%Polynomial_Fit_Data_Used, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Observation_PCD%Corr_Mie_Ref_Pulse_Response, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Observation_PCD%Corr_Rayl_Ref_Pulse_Response, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    IF (.not. associated(Observation_PCD%Obs_Alt_Bin_PCD)) THEN
       call logmsg(log_error,"ERROR in Write_Observation_PCD(): "//&
                   "the datastructure: Observation_PCD%Obs_Alt_Bin_PCD "//&
                   "seems to be not associated ....")
       error_flag = error_programming
       goto 999
    END IF

    s =  size(Observation_PCD%Obs_Alt_Bin_PCD)
    DO r=1,s ! N_range_gates=25 
       call Write_Obs_Alt_Bin_PCD(fileunit, Observation_PCD%Obs_Alt_Bin_PCD(r),&
                                  error_flag)
       IF (error_flag .ne. no_error) goto 999
    END DO

    call write_IntAl_to_bin_file(fileunit, &
         Observation_PCD%nr_mie_invalid_meas, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call write_IntAl_to_bin_file(fileunit, &
         Observation_PCD%nr_mie_invalid_ref_pulses, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call write_IntAl_to_bin_file(fileunit, &
         Observation_PCD%nr_rayleigh_invalid_meas, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_IntAl_to_bin_file(fileunit, &
         Observation_PCD%nr_rayleigh_invalid_ref_pulses, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Observation_PCD%mie_mean_emitted_freq, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Observation_PCD%mie_emitted_freq_std_dev, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Observation_PCD%rayleigh_mean_emitted_freq, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Observation_PCD%rayleigh_emitted_freq_std_dev, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_Boolean_to_bin_file(fileunit, &
         Observation_PCD%multimode_ratio_quality_flag, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Observation_PCD%txa_frequency, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    IF (.not. associated(Observation_PCD%RSPT_Temperature)) THEN
       call logmsg(log_error,"ERROR in Write_Observation_PCD(): "//&
                   "the datastructure: Observation_PCD%RSPT_Temperature "//&
                   "seems to be not associated ....")
       error_flag = error_programming
       goto 999
    END IF

    s =  size(Observation_PCD%RSPT_Temperature)
    DO r=1,s ! N_sensors=6 
       call Write_RSPT_Temperature(fileunit, Observation_PCD%RSPT_Temperature(r),&
                                  error_flag)
       IF (error_flag .ne. no_error) goto 999
    END DO   
    
    ! write the 4 byte spare_3
    nr_of_zero_bytes = 4
    call write_SpareBytes_to_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    return

999 call logmsg(log_error,"ABORTING subroutine Write_Observation_PCD")
    return

  end subroutine Write_Observation_PCD
    !  #]
  subroutine Read_Observation_PCD(fileunit, Observation_PCD, &
                                  N_range_gates, error_flag)
    !  #[

    !integer,                    intent(in)    :: fileunit        ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(Observation_PCD_type), intent(inout) :: Observation_PCD ! result
    integer,                    intent(in)    :: N_range_gates   ! input
    integer,                    intent(out)   :: error_flag      ! result

    ! local variables
    integer(IntAl) :: value_IntAl
    real(FAdoxy)   :: value_FAdoxy
    integer        :: r, s
    logical        :: value_logical
    integer        :: nr_of_zero_bytes
    character(len=30) :: str_size1, str_size2

    error_flag = no_error

    ! read nr_meas_laser_freq_unlocked
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%nr_meas_laser_freq_unlocked = value_IntAl

    ! read nr_ref_laser_freq_unlocked
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%nr_ref_laser_freq_unlocked = value_IntAl

    ! read nr_sat_not_on_target_meas
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%nr_sat_not_on_target_meas = value_IntAl

    ! read nr_corrupt_mie_meas
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%nr_corrupt_mie_meas = value_IntAl

    ! read nr_corrupt_rayleigh_meas
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%nr_corrupt_rayleigh_meas = value_IntAl

    ! read nr_corrupt_mie_ref_pulses
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%nr_corrupt_mie_ref_pulses = value_IntAl

    ! read nr_corrupt_rayleigh_ref_pulses
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%nr_corrupt_rayleigh_ref_pulses = value_IntAl

    ! read avg_laser_freq_offset
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%avg_laser_freq_offset = value_FAdoxy

    ! read avg_UV_energy
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%avg_UV_energy = value_FAdoxy

    ! read laser_freq_offset_std_dev
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%laser_freq_offset_std_dev = value_FAdoxy

    ! read UV_energy_std_dev
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%UV_energy_std_dev = value_FAdoxy

    ! read Mie_Ref_Pulse_SNR
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%Mie_Ref_Pulse_SNR = value_FAdoxy

    ! read Mie_Ref_Pulse_Refined_SNR
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%Mie_Ref_Pulse_Refined_SNR = value_FAdoxy

    ! read Rayl_Ref_Pulse_SNR_Channel_A
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%Rayl_Ref_Pulse_SNR_Channel_A = value_FAdoxy

    ! read Rayl_Ref_Pulse_SNR_Channel_B
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%Rayl_Ref_Pulse_SNR_Channel_B = value_FAdoxy

    ! read nr_invalid_mie_peak
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%nr_invalid_mie_peak = value_IntAl

    ! read Polynomial_Fit_Data_Used
    call read_Boolean_from_bin_file(fileunit,value_logical,error_flag,&
                description="Polynomial_Fit_Data_Used")
    IF (error_flag .ne. no_error) return
    Observation_PCD%Polynomial_Fit_Data_Used = value_logical

    ! read Corr_Mie_Ref_Pulse_Response
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%Corr_Mie_Ref_Pulse_Response = value_FAdoxy

    ! read Corr_Rayl_Ref_Pulse_Response
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%Corr_Rayl_Ref_Pulse_Response = value_FAdoxy

    IF (.not. associated(Observation_PCD%Obs_Alt_Bin_PCD)) THEN
       call logmsg(log_error,"ERROR in Read_Observation_PCD(): "//&
                   "the datastructure: Observation_PCD%Obs_Alt_Bin_PCD "//&
                   "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF

    ! check if the struct was initialised with the correct nr of rangegates
    s =  size(Observation_PCD%Obs_Alt_Bin_PCD)
    IF (N_range_gates .ne. s) THEN
       write(str_size1,*,err=998)  N_range_gates
       write(str_size2,*,err=999)  s
       call logmsg(log_error,"ERROR in Read_Observation_PCD(): "//&
                   "the datastructure Observation_PCD%Obs_Alt_Bin_PCD(:) "//&
                   "has room for "//trim(adjustl(str_size2))//&
                   " rangegates, but the nr of rangegates in the current "//&
                   "datafile seems to be "//trim(adjustl(str_size1)))
       error_flag = error_programming
       return
    END IF

    ! read the Obs_Alt_Bin_PCD structure for the 24 rangegates
    DO r=1,N_range_gates ! 25
       call Read_Obs_Alt_Bin_PCD(fileunit,Observation_PCD%Obs_Alt_Bin_PCD(r),&
                                 error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! read nr_mie_invalid_meas
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%nr_mie_invalid_meas = value_IntAl

    ! read nr_mie_invalid_ref_pulses
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%nr_mie_invalid_ref_pulses = value_IntAl

    ! read nr_rayleigh_invalid_meas
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%nr_rayleigh_invalid_meas = value_IntAl

    ! read nr_rayleigh_invalid_ref_pulses
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%nr_rayleigh_invalid_ref_pulses = value_IntAl

    ! read mie_mean_emitted_freq
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%mie_mean_emitted_freq = value_FAdoxy

    ! read mie_emitted_freq_std_dev
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%mie_emitted_freq_std_dev = value_FAdoxy

    ! read rayleigh_mean_emitted_freq
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%rayleigh_mean_emitted_freq = value_FAdoxy

    ! read rayleigh_emitted_freq_std_dev
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%rayleigh_emitted_freq_std_dev = value_FAdoxy

    ! read multimode_ratio_quality_flag
    call read_Boolean_from_bin_file(fileunit,value_logical,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%multimode_ratio_quality_flag = value_logical

    ! read txa_frequency
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Observation_PCD%txa_frequency = value_FAdoxy
   
    ! read RSPT_Temperature
    s =  size(Observation_PCD%RSPT_Temperature)
    ! read the RSPT_Temperature structure for the 6 sensors
    DO r=1,s ! 6
       call Read_RSPT_Temperature(fileunit,Observation_PCD%RSPT_Temperature(r),&
                                 error_flag)
       IF (error_flag .ne. no_error) return
    END DO   
    
    ! read the 4 byte spare_3
    nr_of_zero_bytes = 4
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) return
    
    return

998 call logmsg(log_error,"ERROR in Read_Observation_PCD: "//&
                "could not convert variable N_range_gates into a string")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in Read_Observation_PCD: "//&
                "could not convert variable s into a string")
    error_flag = error_writing_file
    return

  end subroutine Read_Observation_PCD
    !  #]
  !---------------------------------------------------
  subroutine Init_Measurement_PCD(Measurement_PCD, N_range_gates, error_flag)
    !  #[
    TYPE(Measurement_PCD_type), intent(inout) :: Measurement_PCD ! output
    integer,                    intent(in)    :: N_range_gates   ! input
    integer,                    intent(out)   :: error_flag      ! output

    ! local variables
    integer :: AllocStatus, r

    error_flag = no_error

    Measurement_PCD%num_mie_invalid_ref_pulses      = missing_indicator_IntAl
    Measurement_PCD%num_rayleigh_invalid_ref_pulses = missing_indicator_IntAl

    Measurement_PCD%mie_ref_pulse_DCO               = missing_indicator_FAdoxy
    Measurement_PCD%rayleigh_ref_pulse_DCO          = missing_indicator_FAdoxy
    Measurement_PCD%mie_meas_pulse_DCO              = missing_indicator_FAdoxy
    Measurement_PCD%rayleigh_meas_pulse_DCO         = missing_indicator_FAdoxy

    Measurement_PCD%avg_laser_freq_offset           = missing_indicator_FAdoxy
    Measurement_PCD%avg_UV_energy                   = missing_indicator_FAdoxy
    Measurement_PCD%laser_freq_offset_std_dev       = missing_indicator_FAdoxy
    Measurement_PCD%UV_energy_std_dev               = missing_indicator_FAdoxy

    Measurement_PCD%Mie_Ref_Pulse_SNR               = missing_indicator_FAdoxy
    Measurement_PCD%Mie_Ref_Pulse_Refined_SNR       = missing_indicator_FAdoxy
    Measurement_PCD%Rayl_Ref_Pulse_SNR_Channel_A    = missing_indicator_FAdoxy
    Measurement_PCD%Rayl_Ref_Pulse_SNR_Channel_B    = missing_indicator_FAdoxy

    IF (N_range_gates .eq. 0) THEN
       ! init it to be empty
       nullify(Measurement_PCD%Meas_Alt_Bin_PCD)
    ELSE
       allocate(Measurement_PCD%Meas_Alt_Bin_PCD(N_range_gates+1),&
            stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
                                "Init_Measurement_PCD()")
          error_flag = error_allocate
          return
       ENDIF
       
       DO r=1,N_range_gates+1
          call Init_Meas_Alt_Bin_PCD(Measurement_PCD%Meas_Alt_Bin_PCD(r))
       END DO
    END IF

    Measurement_PCD%vel_of_att_uncertainty_error   = missing_indicator_FAdoxy

    Measurement_PCD%mie_mean_emitted_freq          = missing_indicator_FAdoxy
    Measurement_PCD%mie_emitted_freq_std_dev       = missing_indicator_FAdoxy
    Measurement_PCD%reference_pulse_FWHM           = missing_indicator_FAdoxy
    Measurement_PCD%rayleigh_mean_emitted_freq     = missing_indicator_FAdoxy
    Measurement_PCD%rayleigh_emitted_freq_std_dev  = missing_indicator_FAdoxy
    Measurement_PCD%uv_energy_quality_flag         = .FALSE.

  end subroutine Init_Measurement_PCD
    !  #]
  subroutine Delete_Measurement_PCD(Measurement_PCD)
    !  #[
    TYPE(Measurement_PCD_type), intent(inout) :: Measurement_PCD ! output

    IF (associated(Measurement_PCD%Meas_Alt_Bin_PCD)) THEN
       deallocate(Measurement_PCD%Meas_Alt_Bin_PCD)
       nullify(Measurement_PCD%Meas_Alt_Bin_PCD)
    END IF

  end subroutine Delete_Measurement_PCD
    !  #]
  subroutine Print_Measurement_PCD(Measurement_PCD, &
                                   prefix, PrintAll, error_flag)
    !  #[
    TYPE(Measurement_PCD_type), intent(in)  :: Measurement_PCD     ! input
    character(len=*),           intent(in)  :: prefix        ! input
    logical,                    intent(in)  :: PrintAll      ! input
    integer,                    intent(out) :: error_flag    ! output

    call AsciiWrite_Measurement_PCD(Measurement_PCD, &
                                    fileunit_stdout, &
                                    prefix, PrintAll, error_flag)

  end subroutine Print_Measurement_PCD
    !  #]
  subroutine AsciiWrite_Measurement_PCD(Measurement_PCD, &
                                        fileunit, prefix, PrintAll, error_flag)
    !  #[
    TYPE(Measurement_PCD_type), intent(in)  :: Measurement_PCD     ! input
    integer,                    intent(in)  :: fileunit      ! input
    character(len=*),           intent(in)  :: prefix        ! input
    logical,                    intent(in)  :: PrintAll      ! input
    integer,                    intent(out) :: error_flag    ! output

    ! local variables
    integer :: s, r, step
    character(len=2)                  :: str_cntr
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=maxlen_IntAl)       :: str_IntAl

    error_flag = no_error

    call SetIntAl_or_missing(Measurement_PCD%num_mie_invalid_ref_pulses,&
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%num_mie_invalid_ref_pulses             = "//&
         trim(str_IntAl)

    call SetIntAl_or_missing(Measurement_PCD%num_rayleigh_invalid_ref_pulses,&
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%num_rayleigh_invalid_ref_pulses        = "//&
         trim(str_IntAl)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Measurement_PCD%mie_ref_pulse_DCO,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%mie_ref_pulse_DCO                      = "//&
         trim(str_FAdoxy)
    
    call SetFAdoFull_or_Missing(Measurement_PCD%rayleigh_ref_pulse_DCO,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%rayleigh_ref_pulse_DCO                 = "//&
         trim(str_FAdoxy)
    
    call SetFAdoFull_or_Missing(Measurement_PCD%mie_meas_pulse_DCO,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%mie_meas_pulse_DCO                     = "//&
         trim(str_FAdoxy)
    
    call SetFAdoFull_or_Missing(Measurement_PCD%rayleigh_meas_pulse_DCO,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%rayleigh_meas_pulse_DCO                = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Measurement_PCD%avg_laser_freq_offset,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%avg_laser_freq_offset                  = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Measurement_PCD%avg_UV_energy,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%avg_UV_energy                          = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Measurement_PCD%laser_freq_offset_std_dev,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%laser_freq_offset_std_dev              = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Measurement_PCD%UV_energy_std_dev,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%UV_energy_std_dev                      = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Measurement_PCD%Mie_Ref_Pulse_SNR,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Ref_Pulse_SNR                      = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Measurement_PCD%Mie_Ref_Pulse_Refined_SNR,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Ref_Pulse_Refined_SNR              = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Measurement_PCD%Rayl_Ref_Pulse_SNR_Channel_A,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayl_Ref_Pulse_SNR_Channel_A           = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Measurement_PCD%Rayl_Ref_Pulse_SNR_Channel_B,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayl_Ref_Pulse_SNR_Channel_B           = "//&
         trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    IF (associated(Measurement_PCD%Meas_Alt_Bin_PCD)) THEN
       ! get the size of the array
       s = size(Measurement_PCD%Meas_Alt_Bin_PCD)
       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step=s-1
       END IF
       DO r=1,s,step
          write(str_cntr,"(i2.2)",err=998) r
          call AsciiWrite_Meas_Alt_Bin_PCD(&
                    Measurement_PCD%Meas_Alt_Bin_PCD(r), &
                    fileunit, &
                    prefix=trim(prefix)//"%Meas_Alt_Bin_PCD("//&
                    trim(str_cntr)//")", &
                    error_flag=error_flag)
       END DO
    ELSE
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "%Meas_Alt_Bin_PCD(:) [seems not associated]"
    END IF

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Measurement_PCD%vel_of_att_uncertainty_error,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%vel_of_att_uncertainty_error           = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Measurement_PCD%mie_mean_emitted_freq,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%mie_mean_emitted_freq                  = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Measurement_PCD%mie_emitted_freq_std_dev,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%mie_emitted_freq_std_dev               = "//&
         trim(str_FAdoxy)

   call SetFAdoFull_or_Missing(Measurement_PCD%reference_pulse_FWHM,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%reference_pulse_FWHM                   = "//&
         trim(str_FAdoxy)

   call SetFAdoFull_or_Missing(Measurement_PCD%rayleigh_mean_emitted_freq,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%rayleigh_mean_emitted_freq             = "//&
         trim(str_FAdoxy)

   call SetFAdoFull_or_Missing(Measurement_PCD%rayleigh_emitted_freq_std_dev,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%rayleigh_emitted_freq_std_dev          = "//&
         trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    if (Measurement_PCD%uv_energy_quality_flag) then
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%uv_energy_quality_flag                 = True"
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%uv_energy_quality_flag                 = False"
    end if
  
    return

998 call logmsg(log_error,"conversion error in "//&
         "AsciiWrite_Measurement_PCD: "//&
         "could not convert the counter r to a string ..")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Measurement_PCD "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Measurement_PCD
    !  #]
  function GetByteSize_Measurement_PCD(Measurement_PCD) result(c_bytesize)
    !  #[
    type(Measurement_PCD_type), intent(in) :: Measurement_PCD
    integer :: c_bytesize ! result

    c_bytesize = 2*c_bytelen_IntAl  + &
                 12*c_bytelen_FAdoxy + &
                 size(Measurement_PCD%Meas_Alt_Bin_PCD) * & ! 25
                     GetByteSize_Meas_Alt_Bin_PCD()     + & ! 25*104/93
                 6*c_bytelen_FAdoxy + &
                 1*c_bytelen_bool   + &
                 8 ! spare_bytes
                 ! 18 items in total

    ! typical sizes
    ! memory size = 2*4 + 12*8 + 25*104 + 6*8 + 1*4     = 2756 bytes
    !                            (2600)
    ! file   size = 2*4 + 12*8 + 25* 93 + 6*8 + 1*1 + 8 = 2486 bytes
    !                            (2325)

  end function GetByteSize_Measurement_PCD
  !  #]
  subroutine Write_Measurement_PCD(fileunit, Measurement_PCD, error_flag)
    !  #[
    !integer,                    intent(in)    :: fileunit        ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(Measurement_PCD_type), intent(in)    :: Measurement_PCD ! input
    integer,                    intent(out)   :: error_flag      ! result

    ! local variables
    integer        :: r, s
    integer        :: nr_of_zero_bytes

    error_flag = no_error

    call write_IntAl_to_bin_file(fileunit, &
         Measurement_PCD%num_mie_invalid_ref_pulses, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call write_IntAl_to_bin_file(fileunit, &
         Measurement_PCD%num_rayleigh_invalid_ref_pulses, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Measurement_PCD%mie_ref_pulse_DCO, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Measurement_PCD%rayleigh_ref_pulse_DCO, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Measurement_PCD%mie_meas_pulse_DCO, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Measurement_PCD%rayleigh_meas_pulse_DCO, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Measurement_PCD%avg_laser_freq_offset, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Measurement_PCD%avg_UV_energy, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Measurement_PCD%laser_freq_offset_std_dev, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Measurement_PCD%UV_energy_std_dev, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Measurement_PCD%Mie_Ref_Pulse_SNR, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Measurement_PCD%Mie_Ref_Pulse_Refined_SNR, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Measurement_PCD%Rayl_Ref_Pulse_SNR_Channel_A, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Measurement_PCD%Rayl_Ref_Pulse_SNR_Channel_B, error_flag)
    IF (error_flag .ne. no_error) goto 999

    IF (.not. associated(Measurement_PCD%Meas_Alt_Bin_PCD)) THEN
       call logmsg(log_error,"ERROR in Write_Measurement_PCD(): "//&
            "the datastructure: Measurement_PCD%Meas_Alt_Bin_PCD(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       goto 999
    END IF

    s = size(Measurement_PCD%Meas_Alt_Bin_PCD)
    DO r=1,s ! N_range_gates = 25
       call Write_Meas_Alt_Bin_PCD(fileunit,&
            Measurement_PCD%Meas_Alt_Bin_PCD(r), error_flag)
       IF (error_flag .ne. no_error) goto 999
    END DO
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Measurement_PCD%vel_of_att_uncertainty_error, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Measurement_PCD%mie_mean_emitted_freq, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Measurement_PCD%mie_emitted_freq_std_dev, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Measurement_PCD%reference_pulse_FWHM, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Measurement_PCD%rayleigh_mean_emitted_freq, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_FAdoxy_to_bin_file(fileunit, &
         Measurement_PCD%rayleigh_emitted_freq_std_dev, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_Boolean_to_bin_file(fileunit, &
         Measurement_PCD%uv_energy_quality_flag, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! write the 8 byte spare_4
    nr_of_zero_bytes = 8
    call write_SpareBytes_to_bin_file(fileunit, nr_of_zero_bytes, error_flag)
    IF (error_flag .ne. no_error) goto 999

    return

999 call logmsg(log_error,"ABORTING subroutine Write_Measurement_PCD")
    return

  end subroutine Write_Measurement_PCD
    !  #]
  subroutine Read_Measurement_PCD(fileunit, Measurement_PCD, &
                                  N_range_gates, error_flag)
    !  #[
    !integer,                    intent(in)    :: fileunit        ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(Measurement_PCD_type), intent(inout) :: Measurement_PCD ! result
    integer,                    intent(in)    :: N_range_gates   ! input
    integer,                    intent(out)   :: error_flag      ! result

    ! local variables
    integer(IntAl) :: value_IntAl
    real(FAdoxy)   :: value_FAdoxy
    integer        :: r, s
    logical        :: value_logical
    integer        :: nr_of_zero_bytes
    character(len=30) :: str_size1, str_size2

    error_flag = no_error

    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%num_mie_invalid_ref_pulses = value_IntAl

    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%num_rayleigh_invalid_ref_pulses = value_IntAl

    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%mie_ref_pulse_DCO = value_FAdoxy
    
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%rayleigh_ref_pulse_DCO = value_FAdoxy
    
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%mie_meas_pulse_DCO = value_FAdoxy
    
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%rayleigh_meas_pulse_DCO = value_FAdoxy
    
    ! read avg_laser_freq_offset
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%avg_laser_freq_offset = value_FAdoxy

    ! read avg_UV_energy
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%avg_UV_energy = value_FAdoxy

    ! read laser_freq_offset_std_dev
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%laser_freq_offset_std_dev = value_FAdoxy

    ! read UV_energy_std_dev
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%UV_energy_std_dev = value_FAdoxy

    ! read 
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%Mie_Ref_Pulse_SNR = value_FAdoxy

    ! read 
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%Mie_Ref_Pulse_Refined_SNR = value_FAdoxy

    ! read 
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%Rayl_Ref_Pulse_SNR_Channel_A = value_FAdoxy

    ! read 
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%Rayl_Ref_Pulse_SNR_Channel_B = value_FAdoxy

    IF (.not. associated(Measurement_PCD%Meas_Alt_Bin_PCD)) THEN
       call logmsg(log_error,"ERROR in Read_Measurement_PCD(): "//&
            "the datastructure: Measurement_PCD%Meas_Alt_Bin_PCD(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF

    ! check if the struct was initialised with the correct nr of rangegates
    s = size(Measurement_PCD%Meas_Alt_Bin_PCD)
    IF (N_range_gates .ne. s) THEN
       write(str_size1,*,err=998)  N_range_gates
       write(str_size2,*,err=999)  s
       call logmsg(log_error,"ERROR in Read_Measurement_PCD(): "//&
            "the datastructure Measurement_PCD%Meas_Alt_Bin_PCD(:) "//&
            "has room for "//trim(adjustl(str_size2))//&
            " rangegates, but the nr of rangegates in the current "//&
            "datafile seems to be "//trim(adjustl(str_size1)))
       error_flag = error_programming
       return
    END IF

    ! read the Meas_Alt_Bin_PCD structure for the 24 rangegates
    DO r=1,N_range_gates ! 25
       call Read_Meas_Alt_Bin_PCD(fileunit,&
            Measurement_PCD%Meas_Alt_Bin_PCD(r), &
            error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%vel_of_att_uncertainty_error = value_FAdoxy

    ! read mie_mean_emitted_freq
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%mie_mean_emitted_freq = value_FAdoxy

    ! read mie_emitted_freq_std_dev
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%mie_emitted_freq_std_dev = value_FAdoxy

    ! read reference_pulse_FWHM
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%reference_pulse_FWHM = value_FAdoxy

    ! read rayleigh_mean_emitted_freq
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%rayleigh_mean_emitted_freq = value_FAdoxy

    ! read rayleigh_emitted_freq_std_dev
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%rayleigh_emitted_freq_std_dev = value_FAdoxy

    ! read uv_energy_quality_flag
    call read_Boolean_from_bin_file(fileunit,value_logical,error_flag)
    IF (error_flag .ne. no_error) return
    Measurement_PCD%uv_energy_quality_flag = value_logical

    ! read the 8 byte spare_4
    nr_of_zero_bytes = 8
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) return

    return

998 call logmsg(log_error,"ERROR in Read_Measurement_PCD(): "//&
         "conversion error in Read_Measurement_PCD: "//&
         "could not convert the variable N_range_gates to a string ..")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in Read_Measurement_PCD(): "//&
         "conversion error in Read_Measurement_PCD: "//&
         "could not convert the variable s to a string ..")
    error_flag = error_writing_file
    return

  end subroutine Read_Measurement_PCD
    !  #]
  !---------------------------------------------------
  subroutine Init_L1B_PCD_ADS(PCD_ADS, N_meas, N_range_gates, error_flag)
    !  #[
    TYPE(L1B_PCD_ADS_type), pointer     :: PCD_ADS         ! output
    integer,                intent(in)  :: N_meas          ! input
    integer,                intent(in)  :: N_range_gates   ! input
    integer,                intent(out) :: error_flag      ! output

    ! local variables
    integer :: AllocStatus, i

    error_flag = no_error
    IF (.not. associated(PCD_ADS) ) THEN
       call logmsg(log_error,"ERROR in Init_PCD_ADS: "//&
                   "the pointer PCD_ADS seems not associated !!!")
       error_flag = error_programming
       return
    ENDIF

    call InitDateTime(PCD_ADS%start_of_obs_datetime)

    PCD_ADS%nmeas   = missing_indicator_IntAs
    PCD_ADS%npulses = missing_indicator_IntAs

    call Init_Observation_PCD(PCD_ADS%Observation_PCD, N_range_gates, &
                              error_flag)
    IF (error_flag .ne. no_error) return

    IF (N_meas .eq. 0) THEN
       ! init it to be empty
       nullify(PCD_ADS%Measurement_PCD)
    ELSE
       allocate(PCD_ADS%Measurement_PCD(1:N_meas),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"ERROR: Allocation failure in "//&
                      "subroutine Init_PCD_ADS")
          error_flag = error_allocate
          return
       END IF
       DO i=1,N_meas
          call Init_Measurement_PCD(PCD_ADS%Measurement_PCD(i),N_range_gates, &
                                    error_flag)
          IF (error_flag .ne. no_error) return
       END DO
       PCD_ADS%nmeas = int(N_meas,IntAs) ! Consistent with allocate/init.
    END IF

  end subroutine Init_L1B_PCD_ADS
    !  #]
  subroutine Delete_L1B_PCD_ADS(PCD_ADS)
    !  #[

    TYPE(L1B_PCD_ADS_type), pointer :: PCD_ADS ! input/output

    ! local variable
    integer :: m

    IF (.not. associated(PCD_ADS) ) return  ! nothing to do

    call Delete_Observation_PCD(PCD_ADS%Observation_PCD)

    IF (associated(PCD_ADS%Measurement_PCD)) THEN
       DO m=1,size(PCD_ADS%Measurement_PCD)
          call Delete_Measurement_PCD(PCD_ADS%Measurement_PCD(m))
       END DO
       deallocate(PCD_ADS%Measurement_PCD)
       nullify(PCD_ADS%Measurement_PCD)
    END IF

  end subroutine Delete_L1B_PCD_ADS
    !  #]
  subroutine Print_L1B_PCD_ADS(PCD_ADS, prefix, PrintAll, &
                               error_flag)
    !  #[
    TYPE(L1B_PCD_ADS_type), pointer     :: PCD_ADS             ! input
    character(len=*),       intent(in)  :: prefix        ! input
    logical,                intent(in)  :: PrintAll      ! input
    integer,                intent(out) :: error_flag    ! output

    call AsciiWrite_L1B_PCD_ADS(PCD_ADS, &
                                fileunit_stdout, prefix, &
                                PrintAll, error_flag)

  end subroutine Print_L1B_PCD_ADS
    !  #]
  subroutine AsciiWrite_L1B_PCD_ADS(PCD_ADS, &
                                    fileunit, prefix, PrintAll, error_flag)
    !  #[
    TYPE(L1B_PCD_ADS_type), pointer     :: PCD_ADS             ! input
    integer,                intent(in)  :: fileunit      ! input
    character(len=*),       intent(in)  :: prefix        ! input
    logical,                intent(in)  :: PrintAll      ! input
    integer,                intent(out) :: error_flag    ! output

    ! local variables
    integer           :: m, s, step
    character(len=2)                   :: str_cntr
    character(len=maxlen_DateTime_KVT) :: DateTimeString
    character(len=maxlen_IntAs)        :: str_IntAs

    error_flag = no_error

    IF (.not. associated(PCD_ADS)) THEN
       call logmsg(log_error,"ERROR in AsciiWrite_L1B_PCD_ADS: "//&
            "L1B_PCD_ADS [seems not associated]")
       error_flag = error_programming
       return
    END IF

    ! write the date and time
    if (DateTimeMissing(PCD_ADS%start_of_obs_datetime)) then
       DateTimeString = "[missing]"
    else
       DateTimeString = Construct_KVT_DateTime(PCD_ADS%start_of_obs_datetime)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_of_obs_datetime = "//trim(DateTimeString)

    call SetIntAs_or_missing(PCD_ADS%nmeas, str_IntAs, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nmeas                 = "//trim(str_IntAs)

    call SetIntAs_or_missing(PCD_ADS%npulses, str_IntAs, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%npulses               = "//trim(str_IntAs)

    call AsciiWrite_Observation_PCD(PCD_ADS%Observation_PCD,&
              fileunit, &
              prefix=trim(prefix)//"%Observation_PCD", &
              PrintAll=PrintAll, &
              error_flag=error_flag)

    IF (associated(PCD_ADS%Measurement_PCD)) THEN
       ! get the size of the array
       s = size(PCD_ADS%Measurement_PCD)
       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF
       DO m=1,s,step
          write(str_cntr,"(i2.2)",err=998) 2
          call AsciiWrite_Measurement_PCD(PCD_ADS%Measurement_PCD(m), &
                    fileunit, &
                    prefix=trim(prefix)//"Measurement_PCD("//&
                    trim(str_cntr)//")", &
                    PrintAll=PrintAll, &
                    error_flag=error_flag)
       END DO
    ELSE
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "%Measurement_PCD(:) [seems not associated]"
    END IF

    return

998 call logmsg(log_error,"conversion error in AsciiWrite_L1B_PCD_ADS: "//&
         "could not convert the counter m to a string ..")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L1B_PCD_ADS: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L1B_PCD_ADS
    !  #]
  function GetByteSize_L1B_PCD_ADS(PCD_ADS) result(c_bytesize)
    !  #[
    TYPE(L1B_PCD_ADS_type), pointer :: PCD_ADS    ! input
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_DateTime  + &
                 2*c_bytelen_IntAs + &
                 8 + & ! the first 8 spare bytes
                 GetByteSize_Observation_PCD(PCD_ADS%Observation_PCD) + & ! 4268/4216
                 size(PCD_ADS%Measurement_PCD) * & ! 30 * 2756/2486
                     GetByteSize_Measurement_PCD(PCD_ADS%Measurement_PCD(1)) + &
                 8 ! the last 8 spare bytes
                 ! 5 items in total

    ! typical sizes
    ! memory size = 12 + 2*2 + 8 + 4268 + 30*2756 + 8 =  86980 bytes
    !                                     (82680)
    ! file   size = 12 + 2*2 + 8 + 4216 + 30*2486 + 8 =  78828 bytes
    !                                     (74580)

  end function GetByteSize_L1B_PCD_ADS
  !  #]
  subroutine Write_L1B_PCD_ADS(PCD_ADS, fileunit, error_flag)
    !  #[
    TYPE(L1B_PCD_ADS_type), pointer     :: PCD_ADS    ! input
    !integer,                intent(in)  :: fileunit   ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,                intent(out) :: error_flag ! result

    ! local variables
    integer           :: m, s
    integer           :: nr_of_zero_bytes

    IF (.not. associated(PCD_ADS)) THEN
       call logmsg(log_error,"ERROR in Write_L1B_PCD_ADS: "//&
                   "the pointer PCD_ADS seems not associated")
       error_flag = error_programming
       goto 999
    END IF

    call write_DateTime_to_bin_file(fileunit,&
         PCD_ADS%start_of_obs_datetime, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_IntAs_to_bin_file(fileunit, PCD_ADS%nmeas, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call write_IntAs_to_bin_file(fileunit, PCD_ADS%npulses, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! write the 8 byte spare_1
    nr_of_zero_bytes = 8
    call write_SpareBytes_to_bin_file(fileunit, nr_of_zero_bytes, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call Write_Observation_PCD(fileunit, PCD_ADS%Observation_PCD, error_flag)
    IF (error_flag .ne. no_error) goto 999

    IF (.not. associated(PCD_ADS%Measurement_PCD)) THEN
       call logmsg(log_error,"ERROR in Write_L1B_PCD_ADS(): "//&
            "the datastructure L1B%PCD_ADS%Measurement_PCD(:) seems to be "//&
            "not associated ....")
       error_flag = error_programming
       goto 999
    END IF

    s = size(PCD_ADS%Measurement_PCD)
    DO m=1,s ! N_Meas_Max = 67
       call Write_Measurement_PCD(fileunit, PCD_ADS%Measurement_PCD(m), &
                                  error_flag)
       IF (error_flag .ne. no_error) goto 999
    END DO

    ! skip the 8 byte spare_2
    nr_of_zero_bytes = 8
    call write_SpareBytes_to_bin_file(fileunit, nr_of_zero_bytes, error_flag)
    IF (error_flag .ne. no_error) goto 999

    return

999 call logmsg(log_error,"ABORTING subroutine Write_L1B_PCD_ADS")
    return

  end subroutine Write_L1B_PCD_ADS
    !  #]
  subroutine Read_L1B_PCD_ADS(PCD_DSD,fileunit,N_Meas_Max,&
                              N_range_gates, PCD_ADS, &
                              error_flag)
    !  #[

    TYPE(DSD_type),         pointer     :: PCD_DSD    ! input
    !integer,                intent(in)  :: fileunit   ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,                intent(in)  :: N_Meas_Max    ! input
    !                       (used for checking validity of the dataset !)
    integer,                intent(in)  :: N_range_gates ! input
    !                       (used for checking validity of the dataset !)
    TYPE(L1B_PCD_ADS_type), pointer     :: PCD_ADS    ! result
    integer,                intent(out) :: error_flag ! result

    ! local variables
    integer(IntAs)    :: value_IntAs
    integer           :: m, s
    integer           :: nr_of_zero_bytes
    character(len=30) :: str_size1, str_size2

    IF (.not. associated(PCD_DSD)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_PCD_ADS: "//&
                   "the pointer PCD_DSD seems not associated")
       error_flag = error_programming
       return
    END IF

    IF (.not. associated(PCD_ADS)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_PCD_ADS: "//&
                   "the pointer PCD_ADS seems not associated")
       error_flag = error_programming
       return
    END IF

    ! read the 12 byte datetime field
    call read_DateTime_from_bin_file(fileunit,&
         PCD_ADS%start_of_obs_datetime,error_flag)
    IF (error_flag .ne. no_error) return

    ! read 2 byte integer
    call read_IntAs_from_bin_file(fileunit,value_IntAs,error_flag)
    IF (error_flag .ne. no_error) return
    PCD_ADS%nmeas = value_IntAs

    ! read 2 byte integer
    call read_IntAs_from_bin_file(fileunit,value_IntAs,error_flag)
    IF (error_flag .ne. no_error) return
    PCD_ADS%npulses = value_IntAs

    ! read the 8 byte spare_1
    nr_of_zero_bytes = 8
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) return

    call Read_Observation_PCD(fileunit, PCD_ADS%Observation_PCD,&
                              N_range_gates+1, error_flag)
    IF (error_flag .ne. no_error) return

    IF (.not. associated(PCD_ADS%Measurement_PCD)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_PCD_ADS(): "//&
            "the datastructure L1B%PCD_ADS%Measurement_PCD(:) seems to be "//&
            "not associated ....")
       error_flag = error_programming
       return
    END IF

    ! check if the struct was initialised with the correct nr of measurements
    s = size(PCD_ADS%Measurement_PCD)
    IF (N_meas_Max .ne. s) THEN
       write(str_size1,*,err=998)  N_meas_Max
       write(str_size2,*,err=999)  s
       call logmsg(log_error,"ERROR in Read_L1B_PCD_ADS(): "//&
            "the datastructure L1B%PCD_ADS%Measurement_PCD(:) "//&
            "has room for "//trim(adjustl(str_size2))//&
            "measurements, but the nr of measurements in the current"//&
            "datafile seems to be "//trim(adjustl(str_size1)))
       error_flag = error_programming
       return
    END IF

    ! read the Measurement_PCD structure for upto 30 measurements
    DO m=1,N_Meas_Max ! max. 30
       call Read_Measurement_PCD(fileunit,PCD_ADS%Measurement_PCD(m),&
                                 N_range_gates+1, error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! skip the 8 byte spare_2
    nr_of_zero_bytes = 8
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) return

    return

998 call logmsg(log_error,"ERROR in Read_L1B_PCD_ADS(): "//&
         "could not convert the variable N_meas_Max to a string ..")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in Read_L1B_PCD_ADS(): "//&
         "could not convert the variable s to a string ..")
    error_flag = error_writing_file
    return

  end subroutine Read_L1B_PCD_ADS
    !  #]
  !---------------------------------------------------
end module L1B_PCD_ADS
