module AUX_MRC_DataStructure
  !  #[ Description
  ! a module to define the datastructure needed to store the
  ! optional auxiliary mie response calibration dataset.
  !
  ! created: 20-Jul-2016, by: J. de Kloe, KNMI
  !
  ! Modifications:
  ! 12-Aug-2016 J. de Kloe fix some array length checks
  ! 15-Aug-2016 J. de Kloe reimplement path handling in ee_cfi_wrapper_module
  !                        so the workaround_long_path is no longer needed
  ! 22-Aug-2016 M. Rennie  Fix a number of intent statements
  ! 16-Jun-2017 J. de Kloe add some missing REALACC prints
  !
  !  #]
  !  #[ modules used 
  USE FixedHeader, only: FH_type, Init_FH, AsciiWrite_FH, &
       Convert_FH_XML_to_Num_DateTime ! only used as workaround!
  USE MainProductHeader, only: MPH_type, Init_MPH, Print_MPH, AsciiWrite_MPH
  USE AUX_MRC_SPH, only: AUX_MRC_SPH_type, Delete_AUX_MRC_SPH, & 
       AsciiWrite_AUX_MRC_SPH, Get_AUX_MRC_SPH_from_xml_tree
  USE EE_CFI_Datatypes, only: &
       IntAuc, maxlen_IntAuc, missing_indicator_IntAuc, &
       IntAl,  maxlen_IntAl,  missing_indicator_IntAl,  &
       IntAul, maxlen_IntAul, missing_indicator_IntAul, &
       FAdoxy, maxlen_FAdoxy, missing_indicator_FAdoxy, &
       maxlen_IntAucFlags, SetIntAucFlags, &
       SetIntAuc_or_missing, GetIntAuc_from_xml_tree, &
       SetIntAl_or_missing, GetIntAl_from_xml_tree, &
       SetIntAul_or_missing, GetIntAul_from_xml_tree, &
       SetFAdoFull_or_Missing, GetFAdoxy_from_xml_tree, GetFAdoxy, &
       DateTimeType,  maxlen_DateTime_KVT, maxlen_DateTime_XML, &
       Construct_KVT_DateTime, InitDateTime, Convert_XML_to_Num_DateTime, &
       GetBoolean_from_xml_tree
  
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type!, &
!                            GetFilePointer
  USE XML_module, only: xml_node_type, max_str_len, check_length_xml_item, &
       xml_node_get_string, xml_tree_read_string_attribute
  !max_str_len, check_length_xml_item, xml_node_get_string, &
  !check_length_xml_item, xml_tree_read_string_attribute
  
  ! support modules
  USE Logging, only: logmsg, log_debug, log_info, log_progress, log_warn, &
       log_error, CheckIfFatalErrorOccurred, GetFatalError
  USE LunManager, only: fileunit_stdout
  USE numerics, only: i8_, r8_
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
                          error_writing_file, error_reading_file
  USE AeolusConstants, only : N_range_gates
  USE StringTools, only: Split_on_first_space
  !  #]
  !  #[ Parameter and data type definitions

  implicit none

  ! these dimensions are hardcoded in the IODD
  integer, parameter :: num_freq = 40
  integer, parameter :: num_meas_per_freq = 60
  integer, parameter :: num_rangebins = N_range_gates ! = 24
  integer, parameter :: num_rangebin_edges = N_range_gates+1 ! = 25
  
  ! see L1B IODD, 521666_IODD_4_6.pdf, sec 7.7.3.1, table 7-68
  TYPE FreqStepGeolocType
     type(DateTimeType) :: Start_of_Observ_Time_Last_BRC
     integer(IntAl) :: Latitude_of_DEM_Intersection ! [10-6DegN]
     integer(IntAl) :: Longitude_of_DEM_Intersection ! [10-6DegE]
     real(FAdoxy), dimension(num_rangebin_edges) :: Altitude ! [m]
     real(FAdoxy), dimension(num_rangebin_edges) :: Satellite_Range ! [m]
  END type FreqStepGeolocType

  ! see L1B IODD, 521666_IODD_4_6.pdf, sec 7.7.3.1, table 7-67
  TYPE FreqStepDataStatsType
     integer(IntAl) :: Num_Valid_Measurements
     integer(IntAl) :: Num_Measurements_Usable
     integer(IntAl) :: Num_Reference_Pulses_Usable
     integer(IntAl) :: Num_Measurement_Invalid
     integer(IntAl) :: Num_Pulse_ValStatusFlag_False
     integer(IntAl) :: Num_Sat_Not_on_Target_Meas
     integer(IntAl) :: Num_Corrupt_Measurement_Bins
     integer(IntAl) :: Num_Corrupt_Reference_Pulses
     integer(IntAl) :: Num_Mie_Core_Algo_Fails_Meas
     integer(IntAl) :: Num_Ground_Echo_Not_Detect_Meas
  END type FreqStepDataStatsType

  ! see L1B IODD, 521666_IODD_4_6.pdf, sec 7.7.3.1, table 7-66
  TYPE MieRespCalRangesType
     real(FAdoxy) :: Min_Mie_Meas_Mean_Sensitivity ! [ACCD pixel index/GHz]
     real(FAdoxy) :: Max_Mie_Meas_Mean_Sensitivity ! [ACCD pixel index/GHz]
     real(FAdoxy) :: Min_Mie_RefPulse_Mean_Sensitiv ! [ACCD pixel index/GHz]
     real(FAdoxy) :: Max_Mie_RefPulse_Mean_Sensitiv ! [ACCD pixel index/GHz]
     real(FAdoxy) :: Min_Mie_Meas_Zero_Freq_Response ! [ACCD pixel index]
     real(FAdoxy) :: Max_Mie_Meas_Zero_Freq_Response ! [ACCD pixel index]
     real(FAdoxy) :: Min_Mie_RefPulse_Zero_Freq_Resp ! [ACCD pixel index]
     real(FAdoxy) :: Max_Mie_RefPulse_Zero_Freq_Resp ! [ACCD pixel index]
     real(FAdoxy) :: Max_Mie_Meas_Error_Resp_Std_Dev
     real(FAdoxy) :: Max_Mie_RefPulse_ErrorRespStDev
     real(FAdoxy) :: Mie_Fit_Upper_Frequency_Range ! [GHz]
     real(FAdoxy) :: Mie_Fit_Lower_Frequency_Range ! [GHz]
  END type MieRespCalRangesType
  
  ! see L1B IODD, 521666_IODD_4_6.pdf, sec 7.7.3.1, table 7-65
  TYPE MieRespCalThreshType
     integer(IntAul) :: Min_Valid_Freq_Per_Cal
     integer(IntAul) :: Min_Valid_Measurements_Per_Freq
     TYPE(MieRespCalRangesType) :: Mie_Response_Calibration_Ranges
  END type MieRespCalThreshType
  
  ! see L1B IODD, 521666_IODD_4_6.pdf, sec 7.7.3.1, table 7-64
  ! same fields as 7-63 but different names, so cannot merge them
  TYPE RefPulseRespCalType
     real(FAdoxy) :: Ref_Pulse_Mean_Sensitivity ! [ACCD pixel index/GHz]
     real(FAdoxy) :: Ref_Pulse_Zero_Frequency ! [ACCD pixel index]
     real(FAdoxy) :: Ref_Pulse_Error_Mie_Resp_StdDev
     real(FAdoxy) :: Ref_Pulse_Offset_Frequency ! [GHz]
  END type RefPulseRespCalType
  
  ! see L1B IODD, 521666_IODD_4_6.pdf, sec 7.7.3.1, table 7-63
  TYPE MeasRespCalType
     real(FAdoxy) :: Measurement_Mean_Sensitivity ! [ACCD pixel index/GHz]
     real(FAdoxy) :: Measurement_Zero_Frequency ! [ACCD pixel index]
     real(FAdoxy) :: Measur_Error_Mie_Resp_Std_Dev
     real(FAdoxy) :: Measurement_Offset_Frequency ! [GHz]
  END type MeasRespCalType
  
  ! see L1B IODD, 521666_IODD_4_6.pdf, sec 7.7.3.1, table 7-61+62
  TYPE FreqStepResultType
     real(FAdoxy) :: Frequency_Offset ! [GHz]
     logical :: Frequency_Valid
     logical :: Measurement_Response_Valid
     logical :: Reference_Pulse_Response_Valid
     real(FAdoxy) :: Measurement_Response ! [ACCD pixel index]
     real(FAdoxy) :: Measurement_Error_Mie_Response ! [ACCD pixel index]
     real(FAdoxy) :: Reference_Pulse_Response ! [ACCD pixel index]
     real(FAdoxy) :: Reference_Pulse_Error_Mie_Resp ! [ACCD pixel index]
     real(FAdoxy), dimension(num_rangebins) :: Normalized_Useful_Signal
     real(FAdoxy), dimension(num_rangebins) :: Mie_Scattering_Ratio
     TYPE(FreqStepDataStatsType) :: Frequency_Step_Data_Statistics
  END type FreqStepResultType

  ! see L1B IODD, 521666_IODD_4_6.pdf, sec 7.7.3.1, table 7-59+60
  TYPE MCresultType
     real(FAdoxy) :: Peak_Position ! [ACCD pixel index]
     real(FAdoxy) :: FWHM ! [ACCD pixel]
     real(FAdoxy) :: Amplitude ! [ACCD counts]
     real(FAdoxy) :: Offset ! [ACCD counts]
     integer(IntAuc) :: Error_Flag ! 8-bit flag field
     real(FAdoxy) :: Residual_Error
     integer(IntAuc) :: Num_Iterations
  END type MCresultType

  ! see L1B IODD, 521666_IODD_4_6.pdf, sec 7.7.3.1, table 7-57+58
  TYPE CalMCresultType
     TYPE(MCresultType) :: Frequency_Step_MC_Results
     TYPE(MCresultType), &
          dimension(num_meas_per_freq) :: Measurement_MC_Results
  END type CalMCresultType
  
  ! see L1B IODD, 521666_IODD_4_6.pdf, sec 7.7.3.1, table 7-55+56
  TYPE CalValidType ! identical for Meas and RefPulse
     logical :: Mean_Sensitivity_Valid
     logical :: Error_Response_Std_Dev_Valid
     logical :: Zero_Freq_Response_Valid
     logical :: Data_Monotonic
  END type CalValidType
  
  ! see L1B IODD, 521666_IODD_4_6.pdf, sec 7.7.3.1, table 7-54
  TYPE CalValidityIndType
     logical :: Satisfied_Min_Valid_Freq_PerCal
     logical :: Freq_Offset_Data_Monotonic
     integer(IntAul) :: Num_Valid_Frequency_Steps
     TYPE(CalValidType) :: Meas_Calibration_Validity
     TYPE(CalValidType) :: RefPulse_Calibration_Validity
     TYPE(CalMCresultType), &
          dimension(num_freq) :: Calibration_MC_Result
  END type CalValidityIndType

  ! see L1B IODD, 521666_IODD_4_6.pdf, sec 7.7.3.1, table 7-53
  TYPE AUX_MRC_DS_type
     TYPE(DateTimeType) :: First_Start_of_Observation_Time ! UTC
     TYPE(DateTimeType) :: Last_Start_of_Observation_Time ! UTC
     logical            :: Calibration_Valid
     TYPE(FreqStepResultType), dimension(num_freq) :: Frequency_Step_Result
     TYPE(MeasRespCalType) :: Meas_Response_Calibration
     TYPE(RefPulseRespCalType) :: Ref_Pulse_Response_Calibration
     TYPE(CalValidityIndType)  :: Calibration_Validity_Indicators
     TYPE(MieRespCalThreshType) :: Mie_Resp_Calibration_Thresholds
     real(FAdoxy) :: Diff_Offset_Freq_Ref_Meas ! [GHz]
     TYPE(FreqStepGeolocType), dimension(num_freq) :: Frequency_Step_Geolocation
  END TYPE AUX_MRC_DS_type

  ! see L1B IODD, 521666_IODD_4_6.pdf, sec 7.7
  TYPE AUX_MRC_DataType
     ! default headers needed for all EE_CFI type files
     TYPE(FH_type),          pointer :: FH
     TYPE(MPH_type),         pointer :: MPH
     TYPE(AUX_MRC_SPH_type), pointer :: SPH
     !
     ! the attached datasets
     TYPE(AUX_MRC_DS_type), pointer :: AUX_MRC_DS
  END TYPE AUX_MRC_DataType

  ! workaround to allow capital FALSE/TRUE in boolean XML variables
  logical, parameter :: workaround_allow_capitals = .true.

  !  #]
  !  #[ Module interface
  !     everything is public in this module,
  !  #]   
contains
  !---------------------------------------------
  subroutine split_text_in_n_fadoxy(text, value_list, error_flag)
    !  #[
    character(len=*),           intent(in)  :: text
    real(FAdoxy), dimension(:), intent(out) :: value_list
    integer,                    intent(out) :: error_flag
    
    ! local variables
    integer :: i, n
    character(len=len(text)) :: part1, part2, remaining_text
    
    n = size(value_list)
    
    ! split in separate items
    i=0
    remaining_text = text
    splitloop: do while (i .le. n)
       call Split_on_first_space(remaining_text, part1, part2)
       
       if (trim(part1) == '') exit splitloop
       
       i = i + 1
       
       ! convert part1 to fadoxy
       call GetFAdoxy(part1, value_list(i), error_flag)
       if (error_flag .ne. no_error) return
       
       ! continue with remainder
       remaining_text = part2
    end do splitloop
    
    if (i .lt. n) then
       call logmsg(log_error, "ERROR in split_text_in_n_fadoxy: "//&
            "extracted number of items is too small!")
       error_flag = error_reading_file
       return
    end if
    
    if (i .gt. n) then
       call logmsg(log_error, "ERROR in split_text_in_n_fadoxy: "//&
            "extracted number of items is too large!")
       error_flag = error_reading_file
       return
    end if
    
  end subroutine split_text_in_n_fadoxy
    !  #]
  subroutine merge_n_fadoxy_to_text(value_list, text, error_flag)
    !  #[
    real(FAdoxy), dimension(:), intent(in) :: value_list
    character(len=(maxlen_FAdoxy+1)*size(value_list)), &
                                intent(out) :: text
    integer,                    intent(out) :: error_flag
    
    ! local variables
    integer :: i, n
    character(len=maxlen_FAdoxy)        :: str_FAdoxy

    error_flag = no_error
    
    n = size(value_list)
    text(:) = ' '
    do i=1,n
       call SetFAdoFull_or_Missing(value_list(i), &
                                   str_FAdoxy, error_flag)
       if (error_flag .ne. no_error) return
       
       text = trim(text)//' '//trim(str_FAdoxy)
    end do
    
  end subroutine merge_n_fadoxy_to_text
    !  #]
  !---------------------------------------------
  subroutine Init_FreqStepGeoloc(FreqStepGeoloc)
    !  #[
    TYPE(FreqStepGeolocType), intent(out) :: FreqStepGeoloc

    call InitDateTime(FreqStepGeoloc%Start_of_Observ_Time_Last_BRC)
    FreqStepGeoloc%Latitude_of_DEM_Intersection = missing_indicator_IntAl
    FreqStepGeoloc%Longitude_of_DEM_Intersection = missing_indicator_IntAl
    FreqStepGeoloc%Altitude(:) = missing_indicator_FAdoxy
    FreqStepGeoloc%Satellite_Range(:) = missing_indicator_FAdoxy

  end subroutine Init_FreqStepGeoloc
    !  #]
  subroutine Print_FreqStepGeoloc(FreqStepGeoloc, prefix, error_flag)
    !  #[
    TYPE(FreqStepGeolocType), intent(in)  :: FreqStepGeoloc ! input
    character(len=*),         intent(in)  :: prefix         ! input
    integer,                  intent(out) :: error_flag     ! output

    call AsciiWrite_FreqStepGeoloc(FreqStepGeoloc, fileunit_stdout, prefix,&
                                   error_flag)

  end subroutine Print_FreqStepGeoloc
    !  #]
  subroutine AsciiWrite_FreqStepGeoloc(FreqStepGeoloc, fileunit, prefix,&
                                       error_flag)
    !  #[
    TYPE(FreqStepGeolocType), intent(in)  :: FreqStepGeoloc ! input
    integer,                  intent(in)  :: fileunit       ! input
    character(len=*),         intent(in)  :: prefix         ! input
    integer,                  intent(out) :: error_flag     ! output

    ! local variables
    character(len=maxlen_DateTime_KVT)  :: str_DateTime
    character(len=maxlen_IntAl)         :: str_IntAl
    character(len=(maxlen_FAdoxy+1)*25) :: str_25x_FAdoxy
    character(len=50)                   :: s_txt
    
    error_flag = no_error

    str_DateTime = Construct_KVT_DateTime(FreqStepGeoloc%&
                                          Start_of_Observ_Time_Last_BRC)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Start_of_Observ_Time_Last_BRC = "//trim(str_DateTime)

    call SetIntAl_or_missing(FreqStepGeoloc%Latitude_of_DEM_Intersection,&
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Latitude_of_DEM_Intersection  = "//&
         trim(str_IntAl)//" [10-6DegN]"

    call SetIntAl_or_missing(FreqStepGeoloc%Longitude_of_DEM_Intersection,&
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Longitude_of_DEM_Intersection = "//trim(str_IntAl)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call merge_n_fadoxy_to_text(FreqStepGeoloc%Altitude, &
                                str_25x_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    
    write(s_txt,*,err=998) num_rangebin_edges
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Altitude(1:"//trim(adjustl(s_txt))//") = "//&
         trim(str_25x_FAdoxy)//" [m]"

    write(fileunit,"(a)",err=999) "ENDREALACC"
    
    return

998 call logmsg(log_error, "ERROR in AsciiWrite_FreqStepGeoloc: "//&
                "could not convert the integer num_rangebin_edges "//&
                "to a string ..")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_FreqStepGeoloc: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_FreqStepGeoloc
    !  #]
  subroutine Get_FreqStepGeoloc_from_xmltree(xml_tree, xml_path, &
                                             FreqStepGeoloc, error_flag)
    !  #[
    TYPE(xml_node_type),      pointer     :: xml_tree
    character(len=*),         intent(in)  :: xml_path
    TYPE(FreqStepGeolocType), intent(out) :: FreqStepGeoloc
    integer,                  intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)   :: path
    character(len=max_str_len)   :: text
    ! 25 fadoxy values could in theory have a length of 35*25 = 875
    character(len=max_str_len*2) :: text25fadoxy ! len=1024
    
    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_FreqStepGeoloc_from_xmltree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! extracting XML elements
    !------------------------------

    path = trim(xml_path)//"/Start_of_Observation_Time_Last_BRC"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return

    text = check_length_xml_item(text,path,maxlen_DateTime_XML,&
                                 "Get_FreqStepGeoloc_from_xmltree")
    FreqStepGeoloc%Start_of_Observ_Time_Last_BRC = &
!         Convert_XML_to_Num_DateTime(text, path)
         Convert_FH_XML_to_Num_DateTime(text, path) ! workaround !
    if (CheckIfFatalErrorOccurred()) then
       error_flag = GetFatalError()
       return
    end if

    path = trim(xml_path)//"/Latitude_of_DEM_Intersection"
    call GetIntAl_from_xml_tree(xml_tree, path, &
         FreqStepGeoloc%Latitude_of_DEM_Intersection, error_flag, &
         unit='10-6DegN')
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Longitude_of_DEM_Intersection"
    call GetIntAl_from_xml_tree(xml_tree, path, &
         FreqStepGeoloc%Longitude_of_DEM_Intersection, error_flag, &
         unit='10-6DegE')
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Altitude"
    call xml_node_get_string(xml_tree, path, text25fadoxy, error_flag)
    IF (error_flag .ne. no_error) return

    call split_text_in_n_fadoxy(text25fadoxy, FreqStepGeoloc%Altitude, &
                                error_flag)
    if (error_flag .ne. no_error) then
       call logmsg(log_error, "ERROR occurred for tag: "//trim(path))
       return
    end IF

    path = trim(xml_path)//"/Satellite_Range"
    call xml_node_get_string(xml_tree, path, text25fadoxy, error_flag)
    IF (error_flag .ne. no_error) return

    call split_text_in_n_fadoxy(text25fadoxy, FreqStepGeoloc%Satellite_Range, &
                                error_flag)
    if (error_flag .ne. no_error) then
       call logmsg(log_error, "ERROR occurred for tag: "//trim(path))
       return
    end IF
    
  end subroutine Get_FreqStepGeoloc_from_xmltree
    !  #]
  !---------------------------------------------
  subroutine Init_FreqStepDataStats(FreqStepDataStats)
    !  #[
    type(FreqStepDataStatsType), intent(out) :: FreqStepDataStats

    FreqStepDataStats%Num_Valid_Measurements = missing_indicator_IntAl
    FreqStepDataStats%Num_Measurements_Usable = missing_indicator_IntAl
    FreqStepDataStats%Num_Reference_Pulses_Usable = missing_indicator_IntAl
    FreqStepDataStats%Num_Measurement_Invalid = missing_indicator_IntAl
    FreqStepDataStats%Num_Pulse_ValStatusFlag_False = missing_indicator_IntAl
    FreqStepDataStats%Num_Sat_Not_on_Target_Meas = missing_indicator_IntAl
    FreqStepDataStats%Num_Corrupt_Measurement_Bins = missing_indicator_IntAl
    FreqStepDataStats%Num_Corrupt_Reference_Pulses = missing_indicator_IntAl
    FreqStepDataStats%Num_Mie_Core_Algo_Fails_Meas = missing_indicator_IntAl
    FreqStepDataStats%Num_Ground_Echo_Not_Detect_Meas = missing_indicator_IntAl
    
  end subroutine Init_FreqStepDataStats
    !  #]
  subroutine Print_FreqStepDataStats(FreqStepDataStats, prefix, error_flag)
    !  #[
    TYPE(FreqStepDataStatsType), intent(in)  :: FreqStepDataStats ! input
    character(len=*),            intent(in)  :: prefix            ! input
    integer,                     intent(out) :: error_flag        ! output

    call AsciiWrite_FreqStepDataStats(FreqStepDataStats, fileunit_stdout, &
                                      prefix, error_flag)

  end subroutine Print_FreqStepDataStats
    !  #]
  subroutine AsciiWrite_FreqStepDataStats(FreqStepDataStats, fileunit, &
                                          prefix, error_flag)
    !  #[
    TYPE(FreqStepDataStatsType), intent(in)  :: FreqStepDataStats ! input
    integer,                     intent(in)  :: fileunit          ! input
    character(len=*),            intent(in)  :: prefix            ! input
    integer,                     intent(out) :: error_flag        ! output

    ! local variables
    character(len=maxlen_IntAl) :: str_IntAl

    error_flag = no_error

    call SetIntAl_or_missing(FreqStepDataStats%Num_Valid_Measurements, &
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Valid_Measurements = "//trim(str_IntAl)

    call SetIntAl_or_missing(FreqStepDataStats%Num_Measurements_Usable, &
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Measurements_Usable = "//trim(str_IntAl)

    call SetIntAl_or_missing(FreqStepDataStats%Num_Reference_Pulses_Usable, &
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Reference_Pulses_Usable = "//trim(str_IntAl)

    call SetIntAl_or_missing(FreqStepDataStats%Num_Measurement_Invalid, &
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Measurement_Invalid = "//trim(str_IntAl)

    call SetIntAl_or_missing(FreqStepDataStats%Num_Pulse_ValStatusFlag_False, &
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Pulse_ValStatusFlag_False = "//trim(str_IntAl)

    call SetIntAl_or_missing(FreqStepDataStats%Num_Sat_Not_on_Target_Meas, &
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Sat_Not_on_Target_Meas = "//trim(str_IntAl)

    call SetIntAl_or_missing(FreqStepDataStats%Num_Corrupt_Measurement_Bins, &
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Corrupt_Measurement_Bins = "//trim(str_IntAl)

    call SetIntAl_or_missing(FreqStepDataStats%Num_Corrupt_Reference_Pulses, &
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Corrupt_Reference_Pulses = "//trim(str_IntAl)

    call SetIntAl_or_missing(FreqStepDataStats%Num_Mie_Core_Algo_Fails_Meas, &
                             str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Mie_Core_Algo_Fails_Meas = "//trim(str_IntAl)

    call SetIntAl_or_missing( &
         FreqStepDataStats%Num_Ground_Echo_Not_Detect_Meas, &
         str_IntAl, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Ground_Echo_Not_Detect_Meas = "//trim(str_IntAl)

    return
    
999 call logmsg(log_error,"ERROR in AsciiWrite_FreqStepDataStats: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_FreqStepDataStats
    !  #]
  subroutine GetFreqStepDataStats_fr_xmltree(xml_tree, xml_path, &
                                             FreqStepDataStats, error_flag)
    !  #[
    TYPE(xml_node_type),         pointer     :: xml_tree
    character(len=*),            intent(in)  :: xml_path
    TYPE(FreqStepDataStatsType), intent(out) :: FreqStepDataStats
    integer,                     intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)   :: path
    !character(len=max_str_len)   :: text
    !character(len=10)           :: expected_unit
    
    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in GetFreqStepDataStats_fr_xmltree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    path = trim(xml_path)//"/Num_Valid_Measurements"
    call GetIntAl_from_xml_tree(xml_tree, path, &
         FreqStepDataStats%Num_Valid_Measurements, error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Num_Measurements_Usable"
    call GetIntAl_from_xml_tree(xml_tree, path, &
         FreqStepDataStats%Num_Measurements_Usable, error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Num_Reference_Pulses_Usable"
    call GetIntAl_from_xml_tree(xml_tree, path, &
         FreqStepDataStats%Num_Reference_Pulses_Usable, error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Num_Measurement_Invalid"
    call GetIntAl_from_xml_tree(xml_tree, path, &
         FreqStepDataStats%Num_Measurement_Invalid, error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Num_Pulse_Validity_Status_Flag_False"
    call GetIntAl_from_xml_tree(xml_tree, path, &
         FreqStepDataStats%Num_Pulse_ValStatusFlag_False, error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Num_Sat_Not_on_Target_Measurements"
    call GetIntAl_from_xml_tree(xml_tree, path, &
         FreqStepDataStats%Num_Sat_Not_on_Target_Meas, error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Num_Corrupt_Measurement_Bins"
    call GetIntAl_from_xml_tree(xml_tree, path, &
         FreqStepDataStats%Num_Corrupt_Measurement_Bins, error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Num_Corrupt_Reference_Pulses"
    call GetIntAl_from_xml_tree(xml_tree, path, &
         FreqStepDataStats%Num_Corrupt_Reference_Pulses, error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Num_Mie_Core_Algo_Fails_Measurements"
    call GetIntAl_from_xml_tree(xml_tree, path, &
         FreqStepDataStats%Num_Mie_Core_Algo_Fails_Meas, error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Num_Ground_Echo_Not_Detected_Measurements"
    call GetIntAl_from_xml_tree(xml_tree, path, &
         FreqStepDataStats%Num_Ground_Echo_Not_Detect_Meas, error_flag)
    IF (error_flag .ne. no_error) return
    
  end subroutine GetFreqStepDataStats_fr_xmltree
    !  #]
  !---------------------------------------------
  subroutine Init_MieRespCalRanges(MieRespCalRanges)
    !  #[
    type(MieRespCalRangesType), intent(out) :: MieRespCalRanges

    MieRespCalRanges%Min_Mie_Meas_Mean_Sensitivity = missing_indicator_FAdoxy
    MieRespCalRanges%Max_Mie_Meas_Mean_Sensitivity = missing_indicator_FAdoxy
    MieRespCalRanges%Min_Mie_RefPulse_Mean_Sensitiv = missing_indicator_FAdoxy
    MieRespCalRanges%Max_Mie_RefPulse_Mean_Sensitiv = missing_indicator_FAdoxy
    MieRespCalRanges%Min_Mie_Meas_Zero_Freq_Response = missing_indicator_FAdoxy
    MieRespCalRanges%Max_Mie_Meas_Zero_Freq_Response = missing_indicator_FAdoxy
    MieRespCalRanges%Min_Mie_RefPulse_Zero_Freq_Resp = missing_indicator_FAdoxy
    MieRespCalRanges%Max_Mie_RefPulse_Zero_Freq_Resp = missing_indicator_FAdoxy
    MieRespCalRanges%Max_Mie_Meas_Error_Resp_Std_Dev = missing_indicator_FAdoxy
    MieRespCalRanges%Max_Mie_RefPulse_ErrorRespStDev = missing_indicator_FAdoxy
    MieRespCalRanges%Mie_Fit_Upper_Frequency_Range = missing_indicator_FAdoxy
    MieRespCalRanges%Mie_Fit_Lower_Frequency_Range = missing_indicator_FAdoxy
    
  end subroutine Init_MieRespCalRanges
    !  #]
  subroutine Print_MieRespCalRanges(MieRespCalRanges, prefix, error_flag)
    !  #[
    TYPE(MieRespCalRangesType), intent(in)  :: MieRespCalRanges ! input
    character(len=*),           intent(in)  :: prefix            ! input
    integer,                    intent(out) :: error_flag        ! output

    call AsciiWrite_MieRespCalRanges(MieRespCalRanges, fileunit_stdout, &
                                     prefix, error_flag)

  end subroutine Print_MieRespCalRanges
    !  #]
  subroutine AsciiWrite_MieRespCalRanges(MieRespCalRanges, fileunit, &
                                         prefix, error_flag)
    !  #[
    TYPE(MieRespCalRangesType), intent(in)  :: MieRespCalRanges ! input
    integer,                    intent(in)  :: fileunit         ! input
    character(len=*),           intent(in)  :: prefix           ! input
    integer,                    intent(out) :: error_flag       ! output

    ! local variables
    character(len=maxlen_FAdoxy) :: str_FAdoxy

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing( &
         MieRespCalRanges%Min_Mie_Meas_Mean_Sensitivity, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Min_Mie_Measurement_Mean_Sensitivity = "//&
         trim(str_FAdoxy)//" [ACCD pixel index/GHz]"

    call SetFAdoFull_or_Missing( &
         MieRespCalRanges%Max_Mie_Meas_Mean_Sensitivity, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Max_Mie_Measurement_Mean_Sensitivity = "//&
         trim(str_FAdoxy)//" [ACCD pixel index/GHz]"

    call SetFAdoFull_or_Missing( &
         MieRespCalRanges%Min_Mie_RefPulse_Mean_Sensitiv, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Min_Mie_Reference_Pulse_Mean_Sensitivity = "//&
         trim(str_FAdoxy)//" [ACCD pixel index/GHz]"

    call SetFAdoFull_or_Missing( &
         MieRespCalRanges%Max_Mie_RefPulse_Mean_Sensitiv, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Max_Mie_Reference_Pulse_Mean_Sensitivity = "//&
         trim(str_FAdoxy)//" [ACCD pixel index/GHz]"

    call SetFAdoFull_or_Missing( &
         MieRespCalRanges%Min_Mie_Meas_Zero_Freq_Response, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Min_Mie_Measurement_Zero_Freq_Response = "//&
         trim(str_FAdoxy)//" [ACCD pixel index]"

    call SetFAdoFull_or_Missing( &
         MieRespCalRanges%Max_Mie_Meas_Zero_Freq_Response, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Max_Mie_Measurement_Zero_Freq_Response = "//&
         trim(str_FAdoxy)//" [ACCD pixel index]"

    call SetFAdoFull_or_Missing( &
         MieRespCalRanges%Min_Mie_RefPulse_Zero_Freq_Resp, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Min_Mie_Reference_Pulse_Zero_Freq_Response = "//&
         trim(str_FAdoxy)//" [ACCD pixel index]"

    call SetFAdoFull_or_Missing( &
         MieRespCalRanges%Max_Mie_RefPulse_Zero_Freq_Resp, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Max_Mie_Reference_Pulse_Zero_Freq_Response = "//&
         trim(str_FAdoxy)//" [ACCD pixel index]"

    call SetFAdoFull_or_Missing( &
         MieRespCalRanges%Max_Mie_Meas_Error_Resp_Std_Dev, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Max_Mie_Measurement_Error_Response_Std_Dev = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing( &
         MieRespCalRanges%Max_Mie_RefPulse_ErrorRespStDev, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Max_Mie_Reference_Pulse_Error_Response_Std_Dev = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing( &
         MieRespCalRanges%Mie_Fit_Upper_Frequency_Range, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Fit_Upper_Frequency_Range = "//&
         trim(str_FAdoxy)//" [GHz]"

    call SetFAdoFull_or_Missing( &
         MieRespCalRanges%Mie_Fit_Lower_Frequency_Range, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Fit_Lower_Frequency_Range = "//&
         trim(str_FAdoxy)//" [GHz]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_MieRespCalRanges: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_MieRespCalRanges
    !  #]
  subroutine Get_MieRespCalRanges_fr_xmltree(xml_tree, xml_path, &
                                             MieRespCalRanges, error_flag)
    !  #[
    TYPE(xml_node_type),        pointer     :: xml_tree
    character(len=*),           intent(in)  :: xml_path
    TYPE(MieRespCalRangesType), intent(out) :: MieRespCalRanges ! result
    integer,                    intent(out) :: error_flag
 
     ! local variables
    character(len=max_str_len)   :: path
    
    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_MieRespCalRanges_fr_xmltree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF
    
    path = trim(xml_path)//"/Min_Mie_Measurement_Mean_Sensitivity"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         MieRespCalRanges%Min_Mie_Meas_Mean_Sensitivity, error_flag, &
         unit="ACCD pixel index/GHz")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Max_Mie_Measurement_Mean_Sensitivity"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
        MieRespCalRanges%Max_Mie_Meas_Mean_Sensitivity, error_flag, &
         unit="ACCD pixel index/GHz")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Min_Mie_Reference_Pulse_Mean_Sensitivity"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
        MieRespCalRanges%Min_Mie_RefPulse_Mean_Sensitiv, error_flag, &
         unit="ACCD pixel index/GHz")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Max_Mie_Reference_Pulse_Mean_Sensitivity"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
        MieRespCalRanges%Max_Mie_RefPulse_Mean_Sensitiv, error_flag, &
         unit="ACCD pixel index/GHz")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Min_Mie_Measurement_Zero_Freq_Response"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
        MieRespCalRanges%Max_Mie_Meas_Zero_Freq_Response, error_flag, &
         unit="ACCD pixel index")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Max_Mie_Measurement_Zero_Freq_Response"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
        MieRespCalRanges%Max_Mie_RefPulse_Zero_Freq_Resp, error_flag, &
         unit="ACCD pixel index")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Min_Mie_Reference_Pulse_Zero_Freq_Response"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
        MieRespCalRanges%Min_Mie_RefPulse_Zero_Freq_Resp, error_flag, &
         unit="ACCD pixel index")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Max_Mie_Reference_Pulse_Zero_Freq_Response"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
        MieRespCalRanges%Max_Mie_RefPulse_Zero_Freq_Resp, error_flag, &
         unit="ACCD pixel index")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Max_Mie_Measurement_Error_Response_Std_Dev"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
        MieRespCalRanges%Max_Mie_Meas_Error_Resp_Std_Dev, error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Max_Mie_Reference_Pulse_Error_Response_Std_Dev"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
        MieRespCalRanges%Max_Mie_RefPulse_ErrorRespStDev, error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Mie_Fit_Upper_Frequency_Range"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
        MieRespCalRanges%Mie_Fit_Upper_Frequency_Range, error_flag, &
         unit="GHz")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Mie_Fit_Lower_Frequency_Range"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
        MieRespCalRanges%Mie_Fit_Lower_Frequency_Range, error_flag, &
         unit="GHz")
    IF (error_flag .ne. no_error) return
    
  end subroutine Get_MieRespCalRanges_fr_xmltree
    !  #]
  !---------------------------------------------
  subroutine Init_MieRespCalThresh(MieRespCalThresh)
    !  #[
    type(MieRespCalThreshType), intent(out) :: MieRespCalThresh

    MieRespCalThresh%Min_Valid_Freq_Per_Cal = missing_indicator_IntAul
    MieRespCalThresh%Min_Valid_Measurements_Per_Freq = missing_indicator_IntAul

    call Init_MieRespCalRanges(MieRespCalThresh%Mie_Response_Calibration_Ranges)
    
  end subroutine Init_MieRespCalThresh
    !  #]
  subroutine Print_MieRespCalThresh(MieRespCalThresh, prefix, error_flag)
    !  #[
    TYPE(MieRespCalThreshType), intent(in)  :: MieRespCalThresh  ! input
    character(len=*),           intent(in)  :: prefix            ! input
    integer,                    intent(out) :: error_flag        ! output

    call AsciiWrite_MieRespCalThresh(MieRespCalThresh, fileunit_stdout, &
                                     prefix, error_flag)

  end subroutine Print_MieRespCalThresh
    !  #]
  subroutine AsciiWrite_MieRespCalThresh(MieRespCalThresh, fileunit, &
                                         prefix, error_flag)
    !  #[
    TYPE(MieRespCalThreshType), intent(in)  :: MieRespCalThresh ! input
    integer,                    intent(in)  :: fileunit         ! input
    character(len=*),           intent(in)  :: prefix           ! input
    integer,                    intent(out) :: error_flag       ! output

    ! local variables
    character(len=maxlen_IntAul) :: str_IntAul

    error_flag = no_error

    call SetIntAul_or_missing(MieRespCalThresh%Min_Valid_Freq_Per_Cal, &
                              str_IntAul, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Min_Valid_Freq_Per_Cal = "//trim(str_IntAul)

    call SetIntAul_or_missing( &
         MieRespCalThresh%Min_Valid_Measurements_Per_Freq, &
         str_IntAul, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Min_Valid_Measurements_Per_Freq = "//trim(str_IntAul)

    call AsciiWrite_MieRespCalRanges( &
         MieRespCalThresh%Mie_Response_Calibration_Ranges, fileunit, &
         prefix=trim(prefix)//"%Mie_Response_Calibration_Ranges", &
         error_flag=error_flag)
    
    return
    
999 call logmsg(log_error,"ERROR in AsciiWrite_FreqStepDataStats: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_MieRespCalThresh
    !  #]
  subroutine Get_MieRespCalThresh_fr_xmltree(xml_tree, xml_path, &
                                             MieRespCalThresh, error_flag)
    !  #[
    TYPE(xml_node_type),        pointer     :: xml_tree
    character(len=*),           intent(in)  :: xml_path
    TYPE(MieRespCalThreshType), intent(out) :: MieRespCalThresh
    integer,                    intent(out) :: error_flag
 
     ! local variables
    character(len=max_str_len)   :: path
    
    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_MieRespCalThresh_fr_xmltree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF
    
    path = trim(xml_path)//"/Min_Valid_Freq_Per_Cal"
    call GetIntAul_from_xml_tree(xml_tree, path, &
        MieRespCalThresh%Min_Valid_Freq_Per_Cal, error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Min_Valid_Measurements_Per_Freq"
    call GetIntAul_from_xml_tree(xml_tree, path, &
        MieRespCalThresh%Min_Valid_Measurements_Per_Freq, error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Mie_Response_Calibration_Ranges"
    call Get_MieRespCalRanges_fr_xmltree(xml_tree, path, &
         MieRespCalThresh%Mie_Response_Calibration_Ranges, error_flag)

  end subroutine Get_MieRespCalThresh_fr_xmltree
    !  #]
  !---------------------------------------------
  subroutine Init_RefPulseRespCal(RefPulseRespCal)
    !  #[
    type(RefPulseRespCalType), intent(out) :: RefPulseRespCal

    RefPulseRespCal%Ref_Pulse_Mean_Sensitivity = missing_indicator_FAdoxy
    RefPulseRespCal%Ref_Pulse_Zero_Frequency = missing_indicator_FAdoxy
    RefPulseRespCal%Ref_Pulse_Error_Mie_Resp_StdDev = missing_indicator_FAdoxy
    RefPulseRespCal%Ref_Pulse_Offset_Frequency = missing_indicator_FAdoxy
    
  end subroutine Init_RefPulseRespCal
    !  #]
  subroutine Print_RefPulseRespCal(RefPulseRespCal, prefix, error_flag)
    !  #[
    TYPE(RefPulseRespCalType), intent(in)  :: RefPulseRespCal ! input
    character(len=*),          intent(in)  :: prefix            ! input
    integer,                   intent(out) :: error_flag        ! output

    call AsciiWrite_RefPulseRespCal(RefPulseRespCal, fileunit_stdout, &
                                    prefix, error_flag)

  end subroutine Print_RefPulseRespCal
    !  #]
  subroutine AsciiWrite_RefPulseRespCal(RefPulseRespCal, fileunit, &
                                        prefix, error_flag)
    !  #[
    TYPE(RefPulseRespCalType), intent(in)  :: RefPulseRespCal ! input
    integer,                   intent(in)  :: fileunit        ! input
    character(len=*),          intent(in)  :: prefix          ! input
    integer,                   intent(out) :: error_flag      ! output

    ! local variables
    character(len=maxlen_FAdoxy) :: str_FAdoxy

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing( &
         RefPulseRespCal%Ref_Pulse_Mean_Sensitivity, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Reference_Pulse_Mean_Sensitivity = "//&
         trim(str_FAdoxy)//" [ACCD pixel index/GHz]"

    call SetFAdoFull_or_Missing( &
         RefPulseRespCal%Ref_Pulse_Zero_Frequency, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Reference_Pulse_Zero_Frequency = "//&
         trim(str_FAdoxy)//" [ACCD pixel index/GHz]"

    call SetFAdoFull_or_Missing( &
         RefPulseRespCal%Ref_Pulse_Error_Mie_Resp_StdDev, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Reference_Pulse_Error_Mie_Response_Std_Dev = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing( &
         RefPulseRespCal%Ref_Pulse_Offset_Frequency, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Reference_Pulse_Offset_Frequency = "//&
         trim(str_FAdoxy)//" [GHz]"

    write(fileunit,"(a)",err=999) "ENDREALACC"
    
    return
    
999 call logmsg(log_error,"ERROR in AsciiWrite_RefPulseRespCal: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return
    
  end subroutine AsciiWrite_RefPulseRespCal
    !  #]
  subroutine Get_RefPulseRespCal_fr_xmltree(xml_tree, xml_path, &
                                            RefPulseRespCal, error_flag)
    !  #[
    TYPE(xml_node_type),       pointer     :: xml_tree
    character(len=*),          intent(in)  :: xml_path
    TYPE(RefPulseRespCalType), intent(out) :: RefPulseRespCal
    integer,                   intent(out) :: error_flag
 
     ! local variables
    character(len=max_str_len)   :: path
    
    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_RefPulseRespCal_fr_xmltree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF
    
    path = trim(xml_path)//"/Reference_Pulse_Mean_Sensitivity"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         RefPulseRespCal%Ref_Pulse_Mean_Sensitivity, error_flag, &
         unit="ACCD pixel index/GHz")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Reference_Pulse_Zero_Frequency"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         RefPulseRespCal%Ref_Pulse_Zero_Frequency, error_flag, &
         unit="ACCD pixel index")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Reference_Pulse_Error_Mie_Response_Std_Dev"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         RefPulseRespCal%Ref_Pulse_Error_Mie_Resp_StdDev, error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Reference_Pulse_Offset_Frequency"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         RefPulseRespCal%Ref_Pulse_Offset_Frequency, error_flag, &
         unit="GHz")
    IF (error_flag .ne. no_error) return
    
  end subroutine Get_RefPulseRespCal_fr_xmltree
    !  #] 
  !---------------------------------------------
  subroutine Init_MeasRespCal(MeasRespCal)
    !  #[
    type(MeasRespCalType), intent(out) :: MeasRespCal

    MeasRespCal%Measurement_Mean_Sensitivity = missing_indicator_FAdoxy
    MeasRespCal%Measurement_Zero_Frequency = missing_indicator_FAdoxy
    MeasRespCal%Measur_Error_Mie_Resp_Std_Dev = missing_indicator_FAdoxy
    MeasRespCal%Measurement_Offset_Frequency = missing_indicator_FAdoxy
    
  end subroutine Init_MeasRespCal
    !  #]
  subroutine Print_MeasRespCal(MeasRespCal, prefix, error_flag)
    !  #[
    TYPE(MeasRespCalType), intent(in)  :: MeasRespCal ! input
    character(len=*),      intent(in)  :: prefix      ! input
    integer,               intent(out) :: error_flag  ! output

    call AsciiWrite_MeasRespCal(MeasRespCal, fileunit_stdout, &
                                prefix, error_flag)

  end subroutine Print_MeasRespCal
    !  #]
  subroutine AsciiWrite_MeasRespCal(MeasRespCal, fileunit, &
                                    prefix, error_flag)
    !  #[
    TYPE(MeasRespCalType), intent(in)  :: MeasRespCal ! input
    integer,               intent(in)  :: fileunit    ! input
    character(len=*),      intent(in)  :: prefix      ! input
    integer,               intent(out) :: error_flag  ! output

    ! local variables
    character(len=maxlen_FAdoxy) :: str_FAdoxy

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing( &
         MeasRespCal%Measurement_Mean_Sensitivity, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Measurement_Mean_Sensitivity = "//&
         trim(str_FAdoxy)//" [ACCD pixel index/GHz]"

    call SetFAdoFull_or_Missing( &
         MeasRespCal%Measurement_Zero_Frequency, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Measurement_Zero_Frequency = "//&
         trim(str_FAdoxy)//" [ACCD pixel index/GHz]"

    call SetFAdoFull_or_Missing( &
         MeasRespCal%Measur_Error_Mie_Resp_Std_Dev, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Measurement_Error_Mie_Response_Std_Dev = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing( &
         MeasRespCal%Measurement_Offset_Frequency, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Measurement_Offset_Frequency = "//&
         trim(str_FAdoxy)//" [GHz]"

    write(fileunit,"(a)",err=999) "ENDREALACC"
    
    return
    
999 call logmsg(log_error,"ERROR in AsciiWrite_MeasRespCal: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return
    
  end subroutine AsciiWrite_MeasRespCal

    !  #]
  subroutine Get_MeasRespCal_fr_xmltree(xml_tree, xml_path, &
                                        MeasRespCal, error_flag)
    !  #[
    TYPE(xml_node_type),   pointer     :: xml_tree
    character(len=*),      intent(in)  :: xml_path
    TYPE(MeasRespCalType), intent(out) :: MeasRespCal
    integer,               intent(out) :: error_flag
 
     ! local variables
    character(len=max_str_len)   :: path
    
    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_MeasRespCal_fr_xmltree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF
    
    path = trim(xml_path)//"/Measurement_Mean_Sensitivity"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         MeasRespCal%Measurement_Mean_Sensitivity, error_flag, &
         unit="ACCD pixel index/GHz")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Measurement_Zero_Frequency"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         MeasRespCal%Measurement_Zero_Frequency, error_flag, &
         unit="ACCD pixel index")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Measurement_Error_Mie_Response_Std_Dev"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         MeasRespCal%Measur_Error_Mie_Resp_Std_Dev, error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Measurement_Offset_Frequency"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         MeasRespCal%Measurement_Offset_Frequency, error_flag, &
         unit="GHz")
    IF (error_flag .ne. no_error) return
    
  end subroutine Get_MeasRespCal_fr_xmltree
    !  #] 
  !---------------------------------------------
  subroutine Init_FreqStepResult(FreqStepResult)
    !  #[
    type(FreqStepResultType), intent(out) :: FreqStepResult

    FreqStepResult%Frequency_Offset = missing_indicator_FAdoxy
    FreqStepResult%Frequency_Valid = .false.
    FreqStepResult%Measurement_Response_Valid = .false.
    FreqStepResult%Reference_Pulse_Response_Valid = .false.
    FreqStepResult%Measurement_Response = missing_indicator_FAdoxy
    FreqStepResult%Measurement_Error_Mie_Response = missing_indicator_FAdoxy
    FreqStepResult%Reference_Pulse_Response = missing_indicator_FAdoxy
    FreqStepResult%Reference_Pulse_Error_Mie_Resp = missing_indicator_FAdoxy
    FreqStepResult%Normalized_Useful_Signal(:) = missing_indicator_FAdoxy
    FreqStepResult%Mie_Scattering_Ratio(:) = missing_indicator_FAdoxy

    call Init_FreqStepDataStats(FreqStepResult%Frequency_Step_Data_Statistics)
    
  end subroutine Init_FreqStepResult
    !  #]
  subroutine Print_FreqStepResult(FreqStepResult, prefix, error_flag)
    !  #[
    TYPE(FreqStepResultType), intent(in)  :: FreqStepResult ! input
    character(len=*),         intent(in)  :: prefix         ! input
    integer,                  intent(out) :: error_flag     ! output

    call AsciiWrite_FreqStepResult(FreqStepResult, fileunit_stdout, &
                                   prefix, error_flag)

  end subroutine Print_FreqStepResult
    !  #]
  subroutine AsciiWrite_FreqStepResult(FreqStepResult, fileunit, &
                                       prefix, error_flag)
    !  #[
    TYPE(FreqStepResultType), intent(in)  :: FreqStepResult ! input
    integer,                  intent(in)  :: fileunit       ! input
    character(len=*),         intent(in)  :: prefix         ! input
    integer,                  intent(out) :: error_flag     ! output

    ! local variables
    character(len=maxlen_FAdoxy) :: str_FAdoxy
    character(len=(maxlen_FAdoxy+1)*24) :: str_24x_FAdoxy
    character(len=50) :: s_txt
    character(len=10) :: txt

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing( &
         FreqStepResult%Frequency_Offset, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Frequency_Offset = "//&
         trim(str_FAdoxy)//" [GHz]"
    
    if (FreqStepResult%Frequency_Valid) then
       txt = "true"
    else
       txt = "false"
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Frequency_Valid                = "//trim(txt)

    if (FreqStepResult%Measurement_Response_Valid) then
       txt = "true"
    else
       txt = "false"
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Measurement_Response_Valid     = "//trim(txt)

    if (FreqStepResult%Reference_Pulse_Response_Valid) then
       txt = "true"
    else
       txt = "false"
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Reference_Pulse_Response_Valid = "//trim(txt)

    call SetFAdoFull_or_Missing( &
         FreqStepResult%Measurement_Response, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Measurement_Response = "//&
         trim(str_FAdoxy)//" [ACCD pixel index]"
    
    call SetFAdoFull_or_Missing( &
         FreqStepResult%Measurement_Error_Mie_Response, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Measurement_Error_Mie_Response = "//&
         trim(str_FAdoxy)//" [ACCD pixel index]"
    
    call SetFAdoFull_or_Missing( &
         FreqStepResult%Reference_Pulse_Response, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Reference_Pulse_Response = "//&
         trim(str_FAdoxy)//" [ACCD pixel index]"
    
    call SetFAdoFull_or_Missing( &
         FreqStepResult%Reference_Pulse_Error_Mie_Resp, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Reference_Pulse_Error_Mie_Response = "//&
         trim(str_FAdoxy)//" [ACCD pixel index]"
    
    call merge_n_fadoxy_to_text(FreqStepResult%Normalized_Useful_Signal, &
                                str_24x_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return

    write(s_txt,*,err=998) num_rangebins
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Normalized_Useful_Signal(1:"//&
         trim(adjustl(s_txt))//") = "//&
         trim(str_24x_FAdoxy)//" [m]"

    call merge_n_fadoxy_to_text(FreqStepResult%Mie_Scattering_Ratio, &
                                str_24x_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return

    write(s_txt,*,err=998) num_rangebins
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Scattering_Ratio(1:"//&
         trim(adjustl(s_txt))//") = "//&
         trim(str_24x_FAdoxy)//" [m]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call AsciiWrite_FreqStepDataStats( &
         FreqStepResult%Frequency_Step_Data_Statistics, fileunit, &
         prefix=trim(prefix)//"%Frequency_Step_Data_Statistics", &
         error_flag=error_flag)
    if (error_flag .ne. no_error) return
    
    return

998 call logmsg(log_error, "ERROR in AsciiWrite_FreqStepResult: "//&
                "could not convert the integer num_rangebins "//&
                "to a string ..")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_FreqStepResult: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return
    
  end subroutine AsciiWrite_FreqStepResult
    !  #]
  subroutine Get_FreqStepResult_from_xmltree(xml_tree, xml_path, &
                                             FreqStepResult, error_flag)
    !  #[
    TYPE(xml_node_type),      pointer     :: xml_tree
    character(len=*),         intent(in)  :: xml_path
    TYPE(FreqStepResultType), intent(out) :: FreqStepResult
    integer,                  intent(out) :: error_flag
 
     ! local variables
    character(len=max_str_len)   :: path
    ! 24 fadoxy values could in theory have a length of 35*24 = 875
    character(len=max_str_len*2) :: text24fadoxy ! len=1024
    
    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_FreqStepResult_fr_xmltree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF
    
    path = trim(xml_path)//"/Frequency_Offset"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         FreqStepResult%Frequency_Offset, error_flag, &
         unit="GHz")
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Frequency_Valid"
    call GetBoolean_from_xml_tree(xml_tree,path,&
         FreqStepResult%Frequency_Valid, error_flag, &
         workaround_allow_capitals)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Measurement_Response_Valid"
    call GetBoolean_from_xml_tree(xml_tree,path,&
         FreqStepResult%Measurement_Response_Valid, error_flag, &
         workaround_allow_capitals)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Reference_Pulse_Response_Valid"
    call GetBoolean_from_xml_tree(xml_tree,path,&
         FreqStepResult%Reference_Pulse_Response_Valid, error_flag, &
         workaround_allow_capitals)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Measurement_Response"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         FreqStepResult%Measurement_Response, error_flag, &
         unit="ACCD pixel index")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Measurement_Error_Mie_Response"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         FreqStepResult%Measurement_Error_Mie_Response, error_flag, &
         unit="ACCD pixel index")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Reference_Pulse_Response"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         FreqStepResult%Reference_Pulse_Response, error_flag, &
         unit="ACCD pixel index")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Reference_Pulse_Error_Mie_Response"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         FreqStepResult%Reference_Pulse_Error_Mie_Resp, error_flag, &
         unit="ACCD pixel index")
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Normalized_Useful_Signal"
    call xml_node_get_string(xml_tree, path, text24fadoxy, error_flag)
    IF (error_flag .ne. no_error) return

    call split_text_in_n_fadoxy(text24fadoxy, &
                                FreqStepResult%Normalized_Useful_Signal, &
                                error_flag)
    if (error_flag .ne. no_error) then
       call logmsg(log_error, "ERROR occurred for tag: "//trim(path))
       return
    end IF

    path = trim(xml_path)//"/Mie_Scattering_Ratio"
    call xml_node_get_string(xml_tree, path, text24fadoxy, error_flag)
    IF (error_flag .ne. no_error) return

    call split_text_in_n_fadoxy(text24fadoxy, &
                                FreqStepResult%Mie_Scattering_Ratio, &
                                error_flag)
    if (error_flag .ne. no_error) then
       call logmsg(log_error, "ERROR occurred for tag: "//trim(path))
       return
    end IF

    path = trim(xml_path)//"/Frequency_Step_Data_Statistics"
    call GetFreqStepDataStats_fr_xmltree(xml_tree, path, &
                 FreqStepResult%Frequency_Step_Data_Statistics, error_flag)
    IF (error_flag .ne. no_error) return
    
  end subroutine Get_FreqStepResult_from_Xmltree
    !  #]
  !---------------------------------------------
  subroutine Init_MCresult(MCresult)
    !  #[
    type(MCresultType), intent(out) :: MCresult

    MCresult%Peak_Position  = missing_indicator_FAdoxy
    MCresult%FWHM           = missing_indicator_FAdoxy
    MCresult%Amplitude      = missing_indicator_FAdoxy
    MCresult%Offset         = missing_indicator_FAdoxy
    MCresult%Error_Flag     = missing_indicator_IntAuc
    MCresult%Residual_Error = missing_indicator_FAdoxy
    MCresult%Num_Iterations = missing_indicator_IntAuc
    
  end subroutine Init_MCresult
    !  #]
  subroutine Print_MCresult(MCresult, prefix, error_flag)
    !  #[
    type(MCresultType), intent(in)  :: MCresult   ! input
    character(len=*),   intent(in)  :: prefix     ! input
    integer,            intent(out) :: error_flag ! output

    call AsciiWrite_MCresult(MCresult, fileunit_stdout, &
                             prefix, error_flag)

  end subroutine Print_MCresult
    !  #]
  subroutine AsciiWrite_MCresult(MCresult, fileunit, &
                                 prefix, error_flag)
    !  #[
    type(MCresultType), intent(in)  :: MCresult   ! input
    integer,            intent(in)  :: fileunit   ! input
    character(len=*),   intent(in)  :: prefix     ! input
    integer,            intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_FAdoxy) :: str_FAdoxy
    character(len=maxlen_IntAuc) :: str_IntAuc
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing( &
         MCresult%Peak_Position, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Peak_Position = "//&
         trim(str_FAdoxy)//" [ACCD pixel index]"

    call SetFAdoFull_or_Missing( &
         MCresult%FWHM, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%FWHM = "//&
         trim(str_FAdoxy)//" [ACCD pixel]"

    call SetFAdoFull_or_Missing( &
         MCresult%Amplitude, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Amplitude = "//&
         trim(str_FAdoxy)//" [ACCD counts]"

    call SetFAdoFull_or_Missing( &
         MCresult%Offset, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Offset = "//&
         trim(str_FAdoxy)//" [ACCD counts]"

    call SetIntAucFlags(MCresult%Error_Flag, &
                        str_IntAucFlags, error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Error_Flag = "//trim(str_IntAucFlags)

    call SetFAdoFull_or_Missing( &
         MCresult%Residual_Error, str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Residual_Error = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAuc_or_Missing( &
         MCresult%Num_Iterations, str_IntAuc, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Iterations = "//trim(str_IntAuc)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_MCresult: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return
    
  end subroutine AsciiWrite_MCresult
    !  #]
  subroutine Get_MCresult_from_xml_tree(xml_tree, xml_path, &
                                        MCresult, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    TYPE(MCresultType),  intent(out) :: MCresult
    integer,             intent(out) :: error_flag
 
     ! local variables
    character(len=max_str_len)   :: path
    
    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_MCresult_from_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF
    
    path = trim(xml_path)//"/Peak_Position"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         MCresult%Peak_Position, error_flag, &
         unit="ACCD pixel index")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/FWHM"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         MCresult%FWHM, error_flag, &
         unit="ACCD pixel")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Amplitude"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         MCresult%Amplitude, error_flag, &
         unit="ACCD counts")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Offset"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         MCresult%Offset, error_flag, &
         unit="ACCD counts")
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Error_Flag"
    call GetIntAuc_from_xml_tree(xml_tree, path, &
         MCresult%Error_Flag, error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Residual_Error"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         MCresult%Residual_Error, error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Num_Iterations"
    call GetIntAuc_from_xml_tree(xml_tree, path, &
         MCresult%Num_Iterations, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Get_MCresult_from_xml_tree
    !  #]
  !---------------------------------------------
  subroutine Init_CalMCresult(CalMCresult)
    !  #[
    type(CalMCresultType), intent(out) :: CalMCresult

    ! local variable
    integer :: i
    
    call Init_MCresult(CalMCresult%Frequency_Step_MC_Results)

    do i=1,num_meas_per_freq
       call Init_MCresult(CalMCresult%Measurement_MC_Results(i))
    end do
    
  end subroutine Init_CalMCresult
    !  #]
  subroutine Print_CalMCresult(CalMCresult, prefix, PrintAll, error_flag)
    !  #[
    type(CalMCresultType), intent(in)  :: CalMCresult   ! input
    character(len=*),      intent(in)  :: prefix        ! input
    logical,               intent(in)  :: PrintAll      ! input
    integer,               intent(out) :: error_flag    ! output

    call AsciiWrite_CalMCresult(CalMCresult, fileunit_stdout, &
                                prefix, PrintAll, error_flag)

  end subroutine Print_CalMCresult
    !  #]
  subroutine AsciiWrite_CalMCresult(CalMCresult, fileunit, &
                                    prefix, PrintAll, error_flag)
    !  #[
    type(CalMCresultType), intent(in)  :: CalMCresult ! input
    integer,               intent(in)  :: fileunit    ! input
    character(len=*),      intent(in)  :: prefix      ! input
    logical,               intent(in)  :: PrintAll    ! input
    integer,               intent(out) :: error_flag  ! output

    ! local variables
    integer :: i,s,step
    character(len=6) :: str_cntr

    error_flag = no_error

    call AsciiWrite_MCresult(CalMCresult%Frequency_Step_MC_Results, &
         fileunit, prefix=trim(prefix)//"%Frequency_Step_MC_Results", &
         error_flag=error_flag)
    if (error_flag .ne. no_error) return

    s = size(CalMCresult%Measurement_MC_Results)
    IF (PrintAll .or. (s .le. 1)) THEN
       step=1
    ELSE
       step = s - 1
    END IF
    
    do i=1,s,step
       write(str_cntr,"(i6.6)",err=998) i
       call AsciiWrite_MCresult(CalMCresult%Measurement_MC_Results(i), &
            fileunit, prefix=trim(prefix)//"%Measurement_MC_Results("//&
            trim(str_cntr)//")", error_flag=error_flag)
       if (error_flag .ne. no_error) return
    end do

    return

998 call logmsg(log_error, "conversion error in AsciiWrite_CalMCresult: "//&
         "could not convert the counter i to a string ..")
    error_flag = error_programming
    return

  end subroutine AsciiWrite_CalMCresult
    !  #]
  subroutine Get_CalMCresult_from_xml_tree(xml_tree, xml_path, &
                                           CalMCresult, error_flag)
    !  #[
    TYPE(xml_node_type),    pointer     :: xml_tree
    character(len=*),       intent(in)  :: xml_path
    TYPE(CalMCresultType),  intent(out) :: CalMCresult
    integer,                intent(out) :: error_flag
 
    ! local variables
    character(len=max_str_len) :: path, name, name2
    character(len=max_str_len) :: attr_value
    character(len=3)           :: str_cntr
    integer                    :: i, count, ios
    
    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_CalMCresult_from_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    path = trim(xml_path)//"/Frequency_Step_MC_Results"
    call Get_MCresult_from_xml_tree(xml_tree, path, &
              CalMCresult%Frequency_Step_MC_Results, error_flag) 

    name = "Measurement_MC_Result"
    
    ! get and verify the array size
    path = trim(xml_path)//"/List_of_"//trim(name)//"s"
    call xml_tree_read_string_attribute(xml_tree,path,"count",attr_value,&
                                        error_flag)
    IF (error_flag .ne. no_error) return
 
    read(attr_value,*,iostat=ios) count
    IF (ios .ne. 0) goto 999

    if (count .ne.  num_meas_per_freq) then
       call logmsg(log_error, "ERROR in Get_CalMCresult_from_xml_tree: "//&
            "unexpected array size: "//trim(attr_value)//&
            " for tagname "//trim(path))
       error_flag = error_reading_file
       return
    end if
    
    ! this is wrong, should be the same as name above, so without 's'!
    name2 = "Measurement_MC_Results"

    do i=1, num_meas_per_freq
       write(str_cntr,"(i3)",err=998) i
       path = trim(xml_path)//"/List_of_"//trim(name)//"s"//&
            "/"//trim(name2)//"["//trim(adjustl(str_cntr))//"]"
       call Get_MCresult_from_xml_tree(xml_tree, path, &
                  CalMCresult%Measurement_MC_Results(i), error_flag) 
    end do

    return

998 call logmsg(log_error,"ERROR in Get_CalMCresult_from_xml_tree:"//&
         " could not convert counter i to a proper counter string ")
    error_flag = error_reading_file
    return

999 call logmsg(log_error,"ERROR in Get_CalMCresult_from_xml_tree:"//&
         " could not convert the count attribute string ["//trim(attr_value)//&
         " to a value for item ["//trim(path)//"]")
    error_flag = error_reading_file
    return
    
  end subroutine Get_CalMCresult_from_xml_tree
    !  #]
  !---------------------------------------------
  subroutine Init_CalValid(CalValid)
    !  #[
    type(CalValidType), intent(out) :: CalValid

    CalValid%Mean_Sensitivity_Valid       = .false.
    CalValid%Error_Response_Std_Dev_Valid = .false.
    CalValid%Zero_Freq_Response_Valid     = .false.
    CalValid%Data_Monotonic               = .false.

  end subroutine Init_CalValid
    !  #]
  subroutine Print_CalValid(CalValid, prefix, error_flag)
    !  #[
    type(CalValidType), intent(in)  :: CalValid   ! input
    character(len=*),   intent(in)  :: prefix     ! input
    integer,            intent(out) :: error_flag ! output

    call AsciiWrite_CalValid(CalValid, fileunit_stdout, &
                             prefix, error_flag)

  end subroutine Print_CalValid
    !  #]
  subroutine AsciiWrite_CalValid(CalValid, fileunit, prefix, error_flag)
    !  #[
    type(CalValidType), intent(in)  :: CalValid   ! input
    integer,            intent(in)  :: fileunit   ! input
    character(len=*),   intent(in)  :: prefix     ! input
    integer,            intent(out) :: error_flag ! output

    ! local variables
    character(len=10) :: txt

    error_flag = no_error

    if (CalValid%Mean_Sensitivity_Valid) then
        txt = "true"
     else
        txt = "false"
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mean_Sensitivity_Valid = "//trim(txt)
    
    if (CalValid%Error_Response_Std_Dev_Valid) then
        txt = "true"
     else
        txt = "false"
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Error_Response_Std_Dev_Valid = "//trim(txt)

    if (CalValid%Zero_Freq_Response_Valid) then
        txt = "true"
     else
        txt = "false"
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Zero_Freq_Response_Valid = "//trim(txt)

    if (CalValid%Data_Monotonic) then
        txt = "true"
     else
        txt = "false"
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Data_Monotonic = "//trim(txt)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_CalValid: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return
    
  end subroutine AsciiWrite_CalValid
    !  #]
  subroutine Get_CalValid_from_xml_tree(xml_tree, xml_path, &
                                        CalValid, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    TYPE(CalValidType),  intent(out) :: CalValid
    integer,             intent(out) :: error_flag
 
    ! local variables
    character(len=max_str_len)   :: path
    
    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_CalValid_from_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF
    
    path = trim(xml_path)//"/Mean_Sensitivity_Valid"
    call GetBoolean_from_xml_tree(xml_tree,path,&
         CalValid%Mean_Sensitivity_Valid, error_flag,&
         workaround_allow_capitals)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Error_Response_Std_Dev_Valid"
    call GetBoolean_from_xml_tree(xml_tree,path,&
         CalValid%Error_Response_Std_Dev_Valid, error_flag,&
         workaround_allow_capitals)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Zero_Freq_Response_Valid"
    call GetBoolean_from_xml_tree(xml_tree,path,&
         CalValid%Zero_Freq_Response_Valid, error_flag,&
         workaround_allow_capitals)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Data_Monotonic"
    call GetBoolean_from_xml_tree(xml_tree,path,&
         CalValid%Data_Monotonic, error_flag,&
         workaround_allow_capitals)
    IF (error_flag .ne. no_error) return

  end subroutine Get_CalValid_from_xml_tree
    !  #]
  !---------------------------------------------
  subroutine Init_CalValidityInd(CalValidityInd)
    !  #[
    type(CalValidityIndType), intent(out) :: CalValidityInd

    ! local variables
    integer :: i
    
    CalValidityInd%Satisfied_Min_Valid_Freq_PerCal = .false.
    CalValidityInd%Freq_Offset_Data_Monotonic = .false.
    CalValidityInd%Num_Valid_Frequency_Steps =missing_indicator_IntAul
    
    call Init_CalValid(CalValidityInd%Meas_Calibration_Validity)
    call Init_CalValid(CalValidityInd%RefPulse_Calibration_Validity)
    do i=1, num_freq
       call Init_CalMCresult(CalValidityInd%Calibration_MC_Result(i))
    end do
    
  end subroutine Init_CalValidityInd
    !  #]
  subroutine Print_CalValidityInd(CalValidityInd, prefix, PrintAll, error_flag)
    !  #[
    type(CalValidityIndType), intent(in)  :: CalValidityInd ! input
    character(len=*),         intent(in)  :: prefix         ! input
    logical,                  intent(in)  :: PrintAll       ! input
    integer,                  intent(out) :: error_flag     ! output

    call AsciiWrite_CalValidityInd(CalValidityInd, fileunit_stdout, &
                                   prefix, PrintAll, error_flag)

  end subroutine Print_CalValidityInd
    !  #]
  subroutine AsciiWrite_CalValidityInd(CalValidityInd, fileunit, &
                                       prefix, PrintAll, error_flag)
    !  #[
    type(CalValidityIndType), intent(in)  :: CalValidityInd ! input
    integer,                  intent(in)  :: fileunit       ! input
    character(len=*),         intent(in)  :: prefix         ! input
    logical,                  intent(in)  :: PrintAll       ! input
    integer,                  intent(out) :: error_flag     ! output

    ! local variables
    character(len=maxlen_IntAul) :: str_IntAUl
    character(len=10) :: txt
    integer :: i,s,step
    character(len=6) :: str_cntr
    
    error_flag = no_error
    
    if (CalValidityInd%Satisfied_Min_Valid_Freq_PerCal) then
        txt = "true"
     else
        txt = "false"
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Satisfied_Min_Valid_Freq_Per_Cal = "//trim(txt)

    if (CalValidityInd%Freq_Offset_Data_Monotonic) then
       txt = "true"
    else
       txt = "false"
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Freq_Offset_Data_Monotonic = "//trim(txt)

    call SetIntAul_or_Missing( &
         CalValidityInd%Num_Valid_Frequency_Steps, &
         str_IntAul, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Valid_Frequency_Steps = "//&
         trim(str_IntAul)

    call AsciiWrite_CalValid(CalValidityInd%Meas_Calibration_Validity, &
         fileunit, prefix=trim(prefix)//"%Meas_Calibration_Validity", &
         error_flag=error_flag)
    if (error_flag .ne. no_error) return
    
    call AsciiWrite_CalValid(CalValidityInd%RefPulse_Calibration_Validity, &
         fileunit, &
         prefix=trim(prefix)//"%Reference_Pulse_Calibration_Validity", &
         error_flag=error_flag)
    if (error_flag .ne. no_error) return

    s = size(CalValidityInd%Calibration_MC_Result)
    IF (PrintAll .or. (s .le. 1)) THEN
       step=1
    ELSE
       step = s - 1
    END IF
    
    do i=1,s,step
       write(str_cntr,"(i6.6)",err=998) i
       call AsciiWrite_CalMCresult( &
            CalValidityInd%Calibration_MC_Result(i), fileunit, &
            prefix=trim(prefix)//"%Calibration_MC_Result("//&
            trim(str_cntr)//")",  PrintAll=PrintAll, error_flag=error_flag)
       if (error_flag .ne. no_error) return
    end do
    
    return
    
998 call logmsg(log_error, "conversion error in AsciiWrite_CalValidityInd: "//&
         "could not convert the counter i to a string ..")
    error_flag = error_programming
    return
    
999 call logmsg(log_error,"ERROR in AsciiWrite_CalValidityInd: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return
    
  end subroutine AsciiWrite_CalValidityInd
    !  #]
  subroutine Get_CalValidityInd_from_xmltree(xml_tree, xml_path, &
                                             CalValidityInd, error_flag)
    !  #[
    TYPE(xml_node_type),      pointer     :: xml_tree
    character(len=*),         intent(in)  :: xml_path
    TYPE(CalValidityIndType), intent(out) :: CalValidityInd
    integer,                  intent(out) :: error_flag
 
    ! local variables
    character(len=max_str_len) :: path, name
    character(len=max_str_len) :: attr_value
    character(len=3)           :: str_cntr
    integer                    :: i, count, ios
    
    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_CalValidityInd_from_xmltree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF
    
    path = trim(xml_path)//"/Satisfied_Min_Valid_Freq_Per_Cal"
    call GetBoolean_from_xml_tree(xml_tree,path,&
         CalValidityInd%Satisfied_Min_Valid_Freq_PerCal, error_flag,&
         workaround_allow_capitals)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Freq_Offset_Data_Monotonic"
    call GetBoolean_from_xml_tree(xml_tree,path,&
         CalValidityInd%Freq_Offset_Data_Monotonic, error_flag,&
         workaround_allow_capitals)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Num_Valid_Frequency_Steps"
    call GetIntAul_from_xml_tree(xml_tree,path,&
             CalValidityInd%Num_Valid_Frequency_Steps, error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Measurement_Calibration_Validity"
    call Get_CalValid_from_xml_tree(xml_tree, path, &
             CalValidityInd%Meas_Calibration_Validity, error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Reference_Pulse_Calibration_Validity"
    call Get_CalValid_from_xml_tree(xml_tree, path, &
             CalValidityInd%RefPulse_Calibration_Validity, error_flag)
    IF (error_flag .ne. no_error) return

    name = "Calibration_MC_Result"

    ! get and verify the array size
    path = trim(xml_path)//"/List_of_"//trim(name)//"s"
    call xml_tree_read_string_attribute(xml_tree,path,"count",attr_value,&
                                        error_flag)
    IF (error_flag .ne. no_error) return

    read(attr_value,*,iostat=ios) count
    IF (ios .ne. 0) goto 999

    if (count .ne.  num_freq) then
       call logmsg(log_error, "ERROR in Get_CalValidityInd_from_xmltree: "//&
            "unexpected array size: "//trim(attr_value)//&
            " for tagname "//trim(path))
       error_flag = error_reading_file
       return
    end if

    do i=1,num_freq
       write(str_cntr,"(i3)",err=998) i
       path = trim(xml_path)//"/List_of_"//trim(name)//"s"//&
            "/"//trim(name)//"["//trim(adjustl(str_cntr))//"]"
       call Get_CalMCresult_from_xml_tree(xml_tree, path, &
                 CalValidityInd%Calibration_MC_Result(i), error_flag)
       IF (error_flag .ne. no_error) return
    end do

    return

998 call logmsg(log_error,"ERROR in Get_CalValidityInd_from_xmltree:"//&
         " could not convert counter i to a proper counter string ")
    error_flag = error_reading_file
    return

999 call logmsg(log_error,"ERROR in Get_CalValidityInd_from_xmltree:"//&
         " could not convert the count attribute string ["//trim(attr_value)//&
         " to a value for item ["//trim(path)//"]")
    error_flag = error_reading_file
    return
    
  end subroutine Get_CalValidityInd_from_xmltree
    !  #]
  !---------------------------------------------
  subroutine Init_AUX_MRC_DS(AUX_MRC_DS)
    !  #[
    type(AUX_MRC_DS_type), intent(out) :: AUX_MRC_DS

    ! local variables
    integer :: i

    call InitDateTime(AUX_MRC_DS%First_Start_of_Observation_Time)
    call InitDateTime(AUX_MRC_DS%Last_Start_of_Observation_Time)

    AUX_MRC_DS%Calibration_Valid = .false.

    do i=1, num_freq
       call Init_FreqStepResult(AUX_MRC_DS%Frequency_Step_Result(i))
    end do
    
    call Init_MeasRespCal(AUX_MRC_DS%Meas_Response_Calibration)
    call Init_RefPulseRespCal(AUX_MRC_DS%Ref_Pulse_Response_Calibration)
    call Init_CalValidityInd(AUX_MRC_DS%Calibration_Validity_Indicators)
    call Init_MieRespCalThresh(AUX_MRC_DS%Mie_Resp_Calibration_Thresholds)

    AUX_MRC_DS%Diff_Offset_Freq_Ref_Meas = missing_indicator_FAdoxy

    do i=1, num_freq
       call Init_FreqStepGeoloc(AUX_MRC_DS%Frequency_Step_Geolocation(i))
    end do
    
  end subroutine Init_AUX_MRC_DS
    !  #]
  subroutine Print_AUX_MRC_DS(AUX_MRC_DS, prefix, PrintAll, error_flag)
    !  #[
    type(AUX_MRC_DS_Type), intent(in)  :: AUX_MRC_DS ! input
    character(len=*),      intent(in)  :: prefix     ! input
    logical,               intent(in)  :: PrintAll   ! input
    integer,               intent(out) :: error_flag ! output

    call AsciiWrite_AUX_MRC_DS(AUX_MRC_DS, fileunit_stdout, &
                               prefix, PrintAll, error_flag)

  end subroutine Print_AUX_MRC_DS
    !  #]
  subroutine AsciiWrite_AUX_MRC_DS(AUX_MRC_DS, fileunit, &
                                   prefix, PrintAll, error_flag)
    !  #[
    type(AUX_MRC_DS_Type), intent(in)  :: AUX_MRC_DS ! input
    integer,               intent(in)  :: fileunit   ! input
    character(len=*),      intent(in)  :: prefix     ! input
    logical,               intent(in)  :: PrintAll   ! input
    integer,               intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_DateTime_KVT)  :: str_DateTime
    character(len=maxlen_FAdoxy) :: str_FAdoxy
    character(len=10) :: txt
    integer :: i,s,step
    character(len=6) :: str_cntr
    
    str_DateTime = Construct_KVT_DateTime( &
                        AUX_MRC_DS%First_Start_of_Observation_Time)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%First_Start_of_Observation_Time = "//&
         trim(str_DateTime)

    str_DateTime = Construct_KVT_DateTime( &
                        AUX_MRC_DS%Last_Start_of_Observation_Time)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"Last_Start_of_Observation_Time = "//&
         trim(str_DateTime)

    if (AUX_MRC_DS%Calibration_Valid) then
       txt = "true"
    else
       txt = "false"
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Calibration_Valid = "//trim(txt)

    s = size(AUX_MRC_DS%Frequency_Step_Result)
    IF (PrintAll .or. (s .le. 1)) THEN
       step=1
    ELSE
       step = s - 1
    END IF

    do i=1,s,step
       write(str_cntr,"(i6.6)",err=998) i
       call AsciiWrite_FreqStepResult( &
            AUX_MRC_DS%Frequency_Step_Result(i), fileunit, &
            prefix=trim(prefix)//"%Frequency_Step_Result("//&
            trim(str_cntr)//")", error_flag=error_flag)
       if (error_flag .ne. no_error) return
    end do

    call AsciiWrite_MeasRespCal(AUX_MRC_DS%Meas_Response_Calibration, &
         fileunit, &
         prefix=trim(prefix)//"%Measurement_Response_Calibration", &
         error_flag=error_flag)

    call AsciiWrite_RefPulseRespCal(AUX_MRC_DS%Ref_Pulse_Response_Calibration, &
         fileunit, &
         prefix=trim(prefix)//"%Reference_Pulse_Response_Calibration", &
         error_flag=error_flag)

    call AsciiWrite_CalValidityInd(AUX_MRC_DS%Calibration_Validity_Indicators, &
         fileunit, &
         prefix=trim(prefix)//"%Calibration_Validity_Indicators", &
         PrintAll=PrintAll, error_flag=error_flag)

    call AsciiWrite_MieRespCalThresh( &
         AUX_MRC_DS%Mie_Resp_Calibration_Thresholds, &
         fileunit, &
         prefix=trim(prefix)//"%Mie_Response_Calibration_Thresholds", &
         error_flag=error_flag)

    write(fileunit,"(a)",err=999) "REALACC(12)"
    call SetFAdoFull_or_Missing( &
         AUX_MRC_DS%Diff_Offset_Freq_Ref_Meas, &
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Diff_Offset_Freq_Ref_Meas = "//&
         trim(str_FAdoxy)//" [GHz]"
    write(fileunit,"(a)",err=999) "ENDREALACC"
    
    s = size(AUX_MRC_DS%Frequency_Step_Geolocation)
    IF (PrintAll .or. (s .le. 1)) THEN
       step=1
    ELSE
       step = s - 1
    END IF

    do i=1,s,step
       write(str_cntr,"(i6.6)",err=998) i
       call AsciiWrite_FreqStepGeoloc( &
            AUX_MRC_DS%Frequency_Step_Geolocation(i), fileunit, &
            prefix=trim(prefix)//"%Frequency_Step_Geolocation("//&
            trim(str_cntr)//")", error_flag=error_flag)
       if (error_flag .ne. no_error) return
    end do

    return
    
998 call logmsg(log_error, "conversion error in AsciiWrite_AUX_MRC_DS: "//&
         "could not convert the counter i to a string ..")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_AUX_MRC_DS: "//&
                "error while writing to outputfile")
    error_flag = error_writing_file
    return


  end subroutine AsciiWrite_AUX_MRC_DS
    !  #]
  subroutine Get_AUX_MRC_DS_from_xmltree(xml_tree, xml_path, &
                                         AUX_MRC_DS, error_flag)
    !  #[
    TYPE(xml_node_type),   pointer     :: xml_tree
    character(len=*),      intent(in)  :: xml_path
    TYPE(AUX_MRC_DS_Type), intent(out) :: AUX_MRC_DS
    integer,               intent(out) :: error_flag

    ! local variables
    character(len=max_str_len) :: path, text, name
    character(len=max_str_len) :: attr_value
    character(len=3)           :: str_cntr
    integer                    :: i, count, ios
    
    ! init
    error_flag = no_error

    path = trim(xml_path)//"/First_Start_of_Observation_Time"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return

    text = check_length_xml_item(text,path,maxlen_DateTime_XML,&
                                 "Get_AUX_MRC_DS_from_xmltree")
    AUX_MRC_DS%First_Start_of_Observation_Time = &
!         Convert_XML_to_Num_DateTime(text, path)
         Convert_FH_XML_to_Num_DateTime(text, path) ! workaround !
    if (CheckIfFatalErrorOccurred()) then
       error_flag = GetFatalError()
       return
    end if

    path = trim(xml_path)//"/Last_Start_of_Observation_Time"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return

    text = check_length_xml_item(text,path,maxlen_DateTime_XML,&
                                 "Get_AUX_MRC_DS_from_xmltree")
    AUX_MRC_DS%Last_Start_of_Observation_Time = &
!         Convert_XML_to_Num_DateTime(text, path)
         Convert_FH_XML_to_Num_DateTime(text, path) ! workaround !
    if (CheckIfFatalErrorOccurred()) then
       error_flag = GetFatalError()
       return
    end if

    path = trim(xml_path)//"/Calibration_Valid"
    call GetBoolean_from_xml_tree(xml_tree,path,&
         AUX_MRC_DS%Calibration_Valid, error_flag,&
         workaround_allow_capitals)
    IF (error_flag .ne. no_error) return
    
    name = "Frequency_Step_Result"

    ! get and verify the array size
    path = trim(xml_path)//"/List_of_"//trim(name)//"s"
    call xml_tree_read_string_attribute(xml_tree,path,"count",attr_value,&
                                        error_flag)
    IF (error_flag .ne. no_error) return
 
    read(attr_value,*,iostat=ios) count
    IF (ios .ne. 0) goto 999

    if (count .ne.  num_freq) then
       call logmsg(log_error, "ERROR in Get_AUX_MRC_DS_from_xml_tree: "//&
            "unexpected array size: "//trim(attr_value)//&
            " for tagname "//trim(path))
       error_flag = error_reading_file
       return
    end if

    do i=1, num_freq
       write(str_cntr,"(i3)",err=998) i
       path = trim(xml_path)//"/List_of_"//trim(name)//"s"//&
            "/"//trim(name)//"["//trim(adjustl(str_cntr))//"]"
       call Get_FreqStepResult_from_xmltree(xml_tree, path, &
                AUX_MRC_DS%Frequency_Step_Result(i), error_flag)
       IF (error_flag .ne. no_error) return
    end do

    path = trim(xml_path)//"/Measurement_Response_Calibration"
    call Get_MeasRespCal_fr_xmltree(xml_tree, path, &
         AUX_MRC_DS%Meas_Response_Calibration, error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Reference_Pulse_Response_Calibration"
    call Get_RefPulseRespCal_fr_xmltree(xml_tree, path, &
         AUX_MRC_DS%Ref_Pulse_Response_Calibration, error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Calibration_Validity_Indicators"
    call Get_CalValidityInd_from_xmltree(xml_tree, path, &
         AUX_MRC_DS%Calibration_Validity_Indicators, error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Mie_Response_Calibration_Thresholds"
    call Get_MieRespCalThresh_fr_xmltree(xml_tree, path, &
         AUX_MRC_DS%Mie_Resp_Calibration_Thresholds, error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Diff_Offset_Freq_Ref_Meas"
    call GetFAdoxy_from_xml_tree(xml_tree, path, &
         AUX_MRC_DS%Diff_Offset_Freq_Ref_Meas, error_flag, &
         unit="GHz")
    IF (error_flag .ne. no_error) return
    
    name = "Frequency_Step_Geolocation"

    ! get and verify the array size
    path = trim(xml_path)//"/List_of_"//trim(name)//"s"
    call xml_tree_read_string_attribute(xml_tree,path,"count",attr_value,&
                                        error_flag)
    IF (error_flag .ne. no_error) return
 
    read(attr_value,*,iostat=ios) count
    IF (ios .ne. 0) goto 999

    if (count .ne.  num_freq) then
       call logmsg(log_error, "ERROR in Get_AUX_MRC_DS_From_Xmltree: "//&
            "unexpected array size: "//trim(attr_value)//&
            " for tagname "//trim(path))
       error_flag = error_reading_file
       return
    end if

    do i=1, num_freq
       write(str_cntr,"(i3)",err=998) i
       path = trim(xml_path)//"/List_of_"//trim(name)//"s"//&
            "/"//trim(name)//"["//trim(adjustl(str_cntr))//"]"
       call Get_FreqStepGeoloc_from_xmltree(xml_tree, path, &
                AUX_MRC_DS%Frequency_Step_Geolocation(i), error_flag) 
       IF (error_flag .ne. no_error) return
    end do

    return

998 call logmsg(log_error,"ERROR in Get_AUX_MRC_DS_From_Xmltree:"//&
         " could not convert counter i to a proper counter string ")
    error_flag = error_reading_file
    return

999 call logmsg(log_error,"ERROR in Get_AUX_MRC_DS_From_Xmltree:"//&
         " could not convert the count attribute string ["//trim(attr_value)//&
         " to a value for item ["//trim(path)//"]")
    error_flag = error_reading_file
    return
    
    
  end subroutine Get_AUX_MRC_DS_From_Xmltree
    !  #]
  !---------------------------------------------
  subroutine Init_AUX_MRC_DataStructure(AUX_MRC)
    !  #[
    TYPE(AUX_MRC_DataType), intent(out) :: AUX_MRC
    
    nullify(AUX_MRC%FH)
    nullify(AUX_MRC%MPH)
    nullify(AUX_MRC%SPH)
    nullify(AUX_MRC%AUX_MRC_DS)

  end subroutine Init_AUX_MRC_DataStructure
    !  #]
  subroutine Delete_AUX_MRC_DataStructure(AUX_MRC)
    !  #[
    TYPE(AUX_MRC_DataType), intent(inout) :: AUX_MRC
    
    ! clean up the header datastructures
    IF (associated(AUX_MRC%SPH)) call Delete_AUX_MRC_SPH(AUX_MRC%SPH)

    IF (associated(AUX_MRC%FH))  deallocate(AUX_MRC%FH)
    IF (associated(AUX_MRC%MPH)) deallocate(AUX_MRC%MPH)
    IF (associated(AUX_MRC%SPH)) deallocate(AUX_MRC%SPH)

    ! clean up the dataset
    IF (associated(AUX_MRC%AUX_MRC_DS)) deallocate(AUX_MRC%AUX_MRC_DS)

  end subroutine Delete_AUX_MRC_DataStructure
    !  #]
  subroutine Print_AUX_MRC_DataStructure(AUX_MRC, prefix, PrintAll,&
                                         error_flag)
    !  #[
    TYPE(AUX_MRC_DataType), intent(in)  :: AUX_MRC    ! input
    character(len=*),       intent(in)  :: prefix     ! input
    logical,                intent(in)  :: PrintAll   ! input
    integer,                intent(out) :: error_flag ! output

    call AsciiWrite_AUX_MRC_DataStruct(AUX_MRC, fileunit_stdout, prefix,&
                                       PrintAll, error_flag)

  end subroutine Print_AUX_MRC_DataStructure
    !  #]
  subroutine AsciiWrite_AUX_MRC_DataStruct(AUX_MRC, fileunit, prefix,&
                                           PrintAll, error_flag)
    !  #[
    TYPE(AUX_MRC_DataType), intent(in)  :: AUX_MRC    ! input
    integer,                intent(in)  :: fileunit   ! input
    character(len=*),       intent(in)  :: prefix     ! input
    logical,                intent(in)  :: PrintAll   ! input
    integer,                intent(out) :: error_flag ! output

    error_flag = no_error

    write(fileunit,"(a)",err=999) "=================================="
    write(fileunit,"(a)",err=999) &
         "contents of the "//trim(prefix)//" datastructure:"
    write(fileunit,"(a)",err=999) "=================================="

    call AsciiWrite_FH(AUX_MRC%FH, fileunit,prefix=trim(prefix)//"%FH",&
                       error_flag=error_flag)
    IF (error_flag .ne. no_error) return
    
    call AsciiWrite_MPH(AUX_MRC%MPH,fileunit,prefix=trim(prefix)//"%MPH",&
                        error_flag=error_flag)
    IF (error_flag .ne. no_error) return
    
    call AsciiWrite_AUX_MRC_SPH(AUX_MRC%SPH,fileunit,&
                        prefix=trim(prefix)//"%SPH",error_flag=error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_AUX_MRC_DS(AUX_MRC%AUX_MRC_DS,fileunit,&
                               prefix=trim(prefix)//"%AUX_MRC_DS",&
                               PrintAll=PrintAll,error_flag=error_flag)
    IF (error_flag .ne. no_error) return

    return

999 call logmsg(log_error,"error writing to ascii output file")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_AUX_MRC_DataStruct
    !  #]
  !---------------------------------------------
end module AUX_MRC_DataStructure
