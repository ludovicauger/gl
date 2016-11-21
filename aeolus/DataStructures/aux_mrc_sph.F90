module AUX_MRC_SPH
  !  #[ Documentation
  !
  ! this module defines the Specific Product Header for the ee_cfi fileformat
  ! for the Auxiliary Mie Responce Calibration data files
  ! The SPH format will differ for different file definitions, therefore
  ! we use a private definition for this filetype only
  !
  ! for a description, see 
  !    521666_IODD_4_6 (the L1B IODD), section 7.7.2
  !
  ! Written by J. de Kloe (KNMI)
  !
  ! Modifications:
  ! 19-Jul-2016  J. de Kloe  initial version
  !
  !  #] 
  !  #[ Modules used

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE XML_module, only: max_str_len, xml_node_type, &
       ee_sph_name, ee_vh_name, check_length_xml_item, &
       xml_node_get_string
  USE EE_CFI_Datatypes, only: maxlen_IntAl, maxlen_FAdoxy, IntAl, &
       check_unit_from_xml_tree
  USE DataSetDescriptor, only: DSD_type, Init_DSD, AsciiWrite_DSD, &
       maxlen_DS_Name, maxlen_DS_Type, maxlen_dsd_filename=>maxlen_filename

  ! support modules
  USE ErrorHandler, only: no_error, error_allocate, error_programming, &
                          error_reading_file, error_writing_file
  USE Compiler_Features, only: newline
  USE Logging, only: logmsg, log_debug, log_info, log_progress, log_warn,&
       log_error, CheckIfFatalErrorOccurred, GetFatalError
  USE Numerics, only: !i8_
  USE LunManager, only: fileunit_stdout
  !  #]
  !  #[ Type definitions and parameters
  implicit none

  ! Names of attached datasets in AMD products
  character(len=maxlen_DS_Name) ,parameter :: AUX_MRC_DS_Name_MRC=&
                                     "Mie_Response_Cal_GADS       "
  character(len=maxlen_DS_Name) ,parameter :: AUX_MRC_DS_Name_L1A=&
                                     "Aeolus_Level_1A_Product     "
  character(len=maxlen_DS_Name) ,parameter :: AUX_MRC_DS_Name_L1BPP=&
                                     "Level_1B_Proc_Params        "
  character(len=maxlen_DS_Name) ,parameter :: AUX_MRC_DS_Name_SATCHAR=&
                                     "Satellite_Characterisation  "
  character(len=maxlen_DS_Name) ,parameter :: AUX_MRC_DS_Name_ORBSC=&
                                     "Orbit_Scenario_File         "
  character(len=maxlen_DS_Name) ,parameter :: AUX_MRC_DS_Name_DEM=&
                                     "Digital_Elevation_Model     "
  character(len=maxlen_DS_Name) ,parameter :: AUX_MRC_DS_Name_GEOID=&
                                     "Geoid_Model                 "
  character(len=maxlen_DS_Name) ,parameter :: AUX_MRC_DS_Name_RDB=&
                                     "Range_Dependent_Bias        "
  character(len=maxlen_DS_Name) ,parameter :: AUX_MRC_DS_Name_DCMZ=&
                                     "Dark_Current_Memory_Zone    "

  ! Types (Annotation/Measurement) of attached datasets in AMD products
  character(len=maxlen_DS_Type) ,parameter :: AUX_MRC_DS_Type_MRC = "G"
  character(len=maxlen_DS_Type) ,parameter :: AUX_MRC_DS_Type_L1A = "R"
  character(len=maxlen_DS_Type) ,parameter :: AUX_MRC_DS_Type_L1BPP = "R"
  character(len=maxlen_DS_Type) ,parameter :: AUX_MRC_DS_Type_SATCHAR = "R"
  character(len=maxlen_DS_Type) ,parameter :: AUX_MRC_DS_Type_ORBSC = "R"
  character(len=maxlen_DS_Type) ,parameter :: AUX_MRC_DS_Type_DEM = "R"
  character(len=maxlen_DS_Type) ,parameter :: AUX_MRC_DS_Type_GEOID = "R"
  character(len=maxlen_DS_Type) ,parameter :: AUX_MRC_DS_Type_RDB = "R"
  character(len=maxlen_DS_Type) ,parameter :: AUX_MRC_DS_Type_DCMZ = "R"

  integer, parameter :: maxlen_SPH_Descriptor   = 28

  TYPE AUX_MRC_SPH_type
     !  #[ 
     character(len=maxlen_SPH_Descriptor)   :: SPH_Descriptor
     character(len=maxlen_IntAl)            :: Total_Num_of_Observations
     character(len=maxlen_IntAl)            :: Total_Num_of_Measurements
     character(len=maxlen_IntAl)            :: Total_Num_of_Reference_Pulses
     character(len=maxlen_FAdoxy)           :: Base_Laser_Frequency
     ! Spare 1
     character(len=maxlen_IntAl)            :: Num_of_Mie_Observations_Used
     character(len=maxlen_IntAl)            :: Num_of_Rayl_Observations_Used
     character(len=maxlen_IntAl)            :: Num_of_Mie_Measurements_Used
     character(len=maxlen_IntAl)            :: Num_of_Rayl_Measurements_Used
     character(len=maxlen_IntAl)            :: Num_of_Mie_Ref_Pulses_Used
     character(len=maxlen_IntAl)            :: Num_of_Rayl_Ref_Pulses_Used
     character(len=maxlen_IntAl)            :: Num_of_Valid_Mie_Cal_Results
     character(len=maxlen_IntAl)            :: Num_of_Valid_Rayl_Cal_Results
     ! Spare_2
     !                                         1234567890123456789012345678901
     character(len=maxlen_IntAl)            :: Total_Num_of_Meas_Invalid
     character(len=maxlen_IntAl)            :: Total_Num_of_Pulses_InValid
     character(len=maxlen_IntAl)            :: Total_Num_SatNotOnTarget_Meas
     character(len=maxlen_IntAl)            :: Total_Num_Corrupt_Mie_Meas_Bins
     character(len=maxlen_IntAl)            :: Total_Num_Corrupt_Ray_Meas_Bins
     character(len=maxlen_IntAl)            :: Total_Num_Corrupt_Mie_RefPulses
     character(len=maxlen_IntAl)            :: Total_Num_Corrupt_Ray_RefPulses
     ! Spare_3
     TYPE(DSD_type), pointer :: MRC_DSD
     TYPE(DSD_type), pointer :: L1A_DSD
     TYPE(DSD_type), pointer :: L1BPP_DSD
     TYPE(DSD_type), pointer :: SATCHAR_DSD
     TYPE(DSD_type), pointer :: ORBSC_DSD
     TYPE(DSD_type), pointer :: DEM_DSD
     TYPE(DSD_type), pointer :: GEOID_DSD
     TYPE(DSD_type), pointer :: RDB_DSD
     TYPE(DSD_type), pointer :: DCMZ_DSD

  END TYPE AUX_MRC_SPH_type
    !  #]

  !  #]
  !  #[ Module interface
  ! all is public for the moment
  !  #]
contains
  !---------------------------------
  subroutine Init_AUX_MRC_SPH(AUX_MRC_SPH,error_flag)
    !  #[
    TYPE(AUX_MRC_SPH_type), pointer :: AUX_MRC_SPH
    integer, intent(out) :: error_flag
    
    ! Init
    error_flag = no_error

    IF (.not. associated(AUX_MRC_SPH)) THEN
       call logmsg(log_error, "ERROR in Init_AUX_MRC_SPH(): "//&
            "The pointer to this AUX_MRC_SPH seems not associated !!")
       error_flag = error_programming
       return
    END IF

    ! see the remark in MainProductHeader.F90 for the reason why I use
    ! the form x(:)=' ' to initialise the strings
    
    AUX_MRC_SPH%SPH_Descriptor(:)                  = ' '
    AUX_MRC_SPH%Total_Num_of_Observations(:)       = ' '
    AUX_MRC_SPH%Total_Num_of_Measurements(:)       = ' '
    AUX_MRC_SPH%Total_Num_of_Reference_Pulses(:)   = ' '
    AUX_MRC_SPH%Base_Laser_Frequency(:)            = ' '
    ! Spare 1
    AUX_MRC_SPH%Num_of_Mie_Observations_Used(:)    = ' '
    AUX_MRC_SPH%Num_of_Rayl_Observations_Used(:)   = ' '
    AUX_MRC_SPH%Num_of_Mie_Measurements_Used(:)    = ' '
    AUX_MRC_SPH%Num_of_Rayl_Measurements_Used(:)   = ' '
    AUX_MRC_SPH%Num_of_Mie_Ref_Pulses_Used(:)      = ' '
    AUX_MRC_SPH%Num_of_Rayl_Ref_Pulses_Used(:)     = ' '
    AUX_MRC_SPH%Num_of_Valid_Mie_Cal_Results(:)    = ' '
    AUX_MRC_SPH%Num_of_Valid_Rayl_Cal_Results(:)   = ' '
    ! Spare 2
    AUX_MRC_SPH%Total_Num_of_Meas_Invalid(:)       = ' '
    AUX_MRC_SPH%Total_Num_of_Pulses_InValid(:)     = ' '
    AUX_MRC_SPH%Total_Num_SatNotOnTarget_Meas(:)   = ' '
    AUX_MRC_SPH%Total_Num_Corrupt_Mie_Meas_Bins(:) = ' '
    AUX_MRC_SPH%Total_Num_Corrupt_Ray_Meas_Bins(:) = ' '
    AUX_MRC_SPH%Total_Num_Corrupt_Mie_RefPulses(:) = ' '
    AUX_MRC_SPH%Total_Num_Corrupt_Ray_RefPulses(:) = ' '
    ! Spare_3
    nullify(AUX_MRC_SPH%MRC_DSD)
    nullify(AUX_MRC_SPH%L1A_DSD)
    nullify(AUX_MRC_SPH%L1BPP_DSD)
    nullify(AUX_MRC_SPH%SATCHAR_DSD)
    nullify(AUX_MRC_SPH%ORBSC_DSD)
    nullify(AUX_MRC_SPH%DEM_DSD)
    nullify(AUX_MRC_SPH%GEOID_DSD)
    nullify(AUX_MRC_SPH%RDB_DSD)
    nullify(AUX_MRC_SPH%DCMZ_DSD)

    return

  end subroutine Init_AUX_MRC_SPH
    !  #]
  subroutine AsciiWrite_AUX_MRC_SPH(AUX_MRC_SPH,fileunit,prefix,error_flag)
    !  #[
    TYPE(AUX_MRC_SPH_type), pointer     :: AUX_MRC_SPH
    integer,                intent(in)  :: fileunit
    character(len=*),       intent(in)  :: prefix
    integer,                intent(out) :: error_flag

    ! local variable
    character(len=256) :: txt

    ! init
    error_flag = no_error

    IF (.not. associated(AUX_MRC_SPH)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//" [seems not associated]"
       return
    END IF

    txt = AUX_MRC_SPH%SPH_Descriptor(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Sph_Descriptor                = "//trim(txt)

    txt = AUX_MRC_SPH%Total_Num_of_Observations(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Total_Num_of_Observations     = "//trim(txt)

    txt = AUX_MRC_SPH%Total_Num_of_Measurements(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Total_Num_of_Measurements     = "//trim(txt)

    txt = AUX_MRC_SPH%Total_Num_of_Reference_Pulses(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Total_Num_of_Reference_Pulses = "//trim(txt)

    txt = AUX_MRC_SPH%Base_Laser_Frequency(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Base_Laser_Frequency          = "//trim(txt)//" <GHz>"

    ! Spare_1

    txt = AUX_MRC_SPH%Num_of_Mie_Observations_Used(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_of_Mie_Observations_Used      = "//trim(txt)

    txt = AUX_MRC_SPH%Num_of_Rayl_Observations_Used(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_of_Rayleigh_Observations_Used = "//trim(txt)

    txt = AUX_MRC_SPH%Num_of_Mie_Measurements_Used(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_of_Mie_Measurements_Used      = "//trim(txt)

    txt = AUX_MRC_SPH%Num_of_Rayl_Measurements_Used(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_of_Rayleigh_Measurements_Used = "//trim(txt)

    txt = AUX_MRC_SPH%Num_of_Mie_Ref_Pulses_Used(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_of_Mie_Reference_Pulses_Used  = "//trim(txt)

    txt = AUX_MRC_SPH%Num_of_Rayl_Ref_Pulses_Used(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_of_Rayleigh_Reference_Pulses_Used = "//trim(txt)

    txt = AUX_MRC_SPH%Num_of_Valid_Mie_Cal_Results(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_of_Valid_Mie_Calibration_Results  = "//trim(txt)

    txt = AUX_MRC_SPH%Num_of_Valid_Rayl_Cal_Results(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_of_Valid_Rayleigh_Calibration_Results = "//trim(txt)

    ! Spare 2

    txt = AUX_MRC_SPH%Total_Num_of_Meas_Invalid(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Total_Num_of_Measurement_Invalid = "//trim(txt)

    txt = AUX_MRC_SPH%Total_Num_of_Pulses_InValid(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Total_Num_of_Pulse_Validity_Status_Flag_False = "//trim(txt)

    txt = AUX_MRC_SPH%Total_Num_SatNotOnTarget_Meas(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Total_Num_of_Sat_Not_on_Target_Measurements = "//trim(txt)

    txt = AUX_MRC_SPH%Total_Num_Corrupt_Mie_Meas_Bins(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Total_Num_of_Corrupt_Mie_Measurement_Bins = "//trim(txt)

    txt = AUX_MRC_SPH%Total_Num_Corrupt_Ray_Meas_Bins(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Total_Num_of_Corrupt_Rayleigh_Measurement_Bins = "//trim(txt)

    txt = AUX_MRC_SPH%Total_Num_Corrupt_Mie_RefPulses(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Total_Num_of_Corrupt_Mie_Reference_Pulses = "//trim(txt)

    txt = AUX_MRC_SPH%Total_Num_Corrupt_Ray_RefPulses(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Total_Num_of_Corrupt_Rayleigh_Reference_Pulses = "//trim(txt)
    
    ! Spare_3

    ! the list of 9 DSD's
    ! (AsciiWrite_DSD does its own associated check on the input pointer)
    call AsciiWrite_DSD(AUX_MRC_SPH%MRC_DSD,fileunit,&
         trim(prefix)//"%MRC_DSD",error_flag)
    if (error_flag .ne. no_error) return
    call AsciiWrite_DSD(AUX_MRC_SPH%L1A_DSD,fileunit,&
         trim(prefix)//"%L1A_DSD",error_flag)
    if (error_flag .ne. no_error) return
    call AsciiWrite_DSD(AUX_MRC_SPH%L1BPP_DSD,fileunit,&
         trim(prefix)//"%L1BPP_DSD",error_flag)
    if (error_flag .ne. no_error) return
    call AsciiWrite_DSD(AUX_MRC_SPH%SATCHAR_DSD,fileunit,&
         trim(prefix)//"%SATCHAR_DSD",error_flag)
    if (error_flag .ne. no_error) return
    call AsciiWrite_DSD(AUX_MRC_SPH%ORBSC_DSD,fileunit,&
         trim(prefix)//"%ORBSC_DSD",error_flag)
    if (error_flag .ne. no_error) return
    call AsciiWrite_DSD(AUX_MRC_SPH%DEM_DSD,fileunit,&
         trim(prefix)//"%DEM_DSD",error_flag)
    if (error_flag .ne. no_error) return
    call AsciiWrite_DSD(AUX_MRC_SPH%GEOID_DSD,fileunit,&
         trim(prefix)//"%GEOID_DSD",error_flag)
    if (error_flag .ne. no_error) return
    call AsciiWrite_DSD(AUX_MRC_SPH%RDB_DSD,fileunit,&
         trim(prefix)//"%RDB_DSD",error_flag)
    if (error_flag .ne. no_error) return
    call AsciiWrite_DSD(AUX_MRC_SPH%DCMZ_DSD,fileunit,&
         trim(prefix)//"%DCMZ_DSD",error_flag)
    if (error_flag .ne. no_error) return

    return

999 call logmsg(log_error,"error writing to ascii output file")
    error_flag = error_writing_file
    
    return
    
  end subroutine AsciiWrite_AUX_MRC_SPH
    !  #]
  subroutine Print_AUX_MRC_SPH(AUX_MRC_SPH,prefix,error_flag)
    !  #[
    TYPE(AUX_MRC_SPH_type), pointer     :: AUX_MRC_SPH
    character(len=*),       intent(in)  :: prefix
    integer,                intent(out) :: error_flag

    call AsciiWrite_AUX_MRC_SPH(AUX_MRC_SPH,fileunit_stdout,prefix,error_flag)

  end subroutine Print_AUX_MRC_SPH
    !  #]
  subroutine Delete_AUX_MRC_SPH(AUX_MRC_SPH)
    !  #[
    TYPE(AUX_MRC_SPH_type), pointer :: AUX_MRC_SPH

    IF (associated(AUX_MRC_SPH%MRC_DSD)) &
         deallocate(AUX_MRC_SPH%MRC_DSD)
    IF (associated(AUX_MRC_SPH%L1A_DSD)) &
         deallocate(AUX_MRC_SPH%L1A_DSD)
    IF (associated(AUX_MRC_SPH%L1BPP_DSD)) &
         deallocate(AUX_MRC_SPH%L1BPP_DSD)
    IF (associated(AUX_MRC_SPH%SATCHAR_DSD)) &
         deallocate(AUX_MRC_SPH%SATCHAR_DSD)
    IF (associated(AUX_MRC_SPH%ORBSC_DSD)) &
         deallocate(AUX_MRC_SPH%ORBSC_DSD)
    IF (associated(AUX_MRC_SPH%DEM_DSD)) &
         deallocate(AUX_MRC_SPH%DEM_DSD)
    IF (associated(AUX_MRC_SPH%GEOID_DSD)) &
         deallocate(AUX_MRC_SPH%GEOID_DSD)
    IF (associated(AUX_MRC_SPH%RDB_DSD)) &
         deallocate(AUX_MRC_SPH%RDB_DSD)
    IF (associated(AUX_MRC_SPH%DCMZ_DSD)) &
         deallocate(AUX_MRC_SPH%DCMZ_DSD)
    
  end subroutine Delete_AUX_MRC_SPH
    !  #]
  subroutine Get_AUX_MRC_SPH_from_xml_tree(xml_tree, path_in, &
                                           AUX_MRC_SPH, error_flag)
    !  #[
    TYPE(xml_node_type),    pointer     :: xml_tree    ! input
    character(len=*),       intent(in)  :: path_in     ! input
    TYPE(AUX_MRC_SPH_type), pointer     :: AUX_MRC_SPH ! result
    integer,                intent(out) :: error_flag  ! output

    ! local variables
    character(len=max_str_len) :: path
    character(len=max_str_len) :: text
    character(len=10)          :: expected_unit
    
    ! init
    error_flag = no_error

    IF (.not. associated(AUX_MRC_SPH)) THEN
       call logmsg(log_error, "ERROR in Get_AUX_MRC_SPH_from_xml_tree(): "//&
            "the pointer AUX_MRC_SPH seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    IF (.not. associated(xml_tree)) THEN
       print *,"ERROR in Get_AUX_MRC_SPH_from_xml_tree():"
       print *,"the pointer xml_tree seems not associated !!!"
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the AUX_MRC_SPH XML elements
    !------------------------------

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Sph_Descriptor"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%SPH_Descriptor = &
         check_length_xml_item(text,path,maxlen_SPH_Descriptor,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Observations"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Total_Num_of_Observations = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Measurements"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Total_Num_of_Measurements = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Reference_Pulses"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Total_Num_of_Reference_Pulses = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Base_Laser_Frequency"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Base_Laser_Frequency = &
         check_length_xml_item(text,path,maxlen_FAdoxy,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    ! check the unit                                                            
    expected_unit = 'GHz'
    call Check_Unit_from_xml_tree(xml_tree,path,&
                                  expected_unit, error_flag)
    IF (error_flag .ne. no_error) return

    ! Spare_1

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_of_Mie_Observations_Used"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Num_of_Mie_Observations_Used = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_of_Rayleigh_Observations_Used"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Num_of_Rayl_Observations_Used = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_of_Mie_Measurements_Used"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Num_of_Mie_Measurements_Used = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_of_Rayleigh_Measurements_Used"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Num_of_Rayl_Measurements_Used = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_of_Mie_Reference_Pulses_Used"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Num_of_Mie_Ref_Pulses_Used = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_of_Rayleigh_Measurements_Used"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Num_of_Rayl_Ref_Pulses_Used = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_of_Valid_Mie_Calibration_Results"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Num_of_Valid_Mie_Cal_Results = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_of_Valid_Rayleigh_Calibration_Results"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Num_of_Valid_Rayl_Cal_Results = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    ! Spare_2

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Measurement_Invalid"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Total_Num_of_Meas_Invalid = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Pulse_Validity_Status_Flag_False"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Total_Num_of_Pulses_InValid = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Sat_Not_on_Target_Measurements"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Total_Num_SatNotOnTarget_Meas = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Corrupt_Mie_Measurement_Bins"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Total_Num_Corrupt_Mie_Meas_Bins = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Corrupt_Rayleigh_Measurement_Bins"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Total_Num_Corrupt_Ray_Meas_Bins = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Corrupt_Mie_Reference_Pulses"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Total_Num_Corrupt_Mie_RefPulses = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Corrupt_Rayleigh_Reference_Pulses"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AUX_MRC_SPH%Total_Num_Corrupt_Ray_RefPulses = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AUX_MRC_SPH_from_xml_tree")

  end subroutine Get_AUX_MRC_SPH_from_xml_tree
    !  #]
  !---------------------------------
end module AUX_MRC_SPH
