module Read_AUX_MRC
  !  #[ Description:
  !
  ! a module to read the AUX_MRC_1B calibration file
  ! produced by the L1bP in IRC mode.
  !             
  ! created: 19-Jul-2016 by J. de Kloe, KNMI
  ! 
  ! Modifications:
  !   -
  !
  !  #]
  !  #[ Modules used:
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE FixedHeader, only: FH_type, Init_FH, Print_FH, get_FH_from_xml_tree, &
                         file_type_AUX_MRC
  USE MainProductHeader, only: MPH_type, Init_MPH, Print_MPH, &
                               Get_MPH_from_xml_tree
  USE cross_check_fh_mph, only: cross_check_fh_mph_datetimes
  
  USE AUX_MRC_SPH, only: Init_AUX_MRC_SPH, &
                         Get_AUX_MRC_SPH_from_xml_tree, &
                         Print_AUX_MRC_SPH, &
                         AsciiWrite_AUX_MRC_SPH

  USE AUX_MRC_DataStructure, only: Init_AUX_MRC_DataStructure, &
       AUX_MRC_DataType,  Get_AUX_MRC_DS_from_xmltree, Init_AUX_MRC_DS
  USE XML_module, only: xml_node_type, Init_XML, xml_load_file, &
                        xml_tree_print, delete_xml_tree,&
                        ee_root_name, ee_h_name, ee_vh_name, ee_sph_name, &
                        xml_tree_get_namespace, uri_ns_header, &
                        xml_tree_get_schema_version

!  USE EE_CFI_Datatypes, only: GetIntAuc, GetIntAus, IntAuc, IntAus, IntAs

  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,&
       log_error, log_science_warn
  USE ErrorHandler, only: no_error, error_xml, error_programming, &
                          error_opening_file, error_reading_file,&
                          error_allocate
  USE LunManager, only: get_lun, free_lun
  USE StringTools, only: Split_path_and_filename
  USE AeolusConstants, only: iodd_version_aux_mrc

  !  #]  
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! make all module contents private, unless explicitely stated otherwise
  private

  ! remember the initialisation state of the module
  logical, save :: module_is_initialised = .false.

  !  #]
  !  #[ Module interface
  public :: InitRead_AUX_MRC_fileModule, Read_AUX_MRC_file
  !  #]
contains
  !---------------------------------
  subroutine InitRead_AUX_MRC_fileModule(error_flag)
    !  #[
    integer,           intent(out) :: error_flag

    error_flag = no_error

    call Init_XML(error_flag)
    if (error_flag .ne. no_error) return

    module_is_initialised = .true.

  end subroutine InitRead_AUX_MRC_fileModule
    !  #]
  subroutine Read_AUX_MRC_file(AUX_MRC, filename, error_flag)
    !  #[
    type(AUX_MRC_DataType), intent(inout)  :: AUX_MRC
    character(len=*),       intent(in)     :: filename ! without extension
    integer,                intent(out)    :: error_flag

    ! local variables
    integer                      :: AllocStatus
    TYPE(xml_node_type), pointer :: xml_tree
    character(len=256)           :: filename_without_path, path
    character(len=256)           :: xml_namespace_aux_mrc
    character(len=256)           :: xml_namespace_uri
    character(len=256)           :: schemaversion
    character(len=256)           :: exp_schemaversion

    ! init
    error_flag = no_error

    IF (.not. module_is_initialised) THEN
       call logmsg(log_error,&
            "Error in Read_AUX_MRC(): "//&
            "the Read_AUX_MRC module must be initialised"//&
            "before use ...")
       error_flag = error_programming
       return
    END IF
    
    nullify(xml_tree)
    call xml_load_file(filename, xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    ! define which xml namespace should be present
    !example: xmlns="http://www.esa.int/schemas/ae/ALD_U_N_2B_01.01"
    !uri_ns_header    ! defined in xml_module
    !file_type_L2B_N  ! defined in FixedHeader
    !iodd_version_L2B ! defined in AeolusConstants

    xml_namespace_aux_mrc = trim(uri_ns_header)//trim(file_type_aux_mrc)
    exp_schemaversion = iodd_version_aux_mrc

    ! check whether this namespace is really present in the input file
    call xml_tree_get_namespace(xml_tree,xml_namespace_uri,error_flag)
    if (error_flag .ne. no_error) then
       call logmsg(log_error,"ERROR in Read_AUX_MRC: "//&
                   "could not find xmlns attribute in the root tag "//&
                   "of file: "//trim(filename))
       return
    end if

    ! check whether this namespace is what we expect
    if (trim(xml_namespace_aux_mrc) .ne. trim(xml_namespace_uri)) then
       error_flag = error_reading_file
       call logmsg(log_error,"ERROR in Read_AUX_MRC: "//&
            "expected an xmlns attribute with content: "//&
            trim(xml_namespace_aux_mrc)//", but found an "//&
            "xmlns attribute with content: "//&
            trim(xml_namespace_uri)//". This input file is "//&
            "not compatible with the current software!")
       return
    end if

    ! retrieve the schemaversion attribute
    call xml_tree_get_schema_version(xml_tree, schemaversion, error_flag)
    if (error_flag .ne. no_error) then
       call logmsg(log_error,"ERROR in Read_AUX_MRC: "//&
                   "could not find schemaversion attribute in the root tag "//&
                   "of file: "//trim(filename))
       return
    end if

    ! check whether the schemaversion is what we expect
    if (trim(schemaversion) .ne. trim(exp_schemaversion)) then
       call logmsg(log_warn,"WARNING in Read_AUX_MRC: "//&
                   "expected a schemaversion attribute with content: "//&
                   trim(exp_schemaversion)//", but found a "//&
                   "schemaversion attribute with content: "//&
                   trim(schemaversion)//". This input file may "//&
                   "not be compatible with the current software!")
    end if
    
    call logmsg(log_debug,"Read_AUX_MRC: the xml file was "//&
                          "successfully read")

    !------------------------------
    ! allocate memory to hold the FH, MPH and SPH elements
    !------------------------------
    allocate(AUX_MRC%FH, AUX_MRC%MPH, AUX_MRC%SPH,&
             AUX_MRC%AUX_MRC_DS, STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error,&
                   "Allocation failure in subroutine Read_AUX_MRC")
       error_flag = error_allocate
       return
    END IF

    call Init_FH(AUX_MRC%FH,error_flag)
    IF (error_flag .ne. no_error) return

    call Init_MPH(AUX_MRC%MPH,error_flag)
    IF (error_flag .ne. no_error) return

    call Init_AUX_MRC_SPH(AUX_MRC%SPH,error_flag)
    IF (error_flag .ne. no_error) return

    call Init_AUX_MRC_DS(AUX_MRC%AUX_MRC_DS)
    IF (error_flag .ne. no_error) return

    !------------------------------
    ! copying the FH XML elements
    !------------------------------
    call logmsg(log_info, "copying items to the FH datastructure")
    path = "/"//ee_root_name//"/"//ee_h_name
    call Get_FH_from_xml_tree(xml_tree, path, AUX_MRC%FH, error_flag)
    IF (error_flag .ne. no_error) return

    call Split_path_and_filename(filename, path, filename_without_path)

    ! check if: FH%File_Name .eq. filename
    IF (trim(AUX_MRC%FH%File_Name)//".EEF" .ne. filename_without_path) THEN
       call logmsg(log_warn,"inconsistent name of AUX_MRC%FH%File_Name:"//&
            " in Read_AUX_MRC: current filename = "//&
            trim(filename_without_path)//&
            " but inside the FixedHeader the File_Name field holds: "//&
            trim(AUX_MRC%FH%File_Name)//" [without .EEF extention]"//&
            " maybe the current file was renamed ???")
    END IF

    !------------------------------
    ! copying the MPH XML elements
    !------------------------------
    call logmsg(log_info, "copying items to the MPH datastructure")
    path = "/"//ee_root_name//"/"//ee_h_name
    call Get_MPH_from_xml_tree(xml_tree, path, AUX_MRC%MPH, error_flag)
    IF (error_flag .ne. no_error) return

    call cross_check_fh_mph_datetimes(AUX_MRC%FH, AUX_MRC%MPH, &
                                      filename, error_flag)
    IF (error_flag .ne. no_error) return
    
    !------------------------------
    ! copying the SPH XML elements (with DSD's)
    !------------------------------
    call logmsg(log_info,"copying items to the SPH datastructure")

    path = "/"//ee_root_name//"/"//ee_h_name
    call Get_AUX_MRC_SPH_from_xml_tree(xml_tree, path, AUX_MRC%SPH, error_flag)
    IF (error_flag .ne. no_error) return

    !------------------------------
    ! copying the AUX_MRC_DS XML elements
    !------------------------------
    call logmsg(log_progress,"copying xml items to the Data datastructure")
    path = "/"//ee_root_name//"/"//"Data_Block/Auxiliary_Calibration_MRC/"//&
         "List_of_Data_Set_Records/Data_Set_Record[1]"
    call Get_AUX_MRC_DS_from_xmltree(xml_tree, path,&
                                     AUX_MRC%AUX_MRC_DS, error_flag)
    IF (error_flag .ne. no_error) return

    !------------------------------
    ! done                         
    !------------------------------

    ! deallocating xml items
    call delete_xml_tree(xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Read_AUX_MRC_file
    !  #]
  !---------------------------------
end module Read_AUX_MRC
