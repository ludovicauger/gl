module ReadAuxClimData
  !  #[ Description:
  !
  !     a module to read the 2 files describing the Auxiliary
  !     climatology look-up table of the Aeolus instrument
  !
  ! created:     11-Jun-2008 by J. de Kloe
  ! 
  ! History:
  ! 11-Jun-2008 J. de Kloe  initial version
  ! 27-Feb-2012 J. de Kloe  remove an unused parameter
  ! 27-Nov-2012 J. de Kloe  remove no longer needed init_KVT_module routine
  ! 27-Feb-2014 J. de Kloe  adapt to changes in DirectBinary module
  ! 04-Mar-2014 J. de Kloe  buffering is now default, so remove explicit
  !                         buffering switches
  ! 04-Dec-2014 J. de Kloe  split schema namespace and version
  !                         as required by AE-IPF-191
  ! 08-Jul-2015 J. de Kloe  add cross_check_fh_mph_datetimes
  ! 19-Nov-2015 J. de Kloe  change log levels as suggested by PDGS
  !
  !  #]
  !  #[ Modules used:
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE AuxClim_DataStructure, only: AuxClim_DataType, &
                                   GetByteSize_AuxClimDataStr_KVT, &
                                   GetByteSize_AuxClim_DS, &
                                   Read_AuxClim_DataStructure
  USE FixedHeader, only: Init_FH, Get_FH_from_xml_tree, &
                         file_type_AuxClim
  USE MainProductHeader, only: Init_MPH, Get_MPH_from_xml_tree
  USE cross_check_fh_mph, only: cross_check_fh_mph_datetimes

  USE AuxClim_SPH, only: Get_AuxClim_SPH_from_xml_tree, Init_AuxClim_SPH
 
  USE XML_module, only: xml_node_type, Init_XML, xml_load_file, &
                        delete_xml_tree, xml_tree_get_schema_version, &
                        xml_tree_get_namespace, uri_ns_header, ee_h_name
  USE KVT_module, only: max_str_len
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module , &
                            OpenDirectBinaryFile, CloseDirectBinaryFile, &
                            BigEndian, DirectBinaryIO_fileunit_type

  ! support modules
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE ErrorHandler, only: no_error, error_xml, error_programming, &
                          error_allocate, error_writing_file , &
                          error_reading_file
  USE LunManager, only: get_lun, free_lun
  USE Compiler_Features, only: newline
  USE EE_CFI_Datatypes, only: FAdoxy, IntAd, IntAl, DateTimeType
  USE AeolusConstants, only: software_version_L2BP => software_version, &
                             iodd_version_AuxClim, Ref_Doc_AuxCLM
  !  #]  
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! make all module contents public, unless explicitely stated otherwise
  public

  ! remember the initialisation state of the module
  logical, private, save :: module_is_initialised = .false.

  !  #]
  !  #[ Module interface
  !private :: 
  !  #]
contains
  !---------------------------------
  subroutine InitReadAuxClimFileModule(error_flag)
    !  #[
    integer,           intent(out) :: error_flag

    error_flag = no_error

    call Init_DirectBinaryIO_module(FileByteOrder=BigEndian,&
                                    error_flag=error_flag)
    if (error_flag .ne. no_error) return

    call Init_XML(error_flag)
    if (error_flag .ne. no_error) return

    module_is_initialised = .true.

  end subroutine InitReadAuxClimFileModule
    !  #]
  subroutine ReadAuxClimFile(AuxClim, filename, error_flag)
    !  #[
    type(AuxClim_DataType), intent(inout) :: AuxClim
    character(len=*),       intent(in)    :: filename ! without extension
    integer,                intent(out)   :: error_flag

    ! local variables
    character(len=256) :: filename_hdr
    character(len=256) :: filename_dbl
    character(len=256) :: path
    character(len=256) :: xml_namespace_CLM
    character(len=256) :: xml_namespace_uri
    integer            :: AllocStatus
    character(len=256) :: schemaversion
    character(len=256) :: exp_schemaversion
    
    ! general xml items
    TYPE(xml_node_type), pointer :: xml_tree

    ! init
    error_flag = no_error

    ! check if we have a FH
    IF (associated(AuxClim%FH)) THEN
       call logmsg(log_error,"ERROR in ReadAuxClimFile(): "//&
                   "the AuxClim%FH pointer seems associated !!!! "//&
                   "It should be nullified before reading a datafile ....")
       error_flag = error_programming
       return
    END IF

    ! check if we have a MPH
    IF (associated(AuxClim%MPH)) THEN
       call logmsg(log_error,"ERROR in ReadAuxClimFile(): "//&
                   "the AuxClim%MPH pointer seems associated !!!! "//&
                   "It should be nullified before reading a datafile ....")
       error_flag = error_programming
       return
    END IF

    ! check if we have a SPH
    IF (associated(AuxClim%SPH)) THEN
       call logmsg(log_error,"ERROR in ReadAuxClimFile(): "//&
                   "the AuxClim%SPH pointer seems associated !!!! "//&
                   "It should be nullified before reading a datafile ....")
       error_flag = error_programming
       return
    END IF

    ! construct the filenames to be used by adding the extensions
    filename_hdr = trim(filename)//".HDR"
    filename_dbl = trim(filename)//".DBL"

    IF (.not. module_is_initialised) THEN
       call logmsg(log_error,"ERROR in subroutine ReadAuxClimFile: "//&
            "the ReadAuxClimData module should be initialised before use !")
       error_flag = error_programming
       return
    END IF

    call logmsg(log_progress, "Reading AuxClim input file: "//trim(filename))

    ! allocate a datastructure to hold the xml data
    ! get a pointer to it, and fill it with the xml root tag pair:
    ! <Earth_Explorer_File><\Earth_Explorer_File>

    ! allocate and init the datastructure
    nullify(xml_tree)

    call xml_load_file(filename_hdr, xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    ! define which xml namespace should be present in the file
    !example: xmlns="http://www.esa.int/schemas/ae/AUX_CLM_L2_01.01"
    !uri_ns_header       ! defined in xml_module
    !file_type_AuxClim   ! defined in FixedHeader
    !iodd_version_AuxCLM ! defined in AeolusConstants
    xml_namespace_CLM = trim(uri_ns_header)//trim(file_type_AuxClim)
    exp_schemaversion = iodd_version_AuxClim

    ! retrieve the namespace attribute
    call xml_tree_get_namespace(xml_tree,xml_namespace_uri,error_flag)
    if (error_flag .ne. no_error) then
       call logmsg(log_error,"ERROR in ReadAuxClimFile: "//&
                   "could not find xmlns attribute in the root tag "//&
                   "of file: "//trim(filename_hdr))
       return
    end if

    ! check whether this namespace is what we expect
    if (trim(xml_namespace_CLM) .ne. trim(xml_namespace_uri)) then
       error_flag = error_reading_file
       call logmsg(log_error,"ERROR in ReadAuxClimFile: "//&
                   "expected an xmlns attribute with content: "//&
                   trim(xml_namespace_CLM)//", but found an "//&
                   "xmlns attribute with content: "//&
                   trim(xml_namespace_uri)//". This input file is "//&
                   "not compatible with the current software!")
       return
    end if

    ! retrieve the schemaversion attribute
    call xml_tree_get_schema_version(xml_tree, schemaversion, error_flag)
    if (error_flag .ne. no_error) then
       call logmsg(log_error, "ERROR in ReadAuxClimFile: "//&
                   "could not find schemaversion attribute in the root tag "//&
                   "of file: "//trim(filename_hdr))
       error_flag = error_reading_file
       return
    end if
    
    ! check whether the schemaversion is what we expect
    if (trim(schemaversion) .ne. trim(exp_schemaversion)) then
       call logmsg(log_warn,"WARNING in ReadAuxClimFile: "//&
                   "expected a schemaversion attribute with content: "//&
                   trim(exp_schemaversion)//", but found a "//&
                   "schemaversion attribute with content: "//&
                   trim(schemaversion)//". This input file may "//&
                   "not be compatible with the current software!")
    end if
    

    call logmsg(log_progress, "ReadAuxClimFile: the xml file was "//&
                "successfully read")
    
    allocate(AuxClim%FH, AuxClim%MPH, AuxClim%SPH, STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error,"Allocation failure in subroutine ReadAuxClimFile")
       error_flag = error_allocate
       return
    END IF

    call Init_FH(AuxClim%FH,error_flag)
    IF (error_flag .ne. no_error) return
    call Init_MPH(AuxClim%MPH,error_flag)
    IF (error_flag .ne. no_error) return
    call Init_AuxClim_SPH(AuxClim%SPH,error_flag)
    IF (error_flag .ne. no_error) return
    
    path = "/"//ee_h_name
    call Get_FH_from_xml_tree(xml_tree, path, AuxClim%FH, error_flag)
    IF (error_flag .ne. no_error) return

    call Get_MPH_from_xml_tree(xml_tree, path, AuxClim%MPH, error_flag)
    IF (error_flag .ne. no_error) return

    call cross_check_fh_mph_datetimes(AuxClim%FH, AuxClim%MPH, &
                                      filename_hdr, error_flag)
    IF (error_flag .ne. no_error) return
   
    
    call Get_AuxClim_SPH_from_xml_tree(xml_tree, path, AuxClim%SPH, error_flag)
    IF (error_flag .ne. no_error) return

    call delete_xml_tree(xml_tree,error_flag)
    IF (error_flag .ne. no_error) return

    ! Read the DBL file including MPH, SPH, and data
    call ReadAuxClimFromBinaryFile(AuxClim,filename_dbl,error_flag)
    call logmsg(log_progress, "done reading AuxClim input file")

  end subroutine ReadAuxClimFile
    !  #]
  !---------------------------------
  subroutine ReadAuxClimFromBinaryFile(AuxClim,filename_dbl,error_flag)
    !  #[
    type(AuxCLim_DataType), intent(inout) :: AuxCLim
    integer,                intent(out)   :: error_flag
    character(len=256),     intent(in)    :: filename_dbl

    ! local variables
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit
    integer :: save_error_flag

    error_flag = no_error

    ! debug print
    call logmsg(log_debug,"ReadAuxClimFromBinaryFile: "//&
                "reading AuxClim data from binary file:"//trim(filename_dbl))

    call OpenDirectBinaryFile(filename_dbl,"read",fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call Read_AuxClim_DataStructure(fileunit,AuxClim,error_flag)
    IF (error_flag .ne. no_error) goto 999

    !------------------------------
    ! done
    !------------------------------
    call CloseDirectBinaryFile(fileunit, error_flag)
    IF (error_flag .ne. no_error) return

    return

999 call logmsg(log_error,"ABORTING subroutine ReadAuxCLimFromBinaryFile")
    ! save the reported error, otherwise the call to CloseDirectBinaryFile
    ! will redefine its value
    save_error_flag = error_flag
    call CloseDirectBinaryFile(fileunit, error_flag)
    error_flag = save_error_flag
    return
    
  end subroutine ReadAuxClimFromBinaryFile
    !  #]  
  !---------------------------------
end module ReadAuxClimData
