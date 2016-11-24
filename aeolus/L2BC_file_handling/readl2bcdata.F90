module ReadL2BCdata
  !  #[ Description:
  !
  !     a module to read the 2 files describing the L2BC product
  !     of the Aeolus instrument
  !
  !     Remark: although not needed for the actual L2B-processor,
  !             this reading module is implemented anyway because:
  !             -we need to check if we write L2BC files correctly
  !             -we will need it for constructing a L2B=>BUFR conversion tool 
  !             -
  !             -
  !             
  ! created:     02-Aug-2005 by J. de Kloe, KNMI
  ! 
  ! Modifications:
  !   02-Mar-2006 J. de Kloe  adapted to changes in the XML_module
  !   29-Mar-2006 J. de Kloe  completed reading PCD ADS
  !   30-Mar-2006 J. de Kloe  added reading Mie MDS and Rayleigh MDS
  !   12-May-2006 D. Tan      Null use of ParKind1 module
  !   31-Jul-2006 J. de Kloe  renamed set_file_pointer to SetFilePointer
  !   17-Aug-2006 P. Poli     Removed obsolete variables
  !   15-Nov-2006 J. de Kloe  reintroduced the ReadL2Bfile_DBL routine
  !                           originally written for the L2BtoTXT
  !                           branch of 15-Mar-2006 
  !                           (SPH and Geoloc only for now)
  !   30-Nov-2006 D. Tan      Fix typos.
  !   23-Feb-2007 J. de Kloe  reintroduced reading of Mie_MDS and Rayleigh_MDS
  !                           from the L2BtoTXT branch of 15-Mar-2006 
  !   15-Mar-2007 J. de Kloe  added l2b_pcd and all l2c datasets
  !   07-Jun-2007 J. de Kloe  adapted to changed xml interface
  !   03-Sep-2007 P. Poli     modifed ReadL2BCfile to allow using L2BC header
  !                           information from another datastructure
  !   04-Sep-2007 P. Poli     change L2BC_DataType to L2BC_BRC_DataType 
  !                           and L2BC_HDR_DataType
  !   10-Oct-2007 J. de Kloe  added a missing nullify()
  !   12-Nov-2007 J. de Kloe  added check for xmlns attribute in xml file
  !   16-Jan-2008 J. de Kloe  phase out integer kind i_
  !   21-Jan-2008 J. de Kloe  added (temporary) workaround switch in the
  !                           call to Read_MPH_from_KVT
  !   21-Feb-2008 J. de Kloe  removed the workaround again since it was
  !                           caused by a misunderstanding on L1B side
  !   12-Mar-2008 J. de Kloe  adapted to changed interface of DirectBinaryIO
  !   30-Nov-2006 D. Tan      Two typos (one bugfix, one printing)
  !   25-Jun-2010 J. de Kloe  changed print statements into logmsg calls,
  !                           phase out Verbosity switch
  !   27-May-2011 J. de Kloe  remove unused N_Meas fields from the L2C datasets
  !   01-Sep-2011 J. de Kloe  more consistent use of N_range_gates constant
  !   14-Sep-2011 J. de Kloe  adapted to changed interfaces
  !   24-Nov-2011 J. de Kloe  adapted to l2b_pcd changes
  !   29-Feb-2012 J. de Kloe  adapted to reorganised L2B format
  !   08-Mar-2012 J. de Kloe  adapted to l2b_meas_pcd changes
  !   15-Mar-2012 J. de Kloe  added Mie/Rayleigh grouping datasets
  !   30-Nov-2011 M. Rennie   Added CloseReadL2BCfileModule
  !   10-May-2012 J. de Kloe  adapt to changed interfaces
  !   27-Nov-2012 J. de Kloe  remove no longer needed init_KVT_module routine
  !   27-Feb-2014 J. de Kloe  adapt to changes in DirectBinary module
  !   03-Mar-2014 J. de Kloe  move to buffering file IO for binary files
  !   02-Dec-2014 J. de Kloe  split schema namespace and version
  !                           as required by AE-IPF-191
  !   05-Mar-2015 J. de Kloe  bug fix in error_flag handling
  !   08-Jul-2015 J. de Kloe  add cross_check_fh_mph_datetimes
  !   19-Nov-2015 J. de Kloe  change log levels as suggested by PDGS
  !   12-Jul-2016 M. Rennie   Change NumMeasurements to IntAul
  !
  !  #]
  !  #[ Modules used:

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE FixedHeader, only: FH_type, Init_FH, Print_FH, get_fh_from_xml_tree, &
                         file_type_L2B_N, file_type_L2C_N
  USE MainProductHeader, only: Print_MPH, &
                               Get_MPH_from_xml_tree, Read_MPH_from_KVT
  USE cross_check_fh_mph, only: cross_check_fh_mph_datetimes
  USE DataSetDescriptor, only: verify_dataset_nbytes, seek_dataset ! Print_DSD
  USE L2BC_DataStructure, only: L2BC_HDR_DataType, L2BC_BRC_DataType
  USE L2BC_SPH, only: Init_L2BC_SPH, Get_L2BC_SPH_from_xml_tree, &
       Print_L2BC_SPH, Read_L2BC_SPH_from_KVT, &
       Get_NumMeasurements, &
       Get_NumMieGroups, Get_NumRayleighGroups, &
       Get_NumMieWindResults, Get_NumRayleighWindResults, &
       Get_NumMieProfiles, Get_NumRayleighProfiles, Get_NumAMDprofiles
  USE L2BC_DS_Settings, only: set_L2BC_string
  USE L2B_Meas_Map_ADS, only: Read_L2B_Meas_Map_ADS, Init_L2B_Meas_Map_ADS, &
       Get_ByteSize_L2B_Meas_Map_ADS
  USE L2B_Grouping_ADS, only: Read_L2B_Grouping_ADS, Init_L2B_Grouping_ADS, &
       Get_ByteSize_L2B_Grouping_ADS
  USE L2B_Geoloc_ADS, only: Read_L2B_Geoloc_ADS, GetByteSize_L2B_Geoloc_ADS, &
                            Init_L2B_Geoloc_ADS
  USE L2B_AMD_PCD_ADS, only: Read_L2B_AMD_PCD_ADS, &
       GetByteSize_L2B_AMD_PCD_ADS, Init_L2B_AMD_PCD_ADS
  USE L2B_Meas_PCD_ADS, only: Read_L2B_Meas_PCD_ADS, &
       GetByteSize_L2B_Meas_PCD_ADS, Init_L2B_Meas_PCD_ADS
  USE L2B_Mie_Wind_PCD_ADS, only: Read_L2B_Mie_Wind_PCD_ADS, &
       GetByteSize_L2B_MieWind_PCD_ADS, Init_L2B_Mie_Wind_PCD_ADS
  USE L2B_Rayleigh_Wind_PCD_ADS, only: Read_L2B_Rayleigh_Wind_PCD_ADS, &
       GetByteSize_L2BRaylWind_PCDADS, Init_L2B_Rayleigh_Wind_PCD_ADS
  USE L2B_Mie_MDS, only: Read_L2B_Mie_MDS, Get_ByteSize_L2B_Mie_MDS, &
                         Init_L2B_Mie_MDS
  USE L2B_Rayleigh_MDS, only: Read_L2B_Rayleigh_MDS, &
                              Get_ByteSize_L2B_Rayleigh_MDS, &
                              Init_L2B_Rayleigh_MDS
  USE L2B_Wind_Profiles_MDS, only: Init_L2B_Wind_Profile_MDS, &
       GetByteSize_L2B_WindProfile_MDS, Read_L2B_Wind_Profile_MDS
  USE L2C_Mie_AssimPCD_ADS, only: Init_L2C_Mie_AssimPCD_ADS, &
       GetByteSize_L2C_Mie_AssPCD_ADS, Read_L2C_Mie_AssimPCD_ADS
  USE L2C_Rayleigh_AssimPCD_ADS, only: Init_L2C_Rayleigh_AssimPCD_ADS, &
       GetByteSize_L2C_RaylAssPCD_ADS, Read_L2C_Rayleigh_AssimPCD_ADS
  USE L2C_MieVec_MDS, only: Init_L2C_MieVec_MDS, &
                            Get_ByteSize_L2C_MieVec_MDS, &
                            Read_L2C_MieVec_MDS
  USE L2C_RayleighVec_MDS, only: Init_L2C_RayleighVec_MDS, &
                                 Get_ByteSize_L2C_RaylVec_MDS, &
                                 Read_L2C_RayleighVec_MDS

  USE XML_module, only: xml_node_type, Init_XML, xml_load_file, &
                        xml_tree_print, delete_xml_tree, ee_h_name, &
                        uri_ns_header, xml_tree_get_namespace, &
                        xml_tree_get_schema_version

  USE KVT_module, only: max_str_len
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module, BigEndian, &
                            OpenDirectBinaryFile, CloseDirectBinaryFile,&
                            SetFilePointer, DirectBinaryIO_fileunit_type, &
                            GetFilePointer
  USE EE_CFI_Datatypes, only: IntAuc, IntAus, IntAs, IntAd, IntAul, &
                              GetIntAuc, GetIntAus
  USE Logging, only: logmsg, & ! for debugging only: init_logging, 
                     log_debug,log_info,log_progress,log_warn,log_error
  USE ErrorHandler, only: no_error, error_xml, error_programming, &
                          error_opening_file, error_reading_file,&
                          error_allocate
  USE LunManager, only: get_lun, free_lun
  USE AeolusConstants, only: iodd_version_L2B_N, iodd_version_L2C_N, &
                             N_Range_Gates
!  USE c_support, only: get_filesize
  USE StringTools, only: Split_path_and_filename
  USE numerics, only: i8_
  !  #]  
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! make all module contents private, unless explicitely stated otherwise
  private

  ! remember the initialisation state of the module
  logical, save :: module_is_initialised = .false.

  !  #]
  !  #[ Module interface
  public :: ReadL2BCfile, InitReadL2BCfileModule
  !  #]
contains
  !---------------------------------
  subroutine InitReadL2BCfileModule(error_flag)
    !  #[
    integer,           intent(out) :: error_flag

    error_flag = no_error

    call Init_DirectBinaryIO_module(FileByteOrder=BigEndian,&
                                    error_flag=error_flag)
    if (error_flag .ne. no_error) return

    call Init_XML(error_flag)
    if (error_flag .ne. no_error) return

    module_is_initialised = .true.

  end subroutine InitReadL2BCfileModule

    !  #]
  subroutine ReadL2BCfile(L2BC_Headers, filename, error_flag, &
       L2BC, L2C_flag,&
       ReadAll, ReadHeaders, &
       ReadMeasMap, ReadMieGrouping, ReadRayleighGrouping, &
       ReadMieGeoloc, ReadRayleighGeoloc, &
       ReadAMDPCD, ReadMeasPCD, ReadMieWindPCD, ReadRayleighWindPCD, &
       ReadMieWind, ReadRayleighWind,&
       ReadMieWindProfile, ReadRayleighWindProfile, &
       ReadMieAssimPCD, ReadRayleighAssimPCD, &
       ReadMieVecWind, ReadRaylVecWind)
    !  #[
    type(L2BC_HDR_DataType), &
                       intent(inout) :: L2BC_Headers
    character(len=*),  intent(in)    :: filename ! without extension
    integer,           intent(out)   :: error_flag
    type(L2BC_BRC_DataType), &
             optional, intent(inout) :: L2BC
    logical, optional, intent(in)    :: L2C_flag
    logical, optional, intent(in)    :: ReadAll ! headers and datasets
    logical, optional, intent(in)    :: ReadHeaders
    logical, optional, intent(in)    :: ReadMeasMap
    logical, optional, intent(in)    :: ReadMieGrouping
    logical, optional, intent(in)    :: ReadRayleighGrouping
    logical, optional, intent(in)    :: ReadMieGeoloc
    logical, optional, intent(in)    :: ReadRayleighGeoloc
    logical, optional, intent(in)    :: ReadAMDPCD
    logical, optional, intent(in)    :: ReadMeasPCD
    logical, optional, intent(in)    :: ReadMieWindPCD
    logical, optional, intent(in)    :: ReadRayleighWindPCD
    logical, optional, intent(in)    :: ReadMieWind
    logical, optional, intent(in)    :: ReadRayleighWind
    logical, optional, intent(in)    :: ReadMieWindProfile
    logical, optional, intent(in)    :: ReadRayleighWindProfile
    logical, optional, intent(in)    :: ReadMieAssimPCD      ! L2C only
    logical, optional, intent(in)    :: ReadRayleighAssimPCD ! L2C only
    logical, optional, intent(in)    :: ReadMieVecWind       ! L2C only
    logical, optional, intent(in)    :: ReadRaylVecWind      ! L2C only
 
    ! local variables
    character(len=max_str_len) :: filename_hdr
    character(len=max_str_len) :: filename_dbl
    character(len=max_str_len) :: l2b_file_path
    character(len=max_str_len) :: l2b_file_bare_name
    logical                    :: do_ReadHeaders
    logical                    :: L2C_flag_local
    character(len=3)           :: L2BC_string

    ! init
    error_flag = no_error

    IF (.not. module_is_initialised) THEN
       call logmsg(log_error,"Error in ReadL2BCfile: "//&
            "the ReadL2BCdata module must be initialised before use !")
       error_flag = error_programming
       return
    END IF

    ! for debugging only (its better to do this in the test program!)
    ! call Init_Logging(Stdout_Log_Level_txt="DEBUG",&
    !                   Stderr_Log_Level_txt="NOOP",&
    !                   error_flag=error_flag)

    filename_hdr = trim(filename)//".HDR"
    filename_dbl = trim(filename)//".DBL"

    L2C_flag_local=.false.
    IF (present(L2C_flag)) L2C_flag_local=L2C_flag
    L2BC_string=set_L2BC_string(L2C_flag_local)
    
    do_ReadHeaders = .false.
    IF (present(ReadHeaders)) do_ReadHeaders = ReadHeaders
    IF (present(ReadAll)) THEN
       IF (ReadAll) do_ReadHeaders = .true.
    END IF
    
    IF (do_ReadHeaders) THEN
       call logmsg(log_debug,"Starting ReadL2BCfile_HDR")

       ! needs to be called just once per set of HDR/DBL files
       call ReadL2BCfile_HDR(L2BC_Headers, filename_hdr, &
                             L2C_flag_local, error_flag)
       IF (error_flag .ne. no_error) return

       ! sanity check on the filename
       call Split_path_and_filename(path_and_filename=filename,&
                                    path=l2b_file_path,&
                                    filename=l2b_file_bare_name)
       IF (trim(L2BC_Headers%FH%File_Name) .ne. trim(l2b_file_bare_name)) THEN
          call logmsg(log_warn,"Warning in ReadL2BCfile: "//&
               trim(L2BC_string)//" filename "//&
               "differs from the name specified in the Fixed Header."//&
               "Possibly this file was renamed?")
       END IF
    END IF

    call logmsg(log_debug,"Starting ReadL2BCfile_DBL")

    ! needs to be called for every BRC present in a set of HDR/DBL files
    call ReadL2BCfile_DBL(L2BC_Headers, filename_dbl, L2C_flag_local, &
         error_flag, &
         L2BC, &
         ReadAll, ReadHeaders, &
         ReadMeasMap, ReadMieGrouping, ReadRayleighGrouping, &
         ReadMieGeoloc, ReadRayleighGeoloc, &
         ReadAMDPCD, ReadMeasPCD, ReadMieWindPCD, ReadRayleighWindPCD, &
         ReadMieWind, ReadRayleighWind,&
         ReadMieWindProfile, ReadRayleighWindProfile, &
         ReadMieAssimPCD, ReadRayleighAssimPCD, &
         ReadMieVecWind, ReadRaylVecWind)
    IF (error_flag .ne. no_error) return

    return

  end subroutine ReadL2BCfile
    !  #]
  subroutine ReadL2BCfile_HDR(L2BC_Headers, filename_hdr, L2C_flag, error_flag)
    !  #[ read all XML values

    type(L2BC_HDR_DataType), intent(inout) :: L2BC_Headers
    character(len=*),        intent(in)    :: filename_hdr
    logical,                 intent(in)    :: L2C_flag
    integer,                 intent(out)   :: error_flag

    ! local variables
    character(len=256)           :: path
    TYPE(xml_node_type), pointer :: xml_tree
    character(len=3)             :: L2BC_string
    character(len=256)           :: xml_namespace_L2BC
    character(len=256)           :: xml_namespace_uri
    character(len=256)           :: schemaversion
    character(len=256)           :: exp_schemaversion

    ! init
    error_flag = no_error
    L2BC_string=set_L2BC_string(L2C_flag)
    nullify(xml_tree)

    IF (.not. module_is_initialised) THEN
       call logmsg(log_error,"ERROR in ReadL2BCfile: "//&
            "the ReadL2BCdata module should be initialised before use !")
       error_flag = error_programming
       return
    END IF

    call logmsg(log_progress,"ReadL2BCfile_HDR: Reading "//trim(L2BC_string)//&
                          " header file...")

    call xml_load_file(filename_hdr, xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    ! define which xml namespace should be present
    !example: xmlns="http://www.esa.int/schemas/ae/ALD_U_N_2B_01.01"
    !uri_ns_header    ! defined in xml_module
    !file_type_L2B_N  ! defined in FixedHeader
    !iodd_version_L2B ! defined in AeolusConstants
    IF (L2C_flag) THEN
       xml_namespace_L2BC = trim(uri_ns_header)//trim(file_type_L2C_N)
       exp_schemaversion = iodd_version_L2C_N
    ELSE
       xml_namespace_L2BC = trim(uri_ns_header)//trim(file_type_L2B_N)
       exp_schemaversion = iodd_version_L2B_N
    END IF

    ! retrieve the namespace attribute
    xml_namespace_uri(:) = ' '
    call xml_tree_get_namespace(xml_tree,xml_namespace_uri,error_flag)
    if (error_flag .ne. no_error) then
       call logmsg(log_error,"ERROR in ReadL2BCfile_HDR: "//&
                   "could not find xmlns attribute in the root tag "//&
                   "of file: "//trim(filename_hdr))
       return
    end if

    ! check whether this namespace is what we expect
    if (trim(xml_namespace_L2BC) .ne. trim(xml_namespace_uri)) then
       error_flag = error_reading_file
       call logmsg(log_error,"ERROR in ReadL2BCfile_HDR: "//&
            "expected an xmlns attribute with content: "//&
            trim(xml_namespace_L2BC)//", but found an "//&
            "xmlns attribute with content: "//&
            trim(xml_namespace_uri)//". This input file is "//&
            "not compatible with the current software!")
       return
    end if

    ! retrieve the schemaversion attribute
    call xml_tree_get_schema_version(xml_tree, schemaversion, error_flag)
    if (error_flag .ne. no_error) then
       call logmsg(log_error,"ERROR in ReadL2BCfile_HDR: "//&
                   "could not find schemaversion attribute in the root tag "//&
                   "of file: "//trim(filename_hdr))
       return
    end if

    ! check whether the schemaversion is what we expect
    if (trim(schemaversion) .ne. trim(exp_schemaversion)) then
       call logmsg(log_warn,"WARNING in ReadL2BCfile_HDR: "//&
                   "expected a schemaversion attribute with content: "//&
                   trim(exp_schemaversion)//", but found a "//&
                   "schemaversion attribute with content: "//&
                   trim(schemaversion)//". This input file may "//&
                   "not be compatible with the current software!")
    end if

    call logmsg(log_progress,"ReadL2BCfile_HDR: the xml file was "//&
                          "successfully read")

    !------------------------------
    ! copying the FH XML elements
    !------------------------------
    call logmsg(log_info,"copying items to the FH datastructure")
    IF (.not. associated(L2BC_Headers%FH)) THEN
       call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
            "L2BC_Headers%FH seems not associated ! "//&
            "this should have been done in Init_L2BC_HDR_DataStructure")
       error_flag = error_programming
       return
    ENDIF
    path = "/"//ee_h_name
    call Get_FH_from_xml_tree(xml_tree, path, L2BC_Headers%FH, error_flag)
    IF (error_flag .ne. no_error) return

    !------------------------------
    ! copying the MPH XML elements
    !------------------------------
    call logmsg(log_info,"copying items to the MPH datastructure")

    IF (.not. associated(L2BC_Headers%MPH)) THEN
       call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
            "L2BC_Headers%MPH seems not associated ! "//&
            "this should have been done in Init_L2BC_HDR_DataStructure")
       error_flag = error_programming
       return
    ENDIF
    call Get_MPH_from_xml_tree(xml_tree, path, L2BC_Headers%MPH, error_flag)
    IF (error_flag .ne. no_error) return

    call cross_check_fh_mph_datetimes(L2BC_Headers%FH, L2BC_Headers%MPH, &
                                      filename_hdr, error_flag)
    IF (error_flag .ne. no_error) return

    
    !------------------------------
    ! copying the SPH XML elements (with DSD's)
    !------------------------------
    call logmsg(log_info,"copying items to the L2BC SPH datastructure")

    IF (.not. associated(L2BC_Headers%SPH)) THEN
       call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
            "L2BC_Headers%SPH seems not associated ! "//&
            "this should have been done in Init_L2BC_HDR_DataStructure")
       error_flag = error_programming
       return
    ENDIF
    call Get_L2BC_SPH_from_xml_tree(xml_tree, path, L2BC_Headers%SPH, &
                                    error_flag, L2C_flag)
    IF (error_flag .ne. no_error) return

    !------------------------------
    ! done                         
    !------------------------------

    call logmsg(log_debug,"deallocating xml tree")

    call delete_xml_tree(xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    call logmsg(log_progress,"done with reading "//&
         trim(L2BC_string)//" header file")

    return

  end subroutine ReadL2BCfile_HDR
    !  #]
  subroutine ReadL2BCfile_DBL(L2BC_Headers, filename_dbl, L2C_flag, &
       error_flag, L2BC, &
       ReadAll, ReadHeaders, &
       ReadMeasMap, ReadMieGrouping, ReadRayleighGrouping, &
       ReadMieGeoloc, ReadRayleighGeoloc, &
       ReadAMDPCD, ReadMeasPCD, ReadMieWindPCD, ReadRayleighWindPCD, &
       ReadMieWind, ReadRayleighWind,&
       ReadMieWindProfile, ReadRayleighWindProfile, &
       ReadMieAssimPCD, ReadRayleighAssimPCD, &
       ReadMieVecWind, ReadRaylVecWind)
    !  #[ read all SVT and binary values

    TYPE(L2BC_HDR_DataType), &
                       intent(inout) :: L2BC_Headers
    character(len=*),  intent(in)    :: filename_dbl
    logical,           intent(in)    :: L2C_flag
    integer,           intent(out)   :: error_flag
    TYPE(L2BC_BRC_DataType), &
             optional, intent(inout) :: L2BC
    logical, optional, intent(in)    :: ReadAll     ! headers and datasets
    logical, optional, intent(in)    :: ReadHeaders
    logical, optional, intent(in)    :: ReadMeasMap
    logical, optional, intent(in)    :: ReadMieGrouping
    logical, optional, intent(in)    :: ReadRayleighGrouping
    logical, optional, intent(in)    :: ReadMieGeoloc
    logical, optional, intent(in)    :: ReadRayleighGeoloc
    logical, optional, intent(in)    :: ReadAMDPCD
    logical, optional, intent(in)    :: ReadMeasPCD
    logical, optional, intent(in)    :: ReadMieWindPCD
    logical, optional, intent(in)    :: ReadRayleighWindPCD
    logical, optional, intent(in)    :: ReadMieWind
    logical, optional, intent(in)    :: ReadRayleighWind
    logical, optional, intent(in)    :: ReadMieWindProfile
    logical, optional, intent(in)    :: ReadRayleighWindProfile
    logical, optional, intent(in)    :: ReadMieAssimPCD      ! L2C only
    logical, optional, intent(in)    :: ReadRayleighAssimPCD ! L2C only
    logical, optional, intent(in)    :: ReadMieVecWind       ! L2C only
    logical, optional, intent(in)    :: ReadRaylVecWind      ! L2C only

    ! local variables
    integer :: AllocStatus, i
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit
    integer :: nbytes_expected, error_flag2
    integer :: NumMeasurements, NumMieGroups, NumRayleighGroups
    integer :: NumMieWindResults, NumRayleighWindResults
    integer :: NumMieProfiles, NumRayleighProfiles, NumAMDprofiles
    integer(i8_) :: pos_start, pos_end
    integer(IntAus) :: tmp_IntAus
    integer(IntAul) :: tmp_IntAul
    character(len=3)   :: L2BC_string
    character(len=30)  :: dsr_txt

    ! switches to copy the optional input switches to
    logical :: do_ReadHeaders
    logical :: do_ReadMeasMap
    logical :: do_ReadMieGrouping
    logical :: do_ReadRayleighGrouping
    logical :: do_ReadMieGeoloc
    logical :: do_ReadRayleighGeoloc
    logical :: do_ReadAMDPCD
    logical :: do_ReadMeasPCD
    logical :: do_ReadMieWindPCD
    logical :: do_ReadRayleighWindPCD
    logical :: do_ReadMieWind
    logical :: do_ReadRayleighWind
    logical :: do_ReadMieWindProfile
    logical :: do_ReadRayleighWindProfile

    logical :: do_ReadMieAssimPCD      ! L2C only
    logical :: do_ReadRayleighAssimPCD ! L2C only
    logical :: do_ReadMieVecWind       ! L2C only
    logical :: do_ReadRaylVecWind      ! L2C only
    
    ! init
    error_flag = no_error
    L2BC_string=set_L2BC_string(L2C_flag)
    NumMeasurements = 0
    NumMieGroups = 0
    NumRayleighGroups = 0
    NumMieWindResults = 0
    NumRayleighWindResults = 0
    NumMieProfiles = 0
    NumRayleighProfiles = 0
    NumAMDprofiles = 0

    IF (.not. module_is_initialised) THEN
       call logmsg(log_error,"ERROR in ReadL2BCfile_DBL: "//&
            "the ReadL2BCdata module should be initialised before use !")
       error_flag = error_programming
       return
    END IF

    do_ReadHeaders             = .false.
    do_ReadMeasMap             = .false.
    do_ReadMieGrouping         = .false.
    do_ReadRayleighGrouping    = .false.
    do_ReadMieGeoloc           = .false.
    do_ReadRayleighGeoloc      = .false.
    do_ReadAMDPCD              = .false.
    do_ReadMeasPCD             = .false.
    do_ReadMieWindPCD          = .false.
    do_ReadRayleighWindPCD     = .false.
    do_ReadMieWind             = .false.
    do_ReadRayleighWind        = .false.
    do_ReadMieWindProfile      = .false.
    do_ReadRayleighWindProfile = .false.
    do_ReadMieAssimPCD         = .false. ! L2C only
    do_ReadRayleighAssimPCD    = .false. ! L2C only
    do_ReadMieVecWind          = .false. ! L2C only
    do_ReadRaylVecWind         = .false. ! L2C only

    IF (present(ReadAll)) THEN
       do_ReadHeaders             = .true.
       do_ReadMeasMap             = .true.
       do_ReadMieGrouping         = .true.
       do_ReadRayleighGrouping    = .true.
       do_ReadMieGeoloc           = .true.
       do_ReadRayleighGeoloc      = .true.
       do_ReadAMDPCD              = .true.
       do_ReadMeasPCD             = .true.
       do_ReadMieWindPCD          = .true.
       do_ReadRayleighWindPCD     = .true.
       do_ReadMieWind             = .true.
       do_ReadRayleighWind        = .true.
       do_ReadMieWindProfile      = .true.
       do_ReadRayleighWindProfile = .true.
       IF (L2C_flag) THEN
          do_ReadMieAssimPCD      = .true. ! L2C only
          do_ReadRayleighAssimPCD = .true. ! L2C only
          do_ReadMieVecWind       = .true. ! L2C only
          do_ReadRaylVecWind      = .true. ! L2C only
       END IF
    END IF

    IF (present(ReadHeaders)) &
         do_ReadHeaders  = ReadHeaders
    IF (present(ReadMeasMap)) &
         do_ReadMeasMap   = ReadMeasMap
    IF (present(ReadMieGrouping)) &
         do_ReadMieGrouping =ReadMieGrouping
    IF (present(ReadRayleighGrouping)) &
         do_ReadRayleighGrouping = ReadRayleighGrouping
    IF (present(ReadMieGeoloc)) &
         do_ReadMieGeoloc   = ReadMieGeoloc
    IF (present(ReadRayleighGeoloc)) &
         do_ReadRayleighGeoloc   = ReadRayleighGeoloc
    IF (present(ReadAMDPCD)) &
         do_ReadAMDPCD   = ReadAMDPCD
    IF (present(ReadMeasPCD)) &
         do_ReadMeasPCD  = ReadMeasPCD
    IF (present(ReadMieWindPCD)) &
         do_ReadMieWindPCD  = ReadMieWindPCD
    IF (present(ReadRayleighWindPCD)) &
         do_ReadRayleighWindPCD  = ReadRayleighWindPCD
    IF (present(ReadMieWind)) &
         do_ReadMieWind = ReadMieWind
    IF (present(ReadRayleighWind)) &
         do_ReadRayleighWind = ReadRayleighWind
    IF (present(ReadMieWindProfile)) &
         do_ReadMieWindProfile = ReadMieWindProfile
    IF (present(ReadRayleighWindProfile)) &
         do_ReadRayleighWindProfile = ReadRayleighWindProfile

    IF (present(ReadMieAssimPCD)) THEN
       IF (L2C_flag) THEN
          do_ReadMieAssimPCD = ReadMieAssimPCD
       ELSE
          IF (ReadMieAssimPCD) THEN
             call logmsg(log_error,"ERROR in ReadL2BCfile_DBL: "//&
                  "ReadMieAssimPCD flag is present but L2C_flag is false.  "//&
                  "This is not allowed since this is a L2C dataset !!!")
             error_flag = error_programming
             goto 999
          END IF
       END IF
    END IF

    IF (present(ReadRayleighAssimPCD)) THEN
       IF (L2C_flag) THEN
          do_ReadRayleighAssimPCD = ReadRayleighAssimPCD
       ELSE
          IF (ReadRayleighAssimPCD) THEN
             call logmsg(log_error,"ERROR in ReadL2BCfile_DBL: "//&
                  "ReadRayleighAssimPCD flag is present but L2C_flag "//&
                  "is false.  "//&
                  "This is not allowed since this is a L2C dataset !!!")
             error_flag = error_programming
             goto 999
          END IF
       END IF
    END IF

    IF (present(ReadMieVecWind)) THEN
       IF (L2C_flag) THEN
          do_ReadMieVecWind  = ReadMieVecWind
       ELSE
          IF (ReadMieVecWind) THEN
             call logmsg(log_error,"ERROR in ReadL2BCfile_DBL: "//&
                  "ReadMieVecWind flag is present but L2C_flag is false. "//&
                  "This is not allowed since this is a L2C dataset !!!")
             error_flag = error_programming
             goto 999
          END IF
       END IF
    END IF

    IF (present(ReadRaylVecWind)) THEN
       IF (L2C_flag) THEN
          do_ReadRaylVecWind = ReadRaylVecWind
       ELSE
          IF (ReadRaylVecWind) THEN
             call logmsg(log_error,"ERROR in ReadL2BCfile_DBL: "//&
                  "ReadRaylVecWind flag is present but L2C_flag is false. "//&
                  "This is not allowed since this is a L2C dataset !!!")
             error_flag = error_programming
             goto 999
          END IF
       END IF
    END IF

    ! if nothing was selected to be read, just read everything
    IF ( .not. do_ReadHeaders             .and. &
         .not. do_ReadMeasMap             .and. &
         .not. do_ReadMieGrouping         .and. &
         .not. do_ReadRayleighGrouping    .and. &
         .not. do_ReadMieGeoloc           .and. &
         .not. do_ReadRayleighGeoloc      .and. &
         .not. do_ReadAMDPCD              .and. &
         .not. do_ReadMeasPCD             .and. &
         .not. do_ReadMieWindPCD          .and. &
         .not. do_ReadRayleighWindPCD     .and. &
         .not. do_ReadMieWind             .and. &
         .not. do_ReadRayleighWind        .and. &
         .not. do_ReadMieWindProfile      .and. &
         .not. do_ReadRayleighWindProfile .and. &
         .not. do_ReadMieAssimPCD         .and. &
         .not. do_ReadRayleighAssimPCD    .and. &
         .not. do_ReadMieVecWind          .and. &
         .not. do_ReadRaylVecWind               ) THEN
       do_ReadHeaders             = .true.
       do_ReadMeasMap             = .true.
       do_ReadMieGrouping         = .true.
       do_ReadRayleighGrouping    = .true.
       do_ReadMieGeoloc           = .true.
       do_ReadRayleighGeoloc      = .true.
       do_ReadAMDPCD              = .true.
       do_ReadMeasPCD             = .true.
       do_ReadMieWindPCD          = .true.
       do_ReadRayleighWindPCD     = .true.
       do_ReadMieWind             = .true.
       do_ReadRayleighWind        = .true.
       do_ReadMieWindProfile      = .true.
       do_ReadRayleighWindProfile = .true.
       IF (L2C_flag) THEN
          do_ReadMieAssimPCD      = .true. ! L2C only
          do_ReadRayleighAssimPCD = .true. ! L2C only
          do_ReadMieVecWind       = .true. ! L2C only
          do_ReadRaylVecWind      = .true. ! L2C only
       END IF
    END IF

    !------------------------------
    ! open the binaryfile
    !------------------------------

    call OpenDirectBinaryFile(filename_dbl,"read",fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 999

    IF (do_ReadHeaders) THEN
       !  #[

       !------------------------------
       ! read and/or compare MPH elements
       !------------------------------
       IF (.not. associated(L2BC_Headers%MPH)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "L2BC_Headers%MPH seems not associated ! "//&
               "this should have been done in Init_L2BC_HDR_DataStructure")
          error_flag = error_programming
          return
       END IF
       
       call logmsg(log_debug,"ReadL2BCfile_DBL: calling Read_MPH_from_KVT")
       ! read the KVT values anyway, and compare them to what was
       ! read from the XML file, then replace the values from XML
       call Read_MPH_from_KVT(L2BC_Headers%MPH,fileunit,error_flag,&
                              compare=.true.)
       IF (error_flag .ne. no_error) goto 999
       
       ! an extra consistency check
       ! this check is only possible if the FH is already loaded 
       IF (associated(L2BC_Headers%FH)) THEN
          IF ( trim(L2BC_Headers%MPH%PRODUCT) .ne. &
               trim(L2BC_Headers%FH%File_Name)      ) THEN
             call logmsg(log_error,"ERROR in ReadL2BCfile_DBL: "//&
                  "headers are inconsistent! "//&
                  "FH File name seems not to match with MPH productname! "//&
                  "L2BC%FH%File_Name = "//trim(L2BC_Headers%FH%File_Name)//&
                  " L2BC%MPH%PRODUCT  = "//trim(L2BC_Headers%MPH%PRODUCT))
             error_flag = error_reading_file
             return
          END IF
       END IF

       !------------------------------
       ! read and/or compare SPH elements
       !------------------------------
       IF (.not. associated(L2BC_Headers%SPH)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "L2BC_Headers%SPH seems not associated ! "//&
               "this should have been done in Init_L2BC_HDR_DataStructure")
          error_flag = error_programming
          return
       END IF
       
       call logmsg(log_debug,&
            "ReadL2BCfile_DBL: calling Read_L2BC_SPH_from_KVT")
       call Read_L2BC_SPH_from_KVT(L2BC_Headers%SPH,fileunit,error_flag,&
            Compare=.true.,L2C_flag=L2C_flag)
       IF (error_flag .ne. no_error) goto 999

       !  #]
    END IF ! do_ReadHeaders

    !------------------------------
    ! read the binary data sets 
    !------------------------------

    ! some code/checks only applicable to the binary datasets
    IF ( do_ReadMeasMap .or. &
         do_ReadMieGrouping .or. do_ReadRayleighGrouping .or. &
         do_ReadMieGeoloc .or. do_ReadRayleighGeoloc .or. &
         do_ReadAMDPCD .or. do_ReadMeasPCD .or. &
         do_ReadMieWindPCD .or. do_ReadRayleighWindPCD .or. &
         do_ReadMieWind .or. do_ReadRayleighWind .or. &
         do_ReadMieWindProfile .or. do_ReadRayleighWindProfile .or. &
         do_ReadMieAssimPCD .or. do_ReadRayleighAssimPCD .or. &
         do_ReadMieVecWind .or. do_ReadRaylVecWind ) THEN
       !  #[

       IF (.not. associated(L2BC_Headers%SPH)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "L2BC%SPH seems not associated ! "//&
               "elements from it are needed for before a binary "//&
               "dataset can be read!!")
          error_flag = error_programming
          return
       END IF

       ! extract array dimensions needed for allocation of the L2B
       ! datastructure, prior to reading the binary data

       call Get_NumMeasurements(L2BC_Headers%SPH, tmp_IntAul, error_flag)
       IF (error_flag .ne. no_error) return
       NumMeasurements = int(tmp_IntAul)

       call Get_NumMieGroups(L2BC_Headers%SPH, tmp_IntAus, error_flag)
       IF (error_flag .ne. no_error) return
       NumMieGroups = int(tmp_IntAus)

       call Get_NumRayleighGroups(L2BC_Headers%SPH, tmp_IntAus, error_flag)
       IF (error_flag .ne. no_error) return
       NumRayleighGroups = int(tmp_IntAus)

       call Get_NumMieWindResults(L2BC_Headers%SPH, tmp_IntAul, error_flag)
       IF (error_flag .ne. no_error) return
       NumMieWindResults = int(tmp_IntAul)

       call Get_NumRayleighWindResults(L2BC_Headers%SPH,tmp_IntAul,error_flag)
       IF (error_flag .ne. no_error) return
       NumRayleighWindResults = int(tmp_IntAul)

       call Get_NumMieProfiles(L2BC_Headers%SPH, tmp_IntAus, error_flag)
       IF (error_flag .ne. no_error) return
       NumMieProfiles = int(tmp_IntAus)

       call Get_NumRayleighProfiles(L2BC_Headers%SPH, tmp_IntAus, error_flag)
       IF (error_flag .ne. no_error) return
       NumRayleighProfiles = int(tmp_IntAus)

       call Get_NumAMDprofiles(L2BC_Headers%SPH, tmp_IntAus, error_flag)
       IF (error_flag .ne. no_error) return
       NumAMDprofiles = int(tmp_IntAus)

       ! check that the optional L2BC data parameter is present
       IF (.not.(present(L2BC))) THEN
          call logmsg(log_error,"ERROR in ReadL2BCfile_DBL(): "//&
               "L2BC data argument is missing")
          error_flag = error_programming
          return
       ENDIF

      !  #]
    END IF

    ! read the 13 L2B datasets

    IF (do_ReadMeasMap) THEN
       !  #[ DS 1
       call logmsg(log_info,"start reading L2BC%Meas_Map_ADS(:)")

       IF (associated(L2BC%Meas_Map_ADS)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "the L2BC%Meas_Map_ADS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L2BC%Meas_Map_ADS(NumMeasurements),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL2BCfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF
       
       do i=1,NumMeasurements
          call Init_L2B_Meas_Map_ADS(L2BC%Meas_Map_ADS(i))
       end do

       if (NumMeasurements .gt. 0) then
          call seek_dataset(L2BC_Headers%SPH%Meas_Map_DSD, 1, fileunit, &
               "L2B", "Meas_Map_ADS", error_flag)
          IF (error_flag .ne. no_error) goto 999
       end if

       do i=1,NumMeasurements
          write(dsr_txt,*,err=998) i
          call logmsg(log_debug,"reading L2BC%Meas_Map_ADS dataset nr. "//&
                      trim(adjustl(dsr_txt)))

          ! store the reading start location
          !inquire(unit=fileunit,nextrec=pos_start)
          call GetFilePointer(fileunit, pos_start, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file

          call Read_L2B_Meas_Map_ADS(fileunit,L2BC%Meas_Map_ADS(i),error_flag)
          IF (error_flag .ne. no_error) goto 999

          ! store the reading stop location
          !inquire(unit=fileunit,nextrec=pos_end)
          call GetFilePointer(fileunit, pos_end, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file

          nbytes_expected = Get_ByteSize_L2B_Meas_Map_ADS()
          call verify_dataset_nbytes(L2BC_Headers%SPH%Meas_Map_DSD,&
                                     pos_start, pos_end, nbytes_expected, &
                                     "L2B", "Meas_Map_ADS", error_flag)
          if (error_flag .ne. no_error) goto 999
       end do

       call logmsg(log_info,"done reading L2BC%Meas_Map_ADS(:)")
       !  #]
    END IF ! do_ReadMeasMap

    IF (do_ReadMieGrouping) THEN
       !  #[ DS 2
       call logmsg(log_info,"start reading L2BC%Mie_Grouping_ADS(:)")

       IF (associated(L2BC%Mie_Grouping_ADS)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "the L2BC%Mie_Grouping_ADS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L2BC%Mie_Grouping_ADS(NumMieGroups),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL2BCfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF
       
       do i=1,NumMieGroups
          call Init_L2B_Grouping_ADS(L2BC%Mie_Grouping_ADS(i))
       end do

       if (NumMieGroups .gt. 0) then
          call seek_dataset(L2BC_Headers%SPH%Mie_Grouping_DSD, 1, fileunit, &
               "L2B", "Mie_Grouping_ADS", error_flag)
          IF (error_flag .ne. no_error) goto 999
       end if

       do i=1,NumMieGroups
          write(dsr_txt,*,err=998) i
          call logmsg(log_debug,"reading L2BC%Mie_Grouping_ADS dataset nr. "//&
                      trim(adjustl(dsr_txt)))

          ! store the reading start location
          !inquire(unit=fileunit,nextrec=pos_start)
          call GetFilePointer(fileunit, pos_start, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          call Read_L2B_Grouping_ADS(fileunit,L2BC%Mie_Grouping_ADS(i),&
                                     error_flag)
          IF (error_flag .ne. no_error) goto 999

          ! store the reading stop location
          !inquire(unit=fileunit,nextrec=pos_end)
          call GetFilePointer(fileunit, pos_end, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file

          nbytes_expected = Get_ByteSize_L2B_Grouping_ADS()
          call verify_dataset_nbytes(L2BC_Headers%SPH%Mie_Grouping_DSD,&
                                     pos_start, pos_end, nbytes_expected, &
                                     "L2B", "Mie_Grouping_ADS", error_flag)
          if (error_flag .ne. no_error) goto 999
       end do

       call logmsg(log_info,"done reading L2BC%Mie_Grouping_ADS(:)")
       !  #]
    END IF ! do_ReadMieGrouping

    IF (do_ReadRayleighGrouping) THEN
       !  #[ DS 3
       call logmsg(log_info,"start reading L2BC%Rayleigh_Grouping_ADS(:)")

       IF (associated(L2BC%Rayleigh_Grouping_ADS)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "the L2BC%Rayleigh_Grouping_ADS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L2BC%Rayleigh_Grouping_ADS(NumRayleighGroups),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL2BCfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF
       
       do i=1,NumRayleighGroups
          call Init_L2B_Grouping_ADS(L2BC%Rayleigh_Grouping_ADS(i))
       end do

       if (NumRayleighGroups .gt. 0) then
          call seek_dataset(L2BC_Headers%SPH%Rayleigh_Grouping_DSD, 1, &
               fileunit, "L2B", "Rayleigh_Grouping_ADS", error_flag)
          IF (error_flag .ne. no_error) goto 999
       end if

       do i=1,NumRayleighGroups
          write(dsr_txt,*,err=998) i
          call logmsg(log_debug,&
                      "reading L2BC%Rayleigh_Grouping_ADS dataset nr. "//&
                      trim(adjustl(dsr_txt)))

          ! store the reading start location
          !inquire(unit=fileunit,nextrec=pos_start)
          call GetFilePointer(fileunit, pos_start, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          call Read_L2B_Grouping_ADS(fileunit,L2BC%Rayleigh_Grouping_ADS(i),&
                                     error_flag)
          IF (error_flag .ne. no_error) goto 999

          ! store the reading stop location
          !inquire(unit=fileunit,nextrec=pos_end)
          call GetFilePointer(fileunit, pos_end, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file

          nbytes_expected = Get_ByteSize_L2B_Grouping_ADS()
          call verify_dataset_nbytes(L2BC_Headers%SPH%Rayleigh_Grouping_DSD,&
                                     pos_start, pos_end, nbytes_expected, &
                                     "L2B", "Rayleigh_Grouping_ADS", error_flag)
          if (error_flag .ne. no_error) goto 999
       end do

       call logmsg(log_info,"done reading L2BC%Rayleigh_Grouping_ADS(:)")
       !  #]
    END IF ! do_ReadRayleighGrouping

    IF (do_ReadMieGeoloc) THEN
       !  #[ DS 4
       call logmsg(log_info,"start reading L2BC%Mie_Geoloc_ADS(:)")

       IF (associated(L2BC%Mie_Geoloc_ADS)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "the L2BC%Mie_Geoloc_ADS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L2BC%Mie_Geoloc_ADS(NumMieWindResults),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL2BCfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF
       
       do i=1,NumMieWindResults
          call Init_L2B_Geoloc_ADS(L2BC%Mie_Geoloc_ADS(i))
       end do
       if (NumMieWindResults .gt. 0) then
          call seek_dataset(L2BC_Headers%SPH%Mie_Geolocation_DSD, 1, fileunit, &
               "L2B", "Mie_Geolocation_ADS", error_flag)
          IF (error_flag .ne. no_error) goto 999
       end if

       do i=1,NumMieWindResults
          write(dsr_txt,*,err=998) i
          call logmsg(log_debug,"reading L2BC%Mie_Geoloc_ADS dataset nr. "//&
               trim(adjustl(dsr_txt)))

          ! store the reading start location
          !inquire(unit=fileunit,nextrec=pos_start)
          call GetFilePointer(fileunit, pos_start, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          call Read_L2B_Geoloc_ADS(fileunit,L2BC%Mie_Geoloc_ADS(i),error_flag)
          IF (error_flag .ne. no_error) goto 999
          
          ! store the reading stop location
          !inquire(unit=fileunit,nextrec=pos_end)
          call GetFilePointer(fileunit, pos_end, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          nbytes_expected = GetByteSize_L2B_Geoloc_ADS()
          call verify_dataset_nbytes(L2BC_Headers%SPH%Mie_Geolocation_DSD,&
                                     pos_start, pos_end, nbytes_expected, &
                                     "L2B", "Mie_Geolocation_ADS", error_flag)
          if (error_flag .ne. no_error) goto 999
       end do

       call logmsg(log_info,"done reading L2BC%Mie_Geoloc_ADS(:)")
       !  #]
    END IF ! do_ReadMieGeoloc

    IF (do_ReadRayleighGeoloc) THEN
       !  #[ DS 5
       call logmsg(log_info,"start reading L2BC%Rayleigh_Geoloc_ADS(:)")

       IF (associated(L2BC%Rayleigh_Geoloc_ADS)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "the L2BC%Rayleigh_Geoloc_ADS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L2BC%Rayleigh_Geoloc_ADS(NumRayleighWindResults),&
            stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL2BCfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF
       
       do i=1,NumRayleighWindResults
          call Init_L2B_Geoloc_ADS(L2BC%Rayleigh_Geoloc_ADS(i))
       end do

       if (NumRayleighWindResults .gt. 0) then
          call seek_dataset(L2BC_Headers%SPH%Rayleigh_Geolocation_DSD, &
               1, fileunit, &
               "L2B", "Rayleigh_Geolocation_ADS", error_flag)
          IF (error_flag .ne. no_error) goto 999
       end if

       do i=1,NumRayleighWindResults
          write(dsr_txt,*,err=998) i
          call logmsg(log_debug,&
               "reading L2BC%Rayleigh_Geoloc_ADS dataset nr. "//&
               trim(adjustl(dsr_txt)))

          ! store the reading start location
          !inquire(unit=fileunit,nextrec=pos_start)
          call GetFilePointer(fileunit, pos_start, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          call Read_L2B_Geoloc_ADS(fileunit,L2BC%Rayleigh_Geoloc_ADS(i),&
                                   error_flag)
          IF (error_flag .ne. no_error) goto 999
          
          ! store the reading stop location
          !inquire(unit=fileunit,nextrec=pos_end)
          call GetFilePointer(fileunit, pos_end, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          nbytes_expected = GetByteSize_L2B_Geoloc_ADS()
          call verify_dataset_nbytes(L2BC_Headers%SPH%Rayleigh_Geolocation_DSD,&
                                pos_start, pos_end, nbytes_expected, &
                                "L2B", "Rayleigh_Geolocation_ADS", error_flag)
          if (error_flag .ne. no_error) goto 999
       end do

       call logmsg(log_info,"done reading L2BC%Rayleigh_Geoloc_ADS(:)")
       !  #]
    END IF ! do_ReadRayleighGeoloc

    IF (do_ReadAMDPCD) THEN
       !  #[ DS 6
       call logmsg(log_info,"start reading L2BC%AMD_PCD_ADS(:)")

       IF (associated(L2BC%AMD_PCD_ADS)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "the L2BC%AMD_PCD_ADS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L2BC%AMD_PCD_ADS(NumAMDprofiles),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL2BCfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF

       do i=1,NumAMDprofiles
          call Init_L2B_AMD_PCD_ADS(L2BC%AMD_PCD_ADS(i))
       end do

       if (NumAMDprofiles .gt. 0) then
          call seek_dataset(L2BC_Headers%SPH%AMD_PCD_DSD, 1, &
               fileunit, "L2B", "AMD_PCD_ADS", error_flag)
          IF (error_flag .ne. no_error) goto 999
       end if

       do i=1,NumAMDprofiles
          write(dsr_txt,*,err=998) i
          call logmsg(log_debug,"reading L2BC%AMD_PCD_ADS dataset nr. "//&
               trim(adjustl(dsr_txt)))

          ! store the reading start location
          !inquire(unit=fileunit,nextrec=pos_start)
          call GetFilePointer(fileunit, pos_start, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          call Read_L2B_AMD_PCD_ADS(fileunit,L2BC%AMD_PCD_ADS(i),error_flag)
          IF (error_flag .ne. no_error) goto 999
          
          !inquire(unit=fileunit,nextrec=pos_end)
          call GetFilePointer(fileunit, pos_end, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          nbytes_expected = GetByteSize_L2B_AMD_PCD_ADS()
          call verify_dataset_nbytes(L2BC_Headers%SPH%AMD_PCD_DSD,&
                                     pos_start, pos_end, nbytes_expected, &
                                     "L2B", "AMD_PCD_ADS", error_flag)
          if (error_flag .ne. no_error) goto 999
       end do

       call logmsg(log_info,"done reading L2BC%AMD_PCD_ADS(:)")
       !  #]
    END IF ! do_ReadAMDPCD
    
    IF (do_ReadMeasPCD) THEN
       !  #[ DS 7
       call logmsg(log_info,"start reading L2BC%Meas_PCD_ADS(:)")

       IF (associated(L2BC%Meas_PCD_ADS)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "the L2BC%Meas_PCD_ADS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L2BC%Meas_PCD_ADS(NumMeasurements),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL2BCfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF

       do i=1,NumMeasurements
          call Init_L2B_Meas_PCD_ADS(L2BC%Meas_PCD_ADS(i))
       end do

       if (NumMeasurements .gt. 0) then
          call seek_dataset(L2BC_Headers%SPH%Meas_PCD_DSD, 1, &
               fileunit, "L2B", "Meas_PCD_ADS", error_flag)
          IF (error_flag .ne. no_error) goto 999
       end if

       do i=1,NumMeasurements
          write(dsr_txt,*,err=998) i
          call logmsg(log_debug,"reading L2BC%Meas_PCD_ADS dataset nr. "//&
               trim(adjustl(dsr_txt)))

          ! store the reading start location
          !inquire(unit=fileunit,nextrec=pos_start)
          call GetFilePointer(fileunit, pos_start, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          call Read_L2B_Meas_PCD_ADS(fileunit,L2BC%Meas_PCD_ADS(i),error_flag)
          IF (error_flag .ne. no_error) goto 999

          !inquire(unit=fileunit,nextrec=pos_end)
          call GetFilePointer(fileunit, pos_end, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          nbytes_expected = GetByteSize_L2B_Meas_PCD_ADS()
          call verify_dataset_nbytes(L2BC_Headers%SPH%Meas_PCD_DSD,&
                                     pos_start, pos_end, nbytes_expected, &
                                     "L2B", "Meas_PCD_ADS", error_flag)
          if (error_flag .ne. no_error) goto 999
       end do

       call logmsg(log_info,"done reading L2BC%Meas_PCD_ADS(:)")
       !  #]
    END IF ! do_ReadMeasPCD
    
    IF (do_ReadMieWindPCD) THEN
       !  #[ DS 8
       call logmsg(log_info,"start reading L2BC%Mie_Wind_PCD_ADS")

       IF (associated(L2BC%Mie_Wind_PCD_ADS)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "the L2BC%Mie_Wind_PCD_ADS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L2BC%Mie_Wind_PCD_ADS(NumMieWindResults),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL2BCfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF

       do i=1,NumMieWindResults
          call Init_L2B_Mie_Wind_PCD_ADS(L2BC%Mie_Wind_PCD_ADS(i))
       end do

       if (NumMieWindResults .gt. 0) then
          call seek_dataset(L2BC_Headers%SPH%Mie_Wind_PCD_DSD, 1, &
               fileunit, "L2B", "Mie_Wind_PCD_ADS", error_flag)
          IF (error_flag .ne. no_error) goto 999
       end if

       do i=1,NumMieWindResults
          write(dsr_txt,*,err=998) i
          call logmsg(log_debug,"reading L2BC%Mie_Wind_PCD_ADS dataset nr. "//&
                   trim(adjustl(dsr_txt)))

          ! store the reading start location
          !inquire(unit=fileunit,nextrec=pos_start)
          call GetFilePointer(fileunit, pos_start, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file

          call Read_L2B_Mie_Wind_PCD_ADS(fileunit,L2BC%Mie_Wind_PCD_ADS(i),&
                                         error_flag)
          IF (error_flag .ne. no_error) goto 999
          
          !inquire(unit=fileunit,nextrec=pos_end)
          call GetFilePointer(fileunit, pos_end, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          nbytes_expected = GetByteSize_L2B_MieWind_PCD_ADS()
          call verify_dataset_nbytes(L2BC_Headers%SPH%Mie_Wind_PCD_DSD,&
                                  pos_start, pos_end, nbytes_expected, &
                                  "L2B", "Mie_Wind_PCD_ADS", error_flag)
          if (error_flag .ne. no_error) goto 999
       end do

       call logmsg(log_info,"done reading L2BC%Mie_Wind_PCD_ADS")
       !  #]
    END IF ! do_ReadMieWindPCD
    
    IF (do_ReadRayleighWindPCD) THEN
       !  #[ DS 9
       call logmsg(log_info,"start reading L2BC%Rayleigh_Wind_PCD_ADS")

       IF (associated(L2BC%Rayleigh_Wind_PCD_ADS)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "the L2BC%Rayleigh_Wind_PCD_ADS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L2BC%Rayleigh_Wind_PCD_ADS(NumRayleighWindResults),&
                stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL2BCfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF

       do i=1,NumRayleighWindResults
          call Init_L2B_Rayleigh_Wind_PCD_ADS(L2BC%Rayleigh_Wind_PCD_ADS(i))
       end do

       if (NumRayleighWindResults .gt. 0) then
          call seek_dataset(L2BC_Headers%SPH%Rayleigh_Wind_PCD_DSD, 1, &
               fileunit, "L2B", "Rayleigh_Wind_PCD_ADS", error_flag)
          IF (error_flag .ne. no_error) goto 999
       end if

       do i=1,NumRayleighWindResults
          write(dsr_txt,*,err=998) i
          call logmsg(log_debug,&
                      "reading L2BC%Rayleigh_Wind_PCD_ADS dataset nr. "//&
                      trim(adjustl(dsr_txt)))

          ! store the reading start location
          !inquire(unit=fileunit,nextrec=pos_start)
          call GetFilePointer(fileunit, pos_start, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file

          call Read_L2B_Rayleigh_Wind_PCD_ADS(fileunit,&
                    L2BC%Rayleigh_Wind_PCD_ADS(i),error_flag)
          IF (error_flag .ne. no_error) goto 999
          
          !inquire(unit=fileunit,nextrec=pos_end)
          call GetFilePointer(fileunit, pos_end, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          nbytes_expected = GetByteSize_L2BRaylWind_PCDADS()
          call verify_dataset_nbytes(L2BC_Headers%SPH%Rayleigh_Wind_PCD_DSD,&
                                  pos_start, pos_end, nbytes_expected, &
                                  "L2B", "Rayleigh_Wind_PCD_ADS", error_flag)
          if (error_flag .ne. no_error) goto 999
       end do

       call logmsg(log_info,"done reading L2BC%Rayleigh_Wind_PCD_ADS")
       !  #]
    END IF ! do_ReadRayleighWindPCD
    
    IF (do_ReadMieWind) THEN
       !  #[ DS 10
       call logmsg(log_info,"start reading L2BC%Mie_Wind_MDS")

       IF (associated(L2BC%Mie_Wind_MDS)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "the L2BC%Mie_Wind_MDS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L2BC%Mie_Wind_MDS(NumMieWindResults),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL2BCfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF
       
       do i=1,NumMieWindResults
          call Init_L2B_Mie_MDS(L2BC%Mie_Wind_MDS(i))
       end do
    
       if (NumMieWindResults .gt. 0) then
          call seek_dataset(L2BC_Headers%SPH%Mie_Wind_DSD, 1, fileunit, &
               "L2B", "Mie_Wind_MDS", error_flag)
          IF (error_flag .ne. no_error) goto 999
       end if

       do i=1,NumMieWindResults
          write(dsr_txt,*,err=998) i
          call logmsg(log_debug,"reading L2BC%Mie_Wind_MDS dataset nr. "//&
                      trim(adjustl(dsr_txt)))

          ! store the reading start location
          !inquire(unit=fileunit,nextrec=pos_start)
          call GetFilePointer(fileunit, pos_start, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          call Read_L2B_Mie_MDS(fileunit,L2BC%Mie_Wind_MDS(i),error_flag)
          IF (error_flag .ne. no_error) goto 999
 
          ! store the reading stop location
          !inquire(unit=fileunit,nextrec=pos_end)
          call GetFilePointer(fileunit, pos_end, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file

          nbytes_expected = Get_ByteSize_L2B_Mie_MDS()
          call verify_dataset_nbytes(L2BC_Headers%SPH%Mie_Wind_DSD,&
                                  pos_start, pos_end, nbytes_expected, &
                                  "L2B", "Mie_Wind_MDS", error_flag)
          if (error_flag .ne. no_error) goto 999
       end do

       call logmsg(log_info,"done reading L2BC%Mie_Wind_MDS")
       !  #]
    END IF ! do_ReadMieWind
    
    IF (do_ReadRayleighWind) THEN
       !  #[ DS 11
       call logmsg(log_info,"start reading L2BC%Rayleigh_Wind_MDS")

       IF (associated(L2BC%Rayleigh_Wind_MDS)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "the L2BC%Rayleigh_Wind_MDS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L2BC%Rayleigh_Wind_MDS(NumRayleighWindResults),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL2BCfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF
       
       do i=1,NumRayleighWindResults
          call Init_L2B_Rayleigh_MDS(L2BC%Rayleigh_Wind_MDS(i))
       end do

       if (NumRayleighWindResults .gt. 0) then
          call seek_dataset(L2BC_Headers%SPH%Rayleigh_Wind_DSD, 1, fileunit, &
               "L2B", "Rayleigh_Wind_MDS", error_flag)
          IF (error_flag .ne. no_error) goto 999
       end if

       do i=1,NumRayleighWindResults
          write(dsr_txt,*,err=998) i
          call logmsg(log_debug,&
                      "reading L2BC%Rayleigh_Wind_MDS dataset nr. "//&
                      trim(adjustl(dsr_txt)))

          ! store the reading start location
          !inquire(unit=fileunit,nextrec=pos_start)
          call GetFilePointer(fileunit, pos_start, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          call Read_L2B_Rayleigh_MDS(fileunit,&
                                     L2BC%Rayleigh_Wind_MDS(i),error_flag)
          IF (error_flag .ne. no_error) goto 999

          ! store the reading stop location
          !inquire(unit=fileunit,nextrec=pos_end)
          call GetFilePointer(fileunit, pos_end, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          nbytes_expected = Get_ByteSize_L2B_Rayleigh_MDS()

          call verify_dataset_nbytes(L2BC_Headers%SPH%Rayleigh_Wind_DSD,&
                                  pos_start, pos_end, nbytes_expected, &
                                  "L2B", "Rayleigh_Wind_MDS", error_flag)
          if (error_flag .ne. no_error) goto 999
       end do

       call logmsg(log_info,"done reading L2BC%Rayleigh_Wind_MDS")
       !  #]
    END IF ! do_ReadRayleighWind

    IF (do_ReadMieWindProfile) THEN
       !  #[ DS 12
       call logmsg(log_info,"start reading L2BC%Mie_Wind_Profile_MDS")

       IF (associated(L2BC%Mie_Wind_Profile_MDS)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "the L2BC%Mie_Wind_Profile_MDS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L2BC%Mie_Wind_Profile_MDS(NumMieProfiles),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL2BCfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF
       
       do i=1,NumMieProfiles
          call Init_L2B_Wind_Profile_MDS(L2BC%Mie_Wind_Profile_MDS(i))
       end do
    
       if (NumMieProfiles .gt. 0) then
          call seek_dataset(L2BC_Headers%SPH%Mie_Profile_DSD, &
               1, fileunit, &
               "L2B", "Mie_Wind_Profile_MDS", error_flag)
          IF (error_flag .ne. no_error) goto 999
       end if

       do i=1,NumMieProfiles
          write(dsr_txt,*,err=998) i
          call logmsg(log_debug,&
                      "reading L2BC%Mie_Wind_Profile_MDS dataset nr. "//&
                      trim(adjustl(dsr_txt)))

          ! store the reading start location
          !inquire(unit=fileunit,nextrec=pos_start)
          call GetFilePointer(fileunit, pos_start, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          call Read_L2B_Wind_Profile_MDS(fileunit,&
                    L2BC%Mie_Wind_Profile_MDS(i),error_flag)
          IF (error_flag .ne. no_error) goto 999
 
          ! store the reading stop location
          !inquire(unit=fileunit,nextrec=pos_end)
          call GetFilePointer(fileunit, pos_end, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file

          nbytes_expected = GetByteSize_L2B_WindProfile_MDS()
          call verify_dataset_nbytes(L2BC_Headers%SPH%Mie_Profile_DSD,&
                                  pos_start, pos_end, nbytes_expected, &
                                  "L2B", "Mie_Wind_Profile_MDS", error_flag)
          if (error_flag .ne. no_error) goto 999
       end do

       call logmsg(log_info,"done reading L2BC%Mie_Wind_Profile_MDS")
       !  #]
    END IF ! do_ReadMieWindProfile
    
    IF (do_ReadRayleighWindProfile) THEN
       !  #[ DS 13
       call logmsg(log_info,"start reading L2BC%Rayleigh_Wind_Profile_MDS")

       IF (associated(L2BC%Rayleigh_Wind_Profile_MDS)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "the L2BC%Rayleigh_Wind_Profile_MDS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L2BC%Rayleigh_Wind_Profile_MDS(NumRayleighProfiles),&
                stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL2BCfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF
       
       do i=1,NumRayleighProfiles
          call Init_L2B_Wind_Profile_MDS(L2BC%Rayleigh_Wind_Profile_MDS(i))
       end do
    
       if (NumRayleighProfiles .gt. 0) then
          call seek_dataset(L2BC_Headers%SPH%Rayleigh_Profile_DSD, &
               1, fileunit, &
               "L2B", "Rayleigh_Wind_Profile_MDS", error_flag)
          IF (error_flag .ne. no_error) goto 999
       end if

       do i=1,NumRayleighProfiles
          write(dsr_txt,*,err=998) i
          call logmsg(log_debug,&
                      "reading L2BC%Rayleigh_Wind_Profile_MDS dataset nr. "//&
                      trim(adjustl(dsr_txt)))

          ! store the reading start location
          !inquire(unit=fileunit,nextrec=pos_start)
          call GetFilePointer(fileunit, pos_start, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          call Read_L2B_Wind_Profile_MDS(fileunit,&
                    L2BC%Rayleigh_Wind_Profile_MDS(i),error_flag)
          IF (error_flag .ne. no_error) goto 999
 
          ! store the reading stop location
          !inquire(unit=fileunit,nextrec=pos_end)
          call GetFilePointer(fileunit, pos_end, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file

          nbytes_expected = GetByteSize_L2B_WindProfile_MDS()
          call verify_dataset_nbytes(L2BC_Headers%SPH%Rayleigh_Profile_DSD,&
                               pos_start, pos_end, nbytes_expected, &
                               "L2B", "Rayleigh_Wind_Profile_MDS", error_flag)
          if (error_flag .ne. no_error) goto 999
       end do

       call logmsg(log_info,"done reading L2BC%Rayleigh_Wind_Profile_MDS")
       !  #]
    END IF ! do_ReadRayleighWindProfile
    
    ! read the 4 L2C datasets

    IF (do_ReadMieAssimPCD) THEN
       !  #[ DS 14
       call logmsg(log_info,"start reading L2BC%Mie_Assim_PCD_ADS")

       IF (associated(L2BC%Mie_Assim_PCD_ADS)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "the L2BC%Mie_Assim_PCD_ADS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L2BC%Mie_Assim_PCD_ADS(NumMieWindResults),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL2BCfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF
       
       do i=1,NumMieWindResults
          call Init_L2C_Mie_AssimPCD_ADS(L2BC%Mie_Assim_PCD_ADS(i))
       end do
    
       if (NumMieWindResults .gt. 0) then
          call seek_dataset(L2BC_Headers%SPH%Mie_Assim_PCD_DSD, 1, fileunit, &
               "L2C", "Mie_Assim_PCD_ADS", error_flag)
          IF (error_flag .ne. no_error) goto 999
       end if

       do i=1,NumMieWindResults
          write(dsr_txt,*,err=998) i
          call logmsg(log_debug,&
                      "reading L2BC%Mie_Assim_PCD_ADS dataset nr. "//&
                      trim(adjustl(dsr_txt)))

          ! store the reading start location
          !inquire(unit=fileunit,nextrec=pos_start)
          call GetFilePointer(fileunit, pos_start, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          call Read_L2C_Mie_AssimPCD_ADS(fileunit,&
                            L2BC%Mie_Assim_PCD_ADS(i), error_flag)
          IF (error_flag .ne. no_error) goto 999
          
          ! store the reading stop location
          !inquire(unit=fileunit,nextrec=pos_end)
          call GetFilePointer(fileunit, pos_end, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          nbytes_expected = GetByteSize_L2C_Mie_AssPCD_ADS()
          call verify_dataset_nbytes(L2BC_Headers%SPH%Mie_Assim_PCD_DSD,&
                                     pos_start, pos_end, nbytes_expected, &
                                     "L2C", "Mie_Assim_PCD_ADS", error_flag)
          if (error_flag .ne. no_error) goto 999
       end do

       call logmsg(log_info,"done reading L2BC%Mie_Assim_PCD_ADS")
       !  #]
    END IF ! do_ReadMieAssimPCD

    IF (do_ReadRayleighAssimPCD) THEN
       !  #[ DS 15
       call logmsg(log_info,"start reading L2BC%Rayleigh_Assim_PCD_ADS")

       IF (associated(L2BC%Rayleigh_Assim_PCD_ADS)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "the L2BC%Rayleigh_Assim_PCD_ADS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L2BC%Rayleigh_Assim_PCD_ADS(NumRayleighWindResults),&
                stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL2BCfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF
       
       do i=1,NumRayleighWindResults
          call Init_L2C_Rayleigh_AssimPCD_ADS(L2BC%Rayleigh_Assim_PCD_ADS(i))
       end do
    
       if (NumRayleighWindResults .gt. 0) then
          call seek_dataset(L2BC_Headers%SPH%Rayleigh_Assim_PCD_DSD, &
               1, fileunit, &
               "L2C", "Rayleigh_Assim_PCD_ADS", error_flag)
          IF (error_flag .ne. no_error) goto 999
       end if

       do i=1,NumRayleighWindResults
          write(dsr_txt,*,err=998) i
          call logmsg(log_debug,&
                      "reading L2BC%Rayleigh_Assim_PCD_ADS dataset nr. "//&
                      trim(adjustl(dsr_txt)))

          ! store the reading start location
          !inquire(unit=fileunit,nextrec=pos_start)
          call GetFilePointer(fileunit, pos_start, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          call Read_L2C_Rayleigh_AssimPCD_ADS(fileunit,&
                            L2BC%Rayleigh_Assim_PCD_ADS(i), error_flag)
          IF (error_flag .ne. no_error) goto 999
          
          ! store the reading stop location
          !inquire(unit=fileunit,nextrec=pos_end)
          call GetFilePointer(fileunit, pos_end, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          nbytes_expected = GetByteSize_L2C_RaylAssPCD_ADS()
          call verify_dataset_nbytes(L2BC_Headers%SPH%Rayleigh_Assim_PCD_DSD,&
                                  pos_start, pos_end, nbytes_expected, &
                                  "L2C", "Rayleigh_Assim_PCD_ADS", error_flag)
          if (error_flag .ne. no_error) goto 999
       end do

       call logmsg(log_info,"done reading L2BC%Rayleigh_Assim_PCD_ADS")
       !  #]
    END IF ! do_ReadMieAssimPCD

    IF (do_ReadMieVecWind) THEN
       !  #[ DS 16
       call logmsg(log_info,"start reading L2BC%Mie_VecWind_MDS")

       IF (associated(L2BC%Mie_VecWind_MDS)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "the L2BC%Mie_VecWind_MDS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L2BC%Mie_VecWind_MDS(NumMieWindResults),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL2BCfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF
       
       do i=1,NumMieWindResults
          call Init_L2C_MieVec_MDS(L2BC%Mie_VecWind_MDS(i))
       end do

       if (NumMieWindResults .gt. 0) then
          call seek_dataset(L2BC_Headers%SPH%Mie_VecWind_DSD, 1, fileunit, &
               "L2C", "Mie_VecWind_MDS", error_flag)
          IF (error_flag .ne. no_error) goto 999
       end if

       do i=1,NumMieWindResults
          write(dsr_txt,*,err=998) i
          call logmsg(log_debug,"reading L2BC%Mie_VecWind_MDS dataset nr. "//&
               trim(adjustl(dsr_txt)))

          ! store the reading start location
          !inquire(unit=fileunit,nextrec=pos_start)
          call GetFilePointer(fileunit, pos_start, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          call Read_L2C_MieVec_MDS(fileunit,L2BC%Mie_VecWind_MDS(i),&
                                   error_flag)
          IF (error_flag .ne. no_error) goto 999

          ! store the reading stop location
          !inquire(unit=fileunit,nextrec=pos_end)
          call GetFilePointer(fileunit, pos_end, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          nbytes_expected = Get_ByteSize_L2C_MieVec_MDS()
          call verify_dataset_nbytes(L2BC_Headers%SPH%Mie_VecWind_DSD,&
                                  pos_start, pos_end, nbytes_expected, &
                                  "L2C", "Mie_VecWind_MDS", error_flag)
          if (error_flag .ne. no_error) goto 999
       end do

       call logmsg(log_info,"done reading L2BC%Mie_VecWind_MDS")
       !  #]
    END IF ! do_ReadMieVecWind

    IF (do_ReadRaylvecWind) THEN
       !  #[ DS 17
       call logmsg(log_info,"start reading L2BC%Rayleigh_VecWind_MDS")

       IF (associated(L2BC%Rayleigh_VecWind_MDS)) THEN
          call logmsg(log_error,"Error in ReadL2BCfile_DBL: "//&
               "the L2BC%Rayleigh_VecWind_MDS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L2BC%Rayleigh_VecWind_MDS(NumRayleighWindResults), &
                stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL2BCfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF
       
       do i=1,NumRayleighWindResults
          call Init_L2C_RayleighVec_MDS(L2BC%Rayleigh_VecWind_MDS(i))
       end do
    
       if (NumRayleighWindResults .gt. 0) then
          call seek_dataset(L2BC_Headers%SPH%Rayleigh_VecWind_DSD, &
               1, fileunit, &
               "L2C", "Rayleigh_VecWind_MDS", error_flag)
          IF (error_flag .ne. no_error) goto 999
       end if

       do i=1,NumRayleighWindResults
          call logmsg(log_debug,&
                   "reading L2BC%Rayleigh_VecWind_MDS dataset nr. "//&
                   trim(adjustl(dsr_txt)))

          ! store the reading start location
          !inquire(unit=fileunit,nextrec=pos_start)
          call GetFilePointer(fileunit, pos_start, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          call Read_L2C_RayleighVec_MDS(fileunit,L2BC%Rayleigh_VecWind_MDS(i),&
                                     error_flag)
          IF (error_flag .ne. no_error) goto 999
          
          ! store the reading stop location
          !inquire(unit=fileunit,nextrec=pos_end)
          call GetFilePointer(fileunit, pos_end, error_flag)
          if (error_flag .ne. no_error) goto 999 ! abort writing the file
          
          nbytes_expected = Get_ByteSize_L2C_RaylVec_MDS()
          call verify_dataset_nbytes(L2BC_Headers%SPH%Rayleigh_VecWind_DSD,&
                                  pos_start, pos_end, nbytes_expected, &
                                  "L2C", "Rayleigh_VecWind_MDS", error_flag)
          if (error_flag .ne. no_error) goto 999
       end do

       call logmsg(log_info,"done reading L2BC%Rayleigh_VecWind_MDS")
       !  #]
    END IF ! do_ReadRaylvecWind

    call CloseDirectBinaryFile(fileunit, error_flag)
    IF (error_flag .ne. no_error) return
    call logmsg(log_progress,&
         "done reading "//trim(L2BC_string)//" datafile")

    return

998 call logmsg(log_error,"Error in ReadL2BCfile_DBL: could not convert "//&
         "DataSetRecord_to_read integer into a string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ABORTING subroutine ReadL2BCfile_DBL")

    ! note that we already have an error here that should be reported!
    ! calling CloseDirectBinaryFile may actually yield no_error
    ! and thus mask the error to be reported. Therefore a different
    ! error_flag variable is used in this next call.
    call CloseDirectBinaryFile(fileunit, error_flag2)
    return

  end subroutine ReadL2BCfile_DBL
    !  #]
  !---------------------------------
end module ReadL2BCdata
