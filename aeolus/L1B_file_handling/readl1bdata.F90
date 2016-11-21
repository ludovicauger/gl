module ReadL1Bdata
  !  #[ Description:
  !
  !     a module to read the 2 files describing the L1B product
  !     of the Aeolus instrument
  !
  ! created:     27-06-2005 by J. de Kloe, KNMI
  !
  ! Modifications:
  !   16-Sep-2005  D. Tan      Upgrade to DLR TDS v1.2 (Aug 2005)
  !   29-Sep-2005  J. de Kloe  MPH/SPH improvements
  !   26-Okt-2005  J. de Kloe  repaired memory leaks
  !   30-Nov-2005  P. Poli     Fixed bug on optnl. arg. in ReadL1Bfile
  !   12-Dec-2005  D. Tan      Change defaults for optnl.arg. in ReadL1Bfile
  !   03-Jan-2006  J. de Kloe  small interface change in xml_module
  !   11-Jan-2006  J. de Kloe  added the new DateTime type
  !   21-Feb-2006  P. Poli     Upgrade to DLR TDS Nov 2005
  !   27-Feb-2006  D. Tan      Restore check on size of ref_pulse arrays.
  !   02-Mar-2006  J. de Kloe  adapted to changed XML_module
  !   28-Mar-2006  P. Poli     Upgrade to DLR IODD AE.TN.DLR.APM-L1B.150206
  !   09-May-2006  D. Tan      Generalize size checks to any N_Meas
  !   12-May-2006  D. Tan      Null use of ParKind1 module
  !   31-Jul-2006  J. de Kloe  renamed set_file_pointer to SetFilePointer
  !                            and advance_file_pointer to AdvanceFilePointer
  !   17-Aug-2006  P. Poli     Removed obsolete variables
  !   03-Nov-2006  P. Poli     upgrade to L1BP v1.04
  !   06-Nov-2006  P. Poli     added mods to handle IODD mistake
  !   20-Nov-2006  D. Tan      upgrade to L1BP v1.04, post-FAT 20061114
  !   23-Mar-2007  J. de Kloe  passing workaround flag to Read_MPH_KVT()
  !                            routine to allow it to report a warning
  !                            in stead of an error.
  !   07-May-2007  J. de Kloe  moved dsd handling into Read_L1B_SPH_KVT
  !                            and adapted to enable reading L1BP v1.06 files
  !   07-Jun-2007  J. de Kloe  adapted to changed xml interface
  !                            and removed xml workarounds
  !   15-Jun-2007  J. de Kloe  changed VersioNumber handling to use integers
  !                            to easier allow a check like version .ge. 1.06
  !   31-Aug-2007  P. Poli     modified ReadL1Bfile to allow using L1B header
  !                            information from another datastructure
  !                            change L1B_DataType to L1B_BRC_DataType and
  !                            L1B_HDR_DataType
  !   18-Oct-2007  J. de Kloe  added a nullify and fixed an intent
  !   13-Nov-2007  J. de Kloe  added check for xmlns attribute in xml file
  !   16-Jan-2008  J. de Kloe  phase out integer kind i_
  !   21-Feb-2008  J. de Kloe  adapted to L1B v1.09, and made the workarounds
  !                            that are used for xml handling explicit
  !   12-Mar-2008  J. de Kloe  adapted to changed interface of DirectBinaryIO
  !   25-Sep-2008  J. de Kloe  adapted to L1B v1.11
  !   27-Oct-2008  J. de Kloe  adapted interface of Init_L1B_BRC_DataStructure
  !   07-Nov-2008  J. de Kloe  updated to Dorits L1B product version 5.00
  !   17-Nov-2008  J. de Kloe  adapted to L1B v1.12
  !   26-Jan-2009  J. de Kloe  updated to Dorits L1B product versions 5.01/2
  !   06-May-2009  J. de Kloe  add a check to prevent use of outdated L1B files
  !   13-Jul-2009  J. de Kloe  add IODD_major_version and IODD_minor_version
  !                            to the interface of ReadL1Bfile_HDR
  !   13-Jul-2009  J. de Kloe  adapt to L1B v5.04 file format 
  !   25-Jun-2010  J. de Kloe  reorganised: added l1b_miecorepars dataset, 
  !                            phase out is_available switches, changed  
  !                            print statements into logmsg calls,
  !                            phase out Verbosity switch
  !   23-Jul-2010 J. de Kloe   implemented use of GetByteSize functions for
  !                            size checking for several datasets
  !   18-Nov-2010 J. de Kloe   adapted to L1B v5.06, IODD v.3.11
  !   01-Dec-2010 J. de Kloe   added 2 logmsg calls around Read_L1B_PCD
  !   04-Jan-2010 J. de Kloe   adapted to L1B v5.07, IODD v.3.12
  !   22-Mar-2011 J. de Kloe   import get_N_Meas_Max and get_NF_Order_Max 
  !                            from the L1B_SPH module
  !   23-Mar-2011 J. de Kloe   phase out pre v5.07 L1B files
  !   23-Mar-2011 J. de Kloe   phase out the old verbosity switch
  !   24-Mar-2011 J. de Kloe   added sanity checks on N_Meas_Max 
  !                            and NF_Order_Max
  !   28-Mar-2011 J. de Kloe   adapt to changed datasetdescriptor interface
  !   13-Apr-2011 J. de Kloe   added warning on reading 1st DSR only for 
  !                            Cal_ADS and MieCorePars_ADS
  !   23-May-2011 J. de Kloe   remove workarounds for MainProductHeader
  !   07-Jul-2011 J. de Kloe   remove workarounds to read old L1B file versions
  !   04-Oct-2011 J. de Kloe   some small corrections to allow reading the 
  !                            IODD version contained in the L1B HDR file 
  !                            namespace.
  !   03-Nov-2011 J. de Kloe   adapt to L1B v6.00 and remove workarounds
  !                            for older L1B versions
  !   23-Feb-2012 J. de Kloe   remove some unused subroutine parameters
  !   06-Jan-2012 M. Rennie    Added CloseReadL1BfileModule
  !   20-Jun-2012 J. de Kloe   adapt to changed interfaces
  !   27-Nov-2012 J. de Kloe   remove no longer needed init_KVT_module routine
  !   27-Feb-2014 J. de Kloe   adapt to changes in DirectBinary module
  !   06-Mar-2014 J. de Kloe   move to buffering file IO for binary files
  !   04-Nov-2014 J. de Kloe   add workaround for new baseline field in MPH
  !   04-Dec-2014 J. de Kloe   split schema namespace and version
  !                            as required by AE-IPF-191
  !   23-Feb-2015 M. Rennie    set workaround_no_baseline to false
  !   05-Mar-2015 J. de Kloe   bug fix in error_flag handling
  !   25-Jun-2015 J. de Kloe   bugfix in handling of CAL and MieCorePars DSRs
  !   06-Jul-2015 J. de Kloe   remove no longer needed switch
  !                            Allow_Old_L1B_FileFormats
  !   08-Jul-2015 J. de Kloe   add cross_check_fh_mph_datetimes
  !   19-Nov-2015 J. de Kloe   change log levels as suggested by PDGS
  !
  !  #]
  !  #[ Modules used:

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_DataStructure, only: L1B_HDR_DataType, L1B_BRC_DataType
  USE DataSetDescriptor, only: verify_dataset_nbytes, seek_dataset, &
       get_size_of_one_dsr, get_start_of_ds, get_end_of_ds, &
       get_nr_of_dataset_records
  USE L1B_Geoloc_ADS, only: Init_L1B_Geoloc_ADS, Read_L1B_Geoloc_ADS, &
                            GetByteSize_L1B_Geoloc_ADS
  USE L1B_PCD_ADS, only: Init_L1B_PCD_ADS, Read_L1B_PCD_ADS, &
                         GetByteSize_L1B_PCD_ADS
  USE L1B_GWD_ADS, only: Init_L1B_GWD_ADS, Read_L1B_GWD_ADS, &
                          Get_ByteSize_L1B_GWD_ADS
  USE L1B_Meas_ADS, only: Init_L1B_Meas_ADS, Read_L1B_Meas_ADS, &
                          GetByteSize_L1B_Meas_ADS
  USE L1B_MieCorePars_ADS, only: Init_L1B_MieCorePars_ADS, &
                                 Read_L1B_MieCorePars_ADS, &
                                 GetByteSize_L1B_MieCorePars_ADS
  USE L1B_US_MDS, only: Init_L1B_US_MDS, Read_L1B_US_MDS, &
                        GetByteSize_L1B_US_MDS
  USE L1B_WV_MDS, only: Init_L1B_WV_MDS, Read_L1B_WV_MDS, &
                        GetByteSize_L1B_WV_MDS
  USE L1B_Cal_ADS, only: Init_L1B_Cal_ADS, Read_L1B_Cal_ADS, &
                         GetByteSize_L1B_Cal_ADS
  USE L1B_SPH, only: Print_L1B_SPH, Read_L1B_SPH_KVT, &
                     Get_L1B_SPH_from_xml_tree, &
                     get_N_Meas_Max, get_NF_Order_Max
  USE FixedHeader, only: Print_FH, FH_type, Get_FH_from_xml_tree,&
                         file_type_L1B_N
  USE MainProductHeader, only: Print_MPH, MPH_type, &
                               Get_MPH_from_xml_tree, &
                               Read_MPH_from_KVT
  USE cross_check_fh_mph, only: cross_check_fh_mph_datetimes
  
  USE XML_module, only: Init_XML, xml_load_file, delete_xml_tree, &
                        xml_tree_print, xml_node_type, xml_node_get_string, &
                        xml_check_node_exists, ee_h_name, &
                        xml_tree_get_namespace, uri_ns_header, &
                        xml_tree_get_schema_version
  USE KVT_module, only: max_str_len, read_kvt_string, read_spare_kvt_string
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module, &
                            OpenDirectBinaryFile, CloseDirectBinaryFile, &
                            read_int1_from_bin_file, &
                            read_logical1_from_bin_file, GetFilePointer, &
                            SetFilePointer, AdvanceFilePointer, &
                            BigEndian, DirectBinaryIO_fileunit_type

  USE EE_CFI_Datatypes, only: GetIntAl, DateTimeType,&
                            read_DateTime_from_bin_file, &
                            read_FAdoxy_from_bin_file, FAdoxy, &
                            read_IntAl_from_bin_file, IntAl, &
                            read_IntAs_from_bin_file, IntAs, &
                            read_IntAuc_from_bin_file, IntAuc, &
                            read_IntAul_from_bin_file, IntAul, &
                            IntAd

  USE ErrorHandler, only: no_error, error_programming, &
                          error_opening_file, error_reading_file,&
                          error_writing_file, error_allocate
  USE LunManager, only: get_lun, free_lun
  USE c_support, only: get_filesize
  USE StringTools, only: Split_path_and_filename
  USE AeolusConstants, only: N_range_gates
  USE AeolusConstants, only: iodd_version_L1B_N
  USE Logging, only: logmsg, &
                     log_debug,log_info,log_progress,log_warn,log_error
  USE numerics, only: i8_
  !  #]  
  !  #[ Parameter/Variable/Type declarations

  implicit none

  integer, parameter :: N_reference_pulse_Max = 1003

  ! make all module contents private, unless explicitely stated otherwise
  private

  ! remember the initialisation state of the module
  logical, save :: module_is_initialised = .false.

  !  #]
  !  #[ Module interface
  public :: ReadL1Bfile, InitReadL1BfileModule
  !  #]
contains
  !---------------------------------
  subroutine InitReadL1BfileModule(error_flag)
    !  #[
    integer,           intent(out) :: error_flag

    error_flag = no_error

    call Init_DirectBinaryIO_module(FileByteOrder=BigEndian,&
                                    error_flag=error_flag)
    if (error_flag .ne. no_error) return

    call Init_XML(error_flag)
    IF (error_flag .ne. no_error) return

    module_is_initialised = .true.

  end subroutine InitReadL1BfileModule
    !  #]
  subroutine ReadL1Bfile(L1B_Headers, filename, error_flag, L1B, Which_DSR, &
       ReadAll, ReadHeaders, ReadGeoloc, ReadPCD, ReadGWD, ReadMeas, &
       ReadMieCorePars, ReadCal, ReadUS, ReadWV)
    !  #[

    TYPE(L1B_HDR_DataType),intent(inout) :: L1B_Headers
    character(len=*),      intent(in)    :: filename ! without extension
    integer,               intent(out)   :: error_flag
    TYPE(L1B_BRC_DataType), optional, intent(inout) :: L1B
    integer,     optional, intent(in)    :: Which_DSR
    logical,     optional, intent(in)    :: ReadAll ! headers and datasets
    logical,     optional, intent(in)    :: ReadHeaders
    logical,     optional, intent(in)    :: ReadGeoloc
    logical,     optional, intent(in)    :: ReadPCD
    logical,     optional, intent(in)    :: ReadGWD
    logical,     optional, intent(in)    :: ReadMeas
    logical,     optional, intent(in)    :: ReadMieCorePars
    logical,     optional, intent(in)    :: ReadCal
    logical,     optional, intent(in)    :: ReadUS
    logical,     optional, intent(in)    :: ReadWV

    ! local variables
    character(len=max_str_len)         :: filename_hdr
    character(len=max_str_len)         :: filename_dbl
    character(len=max_str_len)         :: l1b_file_path
    character(len=max_str_len)         :: l1b_file_bare_name
    logical                            :: do_ReadHeaders

    ! init
    error_flag = no_error

    IF (.not. module_is_initialised) THEN
       call logmsg(log_error,"ERROR in ReadL1Bfile: "//&
            "the ReadL1Bdata module should be initialised before use !")
       error_flag = error_programming
       return
    END IF

    ! for debugging only (its better to do this in the test program!)
    ! call Init_Logging(Stdout_Log_Level_txt="DEBUG",&
    !                   Stderr_Log_Level_txt="NOOP",&
    !                   error_flag=error_flag)

    filename_hdr = trim(filename)//".HDR"
    filename_dbl = trim(filename)//".DBL"

    do_ReadHeaders = .false.
    IF (present(ReadHeaders)) do_ReadHeaders = ReadHeaders
    IF (present(ReadAll)) THEN
       IF (ReadAll) do_ReadHeaders = .true.
    END IF

    IF (do_ReadHeaders) THEN
       call logmsg(log_debug,"Starting ReadL1Bfile_HDR")

       ! needs to be called just once per set of HDR/DBL files
       call ReadL1Bfile_HDR(L1B_Headers, filename_hdr, &
                            error_flag)
       IF (error_flag .ne. no_error) return

       ! sanity check on the filename
       call Split_path_and_filename(path_and_filename=filename,&
                                    path=l1b_file_path,&
                                    filename=l1b_file_bare_name)
       IF (trim(L1B_Headers%FH%File_Name) .ne. trim(l1b_file_bare_name)) THEN
          call logmsg(log_warn,"Warning in ReadL1Bfile: L1B filename "//&
               "differs from the name specified in the Fixed Header. "//&
               "Possibly this file was renamed?")
       END IF
    END IF

    call logmsg(log_debug,"Starting ReadL1Bfile_DBL")

    ! needs to be called for every BRC present in a set of HDR/DBL files
    call ReadL1Bfile_DBL(L1B_Headers, filename_dbl, &
         error_flag, &
         L1B, Which_DSR, &
         ReadAll, do_ReadHeaders, ReadGeoloc, ReadPCD, ReadGWD, ReadMeas, &
         ReadMieCorePars, ReadCal, ReadUS, ReadWV)
    IF (error_flag .ne. no_error) return

    return

  end subroutine ReadL1Bfile
    !  #]
  !---------------------------------
  ! private routines
  subroutine ReadL1Bfile_HDR(L1B_Headers, filename_hdr, error_flag)
    !  #[ read all XML values

    TYPE(L1B_HDR_DataType),intent(inout) :: L1B_Headers
    character(len=*),      intent(in)    :: filename_hdr
    integer,               intent(out)   :: error_flag

    ! local variables
    character(len=256)           :: path
    type(xml_node_type), pointer :: xml_tree
    character(len=256)           :: xml_namespace_L1B
    character(len=256)           :: xml_namespace_uri
    character(len=256)           :: schemaversion
    character(len=256)           :: exp_schemaversion

    ! init
    error_flag = no_error
    nullify(xml_tree)

    IF (.not. module_is_initialised) THEN
       call logmsg(log_error,"ERROR in ReadL1Bfile_HDR: "//&
            "the ReadL1Bdata module should be initialised before use !")
       error_flag = error_programming
       return
    END IF

    call logmsg(log_progress, "ReadL1Bfile_HDR: Reading L1B header file...")

    call xml_load_file(filename_hdr, xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    ! define which xml namespace should be present
    !example: xmlns="http://www.esa.int/schemas/ae/ALD_U_N_2B_01.01"
    !uri_ns_header    ! defined in xml_module
    !file_type_L2B_N  ! defined in FixedHeader
    !iodd_version_L2B ! defined in AeolusConstants

    ! assume the current xmlns string
    xml_namespace_L1B = trim(uri_ns_header)//trim(file_type_L1B_N)
    exp_schemaversion = iodd_version_L1B_N
    
    ! retrieve the xml namespace string
    xml_namespace_uri(:) = ' '
    call xml_tree_get_namespace(xml_tree,xml_namespace_uri,error_flag)
    if (error_flag .ne. no_error) then
       call logmsg(log_error,"ERROR in ReadL1Bfile_HDR: "//&
            "could not find xmlns attribute in the root tag "//&
            "of file: "//trim(filename_hdr))
       return
    end if

    ! check whether this namespace is what we expect
    if (trim(xml_namespace_L1B) .ne. trim(xml_namespace_uri)) then
       error_flag = error_reading_file
       call logmsg(log_error,"ERROR in ReadL1Bfile_HDR: "//&
            "expected an xmlns attribute with content: "//&
            trim(xml_namespace_L1B)//", but found an "//&
            "xmlns attribute with content: "//&
            trim(xml_namespace_uri)//". This input file is "//&
            "not compatible with the current software!")
       return
    end if

    ! retrieve the schemaversion attribute
    call xml_tree_get_schema_version(xml_tree, schemaversion, error_flag)
    if (error_flag .ne. no_error) then
       call logmsg(log_error,"ERROR in ReadL1Bfile_HDR: "//&
                   "could not find schemaversion attribute in the root tag "//&
                   "of file: "//trim(filename_hdr))
       return
    end if

    ! check whether the schemaversion is what we expect
    if (trim(schemaversion) .ne. trim(exp_schemaversion)) then
       call logmsg(log_warn,"WARNING in ReadL1Bfile_HDR: "//&
                   "expected a schemaversion attribute with content: "//&
                   trim(exp_schemaversion)//", but found a "//&
                   "schemaversion attribute with content: "//&
                   trim(schemaversion)//". This input file may "//&
                   "not be compatible with the current software!")
    end if
    
    call logmsg(log_debug,"ReadL1Bfile_HDR: the xml file was "//&
                          "successfully read")
    
    !------------------------------
    ! copying the FH XML elements
    !------------------------------
    call logmsg(log_info,"copying items to the FH datastructure")
    IF (.not. associated(L1B_Headers%FH)) THEN
       call logmsg(log_error,"Error in ReadL1Bfile_DBL: "//&
            "L1B_Headers%FH seems not associated ! "//&
            "this should have been done in Init_L1B_HDR_DataStructure")
       error_flag = error_programming
       return
    ENDIF
    path = "/"//ee_h_name
    call Get_FH_from_xml_tree(xml_tree, path, L1B_Headers%FH, error_flag)
    IF (error_flag .ne. no_error) return

    !------------------------------
    ! copying the MPH XML elements
    !------------------------------
    call logmsg(log_info,"copying items to the MPH datastructure")

    IF (.not. associated(L1B_Headers%MPH)) THEN
       call logmsg(log_error,"Error in ReadL1Bfile_DBL: "//&
            "L1B_Headers%MPH seems not associated ! "//&
            "this should have been done in Init_L1B_HDR_DataStructure")
       error_flag = error_programming
       return
    ENDIF

    call Get_MPH_from_xml_tree(xml_tree, path, L1B_Headers%MPH, error_flag,&
                               workaround_no_baseline=.false.)
    IF (error_flag .ne. no_error) return

    call cross_check_fh_mph_datetimes(L1B_Headers%FH, L1B_Headers%MPH, &
                                      filename_hdr, error_flag)
    IF (error_flag .ne. no_error) return

    
    !------------------------------
    ! copying the SPH XML elements (with DSD's)
    !------------------------------
    call logmsg(log_info,"copying items to the L1B SPH datastructure")

    IF (.not. associated(L1B_Headers%SPH)) THEN
       call logmsg(log_error,"Error in ReadL1Bfile_DBL: "//&
            "L1B_Headers%SPH seems not associated ! "//&
            "this should have been done in Init_L1B_HDR_DataStructure")
       error_flag = error_programming
       return
    ENDIF
    call Get_L1B_SPH_from_xml_tree(xml_tree, path, L1B_Headers%SPH, &
                                   error_flag)
    IF (error_flag .ne. no_error) return

    !------------------------------
    ! done
    !------------------------------
    call logmsg(log_debug,"deallocating xml tree")

    call delete_xml_tree(xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    call logmsg(log_progress, "done with reading L1B header file")

  end subroutine ReadL1Bfile_HDR
    !  #]
  subroutine ReadL1Bfile_DBL(L1B_Headers, filename_dbl, error_flag,&
       L1B, Which_DSR, &
       ReadAll, ReadHeaders, ReadGeoloc, ReadPCD, ReadGWD, ReadMeas, &
       ReadMieCorePars, ReadCal, ReadUS, ReadWV)
    !  #[ read all SVT and binary values

    TYPE(L1B_HDR_DataType),intent(inout) :: L1B_Headers
    character(len=*),      intent(in)    :: filename_dbl
    integer,               intent(out)   :: error_flag
    TYPE(L1B_BRC_DataType), optional, intent(inout) :: L1B
    ! this routine may also be used to read an additional dataset,
    ! while others are already in memory. For example you may want
    ! to read the US dataset, when WV is already available.
    ! Therefore L1B should have intent(inout).
    integer,     optional, intent(in)    :: Which_DSR
    logical,     optional, intent(in)    :: ReadAll ! headers and datasets
    logical,     optional, intent(in)    :: ReadHeaders
    logical,     optional, intent(in)    :: ReadGeoloc
    logical,     optional, intent(in)    :: ReadPCD
    logical,     optional, intent(in)    :: ReadGWD
    logical,     optional, intent(in)    :: ReadMeas
    logical,     optional, intent(in)    :: ReadMieCorePars
    logical,     optional, intent(in)    :: ReadCal
    logical,     optional, intent(in)    :: ReadUS
    logical,     optional, intent(in)    :: ReadWV

    ! local variables
    integer            :: AllocStatus, error_flag2
    !integer            :: fileunit
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit
    integer            :: N_Meas_Max, NF_Order_Max
    integer            :: DataSetRecord_to_read
    character(len=30)  :: dsr_txt
    integer(i8_)       :: pos_start, pos_end
    integer            :: nbytes_expected

    ! switches to copy the optional input switches to
    logical            :: do_ReadHeaders
    logical            :: do_ReadGeoloc
    logical            :: do_ReadPCD
    logical            :: do_ReadGWD
    logical            :: do_ReadMeas
    logical            :: do_ReadMieCorePars
    logical            :: do_ReadCal
    logical            :: do_ReadUS
    logical            :: do_ReadWV

    ! to be phased out 
    !logical :: workaround_pre_5_06

    ! init
    error_flag = no_error
    N_Meas_Max = 0
    NF_Order_Max = 0

    IF (.not. module_is_initialised) THEN
       call logmsg(log_error,"ERROR in ReadL1Bfile_DBL: "//&
            "the ReadL1Bdata module should be initialised before use !")
       error_flag = error_programming
       return
    END IF

    DataSetRecord_to_read = 1 ! by default just read the 1st dataset
    IF (present(Which_DSR)) THEN
       DataSetRecord_to_read = Which_DSR
    END IF

    do_ReadHeaders     = .false.
    do_ReadGeoloc      = .false.
    do_ReadPCD         = .false.
    do_ReadGWD         = .false.
    do_ReadMeas        = .false.
    do_ReadMieCorePars = .false.
    do_ReadCal         = .false.
    do_ReadUS          = .false.
    do_ReadWV          = .false.

    IF (present(ReadAll)) THEN
       do_ReadHeaders     = .true.
       do_ReadGeoloc      = .true.
       do_ReadPCD         = .true.
       do_ReadGWD         = .true.
       do_ReadMeas        = .true.
       do_ReadMieCorePars = .true.
       do_ReadCal         = .true.
       do_ReadUS          = .true.
       do_ReadWV          = .true.
    END IF

    IF (present(ReadHeaders    )) do_ReadHeaders     = ReadHeaders
    IF (present(ReadGeoloc     )) do_ReadGeoloc      = ReadGeoloc
    IF (present(ReadPCD        )) do_ReadPCD         = ReadPCD
    IF (present(ReadGWD        )) do_ReadGWD         = ReadGWD
    IF (present(ReadMeas       )) do_ReadMeas        = ReadMeas
    IF (present(ReadMieCorePars)) do_ReadMieCorePars = ReadMieCorePars
    IF (present(ReadCal        )) do_ReadCal         = ReadCal
    IF (present(ReadUS         )) do_ReadUS          = ReadUS
    IF (present(ReadWV         )) do_ReadWV          = ReadWV

    ! if nothing was selected to be read, just read everything
    IF ( .not. do_ReadHeaders     .and. &
         .not. do_ReadGeoloc      .and. &
         .not. do_ReadPCD         .and. &
         .not. do_ReadGWD         .and. &
         .not. do_ReadMeas        .and. &
         .not. do_ReadMieCorePars .and. &
         .not. do_ReadCal         .and. &
         .not. do_ReadUS          .and. &
         .not. do_ReadWV                 ) THEN
       do_ReadHeaders     = .true.
       do_ReadGeoloc      = .true.
       do_ReadPCD         = .true.
       do_ReadGWD         = .true.
       do_ReadMeas        = .true.
       do_ReadMieCorePars = .true.
       do_ReadCal         = .true.
       do_ReadUS          = .true.
       do_ReadWV          = .true.
    ENDIF

    write(dsr_txt,*,err=998) DataSetRecord_to_read
    call logmsg(log_progress, "Reading DSR #"//trim(adjustl(dsr_txt))//&
                " from L1B datafile: "//trim(filename_dbl))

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

       IF (.not. associated(L1B_Headers%MPH)) THEN
          call logmsg(log_error,"Error in ReadL1Bfile_DBL: "//&
               "L1B_Headers%MPH seems not associated ! "//&
               "this should have been done in Init_L1B_HDR_DataStructure")
          error_flag = error_programming
          return
       END IF
       
       call logmsg(log_debug,"ReadL1Bfile_DBL: calling Read_MPH_from_KVT")
       ! read the KVT values anyway, and compare them to what was
       ! read from the XML file, then replace the values from XML
       call Read_MPH_from_KVT(L1B_Headers%MPH, fileunit, error_flag, &
                              compare=.true., &
                              workaround_no_baseline=.false.)
       IF (error_flag .ne. no_error) return
       
       ! an extra consistency check
       ! this check is only possible if the FH is already loaded 
       IF (associated(L1B_Headers%FH)) THEN
          IF ( trim(L1B_Headers%MPH%PRODUCT) .ne. &
               trim(L1B_Headers%FH%File_Name)      ) THEN
             call logmsg(log_error,"ERROR in ReadL1Bfile_DBL: "//&
                  "headers are inconsistent! "//&
                  "FH File name seems not to match with MPH productname! "//&
                  "L1B%FH%File_Name = "//trim(L1B_Headers%FH%File_Name)//&
                  " L1B%MPH%PRODUCT  = "//trim(L1B_Headers%MPH%PRODUCT))
             error_flag = error_reading_file
             return
          END IF
       END IF
       
       !------------------------------
       ! read and/or compare SPH elements
       !------------------------------
       IF (.not. associated(L1B_Headers%SPH)) THEN
          call logmsg(log_error,"Error in ReadL1Bfile_DBL: "//&
               "L1B_Headers%SPH seems not associated ! "//&
               "this should have been done in Init_L1B_HDR_DataStructure")
          error_flag = error_programming
          return
       END IF
       
       call logmsg(log_debug,"ReadL1Bfile_DBL: calling Read_L1B_SPH_KVT")
       call Read_L1B_SPH_KVT(L1B_Headers%SPH,fileunit,&
                             error_flag, Compare=.true.)
       IF (error_flag .ne. no_error) return
       
       !  #]
    END IF ! do_ReadHeaders

    !------------------------------
    ! read the binary data sets 
    !------------------------------

    ! some code/checks only applicable to the binary datasets
    IF ( do_ReadGeoloc  .or.  do_ReadPCD     .or. &
         do_ReadGWD     .or.  do_ReadMeas    .or. &
         do_ReadMieCorePars .or. &
         do_ReadCal     .or.  do_ReadUS      .or. &
         do_ReadWV) THEN
       !  #[
       
       IF (.not. associated(L1B_Headers%SPH)) THEN
          call logmsg(log_error,"Error in ReadL1Bfile_DBL: "//&
               "L1B%SPH seems not associated ! "//&
               "elements from it are needed for before a binary "//&
               "dataset can be read!!")
          error_flag = error_programming
          return
       END IF

       N_Meas_Max = get_N_Meas_Max(L1B_Headers%SPH) ! actual num meas. used
       ! note: L1B_Headers%N_Max  is the array size used in the L1B product
       !       but it is sufficient to dimension our arrays with
       !       L1B_Headers%SPH%N_Meas_Max since the other elements are missing
       if (N_Meas_Max .eq. -1) then
          error_flag = error_reading_file
          call logmsg(log_error,"readl1bdata:get_N_Meas_Max failed")
          return
       end if

       NF_Order_Max = get_NF_Order_Max(L1B_Headers%SPH)
       if (NF_Order_Max .eq. -1) then
          error_flag = error_reading_file
          call logmsg(log_error,"readl1bdata:get_NF_Order_Max failed")
          return
       end if

       ! check that L1B data part is present       
       IF (.not.(present(L1B))) THEN
          call logmsg(log_error,"ERROR in ReadL1Bfile_DBL(): "//&
               "L1B data argument is missing")
          error_flag = error_programming
          return
       ENDIF

       !  #]
    END IF

    IF (do_ReadGeoloc) THEN
       !  #[

       ! note: each BRC will have this dataset
       ! see L1A Data Set Descriptors in section 5.2.1 of L1B IODD v.3-10

       ! REMARK: this structure uses an extra rangegate to store the
       ! top of the upper rangebin, and the regular rangegates to store
       ! the bottom of each rangegate

       IF (associated(L1B%Geoloc_ADS)) THEN
          call logmsg(log_error,"Error in ReadL1Bfile_DBL: "//&
               "the L1B%Geoloc_ADS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L1B%Geoloc_ADS,stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL1Bfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF

       call Init_L1B_Geoloc_ADS(L1B%Geoloc_ADS, N_meas_Max, &
                                int(N_range_gates+1), error_flag)
       IF (error_flag .ne. no_error) return

       call seek_dataset(L1B_Headers%SPH%Geolocation_DSD, &
                         DataSetRecord_to_read, &
                         fileunit=fileunit, &
                         file_type="L1B", &
                         dataset_name="Geoloc_ADS", &
                         error_flag=error_flag)
       IF (error_flag .ne. no_error) goto 999

       call logmsg(log_info,"reading L1B%Geoloc_ADS dataset nr. "//&
                   trim(adjustl(dsr_txt)))

       ! store the reading start location
       !inquire(unit=fileunit,nextrec=pos_start)
       call GetFilePointer(fileunit, pos_start, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       call logmsg(log_debug,"ReadL1Bfile_DBL: calling Read_L1B_Geoloc_ADS")
       call Read_L1B_Geoloc_ADS(fileunit, N_Meas_Max, int(N_range_gates+1),&
                                L1B%Geoloc_ADS,error_flag)
       IF (error_flag .ne. no_error) return

       ! store the reading stop location
       !inquire(unit=fileunit,nextrec=pos_end)
       call GetFilePointer(fileunit, pos_end, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       nbytes_expected = GetByteSize_L1B_Geoloc_ADS(L1B%Geoloc_ADS)
       call verify_dataset_nbytes(L1B_Headers%SPH%Geolocation_DSD,&
                                  pos_start, pos_end, nbytes_expected, &
                                  "L1B", "Geoloc_ADS", error_flag)
       if (error_flag .ne. no_error) goto 999

       call logmsg(log_info,"done reading L1B%Geoloc_ADS")

       !  #]
    END IF ! do_ReadGeoloc

    IF (do_ReadPCD) THEN
       !  #[
       ! note: each BRC will have this dataset
       ! see L1A Data Set Descriptors in section 6.2.1 of L1B IODD v.3-10

       IF (associated(L1B%PCD_ADS)) THEN
          call logmsg(log_error,"Error in ReadL1Bfile_DBL: "//&
               "the L1B%PCD_ADS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L1B%PCD_ADS,stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL1Bfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF

       call Init_L1B_PCD_ADS(L1B%PCD_ADS, N_meas_Max, int(N_range_gates), &
                             error_flag)
       IF (error_flag .ne. no_error) return

       call seek_dataset(L1B_Headers%SPH%Product_Conf_Data_DSD, &
                         DataSetRecord_to_read, &
                         fileunit, "L1B", "PCD_ADS", error_flag)
       IF (error_flag .ne. no_error) goto 999

       call logmsg(log_info,"reading L1B%PCD_ADS nr. "//&
                   trim(adjustl(dsr_txt)))

       ! store the reading start location
       !inquire(unit=fileunit,nextrec=pos_start)
       call GetFilePointer(fileunit, pos_start, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       call Read_L1B_PCD_ADS(L1B_Headers%SPH%Product_Conf_Data_DSD,&
                             fileunit, N_Meas_Max, &
                             int(N_range_gates),L1B%PCD_ADS,error_flag)
       IF (error_flag .ne. no_error) return

       ! store the reading stop location
       !inquire(unit=fileunit,nextrec=pos_end)
       call GetFilePointer(fileunit, pos_end, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file
       
       nbytes_expected     = GetByteSize_L1B_PCD_ADS(L1B%PCD_ADS)
       call verify_dataset_nbytes(L1B_Headers%SPH%Product_Conf_Data_DSD,&
                                  pos_start, pos_end, nbytes_expected, &
                                  "L1B", "PCD_ADS", error_flag)
       if (error_flag .ne. no_error) goto 999

       call logmsg(log_info,"done reading L1B%PCD_ADS")
       !  #]
    END IF ! do_ReadPCD
    
    IF (do_ReadGWD) THEN
       !  #[

       ! note: each BRC will have this dataset
       ! see L1A Data Set Descriptors in section 6.2.1 of L1B IODD v.3-10

       IF (associated(L1B%GWD_ADS)) THEN
          call logmsg(log_error,"Error in ReadL1Bfile_DBL: "//&
               "the L1B%GWD_ADS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L1B%GWD_ADS,stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL1Bfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF

       call Init_L1B_GWD_ADS(L1B%GWD_ADS, N_meas_Max, error_flag)
       IF (error_flag .ne. no_error) return

       call seek_dataset(L1B_Headers%SPH%Ground_Wind_Detection_DSD,&
                         DataSetRecord_to_read, &
                         fileunit=fileunit, &
                         file_type="L1B", &
                         dataset_name="GWD_ADS", &
                         error_flag=error_flag)
       IF (error_flag .ne. no_error) goto 999
          
       call logmsg(log_info,"reading L1B%GWD_ADS dataset nr. "//&
                   trim(adjustl(dsr_txt)))

       ! store the reading start location
       !inquire(unit=fileunit,nextrec=pos_start)
       call GetFilePointer(fileunit, pos_start, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       call Read_L1B_GWD_ADS(fileunit, N_Meas_Max, L1B%GWD_ADS, error_flag)
       IF (error_flag .ne. no_error) return

       ! store the reading stop location
       !inquire(unit=fileunit,nextrec=pos_end)
       call GetFilePointer(fileunit, pos_end, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       nbytes_expected = Get_ByteSize_L1B_GWD_ADS(L1B%GWD_ADS)
       call verify_dataset_nbytes(L1B_Headers%SPH%Ground_Wind_Detection_DSD,&
                                  pos_start, pos_end, nbytes_expected, &
                                  "L1B", "GWD_ADS", error_flag)
       if (error_flag .ne. no_error) goto 999

       call logmsg(log_info,"done reading L1B%GWD_ADS")

       !  #]
    END IF ! do_ReadGWD

    IF (do_ReadMeas) THEN
       !  #[
       ! note: each BRC will have this dataset
       ! see L1A Data Set Descriptors in section 6.2.1 of L1B IODD v.3-10

       IF (associated(L1B%Meas_ADS)) THEN
          call logmsg(log_error,"Error in ReadL1Bfile_DBL: "//&
               "the L1B%Meas_ADS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L1B%Meas_ADS,stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL1Bfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF

       call Init_L1B_Meas_ADS(L1B%Meas_ADS, N_meas_Max, int(N_range_gates), &
                              error_flag)
       IF (error_flag .ne. no_error) return

       call seek_dataset(L1B_Headers%SPH%Measurement_DSD, &
                         DataSetRecord_to_read, &
                         fileunit=fileunit, &
                         file_type="L1B", &
                         dataset_name="Meas_ADS", &
                         error_flag=error_flag)
       IF (error_flag .ne. no_error) goto 999

       call logmsg(log_info,"reading L1B%Meas_ADS nr. "//&
                   trim(adjustl(dsr_txt)))
       
       ! store the reading start location
       !inquire(unit=fileunit,nextrec=pos_start)
       call GetFilePointer(fileunit, pos_start, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       call Read_L1B_Meas_ADS(fileunit, N_Meas_Max, int(N_range_gates), &
                              L1B%Meas_ADS, error_flag)
       IF (error_flag .ne. no_error) return

       ! store the reading stop location
       !inquire(unit=fileunit,nextrec=pos_end)
       call GetFilePointer(fileunit, pos_end, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       nbytes_expected = GetByteSize_L1B_Meas_ADS(L1B%Meas_ADS)
       call verify_dataset_nbytes(L1B_Headers%SPH%Measurement_DSD,&
                                  pos_start, pos_end, nbytes_expected, &
                                  "L1B", "Meas_ADS", error_flag)
       if (error_flag .ne. no_error) goto 999

       call logmsg(log_info,"done reading L1B%Meas_ADS")
       !  #]
    END IF ! do_ReadMeas

    IF (do_ReadMieCorePars) THEN
       !  #[
       ! note: there will be allways just one dataset of this type
       ! no matter how many BRCs are present.
       ! (see table 6-54 in section 6.2.1 of the L1B IODD v3-10)

       if (DataSetRecord_to_read .gt. 1) then
          ! warn on the hardcoded exception for this DSR
          call logmsg(log_error,"ERROR in ReadL1Bfile_DBL: "//&
               "reading MieCorePars_ADS is only possible for DSR=1 "//&
               "since there will just be one copy of this DS "//&
               "in any L1B product file. "//&
               "Current requested dsr number is "//&
               trim(adjustl(dsr_txt)))
          error_flag = error_reading_file
          return
       end if

       IF (associated(L1B%MieCorePars_ADS)) THEN
          call logmsg(log_error,"Error in ReadL1Bfile_DBL: "//&
               "the L1B%MieCorePars_ADS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L1B%MieCorePars_ADS,stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL1Bfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF

       call Init_L1B_MieCorePars_ADS(L1B%MieCorePars_ADS, error_flag)
       IF (error_flag .ne. no_error) return

       ! there will always be just a single datasetrecord for this one
       ! so it should be safe to hardcode DataSetRecord_to_read to be 1 here
       call seek_dataset(L1B_Headers%SPH%Mie_Core_Params_DSD, &
                         DataSetRecord_to_read=1, fileunit=fileunit, &
                         file_type="L1B", dataset_name="Mie_Core_Params_ADS", &
                         error_flag=error_flag)
       IF (error_flag .ne. no_error) goto 999

       call logmsg(log_info,"reading L1B%MieCorePars_ADS")

       ! store the reading start location
       !inquire(unit=fileunit,nextrec=pos_start)
       call GetFilePointer(fileunit, pos_start, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       call Read_L1B_MieCorePars_ADS(L1B%MieCorePars_ADS, fileunit, error_flag)
       IF (error_flag .ne. no_error) return

       ! store the reading stop location
       !inquire(unit=fileunit,nextrec=pos_end)
       call GetFilePointer(fileunit, pos_end, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       nbytes_expected = GetByteSize_L1B_MieCorePars_ADS()
       call verify_dataset_nbytes(L1B_Headers%SPH%Mie_Core_Params_DSD,&
                                  pos_start, pos_end, nbytes_expected, &
                                  "L1B", "MieCorePars_ADS", error_flag)
       if (error_flag .ne. no_error) goto 999

       call logmsg(log_info,"done reading L1B%MieCorePars_ADS")
       !  #]
    END IF

    IF (do_ReadCal) THEN
       !  #[
       ! note: there will be allways just one dataset of this type
       ! no matter how many BRCs are present.
       ! (see table 6-54 in section 6.2.1 of the L1B IODD v3-10)

       if (DataSetRecord_to_read .gt. 1) then
          ! warn on the hardcoded exception for this DSR
          call logmsg(log_error,"ERROR in ReadL1Bfile_DBL: "//&
               "reading Cal_ADS is only possible for DSR=1 "//&
               "since there will just be one copy of this DS "//&
               "in any L1B product file. "//&
               "Current requested dsr number is "//&
               trim(adjustl(dsr_txt)))
          error_flag = error_reading_file
          return
       end if

       IF (associated(L1B%Cal_ADS)) THEN
          call logmsg(log_error,"Error in ReadL1Bfile_DBL: "//&
               "the L1B%Cal_ADS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L1B%Cal_ADS,stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL1Bfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF
       
       call Init_L1B_Cal_ADS(L1B%Cal_ADS, &
                             int(NF_Order_Max,IntAul), 0, 0, &
                             error_flag)
       IF (error_flag .ne. no_error) return

       ! there will always be just a single datasetrecord for this one
       ! so it should be safe to hardcode DataSetRecord_to_read to be 1 here
       call seek_dataset(L1B_Headers%SPH%Cal_DSD, &
                         DataSetRecord_to_read=1, fileunit=fileunit, &
                         file_type="L2C", dataset_name="Mie_VecWind_MDS",&
                         error_flag=error_flag)
       IF (error_flag .ne. no_error) goto 999

       call logmsg(log_info,"reading L1B%Cal_ADS dataset nr. "//&
                   trim(adjustl(dsr_txt)))

       ! store the reading start location
       !inquire(unit=fileunit,nextrec=pos_start)
       call GetFilePointer(fileunit, pos_start, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       call Read_L1B_Cal_ADS(L1B_Headers%SPH%Cal_DSD,fileunit,&
                             int(NF_Order_Max,IntAul), &
                             L1B%Cal_ADS,error_flag)
       IF (error_flag .ne. no_error) return

       ! store the reading stop location
       !inquire(unit=fileunit,nextrec=pos_end)
       call GetFilePointer(fileunit, pos_end, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       nbytes_expected = GetByteSize_L1B_Cal_ADS(L1B%Cal_ADS)
       call verify_dataset_nbytes(L1B_Headers%SPH%Cal_DSD,&
                                  pos_start, pos_end, nbytes_expected, &
                                  "L1B", "Cal_ADS", error_flag)
       if (error_flag .ne. no_error) goto 999

       call logmsg(log_info,"done readingL1B%Cal_ADS")
       !  #]
    END IF ! do_ReadCal

    IF (do_ReadUS) THEN
       !  #[
       ! note: each BRC will have this dataset
       ! see L1A Data Set Descriptors in section 6.2.1 of L1B IODD v.3-10

       IF (associated(L1B%US_MDS)) THEN
          call logmsg(log_error,"Error in ReadL1Bfile_DBL: "//&
               "the L1B%US_MDS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF
          
       allocate(L1B%US_MDS,stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL1Bfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF
       
       call Init_L1B_US_MDS(L1B%US_MDS,N_meas_Max,int(N_range_gates),&
                            error_flag)
       IF (error_flag .ne. no_error) return

       call seek_dataset(L1B_Headers%SPH%Useful_Signal_DSD, &
                         DataSetRecord_to_read, fileunit, &
                         "L1B", "US_MDS", error_flag)
       IF (error_flag .ne. no_error) goto 999
       
       call logmsg(log_info,"reading L1B%US_MDS dataset nr. "//&
                   trim(adjustl(dsr_txt)))

       ! store the reading start location
       !inquire(unit=fileunit,nextrec=pos_start)
       call GetFilePointer(fileunit, pos_start, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       call Read_L1B_US_MDS(L1B_Headers%SPH%Useful_Signal_DSD,fileunit,&
                            N_Meas_Max,&
                            int(N_range_gates),L1B%US_MDS,error_flag)
       IF (error_flag .ne. no_error) return

       ! store the reading stop location
       !inquire(unit=fileunit,nextrec=pos_end)
       call GetFilePointer(fileunit, pos_end, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       nbytes_expected = GetByteSize_L1B_US_MDS(L1B%US_MDS)
       call verify_dataset_nbytes(L1B_Headers%SPH%Useful_Signal_DSD,&
                                  pos_start, pos_end, nbytes_expected, &
                                  "L1B", "US_MDS", error_flag)
       if (error_flag .ne. no_error) goto 999

       call logmsg(log_info,"done reading L1B%US_MDS")
       !  #]
    END IF ! do_ReadUS

    IF (do_ReadWV) THEN
       !  #[
       ! note: each BRC will have this dataset
       ! see L1A Data Set Descriptors in section 6.2.1 of L1B IODD v.3-10

       IF (associated(L1B%WV_MDS)) THEN
          call logmsg(log_error,"Error in ReadL1Bfile_DBL: "//&
               "the L1B%WV_MDS seems already allocated. "//&
               "It should not be allocated before trying to read it "//&
               "because this read routine tries to allocate it...")
          error_flag = error_programming
          return
       END IF

       allocate(L1B%WV_MDS,stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "ReadL1Bfile_DBL...")
          error_flag = error_allocate
          return
       ENDIF

       call Init_L1B_WV_MDS(L1B%WV_MDS,N_meas_Max,int(N_range_gates),error_flag)
       IF (error_flag .ne. no_error) return

       call seek_dataset(L1B_Headers%SPH%Wind_Velocity_DSD, &
                         DataSetRecord_to_read, fileunit, &
                         "L1B", "WV_MDS", error_flag)
       IF (error_flag .ne. no_error) goto 999

       call logmsg(log_info,"reading L1B%WV_MDS dataset nr. "//&
                   trim(adjustl(dsr_txt)))

       ! store the reading start location
       !inquire(unit=fileunit,nextrec=pos_start)
       call GetFilePointer(fileunit, pos_start, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       call Read_L1B_WV_MDS(L1B_Headers%SPH%Wind_Velocity_DSD,fileunit,&
                            N_Meas_Max,&
                            int(N_range_gates),L1B%WV_MDS,error_flag)
       IF (error_flag .ne. no_error) return

        ! store the reading stop location
       !inquire(unit=fileunit,nextrec=pos_end)
       call GetFilePointer(fileunit, pos_end, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       nbytes_expected = GetByteSize_L1B_WV_MDS(L1B%WV_MDS)
       call verify_dataset_nbytes(L1B_Headers%SPH%Wind_Velocity_DSD,&
                                  pos_start, pos_end, nbytes_expected, &
                                  "L1B", "WV_MDS", error_flag)
       if (error_flag .ne. no_error) goto 999

       call logmsg(log_info,"done reading L1B%WV_MDS")
       !  #]
    END IF ! do_ReadWV

    call CloseDirectBinaryFile(fileunit, error_flag)
    if (error_flag .ne. no_error) goto 999
    call logmsg(log_progress, "Done reading DSR #"//trim(adjustl(dsr_txt))//&
                " from L1B datafile: "//trim(filename_dbl))

    return

998 call logmsg(log_error,"Error in ReadL1Bfile_DBL: could not convert "//&
         "Which_DSR integer into a string")

999 call logmsg(log_error,"ABORTING subroutine ReadL1Bfile_DBL")

    ! note that we already have an error here that should be reported!
    ! calling CloseDirectBinaryFile may actually yield no_error
    ! and thus mask the error to be reported. Therefore a different
    ! error_flag variable is used in this next call.
    call CloseDirectBinaryFile(fileunit, error_flag2)
    return

  end subroutine ReadL1Bfile_DBL
    !  #]
  !---------------------------------
end module ReadL1Bdata
