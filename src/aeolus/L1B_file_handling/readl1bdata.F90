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
  !
  !  #]
  !  #[ Modules used:

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_DataStructure, only: L1B_HDR_DataType, L1B_BRC_DataType
  USE DataSetDescriptor, only: verify_dataset_nbytes, seek_dataset ! Print_DSD
  USE L1B_Geoloc_ADS, only: Init_L1B_Geoloc_ADS, Read_L1B_Geoloc_ADS, &
                            GetByteSize_L1B_Geoloc_ADS
  USE L1B_PCD_ADS, only: Init_L1B_PCD_ADS, Read_L1B_PCD_ADS
  USE L1B_GWD_ADS, only: Init_L1B_GWD_ADS, Read_L1B_GWD_ADS, &
                          Get_ByteSize_L1B_GWD_ADS
  USE L1B_Meas_ADS, only: Init_L1B_Meas_ADS, Read_L1B_Meas_ADS, &
                          GetByteSize_L1B_Meas_ADS
  USE L1B_MieCorePars_ADS, only: Init_L1B_MieCorePars_ADS, &
                                 Read_L1B_MieCorePars_ADS, &
                                 GetByteSize_L1B_MieCorePars_ADS
  USE L1B_US_MDS, only: Init_L1B_US_MDS, Read_L1B_US_MDS
  USE L1B_WV_MDS, only: Init_L1B_WV_MDS, Read_L1B_WV_MDS
  USE L1B_Cal_ADS, only: Init_L1B_Cal_ADS, Read_L1B_Cal_ADS
  USE L1B_SPH, only: Print_L1B_SPH, Read_L1B_SPH_KVT, &
                     Get_L1B_SPH_from_xml_tree
  USE FixedHeader, only: Print_FH, FH_type, Get_FH_from_xml_tree,&
                         file_type_L1B_N
  USE MainProductHeader, only: Print_MPH, MPH_type, &
                               Get_MPH_from_xml_tree, &
                               Read_MPH_from_KVT, maxlen_Software_Ver, &
                               GetFileVersion
  USE XML_module, only: Init_XML, xml_load_file, delete_xml_tree, &
                        xml_tree_print, xml_node_type, xml_node_get_string, &
                        xml_check_node_exists, ee_h_name, &
                        xml_tree_get_namespace, uri_ns_header
  USE KVT_module, only: max_str_len, Init_KVT_module, &
                        read_kvt_string, read_spare_kvt_string
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module, &
                            OpenDirectBinaryFile, CloseDirectBinaryFile, &
                            read_int1_from_bin_file, &
                            read_logical1_from_bin_file, &
                            SetFilePointer, AdvanceFilePointer, &
                            BigEndian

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
  USE VerbosityControl, only: VerbosityError, VerbosityWarn, &
                              VerbosityReport, print_verbosity_setting
  USE LunManager, only: get_lun, free_lun
  USE c_support, only: get_filesize
  USE StringTools, only: Split_path_and_filename

  ! define which software version corresponds to which IODD version
  USE AeolusConstants, only: &
       iodd_version_L1B_N,      iodd_version_L1B_N_1_08, &
       iodd_version_L1B_N_1_09, iodd_version_L1B_N_1_10, &
       iodd_version_L1B_N_1_11, iodd_version_L1B_N_1_12, &
       iodd_version_L1B_N_5_00, iodd_version_L1B_N_5_01, &
       iodd_version_L1B_N_5_02, iodd_version_L1B_N_5_03, &
       iodd_version_L1B_N_5_04, iodd_version_L1B_N_5_05, &
       iodd_version_L1B_N_5_06
  
  USE Logging, only: logmsg, &
                     log_debug,log_info,log_progress,log_warn,log_error

  !  #]  
  !  #[ Parameter/Variable/Type declarations

  implicit none

  integer, parameter :: N_reference_pulse_Max = 1003

  ! make all module contents private, unless explicitely stated otherwise
  private

! TODO: phase out use of the Verbosity module
!       since it is outdated and all outputs should be redirected
!       to the logging module anyway
!       The verbosity feature is currently never used anyway in any of our
!       test programs, so not a single output will change probably...

  ! the default verbosity setting is Err (as silent as possible)
  integer, save :: LocalVerbosity = VerbosityError

  ! remember the initialisation state of the module
  logical, save :: module_is_initialised = .false.

  logical, save :: do_Allow_Old_L1B_FileFormats = .false.

  !  #]
  !  #[ Module interface
  public :: ReadL1Bfile, InitReadL1BfileModule
  !  #]
contains
  !---------------------------------
  subroutine InitReadL1BfileModule(standalone_version, error_flag, &
                                   ChoosenVerbosity)
    !  #[
    logical,           intent(in)  :: standalone_version
    integer,           intent(out) :: error_flag
    integer, optional, intent(in)  :: ChoosenVerbosity

    error_flag = no_error

    IF (present(ChoosenVerbosity)) LocalVerbosity = ChoosenVerbosity
    ! to be replaced by the global: Stdout_Log_Level/Stderr_Log_Level
    ! switches defined in the JobOrder file
    ! locally this can be overridden by using:
    ! call Init_Logging(Stdout_Log_Level_txt="DEBUG",&
    !                  Stderr_Log_Level_txt="NOOP",&
    !                  error_flag=error_flag)
    ! (but don't forget to restore the JobOrder settings for the
    !  remainder of the program!)
    
    IF (LocalVerbosity .ge. VerbosityReport) &
         call print_verbosity_setting(LocalVerbosity,ModuleName="ReadL1Bfile")

    call Init_KVT_module()

    call Init_DirectBinaryIO_module(FileByteOrder=BigEndian,&
                                    standalone_version=standalone_version,&
                                    error_flag=error_flag)
    if (error_flag .ne. no_error) return

    call Init_XML(error_flag) ! (ChoosenVerbosity=VerbosityReport)
    IF (error_flag .ne. no_error) return

    module_is_initialised = .true.

  end subroutine InitReadL1BfileModule
    !  #]
  subroutine ReadL1Bfile(L1B_Headers, filename, error_flag, L1B, Which_DSR, &
       ReadAll, ReadHeaders, ReadGeoloc, ReadPCD, ReadGWD, ReadMeas, &
       ReadMieCorePars, ReadCal, ReadUS, ReadWV, Allow_Old_L1B_FileFormats)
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
    logical,     optional, intent(in)    :: Allow_Old_L1B_FileFormats

    ! local variables
    character(len=max_str_len)         :: filename_hdr
    character(len=max_str_len)         :: filename_dbl
    character(len=max_str_len)         :: l1b_file_path
    character(len=max_str_len)         :: l1b_file_bare_name
    character(len=maxlen_Software_Ver) :: Software_Version_String
    logical                            :: do_ReadHeaders
    integer                            :: Software_Version_Major_Number
    integer                            :: Software_Version_Minor_Number
    integer                            :: IODD_major_version
    integer                            :: IODD_minor_version

    ! init
    error_flag = no_error
    IODD_major_version = -1
    IODD_minor_version = -1

    IF (.not. module_is_initialised) THEN
       print *,"ERROR in ReadL1Bfile:"
       print *,"the ReadL1Bdata module should be initialised before use !"
       error_flag = error_programming
       return
    END IF

! for debugging only
!    call Init_Logging(Stdout_Log_Level_txt="DEBUG",&
!                      Stderr_Log_Level_txt="NOOP",&
!                      error_flag=error_flag)

    if (present(Allow_Old_L1B_FileFormats)) &
         do_Allow_Old_L1B_FileFormats = Allow_Old_L1B_FileFormats

    filename_hdr = trim(filename)//".HDR"
    filename_dbl = trim(filename)//".DBL"

    !do_ReadHeaders = .false.
    !IF (present(ReadHeaders)) do_ReadHeaders = ReadHeaders
    !IF (present(ReadAll)) THEN
    !   IF (ReadAll) do_ReadHeaders = .true.
    !END IF

    ! for now, always switch on do_ReadHeaders, since we may need 
    ! the IODD_major_version, IODD_minor_version numbers (retrieved from
    ! the header xmlns) to implement workarounds in the binary reader
    do_ReadHeaders = .true.

    ! retrieve the file version, to enable activating workarounds
    ! needed to read the different L1B products
    ! possible results for L1bP: 
    ! ADM_L1bP/1.04, ADM_L1bP/1.05, ADM_L1bP/1.06, etc.
    ! I don't have example files at hand for versions 1.02 and 1.03
    ! note that the L1b product files from L1bP_InstallTest.1.0.1.tar.gz
    ! report version ADM_L1bP/1.00 rather than ADM_L1bP/1.01

! TODO:
! phase out use of this routine completely, since we should be looking
! at the xmlns tag which defines the IODD version used, and not at 
! the software version itself.
! However, this is only possible in a reliable way starting from
! IODD version 3.07 (so software version DLR_5.02), since earlier versions
! sometimes has mistakes in the xmlns attribute, and before MDA v1.08
! the xmlns tag was not present at all...

    call GetFileVersion(filename_hdr, Software_Version_String,&
         Software_Version_Major_Number, Software_Version_Minor_Number,&
         error_flag)
    IF (error_flag .ne. no_error) return

    if ( (Software_Version_Major_Number .lt. 1)          .or. &
         ( (Software_Version_Major_Number .eq. 1) .and.       &
           (Software_Version_Minor_Number .lt. 4)       )    ) then
       print *,"ERROR: this L1B reader is currently not compatible with the"
       print *,"version of the L1B product file that you are trying to read."
       print *,"L1B Reading is compatible with L1B file versions: "
       print *,"   ADM_L1bP/1.04 and upwards"
       print *,""
       print *,"The current file seems to have"
       print *,"Software_Version: ",trim(Software_Version_String)
       error_flag = error_reading_file
       return
    end if

    IF (LocalVerbosity .ge. VerbosityReport) &
         print *,"Software_Version_String = ",trim(Software_Version_String)

    IF (do_ReadHeaders) THEN
       call logmsg(log_debug,"Starting ReadL1Bfile_HDR")

       ! needs to be called just once per set of HDR/DBL files
       call ReadL1Bfile_HDR(L1B_Headers, filename_hdr, &
                            Software_Version_Major_Number,&
                            Software_Version_Minor_Number, &
                            IODD_major_version, IODD_minor_version, &
                            error_flag)
       IF (error_flag .ne. no_error) return

       ! sanity check on the filename
       call Split_path_and_filename(path_and_filename=filename,&
                                    path=l1b_file_path,&
                                    filename=l1b_file_bare_name)
       IF (trim(L1B_Headers%FH%File_Name) .ne. trim(l1b_file_bare_name)) THEN
          call logmsg(log_warn,"Warning in ReadL1Bfile: L1B filename "//&
               "differs from the name specified in the Fixed Header."//&
               "Possibly this file was renamed?")
       END IF
    END IF

    call logmsg(log_debug,"Starting ReadL1Bfile_DBL")
    
    ! needs to be called for every BRC present in a set of HDR/DBL files
    call ReadL1Bfile_DBL(L1B_Headers, filename_dbl, &
         Software_Version_Major_Number, &
         Software_Version_Minor_Number, &
         IODD_major_version, IODD_minor_version, &
         error_flag, &
         L1B, Which_DSR, &
         ReadAll, ReadHeaders, ReadGeoloc, ReadPCD, ReadGWD, ReadMeas, &
         ReadMieCorePars, ReadCal, ReadUS, ReadWV)
    IF (error_flag .ne. no_error) return

    return

  end subroutine ReadL1Bfile
    !  #]
  !---------------------------------
  ! private routines
  subroutine ReadL1Bfile_HDR(L1B_Headers, filename_hdr, &
                             Software_Version_Major_Number,&
                             Software_Version_Minor_Number, &
                             IODD_major_version,IODD_minor_version,error_flag)
    !  #[ read all XML values

    TYPE(L1B_HDR_DataType),intent(inout) :: L1B_Headers
    character(len=*),      intent(in)    :: filename_hdr
    ! to be phased out
    integer,               intent(in)    :: Software_Version_Major_Number
    ! to be phased out
    integer,               intent(in)    :: Software_Version_Minor_Number
    integer,               intent(out)   :: IODD_major_version
    integer,               intent(out)   :: IODD_minor_version
    integer,               intent(out)   :: error_flag

    ! local variables
    character(len=256)           :: path
    type(xml_node_type), pointer :: xml_tree
    character(len=256)           :: xml_namespace_L1B
    character(len=256)           :: xml_namespace_uri
    character(len=2)             :: IODD_major_version_txt
    character(len=2)             :: IODD_minor_version_txt
    logical                      :: workaround_pre_1_08, workaround_1_08
    logical                      :: workaround_1_09, workaround_1_10
    logical                      :: workaround_1_11, workaround_1_12
    logical                      :: workaround_5_00, workaround_5_01
    logical                      :: workaround_5_02, workaround_5_03
    logical                      :: workaround_5_04, workaround_5_05
    logical                      :: workaround_5_06
    logical                      :: workaround_pre_5_06
    ! note: from version 5.04 onwards we should no longer use
    ! workarounds based on software version number (major/minor)
    ! but if needed base them on the IODD version number
    ! (which will hopefully not change that often ...)
    ! like this:
    !logical                      :: workaround_IODD_03_09
    ! note2: postponed this to the general cleanup we have to do anyway
    ! when going from burst to continuous mode.
    ! At that point we should just start removing all old workarounds.

    error_flag = no_error
    IODD_major_version = -1
    IODD_minor_version = -1
    nullify(xml_tree)

    IF (.not. module_is_initialised) THEN
       print *,"ERROR in ReadL1Bfile_HDR:"
       print *,"the ReadL1Bdata module should be initialised before use !"
       error_flag = error_programming
       return
    END IF

    ! implemented workarounds:
    ! ==>workaround_pre_1_08
    ! allow the use of xml DateTime fields with only second precision
    ! This has been changed to microsecond precision for the MPH
    ! in L1B v1.08 
    ! ==>workaround_1_08
    ! allow the <Acquisition_Station> field to have 24 characters
    ! in stead of 20 characters
    ! This IODD change is present in L1B v1.08 but this was a mistake
    ! and has been reverted in L1B v1.09
    ! Also allow the xmlns attribute to refer to IODD v3.04 in stead
    ! of the current one
    ! ==>workaround_1_09
    ! Also allow the xmlns attribute to refer to IODD v3.05 in stead
    ! of the current one
    ! ==>workaround_1_10
    ! Also allow the xmlns attribute to refer to IODD v3.05 in stead
    ! of the current one
    ! ==>workaround_1_11
    ! Also allow the xmlns attribute to refer to IODD v3.06 in stead
    ! of the current one
    ! ==>workaround_1_12
    ! Also allow the xmlns attribute to refer to IODD v3.06 in stead
    ! of the current one
    ! ==>workaround_5_00
    ! Also allow the xmlns attribute to refer to IODD v3.06 in stead
    ! of the current one
    ! ==>workaround_5_01
    ! Also allow the xmlns attribute to refer to IODD v5.01 in stead
    ! of the current one
    ! ==>workaround_5_02
    ! Also allow the xmlns attribute to refer to IODD v3.07 in stead
    ! of the current one
    ! ==>workaround_5_03
    ! Also allow the xmlns attribute to refer to IODD v3.07 in stead
    ! of the current one
    ! ==>workaround_5_04
    ! Also allow the xmlns attribute to refer to IODD v3.09 in stead
    ! of the current one
    ! ==>workaround_5_05
    ! Also allow the xmlns attribute to refer to IODD v3.09 in stead
    ! of the current one
    ! ==>workaround_5_06
    ! Also allow the xmlns attribute to refer to IODD v3.11 in stead
    ! of the current one

    ! note: from version 5.04 onwards we should no longer use
    ! workarounds based on software version number (major/minor)
    ! but if needed base them on the IODD version number
    ! (which will hopefully not change that often ...)
    ! note2: postponed this to the general cleanup we have to do anyway
    ! when going from burst to continuous mode.
    ! At that point we should just start removing all old workarounds.

    workaround_pre_1_08 = .false.
    IF ( (Software_Version_Major_Number .eq. 1) .and. &
         (Software_Version_Minor_Number .lt. 8)       ) THEN
       workaround_pre_1_08 = .true.
    END IF

    workaround_1_08 = .false.
    IF ( (Software_Version_Major_Number .eq. 1) .and. &
         (Software_Version_Minor_Number .eq. 8)       ) THEN
       workaround_1_08 = .true.
    END IF

    workaround_1_09 = .false.
    IF ( (Software_Version_Major_Number .eq. 1) .and. &
         (Software_Version_Minor_Number .eq. 9)       ) THEN
       workaround_1_09 = .true.
    END IF

    workaround_1_10 = .false.
    IF ( (Software_Version_Major_Number .eq. 1) .and. &
         (Software_Version_Minor_Number .eq. 10)       ) THEN
       workaround_1_10 = .true.
    END IF

    workaround_1_11 = .false.
    IF ( (Software_Version_Major_Number .eq. 1) .and. &
         (Software_Version_Minor_Number .eq. 11)       ) THEN
       workaround_1_11 = .true.
    END IF

    workaround_1_12 = .false.
    IF ( (Software_Version_Major_Number .eq. 1) .and. &
         (Software_Version_Minor_Number .eq. 12)       ) THEN
       workaround_1_12 = .true.
    END IF

    workaround_5_00 = .false.
    IF ( (Software_Version_Major_Number .eq. 5) .and. &
         (Software_Version_Minor_Number .eq. 0)       ) THEN
       workaround_5_00 = .true.
    END IF

    workaround_5_01 = .false.
    IF ( (Software_Version_Major_Number .eq. 5) .and. &
         (Software_Version_Minor_Number .eq. 1)       ) THEN
       workaround_5_01 = .true.
    END IF

    workaround_5_02 = .false.
    IF ( (Software_Version_Major_Number .eq. 5) .and. &
         (Software_Version_Minor_Number .eq. 2)       ) THEN
       workaround_5_02 = .true.
    END IF

    workaround_5_03 = .false.
    IF ( (Software_Version_Major_Number .eq. 5) .and. &
         (Software_Version_Minor_Number .eq. 3)       ) THEN
       workaround_5_03 = .true.
    END IF

    workaround_5_04 = .false.
    IF ( (Software_Version_Major_Number .eq. 5) .and. &
         (Software_Version_Minor_Number .eq. 4)       ) THEN
       workaround_5_04 = .true.
    END IF

    workaround_5_05 = .false.
    IF ( (Software_Version_Major_Number .eq. 5) .and. &
         (Software_Version_Minor_Number .eq. 5)       ) THEN
       workaround_5_05 = .true.
    END IF

    workaround_5_06 = .false.
    IF ( (Software_Version_Major_Number .eq. 5) .and. &
         (Software_Version_Minor_Number .eq. 6)       ) THEN
       workaround_5_06 = .true.
    END IF

    workaround_pre_5_06 = .false.
    IF ( (Software_Version_Major_Number .lt. 5)         .or. &
         ( (Software_Version_Major_Number .eq. 5) .and. &
           (Software_Version_Minor_Number .lt. 6)       )    ) THEN
       workaround_pre_5_06 = .true.
    END IF

    ! note: from version 5.04 onwards we should no longer use
    ! workarounds based on software version number (major/minor)
    ! but if needed base them on the IODD version number
    ! (which will hopefully not change that often ...)
    ! note2: postponed this to the general cleanup we have to do anyway
    ! when going from burst to continuous mode.
    ! At that point we should just start removing all old workarounds.

    ! test for outdated L1B files, and don't allow the compatibility code
    ! to be used, unless the do_Allow_Old_L1B_FileFormats switch is set
    ! on the commandline
    IF (.not. do_Allow_Old_L1B_FileFormats) THEN
       IF (Software_Version_Major_Number .ne. 5) THEN
          call logmsg(log_error,"reading L1B product versions "//&
               "older than v5.00 "//&
               "is no longer supported .... Please upgrade your files.")
          error_flag = error_reading_file
          return
       END IF
    END IF

    call logmsg(log_debug,"ReadL1Bfile_HDR: Reading L1B header file...")

    call xml_load_file(filename_hdr, xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    ! define which xml namespace should be present
    !example: xmlns="http://www.esa.int/schemas/ae/ALD_U_N_2B_01.01"
    !uri_ns_header    ! defined in xml_module
    !file_type_L2B_N  ! defined in FixedHeader
    !iodd_version_L2B ! defined in AeolusConstants

    ! assume the current xmlns string
    xml_namespace_L1B = trim(uri_ns_header)//trim(file_type_L1B_N)//&
                        "_"//trim(iodd_version_L1B_N)

    if (workaround_1_08) then
       xml_namespace_L1B = trim(uri_ns_header)//trim(file_type_L1B_N)//&
                           "_"//trim(iodd_version_L1B_N_1_08)
    end if

    if (workaround_1_09) then
       xml_namespace_L1B = trim(uri_ns_header)//trim(file_type_L1B_N)//&
                           "_"//trim(iodd_version_L1B_N_1_09)
    end if

    if (workaround_1_10) then
       xml_namespace_L1B = trim(uri_ns_header)//trim(file_type_L1B_N)//&
                           "_"//trim(iodd_version_L1B_N_1_10)
    end if

    if (workaround_1_11) then
       xml_namespace_L1B = trim(uri_ns_header)//trim(file_type_L1B_N)//&
                           "_"//trim(iodd_version_L1B_N_1_11)
    end if

    if (workaround_1_12) then
       xml_namespace_L1B = trim(uri_ns_header)//trim(file_type_L1B_N)//&
                           "_"//trim(iodd_version_L1B_N_1_12)
    end if

    if (workaround_5_00) then
       xml_namespace_L1B = trim(uri_ns_header)//trim(file_type_L1B_N)//&
                           "_"//trim(iodd_version_L1B_N_5_00)
    end if

    if (workaround_5_01) then
       xml_namespace_L1B = trim(uri_ns_header)//trim(file_type_L1B_N)//&
                           "_"//trim(iodd_version_L1B_N_5_01)
    end if

    if (workaround_5_02) then
       xml_namespace_L1B = trim(uri_ns_header)//trim(file_type_L1B_N)//&
                           "_"//trim(iodd_version_L1B_N_5_02)
    end if

    if (workaround_5_03) then
       xml_namespace_L1B = trim(uri_ns_header)//trim(file_type_L1B_N)//&
                           "_"//trim(iodd_version_L1B_N_5_03)
    end if

    if (workaround_5_04) then
       xml_namespace_L1B = trim(uri_ns_header)//trim(file_type_L1B_N)//&
                           "_"//trim(iodd_version_L1B_N_5_04)
    end if

    if (workaround_5_05) then
       xml_namespace_L1B = trim(uri_ns_header)//trim(file_type_L1B_N)//&
                           "_"//trim(iodd_version_L1B_N_5_05)
    end if

    if (workaround_5_06) then
       xml_namespace_L1B = trim(uri_ns_header)//trim(file_type_L1B_N)//&
                           "_"//trim(iodd_version_L1B_N_5_06)
    end if

    ! current L1B processor version is 5.06, so that one requires no workaround

    ! retrieve the xml namespace string
    xml_namespace_uri(:) = ' '
    call xml_tree_get_namespace(xml_tree,xml_namespace_uri,error_flag)
    if (error_flag .ne. no_error) then
       ! allow this attribute to be missing for now, to allow use
       ! of outdated files.
       ! TODO: remove this exception
       IF (do_Allow_Old_L1B_FileFormats) THEN
          IF (Software_Version_Major_Number .lt. 5) THEN
             ! reset the error flag. This will suppress the error
             ! message defined below and issue the following warning only
             error_flag = no_error
             call logmsg(log_warn,"WARNING in ReadL1Bfile_HDR: "//&
                  "could not find xmlns attribute in the root tag "//&
                  "of file: "//trim(filename_hdr))
          END IF
       END IF
    end if

    if (error_flag .ne. no_error) then
       call logmsg(log_error,"ERROR in ReadL1Bfile_HDR: "//&
            "could not find xmlns attribute in the root tag "//&
            "of file: "//trim(filename_hdr))
       return
    end if

    ! note that for older L1B files before v1.08 this xml_namespace_uri
    ! string will be empty at this point, so as long as we have some sort
    ! of workarounds for these old versions, this if-then is needed:
    if (len_trim(xml_namespace_uri) .gt. 0) then
       ! retrieve the IODD version numbers
       ! (usefull for implementing future workarounds)
       
       ! typical value is "http://www.esa.int/schemas/ae/ALD_U_N_1B_03.09"
       !                   0000000001111111111222222222233333333334444444
       !                   1234567890123456789012345678901234567890123456
       IODD_major_version_txt = xml_namespace_uri(42:43)
       IODD_minor_version_txt = xml_namespace_uri(45:46)
       read(IODD_major_version_txt,*,err=998,end=998) IODD_major_version
       read(IODD_minor_version_txt,*,err=999,end=999) IODD_minor_version
    end if

    ! for xmlns v03.09 and upwards the xmlns is leading for determining
    ! the file format, and no longer the software version.
    ! Therefore 
    if ( (IODD_major_version .eq. 3) .and. &
         (IODD_minor_version .ge. 9)       ) then
       ! check whether this namespace is what we expect
       if (trim(xml_namespace_L1B) .ne. trim(xml_namespace_uri)) then
          call logmsg(log_warn,"WARNING in ReadL1Bfile_HDR: "//&
               "expected an xmlns attribute with content: "//&
               trim(xml_namespace_L1B)//", but found an "//&
               "xmlns attribute with content: "//&
               trim(xml_namespace_uri)//". This input file may "//&
               "not be compatible with the current software!")
       end if
    end if

    call logmsg(log_debug,"ReadL1Bfile_HDR: the xml file was "//&
                          "successfully read")
    
    !IF (LocalVerbosity .ge. VerbosityReport) THEN
    !   print *,"==================="
    !   call xml_tree_print(xml_tree, error_flag)
    !   IF (error_flag .ne. no_error) return
    !   print *,"==================="
    !END IF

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
                               workaround1=workaround_1_08,&
                               workaround2=workaround_pre_1_08,&
                               workaround3=workaround_pre_5_06)
    IF (error_flag .ne. no_error) return

    !------------------------------
    ! copying the SPH XML elements (with DSD's)
    !------------------------------
    call logmsg(log_info,"copying items to the SPH datastructure")

    IF (.not. associated(L1B_Headers%SPH)) THEN
       call logmsg(log_error,"Error in ReadL1Bfile_DBL: "//&
            "L1B_Headers%SPH seems not associated ! "//&
            "this should have been done in Init_L1B_HDR_DataStructure")
       error_flag = error_programming
       return
    ENDIF
    call Get_L1B_SPH_from_xml_tree(xml_tree, path, L1B_Headers%SPH, &
                                   Software_Version_Major_Number,&
                                   Software_Version_Minor_Number, error_flag)
    IF (error_flag .ne. no_error) return

    !------------------------------
    ! done
    !------------------------------
    call logmsg(log_debug,"deallocating xml items")

    call delete_xml_tree(xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    call logmsg(log_info,"done with reading L1B header file")

    return

    ! error handlers
998 call logmsg(log_error,"ERROR in ReadL1Bfile_HDR: "//&
            "could not retrieve IODD_major_version_txt integer "//&
            "from xmlns attribute with content: "//&
            trim(xml_namespace_uri)//". This input file may "//&
            "not be compatible with the current software!")
    error_flag = error_reading_file
    return

999 call logmsg(log_error,"ERROR in ReadL1Bfile_HDR: "//&
            "could not retrieve IODD_minor_version_txt integer "//&
            "from xmlns attribute with content: "//&
            trim(xml_namespace_uri)//". This input file may "//&
            "not be compatible with the current software!")
    error_flag = error_reading_file
    return

  end subroutine ReadL1Bfile_HDR
    !  #]
  subroutine ReadL1Bfile_DBL(L1B_Headers, filename_dbl, &
       Software_Version_Major_Number, &
       Software_Version_Minor_Number, &
       IODD_major_version, IODD_minor_version, &
       error_flag,&
       L1B, Which_DSR, &
       ReadAll, ReadHeaders, ReadGeoloc, ReadPCD, ReadGWD, ReadMeas, &
       ReadMieCorePars, ReadCal, ReadUS, ReadWV)
    !  #[ read all SVT and binary values

    TYPE(L1B_HDR_DataType),intent(inout) :: L1B_Headers
    character(len=*),      intent(in)    :: filename_dbl
    ! to be phased out (only used to activate workarounds)
    integer,               intent(in)    :: Software_Version_Major_Number
    ! to be phased out (only used to activate workarounds)
    integer,               intent(in)    :: Software_Version_Minor_Number
    ! to be phased out (might be used to activate workarounds, but not yet used)
    integer,               intent(in)    :: IODD_major_version
    ! to be phased out (might be used to activate workarounds, but not yet used)
    integer,               intent(in)    :: IODD_minor_version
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
    integer            :: fileunit, N_Meas_Max, N_range_gates
    integer            :: DataSetRecord_to_read
    integer            :: filepos
    logical            :: size_check_ok
    character(len=25)  :: dsr_txt, num_dsr_txt
    integer            :: pos_start, pos_end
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

    ! Contributions to dataset sizes independent of L1B%SPH%N_Meas_Max
    !
    ! for file versions 1.10 or below:
    integer, parameter :: expected_size_Geoloc_0_old   =  2244
    ! for file versions 1.11 or higher:
    integer, parameter :: expected_size_Geoloc_0       =  2250

    ! for file versions 1.12 or below:
    integer, parameter :: expected_size_PCD_0_old      =  3799
    ! for file versions 5.00 or above
    integer, parameter :: expected_size_PCD_0          =  4199
    
    ! for file versions 1.07 or below:
    integer, parameter :: expected_size_GWD_0_old      =   130
    ! for file versions 1.08 or higher:
    integer, parameter :: expected_size_GWD_0_old2     =   138
    ! for file versions 5.00 or higher:
    integer, parameter :: expected_size_GWD_0          =   178

    integer, parameter :: expected_size_Measurement_0  =   220
    integer, parameter :: expected_size_Cal_0          =  6390
    integer, parameter :: expected_size_UsefulSignal_0 =   662
    integer, parameter :: expected_size_WindVel_0_old  =   447
    integer, parameter :: expected_size_WindVel_0      =   495

    ! NOTE: sizes for MieCorePars dataset are no longer listed
    ! here, but calculated by the special function 
    ! GetByteSize_L1B_MieCorePars_ADS()

    ! TODO: implement GetByteSize functions for all the datasets and
    ! phase out all these hardcoded constants

    ! Contributions to dataset sizes linearly proportional 
    ! to L1B%SPH%N_Meas_Max
    !
    ! for file versions 1.10 or below:
    integer, parameter :: expected_size_Geoloc_1_old   =   924
    ! for file versions 1.11 or higher:
    integer, parameter :: expected_size_Geoloc_1       =   928

    ! for file versions 1.12 or below
    integer, parameter :: expected_size_PCD_1_old      =  2022
    ! for file versions 5.00 or above
    integer, parameter :: expected_size_PCD_1_old2     =  2422
    ! for file versions 5.06 or above
    integer, parameter :: expected_size_PCD_1          =  2454

    !  for file versions 1.12 or below
    integer, parameter :: expected_size_GWD_1_old      =    20
    ! for file versions 5.00 or above
    integer, parameter :: expected_size_GWD_1          =   350

    integer, parameter :: expected_size_Measurement_1  =  1061
    integer, parameter :: expected_size_Cal_1          =     0
    integer, parameter :: expected_size_UsefulSignal_1 =   650
    integer, parameter :: expected_size_WindVel_1_old  =   434
    integer, parameter :: expected_size_WindVel_1      =   482
    !
    ! Contributions to dataset sizes linearly proportional to L1B%SPH%NF_Order
    !
    integer, parameter :: expected_size_Geoloc_2       =     0
    integer, parameter :: expected_size_PCD_2          =     0
    integer, parameter :: expected_size_GWD_2          =     0
    integer, parameter :: expected_size_Measurement_2  =     0
    integer, parameter :: expected_size_Cal_2          =    32
    integer, parameter :: expected_size_UsefulSignal_2 =     0
    integer, parameter :: expected_size_WindVel_2      =     0

    !    integer, parameter :: exp_size_Cal_DSR =  9354 ! CHECK DS / MODS MADE

    !          1234567890123456789012345678901
    integer :: expected_size_Geoloc_DSR
    integer :: expected_size_PCD_DSR
    integer :: expected_size_GWD_DSR
    integer :: expected_size_Measurement_DSR
    integer :: expected_size_Cal_DSR != exp_size_Cal_DSR
    integer :: expected_size_UsefulSignal_DSR
    integer :: expected_size_WindVel_DSR
    logical :: workaround_pre106, workaround_pre_1_08, workaround_1_08
    logical :: workaround_pre_1_11, workaround_pre_5_00, workaround_pre_5_04
    logical :: workaround_5_04, workaround_pre_5_06

    ! init
    error_flag = no_error

    IF (.not. module_is_initialised) THEN
       call logmsg(log_error,"ERROR in ReadL1Bfile_DBL(): "//&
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
    call logmsg(log_info,"Reading DSR #"//trim(adjustl(dsr_txt))//&
         " from L1B datafile: "//trim(filename_dbl))

    ! implemented workarounds:
    ! ==>workaround_pre106
    ! allow the test (actual_product_size .ne. total_product_size) to fail
    ! This is needed to be able to use L1B v1.04/1.05 files
    !
    ! ==>workaround_pre_1_08
    ! use IntAl for the Mie_ch_tot_zero_wind_corr and
    ! Rayl_ch_tot_zero_wind_corr fields in the l1b_gwd datastructure 
    ! in stead of FAdoxy (which is used from 108 upwards)
    !
    ! ==>workaround_1_08
    ! allow the <Acquisition_Station> field to have 24 characters
    ! in stead of 20 characters
    ! This IODD change is present in L1B v1.08 but this was a mistake
    ! and has been reverted in L1B v1.09

    ! ==>workaround_pre_1_11
    ! move lat/lon/alt_of_DEM_intersection in a new substructure and 
    ! add the new element arg_of_lat_DEM_intersection,
    ! both for measurements and observations

    ! ==>workaround_pre_5_00
    ! change in size and content of PCD and GWD

    ! ==>workaround_pre_5_04
    ! change in content of GWD

    ! ==>workaround_5_04
    ! needed to read the MPH

    ! ==>workaround_pre_5_06
    ! change in size and content of PCD

    workaround_pre106 = .false.
    IF ( (Software_Version_Major_Number .eq. 1) .and. &
         (Software_Version_Minor_Number .lt. 6)       ) THEN
       workaround_pre106 = .true.
    END IF
    
    workaround_pre_1_08 = .false.
    IF ( (Software_Version_Major_Number .eq. 1) .and. &
         (Software_Version_Minor_Number .lt. 8)       ) THEN
       workaround_pre_1_08 = .true.
    END IF

    workaround_1_08 = .false.
    IF ( (Software_Version_Major_Number .eq. 1) .and. &
         (Software_Version_Minor_Number .eq. 8)       ) THEN
       workaround_1_08 = .true.
    END IF
    
    workaround_pre_1_11 = .false.
    IF ( (Software_Version_Major_Number .eq. 1) .and. &
         (Software_Version_Minor_Number .lt. 11)       ) THEN
       workaround_pre_1_11 = .true.
    END IF

    workaround_pre_5_00 = .false.
    IF (Software_Version_Major_Number .lt. 5) THEN
       workaround_pre_5_00 = .true.
    END IF

    workaround_pre_5_04 = .false.
    IF ( (Software_Version_Major_Number .lt. 5)         .or. &
         ( (Software_Version_Major_Number .eq. 5) .and. &
           (Software_Version_Minor_Number .lt. 4)       )    ) THEN
       workaround_pre_5_04 = .true.
    END IF

    workaround_5_04 = .false.
    IF ( (Software_Version_Major_Number .eq. 5) .and. &
         (Software_Version_Minor_Number .eq. 4)       ) THEN
       workaround_5_04 = .true.
    END IF

    workaround_pre_5_06 = .false.
    IF ( (Software_Version_Major_Number .lt. 5)         .or. &
         ( (Software_Version_Major_Number .eq. 5) .and. &
           (Software_Version_Minor_Number .lt. 6)       )     ) THEN
       workaround_pre_5_06 = .true.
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
                              workaround1=workaround_pre106,&
                              workaround2=workaround_1_08,&
                              workaround3=workaround_5_04,&
                              compare=.true.)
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
                             Software_Version_Major_Number,&
                             Software_Version_Minor_Number,&
                             error_flag,&
                             Compare=.true.)
       IF (error_flag .ne. no_error) return
       
       !  #[ check if the DS's have the expected size

       ! Todo: make this size_checking consistent with the way it is done for 
       ! the L2B product file reading. For this we have to implement 
       ! GetByteSize functions for all datastructures which makes the module 
       ! dependent on the actual dataset,
       ! which can only be allocated after the SPH has been read !!!
       ! therefore this test must stay in the ReadL1Bdata module and cannot be
       ! moved into the l1b_sph.F90 module.
       ! JK. 07-May-2007

       size_check_ok = .true.
       
       ! at this point we know how many measurements each BRC holds, 
       ! the size checks depend on this...
       
       if (workaround_pre_1_11) then
          expected_size_Geoloc_DSR       = expected_size_Geoloc_0_old + &
               L1B_Headers%SPH%N_Meas_Max * expected_size_Geoloc_1_old + &
               L1B_Headers%SPH%NF_Order_Max * expected_size_Geoloc_2
       else
          expected_size_Geoloc_DSR       = expected_size_Geoloc_0       + &
               L1B_Headers%SPH%N_Meas_Max * expected_size_Geoloc_1 + &
               L1B_Headers%SPH%NF_Order_Max * expected_size_Geoloc_2
       end if

       if (workaround_pre_5_00) then
          expected_size_PCD_DSR          = expected_size_PCD_0_old      + &
               L1B_Headers%SPH%N_Meas_Max * expected_size_PCD_1_old     + &
               L1B_Headers%SPH%NF_Order_Max * expected_size_PCD_2
       elseif (workaround_pre_5_06) then
          expected_size_PCD_DSR          = expected_size_PCD_0          + &
               L1B_Headers%SPH%N_Meas_Max * expected_size_PCD_1_old2    + &
               L1B_Headers%SPH%NF_Order_Max * expected_size_PCD_2
       else
          expected_size_PCD_DSR          = expected_size_PCD_0          + &
               L1B_Headers%SPH%N_Meas_Max * expected_size_PCD_1 + &
               L1B_Headers%SPH%NF_Order_Max * expected_size_PCD_2
       end if

       if (workaround_pre_1_08) then
          expected_size_GWD_DSR          = expected_size_GWD_0_old   + &
               L1B_Headers%SPH%N_Meas_Max * expected_size_GWD_1_old + &
               L1B_Headers%SPH%NF_Order_Max * expected_size_GWD_2
       else
          if (workaround_pre_5_00) then
             expected_size_GWD_DSR          = expected_size_GWD_0_old2 + &
                  L1B_Headers%SPH%N_Meas_Max * expected_size_GWD_1_old + &
                  L1B_Headers%SPH%NF_Order_Max * expected_size_GWD_2
          else
             expected_size_GWD_DSR          = expected_size_GWD_0          + &
                  L1B_Headers%SPH%N_Meas_Max * expected_size_GWD_1 + &
                  L1B_Headers%SPH%NF_Order_Max * expected_size_GWD_2
          end if
       end if
       expected_size_Measurement_DSR  = expected_size_Measurement_0  + &
           L1B_Headers%SPH%N_Meas_Max * expected_size_Measurement_1 + &
           L1B_Headers%SPH%NF_Order_Max * expected_size_Measurement_2
       expected_size_Cal_DSR          = expected_size_Cal_0          + &
           L1B_Headers%SPH%N_Meas_Max * expected_size_Cal_1 + &
           L1B_Headers%SPH%NF_Order_Max * expected_size_Cal_2
       expected_size_UsefulSignal_DSR = expected_size_UsefulSignal_0 + &
           L1B_Headers%SPH%N_Meas_Max * expected_size_UsefulSignal_1 +&
           L1B_Headers%SPH%NF_Order_Max * expected_size_UsefulSignal_2
       if (workaround_pre_5_06) then
          expected_size_WindVel_DSR      = expected_size_WindVel_0_old + &
               L1B_Headers%SPH%N_Meas_Max * expected_size_WindVel_1_old + &
               L1B_Headers%SPH%NF_Order_Max * expected_size_WindVel_2
       else
          expected_size_WindVel_DSR      = expected_size_WindVel_0      + &
               L1B_Headers%SPH%N_Meas_Max * expected_size_WindVel_1 + &
               L1B_Headers%SPH%NF_Order_Max * expected_size_WindVel_2
       end if

       IF (L1B_Headers%SPH%Geolocation_DSD%size_of_one_dsr .ne. &
            expected_size_Geoloc_DSR ) THEN
          print *,"WARNING: the size of the Geolocation_ADS records: ",&
              L1B_Headers%SPH%Geolocation_DSD%size_of_one_dsr
          print *,"differs from the expected size of: ",&
               expected_size_Geoloc_DSR
          size_check_ok = .false.
       ELSE
          print *,"the size of the Geolocation_ADS records seems OK "
       END IF
       
       IF (L1B_Headers%SPH%Product_Conf_Data_DSD%size_of_one_dsr .ne. &
            expected_size_PCD_DSR ) THEN
          print *,"WARNING: the size of the PCD_ADS records: ",&
              L1B_Headers%SPH%Product_Conf_Data_DSD%size_of_one_dsr 
          print *,"differs from the expected size of: ",expected_size_PCD_DSR
          size_check_ok = .false.
       ELSE
          print *,"the size of the PCD_ADS records seems OK"
       END IF
       
       IF (L1B_Headers%SPH%Ground_Wind_Detection_DSD%size_of_one_dsr .ne. &
            expected_size_GWD_DSR ) THEN
          print *,"WARNING: the size of the Ground_Wind_Detection_DSD records: ",&
              L1B_Headers%SPH%Ground_Wind_Detection_DSD%size_of_one_dsr 
          print *,"differs from the expected size of: ",expected_size_GWD_DSR
          size_check_ok = .false.
       ELSE
          print *,"the size of the Ground_Wind_Detection_DSD records seems OK"
       END IF
       
       IF (L1B_Headers%SPH%Measurement_DSD%size_of_one_dsr .ne. &
            expected_size_Measurement_DSR ) THEN
          print *,"WARNING: the size of the Measurement_DSD records: ",&
              L1B_Headers%SPH%Measurement_DSD%size_of_one_dsr 
          print *,"differs from the expected size of: ",&
               expected_size_Measurement_DSR
          size_check_ok = .false.
       ELSE
          print *,"the size of the Measurement_DSD records seems OK"
       END IF
       
       IF (L1B_Headers%SPH%Cal_DSD%size_of_one_dsr .ne. &
            expected_size_Cal_DSR ) THEN
          print *,"WARNING: the size of the Calibration_DSD records: ",&
              L1B_Headers%SPH%Cal_DSD%size_of_one_dsr 
          print *,"differs from the expected size of: ",&
               expected_size_Cal_DSR
          size_check_ok = .false.
       ELSE
          print *,"the size of the Calibration_Char_DSD records seems OK"
       END IF
       
       IF (L1B_Headers%SPH%Useful_Signal_DSD%size_of_one_dsr .ne. &
            expected_size_UsefulSignal_DSR ) THEN
          print *,"WARNING: the size of the Useful_Signal_DSD records: ",&
              L1B_Headers%SPH%Useful_Signal_DSD%size_of_one_dsr 
          print *,"differs from the expected size of: ",&
               expected_size_UsefulSignal_DSR
          size_check_ok = .false.
       ELSE
          print *,"the size of the Useful_Signal_DSD records seems OK"
       END IF
       
       IF (L1B_Headers%SPH%Wind_Velocity_DSD%size_of_one_dsr .ne. &
            expected_size_WindVel_DSR ) THEN
          print *,"WARNING: the size of the Wind_Velocity_DSD records: ",&
              L1B_Headers%SPH%Wind_Velocity_DSD%size_of_one_dsr 
          print *,"differs from the expected size of: ",&
               expected_size_WindVel_DSR
          size_check_ok = .false.
       ELSE
          print *,"the size of the Wind_Velocity_DSD records seems OK"
       END IF
       
       ! the next 9 datasets are in external files, checking their
       ! sizes is not usefull

       !  #]
       !  #[ print binary dataset start/end filepointers
       !     if something is wrong (for debugging)
       IF ( .not. size_check_ok          ) THEN
          
          print *,"-------------------------------------------------"
          ! check filepos
          inquire(unit=fileunit,nextrec=filepos)
          print *,"filepos = ",filepos
          
          print *,"L1B%SPH%Geolocation_DSD%start_of_ds           = ",&
               L1B_Headers%SPH%Geolocation_DSD%start_of_ds
          print *,"L1B%SPH%Geolocation_DSD%end_of_ds             = ",&
               L1B_Headers%SPH%Geolocation_DSD%end_of_ds
          
          print *,"L1B%SPH%Product_Conf_Data_DSD%start_of_ds     = ",&
               L1B_Headers%SPH%Product_Conf_Data_DSD%start_of_ds
          print *,"L1B%SPH%Product_Conf_Data_DSD%end_of_ds       = ",&
               L1B_Headers%SPH%Product_Conf_Data_DSD%end_of_ds
          
          print *,"L1B%SPH%Ground_Wind_Detection_DSD%start_of_ds = ",&
               L1B_Headers%SPH%Ground_Wind_Detection_DSD%start_of_ds
          print *,"L1B%SPH%Ground_Wind_Detection_DSD%end_of_ds   = ",&
               L1B_Headers%SPH%Ground_Wind_Detection_DSD%end_of_ds
          
          print *,"L1B%SPH%Measurement_DSD%start_of_ds           = ",&
               L1B_Headers%SPH%Measurement_DSD%start_of_ds
          print *,"L1B%SPH%Measurement_DSD%end_of_ds             = ",&
               L1B_Headers%SPH%Measurement_DSD%end_of_ds
          
          print *,"L1B%SPH%Cal_Char_DSD%start_of_ds              = ",&
               L1B_Headers%SPH%Cal_DSD%start_of_ds
          print *,"L1B%SPH%Cal_Char_DSD%end_of_ds                = ",&
               L1B_Headers%SPH%Cal_DSD%end_of_ds
          
          print *,"L1B%SPH%Useful_Signal_DSD%start_of_ds         = ",&
               L1B_Headers%SPH%Useful_Signal_DSD%start_of_ds
          print *,"L1B%SPH%Useful_Signal_DSD%end_of_ds           = ",&
               L1B_Headers%SPH%Useful_Signal_DSD%end_of_ds
          
          print *,"L1B%SPH%Wind_Velocity_DSD%start_of_ds         = ",&
               L1B_Headers%SPH%Wind_Velocity_DSD%start_of_ds
          print *,"L1B%SPH%Wind_Velocity_DSD%end_of_ds           = ",&
               L1B_Headers%SPH%Wind_Velocity_DSD%end_of_ds
          
          print *,"-------------------------------------------------"
          print *,"Please check whether the datafile definition"
          print *,"has been updated ......"
          print *,"-------------------------------------------------"
          !       error_flag = error_reading_file
          !       return
       END IF

       !  #]

       !  #]
    END IF ! do_ReadHeaders

    !------------------------------
    ! read the binary data sets 
    !------------------------------
    N_Meas_Max = L1B_Headers%SPH%N_Meas_Max
    N_range_gates = 24

    ! check that L1B data part is present
    IF (.not.(present(L1B)) .and. &
         (do_ReadGeoloc  .or.  do_ReadPCD     .or. &
          do_ReadGWD     .or.  do_ReadMeas    .or. &
          do_ReadMieCorePars .or. &
          do_ReadCal     .or.  do_ReadUS      .or. &
          do_ReadWV)) THEN
       call logmsg(log_error,"ERROR in ReadL1Bfile_DBL(): "//&
            "L1B data argument is missing")
       error_flag = error_programming
       return
    ENDIF

    IF (do_ReadGeoloc) THEN
       !  #[
       ! note: each BRC will have this dataset
       ! see L1A Data Set Descriptors in section 5.2.1 of L1B IODD v.3-10

       IF (associated(L1B%Geoloc_ADS)) THEN
          ! REMARK: this structure is allocated at this point, but its sub-
          ! structures should still be nullified, and are only allocated in the
          ! init routine below. After calling Init_L1B_DataStructure this is
          ! the case, since Init_L1B_Geoloc_ADS() is called with N_Meas=0
          ! and N_range_gates=0. However, for the 2nd and next BRC's an
          ! explicit call to Empty_L1B_BinaryDatasets() is needed to
          ! restore this condition, before entering this reading code.
          !
          ! REMARK: this structure uses an extra rangegate to store the
          ! top of the upper rangebin, and the regular rangegates to store
          ! the bottom of each rangegate
          call Init_L1B_Geoloc_ADS(L1B%Geoloc_ADS, N_meas_Max, &
                                   N_range_gates+1, error_flag)
          IF (error_flag .ne. no_error) return
       ELSE
          call logmsg(log_error,"ERROR in ReadL1Bfile_DBL(): "//&
               "the L1B%Geoloc_ADS structure seems not allocated !!!")
          error_flag = error_programming
          return
       END IF

       IF ( (DataSetRecord_to_read .ge. 1) .and. &
            (DataSetRecord_to_read .le. &
            L1B_Headers%SPH%Geolocation_DSD%nr_of_dataset_records) ) THEN

          call seek_dataset(L1B_Headers%SPH%Geolocation_DSD, &
                            DataSetRecord_to_read, &
                            fileunit=fileunit, &
                            file_type="L1B", &
                            dataset_name="Geoloc_ADS", &
                            error_flag=error_flag)
          IF (error_flag .ne. no_error) goto 999

          ! store the reading start location
          inquire(unit=fileunit,nextrec=pos_start)

          call logmsg(log_info,"reading L1B%Geoloc_ADS nr. "//&
                      trim(adjustl(dsr_txt)))

          call Read_L1B_Geoloc_ADS(fileunit, N_Meas_Max, N_range_gates+1,&
                                   L1B%Geoloc_ADS,error_flag, &
                                   workaround_pre_1_11)
          IF (error_flag .ne. no_error) return

          ! store the reading stop location
          inquire(unit=fileunit,nextrec=pos_end)

          nbytes_expected = GetByteSize_L1B_Geoloc_ADS(L1B%Geoloc_ADS,&
                                                       workaround_pre_1_11)
          call verify_dataset_nbytes(L1B_Headers%SPH%Geolocation_DSD,&
                                     pos_start, pos_end, nbytes_expected, &
                                     "L1B", "Geoloc_ADS", error_flag)
          if (error_flag .ne. no_error) goto 999

          call logmsg(log_info,"done reading L1B%Geoloc_ADS")
       ELSE
          write(num_dsr_txt,*,err=997) &
               L1B_Headers%SPH%Geolocation_DSD%nr_of_dataset_records

          call logmsg(log_error,&
               "ERROR in ReadL1Bfile_DBL()==>Read_L1B_Geoloc_ADS: "//&
               "invalid DSR number: "//&
               "DataSetRecord_to_read = "//trim(adjustl(dsr_txt))//&
               " L1B%SPH%Geolocation_DSD%nr_of_dataset_records = "//&
               trim(adjustl(num_dsr_txt)))
          error_flag = error_reading_file
          return
       END IF
       !  #]
    END IF ! do_ReadGeoloc

    IF (do_ReadPCD) THEN
       !  #[
       ! note: each BRC will have this dataset
       ! see L1A Data Set Descriptors in section 6.2.1 of L1B IODD v.3-10

       IF (associated(L1B%PCD_ADS)) THEN
          ! REMARK: this structure is allocated at this point, but its sub-
          ! structures should still be nullified, and are only allocated in the
          ! init routine below. After calling Init_L1B_DataStructure this is
          ! the case, since Init_L1B_PCD_ADS() is called with N_Meas=0
          ! and N_range_gates=0. However, for the 2nd and next BRC's an
          ! explicit call to Empty_L1B_BinaryDatasets() is needed to
          ! restore this condition, before entering this reading code.
          call Init_L1B_PCD_ADS(L1B%PCD_ADS, N_meas_Max, N_range_gates, &
                                error_flag)
          IF (error_flag .ne. no_error) return
       ELSE
          print *,"ERROR in ReadL1Bfile_DBL()==>Read_L1B_PCD_ADS:"
          print *,"the L1B%PCD_ADS structure seems not allocated !!!"
          error_flag = error_programming
          return
       END IF

       IF ( (DataSetRecord_to_read .ge. 1) .and. &
            (DataSetRecord_to_read .le. &
             L1B_Headers%SPH%Product_Conf_Data_DSD%nr_of_dataset_records) ) THEN

          call logmsg(log_info,"reading L1B%PCD_ADS nr. "//&
                      trim(adjustl(dsr_txt)))

          call Read_L1B_PCD_ADS(L1B_Headers%SPH%Product_Conf_Data_DSD,&
                                fileunit,&
                                DataSetRecord_to_read,&
                                N_Meas_Max,N_range_gates,L1B%PCD_ADS,&
                                workaround_pre_5_00, workaround_pre_5_06, &
                                error_flag)
          IF (error_flag .ne. no_error) return

          call logmsg(log_info,"done reading L1B%PCD_ADS")
       ELSE
          print *,"ERROR in ReadL1Bfile_DBL()==>Read_L1B_PCD_ADS:"
          print *,"DataSetRecord_to_read = ",DataSetRecord_to_read
          print *,"This is outside the available range of datasets !!!"
          print *,"L1B%SPH%Product_Conf_Data_DSD%nr_of_dataset_records = ",&
               L1B_Headers%SPH%Product_Conf_Data_DSD%nr_of_dataset_records
          error_flag = error_reading_file
          return
       END IF
       !  #]
    END IF ! do_ReadPCD
    
    IF (do_ReadGWD) THEN
       !  #[
       ! note: each BRC will have this dataset
       ! see L1A Data Set Descriptors in section 6.2.1 of L1B IODD v.3-10

       IF (associated(L1B%GWD_ADS)) THEN
          ! REMARK: this structure is allocated at this point, but its sub-
          ! structures should still be nullified, and are only allocated in the
          ! init routine below. After calling Init_L1B_DataStructure this is
          ! the case, since Init_L1B_GWD_ADS() is called with N_Meas=0
          ! and N_range_gates=0. However, for the 2nd and next BRC's an
          ! explicit call to Empty_L1B_BinaryDatasets() is needed to
          ! restore this condition, before entering this reading code.
          call Init_L1B_GWD_ADS(L1B%GWD_ADS, N_meas_Max, error_flag)
          IF (error_flag .ne. no_error) return
       ELSE
          call logmsg(log_error,"ERROR in ReadL1Bfile_DBL(): "//&
               "the L1B%GWD_ADS structure seems not allocated !!!")
          error_flag = error_programming
          return
       END IF

       IF ( (DataSetRecord_to_read .ge. 1) .and. &
            (DataSetRecord_to_read .le. &
                L1B_Headers%SPH%Ground_Wind_Detection_DSD%&
                            nr_of_dataset_records) ) THEN

          call seek_dataset(L1B_Headers%SPH%Ground_Wind_Detection_DSD,&
                            DataSetRecord_to_read, &
                            fileunit=fileunit, &
                            file_type="L1B", &
                            dataset_name="GWD_ADS", &
                            error_flag=error_flag)
          IF (error_flag .ne. no_error) goto 999
          
          ! store the reading start location
          inquire(unit=fileunit,nextrec=pos_start)

          call logmsg(log_info,"reading L1B%GWD_ADS nr. "//&
                      trim(adjustl(dsr_txt)))

          call Read_L1B_GWD_ADS(fileunit, N_Meas_Max, L1B%GWD_ADS, error_flag,&
                                workaround_pre_1_08,workaround_pre_5_00, &
                                workaround_pre_5_04)
          IF (error_flag .ne. no_error) return

          ! store the reading stop location
          inquire(unit=fileunit,nextrec=pos_end)

          nbytes_expected = Get_ByteSize_L1B_GWD_ADS(L1B%GWD_ADS, &
                                                     workaround_pre_1_08,&
                                                     workaround_pre_5_00,&
                                                     workaround_pre_5_04)
          call verify_dataset_nbytes(L1B_Headers%SPH%Ground_Wind_Detection_DSD,&
                                     pos_start, pos_end, nbytes_expected, &
                                     "L1B", "GWD_ADS", error_flag)
          if (error_flag .ne. no_error) goto 999

          call logmsg(log_info,"done reading L1B%GWD_ADS")
       ELSE
          write(num_dsr_txt,*,err=997) &
               L1B_Headers%SPH%Geolocation_DSD%nr_of_dataset_records

          call logmsg(log_error,&
               "ERROR in ReadL1Bfile_DBL()==>Read_L1B_GWD_ADS: "//&
               "invalid DSR number: "//&
               "DataSetRecord_to_read = "//trim(adjustl(dsr_txt))//&
               " L1B%SPH%Geolocation_DSD%nr_of_dataset_records = "//&
               trim(adjustl(num_dsr_txt)))
          error_flag = error_reading_file
          return
       END IF
       !  #]
    END IF ! do_ReadGWD

    IF (do_ReadMeas) THEN
       !  #[
       ! note: each BRC will have this dataset
       ! see L1A Data Set Descriptors in section 6.2.1 of L1B IODD v.3-10

       IF (associated(L1B%Meas_ADS)) THEN
          ! REMARK: this structure is allocated at this point, but its sub-
          ! structures should still be nullified, and are only allocated in the
          ! init routine below. After calling Init_L1B_DataStructure this is
          ! the case, since Init_L1B_Meas_ADS() is called with N_Meas=0
          ! and N_range_gates=0. However, for the 2nd and next BRC's an
          ! explicit call to Empty_L1B_BinaryDatasets() is needed to
          ! restore this condition, before entering this reading code.
          call Init_L1B_Meas_ADS(L1B%Meas_ADS, N_meas_Max, N_range_gates, &
                                error_flag)
          IF (error_flag .ne. no_error) return
       ELSE
          call logmsg(log_error,"ERROR in ReadL1Bfile_DBL(): "//&
               "the L1B%Meas_ADS structure seems not allocated !!!")
          error_flag = error_programming
          return
       END IF

       IF ( (DataSetRecord_to_read .ge. 1) .and. &
            (DataSetRecord_to_read .le. &
            L1B_Headers%SPH%Measurement_DSD%nr_of_dataset_records) ) THEN

          call seek_dataset(L1B_Headers%SPH%Measurement_DSD, &
                            DataSetRecord_to_read, &
                            fileunit=fileunit, &
                            file_type="L1B", &
                            dataset_name="Meas_ADS", &
                            error_flag=error_flag)
          IF (error_flag .ne. no_error) goto 999

          ! store the reading start location
          inquire(unit=fileunit,nextrec=pos_start)

          call logmsg(log_info,"reading L1B%Meas_ADS nr. "//&
                      trim(adjustl(dsr_txt)))
          
          call Read_L1B_Meas_ADS(fileunit, N_Meas_Max, N_range_gates, &
                                 L1B%Meas_ADS, error_flag)
          IF (error_flag .ne. no_error) return

          ! store the reading stop location
          inquire(unit=fileunit,nextrec=pos_end)

          nbytes_expected = GetByteSize_L1B_Meas_ADS(L1B%Meas_ADS)
          call verify_dataset_nbytes(L1B_Headers%SPH%Measurement_DSD,&
                                     pos_start, pos_end, nbytes_expected, &
                                     "L1B", "Meas_ADS", error_flag)
          if (error_flag .ne. no_error) goto 999

          call logmsg(log_info,"done reading L1B%Meas_ADS")
       ELSE
          write(num_dsr_txt,*,err=997) &
               L1B_Headers%SPH%Geolocation_DSD%nr_of_dataset_records

          call logmsg(log_error,"ERROR in ReadL1Bfile_DBL(): "//&
               "invalid DSR number: "//&
               "DataSetRecord_to_read = "//trim(adjustl(dsr_txt))//&
               " L1B_Headers%SPH%Measurement_DSD%nr_of_dataset_records = "//&
               trim(adjustl(num_dsr_txt)))
          error_flag = error_reading_file
          return
       END IF
       !  #]
    END IF ! do_ReadMeas

    if (.not. workaround_pre_5_00) then
       ! NOTE that this dataset was only added in version 5.00
       ! so don't try to read it for earlier versions
    IF (do_ReadMieCorePars) THEN
       !  #[
       ! note: there will be allways just one dataset of this type
       ! no matter how many BRCs are present.
       ! (see table 6-54 in section 6.2.1 of the L1B IODD v3-10)

       IF (associated(L1B%MieCorePars_ADS)) THEN
          call Init_L1B_MieCorePars_ADS(L1B%MieCorePars_ADS, error_flag)
          IF (error_flag .ne. no_error) return
       ELSE
          call logmsg(log_error,"ERROR in ReadL1Bfile_DBL(): "//&
               "the L1B%MieCorePars_ADS structure seems not allocated !!!")
          error_flag = error_programming
          return
       END IF

       call seek_dataset(L1B_Headers%SPH%Mie_Core_Params_DSD, &
                         DataSetRecord_to_read=1, fileunit=fileunit, &
                         file_type="L1B", dataset_name="Mie_Core_Params_ADS", &
                         error_flag=error_flag)
       IF (error_flag .ne. no_error) goto 999

       ! store the reading start location
       inquire(unit=fileunit,nextrec=pos_start)

       call logmsg(log_info,"reading L1B%MieCorePars_ADS")

       call Read_L1B_MieCorePars_ADS(L1B%MieCorePars_ADS, fileunit, error_flag)
       IF (error_flag .ne. no_error) return

       ! store the reading stop location
       inquire(unit=fileunit,nextrec=pos_end)

       nbytes_expected = GetByteSize_L1B_MieCorePars_ADS()
       call verify_dataset_nbytes(L1B_Headers%SPH%Mie_Core_Params_DSD,&
                                  pos_start, pos_end, nbytes_expected, &
                                  "L1B", "MieCorePars_ADS", error_flag)
       if (error_flag .ne. no_error) goto 999

       call logmsg(log_info,"done reading L1B%MieCorePars_ADS")
       !  #]
    END IF
    end if

    IF (do_ReadCal) THEN
       !  #[
       ! note: there will be allways just one dataset of this type
       ! no matter how many BRCs are present.
       ! (see table 6-54 in section 6.2.1 of the L1B IODD v3-10)

       IF (associated(L1B%Cal_ADS)) THEN
          ! REMARK: this structure is allocated at this point, but its sub-
          ! structures should still be nullified, and are only allocated in the
          ! init routine below. After calling Init_L1B_DataStructure this is
          ! the case. However, for the 2nd and next BRC's an
          ! explicit call to Empty_L1B_BinaryDatasets() is needed to
          ! restore this condition, before entering this reading code.
          call Init_L1B_Cal_ADS(L1B%Cal_ADS, &
                                int(L1B_Headers%SPH%NF_Order_Max,IntAul), &
                                error_flag)
          IF (error_flag .ne. no_error) return
       ELSE
          print *,"ERROR in ReadL1Bfile_DBL()==>Read_L1B_Cal_ADS:"
          print *,"the L1B%Cal_ADS structure seems not allocated !!!"
          error_flag = error_programming
          return
       END IF

       !IF ( (DataSetRecord_to_read .ge. 1) .and. &
       !     (DataSetRecord_to_read .le. &
       !              L1B%SPH%Cal_DSD%nr_of_dataset_records) ) THEN
          call Read_L1B_Cal_ADS(L1B_Headers%SPH%Cal_DSD,fileunit,&
                              ! DataSetRecord_to_read,&
                                int(L1B_Headers%SPH%NF_Order_Max,IntAul), &
                                L1B%Cal_ADS,error_flag)
          IF (error_flag .ne. no_error) return
       !ELSE
       !   print *,"ERROR in ReadL1Bfile_DBL()==>Read_L1B_Cal_ADS:"
       !   print *,"DataSetRecord_to_read = ",DataSetRecord_to_read
       !   print *,"This is outside the available range of datasets !!!"
       !   print *,"L1B%SPH%Cal_DSD%nr_of_dataset_records = ",&
       !        L1B%SPH%Cal_DSD%nr_of_dataset_records
       !   error_flag = error_reading_file
       !   return
       !END IF
       print *,"done reading L1B%Cal_Char_GADS"
       !  #]
    END IF ! do_ReadCal

    IF (do_ReadUS) THEN
       !  #[
       ! note: each BRC will have this dataset
       ! see L1A Data Set Descriptors in section 6.2.1 of L1B IODD v.3-10

       IF (associated(L1B%US_MDS)) THEN
          ! REMARK: this structure is allocated at this point, but its sub-
          ! structures should still be nullified, and are only allocated in the
          ! init routine below. After calling Init_L1B_DataStructure this is
          ! the case, since Init_L1B_Meas_ADS() is called with N_Meas=0
          ! and N_range_gates=0. However, for the 2nd and next BRC's an
          ! explicit call to Empty_L1B_BinaryDatasets() is needed to
          ! restore this condition, before entering this reading code.
          call Init_L1B_US_MDS(L1B%US_MDS,N_meas_Max,N_range_gates,error_flag)
          IF (error_flag .ne. no_error) return
       ELSE
          print *,"ERROR in ReadL1Bfile_DBL()==>Read_L1B_US_MDS:"
          print *,"the L1B%US_MDS structure seems not allocated !!!"
          error_flag = error_programming
          return
       END IF

       IF ( (DataSetRecord_to_read .ge. 1) .and. &
            (DataSetRecord_to_read .le. &
                     L1B_Headers%SPH%Useful_Signal_DSD%nr_of_dataset_records) ) THEN
          call Read_L1B_US_MDS(L1B_Headers%SPH%Useful_Signal_DSD,fileunit,&
               DataSetRecord_to_read,N_Meas_Max,&
               N_range_gates,L1B%US_MDS,error_flag)
          IF (error_flag .ne. no_error) return
       ELSE
          print *,"ERROR in ReadL1Bfile_DBL()==>Read_L1B_US_MDS:"
          print *,"DataSetRecord_to_read = ",DataSetRecord_to_read
          print *,"This is outside the available range of datasets !!!"
          print *,"L1B%SPH%Useful_Signal_DSD%nr_of_dataset_records = ",&
               L1B_Headers%SPH%Useful_Signal_DSD%nr_of_dataset_records
          error_flag = error_reading_file
          return
       END IF
       print *,"done reading L1B%US_MDS"
       !  #]
    END IF ! do_ReadUS

    IF (do_ReadWV) THEN
       !  #[
       ! note: each BRC will have this dataset
       ! see L1A Data Set Descriptors in section 6.2.1 of L1B IODD v.3-10

       IF (associated(L1B%WV_MDS)) THEN
          ! REMARK: this structure is allocated at this point, but its sub-
          ! structures should still be nullified, and are only allocated in the
          ! init routine below. After calling Init_L1B_DataStructure this is
          ! the case, since Init_L1B_Meas_ADS() is called with N_Meas=0
          ! and N_range_gates=0. However, for the 2nd and next BRC's an
          ! explicit call to Empty_L1B_BinaryDatasets() is needed to
          ! restore this condition, before entering this reading code.
          call Init_L1B_WV_MDS(L1B%WV_MDS,N_meas_Max,N_range_gates,error_flag)
          IF (error_flag .ne. no_error) return
       ELSE
          call logmsg(log_error,"ERROR in ReadL1Bfile_DBL(): "//&
               "the L1B%WV_MDS structure seems not allocated !!!")
          error_flag = error_programming
          return
       END IF

       IF ( (DataSetRecord_to_read .ge. 1) .and. &
            (DataSetRecord_to_read .le. &
            L1B_Headers%SPH%Wind_Velocity_DSD%nr_of_dataset_records) ) THEN
          call Read_L1B_WV_MDS(L1B_Headers%SPH%Wind_Velocity_DSD,fileunit,&
                               DataSetRecord_to_read,N_Meas_Max,&
                               N_range_gates,L1B%WV_MDS,workaround_pre_5_00,&
                               workaround_pre_5_06,error_flag)
          IF (error_flag .ne. no_error) return
       ELSE
          print *,"ERROR in ReadL1Bfile_DBL()==>Read_L1B_WV_MDS:"
          print *,"DataSetRecord_to_read = ",DataSetRecord_to_read
          print *,"This is outside the available range of datasets !!!"
          print *,"L1B%SPH%Wind_Velocity_DSD%nr_of_dataset_records = ",&
               L1B_Headers%SPH%Wind_Velocity_DSD%nr_of_dataset_records
          error_flag = error_reading_file
          return
       END IF
       !  #]
    END IF ! do_ReadWV

    close(unit=fileunit)
    call free_lun(fileunit)

    call logmsg(log_progress,"done with reading L1B datafile")

    return

997 call logmsg(log_error,"Error in ReadL1Bfile_DBL: could not convert "//&
         "nr_of_dataset_records integer into a string")
    return

998 call logmsg(log_error,"Error in ReadL1Bfile_DBL: could not convert "//&
         "Which_DSR integer into a string")
    return

999 print *,"ABORTING subroutine ReadL1Bfile_DBL"
    call CloseDirectBinaryFile(fileunit)
    return

  end subroutine ReadL1Bfile_DBL
    !  #]
  !---------------------------------
end module ReadL1Bdata
