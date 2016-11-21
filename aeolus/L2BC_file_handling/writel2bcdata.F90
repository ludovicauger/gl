module WriteL2BCdata
  !  #[ Description:
  !
  !     a module to write the 2 files describing the L2BC product
  !     of the Aeolus instrument
  !
  ! created:     29-Aug-2005 by J. de Kloe, KNMI
  !
  ! History:
  ! 28-Nov-2005 P. Poli    coded WriteL2BtoBinaryFile
  ! 03-Jan-2006 J. de Kloe changed 1_i8_ in 1 to prevent warnings
  ! 03-Jan-2006 J. de Kloe small interface change in xml_module
  ! 10-Jan-2006 P. Poli    calling writing of PCD_ADS
  ! 11-Jan-2006 J. de Kloe removed no longer used DateTimeMod
  ! 26-Jan-2006 P. Poli    calling writing of Geoloc_ADS
  ! 02-Mar-2006 J. de Kloe adapted to changes in the XML_module
  ! 30-Mar-2006 J. de Kloe Set M_Meas in
  !                        L2B_SPH, pending further merges from
  !                        nl8_aeolus0004_L2BtoTXT2
  ! 12-May-2006 D. Tan     Null use of ParKind1 module
  ! 13-Jul-2006 D. Tan     Re-order DSDs, remove 4 unnecessary messages
  ! 17-Jul-2006 D. Tan     Add DSDs for L1B_Product and CLM_Product,
  !                        and RBC_ADS becomes RBC_Product
  ! 08-Sep-2006 J. de Kloe activated the L2Bresultdir setting
  ! 27-Oct-2006 D. Tan     Generalize to L2B/L2C alternatives.
  ! 30-Oct-2006 J. de Kloe added subroutine WriteProductList()
  ! 17-Nov-2006 J. de Kloe removed setting of empty DSD filenames
  !                        and small interface change in Fill_DSD_items
  ! 20-Nov-2006 J. de Kloe adapted WriteProductList to take into account
  !                        the possible path name before the JobOrder
  !                        filename given on the commandline
  ! 17-Feb-2007 J. de Kloe adapted to possibility of unprocessed BRC's
  ! 23-Feb-2007 J. de Kloe small change in preparation of the removal
  !                        of the summaryvars datastructure
  ! 02-Mar-2007 J. de Kloe added several folding marks 
  ! 02-Mar-2007 J. de Kloe adapted to the latest IODD change 
  !                        (reordering of DSD's)
  ! 02-Mar-2007 J. de Kloe corrected the bug in the DSD filling in case
  !                        of reference DSD's (all numbers should be set 
  !                        to zero then, but some attempt to calculate
  !                        the numbers was implemented anyway)
  ! 15-Mar-2007 J. de Kloe removed use of Summaryvars
  ! 16-Mar-2007 J. de Kloe small bugfix in filling of Num_Data_Sets field
  !                        of the MPH.
  ! 19-Mar-2007 J. de Kloe remove an unused variable
  ! 20-Mar-2007 J. de Kloe added consistency checks on M_Meas, M_Mie and
  !                        M_Rayleigh
  ! 24-Apr-2007 J. de Kloe some cleanups
  ! 06-Jun-2007 P. Poli    modified consisteny checks on M_Mie, M_Rayleigh:
  !                        they have to be larger than or equal to 
  !                        N_Obs_Mie_Actual and N_Obs_Rayleigh_Actual in 
  !                        each BRC (and not necessarily equal)
  ! 07-Jun-2007 J. de Kloe adapted to the changed xml interface
  ! 13-Jun-2007 J. de Kloe changed the interface of WriteL2BCfile
  !                        and removed truncation of filenames
  ! 20-Jul-2007 J. de Kloe added call to xml_tree_set_schema()
  ! 03-Sep-2007 P. Poli    modified WriteL2BCfile to allow using L2BC header
  !                        information from another datastructure,
  !                        change L2BC_DataType to L2BC_BRC_DataType 
  !                        and L2BC_HDR_DataType
  ! 10-Oct-2007 J. de Kloe added a missing nullify()
  ! 05-Nov-2007 J. de Kloe added setting of the xml namespace
  ! 16-Jan-2008 J. de Kloe phase out integer kind i_
  ! 21-Jan-2008 J. de kloe added workaround in call to Write_MPH_to_KVT
  !                        and to GetByteSize_MPH_KVT
  !                        to not change the fileformat for now.
  ! 25-Jan-2008 J. de Kloe fix a last small 64-bit incompatibility
  ! 21-Feb-2008 J. de Kloe removed the workaround again since it was
  !                        caused by a misunderstanding on L1B side
  ! 12-Mar-2008 J. de Kloe adapted to changed interface of DirectBinaryIO
  ! 27-Mar-2008 J. de Kloe fix a little bug which leads to reporting the
  !                        filesize of the binary file to be -1 when
  !                        the product file is not written in the current
  !                        directory
  ! 17-Jul-2008 J. de Kloe make some conversions to IntAl explicit
  ! 19-Jun-2009 J. de Kloe added some extra checks to let the binary write
  !                        routine handle empty L2B files as well
  ! 28-Mar-2011 J. de Kloe adapt to changed datasetdescriptor interface
  ! 06-Apr-2011 J. de Kloe a number of clean-ups
  ! 27-May-2011 J. de Kloe remove no longer usefull tests on unused
  !                        N_Meas fields from the L2C datasets
  ! 13-Sep-2011 J. de Kloe adapt to changed interfaces
  ! 21-Sep-2011 J. de Kloe adapt some sanity tests to the new grouping
  ! 14-Nov-2011 J. de Kloe adapt to namechange for N_Meas_in_group
  ! 24-Nov-2011 J. de Kloe adapted to l2b_pcd changes
  ! 28-Feb-2012 J. de Kloe adapted to reorganised L2B format
  ! 01-Mar-2012 J. de Kloe make compatible to 8-byte default integers
  ! 08-Mar-2012 J. de Kloe adapted to l2b_meas_pcd changes
  ! 16-Mar-2012 J. de Kloe added Mie/Rayleigh grouping datasets
  ! 10-May-2012 J. de Kloe adapt to changed interfaces
  ! 27-Nov-2012 J. de Kloe remove no longer needed init_KVT_module routine
  ! 27-Feb-2014 J. de Kloe adapt to changes in DirectBinary module
  ! 28-Feb-2014 J. de Kloe apply directbinaryio fileunits to allow buffering
  !                        (and remove inquire statements as a bonus)
  ! 02-Dec-2014 J. de Kloe split schema namespace and version (AE-IPF-191)
  ! 19-Nov-2015 J. de Kloe change log levels as suggested by PDGS
  !
  !  #]
  !  #[ Modules used:

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L2BC_DataStructure, only: L2BC_HDR_DataType, L2BC_BRC_DataType, &
                                set_L2BC_string
  USE FixedHeader, only: Copy_FH_to_xml_tree, file_type_L2B_N, file_type_L2C_N
  USE MainProductHeader, only: Copy_MPH_to_xml_tree, &
                               Write_MPH_to_KVT, Fill_MPH_Sizes, &
                               GetByteSize_MPH_KVT
  USE DataSetDescriptor, only: Init_DSD, Print_DSD, DSD_type, &
       Fill_DSD_items, maxlen_Filename, GetByteSize_DSD_KVT, &
       get_size_of_one_dsr, get_size_of_ds
  USE L2BC_SPH, only: Copy_L2BC_SPH_to_xml_tree, GetByteSize_L2BC_SPH_KVT, &
       Write_L2BC_SPH_to_KVT, &
       Num_DSD_L2B, Num_DS_L2B, Num_DSD_L2C, Num_DS_L2C, &
       L2B_DS_Name_Meas_Map_ADS,      L2B_DS_Type_Meas_Map_ADS, &
       L2B_DS_Name_Mie_Grouping_ADS,  L2B_DS_Type_Mie_Grouping_ADS, &
       L2B_DS_Name_Rayl_Grouping_ADS, L2B_DS_Type_Rayl_Grouping_ADS, &
       L2B_DS_Name_Mie_Geoloc_ADS,    L2B_DS_Type_Mie_Geoloc_ADS, &
       L2B_DS_Name_Rayl_Geoloc_ADS,   L2B_DS_Type_Rayl_Geoloc_ADS, &
       L2B_DS_Name_AMD_PCD_ADS,       L2B_DS_Type_AMD_PCD_ADS, &
       L2B_DS_Name_Meas_PCD_ADS,      L2B_DS_Type_Meas_PCD_ADS, &
       L2B_DS_Name_Mie_Wind_PCD_ADS,  L2B_DS_Type_Mie_Wind_PCD_ADS, &
       L2B_DS_Name_Rayl_Wind_PCD_ADS, L2B_DS_Type_Rayl_Wind_PCD_ADS, &
       L2B_DS_Name_Mie_Wind_MDS,      L2B_DS_Type_Mie_Wind_MDS, &
       L2B_DS_Name_Rayl_Wind_MDS,     L2B_DS_Type_Rayl_Wind_MDS, &
       L2B_DS_Name_Mie_Profile_MDS,   L2B_DS_Type_Mie_Profile_MDS, &
       L2B_DS_Name_Rayl_Profile_MDS,  L2B_DS_Type_Rayl_Profile_MDS, &
       L2C_DS_Name_Mie_AssimPCD_ADS,  L2C_DS_Type_Mie_AssimPCD_ADS, &
       L2C_DS_Name_Rayl_AssimPCD_ADS, L2C_DS_Type_Rayl_AssimPCD_ADS, &
       L2C_DS_Name_MieVec_MDS,        L2C_DS_Type_MieVec_MDS, &
       L2C_DS_Name_RayleighVec_MDS,   L2C_DS_Type_RayleighVec_MDS, &
       L2B_DS_Name_L1B_Product,       L2B_DS_Type_L1B_Product, &
       L2B_DS_Name_Aux_Met_MDS,       L2B_DS_Type_Aux_Met_MDS, &
       L2B_DS_Name_Aux_RBC_Product,   L2B_DS_Type_Aux_RBC_Product, &
       L2B_DS_Name_Aux_CLM_Product,   L2B_DS_Type_Aux_CLM_Product, &
       L2B_DS_Name_Aux_CAL_Product,   L2B_DS_Type_Aux_CAL_Product, &
       L2B_DS_Name_L2B_Param_ADS,     L2B_DS_Type_L2B_Param_ADS, &
       L2C_DS_Name_L2B_Product,       L2C_DS_Type_L2B_Product, &
       L2C_DS_Name_L2C_Param_ADS,     L2C_DS_Type_L2C_Param_ADS
  USE L2B_Meas_Map_ADS, only: Get_ByteSize_L2B_Meas_Map_ADS, &
                              Write_L2B_Meas_Map_ADS
  USE L2B_Grouping_ADS, only: Get_ByteSize_L2B_Grouping_ADS, &
       Write_L2B_Grouping_ADS
  USE L2B_Geoloc_ADS, only: Write_L2B_Geoloc_ADS, GetByteSize_L2B_Geoloc_ADS
  USE L2B_AMD_PCD_ADS, only: Write_L2B_AMD_PCD_ADS, GetByteSize_L2B_AMD_PCD_ADS
  USE L2B_Meas_PCD_ADS, only: Write_L2B_Meas_PCD_ADS, &
       GetByteSize_L2B_Meas_PCD_ADS
  USE L2B_Mie_Wind_PCD_ADS, only: Write_L2B_Mie_Wind_PCD_ADS, &
                                  GetByteSize_L2B_MieWind_PCD_ADS
  USE L2B_Rayleigh_Wind_PCD_ADS, only: Write_L2B_Rayleigh_Wind_PCD_ADS, &
                                       GetByteSize_L2BRaylWind_PCDADS
  USE L2B_Mie_MDS, only: Write_L2B_Mie_MDS, Get_ByteSize_L2B_Mie_MDS
  USE L2B_Rayleigh_MDS, only: Write_L2B_Rayleigh_MDS, &
                              Get_ByteSize_L2B_Rayleigh_MDS
  USE L2B_Wind_Profiles_MDS, only: GetByteSize_L2B_WindProfile_MDS, &
                                   Write_L2B_Wind_Profile_MDS
  USE L2C_Mie_AssimPCD_ADS, only: Write_L2C_Mie_AssimPCD_ADS, &
                                  GetByteSize_L2C_Mie_AssPCD_ADS
  USE L2C_Rayleigh_AssimPCD_ADS, only: Write_L2C_Rayleigh_AssimPCD_ADS, &
                                       GetByteSize_L2C_RaylAssPCD_ADS
  USE L2C_MieVec_MDS,      only: Write_L2C_MieVec_MDS, &
                                 Get_ByteSize_L2C_MieVec_MDS
  USE L2C_RayleighVec_MDS, only: Write_L2C_RayleighVec_MDS, &
                                 Get_ByteSize_L2C_RaylVec_MDS

  USE XML_module, only: xml_node_type, &
       Init_XML, xml_tree_print, xml_tree_write, create_xml_tree, &
       xml_tree_create_header, delete_xml_tree, ee_h_name, &
       xml_tree_set_namespace, uri_ns_header, xml_tree_set_schema_version

  USE KVT_module, only: max_str_len
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module, OpenDirectBinaryFile, &
                            CloseDirectBinaryFile, SetFilePointer, BigEndian, &
                            DirectBinaryIO_fileunit_type, GetFilePointer

  ! support modules
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE ErrorHandler, only: no_error, error_xml, error_programming, &
                          error_opening_file, &
                          error_writing_file, error_allocate
  USE LunManager, only: get_lun, free_lun
  USE EE_CFI_Datatypes, only: IntAd, IntAul, IntAuc, IntAl, IntAus
  USE StringTools, only: Join_path_and_filename, Split_path_and_filename
  USE c_support, only: get_filesize
  USE AeolusConstants, only: iodd_version_L2B_N, iodd_version_L2C_N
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
  public :: WriteL2BCfile, InitWriteL2BCfileModule, WriteProductListL2BC
  !  #]
contains
  !---------------------------------
  subroutine InitWriteL2BCfileModule(error_flag)
    !  #[
    integer,           intent(out) :: error_flag

    error_flag = no_error

    call Init_DirectBinaryIO_module(FileByteOrder=BigEndian,&
                                    error_flag=error_flag)
    if (error_flag .ne. no_error) return

    call Init_XML(error_flag)
    if (error_flag .ne. no_error) return

    module_is_initialised = .true.

  end subroutine InitWriteL2BCfileModule
    !  #]
  subroutine WriteL2BCfile(L2BC_Headers, L2BC, &
       L2BCresultdir, L1Bfilename, NWPfilename, RBCfilename, &
       CLMfilename, CALfilename, Paramfilename, error_flag, &
       L2Bfilename,Param2Cfilename, L2C_flag )
    !  #[

    type(L2BC_HDR_DataType), intent(inout) :: L2BC_Headers
    type(L2BC_BRC_DataType), intent(inout) :: L2BC
    character(len=*), intent(in)  :: L2BCresultdir
    character(len=*), intent(in)  :: L1Bfilename
    character(len=*), intent(in)  :: NWPfilename
    character(len=*), intent(in)  :: RBCfilename
    character(len=*), intent(in)  :: CLMfilename
    character(len=*), intent(in)  :: CALfilename
    character(len=*), intent(in)  :: Paramfilename
    integer,          intent(out) :: error_flag ! output
    ! WARNING: this L2Bfilename field is only to be used to import the L2B
    ! filename when writing an L2C file!
    ! When a L2B file is to be written, the filename is generated
    ! from the FixedHeader fields and is no input for this routine!!
    character(len=*), optional, intent(in) :: L2Bfilename     ! L2B only
    character(len=*), optional, intent(in) :: Param2Cfilename ! L2C only
    logical,          optional, intent(in) :: L2C_flag        ! switch

    ! local variables
    character(len=256) :: filename_hdr
    character(len=256) :: filename_dbl
    character(len=256) :: path
    character(len=256) :: tmp_filename
    logical            :: L2C_flag_local
    character(len=3)   :: L2BC_string
    character(len=12)  :: filesize_string
    integer            :: filesize
    character(len=256) :: L2Bfilename_local     ! only needed for L2C products
    character(len=256) :: Param2Cfilename_local ! only needed for L2C products
    character(len=256) :: xml_namespace_L2BC
    character(len=256) :: schemaversion

    ! general xml items
    TYPE(xml_node_type), pointer :: xml_tree

    ! init
    error_flag = no_error
    tmp_filename(:) = ' '
    nullify(xml_tree)

    ! do this in 2 steps to circumvent a bug in ifort v8.1
    tmp_filename = Join_path_and_filename(L2BCresultdir, &
       L2BC_Headers%FH%File_Name)
    filename_hdr = trim(tmp_filename)//".HDR"
    filename_dbl = trim(tmp_filename)//".DBL"

    IF (.not. module_is_initialised) THEN
       call logmsg(log_error,"ERROR in WriteL2BCfile: "//&
            "the WriteL2BCfile module should be initialised before use !")
       error_flag = error_programming
       return
    END IF

    L2C_flag_local=.false.
    IF (present(L2C_flag)) L2C_flag_local=L2C_flag

    L2BC_string=set_L2BC_string(L2C_flag_local)

    call logmsg(log_progress,"WriteL2BCfile: Writing "//L2BC_string//&
                " output file...")

    ! Write the DBL file including MPH, SPH, and data and figure out size

    L2Bfilename_local = "[Undefined]"
    IF (L2C_flag_local) THEN
       IF (present(L2Bfilename)) THEN
          L2Bfilename_local = L2Bfilename
       ELSE
          ! use the old workaround to not break any tests
          L2Bfilename_local = L2BC_Headers%FH%File_Name
          L2Bfilename_local(18:18) = 'B'
          ! This should change "2C" into "2B".
       END IF
    END IF

    Param2Cfilename_local = "[Undefined]"
    IF (present(Param2Cfilename)) &
         Param2Cfilename_local = Param2Cfilename

    ! NOTE that this WriteL2BCtoBinaryFile fills the sizes in the MPH, SPH
    !      and DSD structures, and therefore it must be called first
    !       before trying to construct the XML header file !!!
    call WriteL2BCtoBinaryFile(L2BC_Headers, L2BC, &
         L2BC_string, filename_dbl,&
         L1Bfilename, NWPfilename, CLMfilename, CALfilename, &
         Paramfilename, RBCfilename, &
         L2Bfilename_local, Param2Cfilename_local, &
         L2C_flag   = L2C_flag_local, &
         error_flag = error_flag)
    IF (error_flag .ne. no_error) return

    ! allocate a datastructure to hold the xml data
    ! and get a pointer to it, and fill it with the xml root tag pair:
    ! <Earth_Explorer_File><\Earth_Explorer_File>

    ! allocate and init the datastructure
    call create_xml_tree(xml_tree, error_flag)
    IF (error_flag .ne. no_error) return
    ! create a blank header (fixed+variable) and define the root
    call xml_tree_create_header(xml_tree, ee_h_name, error_flag)
    IF (error_flag .ne. no_error) return

    ! define which xml namespace should be used
    ! (this call must be done after the call to xml_tree_create_header()
    !  otherwise the simple_xml version cannot retrieve the needed 
    !  node_name of the root tag)
    !example: xmlns="http://www.esa.int/schemas/ae/ALD_U_N_2B_01.01"
    !uri_ns_header    ! defined in xml_module
    !file_type_L2B_N  ! defined in FixedHeader
    !iodd_version_L2B ! defined in AeolusConstants
    IF (L2C_flag_local) THEN
       xml_namespace_L2BC = trim(uri_ns_header)//trim(file_type_L2C_N)
       schemaversion = iodd_version_L2C_N
    ELSE
       xml_namespace_L2BC = trim(uri_ns_header)//trim(file_type_L2B_N)
       schemaversion = iodd_version_L2B_N
    END IF

    ! add the namespace schemaversion attribute/tag
    call xml_tree_set_schema_version(xml_tree, schemaversion, error_flag)
    IF (error_flag .ne. no_error) return

    ! set the namespace tag
    call xml_tree_set_namespace(xml_tree,xml_namespace_L2BC,error_flag)
    IF (error_flag .ne. no_error) return

    ! fill all FH items in the xml tree
    path = "/"//ee_h_name
    call Copy_FH_to_xml_tree(L2BC_Headers%FH, path, xml_tree, error_flag)
    IF (error_flag .ne. no_error) return
    ! fill all MPH items in the xml tree
    call Copy_MPH_to_xml_tree(L2BC_Headers%MPH, path, xml_tree, error_flag)
    IF (error_flag .ne. no_error) return
    ! fill all L2B/C SPH items in the xml tree
    call Copy_L2BC_SPH_to_xml_tree(L2BC_Headers%SPH, path, xml_tree, &
                                   error_flag, L2C_flag_local)
    IF (error_flag .ne. no_error) return

    ! Write the HDR file including FH, MPH, and SPH
    call xml_tree_write(xml_tree, filename_hdr, error_flag)
    IF (error_flag .ne. no_error) return

    call delete_xml_tree(xml_tree,error_flag)
    IF (error_flag .ne. no_error) return

    call logmsg(log_progress,"Successfully written productfile: "//&
                trim(L2BC_Headers%FH%File_Name))
    
    filesize = get_filesize(filename_dbl)
    if (filesize .eq.-1) then
       call logmsg(log_error,"ERROR in WriteL2BCfile: filesize after "//&
            "writing the binary product file is -1. This indicates a "//&
            "programming error in the writel2bcdata module.")
       error_flag = error_programming
       return
    end if

    write(filesize_string,"(i12)",err=999) filesize
    call logmsg(log_progress,"Size of binary productfile was: "//&
                             trim(filesize_string)//" bytes")

    ! TODO: add a GetByteSize_L2BC_DataStructure routine
    !       and check if this number is as expected

    call logmsg(log_debug,"WriteL2BCfile: done writing L2BC output file")

    return

999 call logmsg(log_error,"ERROR in WriteL2BCfile: could not convert size "//&
                          "of binary product file to a string")
    error_flag = error_writing_file
    return

  end subroutine WriteL2BCfile
    !  #]
  !---------------------------------
  subroutine WriteL2BCtoBinaryFile(L2BC_Headers, L2BC,&
               L2BC_string, filename_dbl,&
               L1Bfilename, NWPfilename, CLMfilename, CALfilename, &
               Paramfilename, RBCfilename, &
               L2Bfilename, Param2Cfilename, &
               L2C_flag, error_flag)
    !  #[
    type(L2BC_HDR_DataType), intent(inout) :: L2BC_Headers
    type(L2BC_BRC_DataType), intent(inout) :: L2BC
    character(len=3),   intent(in)  :: L2BC_string     ! "L2B" or "L2C"
    character(len=256), intent(in)  :: filename_dbl
    character(len=*),   intent(in)  :: L1Bfilename
    character(len=*),   intent(in)  :: NWPfilename
    character(len=*),   intent(in)  :: CLMfilename
    character(len=*),   intent(in)  :: CALfilename
    character(len=*),   intent(in)  :: Paramfilename
    character(len=*),   intent(in)  :: RBCfilename
    character(len=*),   intent(in)  :: L2Bfilename     ! for L2C products only
    character(len=*),   intent(in)  :: Param2Cfilename ! for L2C products only
    logical,            intent(in)  :: L2C_flag        ! switch
    integer,            intent(out) :: error_flag ! output

    ! local variables
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit
    integer            :: AllocStatus, error_flag_close
    character(len=30)  :: actual_size_str

    ! remark: this routine has no optional inputs anymore, which simplifies
    ! the code quite a bit.
    ! All optional input handling is done in WriteL2BCfile above
    ! which is the main entry point anyway for this module

    ! remark: variables used in the inquire() call must be default integers
    ! so don't force them to be 4 or 8 bytes 
    integer            :: loc_size, size_of_ds, size_of_dsr, i
    integer(i8_)       :: endpos, begpos
    integer(i8_)       :: filepos_before, filepos_after
    integer(IntAl)     :: Dsr_Size, Num_Dsd, Num_Attached_DS, Num_Ds
    integer(IntAd)     :: Ds_Offset
    integer(IntAd)     :: Tot_Product_Size
    character(len=6)   :: str_cntr

    call logmsg(log_debug,"WriteL2BCtoBinaryFile: writing "//&
                L2BC_string//" data to binary file: "//trim(filename_dbl))

    !  #[ fill Meas_Map_DSD
    IF (.not. associated(L2BC_Headers%SPH%Meas_Map_DSD)) THEN
       allocate(L2BC_Headers%SPH%Meas_Map_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%Meas_Map_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    Dsr_size = 0
    Num_Ds = 0
    IF (associated(L2BC%Meas_Map_ADS)) THEN
       Num_Ds = int(size(L2BC%Meas_Map_ADS), IntAl)
       IF (Num_Ds .gt. 0) THEN
          Dsr_size = int(Get_ByteSize_L2B_Meas_Map_ADS(),IntAl)
       END IF
    END IF

    ! calculate Ds_offset
    Ds_offset = GetByteSize_MPH_KVT() + &
                GetByteSize_L2BC_SPH_KVT(L2C_flag)

    ! Meas_Map is an attached annotation dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L2BC_Headers%SPH%Meas_Map_DSD, &
             L2B_DS_Name_Meas_Map_ADS, L2B_DS_Type_Meas_Map_ADS, &
             Ds_Offset, Num_Ds, Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size*Num_Ds
    !  #]
    !  #[ fill Mie_Grouping_DSD
    IF (.not. associated(L2BC_Headers%SPH%Mie_Grouping_DSD)) THEN
       allocate(L2BC_Headers%SPH%Mie_Grouping_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%Mie_Grouping_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    Dsr_size = int(Get_ByteSize_L2B_Grouping_ADS(),IntAl)
    Num_Ds = 0
    IF (associated(L2BC%Mie_Grouping_ADS)) &
         Num_Ds = int(size(L2BC%Mie_Grouping_ADS), IntAl)

    ! Mie_Grouping is an attached annotation dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L2BC_Headers%SPH%Mie_Grouping_DSD, &
             L2B_DS_Name_Mie_Grouping_ADS, &
             L2B_DS_Type_Mie_Grouping_ADS, &
             Ds_Offset, Num_Ds, Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size*Num_Ds
    !  #]
    !  #[ fill Rayleigh_Grouping_DSD
    IF (.not. associated(L2BC_Headers%SPH%Rayleigh_Grouping_DSD)) THEN
       allocate(L2BC_Headers%SPH%Rayleigh_Grouping_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%Rayleigh_Grouping_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    Dsr_size = int(Get_ByteSize_L2B_Grouping_ADS(),IntAl)
    Num_Ds = 0
    IF (associated(L2BC%Rayleigh_Grouping_ADS)) &
         Num_Ds = int(size(L2BC%Rayleigh_Grouping_ADS), IntAl)

    ! Rayleigh_Grouping is an attached annotation dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L2BC_Headers%SPH%Rayleigh_Grouping_DSD, &
             L2B_DS_Name_Rayl_Grouping_ADS, &
             L2B_DS_Type_Rayl_Grouping_ADS, &
             Ds_Offset, Num_Ds, Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size*Num_Ds
    !  #]
    !  #[ fill Mie_Geolocation_DSD
    IF (.not. associated(L2BC_Headers%SPH%Mie_Geolocation_DSD)) THEN
       allocate(L2BC_Headers%SPH%Mie_Geolocation_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%Mie_Geolocation_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999    

    ! Ds_offset has already been set above
    Dsr_size = int(GetByteSize_L2B_Geoloc_ADS(),IntAl)
    Num_Ds = 0
    if (associated(L2BC%Mie_Geoloc_ADS)) &
         Num_Ds = int(size(L2BC%Mie_Geoloc_ADS),IntAl)
    
    ! Mie_Geolocation is an attached annotation dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L2BC_Headers%SPH%Mie_Geolocation_DSD, &
             L2B_DS_Name_Mie_Geoloc_ADS, L2B_DS_Type_Mie_Geoloc_ADS, &
             Ds_Offset, Num_Ds, Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size*Num_Ds

    !  #]
    !  #[ fill Rayleigh_Geolocation_DSD
    IF (.not. associated(L2BC_Headers%SPH%Rayleigh_Geolocation_DSD)) THEN
       allocate(L2BC_Headers%SPH%Rayleigh_Geolocation_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%Rayleigh_Geolocation_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999    

    ! Ds_offset has already been set above
    Dsr_size = int(GetByteSize_L2B_Geoloc_ADS(),IntAl)
    Num_Ds = 0
    if (associated(L2BC%Rayleigh_Geoloc_ADS)) &
         Num_Ds = int(size(L2BC%Rayleigh_Geoloc_ADS),IntAl)

    ! Rayleigh_Geolocation is an attached annotation dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L2BC_Headers%SPH%Rayleigh_Geolocation_DSD, &
             L2B_DS_Name_Rayl_Geoloc_ADS, L2B_DS_Type_Rayl_Geoloc_ADS, &
             Ds_Offset, Num_Ds, Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size*Num_Ds

    !  #]
    !  #[ fill AMD_PCD_DSD
    IF (.not. associated(L2BC_Headers%SPH%AMD_PCD_DSD)) THEN
       allocate(L2BC_Headers%SPH%AMD_PCD_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%AMD_PCD_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    Num_Ds = 0
    Dsr_size = 0
    IF (associated(L2BC%AMD_PCD_ADS)) THEN
       Num_Ds = int(size(L2BC%AMD_PCD_ADS),IntAl)
       IF (Num_Ds .gt. 0) THEN
          Dsr_size = int(GetByteSize_L2B_AMD_PCD_ADS(),IntAl)
       END IF
    END IF
    ! Ds_offset has already been set above

    ! AMD_PCD is an attached annotation dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L2BC_Headers%SPH%AMD_PCD_DSD, &
             L2B_DS_Name_AMD_PCD_ADS, L2B_DS_Type_AMD_PCD_ADS, &
             Ds_Offset, Num_Ds, Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size*Num_Ds
    !  #]
    !  #[ fill Meas_PCD_DSD
    IF (.not. associated(L2BC_Headers%SPH%Meas_PCD_DSD)) THEN
       allocate(L2BC_Headers%SPH%Meas_PCD_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%Meas_PCD_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    Num_Ds = 0
    Dsr_size = 0
    IF (associated(L2BC%Meas_PCD_ADS)) THEN
       Num_Ds = int(size(L2BC%Meas_PCD_ADS),IntAl)
       IF (Num_Ds .gt. 0) THEN
          Dsr_size = int(GetByteSize_L2B_Meas_PCD_ADS(),IntAl)
       END IF
    END IF
    ! Ds_offset has already been set above

    ! Meas_PCD is an attached annotation dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L2BC_Headers%SPH%Meas_PCD_DSD, &
             L2B_DS_Name_Meas_PCD_ADS, L2B_DS_Type_Meas_PCD_ADS, &
             Ds_Offset, Num_Ds, Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size*Num_Ds
    !  #]
    !  #[ fill Mie_Wind_PCD_DSD
    IF (.not. associated(L2BC_Headers%SPH%Mie_Wind_PCD_DSD)) THEN
       allocate(L2BC_Headers%SPH%Mie_Wind_PCD_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%Mie_Wind_PCD_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    Num_Ds = 0
    IF (associated(L2BC%Mie_Wind_PCD_ADS)) &
         Num_Ds = int(size(L2BC%Mie_Wind_PCD_ADS), IntAl)

    Dsr_size = int(GetByteSize_L2B_MieWind_PCD_ADS(),IntAl)
    ! Ds_offset has already been set above

    ! Mie_Wind_PCD is an attached annotation dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L2BC_Headers%SPH%Mie_Wind_PCD_DSD, &
             L2B_DS_Name_Mie_Wind_PCD_ADS, L2B_DS_Type_Mie_Wind_PCD_ADS, &
             Ds_Offset, Num_Ds, Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size*Num_Ds
    !  #]
    !  #[ fill Rayleigh_Wind_PCD_DSD
    IF (.not. associated(L2BC_Headers%SPH%Rayleigh_Wind_PCD_DSD)) THEN
       allocate(L2BC_Headers%SPH%Rayleigh_Wind_PCD_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%Rayleigh_Wind_PCD_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    Num_Ds = 0
    IF (associated(L2BC%Rayleigh_Wind_PCD_ADS)) &
         Num_Ds = int(size(L2BC%Rayleigh_Wind_PCD_ADS), IntAl)

    Dsr_size = int(GetByteSize_L2BRaylWind_PCDADS(), IntAl)
    ! Ds_offset has already been set above

    ! Rayleigh_Wind_PCD is an attached annotation dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L2BC_Headers%SPH%Rayleigh_Wind_PCD_DSD, &
             L2B_DS_Name_Rayl_Wind_PCD_ADS, L2B_DS_Type_Rayl_Wind_PCD_ADS, &
             Ds_Offset, Num_Ds, Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size*Num_Ds
    !  #]
    !  #[ fill Mie_Wind_DSD
    IF (.not. associated(L2BC_Headers%SPH%Mie_Wind_DSD)) THEN
       allocate(L2BC_Headers%SPH%Mie_Wind_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%Mie_Wind_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    Dsr_size = int(Get_ByteSize_L2B_Mie_MDS(), IntAl)
    Num_Ds = 0
    IF (associated(L2BC%Mie_Wind_MDS)) &
         Num_Ds = int(size(L2BC%Mie_Wind_MDS),IntAl)
    ! Ds_offset has already been set above

    ! Mie_Wind is an attached measurement dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L2BC_Headers%SPH%Mie_Wind_DSD, &
             L2B_DS_Name_Mie_Wind_MDS, L2B_DS_Type_Mie_Wind_MDS, &
             Ds_Offset, Num_Ds, Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size*Num_Ds
    !  #]
    !  #[ fill Rayleigh_Wind_DSD
    IF (.not. associated(L2BC_Headers%SPH%Rayleigh_Wind_DSD)) THEN
       allocate(L2BC_Headers%SPH%Rayleigh_Wind_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%Rayleigh_Wind_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    Dsr_size = int(Get_ByteSize_L2B_Rayleigh_MDS(), IntAl)
    Num_Ds = 0
    IF (associated(L2BC%Rayleigh_Wind_MDS)) &
         Num_Ds = int(size(L2BC%Rayleigh_Wind_MDS),IntAl)
    ! Ds_offset has already been set above

    ! Rayleigh_Wind is an attached measurement dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L2BC_Headers%SPH%Rayleigh_Wind_DSD, &
             L2B_DS_Name_Rayl_Wind_MDS, L2B_DS_Type_Rayl_Wind_MDS, &
             Ds_Offset, Num_Ds, Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999
    ! remember this, for use in the next DSD or in the MPH Tot_Prod_Size field
    Ds_offset = Ds_offset + Dsr_size*Num_Ds
    !  #]
    !  #[ fill Mie_Profile_DSD
    IF (.not. associated(L2BC_Headers%SPH%Mie_Profile_DSD)) THEN
       allocate(L2BC_Headers%SPH%Mie_Profile_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%Mie_Profile_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    Dsr_size = int(GetByteSize_L2B_WindProfile_MDS(),IntAl)
    Num_Ds = 0
    IF (associated(L2BC%Mie_Wind_Profile_MDS)) &
         Num_Ds = int(size(L2BC%Mie_Wind_Profile_MDS),IntAl)
    ! Ds_offset has already been set above

    ! Mie_Profile is an attached measurement dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L2BC_Headers%SPH%Mie_Profile_DSD, &
             L2B_DS_Name_Mie_Profile_MDS, L2B_DS_Type_Mie_Profile_MDS, &
             Ds_Offset, Num_Ds, Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size*Num_Ds
    !  #]
    !  #[ fill Rayleigh_Profile_DSD
    IF (.not. associated(L2BC_Headers%SPH%Rayleigh_Profile_DSD)) THEN
       allocate(L2BC_Headers%SPH%Rayleigh_Profile_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%Rayleigh_Profile_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    Dsr_size = int(GetByteSize_L2B_WindProfile_MDS(),IntAl)
    Num_Ds = 0
    IF (associated(L2BC%Rayleigh_Wind_Profile_MDS)) &
         Num_Ds = int(size(L2BC%Rayleigh_Wind_Profile_MDS),IntAl)
    ! Ds_offset has already been set above

    ! Rayleigh_Profile is an attached measurement dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L2BC_Headers%SPH%Rayleigh_Profile_DSD, &
             L2B_DS_Name_Rayl_Profile_MDS, L2B_DS_Type_Rayl_Profile_MDS, &
             Ds_Offset, Num_Ds, Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999
    ! remember this, for use in the next DSD or in the MPH Tot_Prod_Size field
    Ds_offset = Ds_offset + Dsr_size*Num_Ds
    !  #]
    
    IF (L2C_flag) THEN
       !  #[ fill Mie_Assim_PCD_DSD
       IF (.not. associated(L2BC_Headers%SPH%Mie_Assim_PCD_DSD)) THEN
          allocate(L2BC_Headers%SPH%Mie_Assim_PCD_DSD,STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
             error_flag = error_allocate
             goto 999
          END IF
       END IF
       call Init_DSD(L2BC_Headers%SPH%Mie_Assim_PCD_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 999

       Dsr_size = int(GetByteSize_L2C_Mie_AssPCD_ADS(),IntAl)
       Num_Ds = 0
       IF (associated(L2BC%Mie_Assim_PCD_ADS)) &
            Num_Ds = int(size(L2BC%Mie_Assim_PCD_ADS),IntAl)
       ! Ds_offset has already been set above
       
       ! Mie Assim. is an attached annotation dataset, 
       ! so no need to set the filename.
       call Fill_DSD_items(L2BC_Headers%SPH%Mie_Assim_PCD_DSD, &
            L2C_DS_Name_Mie_AssimPCD_ADS, L2C_DS_Type_Mie_AssimPCD_ADS, &
            Ds_Offset, Num_Ds, Dsr_Size, error_flag)
       IF (error_flag .ne. no_error) goto 999
       
       ! remember this, for use in the next DSD
       Ds_offset = Ds_offset + Dsr_size*Num_Ds
       !  #]       
       !  #[ fill Rayleigh_Assim_PCD_DSD
       IF (.not. associated(L2BC_Headers%SPH%Rayleigh_Assim_PCD_DSD)) THEN
          allocate(L2BC_Headers%SPH%Rayleigh_Assim_PCD_DSD,STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
             error_flag = error_allocate
             goto 999
          END IF
       END IF
       call Init_DSD(L2BC_Headers%SPH%Rayleigh_Assim_PCD_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 999

       Dsr_size = int(GetByteSize_L2C_RaylAssPCD_ADS(),IntAl)
       Num_Ds = 0
       IF (associated(L2BC%Rayleigh_Assim_PCD_ADS)) &
            Num_Ds = int(size(L2BC%Rayleigh_Assim_PCD_ADS),IntAl)
       ! Ds_offset has already been set above
       
       ! Rayleigh Assim. is an attached annotation dataset, 
       ! so no need to set the filename.
       call Fill_DSD_items(L2BC_Headers%SPH%Rayleigh_Assim_PCD_DSD, &
            L2C_DS_Name_Rayl_AssimPCD_ADS, L2C_DS_Type_Rayl_AssimPCD_ADS, &
            Ds_Offset, Num_Ds, Dsr_Size, error_flag)
       IF (error_flag .ne. no_error) goto 999
       
       ! remember this, for use in the next DSD
       Ds_offset = Ds_offset + Dsr_size*Num_Ds
       !  #]       
       !  #[ fill Mie_VecWind_DSD
       IF (.not. associated(L2BC_Headers%SPH%Mie_VecWind_DSD)) THEN
          allocate(L2BC_Headers%SPH%Mie_VecWind_DSD,STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
             error_flag = error_allocate
             goto 999
          END IF
       END IF
       call Init_DSD(L2BC_Headers%SPH%Mie_VecWind_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 999
 
       Dsr_size = 0
       Num_Ds = 0
       IF (associated(L2BC%Mie_VecWind_MDS)) THEN
          Num_Ds = int(size(L2BC%Mie_VecWind_MDS),IntAl)
          ! TODO: phase out these L2BC%Mie_VecWind_MDS and
          ! N_Mie_Obs_to_write parameters
          if (Num_Ds .gt. 0) &
               Dsr_size = int(Get_ByteSize_L2C_MieVec_MDS(),IntAl)
       END IF
       ! Ds_offset has already been set above
       
       ! Mie_VecWind is an attached annotation dataset, 
       ! so no need to set the filename.
       call Fill_DSD_items (L2BC_Headers%SPH%Mie_VecWind_DSD, &
            L2C_DS_Name_MieVec_MDS, L2C_DS_Type_MieVec_MDS, &
            Ds_Offset, Num_Ds, Dsr_Size, error_flag)
       IF (error_flag .ne. no_error) goto 999
       
       ! remember this, for use in the next DSD
       Ds_offset = Ds_offset + Dsr_size*Num_Ds
       !  #]
       !  #[ fill Rayleigh_VecWind_DSD
       IF (.not. associated(L2BC_Headers%SPH%Rayleigh_VecWind_DSD)) THEN
          allocate(L2BC_Headers%SPH%Rayleigh_VecWind_DSD,STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
             error_flag = error_allocate
             goto 999
          END IF
       END IF
       call Init_DSD(L2BC_Headers%SPH%Rayleigh_VecWind_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 999

       Dsr_size = 0
       Num_Ds = 0
       IF (associated(L2BC%Rayleigh_VecWind_MDS)) THEN
          Num_Ds = int(size(L2BC%Rayleigh_VecWind_MDS),IntAl)
          ! TODO: phase out these L2BC%Rayleigh_VecWind_MDS and
          ! N_Mie_Obs_to_write parameters
          if (Num_Ds .gt. 0) &
               Dsr_size = int(Get_ByteSize_L2C_RaylVec_MDS(),IntAl)
       END IF
       ! Ds_offset has already been set above
       
       ! RayleighVec is an attached measurement dataset, 
       ! so no need to set the filename.
       call Fill_DSD_items (L2BC_Headers%SPH%Rayleigh_VecWind_DSD, &
            L2C_DS_Name_RayleighVec_MDS, L2C_DS_Type_RayleighVec_MDS, &
            Ds_Offset, Num_Ds, Dsr_Size, error_flag)
       IF (error_flag .ne. no_error) goto 999
       
       ! remember this, for use in the MPH product_size field
        Ds_offset = Ds_offset + Dsr_size*Num_Ds
       !  #]
    END IF
    
    !  #[ fill L1B Product DSD
    IF (.not. associated(L2BC_Headers%SPH%l1B_DSD)) THEN
       allocate(L2BC_Headers%SPH%L1B_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%L1B_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! this is a referenced DS, so set positions and sizes to zero
    call Fill_DSD_items (L2BC_Headers%SPH%L1B_DSD, &
         L2B_DS_Name_L1B_Product, L2B_DS_Type_L1B_Product, &
         Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
         error_flag=error_flag, &
         Filename = L1Bfilename)
    IF (error_flag .ne. no_error) goto 999
    !  #]
    !  #[ fill L2B Met MDS DSD
    IF (.not. associated(L2BC_Headers%SPH%Met_DSD)) THEN
       allocate(L2BC_Headers%SPH%Met_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%Met_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! this is a referenced DS, so set positions and sizes to zero
    call Fill_DSD_items (L2BC_Headers%SPH%MET_DSD, &
         L2B_DS_Name_Aux_Met_MDS, L2B_DS_Type_Aux_Met_MDS, &
         Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
         error_flag=error_flag, &
         Filename = NWPfilename)
    IF (error_flag .ne. no_error) goto 999
    !  #]
    !  #[ fill L2B RBC ADS DSD
    IF (.not. associated(L2BC_Headers%SPH%RBC_DSD)) THEN
       allocate(L2BC_Headers%SPH%RBC_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%RBC_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! this is a referenced DS, so set positions and sizes to zero
    call Fill_DSD_items (L2BC_Headers%SPH%RBC_DSD, &
       L2B_DS_Name_Aux_RBC_Product, L2B_DS_Type_Aux_RBC_Product, &
       Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
       error_flag=error_flag, &
       Filename = RBCfilename)
    IF (error_flag .ne. no_error) goto 999
    !  #]
    !  #[ fill L2B CLM DSD
    IF (.not. associated(L2BC_Headers%SPH%CLM_DSD)) THEN
       allocate(L2BC_Headers%SPH%CLM_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%CLM_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! this is a referenced DS, so set positions and sizes to zero
    call Fill_DSD_items (L2BC_Headers%SPH%CLM_DSD, &
       L2B_DS_Name_Aux_CLM_Product, L2B_DS_Type_Aux_CLM_Product, &
       Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
       error_flag=error_flag, &
       Filename = CLMfilename)
    IF (error_flag .ne. no_error) goto 999
    !  #]
    !  #[ fill L2B CAL DSD
    IF (.not. associated(L2BC_Headers%SPH%CAL_DSD)) THEN
       allocate(L2BC_Headers%SPH%CAL_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%CAL_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! this is a referenced DS, so set positions and sizes to zero
    call Fill_DSD_items (L2BC_Headers%SPH%CAL_DSD, &
       L2B_DS_Name_Aux_CAL_Product, L2B_DS_Type_Aux_CAL_Product, &
       Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
       error_flag=error_flag, &
       Filename = CALfilename)
    IF (error_flag .ne. no_error) goto 999
    !  #]
    !  #[ fill L2B_Param ADS
    IF (.not. associated(L2BC_Headers%SPH%L2B_Param_DSD)) THEN
       allocate(L2BC_Headers%SPH%L2B_Param_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L2BC_Headers%SPH%L2B_Param_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! this is a referenced DS, so set positions and sizes to zero
    call Fill_DSD_items (L2BC_Headers%SPH%L2B_Param_DSD, &
       L2B_DS_Name_L2B_Param_ADS, L2B_DS_Type_L2B_Param_ADS, &
       Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
       error_flag=error_flag, &
       Filename = Paramfilename)
    IF (error_flag .ne. no_error) goto 999
    !  #]

    IF (L2C_flag) THEN
       !  #[ fill L2B Product DSD
       IF (.not. associated(L2BC_Headers%SPH%L2B_DSD)) THEN
          allocate(L2BC_Headers%SPH%L2B_DSD,STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
             error_flag = error_allocate
             goto 999
          END IF
       END IF
       call Init_DSD(L2BC_Headers%SPH%L2B_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 999

       ! this is a referenced DS, so set positions and sizes to zero
       call Fill_DSD_items (L2BC_Headers%SPH%L2B_DSD, &
            L2C_DS_Name_L2B_Product, L2C_DS_Type_L2B_Product, &
            Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
            error_flag=error_flag, &
            Filename = L2Bfilename)
       IF (error_flag .ne. no_error) goto 999
       !  #]
       !  #[ fill L2C_Param DSD
       IF (.not. associated(L2BC_Headers%SPH%L2C_Param_DSD)) THEN
          allocate(L2BC_Headers%SPH%L2C_Param_DSD,STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             print *,"WriteL2BCtoBinaryFile: ERROR: Allocation failure:"
             error_flag = error_allocate
             goto 999
          END IF
       END IF
       call Init_DSD(L2BC_Headers%SPH%L2C_Param_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 999

       ! this is a referenced DS, so set positions and sizes to zero
       call Fill_DSD_items (L2BC_Headers%SPH%L2C_Param_DSD, &
            L2C_DS_Name_L2C_Param_ADS, L2C_DS_Type_L2C_Param_ADS, &
            Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
            error_flag=error_flag, &
            Filename = Param2Cfilename)
       IF (error_flag .ne. no_error) goto 999
       !  #]
    END IF

    !  #[ fill L2B MPH sizes
    Tot_Product_Size = Ds_offset

    IF (L2C_flag) THEN
       Num_Dsd         = Num_DSD_L2C
       Num_Attached_DS = Num_DS_L2C
    ELSE
       Num_Dsd         = Num_DSD_L2B
       Num_Attached_DS = Num_DS_L2B
    END IF
    call Fill_MPH_Sizes(L2BC_Headers%MPH,&
                        Tot_Size      = Tot_Product_Size,&
                        Sph_Size      = GetByteSize_L2BC_SPH_KVT(L2C_flag),&
                        Num_Dsd       = Num_Dsd,&
                        Dsd_Size      = GetByteSize_DSD_KVT(),&
                        Num_Data_Sets = Num_Attached_DS,&
                        error_flag    = error_flag)
    IF (error_flag .ne. no_error) goto 999
    !  #]

    !  #[ open file
    !fileunit = get_lun()
    !IF (fileunit .lt. 0) THEN
    !   ! no fileunits available, so report an error
    !   error_flag = error_opening_file
    !   return
    !END IF
    !
    !open(unit=fileunit,file=filename_dbl,status="replace",&
    !     action="write",access="direct",recl=1,form="UNFORMATTED",ERR=996)
    
    call OpenDirectBinaryFile(filename_dbl,"write",fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 996

    !  #]
    !  #[ write L2BC MPH
    call logmsg(log_info,'WriteL2BCtoBinaryFile: writing MPH')
    call Write_MPH_to_KVT(L2BC_Headers%MPH,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998 ! abort writing the file
    !  #]
    !  #[ write L2BC SPH
    call logmsg(log_info,'WriteL2BCtoBinaryFile: writing SPH')
    call Write_L2BC_SPH_to_KVT(L2BC_Headers%SPH,fileunit,&
                               error_flag,L2C_flag=L2C_flag)
    IF (error_flag .ne. no_error) goto 998 ! abort writing the file
    !  #]

    !  #[ write L2B Meas_Map_ADS

    ! get position before writing Geolocation ADS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    ! writing Meas_Map_ADS, get size of one DS and check sizes
    Num_Ds = 0
    IF (associated(L2BC%Meas_Map_ADS)) &
         Num_Ds = int(size(L2BC%Meas_Map_ADS), IntAl)
    size_of_ds  = get_size_of_ds(L2BC_Headers%SPH%Meas_Map_DSD)
    size_of_dsr = get_size_of_one_dsr(L2BC_Headers%SPH%Meas_Map_DSD)
    do i=1,Num_Ds ! remind that Num_Ds might be zero !
       write(str_cntr,"(i6.6)",err=997) i
       call logmsg(log_info,'WriteL2BCtoBinaryFile: '//&
                   'writing Meas_Map_ADS for DSR #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       call Write_L2B_Meas_Map_ADS(fileunit, L2BC%Meas_Map_ADS(i), &
                                   error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       ! verify that all the DSRs have the same size
       IF (loc_size .ne. size_of_dsr) THEN
          call logmsg(log_error,"WriteL2BCtoBinaryFile: ERROR: "//&
                      "Meas_Map_ADS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    enddo
    ! get position and size after writing this DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL2BCtoBinaryFile:"//&
            " Total size of Meas_Map_ADS"//&
            " is not consistent with DSD content !!!"//&
            "actual DS size: "//trim(adjustl(actual_size_str))//&
            "ByteSize reported in DSD: "//&
            trim(L2BC_Headers%SPH%Meas_Map_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    !  #[ write L2B Mie_Grouping_ADS

    ! get position before writing Geolocation ADS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    ! writing Mie_Grouping_ADS, get size of one DS and check sizes
    Num_Ds = 0
    IF (associated(L2BC%Mie_Grouping_ADS)) &
         Num_Ds = int(size(L2BC%Mie_Grouping_ADS), IntAl)
    size_of_ds  = get_size_of_ds(L2BC_Headers%SPH%Mie_Grouping_DSD)
    size_of_dsr = get_size_of_one_dsr(L2BC_Headers%SPH%Mie_Grouping_DSD)
    do i=1,Num_Ds ! remind that Num_Ds might be zero !
       write(str_cntr,"(i6.6)",err=997) i
       call logmsg(log_info,'WriteL2BCtoBinaryFile: '//&
                   'writing Mie_Grouping_ADS for DSR #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       call Write_L2B_Grouping_ADS(fileunit, L2BC%Mie_Grouping_ADS(i), &
                                   error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       ! verify that all the DSRs have the same size
       IF (loc_size .ne. size_of_dsr) THEN
          call logmsg(log_error,"WriteL2BCtoBinaryFile: ERROR: "//&
                      "Mie_Grouping_ADS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    enddo
    ! get position and size after writing this DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file
    
    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL2BCtoBinaryFile:"//&
            " Total size of Mie_Grouping_ADS"//&
            " is not consistent with DSD content !!!"//&
            "actual DS size: "//trim(adjustl(actual_size_str))//&
            "ByteSize reported in DSD: "//&
            trim(L2BC_Headers%SPH%Mie_Grouping_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    !  #[ write L2B Rayleigh_Grouping_ADS

    ! get position before writing Geolocation ADS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    ! writing Rayleigh_Grouping_ADS, get size of one DS and check sizes
    Num_Ds = 0
    IF (associated(L2BC%Rayleigh_Grouping_ADS)) &
         Num_Ds = int(size(L2BC%Rayleigh_Grouping_ADS), IntAl)
    size_of_ds  = get_size_of_ds(L2BC_Headers%SPH%Rayleigh_Grouping_DSD)
    size_of_dsr = get_size_of_one_dsr(L2BC_Headers%SPH%Rayleigh_Grouping_DSD)
    do i=1,Num_Ds ! remind that Num_Ds might be zero !
       write(str_cntr,"(i6.6)",err=997) i
       call logmsg(log_info,'WriteL2BCtoBinaryFile: '//&
                   'writing Rayleigh_Grouping_ADS for DSR #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       call Write_L2B_Grouping_ADS(fileunit, L2BC%Rayleigh_Grouping_ADS(i), &
                                   error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       ! verify that all the DSRs have the same size
       IF (loc_size .ne. size_of_dsr) THEN
          call logmsg(log_error,"WriteL2BCtoBinaryFile: ERROR: "//&
                      "Rayleigh_Grouping_ADS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    enddo
    ! get position and size after writing this DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL2BCtoBinaryFile:"//&
            " Total size of Rayleigh_Grouping_ADS"//&
            " is not consistent with DSD content !!!"//&
            "actual DS size: "//trim(adjustl(actual_size_str))//&
            "ByteSize reported in DSD: "//&
            trim(L2BC_Headers%SPH%Rayleigh_Grouping_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    !  #[ write L2B Mie_Geolocation_ADS

    ! get position before writing Mie_Geolocation ADS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    ! writing Mie_Geolocation_ADS, get size of one DS and check sizes
    Num_Ds = 0
    IF (associated(L2BC%Mie_Geoloc_ADS)) &
         Num_Ds = int(size(L2BC%Mie_Geoloc_ADS), IntAl)
    size_of_ds  = get_size_of_ds(L2BC_Headers%SPH%Mie_Geolocation_DSD)
    size_of_dsr = get_size_of_one_dsr(L2BC_Headers%SPH%Mie_Geolocation_DSD)
    do i=1,Num_Ds ! remind that Num_Ds might be zero !
       write(str_cntr,"(i6.6)",err=997) i
       call logmsg(log_info,'WriteL2BCtoBinaryFile: '//&
                   'writing Mie_Geolocation_ADS for DSR #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       call Write_L2B_Geoloc_ADS(fileunit,L2BC%Mie_Geoloc_ADS(i), &
                                 error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       ! verify that all the DSRs have the same size
       IF (loc_size .ne. size_of_dsr) THEN
          call logmsg(log_error,"WriteL2BCtoBinaryFile: ERROR: "//&
                      "Mie_Geolocation_ADS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    enddo
    ! get position and size after writing this DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL2BCtoBinaryFile:"//&
            " Total size of Mie_Geolocation_ADS"//&
            " is not consistent with DSD content !!!"//&
            "actual DS size: "//trim(adjustl(actual_size_str))//&
            "ByteSize reported in DSD: "//&
            trim(L2BC_Headers%SPH%Mie_Geolocation_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    !  #[ write L2B Rayleigh_Geolocation_ADS

    ! get position before writing Rayleigh_Geolocation_ADS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    ! writing Rayleigh_Geolocation_ADS, get size of one DS and check sizes
    Num_Ds = 0
    IF (associated(L2BC%Rayleigh_Geoloc_ADS)) &
         Num_Ds = int(size(L2BC%Rayleigh_Geoloc_ADS), IntAl)
    size_of_ds  = get_size_of_ds(L2BC_Headers%SPH%Rayleigh_Geolocation_DSD)
    size_of_dsr = get_size_of_one_dsr(L2BC_Headers%SPH%Rayleigh_Geolocation_DSD)
    do i=1,Num_Ds ! remind that Num_Ds might be zero !
       write(str_cntr,"(i6.6)",err=997) i
       call logmsg(log_info,'WriteL2BCtoBinaryFile: '//&
               'writing Rayleigh_Geolocation_ADS for DSR #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file
       
       call Write_L2B_Geoloc_ADS(fileunit, &
                  L2BC%Rayleigh_Geoloc_ADS(i), error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       ! verify that all the DSRs have the same size
       IF (loc_size .ne. size_of_dsr) THEN
          call logmsg(log_error,"WriteL2BCtoBinaryFile: ERROR: "//&
                      "Rayleigh_Geolocation_ADS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    enddo
    ! get position and size after writing this DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL2BCtoBinaryFile:"//&
            " Total size of Rayleigh_Geolocation_ADS"//&
            " is not consistent with DSD content !!!"//&
            "actual DS size: "//trim(adjustl(actual_size_str))//&
            "ByteSize reported in DSD: "//&
            trim(L2BC_Headers%SPH%Rayleigh_Geolocation_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    !  #[ write L2B AMD_PCD_ADS

    ! get position before writing AMD PCD ADS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    ! writing AMD_PCD_ADS, get size of one DS and check sizes
    Num_Ds = 0
    IF (associated(L2BC%AMD_PCD_ADS)) &
         Num_Ds = int(size(L2BC%AMD_PCD_ADS), IntAl)
    size_of_ds  = get_size_of_ds(L2BC_Headers%SPH%AMD_PCD_DSD)
    size_of_dsr = get_size_of_one_dsr(L2BC_Headers%SPH%AMD_PCD_DSD)
    do i=1,Num_Ds
       write(str_cntr,"(i6.6)",err=997) i
       call logmsg(log_info,'WriteL2BCtoBinaryFile: '//&
                   'writing AMD_PCD_ADS for DSR #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       call Write_L2B_AMD_PCD_ADS(fileunit,L2BC%AMD_PCD_ADS(i), error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       IF (loc_size .ne. size_of_dsr) THEN
          call logmsg(log_error,"WriteL2BCtoBinaryFile: ERROR: "//&
                      "AMD_PCD_ADS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    enddo
    ! get position and size after writing one DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL2BCtoBinaryFile:"//&
            " Total size of AMD_PCD_ADS"//&
            " is not consistent with DSD content !!!"//&
            " actual DS size: "//trim(adjustl(actual_size_str))//&
            " ByteSize reported in DSD: "//&
            trim(L2BC_Headers%SPH%AMD_PCD_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    !  #[ write L2B Meas_PCD_ADS

    ! get position before writing BRC PCD ADS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file
    
    ! writing BRC PCD_ADS, get size of one DS and check sizes
    Num_Ds = 0
    IF (associated(L2BC%Meas_PCD_ADS)) &
         Num_Ds = int(size(L2BC%Meas_PCD_ADS), IntAl)
    size_of_ds  = get_size_of_ds(L2BC_Headers%SPH%Meas_PCD_DSD)
    size_of_dsr = get_size_of_one_dsr(L2BC_Headers%SPH%Meas_PCD_DSD)
    do i=1,Num_Ds
       write(str_cntr,"(i6.6)",err=997) i
       call logmsg(log_info,'WriteL2BCtoBinaryFile: '//&
                   'writing Meas_PCD_ADS for DSR #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       call Write_L2B_Meas_PCD_ADS(fileunit,L2BC%Meas_PCD_ADS(i), error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       IF (loc_size .ne. size_of_dsr) THEN
          call logmsg(log_error,"WriteL2BCtoBinaryFile: ERROR: "//&
                      "Meas_PCD_ADS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    enddo
    ! get position and size after writing one DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL2BCtoBinaryFile:"//&
            " Total size of Meas_PCD_ADS"//&
            " is not consistent with DSD content !!!"//&
            " actual DS size: "//trim(adjustl(actual_size_str))//&
            " ByteSize reported in DSD: "//&
            trim(L2BC_Headers%SPH%Meas_PCD_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    !  #[ write L2B Mie_Wind_PCD_ADS

    ! get position before writing Mie_Wind_PCD_ADS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    ! writing Mie_Wind PCD_ADS, get size of one DS and check sizes
    Num_Ds = 0
    IF (associated(L2BC%Mie_Wind_PCD_ADS)) &
         Num_Ds = int(size(L2BC%Mie_Wind_PCD_ADS), IntAl)
    size_of_ds  = get_size_of_ds(L2BC_Headers%SPH%Mie_Wind_PCD_DSD)
    size_of_dsr = get_size_of_one_dsr(L2BC_Headers%SPH%Mie_Wind_PCD_DSD)
    do i=1,Num_Ds
       write(str_cntr,"(i6.6)",err=997) i
       call logmsg(log_info,'WriteL2BCtoBinaryFile: '//&
                   'writing Mie_Wind_PCD_ADS for DSR #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       call Write_L2B_Mie_Wind_PCD_ADS(fileunit,L2BC%Mie_Wind_PCD_ADS(i), &
                                       error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       IF (loc_size .ne. size_of_dsr) THEN
          call logmsg(log_error,"WriteL2BCtoBinaryFile: ERROR: "//&
                      "Mie_Wind_PCD_ADS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    enddo
    ! get position and size after writing one DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL2BCtoBinaryFile:"//&
            " Total size of Mie_Wind_PCD_ADS"//&
            " is not consistent with DSD content !!!"//&
            " actual DS size: "//trim(adjustl(actual_size_str))//&
            " ByteSize reported in DSD: "//&
            trim(L2BC_Headers%SPH%Mie_Wind_PCD_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    !  #[ write L2B Rayleigh_Wind_PCD_ADS

    ! get position before writing Rayleigh_Wind_PCD_ADS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    ! writing RayleighWind PCD_ADS, get size of one DS and check sizes
    Num_Ds = 0
    IF (associated(L2BC%Rayleigh_Wind_PCD_ADS)) &
         Num_Ds = int(size(L2BC%Rayleigh_Wind_PCD_ADS), IntAl)
    size_of_ds  = get_size_of_ds(L2BC_Headers%SPH%Rayleigh_Wind_PCD_DSD)
    size_of_dsr = get_size_of_one_dsr(L2BC_Headers%SPH%Rayleigh_Wind_PCD_DSD)
    do i=1,Num_Ds
       write(str_cntr,"(i6.6)",err=997) i
       call logmsg(log_info,'WriteL2BCtoBinaryFile: '//&
                   'writing Rayleigh_Wind_PCD_ADS for DSR #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       call Write_L2B_Rayleigh_Wind_PCD_ADS(fileunit,&
                  L2BC%Rayleigh_Wind_PCD_ADS(i), error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       IF (loc_size .ne. size_of_dsr) THEN
          call logmsg(log_error,"WriteL2BCtoBinaryFile: ERROR: "//&
                      "Rayleigh_Wind_PCD_ADS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    enddo
    ! get position and size after writing one DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL2BCtoBinaryFile:"//&
            " Total size of Rayleigh_Wind_PCD_ADS"//&
            " is not consistent with DSD content !!!"//&
            " actual DS size: "//trim(adjustl(actual_size_str))//&
            " ByteSize reported in DSD: "//&
            trim(L2BC_Headers%SPH%Rayleigh_Wind_PCD_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    !  #[ write L2B Mie_Wind_MDS

    ! get position before writing Mie_Wind_MDS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file
    
    !  writing Mie_Wind_MDS, get size of one DS and check sizes
    Num_Ds = 0
    IF (associated(L2BC%Mie_Wind_MDS)) &
         Num_Ds = int(size(L2BC%Mie_Wind_MDS), IntAl)
    size_of_ds  = get_size_of_ds(L2BC_Headers%SPH%Mie_Wind_DSD)
    size_of_dsr = get_size_of_one_dsr(L2BC_Headers%SPH%Mie_Wind_DSD)
    do i=1,Num_Ds
       write(str_cntr,"(i6.6)",err=997) i
       call logmsg(log_info,'WriteL2BCtoBinaryFile: '//&
                   'writing Mie_Wind_MDS for DSR #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       call Write_L2B_Mie_MDS(fileunit,L2BC%Mie_Wind_MDS(i),error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       IF (loc_size.ne.size_of_dsr) THEN
          call logmsg(log_error,"'WriteL2BCtoBinaryFile: ERROR: "//&
               "Mie_Wind_MDS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    enddo

    ! get position and size after writing one DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL2BCtoBinaryFile:"//&
            " Total size of Mie_Wind_MDS"//&
            " is not consistent with DSD content !!!"//&
            " actual DS size: "//trim(adjustl(actual_size_str))//&
            " ByteSize reported in DSD: "//&
            trim(L2BC_Headers%SPH%Mie_Wind_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    !  #[ write L2B Rayleigh_Wind_MDS

    ! get position before writing Rayleigh_Wind_MDS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    ! writing Rayleigh_Wind_MDS, get size of one DS and check sizes
    Num_Ds = 0
    IF (associated(L2BC%Rayleigh_Wind_MDS)) &
         Num_Ds = int(size(L2BC%Rayleigh_Wind_MDS), IntAl)
    size_of_ds  = get_size_of_ds(L2BC_Headers%SPH%Rayleigh_Wind_DSD)
    size_of_dsr = get_size_of_one_dsr(L2BC_Headers%SPH%Rayleigh_Wind_DSD)
    do i=1,Num_Ds
       write(str_cntr,"(i6.6)",err=997) i
       call logmsg(log_info,'WriteL2BCtoBinaryFile: '//&
                   'writing Rayleigh_Wind_MDS for DSR #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       call Write_L2B_Rayleigh_MDS(fileunit,&
                  L2BC%Rayleigh_Wind_MDS(i), error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       IF (loc_size .ne. &
            get_size_of_one_dsr(L2BC_Headers%SPH%Rayleigh_Wind_DSD)) THEN
          call logmsg(log_error,"WriteL2BCtoBinaryFile: ERROR: "//&
                      "Rayleigh_Wind_MDS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    enddo

    ! get position and size after writing one DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL2BCtoBinaryFile:"//&
            " Total size of Rayleigh_Wind_MDS"//&
            " is not consistent with DSD content !!!"//&
            " actual DS size: "//trim(adjustl(actual_size_str))//&
            " ByteSize reported in DSD: "//&
            trim(L2BC_Headers%SPH%Rayleigh_Wind_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    !  #[ write L2B Mie_Wind_Profile_MDS

    ! get position before writing Mie_Wind_Profile_MDS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file
    
    !  writing Mie_Profile_MDS, get size of one DS and check sizes
    Num_Ds = 0
    IF (associated(L2BC%Mie_Wind_Profile_MDS)) &
         Num_Ds = int(size(L2BC%Mie_Wind_Profile_MDS), IntAl)
    size_of_ds  = get_size_of_ds(L2BC_Headers%SPH%Mie_Profile_DSD)
    size_of_dsr = get_size_of_one_dsr(L2BC_Headers%SPH%Mie_Profile_DSD)
    do i=1,Num_Ds
       write(str_cntr,"(i6.6)",err=997) i
       call logmsg(log_info,'WriteL2BCtoBinaryFile: '//&
                   'writing Mie_Wind_Profile_MDS for DSR #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       call Write_L2B_Wind_Profile_MDS(fileunit,L2BC%Mie_Wind_Profile_MDS(i), &
                                      error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       IF (loc_size.ne.size_of_dsr) THEN
          call logmsg(log_error,"'WriteL2BCtoBinaryFile: ERROR: "//&
               "Mie_Wind_Profile_MDS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    enddo

    ! get position and size after writing one DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL2BCtoBinaryFile:"//&
            " Total size of Mie_Wind_Profile_MDS"//&
            " is not consistent with DSD content !!!"//&
            " actual DS size: "//trim(adjustl(actual_size_str))//&
            " ByteSize reported in DSD: "//&
            trim(L2BC_Headers%SPH%Mie_Profile_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    !  #[ write L2B Rayleigh_Wind_Profile_MDS

    ! get position before writing Rayleigh_Wind_Profile_MDS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    ! writing Rayleigh_Wind_Profile_MDS, get size of one DS and check sizes
    Num_Ds = 0
    IF (associated(L2BC%Rayleigh_Wind_Profile_MDS)) &
         Num_Ds = int(size(L2BC%Rayleigh_Wind_Profile_MDS), IntAl)
    size_of_ds  = get_size_of_ds(L2BC_Headers%SPH%Rayleigh_Profile_DSD)
    size_of_dsr = get_size_of_one_dsr(L2BC_Headers%SPH%Rayleigh_Profile_DSD)
    do i=1,Num_Ds
       write(str_cntr,"(i6.6)",err=997) i
       call logmsg(log_info,'WriteL2BCtoBinaryFile: '//&
                'writing Rayleigh_Wind_Profile_MDS for DSR #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       call Write_L2B_Wind_Profile_MDS(fileunit,&
                  L2BC%Rayleigh_Wind_Profile_MDS(i), error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       IF (loc_size .ne. size_of_dsr) THEN
          call logmsg(log_error,"WriteL2BCtoBinaryFile: ERROR: "//&
                   "Rayleigh_Wind_Profile_MDS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    enddo

    ! get position and size after writing one DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 998 ! abort writing the file

    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL2BCtoBinaryFile:"//&
            " Total size of Rayleigh_Wind_Profile_MDS"//&
            " is not consistent with DSD content !!!"//&
            " actual DS size: "//trim(adjustl(actual_size_str))//&
            " ByteSize reported in DSD: "//&
            trim(L2BC_Headers%SPH%Rayleigh_Profile_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    IF (L2C_flag) THEN
       !  #[ write L2C Mie_AssimPCD_ADS

       ! get position before writing Mie_Assim_PCD ADS
       !inquire(unit=fileunit,nextrec=filepos_before)
       call GetFilePointer(fileunit, filepos_before, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       ! writing Mie_Assim_PCD_ADS, get size of one DS and check sizes
       Num_Ds = 0
       IF (associated(L2BC%Mie_Assim_PCD_ADS)) &
            Num_Ds = int(size(L2BC%Mie_Assim_PCD_ADS), IntAl)
       size_of_ds  = get_size_of_ds(L2BC_Headers%SPH%Mie_Assim_PCD_DSD)
       size_of_dsr = get_size_of_one_dsr(L2BC_Headers%SPH%Mie_Assim_PCD_DSD)
       do i=1,Num_Ds
          write(str_cntr,"(i6.6)",err=997) i
          call logmsg(log_info,'WriteL2BCtoBinaryFile: '//&
               'writing Mie_Assim_PCD_ADS for DSR #'//trim(str_cntr))

          !inquire(unit=fileunit,nextrec=begpos)
          call GetFilePointer(fileunit, begpos, error_flag)
          if (error_flag .ne. no_error) goto 998 ! abort writing the file

          call Write_L2C_Mie_AssimPCD_ADS(fileunit,L2BC%Mie_Assim_PCD_ADS(i),&
                                          error_flag)
          IF (error_flag .ne. no_error) goto 998
          !inquire(unit=fileunit,nextrec=endpos)
          call GetFilePointer(fileunit, endpos, error_flag)
          if (error_flag .ne. no_error) goto 998 ! abort writing the file

          endpos   = endpos-1
          loc_size = int(endpos-begpos+1)
          IF (loc_size .ne. size_of_dsr) THEN
             call logmsg(log_error,"WriteL2BCtoBinaryFile: ERROR: "//&
                  "Mie_Assim_PCD_ADS DSR has an unexpected size!")
             error_flag = error_programming
             goto 998
          ENDIF
       enddo

       ! get position and size after writing one DS
       !inquire(unit=fileunit,nextrec=filepos_after)
       call GetFilePointer(fileunit, filepos_after, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
          write(actual_size_str,*,err=995) filepos_after-filepos_before
          call logmsg(log_error,"ERROR in WriteL2BCtoBinaryFile:"//&
               " Total size of Mie_Assim_PCD_ADS"//&
               " is not consistent with DSD content !!!"//&
               " actual DS size: "//trim(adjustl(actual_size_str))//&
               " ByteSize reported in DSD: "//&
               trim(L2BC_Headers%SPH%Mie_Assim_PCD_DSD%DS_Size))
          error_flag = error_programming
          goto 998
       ENDIF
       !  #]
       !  #[ write L2C Rayleigh_AssimPCD_ADS

       ! get position before writing Rayleigh_Assim_PCD ADS
       !inquire(unit=fileunit,nextrec=filepos_before)
       call GetFilePointer(fileunit, filepos_before, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       ! writing Rayleigh_Assim_PCD_ADS, get size of one DS and check sizes
       Num_Ds = 0
       IF (associated(L2BC%Rayleigh_Assim_PCD_ADS)) &
            Num_Ds = int(size(L2BC%Rayleigh_Assim_PCD_ADS), IntAl)
       size_of_ds  = get_size_of_ds(L2BC_Headers%SPH%Rayleigh_Assim_PCD_DSD)
       size_of_dsr = get_size_of_one_dsr(L2BC_Headers%SPH%&
                                         Rayleigh_Assim_PCD_DSD)
       do i=1,Num_Ds
          write(str_cntr,"(i6.6)",err=997) i
          call logmsg(log_info,'WriteL2BCtoBinaryFile: '//&
               'writing Rayleigh_Assim_PCD_ADS for DSR #'//trim(str_cntr))

          !inquire(unit=fileunit,nextrec=begpos)
          call GetFilePointer(fileunit, begpos, error_flag)
          if (error_flag .ne. no_error) goto 998 ! abort writing the file

          call Write_L2C_Rayleigh_AssimPCD_ADS(fileunit,&
                     L2BC%Rayleigh_Assim_PCD_ADS(i),error_flag)
          IF (error_flag .ne. no_error) goto 998
          !inquire(unit=fileunit,nextrec=endpos)
          call GetFilePointer(fileunit, endpos, error_flag)
          if (error_flag .ne. no_error) goto 998 ! abort writing the file

          endpos   = endpos-1
          loc_size = int(endpos-begpos+1)
          IF (loc_size .ne. size_of_dsr) THEN
             call logmsg(log_error,"WriteL2BCtoBinaryFile: ERROR: "//&
                  "Rayleigh_Assim_PCD_ADS DSR has an unexpected size!")
             error_flag = error_programming
             goto 998
          ENDIF
       enddo

       ! get position and size after writing one DS
       !inquire(unit=fileunit,nextrec=filepos_after)
       call GetFilePointer(fileunit, filepos_after, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
          write(actual_size_str,*,err=995) filepos_after-filepos_before
          call logmsg(log_error,"ERROR in WriteL2BCtoBinaryFile:"//&
               " Total size of Rayleigh_Assim_PCD_ADS"//&
               " is not consistent with DSD content !!!"//&
               " actual DS size: "//trim(adjustl(actual_size_str))//&
               " ByteSize reported in DSD: "//&
               trim(L2BC_Headers%SPH%Rayleigh_Assim_PCD_DSD%DS_Size))
          error_flag = error_programming
          goto 998
       ENDIF
       !  #]
       !  #[ write L2C Mie VecWind MDS

       ! get position before writing Mie VecWind MDS
       !inquire(unit=fileunit,nextrec=filepos_before)
       call GetFilePointer(fileunit, filepos_before, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       ! writing Mie_VecWind_MDS, get size of one DS and check sizes
       Num_Ds = 0
       IF (associated(L2BC%Mie_VecWind_MDS)) &
            Num_Ds = int(size(L2BC%Mie_VecWind_MDS), IntAl)
       size_of_ds  = get_size_of_ds(L2BC_Headers%SPH%Mie_VecWind_DSD)
       size_of_dsr = get_size_of_one_dsr(L2BC_Headers%SPH%Mie_VecWind_DSD)

       do i=1,Num_Ds
          write(str_cntr,"(i6.6)",err=997) i
          call logmsg(log_info,'WriteL2BCtoBinaryFile: '//&
                      'writing Mie_VecWind_MDS for DSR #'//trim(str_cntr))

          !inquire(unit=fileunit,nextrec=begpos)
          call GetFilePointer(fileunit, begpos, error_flag)
          if (error_flag .ne. no_error) goto 998 ! abort writing the file

          call Write_L2C_MieVec_MDS(fileunit, L2BC%Mie_VecWind_MDS(i),&
                                    error_flag=error_flag)
          IF (error_flag .ne. no_error) goto 998
          !inquire(unit=fileunit,nextrec=endpos)
          call GetFilePointer(fileunit, endpos, error_flag)
          if (error_flag .ne. no_error) goto 998 ! abort writing the file

          endpos   = endpos-1
          loc_size = int(endpos-begpos+1)
          IF (loc_size .ne. size_of_dsr) THEN
             call logmsg(log_error,"WriteL2BCtoBinaryFile: ERROR: "//&
                      "Mie_VecWind_MDS has an unexpected size!")
             error_flag = error_programming
             goto 998
          ENDIF
       enddo

       ! get position and size after writing one DS
       !inquire(unit=fileunit,nextrec=filepos_after)
       call GetFilePointer(fileunit, filepos_after, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       size_of_ds = get_size_of_ds(L2BC_Headers%SPH%Mie_VecWind_DSD)
       IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
          write(actual_size_str,*,err=995) filepos_after-filepos_before
          call logmsg(log_error,"ERROR in WriteL2BCtoBinaryFile:"//&
               " Total size of Mie_VecWind_MDS"//&
               " is not consistent with DSD content !!!"//&
               " actual DS size: "//trim(adjustl(actual_size_str))//&
               " ByteSize reported in DSD: "//&
               trim(L2BC_Headers%SPH%Mie_VecWind_DSD%DS_Size))
          error_flag = error_programming
          goto 998
       ENDIF
       !  #]
       !  #[ write L2C Rayleigh VecWind MDS

       ! get position before writing Rayleigh VecWind MDS
       !inquire(unit=fileunit,nextrec=filepos_before)
       call GetFilePointer(fileunit, filepos_before, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       ! writing Rayleigh_VecWind_MDS, get size of one DS and check sizes
       Num_Ds = 0
       IF (associated(L2BC%Rayleigh_VecWind_MDS)) &
            Num_Ds = int(size(L2BC%Rayleigh_VecWind_MDS), IntAl)
       size_of_ds  = get_size_of_ds(L2BC_Headers%SPH%Rayleigh_VecWind_DSD)
       size_of_dsr = get_size_of_one_dsr(L2BC_Headers%SPH%Rayleigh_VecWind_DSD)

       do i=1,Num_Ds
          write(str_cntr,"(i6.6)",err=997) i
          call logmsg(log_info,'WriteL2BCtoBinaryFile: '//&
               'writing Rayleigh_VecWind_MDS for DSR #'//trim(str_cntr))

          !inquire(unit=fileunit,nextrec=begpos)
          call GetFilePointer(fileunit, begpos, error_flag)
          if (error_flag .ne. no_error) goto 998 ! abort writing the file

          call Write_L2C_RayleighVec_MDS(fileunit,&
                     L2BC%Rayleigh_VecWind_MDS(i),error_flag=error_flag)
          IF (error_flag .ne. no_error) goto 998
          !inquire(unit=fileunit,nextrec=endpos)
          call GetFilePointer(fileunit, endpos, error_flag)
          if (error_flag .ne. no_error) goto 998 ! abort writing the file

          endpos   = endpos-1
          loc_size = int(endpos-begpos+1)
          IF (loc_size .ne. size_of_dsr) THEN
             call logmsg(log_error,"WriteL2BCtoBinaryFile: ERROR: "//&
                         "Rayleigh_VecWind_MDS DSR has an unexpected size!")
             error_flag = error_programming
             goto 998
          ENDIF
       enddo
       ! get position and size after writing one DS
       !inquire(unit=fileunit,nextrec=filepos_after)
       call GetFilePointer(fileunit, filepos_after, error_flag)
       if (error_flag .ne. no_error) goto 998 ! abort writing the file

       IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
          write(actual_size_str,*,err=995) filepos_after-filepos_before
          call logmsg(log_error,"ERROR in WriteL2BCtoBinaryFile:"//&
               " Total size of Rayleigh_VecWind_MDS"//&
               " is not consistent with DSD content !!!"//&
               " actual DS size: "//trim(adjustl(actual_size_str))//&
               " ByteSize reported in DSD: "//&
               trim(L2BC_Headers%SPH%Rayleigh_VecWind_DSD%DS_Size))
          error_flag = error_programming
          goto 998
       ENDIF
       !  #]
    END IF

    !------------------------------
    ! close the file
    !------------------------------
    !close(unit=fileunit)

    call CloseDirectBinaryFile(fileunit, error_flag)
    IF (error_flag .ne. no_error) return

    !------------------------------
    ! done
    !------------------------------
    return

    !  #[ exception/error handlers 
995 call logmsg(log_error,"ERROR in WriteL2BCtoBinaryFile: "//&
         "could not convert integer filepos_after-filepos_before "//&
         "to a string")
    error_flag = error_programming
    goto 998

996 call logmsg(log_error,"ERROR could not open outputfile: "//&
         trim(filename_dbl))
    error_flag = error_opening_file
    return

997 call logmsg(log_error,"conversion error in WriteL2BCtoBinaryFile: "//&
         "could not convert the counter i to a string ..")
    error_flag = error_writing_file
    goto 998

    ! jump point in case the file was open
!998 !close(unit=fileunit)
    !call free_lun(fileunit)    
    
998 call CloseDirectBinaryFile(fileunit, error_flag_close)
    ! no return here, since we use the ABORT print below

    ! jump point in case the file was not yet open
999 call logmsg(log_error,"ABORTING subroutine WriteL2BCtoBinaryFile")
    return
    !  #]

  end subroutine WriteL2BCtoBinaryFile
    !  #]  
  !---------------------------------
  subroutine WriteProductListL2BC(L2BC_Headers,path_and_filename_JobOrder,&
                                  error_flag)
    !  #[

    ! create the little Product List file, required by the 
    ! Thin Layer system:
    type(L2BC_HDR_DataType), intent(in)  :: L2BC_Headers
    character(len=256),  intent(in)  :: path_and_filename_JobOrder
    integer,             intent(out) :: error_flag

    ! local variable
    integer            :: fileunit, l
    character(len=256) :: order_id, ProductListFileName
    character(len=256) :: filename_JobOrder
    character(len=256) :: pathname_JobOrder

    ! init
    error_flag = no_error

    call Split_path_and_filename(path_and_filename_JobOrder,&
                                 pathname_JobOrder,filename_JobOrder)

    ! expected format for filename_JobOrder is:
    ! JobOrder.<order_id>.xml
    ! so remove leading "JobOrder." and tailing ".xml"
    ! to get the <order_id> string.

    l = len_trim(filename_JobOrder)

    if (l .le. 13) then
       call logmsg(log_error,"could not extract <order_id> from "//&
            "filename_JobOrder in subroutine WriteProductListL2BC; reason: "//&
            "length filename_JobOrder is smaller than the expected minimum "//&
            "of 13 characters")
       error_flag = error_writing_file
       return
    end if
    if (filename_JobOrder(1:9) .ne. "JobOrder.") then
       call logmsg(log_error,"could not extract <order_id> from "//&
            "filename_JobOrder in subroutine WriteProductListL2BC; reason: "//&
            "filename_JobOrder does not start with string 'JobOrder'")
       error_flag = error_writing_file
       return
    end if
    if (filename_JobOrder(l-3:l) .ne. ".xml") then 
       call logmsg(log_error,"could not extract <order_id> from "//&
            "filename_JobOrder in subroutine WriteProductListL2BC; reason: "//&
            "filename_JobOrder does not have '.xml' extention")
       error_flag = error_writing_file
       return
    end if
    order_id = filename_JobOrder(10:l-4)
    !print *,"test: order_id = ",trim(order_id)
    
    ProductListFileName = &
         Join_path_and_filename(pathname_JobOrder,trim(order_id)//".LIST")
    !print *,"test: ProductListFileName = ",trim(ProductListFileName)

    fileunit = get_lun()
    open(unit=fileunit,file=ProductListFileName,status="unknown",&
         action="write",position="append",err=999)
    write(fileunit,"(a)",err=998) trim(L2BC_Headers%FH%File_Name)//".HDR"
    write(fileunit,"(a)",err=998) trim(L2BC_Headers%FH%File_Name)//".DBL"
    close(fileunit)
    call free_lun(fileunit)

    return

998 call logmsg(log_error,"could not write ProductList: "//&
                          trim(ProductListFileName))
       error_flag = error_writing_file
       return

999 call logmsg(log_error,"could not open ProductList: "//&
                          trim(ProductListFileName))
       error_flag = error_writing_file
       return

     end subroutine WriteProductListL2BC
    !  #]
  !---------------------------------
end module WriteL2BCdata
