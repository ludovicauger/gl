module WriteL1Bdata
  !  #[ Description:
  !
  !     a module to write the 2 files describing the L1B product
  !     of the Aeolus instrument
  !
  ! created: 05-Apr-2011 by J. de Kloe, KNMI
  !
  ! History:
  !   05-Apr-2011 J. de Kloe initial version, based on writel2bcdata.F90
  !   12-Apr-2011 J. de Kloe adapt to 64-bit architecture
  !   07-Jul-2011 J. de Kloe remove workarounds to read old L1B file versions
  !   23-Feb-2012 J. de Kloe adapt to changes in Get_ByteSize* functions
  !   27-Nov-2012 J. de Kloe remove no longer needed init_KVT_module routine
  !   27-Feb-2014 J. de Kloe adapt to changes in DirectBinary module
  !   06-Mar-2014 J. de Kloe move to buffering file IO for binary files
  !   04-Nov-2014 J. de Kloe add workaround for new baseline field in MPH
  !   02-Dec-2014 J. de Kloe split schema namespace and version
  !                          as required by AE-IPF-191
  !   23-Feb-2015 M. Rennie  Small change for v6.04 file format &
  !                          set workaround_no_baseline to false
  !   03-Mar-2015 J. de Kloe adapt to changed DSD list in L1B v6.04
  !   05-Mar-2015 J. de Kloe bug fix in error_flag handling
  !
  !  #]
  !  #[ Modules used:

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_DataStructure, only: L1B_HDR_DataType, L1B_BRC_DataType
  USE FixedHeader, only: Copy_FH_to_xml_tree, file_type_L1B_N
  USE MainProductHeader, only: Copy_MPH_to_xml_tree, &
                               Write_MPH_to_KVT, Fill_MPH_Sizes, &
                               GetByteSize_MPH_KVT
  USE DataSetDescriptor, only: Init_DSD, Print_DSD, DSD_type, &
       Fill_DSD_items, maxlen_Filename, GetByteSize_DSD_KVT, &
       get_size_of_one_dsr, get_size_of_ds
  USE L1B_SPH, only: Copy_L1B_SPH_to_xml_tree, GetByteSize_L1B_SPH_KVT, &
       Write_L1B_SPH_to_KVT, &
       Num_DSD_L1B, Num_DS_L1B, &
       get_N_Meas_Max, get_NF_Order_Max, &
       L1B_DS_Name_Geolocation_ADS,     L1B_DS_Type_Geolocation_ADS,&
       L1B_DS_Name_Prod_Conf_Data_ADS,  L1B_DS_Type_Prod_Conf_Data_ADS,&
       L1B_DS_Name_Ground_Wind_Det_ADS, L1B_DS_Type_Ground_Wind_Det_ADS,&
       L1B_DS_Name_Measurement_ADS,     L1B_DS_Type_Measurement_ADS,&
       L1B_DS_Name_Mie_Core_Pars_GADS,  L1B_DS_Type_Mie_Core_Pars_GADS,&
       L1B_DS_Name_Calibr_Char_GADS,    L1B_DS_Type_Calibr_Char_GADS,&
       L1B_DS_Name_Useful_Signal_DSD,   L1B_DS_Type_Useful_Signal_DSD,&
       L1B_DS_Name_Wind_Velocity_MDS,   L1B_DS_Type_Wind_Velocity_MDS,&
       L1B_DS_Name_Aeolus_L1AP,         L1B_DS_Type_Aeolus_L1AP,&
       L1B_DS_Name_Aeolus_MRC,          L1B_DS_Type_Aeolus_MRC,&
       L1B_DS_Name_Aeolus_RRC,          L1B_DS_Type_Aeolus_RRC,&
       L1B_DS_Name_Aeolus_ZWC,          L1B_DS_Type_Aeolus_ZWC,&
       L1B_DS_Name_L1B_Proc_Pars,       L1B_DS_Type_L1B_Proc_Pars,&
       L1B_DS_Name_Sat_Char,            L1B_DS_Type_Sat_Char,&
       L1B_DS_Name_Orbit_Scenario_File, L1B_DS_Type_Orbit_Scenario_File,&
       L1B_DS_Name_DEM,                 L1B_DS_Type_DEM,&
       L1B_DS_Name_Geoid_Model,         L1B_DS_Type_Geoid_Model, &
       L1B_DS_Name_HBE,                 L1B_DS_Type_HBE, &
       L1B_DS_Name_RDB,                 L1B_DS_Type_RDB, &
       L1B_DS_Name_DCMZ,                L1B_DS_Type_DCMZ
  USE L1B_Geoloc_ADS, only: Write_L1B_Geoloc_ADS, GetByteSize_L1B_Geoloc_ADS
  USE L1B_PCD_ADS, only: Write_L1B_PCD_ADS, GetByteSize_L1B_PCD_ADS
  USE L1B_GWD_ADS, only: Write_L1B_GWD_ADS, Get_ByteSize_L1B_GWD_ADS
  USE L1B_Meas_ADS, only: Write_L1B_Meas_ADS, GetByteSize_L1B_Meas_ADS
  USE L1B_MieCorePars_ADS, only: Write_L1B_MieCorePars_ADS, &
       GetByteSize_L1B_MieCorePars_ADS
  USE L1B_Cal_ADS, only: Write_L1B_Cal_ADS, GetByteSize_L1B_Cal_ADS
  USE L1B_US_MDS, only: Write_L1B_US_MDS, GetByteSize_L1B_US_MDS
  USE L1B_WV_MDS, only: Write_L1B_WV_MDS, GetByteSize_L1B_WV_MDS

  USE XML_module, only: xml_node_type, &
       Init_XML, xml_tree_print, xml_tree_write, create_xml_tree, &
       xml_tree_create_header, delete_xml_tree, ee_h_name, &
       xml_tree_set_namespace, uri_ns_header, xml_tree_set_schema_version

  USE KVT_module, only: max_str_len
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module , &
                            OpenDirectBinaryFile, CloseDirectBinaryFile, &
                            SetFilePointer, BigEndian, GetFilePointer, &
                            DirectBinaryIO_fileunit_type

  ! support modules
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE ErrorHandler, only: no_error, error_xml, error_programming, &
                          error_opening_file, &
                          error_writing_file, error_allocate
  USE LunManager, only: get_lun, free_lun
  USE EE_CFI_Datatypes, only: IntAl, IntAd !IntAul, IntAuc
  USE StringTools, only: Join_path_and_filename, Split_path_and_filename
  USE c_support, only: get_filesize
  USE AeolusConstants, only: iodd_version_L1B_N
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
  public :: WriteL1Bfile, InitWriteL1BfileModule, WriteProductListL1B
  !  #]
contains
  !---------------------------------
  subroutine InitWriteL1BfileModule(error_flag)
    !  #[
    integer,           intent(out) :: error_flag

    error_flag = no_error

    call Init_DirectBinaryIO_module(FileByteOrder=BigEndian,&
                                    error_flag=error_flag)
    if (error_flag .ne. no_error) return

    call Init_XML(error_flag)
    if (error_flag .ne. no_error) return

    module_is_initialised = .true.

  end subroutine InitWriteL1BfileModule
    !  #]
  subroutine WriteL1Bfile(Num_BRC, L1B_Headers, L1B, &
       !N_Meas_Max, NF_Order_Max, &
       L1Bresultdir, &
       L1Afilename, MRCfilename, RRCfilename, ZWCfilename, Paramfilename, &
       SatCharfilename, OrbitScenfilename, DEMfilename, GeoidModelfilename, &
       HBEfilename, RDBfilename, DCMZfilename, error_flag)
    !  #[
    integer,         intent(in) :: Num_BRC
    ! remark: Num_BRC may be less than the actual size of the L1B array
    !         when a timewindow is applied, so use automatic dimensioning
    ! (this holds for the L2BC case, is it also true for the L1B case?)
    type(L1B_HDR_DataType),               intent(inout) :: L1B_Headers
    type(L1B_BRC_DataType), dimension(:), intent(inout) :: L1B
    !integer(IntAl), intent(in) :: N_Meas_Max
    !integer(IntAl), intent(in) :: NF_Order_Max
    character(len=*), intent(in)  :: L1Bresultdir
    character(len=*), intent(in)  :: L1Afilename
    character(len=*), intent(in)  :: MRCfilename
    character(len=*), intent(in)  :: RRCfilename
    character(len=*), intent(in)  :: ZWCfilename
    character(len=*), intent(in)  :: Paramfilename
    character(len=*), intent(in)  :: SatCharfilename
    character(len=*), intent(in)  :: OrbitScenfilename
    character(len=*), intent(in)  :: DEMfilename
    character(len=*), intent(in)  :: GeoidModelfilename
    character(len=*), intent(in)  :: HBEfilename
    character(len=*), intent(in)  :: RDBfilename
    character(len=*), intent(in)  :: DCMZfilename
    integer,          intent(out) :: error_flag ! output

    ! local variables
    character(len=256) :: filename_hdr
    character(len=256) :: filename_dbl
    character(len=256) :: path
    character(len=256) :: tmp_filename
    character(len=12)  :: filesize_string
    integer            :: filesize
    character(len=256) :: xml_namespace_L1B
    character(len=256) :: schemaversion
    
    ! general xml items
    TYPE(xml_node_type), pointer :: xml_tree

    ! init
    error_flag = no_error
    tmp_filename(:) = ' '
    nullify(xml_tree)

    ! do this in 2 steps to circumvent a bug in ifort v8.1
    tmp_filename = Join_path_and_filename(L1Bresultdir, &
       L1B_Headers%FH%File_Name)
    filename_hdr = trim(tmp_filename)//".HDR"
    filename_dbl = trim(tmp_filename)//".DBL"

    IF (.not. module_is_initialised) THEN
       call logmsg(log_error,"ERROR in WriteL1Bfile: "//&
            "the WriteL1Bfile module should be initialised before use !")
       error_flag = error_programming
       return
    END IF

    call logmsg(log_info,"WriteL1Bfile: Writing L1B output file...")

    ! Write the DBL file including MPH, SPH, and data and figure out size

    ! NOTE that this WriteL1BtoBinaryFile fills the sizes in the MPH, SPH
    !      and DSD structures, and therefore it must be called first
    !       before trying to construct the XML header file !!!
    call WriteL1BtoBinaryFile(Num_BRC, L1B_Headers, L1B, filename_dbl, &
         ! N_Meas_Max, NF_Order_Max, &
         L1Afilename, MRCfilename, RRCfilename, ZWCfilename, Paramfilename, &
         SatCharfilename, OrbitScenfilename, DEMfilename, GeoidModelfilename,&
         HBEfilename, RDBfilename, DCMZfilename, error_flag)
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
    !example: xmlns="http://www.esa.int/schemas/ae/ALD_U_N_1B_03.12"
    !uri_ns_header    ! defined in xml_module
    !file_type_L1B_N  ! defined in FixedHeader
    !iodd_version_L1B ! defined in AeolusConstants
    xml_namespace_L1B = trim(uri_ns_header)//trim(file_type_L1B_N)
    schemaversion = iodd_version_L1B_N
    
    ! add the namespace schemaversion attribute/tag
    call xml_tree_set_schema_version(xml_tree, schemaversion, error_flag)
    IF (error_flag .ne. no_error) return

    ! set the namespace tag
    call xml_tree_set_namespace(xml_tree,xml_namespace_L1B,error_flag)
    IF (error_flag .ne. no_error) return

    ! fill all FH items in the xml tree
    path = "/"//ee_h_name
    call Copy_FH_to_xml_tree(L1B_Headers%FH, path, xml_tree, error_flag)
    IF (error_flag .ne. no_error) return
    ! fill all MPH items in the xml tree
    call Copy_MPH_to_xml_tree(L1B_Headers%MPH, path, xml_tree, error_flag)
    IF (error_flag .ne. no_error) return
    ! fill all L1B SPH items in the xml tree
    call Copy_L1B_SPH_to_xml_tree(L1B_Headers%SPH, path, xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    ! Write the HDR file including FH, MPH, and SPH
    call xml_tree_write(xml_tree, filename_hdr, error_flag)
    IF (error_flag .ne. no_error) return

    call delete_xml_tree(xml_tree,error_flag)
    IF (error_flag .ne. no_error) return

    call logmsg(log_progress,"Successfully written productfile: "//&
                trim(L1B_Headers%FH%File_Name))
    
    filesize = get_filesize(filename_dbl)
    if (filesize .eq.-1) then
       call logmsg(log_error,"ERROR in WriteL1Bfile: filesize after "//&
            "writing the binary product file is -1. This indicates a "//&
            "programming error in the writel1bdata module.")
       error_flag = error_programming
       return
    end if

    write(filesize_string,"(i12)",err=999) filesize
    call logmsg(log_progress,"Size of binary productfile was: "//&
                             trim(filesize_string)//" bytes")

    ! TODO: add a GetByteSize_L1B_DataStructure routine
    !       and check if this number is as expected

    call logmsg(log_debug,"WriteL1Bfile: done writing L1B output file")

    return

999 call logmsg(log_error,"ERROR in WriteL1Bfile: could not convert size "//&
                          "of binary product file to a string")
    error_flag = error_writing_file
    return

  end subroutine WriteL1Bfile
    !  #]
  !---------------------------------
  subroutine WriteL1BtoBinaryFile(Num_BRC, L1B_Headers, L1B, filename_dbl,&
       ! N_Meas_Max, NF_Order_Max, &
       L1Afilename, MRCfilename, RRCfilename, ZWCfilename, Paramfilename, &
       SatCharfilename, OrbitScenfilename, DEMfilename, GeoidModelfilename,&
       HBEfilename, RDBfilename, DCMZfilename, error_flag)
    !  #[
    integer,         intent(in) :: Num_BRC
    ! remark: Num_BRC may be less than the actual size of the L1B array
    !         when a timewindow is applied, so use automatic dimensioning
    ! (this holds for the L2BC case, is it also true for the L1B case?)
    type(L1B_HDR_DataType),              intent(inout) :: L1B_Headers
    type(L1B_BRC_DataType), dimension(:),intent(inout) :: L1B
    character(len=256), intent(in)  :: filename_dbl
    character(len=*),   intent(in)  :: L1Afilename
    character(len=*),   intent(in)  :: MRCfilename
    character(len=*),   intent(in)  :: RRCfilename
    character(len=*),   intent(in)  :: ZWCfilename
    character(len=*),   intent(in)  :: Paramfilename
    character(len=*),   intent(in)  :: SatCharfilename
    character(len=*),   intent(in)  :: OrbitScenfilename
    character(len=*),   intent(in)  :: DEMfilename
    character(len=*),   intent(in)  :: GeoidModelfilename
    character(len=*),   intent(in)  :: HBEfilename
    character(len=*),   intent(in)  :: RDBfilename
    character(len=*),   intent(in)  :: DCMZfilename
    integer,            intent(out) :: error_flag

    ! local variables
    integer            :: AllocStatus
    !integer            :: fileunit
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit
    integer            :: iBRC, error_flag_close
    character(len=30)  :: actual_size_str

    ! remark: variables used in the inquire() call must be default integers
    ! so don't force them to be 4 or 8 bytes 
    integer            :: loc_size, size_of_ds, s
    integer(i8_)       :: endpos, begpos
    integer(i8_)       :: filepos_before, filepos_after
    integer(IntAl)     :: Dsr_Size
    integer(IntAd)     :: Ds_Offset
    integer(IntAd)     :: Tot_Product_Size
    integer            :: NF_Order_max_sph, NF_Order_max_cal
    character(len=4)   :: str_cntr

    error_flag = no_error

    call logmsg(log_debug,"WriteL1BtoBinaryFile: writing "//&
                "L1B data to binary file: "//trim(filename_dbl))
    
    !  #[ consistency/sanity checks:

    IF (size(L1B) .eq. 0) THEN
       call logmsg(log_error,"The number of BRC's in the L1B array seems "//&
            "zero. This is not allowed for the L1B product!")
       error_flag = error_programming
       goto 999
    END IF

    ! NF_Order is defined both in 
    ! L1B_Cal_ADS%L1B_Char_Data%HBE_Char_Data%NF_Order
    ! and in L1B_Headers%SPH%NF_Order
    ! so check their consistency
    
    NF_Order_max_sph = get_NF_Order_Max(L1B_Headers%SPH)
    NF_Order_max_cal = 0
    if (associated(L1B(1)%Cal_ADS)) then
       NF_Order_max_cal = int(L1B(1)%Cal_ADS%L1B_Char_Data%&
                                     HBE_Char_Data%NF_Order)
    end if

    IF (NF_Order_max_sph .ne. NF_Order_max_cal) THEN
       call logmsg(log_error,"ERROR: consistency problem found in "//&
            "L1B datastructure. This is either a programming error "//&
            "or an error in composing the L1B product file.")
       print *,"TESTJOS: NF_Order_max_sph = ",NF_Order_max_sph
       print *,"TESTJOS: NF_Order_max_cal = ",NF_Order_max_cal
       error_flag = error_programming
       goto 999
    END IF

    !  #]
    !  #[ fill Geolocation_DSD

    IF (.not. associated(L1B_Headers%SPH%Geolocation_DSD)) THEN
       allocate(L1B_Headers%SPH%Geolocation_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%Geolocation_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999    

    IF (associated(L1B(1)%Geoloc_ADS)) THEN
       s = GetByteSize_L1B_Geoloc_ADS(L1B(1)%Geoloc_ADS)
       Dsr_size = int(s,IntAl)
    ELSE
       ! an unassociated dataset may occur if no BRC's at all where
       ! processed due to the <Time_Interval> setting of the JobOrder
       Dsr_size = 0
    END IF

    Ds_offset = GetByteSize_MPH_KVT() + &
                GetByteSize_L1B_SPH_KVT()
    ! Geolocation is an attached annotation dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L1B_Headers%SPH%Geolocation_DSD, &
             L1B_DS_Name_Geolocation_ADS, L1B_DS_Type_Geolocation_ADS, &
             Ds_Offset, int(Num_BRC,IntAl), Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size*Num_BRC

    !  #]
    !  #[ fill PCD_DSD

    IF (.not. associated(L1B_Headers%SPH%Product_Conf_Data_DSD)) THEN
       allocate(L1B_Headers%SPH%Product_Conf_Data_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%Product_Conf_Data_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999    

    IF (associated(L1B(1)%PCD_ADS)) THEN
       s = GetByteSize_L1B_PCD_ADS(L1B(1)%PCD_ADS)
       Dsr_size = int(s,IntAl)
    ELSE
       ! an unassociated dataset may occur if no BRC's at all where
       ! processed due to the <Time_Interval> setting of the JobOrder
       Dsr_size = 0
    END IF

    ! PCD is an attached annotation dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L1B_Headers%SPH%Product_Conf_Data_DSD, &
             L1B_DS_Name_Prod_Conf_Data_ADS, L1B_DS_Type_Prod_Conf_Data_ADS, &
             Ds_Offset, int(Num_BRC,IntAl), Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size*Num_BRC

    !  #]
    !  #[ fill GWD_DSD

    IF (.not. associated(L1B_Headers%SPH%Ground_Wind_Detection_DSD)) THEN
       allocate(L1B_Headers%SPH%Ground_Wind_Detection_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%Ground_Wind_Detection_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999    

    IF (associated(L1B(1)%GWD_ADS)) THEN
       s = Get_ByteSize_L1B_GWD_ADS(L1B(1)%GWD_ADS)
       Dsr_size = int(s,IntAl)
    ELSE
       ! an unassociated dataset may occur if no BRC's at all where
       ! processed due to the <Time_Interval> setting of the JobOrder
       Dsr_size = 0
    END IF

    ! GWD is an attached annotation dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L1B_Headers%SPH%Ground_Wind_Detection_DSD, &
             L1B_DS_Name_Ground_Wind_Det_ADS, L1B_DS_Type_Ground_Wind_Det_ADS, &
             Ds_Offset, int(Num_BRC,IntAl), Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size*Num_BRC

    !  #]
    !  #[ fill Meas_DSD

    IF (.not. associated(L1B_Headers%SPH%Measurement_DSD)) THEN
       allocate(L1B_Headers%SPH%Measurement_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%Measurement_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999    

    IF (associated(L1B(1)%Meas_ADS)) THEN
       s = GetByteSize_L1B_Meas_ADS(L1B(1)%Meas_ADS)
       Dsr_size = int(s,IntAl)
    ELSE
       ! an unassociated dataset may occur if no BRC's at all where
       ! processed due to the <Time_Interval> setting of the JobOrder
       Dsr_size = 0
    END IF

    ! Measurement is an attached annotation dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L1B_Headers%SPH%Measurement_DSD, &
             L1B_DS_Name_Measurement_ADS, L1B_DS_Type_Measurement_ADS, &
             Ds_Offset, int(Num_BRC,IntAl), Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size*Num_BRC

    !  #]
    !  #[ fill Mie_Core_Params_DSD

    IF (.not. associated(L1B_Headers%SPH%Mie_Core_Params_DSD)) THEN
       allocate(L1B_Headers%SPH%Mie_Core_Params_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%Mie_Core_Params_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999    

    IF (associated(L1B(1)%MieCorePars_ADS)) THEN
       s = GetByteSize_L1B_MieCorePars_ADS()
       Dsr_size = int(s,IntAl)
    ELSE
       ! an unassociated dataset may occur if no BRC's at all where
       ! processed due to the <Time_Interval> setting of the JobOrder
       Dsr_size = 0
    END IF

    ! MieCorePars is an attached global annotation dataset, 
    ! so no need to set the filename.
    ! This dataset only has one single DSR (hardcoded)
    call Fill_DSD_items (L1B_Headers%SPH%Mie_Core_Params_DSD, &
             L1B_DS_Name_Mie_Core_Pars_GADS, L1B_DS_Type_Mie_Core_Pars_GADS, &
             Ds_Offset, 1_IntAl, Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size ! only 1 BRC for this type!

    !  #]
    !  #[ fill Cal_DSD

    IF (.not. associated(L1B_Headers%SPH%Cal_DSD)) THEN
       allocate(L1B_Headers%SPH%Cal_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%Cal_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999    

    IF (associated(L1B(1)%Cal_ADS)) THEN
       s = GetByteSize_L1B_Cal_ADS(L1B(1)%Cal_ADS)
       Dsr_size = int(s,IntAl)
    ELSE
       ! an unassociated dataset may occur if no BRC's at all where
       ! processed due to the <Time_Interval> setting of the JobOrder
       Dsr_size = 0
    END IF

    ! Cal is an attached global annotation dataset, 
    ! so no need to set the filename.
    ! This dataset only has one single DSR (hardcoded)
    call Fill_DSD_items (L1B_Headers%SPH%Cal_DSD, &
             L1B_DS_Name_Calibr_Char_GADS, L1B_DS_Type_Calibr_Char_GADS, &
             Ds_Offset, 1_IntAl, Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size ! only 1 BRC for this type!

    !  #]
    !  #[ fill Useful_Signal_DSD

    IF (.not. associated(L1B_Headers%SPH%Useful_Signal_DSD)) THEN
       allocate(L1B_Headers%SPH%Useful_Signal_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%Useful_Signal_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999    

    IF (associated(L1B(1)%US_MDS)) THEN
       s = GetByteSize_L1B_US_MDS(L1B(1)%US_MDS)
       Dsr_size = int(s,IntAl)
    ELSE
       ! an unassociated dataset may occur if no BRC's at all where
       ! processed due to the <Time_Interval> setting of the JobOrder
       Dsr_size = 0
    END IF

    ! US is an attached measurement dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L1B_Headers%SPH%Useful_Signal_DSD, &
             L1B_DS_Name_Useful_Signal_DSD, L1B_DS_Type_Useful_Signal_DSD, &
             Ds_Offset, int(Num_BRC,IntAl), Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size*Num_BRC

    !  #]
    !  #[ fill Wind_Velocity_DSD

    IF (.not. associated(L1B_Headers%SPH%Wind_Velocity_DSD)) THEN
       allocate(L1B_Headers%SPH%Wind_Velocity_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%Wind_Velocity_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999    

    IF (associated(L1B(1)%US_MDS)) THEN
       s = GetByteSize_L1B_WV_MDS(L1B(1)%WV_MDS)
       Dsr_size = int(s,IntAl)
    ELSE
       ! an unassociated dataset may occur if no BRC's at all where
       ! processed due to the <Time_Interval> setting of the JobOrder
       Dsr_size = 0
    END IF

    ! WV is an attached measurement dataset, 
    ! so no need to set the filename.
    call Fill_DSD_items (L1B_Headers%SPH%Wind_Velocity_DSD, &
             L1B_DS_Name_Wind_Velocity_MDS, L1B_DS_Type_Wind_Velocity_MDS, &
             Ds_Offset, int(Num_BRC,IntAl), Dsr_Size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! remember this, for use in the next DSD
    Ds_offset = Ds_offset + Dsr_size*Num_BRC

    !  #]

    !  #[ fill Aeolus_L1A_Product_DSD
    IF (.not. associated(L1B_Headers%SPH%Aeolus_L1A_Product_DSD)) THEN
       allocate(L1B_Headers%SPH%Aeolus_L1A_Product_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%Aeolus_L1A_Product_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! this is a referenced DS, so set positions and sizes to zero
    call Fill_DSD_items (L1B_Headers%SPH%Aeolus_L1A_Product_DSD, &
         L1B_DS_Name_Aeolus_L1AP, L1B_DS_Type_Aeolus_L1AP, &
         Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
         error_flag=error_flag, &
         Filename=L1Afilename)
    IF (error_flag .ne. no_error) goto 999
    !  #]
    !  #[ fill Aeolus_MRC_DSD
    IF (.not. associated(L1B_Headers%SPH%Aeolus_MRC_DSD)) THEN
       allocate(L1B_Headers%SPH%Aeolus_MRC_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%Aeolus_MRC_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! this is a referenced DS, so set positions and sizes to zero
    call Fill_DSD_items (L1B_Headers%SPH%Aeolus_MRC_DSD, &
         L1B_DS_Name_Aeolus_MRC, L1B_DS_Type_Aeolus_MRC, &
         Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
         error_flag=error_flag, &
         Filename=MRCfilename)
    IF (error_flag .ne. no_error) goto 999
    !  #]
    !  #[ fill Aeolus_RRC_DSD
    IF (.not. associated(L1B_Headers%SPH%Aeolus_RRC_DSD)) THEN
       allocate(L1B_Headers%SPH%Aeolus_RRC_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%Aeolus_RRC_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! this is a referenced DS, so set positions and sizes to zero
    call Fill_DSD_items (L1B_Headers%SPH%Aeolus_RRC_DSD, &
         L1B_DS_Name_Aeolus_RRC, L1B_DS_Type_Aeolus_RRC, &
         Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
         error_flag=error_flag, &
         Filename=RRCfilename)
    IF (error_flag .ne. no_error) goto 999
    !  #]
    !  #[ fill Aeolus_ZWC_DSD
    IF (.not. associated(L1B_Headers%SPH%Aeolus_ZWC_DSD)) THEN
       allocate(L1B_Headers%SPH%Aeolus_ZWC_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%Aeolus_ZWC_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! this is a referenced DS, so set positions and sizes to zero
    call Fill_DSD_items (L1B_Headers%SPH%Aeolus_ZWC_DSD, &
         L1B_DS_Name_Aeolus_ZWC, L1B_DS_Type_Aeolus_ZWC, &
         Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
         error_flag=error_flag, &
         Filename=ZWCfilename)
    IF (error_flag .ne. no_error) goto 999
    !  #]
    !  #[ fill L1B_Proc_Params_DSD
    IF (.not. associated(L1B_Headers%SPH%L1B_Proc_Params_DSD)) THEN
       allocate(L1B_Headers%SPH%L1B_Proc_Params_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%L1B_Proc_Params_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! this is a referenced DS, so set positions and sizes to zero
    call Fill_DSD_items (L1B_Headers%SPH%L1B_Proc_Params_DSD, &
         L1B_DS_Name_L1B_Proc_Pars, L1B_DS_Type_L1B_Proc_Pars, &
         Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
         error_flag=error_flag, &
         Filename=Paramfilename)
    IF (error_flag .ne. no_error) goto 999
    !  #]
    !  #[ fill Sat_Characterisation_DSD
    IF (.not. associated(L1B_Headers%SPH%Sat_Characterisation_DSD)) THEN
       allocate(L1B_Headers%SPH%Sat_Characterisation_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%Sat_Characterisation_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! this is a referenced DS, so set positions and sizes to zero
    call Fill_DSD_items (L1B_Headers%SPH%Sat_Characterisation_DSD, &
         L1B_DS_Name_Sat_Char, L1B_DS_Type_Sat_Char, &
         Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
         error_flag=error_flag, &
         Filename=SatCharfilename)
    IF (error_flag .ne. no_error) goto 999
    !  #]
    !  #[ fill Orbit_Scenario_File_DSD
    IF (.not. associated(L1B_Headers%SPH%Orbit_Scenario_File_DSD)) THEN
       allocate(L1B_Headers%SPH%Orbit_Scenario_File_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%Orbit_Scenario_File_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! this is a referenced DS, so set positions and sizes to zero
    call Fill_DSD_items (L1B_Headers%SPH%Orbit_Scenario_File_DSD, &
         L1B_DS_Name_Orbit_Scenario_File, L1B_DS_Type_Orbit_Scenario_File, &
         Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
         error_flag=error_flag, &
         Filename=OrbitScenfilename)
    IF (error_flag .ne. no_error) goto 999
    !  #]
    !  #[ fill Digital_Elevation_Model_DSD
    IF (.not. associated(L1B_Headers%SPH%Digital_Elevation_Model_DSD)) THEN
       allocate(L1B_Headers%SPH%Digital_Elevation_Model_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%Digital_Elevation_Model_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! this is a referenced DS, so set positions and sizes to zero
    call Fill_DSD_items (L1B_Headers%SPH%Digital_Elevation_Model_DSD, &
         L1B_DS_Name_DEM, L1B_DS_Type_DEM, &
         Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
         error_flag=error_flag, &
         Filename=DEMfilename)
    IF (error_flag .ne. no_error) goto 999
    !  #]
    !  #[ fill Geoid_Model_DSD
    IF (.not. associated(L1B_Headers%SPH%Geoid_Model_DSD)) THEN
       allocate(L1B_Headers%SPH%Geoid_Model_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%Geoid_Model_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! this is a referenced DS, so set positions and sizes to zero
    call Fill_DSD_items (L1B_Headers%SPH%Geoid_Model_DSD, &
         L1B_DS_Name_Geoid_Model, L1B_DS_Type_Geoid_Model, &
         Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
         error_flag=error_flag, &
         Filename=GeoidModelfilename)
    IF (error_flag .ne. no_error) goto 999
    !  #]
    !  #[ fill HBE_DSD
    IF (.not. associated(L1B_Headers%SPH%HBE_DSD)) THEN
       allocate(L1B_Headers%SPH%HBE_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%HBE_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! this is a referenced DS, so set positions and sizes to zero
    call Fill_DSD_items (L1B_Headers%SPH%HBE_DSD, &
         L1B_DS_Name_HBE, L1B_DS_Type_HBE, &
         Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
         error_flag=error_flag, &
         Filename=HBEfilename)
    IF (error_flag .ne. no_error) goto 999
    !  #]
    !  #[ fill RDB_DSD
    IF (.not. associated(L1B_Headers%SPH%RDB_DSD)) THEN
       allocate(L1B_Headers%SPH%RDB_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%RDB_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! this is a referenced DS, so set positions and sizes to zero
    call Fill_DSD_items (L1B_Headers%SPH%RDB_DSD, &
         L1B_DS_Name_RDB, L1B_DS_Type_RDB, &
         Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
         error_flag=error_flag, &
         Filename=RDBfilename)
    IF (error_flag .ne. no_error) goto 999
    !  #]
    !  #[ fill DCMZ_DSD
    IF (.not. associated(L1B_Headers%SPH%DCMZ_DSD)) THEN
       allocate(L1B_Headers%SPH%DCMZ_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"WriteL1BtoBinaryFile: ERROR: Allocation failure:"
          error_flag = error_allocate
          goto 999
       END IF
    END IF
    call Init_DSD(L1B_Headers%SPH%DCMZ_DSD,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! this is a referenced DS, so set positions and sizes to zero
    call Fill_DSD_items (L1B_Headers%SPH%DCMZ_DSD, &
         L1B_DS_Name_DCMZ, L1B_DS_Type_DCMZ, &
         Ds_Offset=0_intAd, Num_Dsr=0_IntAl, Dsr_Size=0_IntAl, &
         error_flag=error_flag, &
         Filename=DCMZfilename)
    IF (error_flag .ne. no_error) goto 999
    !  #]

    !  #[ fill L1B MPH sizes
    Tot_Product_Size = Ds_offset
    call Fill_MPH_Sizes(L1B_Headers%MPH,&
                        Tot_Size      = Tot_Product_Size,&
                        Sph_Size      = int(GetByteSize_L1B_SPH_KVT(),IntAl),&
                        Num_Dsd       = int(Num_DSD_L1B,IntAl),&
                        Dsd_Size      = GetByteSize_DSD_KVT(),&
                        Num_Data_Sets = int(Num_DS_L1B,IntAl),&
                        error_flag    = error_flag)
    IF (error_flag .ne. no_error) goto 999
    !  #]

    !  #[ open file
    call OpenDirectBinaryFile(filename_dbl,"write",fileunit,error_flag)
    IF (error_flag .ne. no_error) THEN
       call logmsg(log_error,"ERROR could not open outputfile: "//&
                   trim(filename_dbl))
       error_flag = error_opening_file
       return
    END IF

    !  #]
    !  #[ write L1B MPH
    call logmsg(log_info,'WriteL1BtoBinaryFile: writing MPH')
    call Write_MPH_to_KVT(L1B_Headers%MPH,fileunit,error_flag, &
                          workaround_no_baseline=.false.)
    IF (error_flag .ne. no_error) goto 998 ! abort writing the file
    !  #]
    !  #[ write L1B SPH
    call logmsg(log_info,'WriteL1BtoBinaryFile: writing SPH')
    call Write_L1B_SPH_to_KVT(L1B_Headers%SPH,fileunit,&
                              error_flag)
    IF (error_flag .ne. no_error) goto 998 ! abort writing the file
    !  #]

    !  #[ write L1B Geoloc_ADS

    ! get position before writing Geolocation ADS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 999 ! abort writing the file

    ! writing Geoloc_ADS, get size of one DS and check sizes
    do iBRC=1,Num_BRC ! remind that Num_BRC might be zero !
       write(str_cntr,"(i4.4)",err=997) iBRC
       call logmsg(log_info,'WriteL1BtoBinaryFile: '//&
                   'writing Geoloc_ADS for BRC #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       call Write_L1B_Geoloc_ADS(L1B(iBRC)%Geoloc_ADS, fileunit, &
                                 error_flag=error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       ! verify that the DSR has the expected size
       IF (loc_size .ne. &
            get_size_of_one_dsr(L1B_Headers%SPH%Geolocation_DSD) ) THEN
          call logmsg(log_error,"WriteL1BtoBinaryFile: WARNING: "//&
                      "Geolocation_ADS DSR has an unexpected size")
          error_flag = error_programming
          goto 998
       ENDIF
    enddo
    ! get position and size after writing this DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 999 ! abort writing the file

    size_of_ds = get_size_of_ds(L1B_Headers%SPH%Geolocation_DSD)
    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL1BtoBinaryFile:"//&
            " Total size of Geolocation_ADS"//&
            " is not consistent with DSD content !!!"//&
            " actual DS size: "//trim(adjustl(actual_size_str))//&
            " ByteSize reported in DSD: "//&
            trim(L1B_Headers%SPH%Geolocation_DSD%DS_Size))
       goto 998
    ENDIF
    !  #]
    !  #[ write L1B PCD_ADS

    ! get position before writing PCD ADS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 999 ! abort writing the file

    ! writing PCD_ADS, get size of one DS and check sizes
    do iBRC=1,Num_BRC ! remind that Num_BRC might be zero !
       write(str_cntr,"(i4.4)",err=997) iBRC
       call logmsg(log_info,'WriteL1BtoBinaryFile: '//&
                   'writing PCD_ADS for BRC #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       call Write_L1B_PCD_ADS(L1B(iBRC)%PCD_ADS,fileunit,error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       ! verify that the DSR has the expected size
       IF (loc_size .ne. &
            get_size_of_one_dsr(L1B_Headers%SPH%Product_Conf_Data_DSD) ) THEN
          call logmsg(log_error,"WriteL1BtoBinaryFile: ERROR: "//&
                      "PCD_ADS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    enddo
    ! get position and size after writing this DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 999 ! abort writing the file

    size_of_ds = get_size_of_ds(L1B_Headers%SPH%Product_Conf_Data_DSD)
    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL1BtoBinaryFile:"//&
            " Total size of PCD_ADS"//&
            " is not consistent with DSD content !!!"//&
            " actual DS size: "//trim(adjustl(actual_size_str))//&
            " ByteSize reported in DSD: "//&
            trim(L1B_Headers%SPH%Product_Conf_Data_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    !  #[ write L1B GWD_ADS

    ! get position before writing GWD_ADS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 999 ! abort writing the file

    ! writing GWD_ADS, get size of one DS and check sizes
    do iBRC=1,Num_BRC ! remind that Num_BRC might be zero !
       write(str_cntr,"(i4.4)",err=997) iBRC
       call logmsg(log_info,'WriteL1BtoBinaryFile: '//&
                   'writing GWD_ADS for BRC #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       call Write_L1B_GWD_ADS(L1B(iBRC)%GWD_ADS,fileunit,error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       ! verify that the DSR has the expected size
       IF (loc_size .ne. get_size_of_one_dsr(L1B_Headers%SPH%&
                             Ground_Wind_Detection_DSD) ) THEN
          call logmsg(log_error,"WriteL1BtoBinaryFile: ERROR: "//&
                      "GWD_ADS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    enddo
    ! get position and size after writing this DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 999 ! abort writing the file

    size_of_ds = get_size_of_ds(L1B_Headers%SPH%Ground_Wind_Detection_DSD)
    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL1BtoBinaryFile:"//&
            " Total size of GWD_ADS"//&
            " is not consistent with DSD content !!!"//&
            " actual DS size: "//trim(adjustl(actual_size_str))//&
            " ByteSize reported in DSD: "//&
            trim(L1B_Headers%SPH%Ground_Wind_Detection_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    !  #[ write L1B Meas_ADS

    ! get position before writing Meas_ADS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 999 ! abort writing the file

    ! writing Meas_ADS, get size of one DS and check sizes
    do iBRC=1,Num_BRC  ! remind that Num_BRC might be zero !
       write(str_cntr,"(i4.4)",err=997) iBRC
       call logmsg(log_info,'WriteL1BtoBinaryFile: '//&
                   'writing Meas_ADS for BRC #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       call Write_L1B_Meas_ADS(fileunit,L1B(iBRC)%Meas_ADS,error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       ! verify that the DSR has the expected size
       IF (loc_size .ne. get_size_of_one_dsr(L1B_Headers%SPH%&
                             Measurement_DSD) ) THEN
          call logmsg(log_error,"WriteL1BtoBinaryFile: ERROR: "//&
                      "Meas_ADS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    end do
    ! get position and size after writing this DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 999 ! abort writing the file

    size_of_ds = get_size_of_ds(L1B_Headers%SPH%Measurement_DSD)
    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL1BtoBinaryFile:"//&
            " Total size of Meas_ADS"//&
            " is not consistent with DSD content !!!"//&
            " actual DS size: "//trim(adjustl(actual_size_str))//&
            " ByteSize reported in DSD: "//&
            trim(L1B_Headers%SPH%Measurement_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    !  #[ write L1B MieCorePars_ADS

    ! get position before writing MieCorePars_ADS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 999 ! abort writing the file

    ! writing MieCorePars_ADS, get size of one DS and check sizes
    if (Num_BRC .gt. 0) then ! remind that Num_BRC might be zero !
       iBRC=1
       write(str_cntr,"(i4.4)",err=997) iBRC
       call logmsg(log_info,'WriteL1BtoBinaryFile: '//&
                   'writing MieCorePars_ADS for BRC #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       call Write_L1B_MieCorePars_ADS(L1B(iBRC)%MieCorePars_ADS,&
                                      fileunit,error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       ! verify that the DSR has the expected size
       IF (loc_size .ne. get_size_of_one_dsr(L1B_Headers%SPH%&
                             Mie_Core_Params_DSD) ) THEN
          call logmsg(log_error,"WriteL1BtoBinaryFile: ERROR: "//&
                      "MieCorePars_ADS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    end if
    ! get position and size after writing this DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 999 ! abort writing the file

    size_of_ds = get_size_of_ds(L1B_Headers%SPH%Mie_Core_Params_DSD)
    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL1BtoBinaryFile:"//&
            " Total size of MieCorePars_ADS"//&
            " is not consistent with DSD content !!!"//&
            " actual DS size: "//trim(adjustl(actual_size_str))//&
            " ByteSize reported in DSD: "//&
            trim(L1B_Headers%SPH%Mie_Core_Params_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    !  #[ write L1B Cal_ADS

    ! get position before writing Cal ADS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 999 ! abort writing the file

    ! There will always be just 1 DSR for this DS type
    ! Todo: verify this in the DSD
    if (Num_BRC .gt. 0) then ! remind that Num_BRC might be zero !
       iBRC=1
       
       ! writing Cal_ADS, get size of one DS and check sizes
       write(str_cntr,"(i4.4)",err=997) iBRC
       call logmsg(log_info,'WriteL1BtoBinaryFile: '//&
                   'writing Cal_ADS for BRC #'//trim(str_cntr))
       
       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       call Write_L1B_Cal_ADS(L1B(iBRC)%Cal_ADS,fileunit,error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       ! verify that the DSR has the expected size
       IF (loc_size .ne. &
            get_size_of_one_dsr(L1B_Headers%SPH%Cal_DSD) ) THEN
          call logmsg(log_error,"WriteL1BtoBinaryFile: ERROR: "//&
               "Cal_ADS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    end if

    ! get position and size after writing this DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 999 ! abort writing the file

    size_of_ds = get_size_of_ds(L1B_Headers%SPH%Cal_DSD)
    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL1BtoBinaryFile:"//&
            " Total size of Cal_ADS"//&
            " is not consistent with DSD content !!!"//&
            " actual DS size: "//trim(adjustl(actual_size_str))//&
            " ByteSize reported in DSD: "//&
            trim(L1B_Headers%SPH%Cal_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    !  #[ write L1B US_MDS

    ! get position before writing US MDS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 999 ! abort writing the file

    ! writing US_MDS, get size of one DS and check sizes
    do iBRC=1,Num_BRC ! remind that Num_BRC might be zero !
       write(str_cntr,"(i4.4)",err=997) iBRC
       call logmsg(log_info,'WriteL1BtoBinaryFile: '//&
                   'writing US_MDS for BRC #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       call Write_L1B_US_MDS(L1B(iBRC)%US_MDS,fileunit,error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       ! verify that the DSR has the expected size
       IF (loc_size .ne. &
            get_size_of_one_dsr(L1B_Headers%SPH%Useful_Signal_DSD) ) THEN
          call logmsg(log_error,"WriteL1BtoBinaryFile: ERROR: "//&
                      "US_MDS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    enddo
    ! get position and size after writing this DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 999 ! abort writing the file

    size_of_ds = get_size_of_ds(L1B_Headers%SPH%Useful_Signal_DSD)
    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL1BtoBinaryFile:"//&
            " Total size of US_MDS"//&
            " is not consistent with DSD content !!!"//&
            " actual DS size: "//trim(adjustl(actual_size_str))//&
            " ByteSize reported in DSD: "//&
            trim(L1B_Headers%SPH%Useful_Signal_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]
    !  #[ write L1B WV_MDS

    ! get position before writing WV MDS
    !inquire(unit=fileunit,nextrec=filepos_before)
    call GetFilePointer(fileunit, filepos_before, error_flag)
    if (error_flag .ne. no_error) goto 999 ! abort writing the file

    ! writing WV_MDS, get size of one DS and check sizes
    do iBRC=1,Num_BRC ! remind that Num_BRC might be zero !
       write(str_cntr,"(i4.4)",err=997) iBRC
       call logmsg(log_info,'WriteL1BtoBinaryFile: '//&
                   'writing WV_MDS for BRC #'//trim(str_cntr))

       !inquire(unit=fileunit,nextrec=begpos)
       call GetFilePointer(fileunit, begpos, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       call Write_L1B_WV_MDS(L1B(iBRC)%WV_MDS,fileunit,error_flag)
       IF (error_flag .ne. no_error) goto 998
       !inquire(unit=fileunit,nextrec=endpos)
       call GetFilePointer(fileunit, endpos, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       endpos   = endpos-1
       loc_size = int(endpos-begpos+1)
       ! verify that the DSR has the expected size
       IF (loc_size .ne. &
            get_size_of_one_dsr(L1B_Headers%SPH%Wind_Velocity_DSD) ) THEN
          call logmsg(log_error,"WriteL1BtoBinaryFile: ERROR: "//&
                      "WV_MDS DSR has an unexpected size!")
          error_flag = error_programming
          goto 998
       ENDIF
    enddo
    ! get position and size after writing this DS
    !inquire(unit=fileunit,nextrec=filepos_after)
    call GetFilePointer(fileunit, filepos_after, error_flag)
    if (error_flag .ne. no_error) goto 999 ! abort writing the file

    size_of_ds = get_size_of_ds(L1B_Headers%SPH%Wind_Velocity_DSD)
    IF (size_of_ds .ne. (filepos_after-filepos_before)) THEN
       write(actual_size_str,*,err=995) filepos_after-filepos_before
       call logmsg(log_error,"ERROR in WriteL1BtoBinaryFile:"//&
            " Total size of WV_MDS"//&
            " is not consistent with DSD content !!!"//&
            " actual DS size: "//trim(adjustl(actual_size_str))//&
            " ByteSize reported in DSD: "//&
            trim(L1B_Headers%SPH%Wind_Velocity_DSD%DS_Size))
       error_flag = error_programming
       goto 998
    ENDIF
    !  #]

    !------------------------------
    ! close the file
    !------------------------------
    call CloseDirectBinaryFile(fileunit, error_flag)
    if (error_flag .ne. no_error) goto 999

    !------------------------------
    ! done
    !------------------------------
    return

    !  #[ exception/error handlers 
995 call logmsg(log_error,"ERROR in WriteL1BtoBinaryFile: "//&
         "could not convert integer filepos_after-filepos_before "//&
         "to a string")

    ! note that we already have an error here that should be reported!
    ! calling CloseDirectBinaryFile may actually yield no_error
    ! and thus mask the error to be reported. Therefore a different
    ! error_flag variable is used in this next call.
    call CloseDirectBinaryFile(fileunit, error_flag_close)
    error_flag = error_programming
    goto 998

997 print *,"conversion error in WriteL1BtoBinaryFile: "
    print *,"could not convert the counter iBRC = ",iBRC," to a string .."

    ! note that we already have an error here that should be reported!
    ! calling CloseDirectBinaryFile may actually yield no_error
    ! and thus mask the error to be reported. Therefore a different
    ! error_flag variable is used in this next call.
    call CloseDirectBinaryFile(fileunit, error_flag_close)
    error_flag = error_writing_file
    return

    ! jump point in case the file was open
998 call CloseDirectBinaryFile(fileunit, error_flag_close)
    ! no return here, since we use the ABORT print below

    ! jump point in case the file was not yet open
999 call logmsg(log_error,"ABORTING subroutine WriteL1BtoBinaryFile")
    return
    !  #]

  end subroutine WriteL1BtoBinaryFile
    !  #]  
  !---------------------------------
  subroutine WriteProductListL1B(L1B_Headers,path_and_filename_JobOrder,&
                                 error_flag)
    !  #[

    ! create the little Product List file, required by the 
    ! Thin Layer system:
    type(L1B_HDR_DataType), intent(in)  :: L1B_Headers
    character(len=256),     intent(in)  :: path_and_filename_JobOrder
    integer,                intent(out) :: error_flag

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
            "filename_JobOrder in subroutine WriteProductListL1B; reason: "//&
            "length filename_JobOrder is smaller than the expected minimum "//&
            "of 13 characters")
       error_flag = error_writing_file
       return
    end if
    if (filename_JobOrder(1:9) .ne. "JobOrder.") then
       call logmsg(log_error,"could not extract <order_id> from "//&
            "filename_JobOrder in subroutine WriteProductListL1B; reason: "//&
            "filename_JobOrder does not start with string 'JobOrder'")
       error_flag = error_writing_file
       return
    end if
    if (filename_JobOrder(l-3:l) .ne. ".xml") then 
       call logmsg(log_error,"could not extract <order_id> from "//&
            "filename_JobOrder in subroutine WriteProductListL1B; reason: "//&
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
    write(fileunit,"(a)",err=998) trim(L1B_Headers%FH%File_Name)//".HDR"
    write(fileunit,"(a)",err=998) trim(L1B_Headers%FH%File_Name)//".DBL"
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

     end subroutine WriteProductListL1B
    !  #]
  !---------------------------------
end module WriteL1Bdata
