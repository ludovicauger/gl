module WriteAuxCaldata
  !  #[ Description:
  !
  !     a module to write the 2 files describing the AuxCal look-up table
  !     of the Aeolus instrument
  !
  ! created:     07-Jul-2011 by J. de Kloe
  !
  ! History:
  !   07-Jul-2011 J. de Kloe  Initial version
  !   01-Mar-2012 J. de Kloe  adapt to changed GetByteSize* interface
  !   27-Nov-2012 J. de Kloe  remove no longer needed init_KVT_module routine
  !   27-Feb-2014 J. de Kloe  adapt to changes in DirectBinary module
  !   04-Mar-2014 J. de Kloe  move to buffering file IO for binary files
  !
  !  #]
  !  #[ Modules used:

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE AuxCal_DataStructure, only: AuxCal_DataType, &
       GetByteSize_AuxCal_DataStr_KVT, GetByteSize_CAL_DS, Write_CAL_DS
  USE FixedHeader, only: Init_FH, Copy_FH_to_xml_tree, &
                         Fill_FH_Items, file_type_AuxCal, &
                         maxlen_file_type, maxlen_file_description, &
                         maxlen_notes, maxlen_creator, &
                         maxlen_creator_version, maxlen_system
  USE MainProductHeader, only: Init_MPH, Copy_MPH_to_xml_tree, &
                               Write_MPH_to_KVT, Fill_MPH_items, &
                               GetByteSize_MPH_KVT, &
                               maxlen_Product, maxlen_Ref_Doc, &
                               maxlen_Software_Ver
  USE AuxCal_SPH, only: Copy_AuxCal_SPH_to_xml_tree, Write_AuxCal_SPH_to_KVT, &
                     maxlen_SPH_Descriptor, maxlen_Ref_CAL_Suite, &
                     Fill_AuxCal_SPH_items, Init_AuxCal_SPH, &
                     GetByteSize_AuxCal_SPH_KVT,&
                     AUXCAL_DS_Name_CAL_ADS, AUXCAL_DS_Type_CAL_ADS, &
                     AUXCAL_DS_Name_CSR_ADS, AUXCAL_DS_Type_CSR_ADS, &
                     AUXCAL_DS_Name_Met_ADS, AUXCAL_DS_Type_Met_ADS, &
                     AUXCAL_DS_Name_IRC_ADS, AUXCAL_DS_Type_IRC_ADS
  USE DataSetDescriptor, only: Init_DSD, Print_DSD, DSD_type, &
       Fill_DSD_items,  maxlen_DS_Name, maxlen_DS_Type, &
       maxlen_DSD_Filename => maxlen_Filename

  USE XML_module, only: xml_node_type, &
       Init_XML, xml_tree_print, xml_tree_write, create_xml_tree, &
       xml_tree_create_header, delete_xml_tree, ee_h_name, &
       xml_tree_set_namespace, uri_ns_header

  USE KVT_module, only: max_str_len
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module , &
                            OpenDirectBinaryFile, CloseDirectBinaryFile, &
                            BigEndian, DirectBinaryIO_fileunit_type, &
                            GetFilePointer
                            ! , write_zero_bytes_to_bin_file

  USE Numerics, only: r8_, i8_
  USE ErrorHandler, only: no_error, error_xml, error_programming, &
                          error_opening_file, & ! error_reading_file,&
                          error_writing_file, error_allocate
  USE LunManager, only: get_lun, free_lun
  USE Compiler_Features, only: newline
  USE EE_CFI_Datatypes, only: IntAd, IntAul, IntAl, IntAs, IntAus, FAdoxy, &
                              FAdoxy_to_IntAul, FAdoxy_to_IntAus

  USE EE_CFI_Datatypes, only: DateTimeType,Construct_KVT_DateTime, &
                              SetDateTime, PrintDateTime
!                              InitDateTime, IncrementDateTime, &
!                              TestDateTime, &
!                              DateTime2String, GetCurrentDateTime
  USE AeolusConstants, only: software_version_L2BP => software_version, &
                             iodd_version_AuxCal, Ref_Doc_AuxCal
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error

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
  subroutine InitWriteAuxCalfileModule(error_flag)
    !  #[
    integer,           intent(out) :: error_flag

    error_flag = no_error

    call Init_DirectBinaryIO_module(FileByteOrder=BigEndian,&
                                    error_flag=error_flag)
    if (error_flag .ne. no_error) return

    call Init_XML(error_flag)
    if (error_flag .ne. no_error) return

    module_is_initialised = .true.

  end subroutine InitWriteAuxCalfileModule
    !  #]
  subroutine WriteAuxCalfile(AuxCal, error_flag)
    !  #[
    type(AuxCal_DataType), intent(inout) :: AuxCal
    integer,               intent(out)   :: error_flag

    ! local variables
    character(len=256) :: filename_hdr
    character(len=256) :: filename_dbl
    character(len=256) :: path
    character(len=256) :: xml_namespace_AuxCal

    ! general xml items
    TYPE(xml_node_type), pointer :: xml_tree

    ! init
    error_flag = no_error

    ! check if we have a FH
    IF (.not. associated(AuxCal%FH)) THEN
       print *,"ERROR in   WriteAuxCalfile():"
       print *,"the AuxCal%FH pointer seems not associated !!!!"
       print *,"Unable to figure out what file to read from ...."
       error_flag = error_programming
       return
    END IF

    ! check if we have a MPH
    IF (.not. associated(AuxCal%MPH)) THEN
       print *,"ERROR in   WriteAuxCalfile():"
       print *,"the AuxCal%MPH pointer seems not associated !!!!"
       error_flag = error_programming
       return
    END IF

    ! check if we have a SPH
    IF (.not. associated(AuxCal%SPH)) THEN
       print *,"ERROR in   WriteAuxCalfile():"
       print *,"the AuxCal%SPH pointer seems not associated !!!!"
       error_flag = error_programming
       return
    END IF

    ! construct the filenames to be used by adding the extensions
    filename_hdr = trim(AuxCal%FH%File_Name)//".HDR"
    filename_dbl = trim(AuxCal%FH%File_Name)//".DBL"

    IF (.not. module_is_initialised) THEN
       print *,"ERROR in WriteAuxCalfile:"
       print *,"the WriteAuxCalfile module should be initialised before use !"
       error_flag = error_programming
       return
    END IF

    call logmsg(log_info,"WriteAuxCalfile: Writing AuxCal output file...")

    ! allocate a datastructure to hold the xml data
    ! get a pointer to it, and fill it with the xml root tag pair:
    ! <Earth_Explorer_File><\Earth_Explorer_File>

    ! allocate and init the datastructure
    nullify(xml_tree)
    call create_xml_tree(xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    ! create a blank header (fixed+variable) and define the root
    call xml_tree_create_header(xml_tree, ee_h_name, error_flag)
    IF (error_flag .ne. no_error) return

    !example: xmlns="http://www.esa.int/schemas/ae/AUX_CAL_L2_02.05"
    !uri_ns_header       ! defined in xml_module
    !file_type_AuxCal    ! defined in FixedHeader
    !iodd_version_AuxCal ! defined in AeolusConstants
    xml_namespace_AuxCal = trim(uri_ns_header)//trim(file_type_AuxCal)//&
                           "_"//trim(iodd_version_AuxCal)

    ! define which xml namespace should be used
    call xml_tree_set_namespace(xml_tree,xml_namespace_AuxCal,error_flag)
    IF (error_flag .ne. no_error) return

    ! fill all FH items in the xml tree
    path = "/"//ee_h_name
    call Copy_FH_to_xml_tree(AuxCal%FH, path, xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    ! => write the MPH
    call Copy_MPH_to_xml_tree(AuxCal%MPH, path, xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    ! => write the SPH
    call Copy_AuxCal_SPH_to_xml_tree(AuxCal%SPH, path, xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    call logmsg(log_debug,"WriteAuxCalfile: Writing XML header file: "//&
                trim(filename_hdr))

    ! Write the HDR file including FH, MPH, and SPH (with DSD)
    call xml_tree_write(xml_tree, filename_hdr, error_flag)
    IF (error_flag .ne. no_error) return

    !IF (debug) THEN
       !print *,"==================="
       !print *,"the generated xml tree was successfully written to file"
       !print *,"==================="
       !call xml_tree_print(xml_tree, error_flag)
       !IF (error_flag .ne. no_error) return
       !print *,"==================="
    !END IF

    call delete_xml_tree(xml_tree,error_flag)
    IF (error_flag .ne. no_error) return

    ! Write the DBL file including MPH, SPH, and data and figure out size
    call WriteAuxCaltoBinaryFile(AuxCal,filename_dbl,error_flag)

    call logmsg(log_info,"WriteAuxCalfile: done writing AuxCal output file")

  end subroutine WriteAuxCalfile
    !  #]
  !---------------------------------
  subroutine WriteAuxCaltoBinaryFile(AuxCal,filename_dbl,error_flag)
    !  #[
    type(AuxCal_DataType), intent(inout) :: AuxCal
    integer,            intent(out)   :: error_flag
    character(len=256), intent(in)    :: filename_dbl

    ! local variables
    !integer           :: AllocStatus
    !integer           :: fileunit
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit
    !integer           :: nr_of_zero_bytes
    integer(i8_)      :: pos_start, pos_end
    integer           :: nbytes_written, nbytes_expected
    
    error_flag = no_error

    call logmsg(log_debug,"WriteAuxCaltoBinaryFile: writing AuxCal data to "//&
                "binary file: "//trim(filename_dbl))

    call OpenDirectBinaryFile(filename_dbl,"write",fileunit,error_flag)
    IF (error_flag .ne. no_error) return

    ! 2. write AuxCal MPH
    call logmsg(log_debug,'WriteAuxCaltoBinaryFile: writing MPH')
    call Write_MPH_to_KVT(AuxCal%MPH,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 999 ! abort writing the file

    ! 3. write AuxCal SPH
    call logmsg(log_debug,'WriteAuxCaltoBinaryFile: writing SPH')
    call Write_AuxCal_SPH_to_KVT(AuxCal%SPH,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 999 ! abort writing the file

    ! 4. write AuxCal DS
    IF (associated(AuxCal%Cal_DS)) THEN
       !inquire(unit=fileunit,nextrec=pos_start)
       call GetFilePointer(fileunit, pos_start, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file
       
       print *,'WriteAuxCaltoBinaryFile: writing CAL_DS'

       !nr_of_zero_bytes = 100 ! GetByteSize_CAL_DS(AuxCal%CAL_DS)
       !call write_zero_bytes_to_bin_file(fileunit,nr_of_zero_bytes,error_flag)

       call Write_CAL_DS(fileunit,AuxCal%CAL_DS,error_flag)
       IF (error_flag .ne. no_error) goto 999

       !inquire(unit=fileunit,nextrec=pos_end)
       call GetFilePointer(fileunit, pos_end, error_flag)
       if (error_flag .ne. no_error) goto 999 ! abort writing the file

       nbytes_written  = int(pos_end-pos_start)
       nbytes_expected = GetByteSize_CAL_DS(AuxCal%CAL_DS)

       IF (nbytes_written .ne. nbytes_expected) THEN
          print *,"ERROR in WriteAuxCaltoBinaryFile: writing CAL_DS"
          print *,"pos_start       = ",pos_start
          print *,"pos_end         = ",pos_end
          print *,"nbytes_written  = ",nbytes_written
          print *,"nbytes_expected = ",nbytes_expected
          print *,"something went wrong when writing the CAL_DS to the"
          print *,"binary file, probably a programming error ..."
          error_flag = error_programming
          goto 999
       END IF

    ELSE
       print *,"ERROR in WriteAuxCaltoBinaryFile:"
       print *,"AuxCal%CAL_DS: [seems not associated]"
       error_flag = error_writing_file
       goto 999
    END IF

    !------------------------------
    ! done
    !------------------------------
    call CloseDirectBinaryFile(fileunit, error_flag)
    return

999 call logmsg(log_error,"ABORTING subroutine WriteAuxCaltoBinaryFile")
    call CloseDirectBinaryFile(fileunit, error_flag)
    return

  end subroutine WriteAuxCaltoBinaryFile
    !  #]  
  !---------------------------------
  subroutine Fill_AuxCal_Headers(AuxCal, & ! the data struct to be filled
       file_class, &                                      ! FH inputs
       validity_start_datetime, validity_stop_datetime, & ! FH inputs
       file_version, system, &                            ! FH inputs
       proc_stage, proc_center, product_err, &            ! MPH inputs
       Num_P, Num_T, Num_fd, Num_FP, &                    ! SPH inputs
       P_min, P_max, T_min, T_max, fd_min, fd_max, &      ! SPH inputs
       error_flag) ! result
    !  #[

    ! the datastructure to be filled
    type(AuxCal_DataType), intent(inout):: AuxCal
    ! inputs needed to fill the FH
    character(len=*),   intent(in)   :: file_class
    TYPE(DateTimeType), intent(in)   :: validity_start_datetime
    TYPE(DateTimeType), intent(in)   :: validity_stop_datetime
    integer,            intent(in)   :: file_version
    character(len=*),   intent(in)   :: system
    ! inputs needed to fill the MPH
    character(len=1),   intent(in)   :: proc_stage
    character(len=*),   intent(in)   :: proc_center    
    logical,            intent(in)   :: product_err
    ! inputs needed to fill the SPH
    integer(IntAus),    intent(in)   :: Num_P
    integer(IntAus),    intent(in)   :: Num_T
    integer(IntAus),    intent(in)   :: Num_fd
    integer(IntAus),    intent(in)   :: Num_FP
    real(r8_),          intent(in)   :: P_min  ! in [Pa]
    real(r8_),          intent(in)   :: P_max  ! in [Pa]
    real(r8_),          intent(in)   :: T_min  ! in [10-2K]
    real(r8_),          intent(in)   :: T_max  ! in [10-2K]
    real(FAdoxy),       intent(in)   :: fd_min ! in [MHz]
    real(FAdoxy),       intent(in)   :: fd_max ! in [MHz]

    ! success or fail ?
    integer,            intent(out)  :: error_flag
    
    ! local variables
    integer                                :: AllocStatus
    
    ! used to fill the FH (filled with constants below)
    character(len=maxlen_file_type)        :: file_type
    character(len=maxlen_file_description) :: file_description
    character(len=maxlen_notes)            :: notes
    character(len=maxlen_creator)          :: creator
    character(len=maxlen_creator_version)  :: creator_version
    
    ! used to fill the MPH
    character(len=maxlen_Product)      :: product
    character(len=maxlen_Ref_Doc)      :: ref_doc
    character(len=maxlen_Software_Ver) :: software_version
    integer(IntAd) :: tot_size
    integer(IntAl) :: sph_size, num_DSD, num_data_sets
    
    ! used to fill the SPH
    character(len=maxlen_SPH_Descriptor) :: SPH_Descriptor
    character(len=maxlen_Ref_CAL_Suite)  :: Ref_CAL_Suite
    integer(IntAul) :: iP_min ! in [Pa]
    integer(IntAul) :: iP_max ! in [Pa]
    integer(IntAus) :: iT_min ! in [10^-2 K]
    integer(IntAus) :: iT_max ! in [10^-2 K]
    
    ! used to fill the DSD
    character(len=maxlen_DS_Name)       :: DS_Name
    character(len=maxlen_DS_Type)       :: DS_Type
    character(len=maxlen_DSD_Filename)  :: Filename
    integer(IntAd)                      :: Ds_Offset
    integer(IntAl)                      :: Num_Dsr
    integer(IntAl)                      :: Dsr_Size
    
    error_flag = no_error
    
    !*** set the Fixed Header ***
    allocate(AuxCal%FH,STAT=AllocStatus)
    IF (AllocStatus.ne. 0) THEN
       print *,"Allocation problem in Fill_AuxCal_Headers"
       error_flag = error_allocate
       return
    END IF
    
    call Init_FH(AuxCal%FH, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! these settings are constant, independent of the location
    ! where the code is executed, to full them here
    file_description = "AuxCal look-up table file"
    notes            = "Room for some"//newline//"additional remarks"
    file_type        = file_type_AuxCal
    creator          = "L2BP"
    creator_version  = software_version_L2BP

    call Fill_FH_items(AuxCal%FH, &
         file_description, notes, file_class, file_type, &
         validity_start_datetime, validity_stop_datetime, &
         file_version, system, creator, creator_version, &
         StartStopConvention=.true.,&
         error_flag=error_flag)
    IF (error_flag .ne. no_error) return
    
    print *,'Handle_AuxCal_Headers: Filled FH'
    
    !*** set the Main Product Header ***
    allocate(AuxCal%MPH,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       print *,"Allocation problem in Fill_AuxCal_Headers"
       error_flag = error_allocate
       return
    END IF
    
    call Init_MPH(AuxCal%MPH, error_flag)
    IF (error_flag .ne. no_error) return
    
    product          = AuxCal%FH%File_Name
    !proc_stage       = defined in the calling program
    ref_doc          = Ref_Doc_AuxCal
    !proc_center      = defined in the calling program
    software_version = software_version_L2BP
    !product_err      = defined in the calling program

    ! these are constants for the AuxCal filetype
    tot_size      = GetByteSize_AuxCal_DataStr_KVT(AuxCal)
    sph_size      = GetByteSize_AuxCal_SPH_KVT()
    num_DSD       = 4_IntAl
    num_data_sets = 1_IntAl
    
    call Fill_MPH_items(AuxCal%MPH, product, proc_stage, ref_doc, proc_center, &
                        software_version, product_err, tot_size, &
                        sph_size, num_dsd, num_data_sets, &
                        validity_start_datetime, validity_stop_datetime, &
                        error_flag)
    IF (error_flag .ne. no_error) return
    
    print *,'Handle_AuxCal_Headers: Filled MPH'
    
    !*** set the Specific Product Header ***
    allocate(AuxCal%SPH,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       print *,"Allocation problem in Fill_AuxCal_Headers"
       error_flag = error_allocate
       return
    END IF
    
    call Init_AuxCal_SPH(AuxCal%SPH, error_flag)
    IF (error_flag .ne. no_error) return
    
    SPH_Descriptor = "AuxCal look-up table file"
    Ref_CAL_Suite  = "Test AuxCal suite"
    iP_min         = FAdoxy_to_IntAul(P_min) ! in [Pa]
    iP_max         = FAdoxy_to_IntAul(P_max) ! in [Pa]
    iT_min         = FAdoxy_to_IntAus(T_min,scale=100._r8_) ! in [10^-2 K]
    iT_max         = FAdoxy_to_IntAus(T_max,scale=100._r8_) ! in [10^-2 K]
    
    call Fill_AuxCal_SPH_items(AuxCal%SPH, error_flag, &
         SPH_Descriptor, Ref_CAL_Suite, Num_P, Num_T, Num_fd, Num_FP, &
         iP_min, iP_max, iT_min, iT_max, fd_min, fd_max)
    IF (error_flag .ne. no_error) return
    
    print *,'Handle_AuxCal_Headers: Filled SPH'
    
    !*** set the CAL Data Set Descriptor ***
    allocate(AuxCal%SPH%CAL_ADS_DSD,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       print *,"Allocation problem in Fill_AuxCal_Headers"
       error_flag = error_allocate
       return
    END IF
    
    call Init_DSD(AuxCal%SPH%CAL_ADS_DSD, error_flag)
    IF (error_flag .ne. no_error) return
    
    DS_Name    = AUXCAL_DS_Name_CAL_ADS ! = "Rayleigh_Brillouin_ADS      "
    ! WARNING: in the L2B datafile it is "R" but here it is "A" !
    DS_Type    = AUXCAL_DS_Type_CAL_ADS ! "A" 
    Ds_Offset  = GetByteSize_MPH_KVT() + &
                 GetByteSize_AuxCal_SPH_KVT()
    Num_Dsr    = 1_IntAl
    Dsr_Size   = int(GetByteSize_CAL_DS(AuxCal%CAL_DS), IntAl)
    
    call Fill_DSD_items(AuxCal%SPH%CAL_ADS_DSD, &
         DS_Name, DS_Type, DS_Offset, Num_Dsr, Dsr_Size, error_flag)
    
    !*** set the CSR Data Set Descriptor ***
    allocate(AuxCal%SPH%CSR_ADS_DSD,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       print *,"Allocation problem in Fill_AuxCal_Headers"
       error_flag = error_allocate
       return
    END IF
    
    call Init_DSD(AuxCal%SPH%CSR_ADS_DSD, error_flag)
    IF (error_flag .ne. no_error) return
    
    DS_Name    = AUXCAL_DS_Name_CSR_ADS
    DS_Type    = AUXCAL_DS_Type_CSR_ADS
    Filename(:) = 'CSR_file'
    Ds_Offset  = Ds_Offset + Dsr_Size
    Num_Dsr    = 1_IntAl
    Dsr_Size   = 0
    
    call Fill_DSD_items(AuxCal%SPH%CSR_ADS_DSD, &
         DS_Name, DS_Type, DS_Offset, Num_Dsr, Dsr_Size, error_flag, Filename)
    
    !*** set the Met Data Set Descriptor ***
    allocate(AuxCal%SPH%Met_ADS_DSD,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       print *,"Allocation problem in Fill_AuxCal_Headers"
       error_flag = error_allocate
       return
    END IF
    
    call Init_DSD(AuxCal%SPH%Met_ADS_DSD, error_flag)
    IF (error_flag .ne. no_error) return
    
    DS_Name    = AUXCAL_DS_Name_MET_ADS
    DS_Type    = AUXCAL_DS_Type_MET_ADS
    Filename(:) = 'Met_file'
    Ds_Offset  = Ds_Offset + Dsr_Size
    Num_Dsr    = 1_IntAl
    Dsr_Size   = 0
    
    call Fill_DSD_items(AuxCal%SPH%Met_ADS_DSD, &
         DS_Name, DS_Type, DS_Offset, Num_Dsr, Dsr_Size, error_flag, Filename)
    
    !*** set the IRC Data Set Descriptor ***
    allocate(AuxCal%SPH%IRC_ADS_DSD,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       print *,"Allocation problem in Fill_AuxCal_Headers"
       error_flag = error_allocate
       return
    END IF
    
    call Init_DSD(AuxCal%SPH%IRC_ADS_DSD, error_flag)
    IF (error_flag .ne. no_error) return
    
    DS_Name    = AUXCAL_DS_Name_IRC_ADS
    DS_Type    = AUXCAL_DS_Type_IRC_ADS
    Filename(:) = 'IRC_file'
    Ds_Offset  = Ds_Offset + Dsr_Size
    Num_Dsr    = 1_IntAl
    Dsr_Size   = 0
    
    call Fill_DSD_items(AuxCal%SPH%IRC_ADS_DSD, &
         DS_Name, DS_Type, DS_Offset, Num_Dsr, Dsr_Size, error_flag, Filename)
    
    print *,'Handle_AuxCal_Headers: Filled DSD'
    
  end subroutine Fill_AuxCal_Headers

  !  #]
  !---------------------------------
end module WriteAuxCaldata
