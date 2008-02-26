module ReadAMDdata
  !  #[ Description:
  !
  !     a module to read the 2 files describing the auxiliary meteorological
  !     data product for use with Aeolus Level-2 processing (L2B and L2A)
  !
  !     created:     07-Mar-2006 by D. Tan, ECMWF
  !     based on:    ReadL2Bdata  by J. de Kloe, KNMI
  !
  !     Modifications:
  !     07-Mar-2006  D. Tan       Original version (incomplete)
  !     09-Mar-2006  D. Tan       Adapt to changes in the XML_module
  !     14-Mar-2006  D. Tan       Read KVT DSDs and requested Geoloc/Met DSR
  !     29-Mar-2006  D. Tan       Restore Compare in Read_MPH_from_KVT call.
  !     30-Mar-2006  D. Tan       Correct use of MDS2_DSD for nadir.
  !     07-Apr-2006  D. Tan       Remove debug prints
  !     21-Apr-2006  D. Tan       Explicit workaround=.false.
  !     25-Apr-2006  D. Tan       Upgrade for IODD V1.0 (Apr 2006)
  !     12-May-2006  D. Tan       Null use of ParKind1 module
  !     24-Jul-2006  D. Tan       Fill AMD%SPH from xml-tree
  !     17-Aug-2006  P. Poli      Fixed memory leak with AMD%SPH in reading,
  !                               removed obsolete variables
  !     10-Nov-2006  J. de Kloe   moved Load_All_AMD_Profiles from l2bp_module
  !                               to this module and moved Read_AMD_SPH_KVT 
  !                               routine to l2b_amd_sph.F90
  !     17-Apr-2007  D. Tan       Remove use_ECF switches.
  !     07-Jun-2007  J. de Kloe   adapted to changed xml interface
  !
  !  #]
  !  #[ Modules used:

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE FixedHeader, only: FH_type, Init_FH, Print_FH, get_fh_from_xml_tree
  USE MainProductHeader, only: MPH_type, Init_MPH, Print_MPH, &
                               Get_MPH_from_xml_tree, &
                               Read_MPH_from_KVT
  USE AMD_DataStructure, only: AMD_DataType, Init_AMD_DataStructure, &
                               Delete_AMD_DataStructure
  USE AMD_Geoloc_ADS,    only: Init_AMD_Geoloc_ADS, Read_AMD_Geoloc_ADS, &
                               Print_AMD_Geoloc_ADS
  USE AMD_Met_MDS,       only: Init_AMD_Met_MDS, Read_AMD_Met_MDS, &
                               Print_AMD_Met_MDS
  USE L2B_AMD_SPH, only:       Init_L2B_AMD_SPH, Print_L2B_AMD_SPH, &
                               Read_AMD_SPH_KVT, &
                               L2B_AMD_SPH_type, &
                               Get_L2B_AMD_SPH_from_xml_tree, &
                               AMD_DS_Name_GeoADS1, AMD_DS_Type_GeoADS1, &
                               AMD_DS_Name_GeoADS2, AMD_DS_Type_GeoADS2, &
                               AMD_DS_Name_MDS1,    AMD_DS_Type_MDS1, &
                               AMD_DS_Name_MDS2,    AMD_DS_Type_MDS2
  USE DataSetDescriptor, only: Init_DSD, Print_DSD, DSD_type, &
                               Read_DSD_from_KVT
  USE KVT_module, only: Init_KVT_module
  USE XML_module, only: xml_node_type, Init_XML, xml_load_file, &
                        xml_tree_print, delete_xml_tree, ee_h_name
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module, &
                            BigEndian
  USE EE_CFI_Datatypes, only: IntAus, GetIntAus, IntAl, GetIntAl

  USE Numerics, only: i_, i8_, i4_
  USE ErrorHandler, only: no_error, error_programming, &
                          error_opening_file, error_reading_file,&
                          error_writing_file, error_allocate
  USE VerbosityControl, only: VerbosityError, VerbosityWarn, &
                              VerbosityReport, print_verbosity_setting
  USE LunManager, only: get_lun, free_lun

  !  #]  
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! make all module contents private, unless explicitely stated otherwise
  private

  integer(i_), parameter :: max_str_len = 512

  ! the default verbosity setting is Error (as silent as possible)
  integer, save :: LocalVerbosity = VerbosityError

  ! remember the initialisation state of the module
  logical, save :: module_is_initialised = .false.

  !  #]
  !  #[ Module interface
  public :: ReadAMDfile, InitReadAMDfileModule, Load_All_AMD_Profiles
  !  #]
contains
  !---------------------------------
  subroutine InitReadAMDfileModule(error_flag, ChoosenVerbosity)
    !  #[

    integer,           intent(out) :: error_flag
    integer, optional, intent(in)  :: ChoosenVerbosity

    error_flag = no_error

    IF (present(ChoosenVerbosity)) LocalVerbosity = ChoosenVerbosity

    IF (LocalVerbosity .ge. VerbosityReport) &
         call print_verbosity_setting(LocalVerbosity,ModuleName="ReadAMDdata")

    call Init_KVT_module()

    call Init_DirectBinaryIO_module(error_flag,FileByteOrder=BigEndian)
    if (error_flag .ne. no_error) return

    call Init_XML(error_flag) !(ChoosenVerbosity=VerbosityReport)
    if (error_flag .ne. no_error) return

    module_is_initialised = .true.

  end subroutine InitReadAMDfileModule
    !  #]
  subroutine ReadAMDfile(AMD, filename, error_flag, Which_DSR, &
       ReadAll            , ReadHeaders,      &
       ReadGeoloc_offnadir, ReadGeoloc_nadir, &
       ReadMet_offnadir   , ReadMet_nadir )
    !  #[
    type(AMD_DataType),    intent(inout) :: AMD
    character(len=*),      intent(in)    :: filename ! without extension
    integer,               intent(out)   :: error_flag
    integer(i_), optional, intent(in)    :: Which_DSR
    logical,     optional, intent(in)    :: ReadAll ! headers and datasets
    logical,     optional, intent(in)    :: ReadHeaders
    logical,     optional, intent(in)    :: ReadGeoloc_offnadir
    logical,     optional, intent(in)    :: ReadGeoloc_nadir
    logical,     optional, intent(in)    :: ReadMet_offnadir
    logical,     optional, intent(in)    :: ReadMet_nadir

    ! local variables
    character(len=max_str_len) :: filename_hdr
    character(len=max_str_len) :: filename_dbl
    logical                    :: do_ReadHeaders

    ! init
    error_flag = no_error

    IF (.not. module_is_initialised) THEN
       print *,"Error in ReadAMDfile():"
       print *,"the ReadAMDdata module must be initialised before use ..."
       error_flag = error_programming
       return
    END IF

    filename_hdr = trim(filename)//".HDR"
    filename_dbl = trim(filename)//".DBL"

    do_ReadHeaders = .false.
    IF (present(ReadHeaders)) do_ReadHeaders = ReadHeaders
    IF (present(ReadAll)) THEN
       IF (ReadAll) do_ReadHeaders = .true.
    END IF

    IF (do_ReadHeaders) THEN
       ! needs to be called just once per set of HDR/DBL files
       call ReadAMDfile_HDR(AMD, filename_hdr, error_flag)
       IF (error_flag .ne. no_error) return
! to add: check if the filename is consistent with the file contents
    END IF

    ! needs to be called for every BRC present in a set of HDR/DBL files
    call ReadAMDfile_DBL(AMD, filename_dbl, error_flag, Which_DSR, &
         ReadAll, ReadHeaders, &
         ReadGeoloc_offnadir, ReadGeoloc_nadir, &
         ReadMet_offnadir   , ReadMet_nadir )
    IF (error_flag .ne. no_error) return

    return

  end subroutine ReadAMDfile
    !  #]
  !---------------------------------
  ! private routines
  subroutine ReadAMDfile_HDR(AMD, filename_hdr, error_flag)
    !  #[

    type(AMD_DataType), intent(inout)  :: AMD
    character(len=*),   intent(in)     :: filename_hdr
    integer,            intent(out)    :: error_flag

    ! local variables
    integer(i_) :: AllocStatus
    TYPE(xml_node_type), pointer :: xml_tree
    character(len=256) :: path

    ! init
    error_flag = no_error

! to check later if: AMD%FH%File_Name .eq. filename

    IF (.not. module_is_initialised) THEN
       print *,"ERROR in ReadAMDfile:"
       print *,"the ReadAMDdata module should be initialised before use !"
       error_flag = error_programming
       return
    END IF

    IF (LocalVerbosity .ge. VerbosityReport) &
         print *,"reading data from AMD header file: ",trim(filename_hdr)

    call xml_load_file(filename_hdr, xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    IF (LocalVerbosity .ge. VerbosityReport) &
         print *,"the xml file was successfully read"

    IF (LocalVerbosity .ge. VerbosityReport) THEN
       print *,"==================="
       call xml_tree_print(xml_tree, error_flag)
       IF (error_flag .ne. no_error) return
       print *,"==================="
    END IF
 
    !------------------------------
    ! allocate memory to hold the FH, MPH and SPH elements
    !------------------------------
    allocate(AMD%FH,AMD%MPH,AMD%SPH,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       print *,"Allocation failure in subroutine ReadAMDfile_HDR"
       error_flag = error_allocate
       return
    END IF
    call Init_FH(AMD%FH,error_flag)
    IF (error_flag .ne. no_error) return
    call Init_MPH(AMD%MPH,error_flag)
    IF (error_flag .ne. no_error) return
    call Init_L2B_AMD_SPH(AMD%SPH,error_flag)
    IF (error_flag .ne. no_error) return

    !------------------------------
    ! copying the FH XML elements
    !------------------------------
    print *,"copying items to the FH datastructure"
    path = "/"//ee_h_name
    call Get_FH_from_xml_tree(xml_tree, path, AMD%FH, error_flag)
    IF (error_flag .ne. no_error) return
    AMD%FH_is_available = .true.

    !------------------------------
    ! copying the MPH XML elements
    !------------------------------
    print *,"copying items to the MPH datastructure"
    call Get_MPH_from_xml_tree(xml_tree, path, AMD%MPH, error_flag)
    IF (error_flag .ne. no_error) return
    AMD%MPH_is_available = .true.

    !------------------------------
    ! copying the SPH XML elements (with DSD's)
    !------------------------------
    print *,"copying items to the AMD%SPH datastructure"
    call Get_L2B_AMD_SPH_from_xml_tree(xml_tree, path, AMD%SPH, error_flag)
    IF (error_flag .ne. no_error) return
    AMD%SPH_is_available = .true.

    !------------------------------
    ! done                         
    !------------------------------

    IF (LocalVerbosity .ge. VerbosityReport) THEN
       print *,"AMD%FH%..."
       call Print_FH(AMD%FH)
       print *,"AMD%MPH%..."
       call Print_MPH(AMD%MPH)
    END IF

    IF (LocalVerbosity .ge. VerbosityReport) &
         print *,"deallocating xml items"
    call delete_xml_tree(xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    IF (LocalVerbosity .ge. VerbosityReport) &
         print *,"done with reading AMD header file"

    return

  end subroutine ReadAMDfile_HDR

    !  #]
  subroutine ReadAMDfile_DBL(AMD, filename_dbl, error_flag, Which_DSR, &
       ReadAll, ReadHeaders, ReadGeoloc_offnadir, ReadGeoloc_nadir, &
         ReadMet_offnadir   , ReadMet_nadir )
    !  #[ read all KVT and binary values for one BRC

    TYPE(AMD_DataType),    intent(inout) :: AMD
    character(len=*),      intent(in)    :: filename_dbl
    integer,               intent(out)   :: error_flag
    integer(i_), optional, intent(in)    :: Which_DSR
    logical,     optional, intent(in)    :: ReadAll ! headers and datasets
    logical,     optional, intent(in)    :: ReadHeaders
    logical,     optional, intent(in)    :: ReadGeoloc_offnadir
    logical,     optional, intent(in)    :: ReadGeoloc_nadir
    logical,     optional, intent(in)    :: ReadMet_offnadir
    logical,     optional, intent(in)    :: ReadMet_nadir

    ! local variables
!    character(len=256) :: exp_ds_name ! never used
!    character(len=256) :: exp_ds_type ! never used
    integer(i_)        :: fileunit, AllocStatus !, N_Meas_Max, N_range_gates
    integer(i_)        :: DataSetRecord_to_read
    ! the g95 has a bug if this is not a 4 byte integer
    ! so force it for now to be 4byte
!    integer(i4_)       :: filepos ! never used
!    integer(i8_)       :: DS_distance ! never used
!    logical            :: order_as_expected ! never used
!    logical            :: distance_check_ok ! never used
!    logical            :: size_check_ok ! never used

    ! switches to copy the optional input switches to
    logical            :: do_ReadHeaders
    logical            :: do_ReadGeoloc_offnadir
    logical            :: do_ReadGeoloc_nadir
    logical            :: do_ReadMet_offnadir
    logical            :: do_ReadMet_nadir

! remark: expected_size_Geoloc_DSR_offnadir is longer than 
! 31 characters, so not allowed in standard Fortran90

!    integer(i_) :: exp_size_Geoloc_DSR_offnadir   ! never used
!    integer(i_) :: expected_size_Geoloc_DSR_nadir ! never used
!    integer(i_) :: expected_size_Met_DSR_offnadir ! never used
!    integer(i_) :: expected_size_Met_DSR_nadir    ! never used

!    logical, optional, intent(in)  :: Compare
    logical :: Compare

    integer(IntAus)  :: N_Model_Layers

    ! init
    error_flag = no_error

    IF (.not. module_is_initialised) THEN
       print *,"ERROR in ReadAMDfile_DBL():"
       print *,"the ReadAMDdata module should be initialised before use !"
       error_flag = error_programming
       return
    END IF

    DataSetRecord_to_read = 1 ! by default just read the 1st dataset
    IF (present(Which_DSR)) THEN
       DataSetRecord_to_read = Which_DSR
    END IF

    do_ReadHeaders         = .false.
    do_ReadGeoloc_offnadir = .false.
    do_ReadGeoloc_nadir    = .false.
    do_ReadMet_offnadir    = .false.
    do_ReadMet_nadir       = .false.

    IF (present(ReadAll)) THEN
       do_ReadHeaders         = .true.
       do_ReadGeoloc_offnadir = .true.
       do_ReadGeoloc_nadir    = .true.
       do_ReadMet_offnadir    = .true.
       do_ReadMet_nadir       = .true.
    END IF

    IF (present(ReadHeaders         )) do_ReadHeaders          = ReadHeaders
    IF (present(ReadGeoloc_offnadir )) do_ReadGeoloc_offnadir  = ReadGeoloc_offnadir
    IF (present(ReadGeoloc_nadir    )) do_ReadGeoloc_nadir     = ReadGeoloc_nadir
    IF (present(ReadMet_offnadir    )) do_ReadMet_offnadir     = ReadMet_offnadir
    IF (present(ReadMet_nadir       )) do_ReadMet_nadir        = ReadMet_nadir

    ! if nothing was selected to be read, just read everything
    IF ( .not. do_ReadHeaders         .and. &
         .not. do_ReadGeoloc_offnadir .and. &
         .not. do_ReadGeoloc_nadir    .and. &
         .not. do_ReadMet_offnadir    .and. &
         .not. do_ReadMet_nadir       ) THEN
       do_ReadHeaders = .true.
       do_ReadGeoloc_offnadir = .true.
       do_ReadGeoloc_nadir    = .true.
       do_ReadMet_offnadir    = .true.
       do_ReadMet_nadir       = .true.
    END IF

    IF (LocalVerbosity .ge. VerbosityReport) &
         print *,"reading data from AMD datafile: ",trim(filename_dbl)

    !------------------------------
    ! open the binaryfile
    !------------------------------
    fileunit = get_lun()
    IF (fileunit .lt. 0) THEN
       error_flag = error_opening_file
       print *,"ERROR in ReadAMDfile_DBL():"
       print *,"no more free fileunits seem available ..."
       error_flag = error_reading_file
       return
    ENDIF
    
    IF (LocalVerbosity .ge. VerbosityReport) THEN
       print *,"opening file:"
       print *,trim(filename_dbl)
    END IF

    open(unit=fileunit,file=filename_dbl,status="old",&
         action="read",access="direct",recl=1,form="UNFORMATTED",ERR=999)
    
    IF (do_ReadHeaders) THEN
       !  #[

       !------------------------------
       ! allocate memory for the MPH and read it
       !------------------------------
       IF (.not. AMD%MPH_is_available) THEN

          ! the MPH is allocated and filled when reading the XML file
          ! so this part of the code is usually skipped.
          
          IF (.not. associated(AMD%MPH)) THEN
             allocate(AMD%MPH,STAT=AllocStatus)
             IF (AllocStatus .ne. 0) THEN
                print *,"Allocation failure in subroutine ReadAMDfile_DBL:"
                error_flag = error_allocate
                return
             END IF
          END IF

          call Init_MPH(AMD%MPH,error_flag)
          IF (error_flag .ne. no_error) return

          call Read_MPH_from_KVT(AMD%MPH, fileunit, error_flag)
          IF (error_flag .ne. no_error) return
       
          AMD%MPH_is_available = .true.
       ELSE
          ! Poli: modifed call. Now replace the values in memory by what is read.
          ! read the KVT values anyway, and compare them to what was
          ! read from the XML file
          call Read_MPH_from_KVT(AMD%MPH, fileunit, error_flag,&
                                  Compare=.true.)
!                                  CompareOnly=.true.)
          IF (error_flag .ne. no_error) return
       END IF

       ! an extra check
       ! this check is only possible if the FH is already loaded 
       IF (AMD%FH_is_available) THEN
          IF (associated(AMD%FH)) THEN
             IF (trim(AMD%MPH%PRODUCT) .ne. trim(AMD%FH%File_Name)) THEN
                print *,"ERROR in ReadAMDfile_DBL:"
                print *,"FH File name seems not to match with MPH productname!"
                print *,"AMD%FH%File_Name = ",trim(AMD%FH%File_Name)
                print *,"AMD%MPH%PRODUCT  = ",trim(AMD%MPH%PRODUCT)
                error_flag = error_reading_file
                return
             END IF
          END IF
       END IF

       !------------------------------
       ! allocate memory for the SPH and read it
       !------------------------------
       IF (.not. AMD%SPH_is_available) THEN

          IF (.not. associated(AMD%SPH)) THEN
             allocate(AMD%SPH,STAT=AllocStatus)
             IF (AllocStatus .ne. 0) THEN
                print *,"Allocation failure in subroutine ReadAMDfile_DBL:"
                error_flag = error_allocate
                return
             END IF

          call Init_L2B_AMD_SPH(AMD%SPH,error_flag)
          IF (error_flag .ne. no_error) return
       
          END IF
       
          call Read_AMD_SPH_KVT(AMD%SPH, fileunit, error_flag)
          IF (error_flag .ne. no_error) return
       
          AMD%SPH_is_available = .true.
       else
          ! reread the KVT items and compare then
          ! (not yet implemented, TODO: ) with the values read from xml
          ! this MUST be done here, otherwise the filepointer in the binary
          ! file stays at the start of the SPH block and the reading of 
          ! the DSD's below will fail...
          call Read_AMD_SPH_KVT(AMD%SPH, fileunit, error_flag)
          IF (error_flag .ne. no_error) return
       END IF

       !------------------------------
       ! read and check the 4 DSD's 
       !------------------------------
       
       !  #[

       !------------------------------
       ! allocate memory for the DSD1 and read it
       !------------------------------

! Adapt the RBC_SPH module
! If successful then TODO: Move to AMD_SPH module (currently L2B_AMD_SPH module)
    IF (.not. associated(AMD%SPH%GeoADS1_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(AMD%SPH%GeoADS1_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation failure in subroutine ReadAMDfile_DBL/Read_AMD_SPH_from_KVT()"
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(AMD%SPH%GeoADS1_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the AMD%GeoADS1_DSD without comparing
       call Read_DSD_from_KVT(AMD%SPH%GeoADS1_DSD,fileunit, &
                              AMD_DS_Name_GeoADS1, &
                              AMD_DS_Type_GeoADS1, error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the AMD%GeoADS1_DSD and compare if needed
       Compare = .false. ! TODO: Bring in line with RBC_SPH module
       call Read_DSD_from_KVT(AMD%SPH%GeoADS1_DSD,fileunit,&
                              AMD_DS_Name_GeoADS1, &
                              AMD_DS_Type_GeoADS1, error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF

       
       !------------------------------
       ! allocate memory for the DSD2 and read it
       !------------------------------
! Adapt the RBC_SPH module
! If successful then TODO: Move to AMD_SPH module (currently L2B_AMD_SPH module)
    IF (.not. associated(AMD%SPH%GeoADS2_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(AMD%SPH%GeoADS2_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation failure in subroutine ReadAMDfile_DBL/Read_AMD_SPH_from_KVT()"
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(AMD%SPH%GeoADS2_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the AMD%GeoADS2_DSD without comparing
       call Read_DSD_from_KVT(AMD%SPH%GeoADS2_DSD,fileunit,&
                              AMD_DS_Name_GeoADS2, &
                              AMD_DS_Type_GeoADS2, error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the AMD%GeoADS2_DSD and compare if needed
       Compare = .false. ! TODO: Bring in line with RBC_SPH module
       call Read_DSD_from_KVT(AMD%SPH%GeoADS2_DSD,fileunit,&
                              AMD_DS_Name_GeoADS2, &
                              AMD_DS_Type_GeoADS2, error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF

       
       !------------------------------
       ! allocate memory for the DSD3 and read it
       !------------------------------
! Adapt the RBC_SPH module
! If successful then TODO: Move to AMD_SPH module (currently L2B_AMD_SPH module)
    IF (.not. associated(AMD%SPH%MDS1_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(AMD%SPH%MDS1_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation failure in subroutine ReadAMDfile_DBL/Read_AMD_SPH_from_KVT()"
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(AMD%SPH%MDS1_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the AMD%MDS1_DSD without comparing
       call Read_DSD_from_KVT(AMD%SPH%MDS1_DSD,fileunit,&
                              AMD_DS_Name_MDS1,&
                              AMD_DS_Type_MDS1,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the AMD%MDS1_DSD and compare if needed
       Compare = .false. ! TODO: Bring in line with RBC_SPH module
       call Read_DSD_from_KVT(AMD%SPH%MDS1_DSD,fileunit,&
                              AMD_DS_Name_MDS1,&
                              AMD_DS_Type_MDS1,error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF

       
       !------------------------------
       ! allocate memory for the DSD4 and read it
       !------------------------------
! Adapt the RBC_SPH module
! If successful then TODO: Move to AMD_SPH module (currently L2B_AMD_SPH module)
    IF (.not. associated(AMD%SPH%MDS2_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(AMD%SPH%MDS2_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation failure in subroutine ReadAMDfile_DBL/Read_AMD_SPH_from_KVT()"
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(AMD%SPH%MDS2_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the AMD%MDS2_DSD without comparing
       call Read_DSD_from_KVT(AMD%SPH%MDS2_DSD,fileunit,&
                              AMD_DS_Name_MDS2,&
                              AMD_DS_Type_MDS2,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the AMD%MDS2_DSD and compare if needed
       Compare = .false. ! TODO: Bring in line with RBC_SPH module
       call Read_DSD_from_KVT(AMD%SPH%MDS2_DSD,fileunit,&
                              AMD_DS_Name_MDS2,&
                              AMD_DS_Type_MDS2,error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF

       !  #]

       !  #]
    END IF ! do_ReadHeaders

    !------------------------------
    ! Determine the number of model layers
    !------------------------------

    call GetIntAus(AMD%SPH%Num_of_Model_Layers, N_Model_Layers, error_flag)
    IF (error_flag .ne. no_error) return

    !------------------------------
    ! read the binary data sets 
    !------------------------------

    !print *,"test: do_ReadGeoloc_offnadir = ",do_ReadGeoloc_offnadir
    IF (do_ReadGeoloc_offnadir) THEN

       !  #[

!
! D.Tan, TODO or REMOVE: define AMD%headers_are_available
!
        print *,"Warning in ReadAMDfile_DBL(): no check on whether headers are available"
!
!       IF (.not. AMD%headers_are_available) THEN
!          print *,"ERROR in ReadAMDfile_DBL()==>Read_AMD_Geoloc_ADS_off_nadir:"
!          print *,"reading a binary dataset is only possible after reading"
!          print *,"the AMD headers, but these seem not yet available ..."
!          error_flag = error_programming
!          return
!       END IF

       IF (associated(AMD%Geoloc_ADS_off_nadir)) THEN
          ! REMARK: this structure is allocated at this point, but its sub-
          ! structures should still be nullified, and are only allocated in the
          ! init routine below. After calling Init_AMD_DataStructure this is
          ! the case, since Init_AMD_Geoloc_ADS() is called with N_Meas=0
          ! and N_range_gates=0. However, for the 2nd and next BRC's an
          ! explicit call to Empty_AMD_BinaryDatasets() is needed to
          ! restore this condition, before entering this reading code.
          !
          ! REMARK: this structure uses an extra rangegate to store the
          ! top of the upper rangebin, and the regular rangegates to store
          ! the bottom of each rangegate
          call Init_AMD_Geoloc_ADS(AMD%Geoloc_ADS_off_nadir, &
          ! N_Model_Layers, &
                                   error_flag)

          IF (error_flag .ne. no_error) return
       ELSE
          print *,"ERROR in ReadAMDfile_DBL()==>Read_AMD_Geoloc_ADS_off_nadir:"
          print *,"the AMD%Geoloc_ADS_off_nadir structure seems not allocated !!!"
          error_flag = error_programming
          return
       END IF

       IF ( (DataSetRecord_to_read .ge. 1) .and. &
            (DataSetRecord_to_read .le. &
                     AMD%SPH%GeoADS1_DSD%nr_of_dataset_records) ) THEN
          call Read_AMD_Geoloc_ADS(AMD%SPH%GeoADS1_DSD, fileunit, DataSetRecord_to_read, &
                                   AMD%Geoloc_ADS_off_nadir,error_flag)
          IF (error_flag .ne. no_error) return
       ELSE
          print *,"ERROR in ReadAMDfile_DBL()==>Read_AMD_Geoloc_ADS_off_nadir:"
          print *,"DataSetRecord_to_read = ",DataSetRecord_to_read
          print *,"This is outside the available range of datasets !!!"
          print *,"AMD%SPH%GeoADS1_DSD%nr_of_dataset_records = ",&
               AMD%SPH%GeoADS1_DSD%nr_of_dataset_records
          error_flag = error_reading_file
          return
       END IF

       print *,"done reading AMD%Geoloc_ADS_off_nadir"

       !  #]
    END IF ! do_ReadGeoloc_offnadir

    !print *,"test: do_ReadGeoloc_nadir = ",do_ReadGeoloc_nadir
    IF (do_ReadGeoloc_nadir) THEN

       !  #[

!
! D.Tan, TODO or REMOVE: define AMD%headers_are_available
!
        print *,"Warning in ReadAMDfile_DBL(): no check on whether headers are available"
!
!       IF (.not. AMD%headers_are_available) THEN
!          print *,"ERROR in ReadAMDfile_DBL()==>Read_AMD_Geoloc_ADS_nadir:"
!          print *,"reading a binary dataset is only possible after reading"
!          print *,"the AMD headers, but these seem not yet available ..."
!          error_flag = error_programming
!          return
!       END IF

       IF (associated(AMD%Geoloc_ADS_nadir)) THEN
          ! REMARK: this structure is allocated at this point, but its sub-
          ! structures should still be nullified, and are only allocated in the
          ! init routine below. After calling Init_AMD_DataStructure this is
          ! the case, since Init_AMD_Geoloc_ADS() is called with N_Meas=0
          ! and N_range_gates=0. However, for the 2nd and next BRC's an
          ! explicit call to Empty_AMD_BinaryDatasets() is needed to
          ! restore this condition, before entering this reading code.
          !
          ! REMARK: this structure uses an extra rangegate to store the
          ! top of the upper rangebin, and the regular rangegates to store
          ! the bottom of each rangegate
          call Init_AMD_Geoloc_ADS(AMD%Geoloc_ADS_nadir, &
          ! N_Model_Layers, &
                                   error_flag)

          IF (error_flag .ne. no_error) return
       ELSE
          print *,"ERROR in ReadAMDfile_DBL()==>Read_AMD_Geoloc_ADS_nadir:"
          print *,"the AMD%Geoloc_ADS_nadir structure seems not allocated !!!"
          error_flag = error_programming
          return
       END IF

       IF ( (DataSetRecord_to_read .ge. 1) .and. &
            (DataSetRecord_to_read .le. &
                     AMD%SPH%GeoADS2_DSD%nr_of_dataset_records) ) THEN
          call Read_AMD_Geoloc_ADS(AMD%SPH%GeoADS2_DSD, fileunit, DataSetRecord_to_read, &
                                   AMD%Geoloc_ADS_nadir,error_flag)
          IF (error_flag .ne. no_error) return
       ELSE
          print *,"ERROR in ReadAMDfile_DBL()==>Read_AMD_Geoloc_ADS_nadir:"
          print *,"DataSetRecord_to_read = ",DataSetRecord_to_read
          print *,"This is outside the available range of datasets !!!"
          print *,"AMD%SPH%GeoADS2_DSD%nr_of_dataset_records = ",&
               AMD%SPH%GeoADS2_DSD%nr_of_dataset_records
          error_flag = error_reading_file
          return
       END IF

       print *,"done reading AMD%Geoloc_ADS_nadir"

       !  #]
    END IF ! do_ReadGeoloc_nadir

    !print *,"test: do_ReadMet_offnadir = ",do_ReadMet_offnadir
    IF (do_ReadMet_offnadir) THEN
       
       !  #[

!
! D.Tan, TODO or REMOVE: define AMD%headers_are_available
!
        print *,"Warning in ReadAMDfile_DBL(): no check on whether headers are available"
!
!       IF (.not. AMD%headers_are_available) THEN
!          print *,"ERROR in ReadAMDfile_DBL()==>Read_AMD_Met_MDS_off_nadir:"
!          print *,"reading a binary dataset is only possible after reading"
!          print *,"the AMD headers, but these seem not yet available ..."
!          error_flag = error_programming
!          return
!       END IF

       IF (associated(AMD%Met_MDS_off_nadir)) THEN
          ! REMARK: this structure is allocated at this point, but its sub-
          ! structures should still be nullified, and are only allocated in the
          ! init routine below. After calling Init_AMD_DataStructure this is
          ! the case, since Init_AMD_Met_MDS() is called with N_Meas=0
          ! and N_range_gates=0. However, for the 2nd and next BRC's an
          ! explicit call to Empty_AMD_BinaryDatasets() is needed to
          ! restore this condition, before entering this reading code.
          !
          ! REMARK: this structure uses an extra rangegate to store the
          ! top of the upper rangebin, and the regular rangegates to store
          ! the bottom of each rangegate
          call Init_AMD_Met_MDS(AMD%Met_MDS_off_nadir, N_Model_Layers, &
                                   error_flag)

          IF (error_flag .ne. no_error) return
       ELSE
          print *,"ERROR in ReadAMDfile_DBL()==>Read_AMD_Met_MDS_off_nadir:"
          print *,"the AMD%Met_MDS_off_nadir structure seems not allocated !!!"
          error_flag = error_programming
          return
       END IF

       IF ( (DataSetRecord_to_read .ge. 1) .and. &
            (DataSetRecord_to_read .le. &
                     AMD%SPH%MDS1_DSD%nr_of_dataset_records) ) THEN
          call Read_AMD_Met_MDS(AMD%SPH%MDS1_DSD, fileunit, DataSetRecord_to_read, &
                                   AMD%Met_MDS_off_nadir,error_flag)
          IF (error_flag .ne. no_error) return
       ELSE
          print *,"ERROR in ReadAMDfile_DBL()==>Read_AMD_Met_MDS_off_nadir:"
          print *,"DataSetRecord_to_read = ",DataSetRecord_to_read
          print *,"This is outside the available range of datasets !!!"
          print *,"AMD%SPH%MDS1_DSD%nr_of_dataset_records = ",&
               AMD%SPH%MDS1_DSD%nr_of_dataset_records
          error_flag = error_reading_file
          return
       END IF

       print *,"done reading AMD%Met_MDS_off_nadir"

       !  #]
    END IF ! do_ReadMet_offnadir

    !print *,"test: do_ReadMet_nadir = ",do_ReadMet_nadir
    IF (do_ReadMet_nadir) THEN

       !  #[

!
! D.Tan, TODO or REMOVE: define AMD%headers_are_available
!
        print *,"Warning in ReadAMDfile_DBL(): no check on whether headers are available"
!
!       IF (.not. AMD%headers_are_available) THEN
!          print *,"ERROR in ReadAMDfile_DBL()==>Read_AMD_Met_MDS_nadir:"
!          print *,"reading a binary dataset is only possible after reading"
!          print *,"the AMD headers, but these seem not yet available ..."
!          error_flag = error_programming
!          return
!       END IF

       IF (associated(AMD%Met_MDS_nadir)) THEN
          ! REMARK: this structure is allocated at this point, but its sub-
          ! structures should still be nullified, and are only allocated in the
          ! init routine below. After calling Init_AMD_DataStructure this is
          ! the case, since Init_AMD_Met_MDS() is called with N_Meas=0
          ! and N_range_gates=0. However, for the 2nd and next BRC's an
          ! explicit call to Empty_AMD_BinaryDatasets() is needed to
          ! restore this condition, before entering this reading code.
          !
          ! REMARK: this structure uses an extra rangegate to store the
          ! top of the upper rangebin, and the regular rangegates to store
          ! the bottom of each rangegate
          call Init_AMD_Met_MDS(AMD%Met_MDS_nadir, N_Model_Layers, &
                                   error_flag)

          IF (error_flag .ne. no_error) return
       ELSE
          print *,"ERROR in ReadAMDfile_DBL()==>Read_AMD_Met_MDS_nadir:"
          print *,"the AMD%Met_MDS_nadir structure seems not allocated !!!"
          error_flag = error_programming
          return
       END IF

       IF ( (DataSetRecord_to_read .ge. 1) .and. &
            (DataSetRecord_to_read .le. &
                     AMD%SPH%MDS2_DSD%nr_of_dataset_records) ) THEN
          call Read_AMD_Met_MDS(AMD%SPH%MDS2_DSD, fileunit, DataSetRecord_to_read, &
                                   AMD%Met_MDS_nadir,error_flag)
          IF (error_flag .ne. no_error) return
       ELSE
          print *,"ERROR in ReadAMDfile_DBL()==>Read_AMD_Met_MDS_nadir:"
          print *,"DataSetRecord_to_read = ",DataSetRecord_to_read
          print *,"This is outside the available range of datasets !!!"
          print *,"AMD%SPH%MDS2_DSD%nr_of_dataset_records = ",&
               AMD%SPH%MDS2_DSD%nr_of_dataset_records
          error_flag = error_reading_file
          return
       END IF

       print *,"done reading AMD%Met_MDS_nadir"

       !  #]
    END IF ! do_ReadMet_nadir

    close(unit=fileunit)
    call free_lun(fileunit)

    IF (LocalVerbosity .ge. VerbosityReport) &
         print *,"done with reading AMD datafile"

    !------------------------------
    ! print all datasets as test
    !------------------------------

!print *,"----------------------------------------------------------"
!print *,"--------------- extra test prints ------------------------"
!print *,"----------------------------------------------------------"
!print *,"AMD%SPH%GeoADS1_DSD%..."
!call Print_DSD(AMD%SPH%GeoADS1_DSD)
!print *,"----------------------------------------------------------"
!print *,"AMD%Geoloc_ADS_off_nadir%... "
!call Print_AMD_Geoloc_ADS(AMD%Geoloc_ADS_off_nadir,error_flag,PrintAll=.true.)
!print *,"----------------------------------------------------------"
!print *,"AMD%Geoloc_ADS_nadir%... "
!call Print_AMD_Geoloc_ADS(AMD%Geoloc_ADS_nadir,error_flag,PrintAll=.true.)
!print *,"----------------------------------------------------------"
!print *,"AMD%Met_MDS_off_nadir%... "
!!call Print_AMD_Met_MDS(AMD%Met_MDS_off_nadir,error_flag,PrintAll=.true.)
!call Print_AMD_Met_MDS(AMD%Met_MDS_off_nadir,error_flag)
!print *,"----------------------------------------------------------"
!print *,"AMD%Met_MDS_nadir%... "
!!call Print_AMD_Met_MDS(AMD%Met_MDS_nadir,error_flag,PrintAll=.true.)
!call Print_AMD_Met_MDS(AMD%Met_MDS_nadir,error_flag)
!print *,"----------------------------------------------------------"

    IF (LocalVerbosity .ge. VerbosityReport) THEN
       print *,"----------------------------------------------------------"
       print *,"AMD%MPH%..."
       call Print_MPH(AMD%MPH,prefix="AMD%MPH")
       print *,"----------------------------------------------------------"
       print *,"AMD%SPH%..."
       call Print_L2B_AMD_SPH(AMD%SPH,error_flag)
       print *,"----------------------------------------------------------"
    END IF

    return

998 print *,"ABORTING subroutine ReadAMDfile_DBL/Read_AMD_SPH_from_KVT"
    return

999 print *,"ERROR could not open inputfile: ",trim(filename_dbl)
    error_flag = error_opening_file
    return

  end subroutine ReadAMDfile_DBL

    !  #]
  subroutine Load_All_AMD_Profiles(NWPfilename,AMD,error_flag)
    !  #[ read all KVT and binary values for all BRCs
    character(len=*),                 intent(in)  :: NWPfilename
    TYPE(AMD_DataType), dimension(:), pointer     :: AMD ! result
    integer(i_),                      intent(out) :: error_flag

    ! local variables
    integer(i_)    :: AllocStatus, iDSR
    integer(IntAl) :: num_AMD_DSR
    integer(i_)    :: Num_model_layers
    
    print *, "L2BP_primary: reading aux met data from EE(.hdr, .dbl): "
    print *, trim(NWPfilename)

       !  #[ load a proper EE_CFI formatted AMD file
       
       ! allocate just one element to start with, to enable
       ! loading the AMD headers
       allocate(AMD(1),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation problem for AMD in Load_All_AMD_Profiles()"
          error_flag = error_allocate
          return
       END IF
       
       Num_Model_Layers = 0 ! For initialization purposes
       call Init_AMD_DataStructure(AMD(1), Num_Model_Layers, error_flag)
       IF (error_flag .ne. no_error) return
       
       ! read the header only from AUX_MET file in EE-format
       ! to extract the nr of available profiles
       call ReadAMDfile(AMD(1), NWPfilename, error_flag, &
                        Which_DSR = 1,  ReadHeaders=.true.)
       IF (error_flag .ne. no_error) return

!       ! get the nr of off-nadir profiles in this file
       ! call GetIntAl(AMD(1)%SPH%Num_Records_in_DS1,num_AMD_DSR,error_flag)
       ! IF (error_flag .ne. no_error) return

       ! WORKAROUND because this field seems not yet filled
       ! in the current AMD datafiles.....
       call GetIntAl(AMD(1)%SPH%GeoADS1_DSD%num_dsr,num_AMD_DSR,error_flag)
       IF (error_flag .ne. no_error) return
       !num_AMD_DSR=1
       ! NEXT remark: if this number is set to 2 or higher the program
       ! crashes with a segmentation fault. This should never happen!!!
       ! The ADM reading software should return with a proper error
       ! if the input parameters are wrong....
       !num_AMD_DSR=2 ! 1
       ! DT: Should be fixed now that call to Init_AMD_DataStructure passes
       !     AMD(iDSR) and not AMD(1).

       call Delete_AMD_DataStructure(AMD(1))
       deallocate(AMD)

       allocate(AMD(num_AMD_DSR),stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation problem for AMD in Load_All_AMD_Profiles()"
          error_flag = error_allocate
          return
       END IF

       DO iDSR=1,num_AMD_DSR
          ! init this AMD DSR
          Num_Model_Layers = 0 ! For initialization purposes
          call Init_AMD_DataStructure(AMD(iDSR), Num_Model_Layers, error_flag)
          IF (error_flag .ne. no_error) return

          ! read this AMD DSR
          call ReadAMDfile(AMD(iDSR), NWPfilename, error_flag, &
               Which_DSR = iDSR,  &
               ReadHeaders=.true.,         &
               ReadGeoloc_offnadir=.true., &
               ReadGeoloc_nadir=.true.,    & 
               ReadMet_offnadir=.true.   , &
               ReadMet_nadir=.true.     )
          IF (error_flag .ne. no_error) return
       END DO
       !  #]

  end subroutine Load_All_AMD_Profiles
    !  #]
  !---------------------------------
end module ReadAMDdata
