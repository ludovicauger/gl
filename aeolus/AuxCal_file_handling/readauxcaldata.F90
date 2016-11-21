module ReadAuxCaldata
  !  #[ Description:
  !
  !     a module to read the 2 files describing the AuxCal look-up table
  !     of the Aeolus instrument
  !             
  ! created: 06-Jul-2011 by J. de Kloe
  !
  ! Modifications:
  ! 06-Jul-2011 J. de Kloe  Initial version
  ! 07-Jul-2011 J. de Kloe  add checks on MPH%Tot_Size and MPH%Sph_Size
  ! 27-Nov-2012 J. de Kloe  remove no longer needed init_KVT_module routine
  ! 27-Feb-2014 J. de Kloe  adapt to changes in DirectBinary module
  ! 04-Mar-2014 J. de Kloe  move to buffering file IO for binary files
  ! 19-Nov-2014 J. de Kloe  introduce WarnOnly switch as workaround
  ! 02-Dec-2014 J. de Kloe  split schema namespace and version
  !                         as required by AE-IPF-191
  ! 05-Mar-2015 J. de Kloe  bug fix in error_flag handling
  ! 08-Jul-2015 J. de Kloe  add cross_check_fh_mph_datetimes
  ! 19-Nov-2015 J. de Kloe  change log levels as suggested by PDGS
  !
  !  #]
  !  #[ Modules used:
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE FixedHeader, only: Init_FH, Get_FH_from_xml_tree, Print_FH, &
                         file_type_AuxCal
  USE MainProductHeader, only: Init_MPH, Get_MPH_from_xml_tree, Print_MPH, &
                               Read_MPH_from_KVT
  USE cross_check_fh_mph, only: cross_check_fh_mph_datetimes
  USE AuxCal_SPH, only: Init_AuxCal_SPH, Get_AuxCal_SPH_from_xml_tree, &
                        Print_AuxCal_SPH, Read_AuxCal_SPH_from_KVT, &
                        GetByteSize_AuxCal_SPH_KVT
  USE AuxCal_DataStructure, only: AuxCal_DataType, Init_CAL_DS, Read_CAL_DS, &
                               Read_CAL_DS_Buff, GetByteSize_CAL_DS, &
                               GetByteSize_AuxCal_DataStr_KVT
  USE EE_CFI_DataTypes, only: IntAus, GetIntAus, IntAd, IntAl, &
                              GetIntAd, GetIntAl
  USE XML_module, only: xml_node_type, Init_XML, xml_load_file, &
                        xml_tree_print, delete_xml_tree, ee_h_name,&
                        xml_tree_get_namespace, uri_ns_header, &
                        xml_tree_get_schema_version
  USE KVT_module, only: max_str_len
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module, BigEndian , &
                            OpenDirectBinaryFile,CloseDirectBinaryFile, &
                            DirectBinaryIO_fileunit_type, &
                            SetFilePointer,GetFilePointer
  USE ErrorHandler, only: no_error, error_xml, error_programming, &
                          error_opening_file, error_reading_file,&
                          error_allocate
  USE AeolusConstants, only: iodd_version_AuxCal
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  !  #]  
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! make all module contents private, unless explicitely stated otherwise
  private

  ! a debug switch
  logical, parameter :: debug = .false.

  ! remember the initialisation state of the module
  logical, save :: module_is_initialised = .false.

  !  #]
  !  #[ Module interface
  public :: ReadAuxCalfile, InitReadAuxCalfileModule
  !  #]
contains
  !---------------------------------
  subroutine InitReadAuxCalfileModule(error_flag)

    !  #[
    integer,           intent(out) :: error_flag

    error_flag = no_error

    call Init_DirectBinaryIO_module(FileByteOrder=BigEndian,&
                                    error_flag=error_flag)
    if (error_flag .ne. no_error) return

    call Init_XML(error_flag)
    if (error_flag .ne. no_error) return

    module_is_initialised = .true.

  end subroutine InitReadAuxCalfileModule
    !  #]
  subroutine ReadAuxCalfile(AuxCal, filename, error_flag,Only_DBL)
    !  #[
    type(AuxCal_DataType), intent(inout)  :: AuxCal
    character(len=*),   intent(in)     :: filename ! without extension
    integer,            intent(out)    :: error_flag
    logical,  optional, intent(in)     :: Only_DBL

    ! local variables
    character(len=256) :: filename_hdr
    character(len=256) :: filename_dbl
    logical            :: Read_Only_DBL 

    error_flag = no_error
    IF (.not. module_is_initialised) THEN
       call logmsg(log_error, "Error in ReadAuxCalfile(): "//&
            "the ReadAuxCaldata module must be initialised before use ...")
       error_flag = error_programming
       return
    END IF

    Read_Only_DBL = .false.
    IF (present(Only_DBL)) Read_Only_DBL = Only_DBL

    filename_hdr = trim(filename)//".HDR"
    filename_dbl = trim(filename)//".DBL"

    IF (.not. Read_Only_DBL) THEN
       call ReadAuxCalfile_HDR(AuxCal, filename_hdr, error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    call ReadAuxCalfile_DBL(AuxCal, filename_dbl, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine ReadAuxCalfile
    !  #]
  subroutine ReadAuxCalfile_HDR(AuxCal, filename_hdr, error_flag)
    !  #[
    type(AuxCal_DataType), intent(inout)  :: AuxCal
    character(len=*),   intent(in)     :: filename_hdr
    integer,            intent(out)    :: error_flag

    ! local variables
    integer                      :: AllocStatus
    TYPE(xml_node_type), pointer :: xml_tree
    character(len=256)           :: path
    character(len=256)           :: xml_namespace_AuxCal
    character(len=256)           :: xml_namespace_uri
    character(len=256)           :: schemaversion
    character(len=256)           :: exp_schemaversion
    
    ! init
    error_flag = no_error

    ! to check later if: AuxCal%FH%File_Name .eq. filename

    call logmsg(log_progress,"Reading AuxCal header file...")

    nullify(xml_tree)
    call xml_load_file(filename_hdr, xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    ! define which xml namespace should be present
    !example: xmlns="http://www.esa.int/schemas/ae/ALD_U_N_2B"
    !         schemaversion="01.01"
    !uri_ns_header    ! defined in xml_module
    !file_type_L2B_N  ! defined in FixedHeader
    !iodd_version_L2B ! defined in AeolusConstants
    xml_namespace_AuxCal = trim(uri_ns_header)//trim(file_type_AuxCal)
    exp_schemaversion = iodd_version_AuxCal
    
    ! retrieve the namespace attribute
    call xml_tree_get_namespace(xml_tree,xml_namespace_uri,error_flag)
    if (error_flag .ne. no_error) then
       call logmsg(log_error,"ERROR in ReadAuxCalfile_HDR: "//&
                   "could not find xmlns attribute in the root tag "//&
                   "of file: "//trim(filename_hdr))
       return
    end if

    ! check whether this namespace is what we expect
    if (trim(xml_namespace_AuxCal) .ne. trim(xml_namespace_uri)) then
       call logmsg(log_error,"ERROR in ReadAuxCalfile_HDR: "//&
                   "expected an xmlns attribute with content: "//&
                   trim(xml_namespace_AuxCal)//", but found an "//&
                   "xmlns attribute with content: "//&
                   trim(xml_namespace_uri)//". This input file is "//&
                   "not compatible with the current software!")
       error_flag = error_reading_file
       return
    end if

    ! retrieve the schemaversion attribute
    call xml_tree_get_schema_version(xml_tree, schemaversion, error_flag)
    if (error_flag .ne. no_error) then
       call logmsg(log_error,"ERROR in ReadAuxCalfile_HDR: "//&
                   "could not find schemaversion attribute in the root tag "//&
                   "of file: "//trim(filename_hdr))
       return
    end if

    if (trim(schemaversion) .ne. trim(exp_schemaversion)) then
       call logmsg(log_warn,"WARNING in ReadAuxCalfile_HDR: "//&
                   "expected a schemaversion attribute with content: "//&
                   trim(exp_schemaversion)//", but found a "//&
                   "schemaversion attribute with content: "//&
                   trim(schemaversion)//". This input file may "//&
                   "not be compatible with the current software!")
    end if

    call logmsg(log_progress,"ReadAuxCalfile_HDR: the xml file was "//&
                "successfully read")

    IF (debug) THEN
       print *,"==================="
       call xml_tree_print(xml_tree, error_flag)
       IF (error_flag .ne. no_error) return
       print *,"==================="
    END IF
 
    !------------------------------
    ! allocate memory to hold the FH, MPH and SPH elements
    !------------------------------
    allocate(AuxCal%FH,AuxCal%MPH,AuxCal%SPH,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error, &
            "Allocation failure in subroutine ReadAuxCalfile_HDR")
       error_flag = error_allocate
       return
    END IF
    call Init_FH(AuxCal%FH,error_flag)
    IF (error_flag .ne. no_error) return
    call Init_MPH(AuxCal%MPH,error_flag)
    IF (error_flag .ne. no_error) return
    call Init_AuxCal_SPH(AuxCal%SPH,error_flag)
    IF (error_flag .ne. no_error) return

    !------------------------------
    ! copying the FH XML elements
    !------------------------------
    call logmsg(log_info, "copying items to the FH datastructure")
    path = "/"//ee_h_name
    call Get_FH_from_xml_tree(xml_tree, path, AuxCal%FH, error_flag)
    IF (error_flag .ne. no_error) return

    !------------------------------
    ! copying the MPH XML elements
    !------------------------------
    call logmsg(log_info, "copying items to the MPH datastructure")
    call Get_MPH_from_xml_tree(xml_tree, path, AuxCal%MPH, error_flag)
    IF (error_flag .ne. no_error) return

    call cross_check_fh_mph_datetimes(AuxCal%FH, AuxCal%MPH, &
                                      filename_hdr, error_flag)
    IF (error_flag .ne. no_error) return
    
    !------------------------------
    ! copying the SPH XML elements (with DSD's)
    !------------------------------
    call logmsg(log_info, "copying items to the SPH datastructure")
    call Get_AuxCal_SPH_from_xml_tree(xml_tree, path, AuxCal%SPH, error_flag)
    IF (error_flag .ne. no_error) return

    !------------------------------
    ! note: sanity checking for some values in the HDR
    !       file (for example sph_size and tot_size) will be done
    !       below in ReadAuxCalfile_DBL, after the XML and KVT 
    !       data has been intercompared
    !------------------------------

    !------------------------------
    ! done                         
    !------------------------------

    IF (debug) THEN
       call Print_FH(AuxCal%FH,prefix="AuxCal%FH",error_flag=error_flag)
       IF (error_flag .ne. no_error) return
       call Print_MPH(AuxCal%MPH,prefix="AuxCal%MPH",error_flag=error_flag)
       IF (error_flag .ne. no_error) return
       call Print_AuxCal_SPH(AuxCal%SPH,prefix="AuxCal%SPH",&
                             error_flag=error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    call logmsg(log_debug,"deallocating xml items")

    call delete_xml_tree(xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    call logmsg(log_progress,"done with reading AuxCal header file")

    return

  end subroutine ReadAuxCalfile_HDR
    !  #]
  subroutine ReadAuxCalfile_DBL(AuxCal, filename_dbl, error_flag)
    !  #[
    type(AuxCal_DataType), intent(inout)  :: AuxCal
    character(len=*),   intent(in)     :: filename_dbl
    integer,            intent(out)    :: error_flag

    ! local variables
    integer         :: AllocStatus, error_flag2
    !integer         :: fileunit
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit
    integer(IntAus) :: Num_P, Num_T, Num_Fd, Num_Fp
    integer(IntAd)  :: pos_start, pos_end
    integer         :: nbytes_read, nbytes_expected
    integer(IntAd)  :: expected_tot_size, reported_tot_size
    integer(IntAl)  :: expected_sph_size, reported_sph_size

    ! on my laptop at home, runtime of TestReadAuxCaldata:
    ! without buffering: .. s
    ! with buffering:    .. s

    ! init
    error_flag = no_error

    call logmsg(log_progress, &
                "Reading AuxCal binary file: "//trim(filename_dbl))

    call OpenDirectBinaryFile(filename_dbl,"read",fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 999

    !------------------------------
    ! read and/or compare MPH elements
    !------------------------------
    IF (.not. associated(AuxCal%MPH)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(AuxCal%MPH,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error, &
               "Allocation failure in subroutine ReadAuxCalfile_DBL")
          error_flag = error_allocate
          goto 999
       END IF
       call Init_MPH(AuxCal%MPH,error_flag)
       IF (error_flag .ne. no_error) goto 999

       call Read_MPH_from_KVT(AuxCal%MPH, fileunit, error_flag)
       IF (error_flag .ne. no_error) goto 999
    ELSE
       ! read the KVT values anyway, and compare them to what was
       ! read from the XML file, then replace the values from XML
        call Read_MPH_from_KVT(AuxCal%MPH, fileunit, error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 999

    END IF

    !------------------------------
    ! read and/or compare SPH elements
    !------------------------------
    IF (.not. associated(AuxCal%SPH)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(AuxCal%SPH,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error, &
               "Allocation failure in subroutine ReadAuxCalfile_DBL")
          error_flag = error_allocate
          goto 999
       END IF
       call Init_AuxCal_SPH(AuxCal%SPH,error_flag)
       IF (error_flag .ne. no_error) goto 999

       call Read_AuxCal_SPH_from_KVT(AuxCal%SPH, fileunit, error_flag)
       IF (error_flag .ne. no_error) goto 999
    ELSE
       call Read_AuxCal_SPH_from_KVT(AuxCal%SPH, fileunit, error_flag,&
                                     Compare=.true.,WarnOnly=.true.)
       IF (error_flag .ne. no_error) goto 999
    END IF

    !IF (debug) THEN
    !   call Print_FH(AuxCal%FH,prefix="AuxCal%FH")
    !   call Print_MPH(AuxCal%MPH,prefix="AuxCal%MPH")
    !   call Print_AuxCal_SPH(AuxCal%SPH,prefix="AuxCal%SPH")
    !END IF

    !------------------------------
    ! continue reading with the CAL_DS
    !------------------------------

    allocate(AuxCal%CAL_DS,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error, &
            "Allocation failure in subroutine ReadAuxCalfile_DBL")
       error_flag = error_allocate
       goto 999
    END IF

    call GetIntAus(AuxCal%SPH%Num_P, Num_P, error_flag)
    IF (error_flag .ne. no_error) goto 999
    call GetIntAus(AuxCal%SPH%Num_T, Num_T, error_flag)
    IF (error_flag .ne. no_error) goto 999
    call GetIntAus(AuxCal%SPH%Num_Fd, Num_Fd, error_flag)
    IF (error_flag .ne. no_error) goto 999
    call GetIntAus(AuxCal%SPH%Num_Fp,Num_Fp,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! allocate the needed datatructure using the sizes from  the SPH
    call Init_CAL_DS(AuxCal%CAL_DS,Num_P, Num_T, Num_Fd, Num_Fp, error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call GetFilePointer(fileunit,pos_start,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call Read_CAL_DS(fileunit,AuxCal%CAL_DS,error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call GetFilePointer(fileunit,pos_end,error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call CloseDirectBinaryFile(fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 999

    nbytes_read     = int(pos_end-pos_start)
    nbytes_expected = GetByteSize_CAL_DS(AuxCal%CAL_DS)

    IF (nbytes_read .ne. nbytes_expected) THEN
       print *,"ERROR in ReadAuxCalfile_DBL: reading CAL_DS"
       print *,"pos_start       = ",pos_start
       print *,"pos_end         = ",pos_end
       print *,"nbytes_read     = ",nbytes_read
       print *,"nbytes_expected = ",nbytes_expected
       print *,"something went wrong when reading the CAL_DS from the"
       print *,"binary file, probably a programming error ..."
       error_flag = error_programming
       goto 999
    END IF

    call logmsg(log_progress, "done with reading AuxCal binary file")

    !------------------------------
    ! a few sanity checks
    !------------------------------

    ! NOTE: GetByteSize_AuxCal_DataStr_KVT inspects the actual datastructure
    ! so its results are only correct AFTER reading the full dataset
    expected_tot_size = GetByteSize_AuxCal_DataStr_KVT(AuxCal)
    expected_sph_size = GetByteSize_AuxCal_SPH_KVT()

    call GetIntAd(AuxCal%MPH%Tot_Size, reported_tot_size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call GetIntAl(AuxCal%MPH%Sph_Size, reported_sph_size, error_flag)
    IF (error_flag .ne. no_error) goto 999

    if (expected_tot_size .ne. reported_tot_size) then
       print *,"ERROR in ReadAuxCalfile_DBL: inconsistent MPH%Tot_Size"
       print *,"expected_tot_size = ",expected_tot_size
       print *,"reported_tot_size = ",reported_tot_size
       print *,"AuxCal%MPH%Tot_Size = ",AuxCal%MPH%Tot_Size
       error_flag = error_reading_file
       return
    end if

    if (expected_sph_size .ne. reported_sph_size) then
       print *,"ERROR in ReadAuxCalfile_DBL: inconsistent MPH%Sph_Size"
       print *,"expected_sph_size = ",expected_sph_size
       print *,"reported_sph_size = ",reported_sph_size
       print *,"AuxCal%MPH%Sph_Size = ",AuxCal%MPH%Sph_Size
       error_flag = error_reading_file
       return
    end if

    !------------------------------
    ! done
    !------------------------------

    return

999 call logmsg(log_error,"ABORTING subroutine ReadAuxCalfile_DBL")

    ! note that we already have an error here that should be reported!
    ! calling CloseDirectBinaryFile may actually yield no_error
    ! and thus mask the error to be reported. Therefore a different
    ! error_flag variable is used in this next call.
    call CloseDirectBinaryFile(fileunit, error_flag2)
    return

  end subroutine ReadAuxCalfile_DBL
    !  #]
  !---------------------------------
end module ReadAuxCaldata
