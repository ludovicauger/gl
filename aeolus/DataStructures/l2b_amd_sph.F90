module L2B_AMD_SPH
  !  #[ Documentation

  !
  ! this module defines the Specific Product Header for the ee_cfi fileformat
  ! for the Auxiliary Meteoroligical data files
  ! The SPH format may differ for different filedefinitions, therefore
  ! we use a private definition for thsi filetype only
  !
  ! for a description, see 
  !    AE-IF-ECMWF-L2BP-001 (the L2B IODD), section 5.1.2.
  !
  ! Written by J. de Kloe (KNMI)
  !
  ! Modifications:
  !  09-Feb-2006 P. Poli     Update in line with TN 2.1 v2.0
  !                          Added routines Delete_L2B_AMD_SPH and
  !                          Write_L2B_AMD_SPH_to_KVT
  !  02-Mar-2006 J. de Kloe  adapted to changes in the XML_module
  !  13-Mar-2006 J. de Kloe  added prefix/error_flag to the routine print_DSD
  !  25-Apr-2006 D. Tan      Add Num_Input_Files and Input DSDs 
  !                          (IODD draft v1.0C)
  !  17-Aug-2006 P. Poli     Removed obsolete variables
  !  18-Sep-2006 P. Poli     Complete routine Fill_L2B_AMD_SPH_items
  !  10-Nov-2006 J. de Kloe  moved Read_AMD_SPH_KVT routine from readamddata.F90
  !                          into this file
  !  02-Mar-2007 J. de Kloe  replaced subroutine add_L2B_AMD_SPH_item() by the
  !                          more generic xml_add_SPH_item defined in 
  !                          xml_module.F90
  !  09-Mar-2007 D. Tan      Use ee_sph_name.
  !  24-Apr-2007 J. de Kloe  added function GetByteSize_AMD_SPH_KVT
  !  24-Apr-2007 J. de Kloe  phase out the SummaryVars code
  !  07-Jun-2007 J. de Kloe  adapted to changed xml interface
  !  14-Nov-2007 J. de Kloe  fixed xml format for Fcst_Initial_Time,
  !                          added AMD_DS_Type_Input parameter, and 
  !                          some small clean-ups.
  !  16-Jan-2008 J. de Kloe  phase out integer kind i_ 
  !  01-Oct-2008 J. de Kloe  make a number of string truncations 
  !                          explicit to avoid warnings with gfortran
  !  02-Apr-2009 D. Tan      Shift Input_DSD filling from WriteAMDtoBinaryFile
  !  13-May-2009 D. Tan      Update setting of L2B_AMD_SPH%Num_Input_Files and
  !                          L2B_AMD_SPH%Num_Files_Predict_Orbit
  !  23-Mar-2011 J. de Kloe  phase out DSDs_are_available variable
  !  01-Jun-2011 J. de Kloe  rename 'value' variable to kvt_value or mph_value
  !  27-Nov-2012 J. de Kloe  use uppercase KVT tagnames
  !  24-Jan-2014 J. de Kloe  remove workaround for lowercase KVT tag names
  !  04-Mar-2014 J. de Kloe  move to buffering file IO for binary files
  !  03-Jun-2015 J. de Kloe  implement AsciiWrite routines
  !  09-Jun-2015 J. de Kloe  adapt to changed missing_datetime handling
  !  20-Jun-2017 J. de Kloe  fix deallocation mistake for L2B_AMD_SPH%Input_DSD
  !  #] 
  !  #[ Modules used

  USE XML_module, only: max_str_len, xml_node_type, xml_node_get_string, &
                        check_length_xml_item, &
                        check_string_length, xml_tree_set_string_node_value, &
                        xml_add_SPH_item, xml_tree_add_child, &
                        ee_sph_name, ee_vh_name, &
                        xml_tree_add_and_set_attribute

  USE EE_CFI_Datatypes, only: maxlen_DateTime_KVT, &
                              maxlen_IntAs, maxlen_IntAus, &
                              maxlen_IntAl, &
                              IntAd, &
                              IntAus, IntAs, IntAul, IntAl, &
                              SetIntAus, SetIntAs, SetIntAul, SetIntAl, &
                              !GetIntAus, & ! No longer used
                              SetIntAus_or_missing, &
                              Remove_Plus_Sign, DateTimeType, &
                              Construct_KVT_DateTime, &
                              Convert_XML_to_KVT_DateTime, &
                              Convert_KVT_to_XML_DateTime, &
                              maxlen_DateTime_XML

  USE DataSetDescriptor, only: DSD_type, Init_DSD, AsciiWrite_DSD, &
                               Add_DSD_to_xml_SPH, Write_DSD_to_KVT, &
                               GetByteSize_DSD_KVT, &
                               Fill_DSD_items, &
                               maxlen_dsd_filename=>maxlen_filename, &
                               maxlen_DS_Name, maxlen_DS_Type

  USE KVT_module, only: write_kvt_string, write_spare_kvt_string, &
                        read_kvt_string, read_spare_kvt_string
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type, &
                            GetFilePointer

  ! support modules
  USE ErrorHandler, only: no_error, error_allocate, error_programming, &
                          error_reading_file, error_writing_file
  USE Compiler_Features, only: newline
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,&
       log_error,CheckIfFatalErrorOccurred,GetFatalError
  USE Numerics, only: i8_
  USE LunManager, only: fileunit_stdout
  !  #]
  !  #[ Type definitions and parameters
  implicit none

  ! Names of attached datasets in AMD products
  character(len=maxlen_DS_Name) ,parameter :: AMD_DS_Name_GeoADS1=&
                                     "Geolocation_ADS1 off-nadir  "
  character(len=maxlen_DS_Name) ,parameter :: AMD_DS_Name_GeoADS2=&
                                     "Geolocation_ADS2 nadir      "
  character(len=maxlen_DS_Name) ,parameter :: AMD_DS_Name_MDS1=&
                                     "Meteorological DS1 off-nadir"
  character(len=maxlen_DS_Name) ,parameter :: AMD_DS_Name_MDS2=&
                                     "Meteorological DS2 nadir    "

  ! Types (Annotation/Measurement) of attached datasets in AMD products
  character(len=maxlen_DS_Type) ,parameter :: AMD_DS_Type_GeoADS1=&
                                     "A"
  character(len=maxlen_DS_Type) ,parameter :: AMD_DS_Type_GeoADS2=&
                                     "A"
  character(len=maxlen_DS_Type) ,parameter :: AMD_DS_Type_MDS1=&
                                     "M"
  character(len=maxlen_DS_Type) ,parameter :: AMD_DS_Type_MDS2=&
                                     "M"
  character(len=maxlen_DS_Type) ,parameter :: AMD_DS_Type_Input=&
                                     "R"

  integer, parameter :: maxlen_SPH_Descriptor   = 28
  integer, parameter :: maxlen_Ref_NWP_Suite    = 20
  integer, parameter :: maxlen_Model_Grid_Type  = 2

  TYPE L2B_AMD_SPH_type
     !  #[ 

! names defined in TN2.1
     character(len=maxlen_SPH_Descriptor)   :: SPH_Descriptor
     ! Spare_1
     character(len=maxlen_Ref_NWP_Suite)    :: Ref_NWP_Suite
     character(len=maxlen_DateTime_KVT)     :: Fcst_Initial_Time
     character(len=maxlen_IntAl)            :: Model_Timestep
     character(len=maxlen_Model_Grid_Type)  :: Model_Grid_Type
     character(len=maxlen_IntAs)            :: Model_Resol_Par1
     character(len=maxlen_IntAs)            :: Model_Resol_Par2
     character(len=maxlen_IntAus)           :: Num_of_Model_Layers
     character(len=maxlen_IntAl)            :: Num_Records_in_DS1
     character(len=maxlen_IntAl)            :: Num_Records_in_DS2
     character(len=maxlen_IntAl)            :: Num_Avail_L1B_Obs
     character(len=maxlen_IntAl)            :: Num_Missing_L1B_Obs
     character(len=maxlen_IntAl)            :: Num_Computed_Locations
     ! Spare_2
     character(len=maxlen_IntAus)           :: Num_Input_Files
     character(len=maxlen_IntAus)           :: Num_Files_Predict_Orbit
     ! Spare_3
     TYPE(DSD_type), pointer :: GeoADS1_DSD
     TYPE(DSD_type), pointer :: GeoADS2_DSD
     TYPE(DSD_type), pointer :: MDS1_DSD
     TYPE(DSD_type), pointer :: MDS2_DSD
     TYPE(DSD_type), dimension(:), pointer :: Input_DSD
  END TYPE L2B_AMD_SPH_type
    !  #]

  !  #]
  !  #[ Module interface
! all is public for the moment
  ! Type definitions
  public :: L2B_AMD_SPH_type  
  ! subroutines
  public :: Init_L2B_AMD_SPH, Print_L2B_AMD_SPH, Delete_L2B_AMD_SPH, &
            Fill_L2B_AMD_SPH_items, Copy_L2B_AMD_SPH_to_xml_tree, &
            Write_L2B_AMD_SPH_to_KVT
  !  #]
contains
  !---------------------------------
! WARNING: this init routine sets num_input_files=10
! and uses this to allocate L2B_AMD_SPH%Input_DSD(:)
! TODO: Dont forget to remove this line when actual data is entered into these DSD's!
  subroutine Init_L2B_AMD_SPH(L2B_AMD_SPH,input_dsd_filenames,error_flag)
    !  #[

    TYPE(L2B_AMD_SPH_type), pointer :: L2B_AMD_SPH
    character(maxlen_dsd_filename), dimension(:), intent(in) :: input_dsd_filenames
    integer, intent(out) :: error_flag
    
    ! local variable
    character(maxlen_dsd_filename) :: Ds_filename
    character(maxlen_ds_name)      :: Ds_name
    integer(IntAl)                 :: Dsr_Size, Num_Dsr
    integer(IntAus)         :: Num_Input_DSDs
    integer(IntAus)         :: val_Num_Input_DSDs, val_Num_Files_Predict_Orbit
    integer                 :: p, AllocStatus
    TYPE(DSD_Type), pointer :: dsd_ptr

    ! Init
    error_flag = no_error
    val_Num_Input_DSDs = 0
    val_Num_Files_Predict_Orbit = 0

    IF (.not. associated(L2B_AMD_SPH)) THEN
       print *,"ERROR in Init_L2B_AMD_SPH():"
       print *,"The pointer to this L2B_AMD_SPH seems not associated !!"
       error_flag = error_programming
       return
    END IF

    ! see the remark in MainProductHeader.F90 for the reason why I use
    ! the form x(:)=' ' to initialise the strings

    L2B_AMD_SPH%SPH_Descriptor(:)      = ' '
     ! Spare_1
    L2B_AMD_SPH%Ref_NWP_Suite(:)       = ' '
    L2B_AMD_SPH%Fcst_Initial_Time(:)   = ' '
    L2B_AMD_SPH%Model_Timestep(:)      = ' '
    L2B_AMD_SPH%Model_Grid_Type(:)     = ' '
    L2B_AMD_SPH%Model_Resol_Par1(:)    = ' '
    L2B_AMD_SPH%Model_Resol_Par2(:)    = ' '
    L2B_AMD_SPH%Num_of_Model_Layers(:) = ' '
    L2B_AMD_SPH%Num_Records_in_DS1(:)  = ' '
    L2B_AMD_SPH%Num_Records_in_DS2(:)  = ' '
    L2B_AMD_SPH%Num_Avail_L1B_Obs(:)   = ' '
    L2B_AMD_SPH%Num_Missing_L1B_Obs(:) = ' '
    L2B_AMD_SPH%Num_Computed_Locations(:) = ' '
    ! Spare_2
    !
    ! L2B_AMD_SPH%Num_Input_Files(:)         = '+00010'
    ! L2B_AMD_SPH%Num_Files_Predict_Orbit(:) = '+00004'
    !
    ! Num_Input_Files and Num_Files_Predict_Orbit are set after
    ! the Input_DS filenames are examined.  
    !
    ! Spare_3
    nullify(L2B_AMD_SPH%GeoADS1_DSD)
    nullify(L2B_AMD_SPH%GeoADS2_DSD)
    nullify(L2B_AMD_SPH%MDS1_DSD)
    nullify(L2B_AMD_SPH%MDS2_DSD)

    !Old: set L2B_AMD_SPH%Num_Input_Files(:)         = '+00010' and then
    !     convert to IntAus to obtain Num_Input_DSDs:
    !call GetIntAus( L2B_AMD_SPH%Num_Input_Files, Num_Input_DSDs, error_flag )
    !IF (error_flag .ne. no_error) return

    ! New: directly set Num_Input_DSDs to 10 for allocation purposes
    Num_Input_DSDs = 10_IntAus

    ! Num_Input_DSDs = int( size(input_dsd_filenames), IntAus )
    ! TODO: investigate whether size(input_dsd_filenames) can be used.
    !       Depends on whether the PDS can accept that the number of DSDs
    !       would deviate from 10 and might differ between 
    !       different AuxMet files.

    IF (Num_Input_DSDs .eq. 0) THEN
       ! init it to be empty
       nullify(L2B_AMD_SPH%Input_DSD)
    ELSE
       allocate(L2B_AMD_SPH%Input_DSD(Num_Input_DSDs),&
                STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          print *,"Allocation failure in subroutine Init_L2B_AMD_SPH"
          error_flag = error_allocate
          return
       END IF

       !TODO: Check that input_dsd_filenames has enough filenames

       DO p=1,Num_Input_DSDs
          dsd_ptr => L2B_AMD_SPH%Input_DSD(p)
          call init_dsd(dsd_ptr, error_flag)
          IF (error_flag .ne. no_error) return

          write(Ds_Name,"(a,i2.2)",err=996) "Input DS ",p
          Num_Dsr     = 0_IntAl
          Dsr_Size    = 0_IntAl
          Ds_Filename = trim(input_dsd_filenames(p))
          call Fill_DSD_items (dsd_ptr, DS_Name, AMD_DS_Type_Input, &
                               0_IntAd, Num_Dsr, Dsr_Size, error_flag, &
                               Ds_Filename)
          IF (error_flag .ne. no_error) goto 999

          IF (Ds_Filename(1:11).ne."[Undefined]") THEN
             val_Num_Input_DSDs = val_Num_Input_DSDs + 1_IntAus
          END IF
          IF ( (Ds_Filename(1:3)  .eq. "AE_") .and. &
               (Ds_Filename(8:19) .eq. "_MPL_ORBPRE_") ) THEN
             val_Num_Files_Predict_Orbit = val_Num_Files_Predict_Orbit + &
                                              1_IntAus
          END IF

       END DO
   END IF

   call SetIntAus_or_missing(val_Num_Input_DSDs,&
                             L2B_AMD_SPH%Num_Input_Files,error_flag)
   IF (error_flag .ne. no_error) return

   call SetIntAus_or_missing(val_Num_Files_Predict_Orbit,&
                             L2B_AMD_SPH%Num_Files_Predict_Orbit,error_flag)
   IF (error_flag .ne. no_error) return

   return

996 call logmsg(log_error,"Error in Init_L2B_AMD_SPH: "//&
                "Could not convert counter p to a 2 digit string")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"Error in Init_L2B_AMD_SPH: "//&
                "Fill_DSD_items failed for "//trim(Ds_Name))
    return

  end subroutine Init_L2B_AMD_SPH
    !  #]
  subroutine AsciiWrite_L2B_AMD_SPH(L2B_AMD_SPH,fileunit,prefix,error_flag)
    !  #[
    TYPE(L2B_AMD_SPH_type), pointer     :: L2B_AMD_SPH
    integer,                intent(in)  :: fileunit
    character(len=*),       intent(in)  :: prefix
    integer,                intent(out) :: error_flag

    ! local variable
    character(len=256) :: txt
    character(len=256) :: prefix_string
    integer            :: p, s
    TYPE(DSD_Type), pointer :: dsd_ptr

    ! init
    error_flag = no_error

    IF (.not. associated(L2B_AMD_SPH)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//"[seems not associated]"
       return
    END IF

    txt = L2B_AMD_SPH%SPH_Descriptor(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%SPH_Descriptor                = "//trim(txt)

    ! Spare_1

    txt = L2B_AMD_SPH%Ref_NWP_Suite(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_NWP_Suite                 = "//trim(txt)

    txt = L2B_AMD_SPH%Fcst_Initial_Time(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Fcst_Initial_Time             = "//trim(txt)

    txt = L2B_AMD_SPH%Model_Timestep(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Model_Timestep                = "//trim(txt)

    txt = L2B_AMD_SPH%Model_Grid_Type(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Model_Grid_Type               = "//trim(txt)

    txt = L2B_AMD_SPH%Model_Resol_Par1(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Model_Resol_Par1              = "//trim(txt)

    txt = L2B_AMD_SPH%Model_Resol_Par2(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Model_Resol_Par2              = "//trim(txt)

    txt = L2B_AMD_SPH%Num_of_Model_Layers(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_of_Model_Layers           = "//trim(txt)

    txt = L2B_AMD_SPH%Num_Records_in_DS1(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Records_in_DS1            = "//trim(txt)

    txt = L2B_AMD_SPH%Num_Records_in_DS2(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Records_in_DS2            = "//trim(txt)

    txt = L2B_AMD_SPH%Num_Avail_L1B_Obs(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Avail_L1B_Obs             = "//trim(txt)

    txt = L2B_AMD_SPH%Num_Missing_L1B_Obs(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Missing_L1B_Obs           = "//trim(txt)

    txt = L2B_AMD_SPH%Num_Computed_Locations(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Computed_Locations        = "//trim(txt)

     ! Spare_2

    txt = L2B_AMD_SPH%Num_Input_Files(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Input_Files               = "//trim(txt)

    txt = L2B_AMD_SPH%Num_Files_Predict_Orbit(:)
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Files_Predict_Orbit       = "//trim(txt)

    ! Spare_3

    ! the list of 4 DSD's
    ! (AsciiWrite_DSD does its own associated check on the input pointer)
    call AsciiWrite_DSD(L2B_AMD_SPH%GeoADS1_DSD,fileunit,&
         trim(prefix)//"%GeoADS1_DSD",error_flag)
    if (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2B_AMD_SPH%GeoADS2_DSD,fileunit,&
         trim(prefix)//"%GeoADS2_DSD",error_flag)
    if (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2B_AMD_SPH%MDS1_DSD,fileunit,&
         trim(prefix)//"%MDS1_DSD",error_flag)
    if (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2B_AMD_SPH%MDS2_DSD,fileunit,&
         trim(prefix)//"%MDS2_DSD",error_flag)
    if (error_flag .ne. no_error) return
    
    IF (associated(L2B_AMD_SPH%Input_DSD)) THEN
       s = size(L2B_AMD_SPH%Input_DSD)
       DO p=1,s

          write(prefix_string, &
               "('%Input_DSD(',i2.2,')')", err=999) p

          dsd_ptr => L2B_AMD_SPH%Input_DSD(p)
          call AsciiWrite_DSD(dsd_ptr, fileunit,&
               prefix=trim(prefix)//prefix_string, &
               error_flag=error_flag)
          IF (error_flag .ne. no_error) return

       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Input_DSD(:) [is not associated]"
    END IF

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_AMD_SPH: "//&
         "Conversion from type Integer to string failed for variable p")
    error_flag = error_programming
    return

  end subroutine AsciiWrite_L2B_AMD_SPH
    !  #]
  subroutine Print_L2B_AMD_SPH(L2B_AMD_SPH,prefix,error_flag)
    !  #[
    TYPE(L2B_AMD_SPH_type), pointer     :: L2B_AMD_SPH
    character(len=*),       intent(in)  :: prefix
    integer,                intent(out) :: error_flag

    call AsciiWrite_L2B_AMD_SPH(L2B_AMD_SPH,fileunit_stdout,prefix,error_flag)

  end subroutine Print_L2B_AMD_SPH
    !  #]
  subroutine Delete_L2B_AMD_SPH(L2B_AMD_SPH)
    !  #[
    TYPE(L2B_AMD_SPH_type), pointer :: L2B_AMD_SPH

    IF (associated(L2B_AMD_SPH%GeoADS1_DSD)) &
         deallocate(L2B_AMD_SPH%GeoADS1_DSD)
    IF (associated(L2B_AMD_SPH%GeoADS2_DSD)) &
         deallocate(L2B_AMD_SPH%GeoADS2_DSD)
    IF (associated(L2B_AMD_SPH%MDS1_DSD)) &
         deallocate(L2B_AMD_SPH%MDS1_DSD)
    IF (associated(L2B_AMD_SPH%MDS2_DSD)) &
         deallocate(L2B_AMD_SPH%MDS2_DSD)
    IF (associated(L2B_AMD_SPH%Input_DSD)) &
         deallocate(L2B_AMD_SPH%Input_DSD)

    IF (associated(L2B_AMD_SPH%Input_DSD)) THEN
       deallocate(L2B_AMD_SPH%Input_DSD)
    END IF
    
  end subroutine Delete_L2B_AMD_SPH
    !  #]
  subroutine Get_L2B_AMD_SPH_from_xml_tree(xml_tree, path_in, &
                                           L2B_AMD_SPH, error_flag)
    !  #[

    ! History:
    !   JdK    Original code
    !   PPoli  Update to match TN 2.1 v2.0
    TYPE(xml_node_type),    pointer     :: xml_tree    ! input
    character(len=*),       intent(in)  :: path_in     ! input
    TYPE(L2B_AMD_SPH_type), pointer     :: L2B_AMD_SPH ! result
    integer,                intent(out) :: error_flag  ! output

    ! local variables
    character(len=max_str_len)       :: path
    character(len=max_str_len)       :: text

    ! init
    error_flag = no_error

    IF (.not. associated(L2B_AMD_SPH)) THEN
       print *,"ERROR in Get_L2B_AMD_SPH_from_xml_tree():"
       print *,"the pointer L2B_AMD_SPH seems not associated !!!"
       error_flag = error_programming
       return
    END IF

    IF (.not. associated(xml_tree)) THEN
       print *,"ERROR in Get_L2B_AMD_SPH_from_xml_tree():"
       print *,"the pointer xml_tree seems not associated !!!"
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the L2B_AMD_SPH XML elements
    !------------------------------

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Sph_Descriptor"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2B_AMD_SPH%SPH_Descriptor = &
         check_length_xml_item(text,path,maxlen_SPH_Descriptor,&
                               "Get_L2B_AMD_SPH_from_xml_tree")

    ! Spare_1

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Ref_NWP_Suite"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2B_AMD_SPH%Ref_NWP_Suite= &
         check_length_xml_item(text,path,maxlen_Ref_NWP_Suite,&
                               "Get_L2B_AMD_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Fcst_Initial_Time"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    text = check_length_xml_item(text,path,maxlen_DateTime_XML,&
                                 "Get_L2B_AMD_SPH_from_xml_tree")
    L2B_AMD_SPH%Fcst_Initial_Time= Convert_XML_to_KVT_DateTime(text,path)
    if (CheckIfFatalErrorOccurred()) then
       error_flag = GetFatalError()
       return
    end if

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Model_Timestep"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2B_AMD_SPH%Model_Timestep= &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L2B_AMD_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Model_Grid_Type"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2B_AMD_SPH%Model_Grid_Type= &
         check_length_xml_item(text,path,maxlen_Model_Grid_Type,&
                               "Get_L2B_AMD_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Model_Resol_Par1"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2B_AMD_SPH%Model_Resol_Par1= &
         check_length_xml_item(text,path,maxlen_IntAs,&
                               "Get_L2B_AMD_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Model_Resol_Par2"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2B_AMD_SPH%Model_Resol_Par2= &
         check_length_xml_item(text,path,maxlen_IntAs,&
                               "Get_L2B_AMD_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_of_Model_Layers"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2B_AMD_SPH%Num_of_Model_Layers= &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2B_AMD_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Records_in_DS1"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2B_AMD_SPH%Num_Records_in_DS1= &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L2B_AMD_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Records_in_DS2"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2B_AMD_SPH%Num_Records_in_DS2= &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L2B_AMD_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Avail_L1B_Obs"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2B_AMD_SPH%Num_Avail_L1B_Obs= &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L2B_AMD_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Missing_L1B_Obs"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2B_AMD_SPH%Num_Missing_L1B_Obs= &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L2B_AMD_SPH_from_xml_tree")

    ! Spare_2

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Input_Files"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2B_AMD_SPH%Num_Input_Files= &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2B_AMD_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Files_Predict_Orbit"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2B_AMD_SPH%Num_Files_Predict_Orbit= &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2B_AMD_SPH_from_xml_tree")

  end subroutine Get_L2B_AMD_SPH_from_xml_tree

    !  #]
! Remark: the DSD structures are not yet filled inside the next routine
! this is only possible after writing the binary data blocks, since
! only then the size of the Ds/Dsr is known
  subroutine Fill_L2B_AMD_SPH_items(L2B_AMD_SPH, error_flag, &
                                    SPH_Descriptor, Ref_NWP_Suite, &
                                    Fcst_Initial_Time, &
                                    Model_Timestep, Model_Grid_Type, &
                                    Model_Resol_Par1, Model_Resol_Par2, &
                                    Num_of_Model_Layers, &
                                    Num_Records_in_DS1, Num_Records_in_DS2, &
                                    Num_Avail_L1B_Obs, Num_Missing_L1B_Obs, &
                                    Num_Computed_Locations)
    !  #[

    TYPE(L2B_AMD_SPH_type),       pointer     :: L2B_AMD_SPH     ! filled on output
    integer,                      intent(out) :: error_flag      ! result
    character(len=*), intent(in), optional :: SPH_Descriptor
    character(len=*), intent(in), optional :: Ref_NWP_Suite
    type(DateTimeType),intent(in),optional :: Fcst_Initial_Time
    integer(IntAl),   intent(in), optional :: Model_Timestep
    character(len=*), intent(in), optional :: Model_Grid_Type
    integer(IntAs),   intent(in), optional :: Model_Resol_Par1
    integer(IntAs),   intent(in), optional :: Model_Resol_Par2
    integer(IntAus),  intent(in), optional :: Num_of_Model_Layers
    integer(IntAl),   intent(in), optional :: Num_Records_in_DS1
    integer(IntAl),   intent(in), optional :: Num_Records_in_DS2
    integer(IntAl),   intent(in), optional :: Num_Avail_L1B_Obs
    integer(IntAl),   intent(in), optional :: Num_Missing_L1B_Obs
    integer(IntAl),   intent(in), optional :: Num_Computed_Locations
    
    ! local variables

    error_flag = no_error
    IF (.not. associated(L2B_AMD_SPH)) THEN
       print *,"ERROR in Copy_L2B_AMD_SPH_to_xml_tree():"
       print *,"The pointer to this L2B_AMD_SPH seems not associated !!"
       error_flag = error_programming
       return
    END IF

    IF (present(SPH_Descriptor)) THEN
       call  check_string_length(SPH_Descriptor,"Sph_Descriptor",&
            maxlen_SPH_Descriptor,"Fill_L2B_AMD_SPH_items") 
       L2B_AMD_SPH%SPH_Descriptor = SPH_Descriptor
    ENDIF
    
    IF (present(Ref_NWP_Suite)) THEN
       call  check_string_length(Ref_NWP_Suite,"Ref_NWP_Suite",&
            maxlen_Ref_NWP_Suite,"Fill_L2B_AMD_SPH_items") 
       L2B_AMD_SPH%Ref_NWP_Suite = Ref_NWP_Suite
    ENDIF
    
    IF (present(Fcst_Initial_Time)) THEN
       L2B_AMD_SPH%Fcst_Initial_Time = Construct_KVT_DateTime(Fcst_Initial_Time)
     ENDIF
    
    IF (present(Model_Timestep)) THEN
       call SetIntAl(Model_Timestep,L2B_AMD_SPH%Model_Timestep,error_flag)
       IF (error_flag .ne. no_error) return
    ENDIF
    
    IF (present(Model_Grid_Type)) THEN
       call  check_string_length(Model_Grid_Type,"Model_Grid_Type",&
            maxlen_Model_Grid_Type,"Fill_L2B_AMD_SPH_items")
       L2B_AMD_SPH%Model_Grid_Type = Model_Grid_Type
    ENDIF
     
    IF (present(Model_Resol_Par1)) THEN
       call SetIntAs(Model_Resol_Par1,L2B_AMD_SPH%Model_Resol_Par1,error_flag)
       IF (error_flag .ne. no_error) return
    ENDIF
     
    IF (present(Model_Resol_Par2)) THEN
       call SetIntAs(Model_Resol_Par2,L2B_AMD_SPH%Model_Resol_Par2,error_flag)
       IF (error_flag .ne. no_error) return
    ENDIF
     
    IF (present(Num_of_Model_Layers)) THEN
       IF (Num_of_Model_Layers .le. 0 .or. Num_of_Model_Layers .gt. 9999) THEN
          print *,"WARNING in Fill_L2B_AMD_SPH_items():"
          print *,"unlikely value for Num_of_Model_Layers, are you sure this is correct?"
          print *,"Num_of_Model_Layers = ",Num_of_Model_Layers
       ENDIF
       call SetIntAus(Num_of_Model_Layers,L2B_AMD_SPH%Num_of_Model_Layers,error_flag)
       IF (error_flag .ne. no_error) return
    ENDIF
     
    IF (present(Num_Records_in_DS1)) THEN
       call SetIntAl(Num_Records_in_DS1,L2B_AMD_SPH%Num_Records_in_DS1,error_flag)
       IF (error_flag .ne. no_error) return
    ENDIF
     
    IF (present(Num_Records_in_DS2)) THEN
       call SetIntAl(Num_Records_in_DS2,L2B_AMD_SPH%Num_Records_in_DS2,error_flag)
       IF (error_flag .ne. no_error) return
    ENDIF

    IF (present(Num_Avail_L1B_Obs)) THEN
       call SetIntAl(Num_Avail_L1B_Obs,L2B_AMD_SPH%Num_Avail_L1B_Obs,error_flag)
       IF (error_flag .ne. no_error) return
    ENDIF
     
    IF (present(Num_Missing_L1B_Obs)) THEN
       call SetIntAl(Num_Missing_L1B_Obs,L2B_AMD_SPH%Num_Missing_L1B_Obs,error_flag)
       IF (error_flag .ne. no_error) return
    ENDIF
     
    IF (present(Num_Computed_Locations)) THEN
       call SetIntAl(Num_Computed_Locations,L2B_AMD_SPH%Num_Computed_Locations,error_flag)
       IF (error_flag .ne. no_error) return
    ENDIF
     
  end subroutine Fill_L2B_AMD_SPH_items

    !  #]
  subroutine Copy_L2B_AMD_SPH_to_xml_tree(L2B_AMD_SPH, path_in, &
                                          xml_tree, error_flag)
    !  #[

    TYPE(L2B_AMD_SPH_type), pointer    :: L2B_AMD_SPH ! input
    character(len=*),       intent(in) :: path_in     ! input
    TYPE(xml_node_type),    pointer    :: xml_tree   ! points to updated struct
    integer,                intent(out):: error_flag ! output

    ! local variables

    character(len=max_str_len) :: path
    character(len=max_str_len) :: path_dsd
    character(len=max_str_len) :: text
    integer                    :: p, dsd_number_attached, dsd_number
    TYPE(DSD_Type), pointer    :: dsd_ptr

    error_flag = no_error

    ! add the <Specific_Product_Header></Specific_Product_Header> tags
    path = trim(path_in)//"/"//ee_vh_name
    call xml_tree_add_child(xml_tree,path,ee_sph_name,error_flag)
    IF (error_flag .ne. no_error) return

    ! fill all items inside the L2B_AMD_SPH
    call xml_add_SPH_item(xml_tree, path_in, "Sph_Descriptor", &
                          L2B_AMD_SPH%SPH_Descriptor,&
                          error_flag)
    IF (error_flag .ne. no_error) return

    ! Spare_1
    call xml_add_SPH_item(xml_tree, path_in, "Spare_1",newline,error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Ref_NWP_Suite", &
                          L2B_AMD_SPH%Ref_NWP_Suite,&
                          error_flag)
    IF (error_flag .ne. no_error) return

    text = Convert_KVT_to_XML_DateTime(L2B_AMD_SPH%Fcst_Initial_Time)
    call xml_add_SPH_item(xml_tree, path_in, "Fcst_Initial_Time", &
                          text,error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Model_Timestep", &
                          L2B_AMD_SPH%Model_Timestep,&
                          error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Model_Grid_Type", &
                          L2B_AMD_SPH%Model_Grid_Type,&
                          error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Model_Resol_Par1", &
                          L2B_AMD_SPH%Model_Resol_Par1,&
                          error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Model_Resol_Par2", &
                          L2B_AMD_SPH%Model_Resol_Par2,&
                          error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_of_Model_Layers", &
                          Remove_Plus_Sign(L2B_AMD_SPH%Num_of_Model_Layers),&
                          error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Records_in_DS1", &
                          L2B_AMD_SPH%Num_Records_in_DS1,&
                          error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Records_in_DS2", &
                          L2B_AMD_SPH%Num_Records_in_DS2,&
                          error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Avail_L1B_Obs", &
                          L2B_AMD_SPH%Num_Avail_L1B_Obs,&
                          error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Missing_L1B_Obs", &
                          L2B_AMD_SPH%Num_Missing_L1B_Obs,&
                          error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Computed_Locations", &
                          L2B_AMD_SPH%Num_Computed_Locations,&
                          error_flag)
    IF (error_flag .ne. no_error) return

    ! Spare_2
    call xml_add_SPH_item(xml_tree, path_in, "Spare_2",newline,error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Input_Files", &
                          Remove_Plus_Sign(L2B_AMD_SPH%Num_Input_Files),&
                          error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Files_Predict_Orbit", &
                          Remove_Plus_Sign(L2B_AMD_SPH%Num_Files_Predict_Orbit),&
                          error_flag)
    IF (error_flag .ne. no_error) return

    ! Spare_3
    call xml_add_SPH_item(xml_tree, path_in, "Spare_3",newline,error_flag)
    IF (error_flag .ne. no_error) return

    ! add the <List_of_DSDs></List_of_DSDs> tags
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name
    call xml_tree_add_child(xml_tree,path,"List_of_Dsds",error_flag)
    IF (error_flag .ne. no_error) return

    path_dsd = trim(path)//"/List_of_Dsds"
    ! TODO: logic to determine Number of DSDs which should
    !       be sum of num of attached datasets plus num_input_files
    call xml_tree_add_and_set_attribute(xml_tree,path_dsd,"count","14",&
                                        error_flag)

    call Add_DSD_to_xml_SPH(xml_tree, path_in, &
                            L2B_AMD_SPH%GeoADS1_DSD, 1, error_flag)
    IF (error_flag .ne. no_error) return

    call Add_DSD_to_xml_SPH(xml_tree, path_in, &
                            L2B_AMD_SPH%GeoADS2_DSD, 2, error_flag)
    IF (error_flag .ne. no_error) return

    call Add_DSD_to_xml_SPH(xml_tree, path_in, &
                            L2B_AMD_SPH%MDS1_DSD, 3, error_flag)
    IF (error_flag .ne. no_error) return

    call Add_DSD_to_xml_SPH(xml_tree, path_in, &
                            L2B_AMD_SPH%MDS2_DSD, 4, error_flag)
    IF (error_flag .ne. no_error) return

    dsd_number_attached = 4 
    ! Assuming GeoADS1, GeoADS2, MetMDS1, MetMDS2 all present

    IF (associated(L2B_AMD_SPH%Input_DSD)) THEN
       DO p=1,size(L2B_AMD_SPH%Input_DSD)
          dsd_number = dsd_number_attached + p
          dsd_ptr => L2B_AMD_SPH%Input_DSD(p)
          call Add_DSD_to_xml_SPH(xml_tree, path_in, &
                                  dsd_ptr, dsd_number, error_flag)
          IF (error_flag .ne. no_error) return
       END DO
    END IF

  end subroutine Copy_L2B_AMD_SPH_to_xml_tree
    !  #]
  !---------------------------------
  subroutine Write_L2B_AMD_SPH_to_KVT(L2B_AMD_SPH, fileunit, error_flag)
    !  #[ Writes the AMD Specific Product Header (KVT values) to file
    !     09-02-2006   P. Poli  Original code. From TN2.1 v2.0

    TYPE(L2B_AMD_SPH_type), pointer     :: L2B_AMD_SPH
    !integer,                intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in)  :: fileunit
    integer,                intent(out) :: error_flag

    ! local variables
    character(len=64) :: varname
    character(len=64) :: kvt_value
    character(len=64) :: phys_unit
    integer           :: max_value_length
    integer(i8_)      :: begpos,endpos
    integer(IntAl)    :: size_SPH_calc
    integer           :: p
    TYPE(DSD_Type), pointer :: dsd_ptr
    !---------------------------------
    ! Writing the AMD SPH KVT elements
    !---------------------------------

    error_flag = no_error
    IF (.not. associated(L2B_AMD_SPH)) THEN
       print *,"ERROR in Write_L2B_AMD_SPH_to_KVT():"
       print *,"The pointer to this SPH seems not associated !!"
       error_flag = error_programming
       return
    END IF

    ! save start position
    !inquire(unit=fileunit,nextrec=begpos)
    call GetFilePointer(fileunit,begpos,error_flag)
    IF (error_flag .ne. no_error) goto 998

    !SPH_Descriptor
    varname="SPH_DESCRIPTOR"
    kvt_value=L2B_AMD_SPH%SPH_Descriptor
    max_value_length=maxlen_SPH_Descriptor
    call write_kvt_string(fileunit,varname,kvt_value,&
                          max_value_length,error_flag,&
                          use_quotes=.true.)
    IF (error_flag .ne. no_error) goto 998

    ! Spare_1: this is a spare value without content
    max_value_length = 40
    call write_spare_kvt_string(fileunit,max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998

    !Ref_NWP_Suite
    varname="REF_NWP_SUITE"
    kvt_value=L2B_AMD_SPH%Ref_NWP_Suite
    max_value_length=maxlen_Ref_NWP_Suite
    call write_kvt_string(fileunit,varname,kvt_value,&
                          max_value_length,error_flag,&
                          use_quotes=.true.)
    IF (error_flag .ne. no_error) goto 998

    !Fcst_Initial_Time
    varname="FCST_INITIAL_TIME"
    kvt_value=L2B_AMD_SPH%Fcst_Initial_Time
    max_value_length=maxlen_DateTime_KVT
    call write_kvt_string(fileunit,varname,kvt_value,&
                          max_value_length,error_flag,&
                          use_quotes=.true.)
    IF (error_flag .ne. no_error) goto 998

    !Model_Timestep
    varname="MODEL_TIMESTEP"
    kvt_value=L2B_AMD_SPH%Model_Timestep
    max_value_length=maxlen_IntAl
    phys_unit="s"
    call write_kvt_string(fileunit,varname,kvt_value,&
                          max_value_length,error_flag,&
                          phys_unit=phys_unit)
    IF (error_flag .ne. no_error) goto 998

    !Model_Grid_Type
    varname="MODEL_GRID_TYPE"
    kvt_value=L2B_AMD_SPH%Model_Grid_Type
    max_value_length=maxlen_Model_Grid_Type
    call write_kvt_string(fileunit,varname,kvt_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    !Model_Resol_Par1
    varname="MODEL_RESOL_PAR1"
    kvt_value=L2B_AMD_SPH%Model_Resol_Par1
    max_value_length=maxlen_IntAs
    call write_kvt_string(fileunit,varname,kvt_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    !Model_Resol_Par2
    varname="MODEL_RESOL_PAR2"
    kvt_value=L2B_AMD_SPH%Model_Resol_Par2
    max_value_length=maxlen_IntAs
    call write_kvt_string(fileunit,varname,kvt_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998

    !Num_of_Model_Layers
    varname="NUM_OF_MODEL_LAYERS"
    kvt_value=L2B_AMD_SPH%Num_of_Model_Layers
    max_value_length=maxlen_IntAus
    call write_kvt_string(fileunit,varname,kvt_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998

    !Num_Records_in_DS1
    varname="NUM_RECORDS_IN_DS1"
    kvt_value=L2B_AMD_SPH%Num_Records_in_DS1
    max_value_length=maxlen_IntAl
    call write_kvt_string(fileunit,varname,kvt_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    !Num_Records_in_DS2
    varname="NUM_RECORDS_IN_DS2"
    kvt_value=L2B_AMD_SPH%Num_Records_in_DS2
    max_value_length=maxlen_IntAl
    call write_kvt_string(fileunit,varname,kvt_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    !Num_Avail_L1B_Obs
    varname="NUM_AVAIL_L1B_OBS"
    kvt_value=L2B_AMD_SPH%Num_Avail_L1B_Obs
    max_value_length=maxlen_IntAl
    call write_kvt_string(fileunit,varname,kvt_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    !Num_Missing_L1B_Obs
    varname="NUM_MISSING_L1B_OBS"
    kvt_value=L2B_AMD_SPH%Num_Missing_L1B_Obs
    max_value_length=maxlen_IntAl
    call write_kvt_string(fileunit,varname,kvt_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    !Num_Computed_Locations
    varname="NUM_COMPUTED_LOCATIONS"
    kvt_value=L2B_AMD_SPH%Num_Computed_Locations
    max_value_length=maxlen_IntAl
    call write_kvt_string(fileunit,varname,kvt_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Spare_2: this is a spare value without content
    max_value_length = 40
    call write_spare_kvt_string(fileunit,max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    !Num_Input_Files
    varname="NUM_INPUT_FILES"
    kvt_value=L2B_AMD_SPH%Num_Input_Files
    max_value_length=maxlen_IntAus
    call write_kvt_string(fileunit,varname,kvt_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998

    !Num_Files_Predict_Orbit
    varname="NUM_FILES_PREDICT_ORBIT"
    kvt_value=L2B_AMD_SPH%Num_Files_Predict_Orbit
    max_value_length=maxlen_IntAus
    call write_kvt_string(fileunit,varname,kvt_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Spare_3: this is a spare value without content
    max_value_length = 40
    call write_spare_kvt_string(fileunit,max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write GeoADS1_DSD
    call Write_DSD_to_KVT(L2B_AMD_SPH%GeoADS1_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write GeoADS2_DSD
    call Write_DSD_to_KVT(L2B_AMD_SPH%GeoADS2_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write MDS1_DSD
    call Write_DSD_to_KVT(L2B_AMD_SPH%MDS1_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write MDS2_DSD
    call Write_DSD_to_KVT(L2B_AMD_SPH%MDS2_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write Input_DSD(:)
    IF (associated(L2B_AMD_SPH%Input_DSD)) THEN
       DO p=1,size(L2B_AMD_SPH%Input_DSD)
          dsd_ptr => L2B_AMD_SPH%Input_DSD(p)
          call Write_DSD_to_KVT(dsd_ptr,fileunit,error_flag)
          IF (error_flag .ne. no_error) goto 998
       END DO
    END IF

    ! save end position
    !inquire(unit=fileunit,nextrec=endpos)
    call GetFilePointer(fileunit,endpos,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! calculate AMD SPH Size
    size_SPH_calc = int(endpos-begpos,IntAl)

    ! compare size with GetBytesize result
    IF (size_SPH_calc .ne. GetByteSize_AMD_SPH_KVT(L2B_AMD_SPH)) THEN
       call logmsg(log_error,"ERROR in Write_L2B_AMD_SPH_to_KVT: "//&
            "SPH size calculated by GetByteSize_AMD_SPH_KVT does not "//&
            "match actual nr of bytes written to file !!!")
       error_flag = error_programming
       return
    ENDIF

    !------------------------------
    ! done
    !------------------------------
    return

998 print *,"ABORTING subroutine Write_L2B_AMD_SPH_to_KVT"
    return

  end subroutine Write_L2B_AMD_SPH_to_KVT
    !  #]
  subroutine Read_AMD_SPH_KVT(SPH, fileunit, error_flag)
    !  #[ read the specific product header (KVT values) from file

    !
    ! compare with the file:
    ! L1bP_Draft_1/aeolus/common/PFR/src/PFR_LevelOneBRead.cc
    ! lines 340-620    

    TYPE(L2B_AMD_SPH_type), pointer     :: SPH
    !integer,                intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in)  :: fileunit
    integer,                intent(out) :: error_flag

    ! local variables
    character(len=max_str_len) :: exp_name
    character(len=max_str_len) :: kvt_value
    character(len=max_str_len) :: exp_phys_unit
    integer                    :: exp_val_length !, N_Meas_Max

    !------------------------------
    ! reading the SPH KVT elements
    !------------------------------

    error_flag = no_error
    IF (.not. associated(SPH)) THEN
       print *,"ERROR in Read_AMD_SPH_KVT():"
       print *,"The pointer to this SPH seems not associated !!"
       error_flag = error_programming
       return
    END IF

    ! read the specific product header descriptor
    exp_val_length = len(SPH%Sph_Descriptor)
    exp_name       = "SPH_DESCRIPTOR"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,expect_quotes=.true.)
    IF (error_flag .ne. no_error) return

!    call Fill_or_Compare_MPH_item(SPH%Sph_Descriptor, kvt_value, &
!         "SPH%Sph_Descriptor",do_CompareOnly, do_Compare)

    ! store the result
    SPH%Sph_Descriptor = kvt_value(1:maxlen_SPH_Descriptor)

    ! Spare_1: this is a spare value without content
    exp_val_length = 40
    call read_spare_kvt_string(fileunit,exp_val_length,error_flag)
    IF (error_flag .ne. no_error) return

    ! read the reference of the NWP suite that produced the met data
    exp_val_length = len(SPH%Ref_NWP_Suite)
    exp_name       = "REF_NWP_SUITE"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,expect_quotes=.true.)
    IF (error_flag .ne. no_error) return

!    call Fill_or_Compare_MPH_item(SPH%Ref_NWP_Suite, kvt_value, &
!         "SPH%Ref_NWP_Suite",do_CompareOnly, do_Compare)

    ! store the result
    SPH%Ref_NWP_Suite = kvt_value(1:maxlen_Ref_NWP_Suite)

    ! read the forecast initial date/time
    exp_val_length = len(SPH%Fcst_Initial_Time)
    exp_name       = "FCST_INITIAL_TIME"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,expect_quotes=.true.)
    IF (error_flag .ne. no_error) return

!    call Fill_or_Compare_MPH_item(SPH%Fcst_Initial_Time, kvt_value, &
!         "SPH%Fcst_Initial_Time",do_CompareOnly, do_Compare,&
!         CompareAsDate=.true.)

    ! store the result
    SPH%Fcst_Initial_Time = kvt_value(1:maxlen_DateTime_KVT)

    ! read the model timestep
    exp_val_length = len(SPH%Model_Timestep)
    exp_name       = "MODEL_TIMESTEP"
    exp_phys_unit  = "s"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.,&
         expected_phys_unit=exp_phys_unit)
    IF (error_flag .ne. no_error) return

!    call Fill_or_Compare_MPH_item(SPH%Model_Timestep, kvt_value, &
!         "SPH%Model_Timestep",do_CompareOnly, do_Compare,is_numerical=.true.)

    ! store the result
    SPH%Model_Timestep = kvt_value(1:maxlen_IntAl)

    ! read the model grid type
    exp_val_length = len(SPH%Model_Grid_Type)
    exp_name       = "MODEL_GRID_TYPE"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length) !,expect_quotes=.true.)
    IF (error_flag .ne. no_error) return

!    call Fill_or_Compare_MPH_item(SPH%Model_Grid_Type, kvt_value, &
!         "SPH%Model_Grid_Type",do_CompareOnly, do_Compare,is_numerical=.true.)

    ! store the result
    SPH%Model_Grid_Type = kvt_value(1:maxlen_Model_Grid_Type)

    ! read the model resolution parameter#1
    exp_val_length = len(SPH%Model_Resol_Par1)
    exp_name       = "MODEL_RESOL_PAR1"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

!    call Fill_or_Compare_MPH_item(SPH%Model_Resol_Par1, kvt_value, &
!         "SPH%Model_Resol_Par1",do_CompareOnly, do_Compare,is_numerical=.true.)

    ! store the result
    SPH%Model_Resol_Par1 = kvt_value(1:maxlen_IntAs)

    ! read the model resolution parameter#2
    exp_val_length = len(SPH%Model_Resol_Par2)
    exp_name       = "MODEL_RESOL_PAR2"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

!    call Fill_or_Compare_MPH_item(SPH%Model_Resol_Par2, kvt_value, &
!         "SPH%Model_Resol_Par2",do_CompareOnly, do_Compare,is_numerical=.true.)

    ! store the result
    SPH%Model_Resol_Par2 = kvt_value(1:maxlen_IntAs)

    ! read the number of model layers
    exp_val_length = len(SPH%Num_of_Model_Layers)
    exp_name       = "NUM_OF_MODEL_LAYERS"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

!    call Fill_or_Compare_MPH_item(SPH%Num_of_Model_Layers, kvt_value, &
!         "SPH%Num_of_Model_Layers",do_CompareOnly, do_Compare,is_numerical=.true.)

    ! store the result
    SPH%Num_of_Model_Layers = kvt_value(1:maxlen_IntAus)

    ! read the number of records in DS#1
    exp_val_length = len(SPH%Num_Records_in_DS1)
    exp_name       = "NUM_RECORDS_IN_DS1"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

!    call Fill_or_Compare_MPH_item(SPH%Num_Records_in_DS1, kvt_value, &
!         "SPH%Num_Recods_in_DS1",do_CompareOnly, do_Compare,is_numerical=.true.)

    ! store the result
    SPH%Num_Records_in_DS1 = kvt_value(1:maxlen_IntAl)

    ! read the number of records in DS#2
    exp_val_length = len(SPH%Num_Records_in_DS2)
    exp_name       = "NUM_RECORDS_IN_DS2"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

!    call Fill_or_Compare_MPH_item(SPH%Num_Records_in_DS2, kvt_value, &
!         "SPH%Num_Recods_in_DS2",do_CompareOnly, do_Compare,is_numerical=.true.)

    ! store the result
    SPH%Num_Records_in_DS2 = kvt_value(1:maxlen_IntAl)

    ! read the number of available L1B observations
    exp_val_length = len(SPH%Num_Avail_L1B_Obs)
    exp_name       = "NUM_AVAIL_L1B_OBS"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

!    call Fill_or_Compare_MPH_item(SPH%Num_Avail_L1B_Obs, kvt_value, &
!         "SPH%Num_Avail_L1B_Obs",do_CompareOnly, do_Compare,is_numerical=.true.)

    ! store the result
    SPH%Num_Avail_L1B_Obs = kvt_value(1:maxlen_IntAl)

    ! read the number of missing L1B observations
    exp_val_length = len(SPH%Num_Missing_L1B_Obs)
    exp_name       = "NUM_MISSING_L1B_OBS"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

!    call Fill_or_Compare_MPH_item(SPH%Num_Missing_L1B_Obs, kvt_value, &
!         "SPH%Num_Missing_L1B_Obs",do_CompareOnly, do_Compare,is_numerical=.true.)

    ! store the result
    SPH%Num_Missing_L1B_Obs = kvt_value(1:maxlen_IntAl)

    ! read the number of computed locations (from orbit predictions)
    exp_val_length = len(SPH%Num_Computed_Locations)
    exp_name       = "NUM_COMPUTED_LOCATIONS"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

!    call Fill_or_Compare_MPH_item(SPH%Num_Computed_Locations, kvt_value, &
!         "SPH%Num_Computed_Locations",do_CompareOnly, do_Compare,is_numerical=.true.)

    ! store the result
    SPH%Num_Computed_Locations = kvt_value(1:maxlen_IntAl)

    ! Spare_2: this is a spare value without content
    exp_val_length = 40
    call read_spare_kvt_string(fileunit,exp_val_length,error_flag)
    IF (error_flag .ne. no_error) return

    ! read the number of input files (L1B or Predicted Orbit)
    exp_val_length = len(SPH%Num_Input_Files)
    exp_name       = "NUM_INPUT_FILES"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

!    call Fill_or_Compare_MPH_item(SPH%Num_Input_Files, kvt_value, &
!         "SPH%Num_Input_Files",do_CompareOnly, do_Compare,is_numerical=.true.)

    ! store the result
    SPH%Num_Input_Files = kvt_value(1:maxlen_IntAus)

    ! read the number of predicted orbit files
    exp_val_length = len(SPH%Num_Files_Predict_Orbit)
    exp_name       = "NUM_FILES_PREDICT_ORBIT"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

!    call Fill_or_Compare_MPH_item(SPH%Num_Files_Predict_Orbit, kvt_value, &
!         "SPH%Num_Files_Predict_Orbit",do_CompareOnly, do_Compare,&
!         is_numerical=.true.)

    ! store the result
    SPH%Num_Files_Predict_Orbit = kvt_value(1:maxlen_IntAus)

    ! Spare_3: this is a spare kvt_value without content
    exp_val_length = 40
    call read_spare_kvt_string(fileunit,exp_val_length,error_flag)
    IF (error_flag .ne. no_error) return

!   DSDs are read elsewhere

    !------------------------------
    ! convert some selected strings to their numerical value
    !------------------------------

!    read(SPH%N_MAX, "(i11)") N_Meas_Max
!    SPH%N_Meas_Max = N_Meas_Max

    !------------------------------
    ! done
    !------------------------------

  end subroutine Read_AMD_SPH_KVT

    !  #]
  !---------------------------------
  function GetByteSize_AMD_SPH_KVT(SPH) result(KVT_bytesize)
    !  #[
    TYPE(L2B_AMD_SPH_type), pointer :: SPH          ! input
    integer(IntAl)                  :: KVT_bytesize ! result

    ! KVT sizes have size(key)+size(=)+size(value)+size(terminator)
    KVT_bytesize = &
         !     len(key)                len(=)  len(value)      len(unit)   len(terminator)
         !                                                  or len(quotes)
         int(len("Sph_Descriptor")         + 1 + maxlen_SPH_Descriptor + 2 + 1 + & ! 18+28=46
             40+1+& ! spare_1                                                      ! 41
             len("Ref_NWP_Suite")          + 1 + maxlen_Ref_NWP_Suite + 2  + 1 + & ! 17+20=37
             len("Fcst_Initial_Time")      + 1 + maxlen_DateTime_KVT + 2   + 1 + & ! 21+27=48
             len("Model_Timestep")         + 1 + maxlen_IntAl + len("<s>") + 1 + & ! 19+11=30
             len("Model_Grid_Type")        + 1 + maxlen_Model_Grid_Type    + 1 + & ! 17+2=19 !no quotes
             len("Model_Resol_Par1")       + 1 + maxlen_IntAs              + 1 + & ! 18+6=24
             len("Model_Resol_Par2")       + 1 + maxlen_IntAs              + 1 + & ! 18+6=24
             len("Num_of_Model_Layers")    + 1 + maxlen_IntAus             + 1 + & ! 21+6=27
             len("Num_Records_in_DS1")     + 1 + maxlen_IntAl              + 1 + & ! 20+11=31
             len("Num_Records_in_DS2")     + 1 + maxlen_IntAl              + 1 + & ! 20+11=31
             len("Num_Avail_L1B_Obs")      + 1 + maxlen_IntAl              + 1 + & ! 19+11=30
             len("Num_Missing_L1B_Obs")    + 1 + maxlen_IntAl              + 1 + & ! 21+11=32
             len("Num_Computed_Locations") + 1 + maxlen_IntAl              + 1 + & ! 24+11=35
             40+1+& ! spare_2                                                      ! 41
             len("Num_Input_Files")        + 1 + maxlen_IntAus             + 1 + & ! 17+6=23
             len("Num_Files_Predict_Orbit")+ 1 + maxlen_IntAus             + 1 + & ! 25+6=31
             40+1+& ! spare_3                                                      ! 41
             4*GetByteSize_DSD_KVT(),IntAl) ! the 4 attached AMD DSD's             ! 4*288=1152

    if (associated(SPH%Input_DSD)) then
       KVT_bytesize = KVT_bytesize + & ! the Num_Input_Files reference AMD DSD's
            int(size(SPH%Input_DSD) * GetByteSize_DSD_KVT(),IntAl)                 ! 10*288=2880
    end if

  end function GetByteSize_AMD_SPH_KVT
    !  #]  !---------------------------------
  !---------------------------------
end module L2B_AMD_SPH
