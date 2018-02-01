module AuxCal_SPH
  !  #[ Documentation
  !
  ! this module defines the Specific Product Header for the ee_cfi fileformat
  ! for the L2A/L2B processor AuxCal look-up table files
  ! The SPH format may differ for different file definitions, therefore
  ! we use a private definition for this filetype only
  !
  ! for a description, see L2A IODD, sec.4.2, table 35
  !
  ! Written by J. de Kloe
  !
  ! History:
  ! 04-Jul-2011  J. de Kloe   Initial version
  ! 07-Jul-2011  J. de Kloe   Correct case for a few field name definitions
  ! 04-Mar-2014  J. de Kloe   move to buffering file IO for binary files
  ! 19-Nov-2014  J. de Kloe   update to CAL IODD v2.5, dd. 6-Oct-2014
  !                           and implement needed workarounds
  ! 15-Jul-2016  J. de Kloe   Update to CAL IODD v3.3, dd. 30-Jun-2016
  ! 21-Nov-2016  J. de Kloe   fix dsd count in Copy_AuxCal_SPH_to_xml_tree
  ! 07-Dec-2016  J. de Kloe   add units in xml to some SPH items
  ! 11-Aug-2017  J. de Kloe   converted prints to logmsg calls
  !
  !  #] 
  !  #[ Modules used
  USE XML_module, only: xml_node_type, &
       max_str_len, xml_node_get_string, &
       check_length_xml_item, check_string_length, &
       xml_tree_set_string_node_value, xml_tree_add_child, &
       ee_vh_name, ee_sph_name, xml_add_SPH_item, &
       xml_tree_add_and_set_attribute, xml_tree_read_string_attribute
  USE EE_CFI_Datatypes, only: IntAl,  maxlen_IntAl,  SetIntAl, &
                              IntAus,  maxlen_IntAus,  SetIntAus, &
                              IntAul,  maxlen_IntAul,  SetIntAul, &
                              Remove_Plus_Sign
  USE DataSetDescriptor, only: DSD_type, Init_DSD, Print_DSD, &
                               Add_DSD_to_xml_SPH, Write_DSD_to_KVT, &
                               Get_DSD_from_xml_tree, GetByteSize_DSD_KVT, &
                               Read_DSD_from_KVT, AsciiWrite_DSD, &
                               maxlen_DS_Name, maxlen_DS_Type
  USE KVT_module, only: write_kvt_string, write_spare_kvt_string, &
                        read_kvt_string, read_spare_kvt_string, &
                        Compare_XML_to_KVT_item_Repl
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type, &
                            GetFilePointer
  ! support modules
  USE ErrorHandler, only: no_error, error_allocate, error_programming, &
                          error_reading_file, error_writing_file
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE Numerics, only: i8_
  USE Compiler_Features, only: newline
  USE LunManager, only: fileunit_stdout
  !  #]
  !  #[ Type definitions and parameters
  implicit none

  public

  character(len=maxlen_DS_Name) ,parameter :: AUXCAL_DS_Name_CAL_ADS=&
                                              "CAL_ADS"
  character(len=maxlen_DS_Name) ,parameter :: AUXCAL_DS_Name_PAR_ADS=&
                                              "PAR_ADS"
  character(len=maxlen_DS_Name) ,parameter :: AUXCAL_DS_Name_CSR_ADS=&
                                              "CSR_ADS"
  character(len=maxlen_DS_Name) ,parameter :: AUXCAL_DS_Name_MRC_ADS=&
                                              "MRC_ADS"
  character(len=maxlen_DS_Name) ,parameter :: AUXCAL_DS_Name_RRC_ADS=&
                                              "RRC_ADS"
  character(len=maxlen_DS_Name) ,parameter :: AUXCAL_DS_Name_MT1_ADS=&
                                              "MT1_ADS"
  character(len=maxlen_DS_Name) ,parameter :: AUXCAL_DS_Name_MT2_ADS=&
                                              "MT2_ADS"

  character(len=maxlen_DS_Type) ,parameter :: AUXCAL_DS_Type_CAL_ADS="A"
  character(len=maxlen_DS_Type) ,parameter :: AUXCAL_DS_Type_PAR_ADS="R"
  character(len=maxlen_DS_Type) ,parameter :: AUXCAL_DS_Type_CSR_ADS="R"
  character(len=maxlen_DS_Type) ,parameter :: AUXCAL_DS_Type_MRC_ADS="R"
  character(len=maxlen_DS_Type) ,parameter :: AUXCAL_DS_Type_RRC_ADS="R"
  character(len=maxlen_DS_Type) ,parameter :: AUXCAL_DS_Type_MT1_ADS="R"
  character(len=maxlen_DS_Type) ,parameter :: AUXCAL_DS_Type_MT2_ADS="R"

  integer, parameter :: maxlen_SPH_Descriptor   = 28
  integer, parameter :: maxlen_Ref_CAL_Suite    = 20

  ! activate a temporary workaround to allow reading files
  ! with formatting mistakes
  logical, parameter :: workaround_kvt_formatting=.false.

  TYPE AuxCal_SPH_type
     !  #[
     character(len=maxlen_SPH_Descriptor) :: SPH_Descriptor
     ! Spare 1
     character(len=maxlen_Ref_CAL_Suite)  :: Ref_CAL_Suite
     character(len=maxlen_IntAus)         :: Num_P  ! (typical value:   23)
     character(len=maxlen_IntAus)         :: Num_T  ! (typical value:  161)
     character(len=maxlen_IntAus)         :: Num_Fd ! (typical value:   61)
     character(len=maxlen_IntAus)         :: Num_FP ! (typical value: 1201)
     ! Spare 2
     character(len=maxlen_IntAus)         :: P_Min ! in [Pa]
     character(len=maxlen_IntAul)         :: P_Max ! in [Pa]
     character(len=maxlen_IntAus)         :: T_Min ! in [10^-2 K]
     character(len=maxlen_IntAus)         :: T_Max ! in [10^-2 K]
     character(len=maxlen_IntAl)          :: Fd_Min ! in [MHz]
     character(len=maxlen_IntAl)          :: Fd_Max ! in [MHz]
     ! Spare 3
     TYPE(DSD_type), pointer :: CAL_ADS_DSD ! attached dataset
     TYPE(DSD_type), pointer :: PAR_ADS_DSD ! reference dataset
     TYPE(DSD_type), pointer :: CSR_ADS_DSD ! reference dataset
     TYPE(DSD_type), pointer :: MRC_ADS_DSD ! reference dataset
     TYPE(DSD_type), pointer :: RRC_ADS_DSD ! reference dataset
     TYPE(DSD_type), pointer :: MT1_ADS_DSD ! reference dataset
     TYPE(DSD_type), pointer :: MT2_ADS_DSD ! reference dataset
     !
  END TYPE AuxCal_SPH_type
    !  #]

  !  #]
  !  #[ Module interface
  ! all is public for the moment, unless specified explicitely otherwise
  !  #]
contains
  !---------------------------------
  subroutine Init_AuxCal_SPH(AuxCal_SPH,error_flag)
    !  #[
    TYPE(AuxCal_SPH_type), pointer :: AuxCal_SPH
    integer, intent(out) :: error_flag
    
    error_flag = no_error
    IF (.not. associated(AuxCal_SPH)) THEN
       call logmsg(log_error, "ERROR in Init_AuxCal_SPH(): "//&
            "The pointer to this AuxCal_SPH seems not associated !!")
       error_flag = error_programming
       return
    END IF

    ! see the remark in MainProductHeader.F90 for the reason why I use
    ! the form x(:)=' ' to initialise the strings

    AuxCal_SPH%SPH_Descriptor(:) = ' '
    ! Spare 1
    AuxCal_SPH%Ref_CAL_Suite(:)  = ' '
    AuxCal_SPH%Num_P  = ' '
    AuxCal_SPH%Num_T  = ' '
    AuxCal_SPH%Num_Fd = ' '
    AuxCal_SPH%Num_FP = ' '
    ! Spare 2
    AuxCal_SPH%P_Min  = ' '
    AuxCal_SPH%P_Max  = ' '
    AuxCal_SPH%T_Min  = ' '
    AuxCal_SPH%T_Max  = ' '
    AuxCal_SPH%Fd_Min = ' '
    AuxCal_SPH%Fd_Max = ' '
    ! Spare 3
    nullify(AuxCal_SPH%CAL_ADS_DSD)
    nullify(AuxCal_SPH%PAR_ADS_DSD)
    nullify(AuxCal_SPH%CSR_ADS_DSD)
    nullify(AuxCal_SPH%MRC_ADS_DSD)
    nullify(AuxCal_SPH%RRC_ADS_DSD)
    nullify(AuxCal_SPH%MT1_ADS_DSD)
    nullify(AuxCal_SPH%MT2_ADS_DSD)

  end subroutine Init_AuxCal_SPH
    !  #]
  subroutine Print_AuxCal_SPH(AuxCal_SPH,prefix,error_flag)
    !  #[
    TYPE(AuxCal_SPH_type), pointer     :: AuxCal_SPH
    character(len=*),      intent(in)  :: prefix
    integer,               intent(out) :: error_flag

    call AsciiWrite_AuxCal_SPH(AuxCal_SPH,fileunit_stdout,prefix,&
                               error_flag)
    if (error_flag .ne. no_error) return

  end subroutine Print_AuxCal_SPH
    !  #]
  subroutine AsciiWrite_AuxCal_SPH(AuxCal_SPH,fileunit,prefix,error_flag)
    !  #[
    TYPE(AuxCal_SPH_type), pointer     :: AuxCal_SPH
    integer,               intent(in)  :: fileunit
    integer,               intent(out) :: error_flag
    character(len=*),      intent(in)  :: prefix

    ! local variable
    character(len=256) :: txt

    error_flag = no_error

    IF (.not. associated(AuxCal_SPH)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//"[seems not associated]"
       return
    END IF

    txt = AuxCal_SPH%SPH_Descriptor
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Sph_Descriptor      = "//trim(txt)

    ! Spare 1

    txt = AuxCal_SPH%Ref_CAL_Suite
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_CAL_Suite       = "//trim(txt)
    
    txt = AuxCal_SPH%Num_P
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_P               = "//trim(txt)
    
    txt = AuxCal_SPH%Num_T
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_T               = "//trim(txt)
    
    txt = AuxCal_SPH%Num_Fd
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Fd              = "//trim(txt)
    
    txt = AuxCal_SPH%Num_FP
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_FP              = "//trim(txt)
    
    ! Spare 2
    
    txt = AuxCal_SPH%P_Min
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%P_Min               = "//trim(txt)//" <Pa>"
    
    txt = AuxCal_SPH%P_Max
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%P_Max               = "//trim(txt)//" <Pa>"
    
    txt = AuxCal_SPH%T_Min
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%T_Min               = "//trim(txt)//" <10-2K>"

    txt = AuxCal_SPH%T_Max
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%T_Max               = "//trim(txt)//" <10-2K>"

    txt = AuxCal_SPH%Fd_Min ! Laser_Freq_Offset_Start
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Fd_Min              = "//trim(txt)//" <MHz>"

    txt = AuxCal_SPH%Fd_Max ! Laser_Freq_Offset_Stop
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Fd_Max              = "//trim(txt)//" <MHz>"

    ! Spare 3

    call AsciiWrite_DSD(AuxCal_SPH%CAL_ADS_DSD, fileunit, &
                        trim(prefix)//"%CAL_ADS_DSD", error_flag)
    if (error_flag .ne. no_error) return

    call AsciiWrite_DSD(AuxCal_SPH%PAR_ADS_DSD, fileunit, &
                        trim(prefix)//"%PAR_ADS_DSD", error_flag)
    if (error_flag .ne. no_error) return

    call AsciiWrite_DSD(AuxCal_SPH%CSR_ADS_DSD, fileunit, &
                        trim(prefix)//"%CSR_ADS_DSD", error_flag)
    if (error_flag .ne. no_error) return

    call AsciiWrite_DSD(AuxCal_SPH%MRC_ADS_DSD, fileunit, &
                        trim(prefix)//"%MRC_ADS_DSD", error_flag)
    if (error_flag .ne. no_error) return

    call AsciiWrite_DSD(AuxCal_SPH%RRC_ADS_DSD, fileunit, &
                        trim(prefix)//"%RRC_ADS_DSD", error_flag)
    if (error_flag .ne. no_error) return

    call AsciiWrite_DSD(AuxCal_SPH%MT1_ADS_DSD, fileunit, &
                        trim(prefix)//"%MT1_ADS_DSD", error_flag)
    if (error_flag .ne. no_error) return

    call AsciiWrite_DSD(AuxCal_SPH%MT2_ADS_DSD, fileunit, &
                        trim(prefix)//"%MT2_ADS_DSD", error_flag)
    if (error_flag .ne. no_error) return

    return

999 call logmsg(log_error,"error writing to ascii output file")
    error_flag = error_writing_file
    
    return

  end subroutine AsciiWrite_AuxCal_SPH
    !  #]
  subroutine Delete_AuxCal_SPH(AuxCal_SPH)
    !  #[
    TYPE(AuxCal_SPH_type), pointer :: AuxCal_SPH

    IF (associated(AuxCal_SPH%CAL_ADS_DSD)) &
         deallocate(AuxCal_SPH%CAL_ADS_DSD)

    IF (associated(AuxCal_SPH%PAR_ADS_DSD)) &
         deallocate(AuxCal_SPH%PAR_ADS_DSD)

    IF (associated(AuxCal_SPH%CSR_ADS_DSD)) &
         deallocate(AuxCal_SPH%CSR_ADS_DSD)

    IF (associated(AuxCal_SPH%MRC_ADS_DSD)) &
         deallocate(AuxCal_SPH%MRC_ADS_DSD)

    IF (associated(AuxCal_SPH%RRC_ADS_DSD)) &
         deallocate(AuxCal_SPH%RRC_ADS_DSD)

    IF (associated(AuxCal_SPH%MT1_ADS_DSD)) &
         deallocate(AuxCal_SPH%MT1_ADS_DSD)

    IF (associated(AuxCal_SPH%MT2_ADS_DSD)) &
         deallocate(AuxCal_SPH%MT2_ADS_DSD)

  end subroutine Delete_AuxCal_SPH
    !  #]
  subroutine Fill_AuxCal_SPH_items(AuxCal_SPH, error_flag, &
       SPH_Descriptor, Ref_CAL_Suite, Num_P, Num_T, Num_Fd, Num_FP,&
       P_Min, P_Max, T_Min, T_Max, Fd_Min, Fd_Max)
    !  #[
    ! Remark: the DSD structures are not yet filled inside this routine
    ! To get the needed sizes the GetByteSize functions are used,
    ! this is done in the WriteAuxCaldata module.
    ! If we would do it here, the SPH module would become dependant
    ! on the AuxCal_Datastructure module, which in turn is dependent on this
    ! SPH module, and this cyclic dependency cannot be properly compiled.

    TYPE(AuxCal_SPH_type), pointer  :: AuxCal_SPH     ! filled on output
    integer,            intent(out) :: error_flag     ! result
    character(len=*),   intent(in)  :: SPH_Descriptor
    character(len=*),   intent(in)  :: Ref_CAL_Suite
    integer(IntAus),    intent(in)  :: Num_P
    integer(IntAus),    intent(in)  :: Num_T
    integer(IntAus),    intent(in)  :: Num_Fd
    integer(IntAus),    intent(in)  :: Num_FP
    integer(IntAus),    intent(in)  :: P_Min
    integer(IntAul),    intent(in)  :: P_Max
    integer(IntAus),    intent(in)  :: T_Min
    integer(IntAus),    intent(in)  :: T_Max
    integer(IntAl),     intent(in)  :: Fd_Min ! Laser_Freq_Offset_Start
    integer(IntAl),     intent(in)  :: Fd_Max ! Laser_Freq_Offset_Stop

    error_flag = no_error
    IF (.not. associated(AuxCal_SPH)) THEN
       call logmsg(log_error, "ERROR in Fill_AuxCal_SPH_items(): "//&
            "The pointer to this AuxCal_SPH seems not associated !!")
       error_flag = error_programming
       return
    END IF

    call check_string_length(SPH_Descriptor,"Sph_Descriptor",&
                             maxlen_SPH_Descriptor,"Fill_AuxCal_SPH_items") 
    AuxCal_SPH%SPH_Descriptor = SPH_Descriptor

    call check_string_length(Ref_CAL_Suite,"Ref_CAL_Suite",&
                             maxlen_Ref_CAL_Suite,"Fill_AuxCal_SPH_items") 
    AuxCal_SPH%Ref_CAL_Suite = Ref_CAL_Suite

    call SetIntAus(Num_P,AuxCal_SPH%Num_P,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAus(Num_T,AuxCal_SPH%Num_T,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAus(Num_Fd,AuxCal_SPH%Num_Fd,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAus(Num_FP,AuxCal_SPH%Num_FP,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAus(P_Min,AuxCal_SPH%P_Min,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAul(P_Max,AuxCal_SPH%P_Max,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAus(T_Min,AuxCal_SPH%T_Min,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAus(T_Max,AuxCal_SPH%T_Max,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Fd_Min,AuxCal_SPH%Fd_Min,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Fd_Max,AuxCal_SPH%Fd_Max,error_flag)
    IF (error_flag .ne. no_error) return

    ! the DSDs are not filled in this subroutine
    
  end subroutine Fill_AuxCal_SPH_items
    !  #]
  subroutine Copy_AuxCal_SPH_to_xml_tree(AuxCal_SPH, path_in, xml_tree, &
                                         error_flag)
    !  #[
    TYPE(AuxCal_SPH_type), pointer    :: AuxCal_SPH ! input
    character(len=*),      intent(in) :: path_in    ! input
    TYPE(xml_node_type),   pointer    :: xml_tree   ! points to updated struct
    integer,               intent(out):: error_flag ! output

    ! local variables
    character(len=max_str_len) :: path
    character(len=max_str_len) :: path_dsd

    error_flag = no_error

    ! add the <Specific_Product_Header></Specific_Product_Header> tags
    path = trim(path_in)//"/"//ee_vh_name
    call xml_tree_add_child(xml_tree,path,ee_sph_name,error_flag)
    IF (error_flag .ne. no_error) return

    ! fill all items inside the AuxCal_SPH
    call xml_add_SPH_item(xml_tree, path_in,&
                          "Sph_Descriptor",AuxCal_SPH%SPH_Descriptor,error_flag)
    IF (error_flag .ne. no_error) return

    ! Spare_1
    call xml_add_SPH_item(xml_tree, path_in, "Spare_1",newline,error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Ref_CAL_Suite",&
                          AuxCal_SPH%Ref_CAL_Suite,error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_P",&
                          Remove_Plus_Sign(AuxCal_SPH%Num_P),error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_T",&
                          Remove_Plus_Sign(AuxCal_SPH%Num_T),error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Fd",&
                          Remove_Plus_Sign(AuxCal_SPH%Num_Fd),error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_FP",&
                          Remove_Plus_Sign(AuxCal_SPH%Num_FP),error_flag )
    IF (error_flag .ne. no_error) return

    ! Spare_2
    call xml_add_SPH_item(xml_tree, path_in, "Spare_2",newline,error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "P_Min",&
                          Remove_Plus_Sign(AuxCal_SPH%P_Min),error_flag, &
                          phys_unit="Pa")
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "P_Max",&
                          Remove_Plus_Sign(AuxCal_SPH%P_Max),error_flag, &
                          phys_unit="Pa")
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "T_Min",&
                          Remove_Plus_Sign(AuxCal_SPH%T_Min),error_flag, &
                          phys_unit="10-2K")
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "T_Max",&
                          Remove_Plus_Sign(AuxCal_SPH%T_Max),error_flag, &
                          phys_unit="10-2K")
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Fd_Min",&
                          Remove_Plus_Sign(AuxCal_SPH%Fd_Min),error_flag, &
                          phys_unit="MHz")
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Fd_Max",&
                          Remove_Plus_Sign(AuxCal_SPH%Fd_Max),error_flag, &
                          phys_unit="MHz" )
    IF (error_flag .ne. no_error) return

    ! Spare_3
    call xml_add_SPH_item(xml_tree, path_in, "Spare_3",newline,error_flag)
    IF (error_flag .ne. no_error) return

    ! add the <List_of_DSDs></List_of_DSDs> tags
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name
    call xml_tree_add_child(xml_tree,path,"List_of_Dsds",error_flag)
    IF (error_flag .ne. no_error) return

    path_dsd = trim(path)//"/List_of_Dsds"
    call xml_tree_add_and_set_attribute(xml_tree,path_dsd,"count","7",&
                                        error_flag)

    call Add_DSD_to_xml_SPH(xml_tree, path_in, AuxCal_SPH%CAL_ADS_DSD, 1, &
                            error_flag)
    IF (error_flag .ne. no_error) return
    
    call Add_DSD_to_xml_SPH(xml_tree, path_in, AuxCal_SPH%PAR_ADS_DSD, 2, &
                            error_flag)
    IF (error_flag .ne. no_error) return
    
    call Add_DSD_to_xml_SPH(xml_tree, path_in, AuxCal_SPH%CSR_ADS_DSD, 3, &
                            error_flag)
    IF (error_flag .ne. no_error) return
    
    call Add_DSD_to_xml_SPH(xml_tree, path_in, AuxCal_SPH%MRC_ADS_DSD, 4, &
                            error_flag)
    IF (error_flag .ne. no_error) return

    call Add_DSD_to_xml_SPH(xml_tree, path_in, AuxCal_SPH%RRC_ADS_DSD, 5, &
                            error_flag)
    IF (error_flag .ne. no_error) return

    call Add_DSD_to_xml_SPH(xml_tree, path_in, AuxCal_SPH%MT1_ADS_DSD, 6, &
                            error_flag)
    IF (error_flag .ne. no_error) return

    call Add_DSD_to_xml_SPH(xml_tree, path_in, AuxCal_SPH%MT2_ADS_DSD, 7, &
                            error_flag)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Copy_AuxCal_SPH_to_xml_tree
    !  #]
  subroutine Get_AuxCal_SPH_from_xml_tree(xml_tree, path_in, AuxCal_SPH, &
                                          error_flag)
    !  #[
    TYPE(xml_node_type),   pointer     :: xml_tree   ! input
    character(len=*),      intent(in)  :: path_in    ! input
    TYPE(AuxCal_SPH_type), pointer     :: AuxCal_SPH ! result
    integer,               intent(out) :: error_flag ! output

    ! local variables
    character(len=max_str_len) :: path
    character(len=max_str_len) :: text
    character(len=max_str_len) :: expected_unit, attr_value
    integer                    :: AllocStatus

    ! init
    error_flag = no_error

    IF (.not. associated(AuxCal_SPH)) THEN
       call logmsg(log_error, "ERROR in Get_AuxCal_SPH_from_xml_tree(): "//&
            "the pointer AuxCal_SPH seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error, "ERROR in Get_AuxCal_SPH_from_xml_tree(): "//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------------
    ! copying the AuxCal_SPH XML elements
    !------------------------------------

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//"/Sph_Descriptor"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AuxCal_SPH%SPH_Descriptor = &
         check_length_xml_item(text,path,maxlen_SPH_Descriptor,&
                               "Get_AuxCal_SPH_from_xml_tree")

    ! Spare_1: no need to read this one

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//"/Ref_CAL_Suite"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AuxCal_SPH%Ref_CAL_Suite = &
         check_length_xml_item(text,path,maxlen_Ref_CAL_Suite,&
                               "Get_AuxCal_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//"/Num_P"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AuxCal_SPH%Num_P = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_AuxCal_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//"/Num_T"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AuxCal_SPH%Num_T = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_AuxCal_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//"/Num_Fd"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AuxCal_SPH%Num_Fd = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_AuxCal_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//"/Num_FP"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AuxCal_SPH%Num_FP = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_AuxCal_SPH_from_xml_tree")

    ! Spare_2: no need to read this one

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//"/P_Min"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AuxCal_SPH%P_Min = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_AuxCal_SPH_from_xml_tree")

    call xml_tree_read_string_attribute(xml_tree,path,"unit",attr_value,&
                                        error_flag)
    IF (error_flag .ne. no_error) return
    expected_unit = 'Pa'
    if (trim(attr_value) .ne. trim(expected_unit)) then
       call logmsg(log_error,"ERROR in unit attribute for path:"//&
            trim(path)//" expected unit ["//trim(expected_unit)//&
            "] differs from actual unit ["//trim(attr_value)//"]")
       error_flag = error_reading_file
       return
    end if
    
    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//"/P_Max"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AuxCal_SPH%P_Max = &
         check_length_xml_item(text,path,maxlen_IntAul,&
                               "Get_AuxCal_SPH_from_xml_tree")

    call xml_tree_read_string_attribute(xml_tree,path,"unit",attr_value,&
                                        error_flag)
    IF (error_flag .ne. no_error) return
    expected_unit = 'Pa'
    if (trim(attr_value) .ne. trim(expected_unit)) then
       call logmsg(log_error,"ERROR in unit attribute for path:"//&
            trim(path)//" expected unit ["//trim(expected_unit)//&
            "] differs from actual unit ["//trim(attr_value)//"]")
       error_flag = error_reading_file
       return
    end if
    
    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//"/T_Min"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AuxCal_SPH%T_Min = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_AuxCal_SPH_from_xml_tree")

    call xml_tree_read_string_attribute(xml_tree,path,"unit",attr_value,&
                                        error_flag)
    IF (error_flag .ne. no_error) return
    expected_unit = '10-2K'
    if (trim(attr_value) .ne. trim(expected_unit)) then
       call logmsg(log_error,"ERROR in unit attribute for path:"//&
            trim(path)//" expected unit ["//trim(expected_unit)//&
            "] differs from actual unit ["//trim(attr_value)//"]")
       error_flag = error_reading_file
       return
    end if
    
    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//"/T_Max"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AuxCal_SPH%T_Max = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_AuxCal_SPH_from_xml_tree")

    call xml_tree_read_string_attribute(xml_tree,path,"unit",attr_value,&
                                        error_flag)
    IF (error_flag .ne. no_error) return
    expected_unit = '10-2K'
    if (trim(attr_value) .ne. trim(expected_unit)) then
       call logmsg(log_error,"ERROR in unit attribute for path:"//&
            trim(path)//" expected unit ["//trim(expected_unit)//&
            "] differs from actual unit ["//trim(attr_value)//"]")
       error_flag = error_reading_file
       return
    end if
    
    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//"/Fd_Min"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AuxCal_SPH%Fd_Min = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AuxCal_SPH_from_xml_tree")

    call xml_tree_read_string_attribute(xml_tree,path,"unit",attr_value,&
                                        error_flag)
    IF (error_flag .ne. no_error) return
    expected_unit = 'MHz'
    if (trim(attr_value) .ne. trim(expected_unit)) then
       call logmsg(log_error,"ERROR in unit attribute for path:"//&
            trim(path)//" expected unit ["//trim(expected_unit)//&
            "] differs from actual unit ["//trim(attr_value)//"]")
       error_flag = error_reading_file
       return
    end if
    
    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//"/Fd_Max"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    AuxCal_SPH%Fd_Max = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_AuxCal_SPH_from_xml_tree")

    call xml_tree_read_string_attribute(xml_tree,path,"unit",attr_value,&
                                        error_flag)
    IF (error_flag .ne. no_error) return
    expected_unit = 'MHz'
    if (trim(attr_value) .ne. trim(expected_unit)) then
       call logmsg(log_error,"ERROR in unit attribute for path:"//&
            trim(path)//" expected unit ["//trim(expected_unit)//&
            "] differs from actual unit ["//trim(attr_value)//"]")
       error_flag = error_reading_file
       return
    end if
    
    ! Spare_3: no need to read this one

    !  #[ load the CAL_ADS DSD
    allocate(AuxCal_SPH%CAL_ADS_DSD,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       error_flag = error_allocate
       return
    END IF

    call Init_DSD(AuxCal_SPH%CAL_ADS_DSD,error_flag)
    IF (error_flag .ne. no_error) return

    ! get the CAL_ADS_DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree, path_in, AuxCal_SPH%CAL_ADS_DSD, 1, &
                               AuxCal_DS_Name_CAL_ADS, &
                               AuxCal_DS_Type_CAL_ADS, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ load the PAR_ADS DSD
    allocate(AuxCal_SPH%PAR_ADS_DSD,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       error_flag = error_allocate
       return
    END IF

    call Init_DSD(AuxCal_SPH%PAR_ADS_DSD,error_flag)
    IF (error_flag .ne. no_error) return

    ! get the PAR_ADS_DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree, path_in, AuxCal_SPH%PAR_ADS_DSD, 2, &
                               AuxCal_DS_Name_PAR_ADS, &
                               AuxCal_DS_Type_PAR_ADS, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ load the CSR_ADS DSD
    allocate(AuxCal_SPH%CSR_ADS_DSD,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       error_flag = error_allocate
       return
    END IF

    call Init_DSD(AuxCal_SPH%CSR_ADS_DSD,error_flag)
    IF (error_flag .ne. no_error) return

    ! get the CSR_ADS_DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree, path_in, AuxCal_SPH%CSR_ADS_DSD, 3, &
                               AuxCal_DS_Name_CSR_ADS, &
                               AuxCal_DS_Type_CSR_ADS, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ load the MRC_ADS DSD
    allocate(AuxCal_SPH%MRC_ADS_DSD,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       error_flag = error_allocate
       return
    END IF

    call Init_DSD(AuxCal_SPH%MRC_ADS_DSD,error_flag)
    IF (error_flag .ne. no_error) return

    ! get the MRC_ADS_DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree, path_in, AuxCal_SPH%MRC_ADS_DSD, 4, &
                               AuxCal_DS_Name_MRC_ADS, &
                               AuxCal_DS_Type_MRC_ADS, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ load the RRC_ADS DSD
    allocate(AuxCal_SPH%RRC_ADS_DSD,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       error_flag = error_allocate
       return
    END IF

    call Init_DSD(AuxCal_SPH%RRC_ADS_DSD,error_flag)
    IF (error_flag .ne. no_error) return

    ! get the RRC_ADS_DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree, path_in, AuxCal_SPH%RRC_ADS_DSD, 5, &
                               AuxCal_DS_Name_RRC_ADS, &
                               AuxCal_DS_Type_RRC_ADS, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ load the MT1_ADS DSD
    allocate(AuxCal_SPH%MT1_ADS_DSD,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       error_flag = error_allocate
       return
    END IF

    call Init_DSD(AuxCal_SPH%MT1_ADS_DSD,error_flag)
    IF (error_flag .ne. no_error) return

    ! get the MT1_ADS_DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree, path_in, AuxCal_SPH%MT1_ADS_DSD, 6, &
                               AuxCal_DS_Name_MT1_ADS, &
                               AuxCal_DS_Type_MT1_ADS, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ load the MT2_ADS DSD
    allocate(AuxCal_SPH%MT2_ADS_DSD,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       error_flag = error_allocate
       return
    END IF

    call Init_DSD(AuxCal_SPH%MT2_ADS_DSD,error_flag)
    IF (error_flag .ne. no_error) return

    ! get the MT2_ADS_DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree, path_in, AuxCal_SPH%MT2_ADS_DSD, 7, &
                               AuxCal_DS_Name_MT2_ADS, &
                               AuxCal_DS_Type_MT2_ADS, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]

  end subroutine Get_AuxCal_SPH_from_xml_tree
    !  #]
  !---------------------------------
  subroutine Write_AuxCal_SPH_to_KVT(AuxCal_SPH, fileunit, error_flag)
    !  #[
    ! Writes the AuxCal Specific Product Header (KVT values).

    TYPE(AuxCal_SPH_type), pointer     :: AuxCal_SPH
    !integer,               intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in)  :: fileunit
    integer,               intent(out) :: error_flag

    ! local variables
    character(len=64) :: varname
    character(len=64) :: kvt_value
    character(len=64) :: phys_unit
    integer           :: max_value_length
    integer(i8_)      :: filepos_end,filepos_start
    integer           :: nbytes_written, nbytes_expected
    character(len=30) :: filepos_txt
    character(len=30) :: txt_nbytes_written, txt_nbytes_expected

    !---------------------------------
    ! Writing the AuxCal SPH KVT elements
    !---------------------------------

    error_flag = no_error
    IF (.not. associated(AuxCal_SPH)) THEN
       call logmsg(log_error, "ERROR in Write_AuxCal_SPH_to_KVT(): "//&
            "The pointer to this AuxCal_SPH seems not associated !!")
       error_flag = error_programming
       return
    END IF

    ! as double check, compare the number of bytes written
    ! to what was expected from the GetByteSize_AuxCal_SPH_KVT() function
    ! so store the filepointer before we write anything
    !inquire(unit=fileunit,nextrec=filepos_start)
    call GetFilePointer(fileunit,filepos_start,error_flag)
    IF (error_flag .ne. no_error) goto 998

    write(filepos_txt,*,err=999) filepos_start
    call logmsg(log_debug,"in Write_AuxCal_SPH_to_KVT: "//&
         "filepos_start = "//trim(adjustl(filepos_txt)))

    ! SPH_Descriptor 
    varname          = "SPH_DESCRIPTOR"
    kvt_value        = AuxCal_SPH%SPH_Descriptor
    max_value_length = maxlen_SPH_Descriptor
    call write_kvt_string(fileunit,varname,kvt_value,max_value_length,&
                          error_flag,use_quotes=.true.)
    IF (error_flag .ne. no_error) goto 998
   
    ! Spare_1: this is a spare value without content
    max_value_length = 40
    call write_spare_kvt_string(fileunit,max_value_length,error_flag)
    IF (error_flag .ne. no_error) return

    ! Ref_AuxCal_Suite
    varname          = "REF_CAL_SUITE"
    kvt_value        = AuxCal_SPH%Ref_CAL_Suite
    max_value_length = maxlen_Ref_CAL_Suite
    call write_kvt_string(fileunit,varname,kvt_value,max_value_length,&
                          error_flag, use_quotes=.true.)
    IF (error_flag .ne. no_error) goto 998

    varname          = "NUM_P"
    kvt_value        = AuxCal_SPH%Num_P
    max_value_length = maxlen_IntAus
    call write_kvt_string(fileunit,varname,kvt_value,max_value_length,&
                          error_flag)
    IF (error_flag .ne. no_error) goto 998

    varname          = "NUM_T"
    kvt_value        = AuxCal_SPH%Num_T
    max_value_length = maxlen_IntAus
    call write_kvt_string(fileunit,varname,kvt_value,max_value_length,&
                          error_flag)
    IF (error_flag .ne. no_error) goto 998

    varname          = "NUM_FD"
    kvt_value        = AuxCal_SPH%Num_Fd
    max_value_length = maxlen_IntAus
    call write_kvt_string(fileunit,varname,kvt_value,max_value_length,&
                          error_flag)
    IF (error_flag .ne. no_error) goto 998

    varname          = "NUM_FP"
    kvt_value        = AuxCal_SPH%Num_FP
    max_value_length = maxlen_IntAus
    call write_kvt_string(fileunit,varname,kvt_value,max_value_length,&
                          error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Spare_2: this is a spare value without content
    max_value_length = 40
    call write_spare_kvt_string(fileunit,max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998

    varname          = "P_MIN"
    kvt_value        = AuxCal_SPH%P_Min
    phys_unit        = "Pa"
    max_value_length = maxlen_IntAus
    call write_kvt_string(fileunit,varname,kvt_value,max_value_length,&
                          error_flag, phys_unit=phys_unit)
    IF (error_flag .ne. no_error) goto 998

    varname          = "P_MAX"
    kvt_value        = AuxCal_SPH%P_Max
    phys_unit        = "Pa"
    max_value_length = 6 ! maxlen_IntAul
    call write_kvt_string(fileunit,varname,kvt_value,max_value_length,&
                          error_flag, phys_unit=phys_unit)
    IF (error_flag .ne. no_error) goto 998

    varname          = "T_MIN"
    kvt_value        = AuxCal_SPH%T_Min
    phys_unit        = "10-2K"
    max_value_length = maxlen_IntAus
    call write_kvt_string(fileunit,varname,kvt_value,max_value_length,&
                          error_flag, phys_unit=phys_unit)
    IF (error_flag .ne. no_error) goto 998

    varname          = "T_MAX"
    kvt_value        = AuxCal_SPH%T_Max
    phys_unit        = "10-2K"
    max_value_length = maxlen_IntAus
    call write_kvt_string(fileunit,varname,kvt_value,max_value_length,&
                          error_flag, phys_unit=phys_unit)
    IF (error_flag .ne. no_error) goto 998

    !
    varname          = "FD_MIN"
    kvt_value        = AuxCal_SPH%Fd_Min ! Laser_Freq_Offset_Start
    phys_unit        = "MHz"
    max_value_length = maxlen_IntAl
    call write_kvt_string(fileunit,varname,kvt_value,max_value_length,&
                          error_flag, phys_unit=phys_unit)
    IF (error_flag .ne. no_error) goto 998

    varname          = "FD_MAX"
    kvt_value        = AuxCal_SPH%Fd_Max ! Laser_Freq_Offset_Stop
    phys_unit        = "MHz"
    max_value_length = maxlen_IntAl
    call write_kvt_string(fileunit,varname,kvt_value,max_value_length,&
                          error_flag, phys_unit=phys_unit)
    IF (error_flag .ne. no_error) goto 998

    ! Spare_3: this is a spare value without content
    max_value_length = 40
    call write_spare_kvt_string(fileunit,max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write CAL_ADS_DSD
    call Write_DSD_to_KVT(AuxCal_SPH%CAL_ADS_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write PAR_ADS_DSD
    call Write_DSD_to_KVT(AuxCal_SPH%PAR_ADS_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write CSR_ADS_DSD
    call Write_DSD_to_KVT(AuxCal_SPH%CSR_ADS_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write MRC_ADS_DSD
    call Write_DSD_to_KVT(AuxCal_SPH%MRC_ADS_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write RRC_ADS_DSD
    call Write_DSD_to_KVT(AuxCal_SPH%RRC_ADS_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write MT1_ADS_DSD
    call Write_DSD_to_KVT(AuxCal_SPH%MT1_ADS_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write MT2_ADS_DSD
    call Write_DSD_to_KVT(AuxCal_SPH%MT2_ADS_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! as double check, compare the number of bytes written
    ! to what was expected from the GetByteSize_AuxCal_SPH_KVT() function
    !inquire(unit=fileunit,nextrec=filepos_end)
    call GetFilePointer(fileunit,filepos_end,error_flag)
    IF (error_flag .ne. no_error) goto 998

    write(filepos_txt,*,err=999) filepos_end
    call logmsg(log_debug,"in Write_AuxCal_SPH_to_KVT: "//&
         "filepos_end = "//trim(adjustl(filepos_txt)))

    nbytes_written  = int(filepos_end-filepos_start)
    nbytes_expected = GetByteSize_AuxCal_SPH_KVT()

    IF (nbytes_written .ne. nbytes_expected) THEN
       write(txt_nbytes_written,*,err=980) nbytes_written
       write(txt_nbytes_expected,*,err=981) nbytes_expected
       call logmsg(log_error,"ERROR in Write_AuxCal_SPH_to_KVT():"//&
            " nbytes_written  = "//trim(txt_nbytes_written)//&
            " nbytes_expected = "//trim(txt_nbytes_expected)//&
            " something went wrong when writing the AuxCal_SPH to the KVT"//&
            " part of the binary file, probably a programming error ...")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! done
    !------------------------------
    return
    
980 call logmsg(log_error,"ERROR in Write_AuxCal_SPH_to_KVT: "//&
                "could not convert nbytes_written into a string")
    error_flag = error_writing_file
    return

981 call logmsg(log_error,"ERROR in Write_AuxCal_SPH_to_KVT: "//&
                "could not convert nbytes_expected into a string")
    error_flag = error_writing_file
    return

998 call logmsg(log_error, "ABORTING subroutine Write_AuxCal_SPH_to_KVT")
    return

999 call logmsg(log_error, &
                "could nog convert filepos_start or filepos_end to a string")
    error_flag = error_programming
    return

  end subroutine Write_AuxCal_SPH_to_KVT
    !  #]
  subroutine Read_AuxCal_SPH_from_KVT(AuxCal_SPH, fileunit, error_flag, &
                                      Compare, WarnOnly)
    !  #[
    ! Reads the AuxCal Specific Product Header (KVT values).

    ! if Compare=.true. then
    ! assume the values are already read from the XML file
    ! so read and compare them, and then replace the ones in memory by
    ! those read, because those read are in KVT format, which is the
    ! convention of choice.

    TYPE(AuxCal_SPH_type), pointer     :: AuxCal_SPH
    !integer,               intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in)  :: fileunit
    integer,               intent(out) :: error_flag
    ! optional input
    logical, optional,     intent(in)  :: Compare
    logical, optional,     intent(in)  :: WarnOnly

    ! local variables
    character(len=max_str_len) :: exp_name
    character(len=max_str_len) :: kvt_value
    character(len=max_str_len) :: exp_phys_unit
    integer                    :: exp_val_length
    integer                    :: AllocStatus
    logical                    :: do_Compare

    !---------------------------------
    ! Reading the AuxCal SPH KVT elements
    !---------------------------------

    error_flag = no_error
    IF (.not. associated(AuxCal_SPH)) THEN
       call logmsg(log_error, "ERROR in Read_AuxCal_SPH_from_KVT(): "//&
            "The pointer to this AuxCal_SPH seems not associated !!")
       error_flag = error_programming
       return
    END IF

    do_Compare = .false.
    IF (present(Compare)) do_Compare = Compare

    IF (do_Compare) THEN
       call logmsg(log_info, "Read_AuxCal_SPH_from_KVT: "//&
            "reading and comparing AuxCal SPH-KVT items "//&
            "with the XML items in memory")
    ELSE
       call logmsg(log_info, "Read_AuxCal_MPH_from_KVT: "//&
            "reading AuxCal SPH-KVT items")
    END IF

    ! read the SPH_Descriptor 
    exp_val_length = len(AuxCal_SPH%SPH_Descriptor)
    exp_name       = "SPH_DESCRIPTOR"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,expect_quotes=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(AuxCal_SPH%SPH_Descriptor,kvt_value,&
                                    "AuxCal_SPH%Sph_Descriptor",error_flag,&
                                    WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       AuxCal_SPH%SPH_Descriptor = kvt_value(1:maxlen_SPH_Descriptor)
    END IF

    ! Spare_1: this is a spare value without content
    exp_val_length = 40
    call read_spare_kvt_string(fileunit,exp_val_length,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! read the Ref_CAL_Suite
    exp_val_length = len(AuxCal_SPH%Ref_CAL_Suite)
    exp_name       = "REF_CAL_SUITE"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,expect_quotes=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(AuxCal_SPH%Ref_CAL_Suite, &
                                    kvt_value, &
                                    "AuxCal_SPH%Ref_CAL_Suite",error_flag,&
                                    WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       AuxCal_SPH%Ref_CAL_Suite = kvt_value(1:maxlen_Ref_CAL_Suite)
    END IF

    ! read the Num_P
    exp_val_length = len(AuxCal_SPH%Num_P)
    exp_name       = "NUM_P"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(AuxCal_SPH%Num_P, kvt_value, &
            "AuxCal_SPH%Num_P",error_flag,CompareAsInteger=.true.,&
            WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       AuxCal_SPH%Num_P = kvt_value(1:maxlen_IntAus)
    END IF

    ! read the Num_T
    exp_val_length = len(AuxCal_SPH%Num_T)
    exp_name       = "NUM_T"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(AuxCal_SPH%Num_T, kvt_value, &
            "AuxCal_SPH%Num_T",error_flag,CompareAsInteger=.true.,&
            WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       AuxCal_SPH%Num_T = kvt_value(1:maxlen_IntAus)
    END IF

    ! read the Num_Fd
    exp_val_length = len(AuxCal_SPH%Num_Fd)
    exp_name       = "NUM_FD"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(AuxCal_SPH%Num_Fd, kvt_value, &
            "AuxCal_SPH%Num_Fd",error_flag,CompareAsInteger=.true.,&
            WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       AuxCal_SPH%Num_Fd = kvt_value(1:maxlen_IntAus)
    END IF

    ! read the Num_FP
    exp_val_length = len(AuxCal_SPH%Num_FP)
    exp_name       = "NUM_FP"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(AuxCal_SPH%Num_FP, kvt_value, &
            "AuxCal_SPH%Num_FP",error_flag,CompareAsInteger=.true.,&
            WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       AuxCal_SPH%Num_FP = kvt_value(1:maxlen_IntAus)
    END IF

    ! Spare_2: this is a spare value without content
    exp_val_length = 40
    call read_spare_kvt_string(fileunit,exp_val_length,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! read the P_Min
    exp_val_length = len(AuxCal_SPH%P_Min)
    exp_name       = "P_MIN"
    exp_phys_unit  = "Pa"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,&
         expected_phys_unit=exp_phys_unit, is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(AuxCal_SPH%P_Min, kvt_value, &
            "AuxCal_SPH%P_Min",error_flag,CompareAsInteger=.true.,&
            WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       AuxCal_SPH%P_Min = kvt_value(1:maxlen_IntAus)
    END IF

    ! read the P_Max
    exp_val_length = 6 ! len(AuxCal_SPH%P_Max)
    exp_name       = "P_MAX"
    exp_phys_unit  = "Pa"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,&
         expected_phys_unit=exp_phys_unit, is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(AuxCal_SPH%P_Max, kvt_value, &
            "AuxCal_SPH%P_Max",error_flag,CompareAsInteger=.true.,&
            WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       AuxCal_SPH%P_Max = kvt_value(1:maxlen_IntAul)
    END IF

    ! read the T_Min
    exp_val_length = len(AuxCal_SPH%T_Min)
    exp_name       = "T_MIN"
    exp_phys_unit  = "10-2K"

if (workaround_kvt_formatting) then
   call logmsg(log_warn,"WARNING in Read_AuxCal_SPH_from_KVT: "//&
        "AuxCal_SPH%T_Min has type IntAul and should have a length of 6. "//&
        "Using a length of 5 for now as workaround...")
   exp_val_length = 5
end if

    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,&
         expected_phys_unit=exp_phys_unit, is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(AuxCal_SPH%T_Min, kvt_value, &
            "AuxCal_SPH%T_Min",error_flag,CompareAsInteger=.true.,&
            WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       AuxCal_SPH%T_Min = kvt_value(1:maxlen_IntAus)
    END IF

    ! read the T_Max
    exp_val_length = len(AuxCal_SPH%T_Max)
    exp_name       = "T_MAX"
    exp_phys_unit  = "10-2K"

if (workaround_kvt_formatting) then
   call logmsg(log_warn,"WARNING in Read_AuxCal_SPH_from_KVT: "//&
        "AuxCal_SPH%T_Max has type IntAul and should have a length of 6. "//&
        "Using a length of 5 for now as workaround...")
   exp_val_length = 5
end if

    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,&
         expected_phys_unit=exp_phys_unit, is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(AuxCal_SPH%T_Max, kvt_value, &
            "AuxCal_SPH%T_Max",error_flag,CompareAsInteger=.true.,&
            WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       AuxCal_SPH%T_Max = kvt_value(1:maxlen_IntAus)
    END IF

    !
    ! read the Fd_Min ! Laser_Freq_Offset_Start
    exp_val_length = len(AuxCal_SPH%Fd_Min)
    exp_name       = "FD_MIN"
    exp_phys_unit  = "MHz"

if (workaround_kvt_formatting) then
   call logmsg(log_warn,"WARNING in Read_AuxCal_SPH_from_KVT: "//&
        "AuxCal_SPH%FD_Min has type IntAl and should have a length of 11. "//&
        "Using a length of 4 for now as workaround...")
   exp_val_length = 4
end if

    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,&
         expected_phys_unit=exp_phys_unit, is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(AuxCal_SPH%Fd_Min, kvt_value, &
                               "AuxCal_SPH%Fd_Min",&
                               error_flag,CompareAsReal=.true.,&
                               WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       AuxCal_SPH%Fd_Min = kvt_value(1:maxlen_IntAl)
    END IF

    ! read the Fd_Max ! Laser_Freq_Offset_Stop
    exp_val_length = len(AuxCal_SPH%Fd_Max)
    exp_name       = "FD_MAX"
    exp_phys_unit  = "MHz"

if (workaround_kvt_formatting) then
   call logmsg(log_warn,"WARNING in Read_AuxCal_SPH_from_KVT: "//&
        "AuxCal_SPH%FD_Max has type IntAl and should have a length of 11. "//&
        "Using a length of 4 for now as workaround...")
   exp_val_length = 4
end if

    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,&
         expected_phys_unit=exp_phys_unit, is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(AuxCal_SPH%Fd_Max, kvt_value, &
                               "AuxCal_SPH%Fd_Max",&
                               error_flag,CompareAsReal=.true.,&
                               WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       AuxCal_SPH%Fd_Max = kvt_value(1:maxlen_IntAl)
    END IF

    ! Spare_3: this is a spare value without content
    exp_val_length = 40
    call read_spare_kvt_string(fileunit,exp_val_length,error_flag)
    IF (error_flag .ne. no_error) goto 998

    !  #[ read CAL_ADS DSD
    IF (.not. associated(AuxCal_SPH%CAL_ADS_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(AuxCal_SPH%CAL_ADS_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error, &
               "Allocation failure in subroutine Read_AuxCal_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(AuxCal_SPH%CAL_ADS_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the CAL_ADS_DSD without comparing
       call Read_DSD_from_KVT(AuxCal_SPH%CAL_ADS_DSD,fileunit,&
                              AuxCal_DS_Name_CAL_ADS, &
                              AuxCal_DS_Type_CAL_ADS, &
                              error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the CAL_ADS_DSD and compare if needed
       call Read_DSD_from_KVT(AuxCal_SPH%CAL_ADS_DSD,fileunit,&
                              AuxCal_DS_Name_CAL_ADS, &
                              AuxCal_DS_Type_CAL_ADS, &
                              error_flag,&
                              Compare=Compare,WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read PAR_ADS DSD
    IF (.not. associated(AuxCal_SPH%PAR_ADS_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(AuxCal_SPH%PAR_ADS_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error, &
               "Allocation failure in subroutine Read_AuxCal_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(AuxCal_SPH%PAR_ADS_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the PAR_ADS_DSD without comparing
       call Read_DSD_from_KVT(AuxCal_SPH%PAR_ADS_DSD,fileunit,&
                              AuxCal_DS_Name_PAR_ADS, &
                              AuxCal_DS_Type_PAR_ADS, &
                              error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the PAR_ADS_DSD and compare if needed
       call Read_DSD_from_KVT(AuxCal_SPH%PAR_ADS_DSD,fileunit,&
                              AuxCal_DS_Name_PAR_ADS, &
                              AuxCal_DS_Type_PAR_ADS, &
                              error_flag,&
                              Compare=Compare,WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read CSR_ADS DSD
    IF (.not. associated(AuxCal_SPH%CSR_ADS_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(AuxCal_SPH%CSR_ADS_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error, &
               "Allocation failure in subroutine Read_AuxCal_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(AuxCal_SPH%CSR_ADS_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the CSR_ADS_DSD without comparing
       call Read_DSD_from_KVT(AuxCal_SPH%CSR_ADS_DSD,fileunit,&
                              AuxCal_DS_Name_CSR_ADS, &
                              AuxCal_DS_Type_CSR_ADS, &
                              error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the CSR_ADS_DSD and compare if needed
       call Read_DSD_from_KVT(AuxCal_SPH%CSR_ADS_DSD,fileunit,&
                              AuxCal_DS_Name_CSR_ADS, &
                              AuxCal_DS_Type_CSR_ADS, &
                              error_flag,&
                              Compare=Compare,WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read MRC_ADS DSD
    IF (.not. associated(AuxCal_SPH%MRC_ADS_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(AuxCal_SPH%MRC_ADS_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error, &
               "Allocation failure in subroutine Read_AuxCal_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(AuxCal_SPH%MRC_ADS_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the CAL_MRC_DSD without comparing
       call Read_DSD_from_KVT(AuxCal_SPH%MRC_ADS_DSD,fileunit,&
                              AuxCal_DS_Name_MRC_ADS, &
                              AuxCal_DS_Type_MRC_ADS, &
                              error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the MRC_ADS_DSD and compare if needed
       call Read_DSD_from_KVT(AuxCal_SPH%MRC_ADS_DSD,fileunit,&
                              AuxCal_DS_Name_MRC_ADS, &
                              AuxCal_DS_Type_MRC_ADS, &
                              error_flag,&
                              Compare=Compare,WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read RRC_ADS DSD
    IF (.not. associated(AuxCal_SPH%RRC_ADS_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(AuxCal_SPH%RRC_ADS_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error, &
               "Allocation failure in subroutine Read_AuxCal_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(AuxCal_SPH%RRC_ADS_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the RRC_ADS_DSD without comparing
       call Read_DSD_from_KVT(AuxCal_SPH%RRC_ADS_DSD,fileunit,&
                              AuxCal_DS_Name_RRC_ADS, &
                              AuxCal_DS_Type_RRC_ADS, &
                              error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the RRC_ADS_DSD and compare if needed
       call Read_DSD_from_KVT(AuxCal_SPH%RRC_ADS_DSD,fileunit,&
                              AuxCal_DS_Name_RRC_ADS, &
                              AuxCal_DS_Type_RRC_ADS, &
                              error_flag,&
                              Compare=Compare,WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read MT1_ADS DSD
    IF (.not. associated(AuxCal_SPH%MT1_ADS_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(AuxCal_SPH%MT1_ADS_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error, &
               "Allocation failure in subroutine Read_AuxCal_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(AuxCal_SPH%MT1_ADS_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the CAL_MT1_DSD without comparing
       call Read_DSD_from_KVT(AuxCal_SPH%MT1_ADS_DSD,fileunit,&
                              AuxCal_DS_Name_MT1_ADS, &
                              AuxCal_DS_Type_MT1_ADS, &
                              error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the MT1_ADS_DSD and compare if needed
       call Read_DSD_from_KVT(AuxCal_SPH%MT1_ADS_DSD,fileunit,&
                              AuxCal_DS_Name_MT1_ADS, &
                              AuxCal_DS_Type_MT1_ADS, &
                              error_flag,&
                              Compare=Compare,WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read MT2_ADS DSD
    IF (.not. associated(AuxCal_SPH%MT2_ADS_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(AuxCal_SPH%MT2_ADS_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error, &
               "Allocation failure in subroutine Read_AuxCal_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(AuxCal_SPH%MT2_ADS_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the CAL_MT2_DSD without comparing
       call Read_DSD_from_KVT(AuxCal_SPH%MT2_ADS_DSD,fileunit,&
                              AuxCal_DS_Name_MT2_ADS, &
                              AuxCal_DS_Type_MT2_ADS, &
                              error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the MT2_ADS_DSD and compare if needed
       call Read_DSD_from_KVT(AuxCal_SPH%MT2_ADS_DSD,fileunit,&
                              AuxCal_DS_Name_MT2_ADS, &
                              AuxCal_DS_Type_MT2_ADS, &
                              error_flag,&
                              Compare=Compare,WarnOnly=WarnOnly)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]

    !------------------------------
    ! done
    !------------------------------
    return

998 call logmsg(log_error, "ABORTING subroutine Read_AuxCal_SPH_from_KVT")
    return

  end subroutine Read_AuxCal_SPH_from_KVT
    !  #]
  !---------------------------------
  function GetByteSize_AuxCal_SPH_KVT() result(KVT_bytesize)
    !  #[
    integer(IntAl) :: KVT_bytesize
    
    ! KVT sizes have size(key)+size(=)+size(value)+size(terminator)
    KVT_bytesize = &
         !     len(key)          len(=)  len(value)     len(unit)   len(terminator)
         !                                           or len(quotes)
         int(len("Sph_Descriptor") + 1 + maxlen_SPH_Descriptor + 2      + 1 + &
             40+1+& ! spare_1
             len("Ref_CAL_Suite")  + 1 + maxlen_Ref_CAL_Suite  + 2      + 1 + &
             len("Num_P")          + 1 + maxlen_IntAus                  + 1 + &
             len("Num_T")          + 1 + maxlen_IntAus                  + 1 + &
             len("Num_Fd")         + 1 + maxlen_IntAus                  + 1 + &
             len("Num_FP")         + 1 + maxlen_IntAus                  + 1 + &
             40+1+& ! spare_2
             len("P_Min")          + 1 + maxlen_IntAus + len("<Pa>")    + 1 + &
             len("P_Max")          + 1 + 6 + len("<Pa>")    + 1,  &
!             len("P_Max")          + 1 + maxlen_IntAul + len("<Pa>")    + 1,  &
             IntAl)
    if (workaround_kvt_formatting) then
       KVT_bytesize = KVT_bytesize + &
         int(len("T_Min")          + 1 + 5             + len("<10-2K>") + 1 + &
             len("T_Max")          + 1 + 5             + len("<10-2K>") + 1,  &
             IntAl)
    else
       KVT_bytesize = KVT_bytesize + &
         int(len("T_Min")          + 1 + maxlen_IntAus + len("<10-2K>") + 1 + &
             len("T_Max")          + 1 + maxlen_IntAus + len("<10-2K>") + 1,  &
             IntAl)
    end if
    !
    if (workaround_kvt_formatting) then
       KVT_bytesize = KVT_bytesize + &
         int(len("Fd_Min")         + 1 + 4             + len("<MHz>") + 1 + &
             len("Fd_Max")         + 1 + 4             + len("<MHz>") + 1,  &
             IntAl)
    else
       KVT_bytesize = KVT_bytesize + &
         int(len("Fd_Min")         + 1 + maxlen_IntAl  + len("<MHz>") + 1 + &
             len("Fd_Max")         + 1 + maxlen_IntAl  + len("<MHz>") + 1,  &
             IntAl)
    end if

    KVT_bytesize = KVT_bytesize + &
         int(40+1+& ! spare_3
             7 * GetByteSize_DSD_KVT(), &
             IntAl)

  end function GetByteSize_AuxCal_SPH_KVT
    !  #]
  !---------------------------------
end module AuxCal_SPH
