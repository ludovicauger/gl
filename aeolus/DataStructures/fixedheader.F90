module FixedHeader
  !  #[ Documentation

  !
  ! this module defines the Fixed Header for the ee_cfi fileformat
  !
  ! the next type definitions are generic for aeolus files
  ! and are used for both the L1B and L2B file headers
  !
  ! for a description, see section 3.3.1 of the L1B_iodd_2.1
  ! or TN2.1, version 1.2, (6-9-2005), sec.4.3, p.13, tables 6,7,8
  !
  ! Written by J. de Kloe (KNMI)
  !
  ! Modifications:
  !   15-Sep-2005 D. Tan     Upgrade to DLR TDS v1.2 (Aug 2005)
  !   28-Oct-2005 J. de Kloe moved check_length_xml_item to xml_module
  !   02-Dec-2005 P. Poli    Aux filename uses 'AE' rather than mission_name.
  !   06-Jan-2006 J. de Kloe updated DateTime module: timestep is now r8_ type
  !   26-Jan-2006 P. Poli    Upgrade to L1B IODD 06-09-2005, in line 
  !                          with TN2.1 v1.3
  !   14-Feb-2006 D. Tan     New file_type_AMD = AUX_MET_EC.
  !   28-Feb-2006 J. de Kloe added prefix parameter to print routine
  !   02-Mar-2006 J. de Kloe adapted to changes in XML_module
  !   13-Mar-2006 J. de Kloe added the AsciiWrite_FH routine
  !   26-Apr-2006 D. Tan     New file_type_AMD = AUX_MET_12.
  !   12-May-2006 D. Tan     Null use of ParKind1 module
  !   25-Oct-2006 D. Tan     Add file_type_2C_[N,R,T].
  !   03-Nov-2006 P. Poli    upgrade to L1BP v1.04
  !   05-Mar-2007 J. de Kloe updated check on value of file_version
  !   04-Apr-2007 J. de Kloe disallow: file_type_L2B_R/file_type_L2B_T/
  !                          file_type_L2C_R/file_type_L2C_T
  !                          changed file_type_RBC from AUX_RBC_AX to 
  !                          AUX_RBC_L2; changed file_type_AuxClim from
  !                          AUX_CLM_AX to AUX_CLM_L2, and 
  !                          introduced file_type_AuxCal
  !   17-Apr-2007 D. Tan     Remove all refs to AUX_ECF_AX and AUX_MET_EC.
  !   06-Jun-2007 J. de Kloe added path_in parameter to the subroutines
  !                          Get_FH_from_xml_tree() and Copy_FH_to_xml_tree()
  !   30-Jul-2007 J. de Kloe changed the interface to Fill_FH_Items
  !   05-Nov-2007 J. de Kloe renamed file_type_RBC to file_type_AuxRBC
  !   13-Nov-2007 J. de Kloe added file_type_L1B_N and file_type_AuxPar
  !   13-Nov-2007 J. de Kloe adapted to round to floor/ceil when filling
  !                          FH%Validity_Period and FH%Source%Creation_Date
  !   06-Dec-2007 J. de Kloe adapted to new allowed values for systemstr* 
  !                          see SPR 28 for details, and changed interface
  !                          for Fill_FH_items
  !   09-Jan-2008 J. de Kloe added check for missing_DateTime_KVT
  !                          in AsciiWrite_FH routine
  !   16-Jan-2008 J. de Kloe phase out integer kind i_ 
  !   30-Sep-2008 J. de Kloe removed mission parameter from routine 
  !                          Create_EE_CFI_Filename, since it was not used
  !   07-Nov-2008 J. de Kloe remove outdated print routine and add handling
  !                          for special start/end-of-mission datetime codes
  !   16-Nov-2010 J. de Kloe added some notes on the allowed values of 
  !                          some fields
  !   07-Dec-2010 J. de Kloe adapted to the new convention that file_class
  !                          must have 4 characters, and modified some
  !                          comments on the possible values of file_class
  !   29-Mar-2011 J. de Kloe replaced all print statements by logmsg calls
  !   12-Apr-2011 J. de Kloe adapted Create_EE_CFI_Filename to the file naming
  !                          scheme used by the L1BP
  !   13-Apr-2011 J. de Kloe added subroutine Increment_File_Version
  !   13-May-2011 J. de Kloe fix a wrongly placed bracket that caused problems
  !                          in the L1B product filename generation
  !   16-May-2011 J. de Kloe add optional AbsOrbitNumber parameter in 
  !                          Fill_FH_items subroutine
  !   22-Jun-2011 J. de Kloe added subroutine Change_File_Type
  !   08-Jul-2015 J. de Kloe added Convert_FH_XML_to_Num_DateTime
  !   22-Jul-2016 J. de Kloe added file_type_AUX_MRC
  !
  !  #] 
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE XML_module, only: max_str_len, xml_node_type, xml_node_get_string, &
                        xml_set_fixed_header, check_length_xml_item, &
                        ee_fh_name

  ! support modules
  USE ErrorHandler, only: no_error, error_allocate, error_programming, &
       error_reading_file, error_writing_file, error_xml
  USE EE_CFI_Datatypes, only: DateTimeType, & !PrintDateTime, &
       InitDateTime, IncrementDateTime, &
       TestDateTime, missing_DateTime_KVT, missing_DateTime_FH_XML, &
       DateTime2String, GetCurrentDateTime, &
       Get_Time_from_DateTime, get_time_difference, &
       DateTime_StartOfMission_FH_XML, &
       DateTime_EndOfMission_FH_XML, &
       Set_Date_in_DateTime, Set_Time_in_DateTime
  USE DateTimeMod, only: date_type, time_type, end_of_mission, &
       init_date, init_time
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE Numerics, only: r8_
  USE LunManager, only: fileunit_stdout
  USE AeolusConstants, only: software_version
  USE DateTimeMod, only: time_type
  !  #]
  !  #[ Type definitions and parameters

  implicit none

  public

  ! allowed filetypes

! TODO: add some python script to check these filetypes with the ones in
!       ../ThinLayer/TaskTable.AE_L1B_L2B_WIND.xml
!       to ensure consistency of the software

  ! for Aux. Met. Data files
  character(len=10), parameter :: file_type_AMD     = "AUX_MET_12"

  ! for Nominal L1B input files
  character(len=10), parameter :: file_type_L1B_N   = "ALD_U_N_1B"

  ! for Super-BRC files (modified L1B files)
  character(len=10), parameter :: file_type_L2S_N   = "ALD_U_N_2S"

  ! for Nominal L2B output files
  character(len=10), parameter :: file_type_L2B_N   = "ALD_U_N_2B"
  ! for Reprocessed L2B output files
! still under consideration (but makes the ThinLayer more complicated ...)
!  character(len=10), parameter :: file_type_L2B_R   = "ALD_U_R_2B"
  ! for Test L2B output files
! not needed anymore (Test files use cccc=TEST, i.e. AE_TEST...)
!  character(len=10), parameter :: file_type_L2B_T   = "ALD_U_T_2B"

  ! for Nominal L2C output files
  character(len=10), parameter :: file_type_L2C_N   = "ALD_U_N_2C"
  ! for Reprocessed L2C output files
! not allowed anymore (makes the ThinLayer too complicated ...)
!  character(len=10), parameter :: file_type_L2C_R   = "ALD_U_R_2C"
  ! for Test L2C output files
! not allowed anymore (makes the ThinLayer too complicated ...)
!  character(len=10), parameter :: file_type_L2C_T   = "ALD_U_T_2C"

  ! for the auxiliary files
  character(len=10), parameter :: file_type_AuxPar  = "AUX_PAR_2B"
  character(len=10), parameter :: file_type_AuxRBC  = "AUX_RBC_L2"
  character(len=10), parameter :: file_type_AuxClim = "AUX_CLM_L2"
  character(len=10), parameter :: file_type_AuxCal  = "AUX_CAL_L2"

  ! for the optional auxiliary files
  character(len=10), parameter :: file_type_AUX_MRC = "AUX_MRC_1B"
  
  ! max length for systemstr is 12 characters
  ! changed to values mentioned in SPR 28
  character(len=6), parameter :: systemstr_ECMWF_IFS      = "L2PF"
  character(len=6), parameter :: systemstr_ESRIN_REPR     = "LTA"
  character(len=6), parameter :: systemstr_LOCAL_MET_INST = "LOCAL"
  character(len=6), parameter :: systemstr_ACMF           = "ACMF"

  ! L2PF  if file was generated at ECMWF
  ! LTA   if file was generated after reprocessing at ESRIN
  ! ACMF  if file was generated at ACMF
  ! LOCAL if file was generated at any other Met. Institute, for example KNMI

  ! NOTE!!!
  ! The following maxlen parameters are NOT restrictive! Even if they
  ! are mentioned in the IODD, we may alter them, since FH is only written 
  ! to xml files, there is no limit to their lengths, the value in the IODD
  ! is just an indication of what the length might be. 
  ! However, since we need to define a length inside our
  ! fortran code, we need some numbers anyway.
  !
  ! EXCEPTIONS are the fields used for constructing the filename
  ! like file_class, file_type and the datetime fields
  
  ! file_name_length is expected to be either 55 or 56 characters
  ! (see 2 possible definitions in function Create_EE_CFI_Filename() )
  ! max. allowed length is 56 characters
  ! Poli: Upgrade to L1B IODD 06-09-2005, in line with TN2.1 v1.3
  integer, parameter :: expected_len_file_name  = 61
  ! set to 59 for now, to allow the L1B testfiles from MDA
  ! Poli: Upgrade to L1B IODD 06-09-2005, in line with TN2.1 v1.3
  integer, parameter :: maxlen_file_name        = 62 ! 59 ! 56
  integer, parameter :: maxlen_file_description = 32
  integer, parameter :: maxlen_notes            = 32
  integer, parameter :: maxlen_mission          = 6
  integer, parameter :: maxlen_file_class       = 4
  ! possible values are for example 'OPER' or 'TEST', 'RPRO'.
  ! See the email by Christophe Caspar, forwarded in Dorit Hubers email
  ! of 06-Dec-2010 titled 'Re: Help needed to solve AR-98'.
  ! He also writes: Only TEST is directly written by the IPF in case
  ! the test flag is set to true in the job order file. ... besides 
  ! "TEST", the list of other classes may be modified/expanded depending
  ! on operational needs and is not controlled by the processor itself" 
  ! (i.e the IODD should not freeze that list).
  ! The string should be 4-characters, otherwise a LUT is needed to translate
  ! the class to a shorter string needed to construct the filename.
  ! This prevents having to construct some extra infrastructure for this.
  !
  integer, parameter :: maxlen_file_type        = 10
  !                            = 'ALD_U_X_2B' or 'AUX_MET_12'
  !
  integer, parameter :: maxlen_file_version     = 4 
  !                           (version is stored as integer)
  integer, parameter :: default_file_version    = 1 
  ! note that only the database system behind the ThinLayer knows what 
  ! versions have been created of which file, and what version number
  ! the file should have. The processor does not have this information.
  ! Therefore this version is always set to 1, and the ThinLayer is expected
  ! to update the filename, and the File_Version element in the FixedHeader
  ! if needed.
  !
  ! (see TN2.1, sectie 4.3, table 6.)
  integer, parameter :: maxlen_DateTime_FH_XML  = 23
  integer, parameter :: maxlen_validity_start   = maxlen_DateTime_FH_XML
  integer, parameter :: maxlen_validity_stop    = maxlen_DateTime_FH_XML
  ! (see TN2.1, sectie 4.3, table 7.)
  integer, parameter :: maxlen_system           = 19
  integer, parameter :: maxlen_creator          = 40
  integer, parameter :: maxlen_creator_version  = 12 
  integer, parameter :: maxlen_creation_date    = 23

  TYPE FH_Validity_Period_type
     !  #[
     character(len=maxlen_validity_start) :: Validity_Start
     character(len=maxlen_validity_stop)  :: Validity_Stop
     ! note: a special value may occur here:
     ! 'UTC=9999-12-31T23:59:59' to indicate end of mission in Validity_Stop
  END TYPE FH_Validity_Period_type
     !  #]

  TYPE FH_Source_type
     !  #[
     character(len=maxlen_system)          :: System
     character(len=maxlen_creator)         :: Creator
     character(len=maxlen_creator_version) :: Creator_Version
     character(len=maxlen_creation_date)   :: Creation_Date
  END TYPE FH_Source_type
     !  #]

  TYPE FH_type
     !  #[ 
     character(len=maxlen_file_name)        :: File_name
     character(len=maxlen_file_description) :: File_Description
     character(len=maxlen_notes)            :: Notes
     character(len=maxlen_mission)          :: Mission
     character(len=maxlen_file_class)       :: File_Class
     character(len=maxlen_file_type)        :: File_Type
     TYPE(FH_Validity_Period_type)          :: Validity_Period
     ! this version has type integer here, and not string, to match
     ! the datatypes used in the ee_cfi library
     integer                                :: File_Version
     TYPE(FH_Source_type)                   :: Source
  END TYPE FH_type
    !  #]

  ! Fixed Header xml definition:
  ! => see TN2.1, version 1.2, (6-9-2005), sec.4.3, p.13, tables 6,7,8
  ! MODIFIED : Poli, TN2.1 v1.3
  ! ----> File_Name        : tag(11)+string(60)+endtag(13)
  ! ----> File_Description : tag(17)+string(32)+endtag(20)
  ! ----> Notes            : tag(7) +multi-line-string(32)+endtag(9)
  ! ----> Mission          : tag(9) +string(6) +endtag(11)
  ! ----> File_Class       : tag(12)+string(4) +endtag(14)
  ! ----> File_Type        : tag(11)+string(4) +endtag(13)
  ! ----> Validity_Period  : structure 18+152+19 bytes (see table 6)
  !       ----> Validity_Start : tag(26)+DateTimeType(23)+endtag(28)
  !       ----> Validity_Stop  : tag(25)+DateTimeType(23)+endtag(27)
  ! ----> File_Version     : tag(14)+string(4)+endtag(16)
  ! ----> Source                : structure 9+173+10 (see table 7)
  !       ----> System          : tag(8) +string(6) +endtag(10)
  !       ----> Creator         : tag(9) +string(4) +endtag(11)
  !       ----> Creator_Version : tag(17)+string(12)+endtag(19)
  !       ----> Creation_Date   : tag(26)+DateTimeType(23)+endtag(28)

  !  #]
  !  #[ Module interface

  ! all is public except for:
  private :: Create_EE_CFI_Filename

  !  #]
contains
  !---------------------------------
  subroutine Init_FH(FH,error_flag)
    !  #[
    TYPE(FH_type), pointer     :: FH
    integer,       intent(out) :: error_flag
    
    error_flag = no_error
    IF (.not. associated(FH)) THEN
       call logmsg(log_error,"ERROR in Init_FH: "//&
            "The pointer to this FH seems not associated !!")
       error_flag = error_programming
       return
    END IF

    ! see the remark in MainProductHeader.F90 for the reason why I use
    ! the form x(:)=' ' to initialise the strings

    FH%File_Name(:)        = ' '
    FH%File_Description(:) = ' '
    FH%Notes(:)            = ' '
    FH%Mission(:)          = ' '
    FH%File_Class(:)       = ' '
    FH%File_Type(:)        = ' '
    FH%Validity_Period%Validity_Start(:) = ' '
    FH%Validity_Period%Validity_Stop(:)  = ' '
    FH%File_Version                      = 1
    FH%Source%System(:)                  = ' '
    FH%Source%Creator(:)                 = ' '
    FH%Source%Creator_Version(:)         = ' '
    FH%Source%Creation_Date(:)           = ' '

  end subroutine Init_FH
    !  #]
  subroutine Print_FH(FH,error_flag,prefix)
    !  #[
    TYPE(FH_type),    pointer     :: FH
    integer,          intent(out) :: error_flag
    character(len=*), intent(in)  :: prefix

    call AsciiWrite_FH(FH,fileunit_stdout,prefix,error_flag)

  end subroutine Print_FH
    !  #]
  subroutine AsciiWrite_FH(FH,fileunit,prefix,error_flag)
    !  #[

    TYPE(FH_type),    pointer     :: FH
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag

    ! local variable
    character(len=256) :: txt

    error_flag = no_error

    IF (.not. associated(FH)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//" [seems not associated]"
       return
    END IF

    txt = FH%File_Name
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%File_Name                      = "//trim(txt)

    txt = FH%File_Description
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%File_Description               = "//trim(txt)

    txt = FH%Notes
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Notes                          = "//trim(txt)

    txt = FH%Mission
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mission                        = "//trim(txt)

    txt = FH%File_Class
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%File_Class                     = "//trim(txt)

    txt = FH%File_Type
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%File_Type                      = "//trim(txt)

    txt = FH%Validity_Period%Validity_Start
    IF (trim(txt) .eq. trim(missing_DateTime_KVT)) THEN
       txt = "[missing]"
    ELSE IF (trim(txt) .eq. trim(DateTime_StartOfMission_FH_XML)) THEN
       txt = "[Start-of-Mission]"
    ELSE IF (trim(txt) .eq. trim(DateTime_EndOfMission_FH_XML)) THEN
       txt = "[End-of-Mission]" ! this is not allowed and should never occur!
       ! todo: issue a warning or error here?
    ELSE 
       IF (len_trim(txt).eq.0) txt = "[empty]"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Validity_Period%Validity_Start = "//trim(txt)

    txt = FH%Validity_Period%Validity_Stop
    IF (trim(txt) .eq. trim(missing_DateTime_KVT)) THEN
       txt = "[missing]"
    ELSE IF (trim(txt) .eq. trim(DateTime_StartOfMission_FH_XML)) THEN
       txt = "[Start-of-Mission]" ! this is not allowed and should never occur!
       ! todo: issue a warning or error here?
    ELSE IF (trim(txt) .eq. trim(DateTime_EndOfMission_FH_XML)) THEN
       txt = "[End-of-Mission]"
    ELSE 
       IF (len_trim(txt).eq.0) txt = "[empty]"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Validity_Period%Validity_Stop  = "//trim(txt)

    IF (FH%File_Version .ge. 0) THEN 
       write(fileunit,"(2a,i4.4)",err=999) &
            trim(prefix),"%File_Version                   = ",FH%File_Version
    ELSE
       write(fileunit,"(2a,i4.3)",err=999) &
            trim(prefix),"%File_Version                   = ",FH%File_Version
    END IF

    txt = FH%Source%System
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Source%System                  = "//trim(txt)

    txt = FH%Source%Creator
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Source%Creator                 = "//trim(txt)

    txt = FH%Source%Creator_Version
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Source%Creator_Version         = "//trim(txt)

    txt = FH%Source%Creation_Date
    IF (trim(txt) .eq. trim(missing_DateTime_KVT)) THEN
       txt = "[missing]"
    ELSE 
       IF (len_trim(txt).eq.0) txt = "[empty]"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Source%Creation_Date           = "//trim(txt)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_FH "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_FH
    !  #]
  subroutine Get_FH_from_xml_tree(xml_tree, path_in, FH, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree   ! input
    character(len=*),    intent(in)  :: path_in    ! input
    TYPE(FH_type),       pointer     :: FH         ! output
    integer,             intent(out) :: error_flag ! output

    ! local variables
    integer                     :: ios
    character(len=max_str_len)  :: File_Version_String
    character(len=max_str_len)  :: path
    character(len=max_str_len)  :: text
    character(len=max_str_len)  :: path_FH

    ! init
    error_flag = no_error
    path_FH = trim(path_in)//"/"//ee_fh_name

    IF (.not. associated(FH)) THEN
       call logmsg(log_error,"ERROR in Get_FH_from_xml_tree: "//&
            "the pointer FH seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_FH_from_xml_tree: "//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the FH XML elements
    !------------------------------

    path  =trim(path_FH)//"/File_Name"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH%File_Name = check_length_xml_item(text,path,maxlen_file_name,&
         "Get_FH_from_xml_tree")

    path = trim(path_FH)//"/File_Description"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH%File_Description = &
         check_length_xml_item(text,path,maxlen_file_description,&
         "Get_FH_from_xml_tree")

    path = trim(path_FH)//"/Notes"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH%Notes = check_length_xml_item(text,path,maxlen_notes,&
         "Get_FH_from_xml_tree")

    path = trim(path_FH)//"/Mission"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH%Mission = check_length_xml_item(text,path,maxlen_mission,&
         "Get_FH_from_xml_tree")

    path = trim(path_FH)//"/File_Class"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH%File_Class = check_length_xml_item(text,path,maxlen_file_class,&
         "Get_FH_from_xml_tree")

    if (len_trim(FH%File_Class) .ne. 4) then
       call logmsg(log_error,'ERROR in Get_FH_from_xml_tree: '//&
            'FH%File_Class should be a four character string, but in stead '//&
            'it seems to be: ['//trim(FH%File_Class)//']')
       error_flag = error_reading_file
       return
    end if

    path = trim(path_FH)//"/File_Type"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH%File_Type = check_length_xml_item(text,path,maxlen_file_type,&
         "Get_FH_from_xml_tree")

    path = trim(path_FH)//"/Validity_Period/Validity_Start"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH%Validity_Period%Validity_Start = &
         check_length_xml_item(text,path,maxlen_validity_start,&
         "Get_FH_from_xml_tree")

    path = trim(path_FH)//"/Validity_Period/Validity_Stop"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH%Validity_Period%Validity_Stop = &
         check_length_xml_item(text,path,maxlen_validity_stop,&
         "Get_FH_from_xml_tree")

    path = trim(path_FH)//"/File_Version"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    File_Version_String = check_length_xml_item(text,path,maxlen_file_version,&
         "Get_FH_from_xml_tree")

    ! convert the string to an integer, before storing it.
    ! (error handling of this conversion is done below, see label 999)
    read(File_Version_String,"(i4)",iostat=ios) FH%File_Version
    IF (ios .ne. 0) goto 999

    path = trim(path_FH)//"/Source/System"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH%Source%System = check_length_xml_item(text,path,maxlen_system,&
         "Get_FH_from_xml_tree")

    path = trim(path_FH)//"/Source/Creator"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH%Source%Creator = check_length_xml_item(text,path,maxlen_creator,&
         "Get_FH_from_xml_tree")

    path = trim(path_FH)//"/Source/Creator_Version"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH%Source%Creator_Version = &
         check_length_xml_item(text,path,maxlen_creator_version,&
         "Get_FH_from_xml_tree")

    path = trim(path_FH)//"/Source/Creation_Date"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH%Source%Creation_Date = &
         check_length_xml_item(text,path,maxlen_creation_date,&
         "Get_FH_from_xml_tree")

    return

    ! error handler
999 call logmsg(log_error,"Error converting File_Version_String "//&
         "into an integer unable to fill: FH%File_Version. "//&
         "File_Version_String: "//trim(File_Version_String))
    error_flag = error_reading_file
    return

  end subroutine Get_FH_from_xml_tree
    !  #]
  subroutine Fill_FH_items(FH, &
                           file_description, notes, &
                           file_class, file_type, &
                           ValidityPeriodStart, ValidityPeriodStop,&
                           file_version, system, &
                           creator, creator_version, &
                           StartStopConvention, &
                           error_flag, &
                           AbsOrbitNumber)
    !  #[
    TYPE(FH_type),       pointer    :: FH                  ! filled on output
    ! file_name : is generated from the other fields
    character(len=*),    intent(in) :: file_description    ! text
    character(len=*),    intent(in) :: notes               ! text
    ! mission : is a fixed string "Aeolus"
    character(len=*),    intent(in) :: file_class          ! text
    character(len=*),    intent(in) :: file_type           ! text
    TYPE(DateTimeType),  intent(in) :: ValidityPeriodStart ! struct
    TYPE(DateTimeType),  intent(in) :: ValidityPeriodStop  ! struct
    integer,             intent(in) :: file_version        ! counter
    character(len=*),    intent(in) :: system              ! text
    character(len=*),    intent(in) :: creator             ! text
    character(len=*),    intent(in) :: creator_version     ! text
    logical,             intent(in) :: StartStopConvention ! switch
    ! creation_date : generated using the system clock
    integer,             intent(out):: error_flag          ! result
    character(len=6), optional, intent(in) :: AbsOrbitNumber ! optional input

    ! local variables

    ! workaround for portland compiler bug
    character(len=max_str_len) :: tmp_txt

    ! local variables
    integer                    :: pos
    character(len=max_str_len) :: File_Version_String
    TYPE(DateTimeType)         :: datetime_current
    character(len=max_str_len) :: tmp_filename
    character(len=6)           :: AbsOrbitNumberCopy

    error_flag = no_error
    IF (.not. associated(FH)) THEN
       call logmsg(log_error,"ERROR in Fill_FH_items: "//&
            "The pointer to this FH seems not associated !!")
       error_flag = error_programming
       return
    END IF

    AbsOrbitNumberCopy = '999999' ! a dummy value in case it is not used
    IF (present(AbsOrbitNumber)) THEN
       ! sanity check, ensure the number contains digits only
       pos = verify(AbsOrbitNumber,"0123456789")
       if (pos .ne. 0) then
          call logmsg(log_error,"ERROR in Fill_FH_items: "//&
               "AbsOrbitNumber must consist of digits only but the "//&
               "current string is: ["//AbsOrbitNumber//"]")
          error_flag = error_writing_file
       end if
       AbsOrbitNumberCopy = AbsOrbitNumber ! fill with the actual value
    ELSE
       ! sanity check
       IF (.not. StartStopConvention) THEN
          call logmsg(log_error,"the optional AbsOrbitNumber is a required "//&
               "input parameter for subroutine Fill_FH_items in case "//&
               "StartStopConvention is set to .false., but currently it "//&
               "seems to be missing...")
          error_flag = error_programming
          return
       END IF
    END IF

    ! test the validity if the provided datetimes
    call TestDateTime(ValidityPeriodStart,error_flag,&
                      AllowMissionStartStop=.true.)
    IF (error_flag .ne. no_error) return
    call TestDateTime(ValidityPeriodStop,error_flag,&
                      AllowMissionStartStop=.true.)
    IF (error_flag .ne. no_error) return
    
    IF (len_trim(file_description) .gt. maxlen_file_description) THEN
       call logmsg(log_warn,"WARNING in Fill_FH_items: "//&
                   "the file_description string is longer than allowed. "//&
                   "file_description ["//trim(file_description)//"] will "//&
                   "be truncated to ["//&
                   trim(file_description(1:maxlen_file_description))//"]")
    END IF
    FH%File_Description = file_description

    IF (len_trim(notes) .gt. maxlen_notes) THEN
       call logmsg(log_warn,"WARNING in Fill_FH_items: "//&
                   "the notes string is longer than allowed. "//&
                   "notes ["//trim(notes)//"] will "//&
                   "be truncated to ["//&
                   trim(notes(1:maxlen_notes))//"]")
    END IF
    FH%Notes            = notes

    ! this is always the same for our software (so no checks needed)
    FH%mission          = "Aeolus"

    IF (len_trim(file_class) .gt. maxlen_file_class) THEN
       call logmsg(log_warn,"WARNING in Fill_FH_items: "//&
                   "the file_class string is longer than allowed. "//&
                   "file_class ["//trim(file_class)//"] will "//&
                   "be truncated to ["//&
                   trim(file_class(1:maxlen_file_class))//"]")
    END IF

    if (len_trim(file_class) .ne. 4) then
       call logmsg(log_error,'ERROR in Fill_FH_items: '//&
            'file_Class should be a four character string, but in stead '//&
            'it seems to be: ['//trim(file_Class)//']')
       error_flag = error_reading_file
       return
    end if

    ! disabled this test 6-Dec-2007, JK
    ! since according to SPR 28 the ACMF and LTA wish to have their own choice
    ! in filling this field, which should just be copied from the JobOrder file
    ! (see also the remark in the top of this file)

    !IF ( (trim(file_class) .ne. "OPER") .and. &
    !     (trim(file_class) .ne. "TEST") .and. & 
    !     (trim(file_class) .ne. "RPRO")       ) THEN
    !   call logmsg(log_error,"WARNING in Fill_FH_items: "//&
    !        "file_class is allowed to have the strings "//&
    !        "OPER and RPRO, but this seems yet another class: "//&
    !        "file_class = ["//trim(file_class)//"] "//&
    !        "are you sure this is correct ?")
    !END IF
    FH%file_class       = file_class

    IF (len_trim(file_type) .gt. maxlen_file_type) THEN
       call logmsg(log_warn,"WARNING in Fill_FH_items: "//&
                   "the file_type string is longer than allowed. "//&
                   "file_type ["//trim(file_type)//"] will "//&
                   "be truncated to ["//&
                   trim(file_type(1:maxlen_file_type))//"]")
    END IF
    FH%File_Type        = file_type

    ! The portland compiler seems not able to take a function result
    ! directly and write it to an internal file (this is a BUG in this
    ! compiler!) so an intermediate step is needed ....

    tmp_txt = DateTime2String(ValidityPeriodStart,sep_date='-',sep_time=':',&
                              round_floor=.true.)
    write(FH%Validity_Period%Validity_Start,"('UTC=',a19)") tmp_txt

    tmp_txt = DateTime2String(ValidityPeriodStop,sep_date='-',sep_time=':',&
                              round_ceil=.true.)
    write(FH%Validity_Period%Validity_Stop,"('UTC=',a19)") tmp_txt
    
    IF (file_version .ne. 1) THEN
       write(File_Version_String,"(i4.4)",err=999) file_version
       call logmsg(log_warn,"WARNING in Fill_FH_items(): The user should "//&
            "always use file_version=1. "//&
            "Only the ThinLayer database system is expected to rename "//&
            "files to have higher version numbers! Are you sure the "//&
            "current value of "//File_Version_String//" is correct?")
    END IF
    FH%File_Version    = file_version

    IF (len_trim(system) .gt. maxlen_system) THEN
       call logmsg(log_warn,"WARNING in Fill_FH_items: "//&
                   "the system string is longer than allowed. "//&
                   "system ["//trim(system)//"] will "//&
                   "be truncated to ["//&
                   trim(system(1:maxlen_system))//"]")
    END IF
    FH%Source%System = system

    IF (len_trim(creator) .gt. maxlen_creator) THEN
       call logmsg(log_warn,"WARNING in Fill_FH_items: "//&
                   "the creator string is longer than allowed. "//&
                   "creator ["//trim(creator)//"] will "//&
                   "be truncated to ["//&
                   trim(creator(1:maxlen_creator))//"]")
    END IF
    FH%Source%Creator = creator

    IF (len_trim(creator_version) .gt. maxlen_creator_version) THEN
       call logmsg(log_warn,"WARNING in Fill_FH_items: "//&
                   "the creator_version string is longer than allowed. "//&
                   "creator_version ["//trim(creator_version)//"] will "//&
                   "be truncated to ["//&
                   trim(creator_version(1:maxlen_creator_version))//"]")
    END IF
    FH%Source%Creator_Version  = creator_version

    ! get the current date/time when the program is running
    datetime_current = GetCurrentDateTime()

    tmp_txt = DateTime2String(datetime_current,sep_date='-',sep_time=':',&
                              round_floor=.true.)
    write(FH%Source%creation_date,"('UTC=',a19)") tmp_txt

    ! the filename is generated using several other FH fields
    ! therefore this field is filled last
    tmp_filename = &
         Create_EE_CFI_Filename(FH%file_class, FH%file_type, &
                                FH%file_version, ValidityPeriodStart, &
                                ValidityPeriodStop, StartStopConvention, &
                                AbsOrbitNumberCopy)

    ! extra safety check on the length of the generated filename
    IF (len_trim(tmp_filename) .gt. maxlen_file_name) THEN
       call logmsg(log_warn,"WARNING in Fill_FH_items: "//&
                   "the length of the generated filename is larger than "//&
                   "what is allowed !!! "//&
                   "tmp_filename = ["//trim(tmp_filename)//"] "//&
                   "will be truncated to ["//&
                   trim(tmp_filename(1:maxlen_file_name))//"]")
    END IF
    FH%File_Name = tmp_filename(1:maxlen_file_name)

    return

    ! error handler
999 call logmsg(log_error,"Error in Fill_FH_items(): "//&
         "Error converting integer file_version number into a string "//&
         "Unable to display: FH%File_Version")
    error_flag = error_writing_file
    return

  end subroutine Fill_FH_items
    !  #]
  subroutine Copy_FH_to_xml_tree(FH, path, xml_tree, error_flag)
    !  #[
    TYPE(FH_type),       pointer    :: FH           ! input
    character(len=*),    intent(in) :: path         ! input
    TYPE(xml_node_type), pointer    :: xml_tree     ! points to updated struct
    integer,             intent(out):: error_flag   ! result

    ! local variable
    character(len=max_str_len)  :: path_FH

    ! init
    error_flag = no_error
    path_FH = trim(path)//"/Fixed_Header"

    IF (.not. associated(FH)) THEN
       call logmsg(log_error,"ERROR in  Copy_FH_to_xml_tree: "//&
            "the input FH pointer seems not associated !!!!")
       error_flag = error_programming
       return
    END IF

    ! fill all items inside the FixedHeader
    call xml_set_fixed_header(xml_tree, path_FH, &
         FH%File_Name, &
         FH%File_Description, &
         FH%Notes, &
         FH%Mission, &
         FH%File_Class, &
         FH%File_Type, &
         FH%Validity_Period%validity_start, &
         FH%Validity_Period%validity_stop, &
         FH%File_Version, &
         FH%Source%System, &
         FH%Source%Creator, &
         FH%Source%Creator_Version, &
         FH%Source%Creation_Date, &
         error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Copy_FH_to_xml_tree
    !  #]
  subroutine Increment_File_Version(FH,error_flag)
    !  #[
    ! assuming FH is fully filled, this routine increments the file
    ! version and updates the filename which is stored in the FH accordingly
    TYPE(FH_type), pointer :: FH ! input, will update: File_name, File_Version 
    integer,       intent(out):: error_flag ! output

    ! local variables
    integer :: len_filename
    character(len=maxlen_file_version) :: version_string

    ! init
    error_flag = no_error

    len_filename = len_trim(FH%File_name)
    !version_string = FH%File_name(len_filename-3:len_filename)
    !print *,'version_string_in = ['//version_string//']'

    FH%File_Version = FH%File_Version + 1
    write(version_string,'(i4.4)',err=999) FH%File_Version

    !print *,'version_string_out = ['//version_string//']'

    FH%File_name(len_filename-3:len_filename) = version_string

    return

999 call logmsg(log_error,"ERROR in Increment_File_Version: "//&
         "could not convert FH%File_Version to a string. "//&
         "This probably is caused by a programming mistake. ")
    error_flag = error_programming
    return

  end subroutine Increment_File_Version
    !  #]
  subroutine Change_File_Type(FH,new_file_type)
    !  #[
    ! assuming FH is fully filled, this routine replaces the file type
    ! and updates the filename which is stored in the FH accordingly
    TYPE(FH_type), pointer :: FH ! input, will update: File_name, File_Type
    character(len=maxlen_file_type), intent(in) :: new_file_type

    FH%File_Type = new_file_type
    FH%File_name(9:18) = new_file_type

  end subroutine Change_File_Type
    !  #]
  function Convert_FH_XML_to_Num_DateTime(DateTime_FH_XML, tagname) &
         result(DateTime)
    !  #[
    character(len=maxlen_DateTime_FH_XML), intent(in) :: DateTime_FH_XML
    character(len=*),                      intent(in) :: tagname
    TYPE(DateTimeType)                                :: DateTime ! result

    ! local variables
    integer          :: ios
    TYPE(date_type)  :: date ! as defined in DateTimeMod
    TYPE(time_type)  :: time ! as defined in DateTimeMod
    logical          :: CorrectFormat
    character(len=4) :: Year
    character(len=2) :: Month_XML
    character(len=2) :: Day
    character(len=2) :: Hour
    character(len=2) :: Minute
    character(len=2) :: Seconds_XML

    ! example XML DateTime: UTC=2007-10-02T00:00:01
    !                       12345678901234567890123

    ! init
    call InitDateTime(DateTime)
    call init_date(date)
    call init_time(time)

    ! return when datetime is missing
    if (trim(DateTime_FH_XML) .eq. trim(missing_DateTime_FH_XML)) return

    ! allow start-of-mission (all zeros) exception
    if (trim(DateTime_FH_XML) .eq. trim(DateTime_StartOfMission_FH_XML)) return
    
    ! allow empty DateTime fields (which need no conversion!)
    ! this will happen a lot during development of the L2BP
    !IF (len_trim(DateTime_XML) .eq. 0) return

    Year        = DateTime_FH_XML(5:8)
    Month_XML   = DateTime_FH_XML(10:11)
    Day         = DateTime_FH_XML(13:14)
    Hour        = DateTime_FH_XML(16:17)
    Minute      = DateTime_FH_XML(19:20)
    Seconds_XML = DateTime_FH_XML(22:23)

    CorrectFormat = .true.

    ! check the string length
    if (len_trim(DateTime_FH_XML) .ne. maxlen_DateTime_FH_XML) then
       CorrectFormat = .false.
       goto 111
    end if

    ! check "UTC=", '-' and 'T' and ':'
    IF (DateTime_FH_XML(1:4)   .ne. "UTC=") CorrectFormat = .false.
    IF (DateTime_FH_XML(9:9)   .ne. '-'   ) CorrectFormat = .false.
    IF (DateTime_FH_XML(12:12) .ne. '-'   ) CorrectFormat = .false.
    IF (DateTime_FH_XML(15:15) .ne. 'T'   ) CorrectFormat = .false.
    IF (DateTime_FH_XML(18:18) .ne. ':'   ) CorrectFormat = .false.
    IF (DateTime_FH_XML(21:21) .ne. ':'   ) CorrectFormat = .false.

    ! check if the numbers are really numbers
    IF (verify(Year,       "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Month_XML,  "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Day,        "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Hour,       "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Minute,     "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Seconds_XML,"0123456789.") .ne. 0) CorrectFormat = .false.

    read(Day,        "(i2)",iostat=ios) date%day
    IF (ios .ne. 0) goto 999
    read(Month_XML,  "(i2)",iostat=ios) date%month
    IF (ios .ne. 0) goto 999
    read(Year,       "(i4)",iostat=ios) date%year
    IF (ios .ne. 0) goto 999
    read(Hour,       "(i2)",iostat=ios) time%hour
    IF (ios .ne. 0) goto 999
    read(Minute,     "(i2)",iostat=ios) time%minute
    IF (ios .ne. 0) goto 999
    read(Seconds_XML,*,iostat=ios) time%second
    IF (ios .ne. 0) goto 999

    goto 111

    ! catch errors in the read() conversion statement
999 continue
    CorrectFormat = .false.

111 continue

    ! Verify numerical values

    ! ensure end-of-mission code 31-12-9999 is accepted
    ! so only do sanity checks if we are not at end-of-mission
    if (.not. end_of_mission(date)) then
       if ( (date%day .lt. 1 ) .or. &
            (date%day .gt. 31)    ) then
          call logmsg(log_error,"Error in Convert_FH_XML_to_Num_DateTime: "//&
               "Invalid day number detected: "//trim(Day))
          CorrectFormat = .false.
       end if
       if ( (date%month .lt. 1 ) .or. &
            (date%month .gt. 12)    ) then
          call logmsg(log_error,"Error in Convert_FH_XML_to_Num_DateTime: "//&
               "Invalid month number detected: "//trim(Month_XML))
          CorrectFormat = .false.
       end if
       if ( (date%year .lt. 1900 ) .or. &
            (date%year .gt. 2100)    ) then
          call logmsg(log_error,"Error in Convert_FH_XML_to_Num_DateTime: "//&
               "Unsupported year number detected: "//trim(Year))
          CorrectFormat = .false.
       end if
    end if

    if ( (time%hour .lt. 0 ) .or. &
         (time%hour .gt. 23)    ) then
       call logmsg(log_error,"Error in Convert_FH_XML_to_Num_DateTime: "//&
            "Invalid hour value detected: "//trim(Hour))
       CorrectFormat = .false.
    end if
    if ( (time%minute .lt. 0 ) .or. &
         (time%minute .gt. 59)    ) then
       call logmsg(log_error,"Error in Convert_FH_XML_to_Num_DateTime: "//&
            "Invalid minute value detected: "//trim(Minute))
       CorrectFormat = .false.
    end if
    ! allow the second count to reach 61 to allow for leap seconds
    if ( (time%second .lt. 0) .or. &
         (time%second .gt. 61)    ) then
       call logmsg(log_error,"Error in Convert_FH_XML_to_Num_DateTime: "//&
            "Invalid second value detected: "//trim(Seconds_XML))
       CorrectFormat = .false.
    end if

    IF (.not. CorrectFormat) THEN
       call logmsg(log_error,"ERROR in Convert_FH_XML_to_Num_DateTime(): "//&
            "Could not interpret FH XML DateTime string, since it does "//&
            "not conform to the definition: "//&
            "<UTC=YYYY-MM-DDTHH:MM:SS>. "//&
            "DateTime_FH_XML = ["//trim(DateTime_FH_XML)//"] "//&
            "The problem occurred in xml tag: "//trim(tagname),&
            SignalFatalError=.true.,&
            FatalError=error_xml)
       ! leave the DateTime value missing
       return
    END IF

    call Set_Date_in_DateTime(DateTime,date)
    call Set_Time_in_DateTime(DateTime,time)

  end function Convert_FH_XML_to_Num_DateTime
    !  #]
  !---------------------------------
  ! private routine for this module
  function Create_EE_CFI_Filename(file_class,file_type,file_version,&
                    DateTimeStart, DateTimeStop, StartStopConvention, &
                    AbsOrbitNumber) result(aux_filename)
    !  #[

    character(len=*),   intent(in) :: file_class    ! input
    character(len=*),   intent(in) :: file_type     ! input
    integer,            intent(in) :: file_version  ! input
    TYPE(DateTimeType), intent(in) :: DateTimeStart ! input struct(YYYY,MM,DD)
    TYPE(DateTimeType), intent(in) :: DateTimeStop  ! input struct(YYYY,MM,DD)
    logical,            intent(in) :: StartStopConvention ! input
    character(len=6),   intent(in) :: AbsOrbitNumber ! input 
    character(len=max_str_len)     :: aux_filename   ! result

    ! Note: AbsOrbitNumber is only used in case StartStopConvention
    ! is set to False (as is used for L1B product files)

    ! local variables
    character(len=max_str_len) :: file_version_str
    real(r8_)        :: SensingPeriodDuration    ! in [s]
    integer          :: milliseconds
    character(len=9) :: SensingPeriodDurationStr ! in [ms]
    character(len=3) :: zzz                      ! in [ms]
    TYPE(time_type)  :: time

    ! used filename definitions:
    ! AMD filename: see L2B/C IODD and ExtICD
    ! AE_OPER_AUX_MET_12_yyyymmddThhmmss_yyyymmddThhmmss_vvvv.EEE
    !
    ! 1234567890123456789012345678901234567890123456789012345
    !          1         2         3         4         5
    !
    ! L2B filename: 
    ! see L2B IODD v1.40, 28-02-2000), p.16/17, sec.3.1
    ! AE_cccc_ALD_U_X_2B_yyyymmddThhmmss_yyyymmddThhmmss_vvvv.EEE
    !
    ! where cccc='OPER' or 'TEST', and
    ! where X='N' for near-real-time (or nominal) processed data
    !   and X='R' for reprocessed data (TBC)
    !   and X='N' for test data
    ! and yyyymmddThhmmss = start/stop datetime of the sensing sequence
    ! and vvvv=file version number (0001=initial version)
    ! and EEE=header=".HDR" or ".DBL"
    !
    ! However, an alternative definition exists, which is used by the
    ! L1BP software: 
    ! see L1B IODD v3.12, 20-12-2010), p.45/46, sec.3.1
    ! AE_cccc_tttttttttt_yyyymmddThhmmsszzz_uuuuuuuuu_oooooo_vvvv.EEE
    ! where:
    !   cccc = the file class (OPER or TEST etc)
    !   tttttttttt = file type identifier (ALD_U_N_1B)
    !   yyyymmddThhmmsszzz = start datetime with [ms] precision
    !   uuuuuuuuu = the duration of the sensing period in [ms]
    !   and oooooo = the absolute orbit number
    !   vvvv=file version number (0001=initial version)
    !   EEE = EEF or HDR or DBL
    !
    ! If the switch StartStopConvention is set to ,true. the first
    ! convention is used. If it is set to false the second convention
    ! (for L1B filenames) is used.

    file_version_str(:) = ' '
    write(file_version_str,"(i4.4)",err=997) file_version
    if (StartStopConvention) then
       ! use the L2B convention. Also used for the L2C, AuxClm, AuxMet, 
       ! and AuxRBC filetypes
       aux_filename = 'AE'//'_'//&      ! 'AE'
            trim(file_class)//'_'//&   ! 'OPER', 'TEST' or 'RPRO'
            trim(file_type)//'_'//&    ! 'ALD_U_X_2B' or 'AUX_MET_12'
            trim(DateTime2String(DateTimeStart,round_floor=.true.))//'_'//&
            trim(DateTime2String(DateTimeStop, round_ceil =.true.))//'_'//&
            trim(file_version_str)
    else
       ! use the L1B convention
       SensingPeriodDuration = get_time_difference(DateTimeStart,DateTimeStop)
       write(SensingPeriodDurationStr,"(i9.9)",err=998) &
            floor(SensingPeriodDuration*1000)

       ! milliseconds
       time = Get_Time_from_DateTime(DateTimeStart)
       
       milliseconds = floor(time%second*1000 - floor(time%second)*1000)
       write(zzz,'(i3.3)',err=999) milliseconds

       aux_filename = 'AE'//'_'//&      ! 'AE'
            trim(file_class)//'_'//&   ! 'OPER', 'TEST' or 'RPRO'
            trim(file_type)//'_'//&    ! 'ALD_U_X_2B' or 'AUX_MET_12'
            trim(DateTime2String(DateTimeStart,round_floor=.true.))//&
            zzz//'_'//SensingPeriodDurationStr//'_'//&
            AbsOrbitNumber//'_'//trim(file_version_str)
    end if

    return

997 call logmsg(log_error,"ERROR in Create_EE_CFI_Filename: "//&
         "could not convert file_version to a string. This probably is "//&
         "caused by a programming mistake. Returning with dummy filename.")
    aux_filename = '[undefined]'
    return

998 call logmsg(log_error,"ERROR in Create_EE_CFI_Filename: "//&
         "could not convert SensingPeriodDuration to a string. "//&
         "This probably is "//&
         "caused by a programming mistake. Returning with dummy filename.")
    aux_filename = '[undefined]'
    return

999 call logmsg(log_error,"ERROR in Create_EE_CFI_Filename: "//&
         "could not convert milliseconds to a string. "//&
         "This probably is "//&
         "caused by a programming mistake. Returning with dummy filename.")
    aux_filename = '[undefined]'
    return

  end function Create_EE_CFI_Filename
    !  #]
  !---------------------------------
end module FixedHeader
