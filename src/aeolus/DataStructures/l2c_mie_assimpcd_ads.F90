module L2C_Mie_AssimPCD_ADS
  !  #[ Documentation
  !
  !     a module to handle the 
  !     L2C AssimilationProduct Confidence Data Annotation dataset
  !     as defined in AE-IF_ECMWF-L2BP-001 (L2B/L2C IODD), version 1.40 
  !     section 4.3.5  (dated 28-Feb-2009)
  !
  !     This part contains the Mie specific structures.
  !
  !  Written by D. Tan, ECMWF 
  !  created:     17-Oct-2006
  !  based on L2B_PCD_ADS by J. de Kloe, KNMI 
  !
  !  History
  !  17-Oct-2006 D. Tan      First version
  !  20-Oct-2006 D. Tan      Move to use of Set[IntA*s,FAdoFull]_or_Missing
  !  02-Mar-2007 J. de Kloe  adapted to parameter type change in call to 
  !                          GetObsTypeText()
  !  05-Mar-2007 J. de Kloe  adapted to IODD change
  !  15-Mar-2007 J. de Kloe  removed use of SummaryVars
  !  23-Apr-2007 J. de Kloe  phase out fillwithzero code
  !  26-Jun-2007 J. de Kloe  remove some unused variables
  !  16-Jan-2008 J. de Kloe  phase out integer kind i_ 
  !  30-Sep-2008 J. de Kloe  remove several unused routines and parameters
  !  25-Jan-2011 J. de Kloe  change the looping in 
  !                          AsciiWrite_L2C_AssimPCD_ADS to print the actual
  !                          number of profiles in stead of the complete
  !                          datastructure
  !  24-Mar-2011 J. de Kloe  phase out use of verbosity module
  !  29-Mar-2011 J. de Kloe  replaced all prints by logmsg() calls
  !  27-May-2011 J. de Kloe  add forgotten Start_of_Obs_DateTime field
  !                          and remove unused N_Meas field
  !  01-Sep-2011 J. de Kloe  more consistent use of N_range_gates constant
  !  13-Sep-2011 J. de Kloe  change counters for obs. to IntAus
  !  15-Feb-2012 J. de Kloe  adapt to changes in l2bc_datastructure
  !  16-Feb-2012 J. de kloe  simplify Get_ByteSize* functions
  !  20-Feb-2012 J. de Kloe  split from l2c_assimpcd_ads.F90
  !  03-Mar-2014 J. de Kloe  move to buffering file IO for binary files
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L2B_parameters, only: Obs_Type_undefined, GetObsTypeText
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type
  USE EE_CFI_Datatypes, only: IntAc, &
       IntAl, IntAul, c_bytelen_IntAul, maxlen_IntAul, &
       SetIntAul_or_Missing, &
       IntAs,  c_bytelen_IntAs,  maxlen_IntAs,  SetIntAs_or_Missing,  &
       missing_indicator_IntAs,  &
       IntAuc, c_bytelen_IntAuc, maxlen_IntAuc, SetIntAuc, &
       IntAus, c_bytelen_IntAus, maxlen_IntAus, SetIntAus_or_Missing, &
       missing_indicator_IntAus, &
       FAdoxy, c_bytelen_FAdoxy, SetFAdoFull_or_Missing, &
       missing_indicator_FAdoxy, &
       write_FAdoxy_to_bin_file,  read_FAdoxy_from_bin_file, &
       write_IntAuc_to_bin_file,  read_IntAuc_from_bin_file, &
       write_IntAus_to_bin_file,  read_IntAus_from_bin_file, &
       write_IntAul_to_bin_file,  read_IntAul_from_bin_file, &
       write_IntAs_to_bin_file,   read_IntAs_from_bin_file, &
       write_SpareBytes_to_bin_file, read_SpareBytes_from_bin_file, &
       DateTimeType,Construct_KVT_DateTime, DateTimeMissing, &
       InitDateTime, maxlen_DateTime_KVT, c_bytelen_DateTime, &
       write_DateTime_to_bin_file, read_DateTime_from_bin_file

  USE L2C_Common_AssimPCD, only: Assimilation_Model_PCD_Type, &
       Init_Assimilation_Model_PCD, AsciiWrite_Assim_Model_PCD, &
       GetByteSize_Assim_Model_PCD, Write_Assimilation_Model_PCD, &
       Read_Assimilation_Model_PCD

  ! support modules
  USE Logging, only: Init_Logging, logmsg, &
                     log_debug,log_info,log_progress,log_warn,log_error
  USE LunManager, only: fileunit_stdout, get_filename
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
                          error_writing_file
  USE AeolusConstants, only: N_range_gates
  !  #]
  !  #[ parameter and type definitions
  implicit none

  !---------------------------------------------------------------------
  !  #[ [disabled] datastructures for L2B_Input_Screening
  !---------------------------------------------------------------------


  ! this type should be phased out altogether I think.
  ! If the input files are corrupted, the reader will fail, 
  ! and report an error and no data will be processed from that file.
  ! In that case also no L2C product will be generated
  ! so this file-screening will never be used.
!  TYPE L2B_Input_Screening_Type
     !  #[
!     integer(IntAuc) :: L2B_Obs_Screening
!     integer(IntAuc) :: L2B_Obs_Screening_Flags1 ! to be defined later
!     integer(IntAuc) :: L2B_Obs_Screening_Flags2 ! to be defined later
!     integer(IntAuc) :: L2B_Obs_Screening_Flags3 ! to be defined later
!     integer(IntAuc) :: L2B_Obs_Screening_Flags4 ! to be defined later
!     integer(IntAuc) :: L2B_Obs_Screening_Flags5 ! to be defined later
     ! 20 spare bytes
!  END TYPE L2B_Input_Screening_Type

  ! possible values to be used inside the above enum type
  ! file reading related
!  integer(IntAuc), parameter :: L2B_File_OK       = 0
!  integer(IntAuc), parameter :: L2B_HDR_Corrupted = 1
!  integer(IntAuc), parameter :: L2B_DBL_Corrupted = 2
  ! etc 
    !  #]
  !  #]
  !---------------------------------------------------------------------
  !  #[ datastructures for L2C_Mie_Quality_Params
  !---------------------------------------------------------------------

  TYPE L2B_Mie_Obs_Screening_Type
     !  #[
     integer(IntAuc) :: L2B_Mie_Obs_QC ! enum field, see possible values below
     integer(IntAuc) :: L2B_Mie_Obs_QC_Flags
     ! 16 spare bytes
  END TYPE L2B_Mie_Obs_Screening_Type

  ! possible values to be used inside the above enum type
  integer(IntAuc), parameter :: L2B_Mie_Obs_OK               = 0
     !  #]

  TYPE L2C_Mie_Bin_QC_Type
     !  #[
     ! see sec. 4.3.5, table 63 of L2B/L2C-IODD, vers. 1.1, 21-Aug-2006
     TYPE(L2B_Mie_Obs_Screening_Type)  :: L2B_Mie_Obs_Screening
     TYPE(Assimilation_Model_PCD_Type) :: Assimilation_Model_PCD
     ! 10 spare bytes
  END TYPE L2C_Mie_Bin_QC_Type
     !  #]

  TYPE L2C_Mie_Quality_Params_Type
     !  #[
     integer(IntAuc) ::Obs_Type
     !
     ! Spare 1 (36 bytes reserved for Obs_Type_String)
     !
     TYPE(L2C_Mie_Bin_QC_Type) :: L2C_Mie_Bin_QC

  END TYPE L2C_Mie_Quality_Params_Type
     !  #]

  !  #]
  !---------------------------------------------------------------------

  TYPE L2C_Mie_AssimPCD_ADS_type 
     !  #[
     !type(DateTimeType)   :: Start_of_Obs_DateTime ! UTC
     ! replaced by:

     ! unique L2B wind result id for this L2C file
     integer(IntAul) :: wind_result_id

     !TYPE(L2B_Input_Screening_Type) :: L2B_Input_Screening
     TYPE(L2C_Mie_Quality_Params_Type) :: L2C_Mie_Quality_Params

     ! 20 spare bytes
  END TYPE L2C_Mie_AssimPCD_ADS_type
     !  #]

  !  #]
contains
  !---------------------------------------------------------------------
  ! [disabled] subroutines for the L2B_Input_Screening sub-datastructure    
  !---------------------------------------------------------------------
  !  #[

  !---------------------------------------------------------------------
!  subroutine Init_L2B_Input_Screening(L2B_Input_Scr, error_flag)
    !  #[
!    TYPE(L2B_Input_Screening_Type), intent(out) :: L2B_Input_Scr ! output
!    integer,                        intent(out) :: error_flag    ! output
!
!    error_flag = no_error
!
!    L2B_Input_Scr%L2B_Obs_Screening        = L2B_File_OK
!    L2B_Input_Scr%L2B_Obs_Screening_Flags1 = 0
!    L2B_Input_Scr%L2B_Obs_Screening_Flags2 = 0
!    L2B_Input_Scr%L2B_Obs_Screening_Flags3 = 0
!    L2B_Input_Scr%L2B_Obs_Screening_Flags4 = 0
!    L2B_Input_Scr%L2B_Obs_Screening_Flags5 = 0
!
!  end subroutine Init_L2B_Input_Screening
    !  #]
!  subroutine AsciiWrite_L2B_Input_Screening(&
!                                      L2B_Input_Screening,&
!                                      fileunit,prefix,&
!                                      error_flag)
    !  #[
!    TYPE(L2B_Input_Screening_type), intent(in)  :: L2B_Input_Screening ! input
!    integer,                        intent(in)  :: fileunit            ! input
!    character(len=*),               intent(in)  :: prefix              ! input
!    integer,                        intent(out) :: error_flag          ! output
!
!    ! local variables
!    character(len=maxlen_IntAuc)    :: str_IntAuc
!
!    call SetIntAuc(L2B_Input_Screening%L2B_Obs_Screening,str_IntAuc,error_flag)
!    if (error_flag .ne. no_error) return
!    write(fileunit,"(a)",err=999) &
!         trim(prefix)//"%L2B_Obs_Screening = "//trim(str_IntAuc)
!
!    call SetIntAuc(L2B_Input_Screening%L2B_Obs_Screening_Flags1,str_IntAuc,error_flag)
!    if (error_flag .ne. no_error) return
!    write(fileunit,"(a)",err=999) &
!         trim(prefix)//"%L2B_Obs_Screening_Flags1 = "//trim(str_IntAuc)
!
!    call SetIntAuc(L2B_Input_Screening%L2B_Obs_Screening_Flags2,str_IntAuc,error_flag)
!    if (error_flag .ne. no_error) return
!    write(fileunit,"(a)",err=999) &
!         trim(prefix)//"%L2B_Obs_Screening_Flags2 = "//trim(str_IntAuc)
!
!    call SetIntAuc(L2B_Input_Screening%L2B_Obs_Screening_Flags3,str_IntAuc,error_flag)
!    if (error_flag .ne. no_error) return
!    write(fileunit,"(a)",err=999) &
!         trim(prefix)//"%L2B_Obs_Screening_Flags3 = "//trim(str_IntAuc)
!
!    call SetIntAuc(L2B_Input_Screening%L2B_Obs_Screening_Flags4,str_IntAuc,error_flag)
!    if (error_flag .ne. no_error) return
!    write(fileunit,"(a)",err=999) &
!         trim(prefix)//"%L2B_Obs_Screening_Flags4 = "//trim(str_IntAuc)
!
!    call SetIntAuc(L2B_Input_Screening%L2B_Obs_Screening_Flags5,str_IntAuc,error_flag)
!    if (error_flag .ne. no_error) return
!    write(fileunit,"(a)",err=999) &
!         trim(prefix)//"%L2B_Obs_Screening_Flags5 = "//trim(str_IntAuc)
!
!    return
!
!999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_Input_Screening: "//&
!         "error while writing to outputfile: "//trim(get_filename(fileunit)))
!    error_flag = error_writing_file
!    return
!
!  end subroutine AsciiWrite_L2B_Input_Screening
    !  #]
!  function GetByteSize_L2B_Input_Screening() result(c_bytesize)
    !  #[
!    integer :: c_bytesize ! result
!
!    c_bytesize =   c_bytelen_IntAuc + &
!                 5*c_bytelen_IntAuc + &
!                 20 ! spare_bytes
!
!    ! typical sizes
!    ! memory size = 1+5    =  6 bytes
!    ! file   size = 1+5+20 = 26 bytes
!  end function GetByteSize_L2B_Input_Screening
    !  #]
!  subroutine Write_L2B_Inp_Screening(fileunit, &
!             L2B_Input_Scr, error_flag)
    !  #[
!    !  Writes the L2B_Input_Screening in binary format
!    
!!    integer,                        intent(in)  :: fileunit      ! input
!    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
!    TYPE(L2B_Input_Screening_Type), intent(in)  :: L2B_Input_Scr ! input
!    integer,                        intent(out) :: error_flag    ! output
!
!    ! local variable
!    integer :: nr_of_zero_bytes
!
!    !-----------------------------------
!    ! writing the L2B_Input_Scr elements
!    !-----------------------------------
!
!    error_flag = no_error
!    
!    ! fill with actual values
!    
!    ! L2B_Obs_Screening
!    ! integer(IntAuc) :: L2B_Obs_Screening
!    call write_IntAuc_to_bin_file(fileunit, &
!         L2B_Input_Scr%L2B_Obs_Screening,error_flag)
!    IF (error_flag .ne. no_error) goto 998
!    
!    ! L2B_Obs_Screening_Flags1
!    ! integer(IntAuc) :: L2B_Obs_Screening_Flags1 ! to be defined later
!    call write_IntAuc_to_bin_file(fileunit, &
!         L2B_Input_Scr%L2B_Obs_Screening_Flags1, error_flag)
!    IF (error_flag .ne. no_error) goto 998
!   
!    ! L2B_Obs_Screening_Flags2
!    ! integer(IntAuc) :: L2B_Obs_Screening_Flags2 ! to be defined later
!    call write_IntAuc_to_bin_file(fileunit, &
!         L2B_Input_Scr%L2B_Obs_Screening_Flags2, error_flag)
!    IF (error_flag .ne. no_error) goto 998
!    
!    ! L2B_Obs_Screening_Flags3
!    ! integer(IntAuc) :: L2B_Obs_Screening_Flags3 ! to be defined later
!    call write_IntAuc_to_bin_file(fileunit, &
!         L2B_Input_Scr%L2B_Obs_Screening_Flags3, error_flag)
!    IF (error_flag .ne. no_error) goto 998
!    
!    ! L2B_Obs_Screening_Flags4
!    ! integer(IntAuc) :: L2B_Obs_Screening_Flags4 ! to be defined later
!    call write_IntAuc_to_bin_file(fileunit, &
!         L2B_Input_Scr%L2B_Obs_Screening_Flags4, error_flag)
!    IF (error_flag .ne. no_error) goto 998
!    
!    ! L2B_Obs_Screening_Flags5
!    ! integer(IntAuc) :: L2B_Obs_Screening_Flags5 ! to be defined later
!    call write_IntAuc_to_bin_file(fileunit, &
!         L2B_Input_Scr%L2B_Obs_Screening_Flags5, error_flag)
!    IF (error_flag .ne. no_error) goto 998
!    
!    ! 20 spare bytes
!    nr_of_zero_bytes = 20
!    call write_SpareBytes_to_bin_file(fileunit,nr_of_zero_bytes,error_flag)
!    IF (error_flag .ne. no_error) goto 998
!    
!    return
! 
!998 call logmsg(log_error,"ABORTING subroutine Write_L2B_Inp_Screening")
!    return
!
!  end subroutine Write_L2B_Inp_Screening
    !  #]
!  subroutine Read_L2B_Inp_Screening(fileunit, &
!             L2B_Input_Scr, error_flag)
    !  #[
!!    integer,                        intent(in)  :: fileunit
!    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
!    TYPE(L2B_Input_Screening_Type), intent(inout):: L2B_Input_Scr
!    integer,                        intent(out) :: error_flag
!
!    ! local variable
!    integer :: nr_of_zero_bytes
!
!    !-----------------------------------
!    ! reading the L2B_Input_Scr elements
!    !-----------------------------------
!
!    error_flag = no_error
!   
!    ! fill with actual values
!    
!    ! L2B_Obs_Screening
!    ! integer(IntAuc) :: L2B_Obs_Screening
!    call read_IntAuc_from_bin_file(fileunit, &
!         L2B_Input_Scr%L2B_Obs_Screening,error_flag)
!    IF (error_flag .ne. no_error) goto 998
!    
!    ! L2B_Obs_Screening_Flags1
!    ! integer(IntAuc) :: L2B_Obs_Screening_Flags1 ! to be defined later
!    call read_IntAuc_from_bin_file(fileunit, &
!         L2B_Input_Scr%L2B_Obs_Screening_Flags1, error_flag)
!    IF (error_flag .ne. no_error) goto 998
!    
!    ! L2B_Obs_Screening_Flags2
!    ! integer(IntAuc) :: L2B_Obs_Screening_Flags2 ! to be defined later
!    call read_IntAuc_from_bin_file(fileunit, &
!         L2B_Input_Scr%L2B_Obs_Screening_Flags2, error_flag)
!    IF (error_flag .ne. no_error) goto 998
!   
!    ! L2B_Obs_Screening_Flags3
!    ! integer(IntAuc) :: L2B_Obs_Screening_Flags3 ! to be defined later
!    call read_IntAuc_from_bin_file(fileunit, &
!         L2B_Input_Scr%L2B_Obs_Screening_Flags3, error_flag)
!    IF (error_flag .ne. no_error) goto 998
!    
!    ! L2B_Obs_Screening_Flags4
!    ! integer(IntAuc) :: L2B_Obs_Screening_Flags4 ! to be defined later
!    call read_IntAuc_from_bin_file(fileunit, &
!         L2B_Input_Scr%L2B_Obs_Screening_Flags4, error_flag)
!    IF (error_flag .ne. no_error) goto 998
!    
!    ! L2B_Obs_Screening_Flags5
!    ! integer(IntAuc) :: L2B_Obs_Screening_Flags5 ! to be defined later
!    call read_IntAuc_from_bin_file(fileunit, &
!         L2B_Input_Scr%L2B_Obs_Screening_Flags5, error_flag)
!    IF (error_flag .ne. no_error) goto 998
!    
!    ! 20 spare bytes
!    nr_of_zero_bytes = 20
!    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
!    IF (error_flag .ne. no_error) goto 998
!
!    return
!
!998 call logmsg(log_error,"ABORTING subroutine Read_L2B_Inp_Screening")
!    return
!
!  end subroutine Read_L2B_Inp_Screening
    !  #]

  !  #]
  !---------------------------------------------------------------------
  ! subroutines for the L2C_Mie_Quality_Params sub-datastructure
  !---------------------------------------------------------------------
  !  #[

  !---------------------------------------------------------------------
  subroutine Init_L2B_Mie_Obs_Screening(L2B_Mie_Obs_Screening)
    !  #[
    TYPE(L2B_Mie_Obs_Screening_Type), &
         intent(out) :: L2B_Mie_Obs_Screening ! output

    L2B_Mie_Obs_Screening%L2B_Mie_Obs_QC       = L2B_Mie_Obs_OK
    L2B_Mie_Obs_Screening%L2B_Mie_Obs_QC_Flags = 0

  end subroutine Init_L2B_Mie_Obs_Screening
    !  #]
  subroutine AsciiWrite_L2B_Mie_Obs_Screen(L2B_Mie_Obs_Screening,&
                                           fileunit,prefix,error_flag)
    !  #[
    TYPE(L2B_Mie_Obs_Screening_type), &
         intent(in)  :: L2B_Mie_Obs_Screening ! input
    integer,                  intent(in)  :: fileunit         ! input
    character(len=*),         intent(in)  :: prefix           ! input
    integer,                  intent(out) :: error_flag       ! output

    ! local variables
    character(len=maxlen_IntAuc)    :: str_IntAuc

    call SetIntAuc(L2B_Mie_Obs_Screening%L2B_Mie_Obs_QC,&
                   str_IntAuc,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L2B_Mie_Obs_QC = "//trim(str_IntAuc)

    call SetIntAuc(L2B_Mie_Obs_Screening%L2B_Mie_Obs_QC_Flags,&
                   str_IntAuc,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L2B_Mie_Obs_QC_Flags = "//trim(str_IntAuc)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_Mie_Obs_Screen: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_Mie_Obs_Screen
    !  #]
  function GetByteSize_L2B_Mie_Obs_Scr() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_IntAuc + & ! L2B_Mie_Obs_QC
                 c_bytelen_IntAuc + & ! L2B_Mie_Obs_QC_Flags
                 16                   ! Spare_1

    ! typical sizes
    ! memory size = 2*2    =  4 bytes
    ! file   size = 2*1+16 = 18 bytes

  end function GetByteSize_L2B_Mie_Obs_Scr
    !  #]
  subroutine Write_L2B_Mie_Obs_Screening(fileunit, &
             L2B_Mie_Obs_Screening, error_flag)
    !  #[
    !integer,     intent(in)  :: fileunit              ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Mie_Obs_Screening_Type), &
                 intent(in)  :: L2B_Mie_Obs_Screening ! input
    integer,     intent(out) :: error_flag            ! output

    ! local variable
    integer :: nr_of_zero_bytes

    error_flag = no_error
    
    call write_IntAuc_to_bin_file(fileunit, &
         L2B_Mie_Obs_Screening%L2B_Mie_Obs_QC,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_IntAuc_to_bin_file(fileunit, &
         L2B_Mie_Obs_Screening%L2B_Mie_Obs_QC_Flags, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! 16 spare bytes
    nr_of_zero_bytes = 16
    call write_SpareBytes_to_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    return

998 call logmsg(log_error,"ABORTING subroutine Write_L2B_Mie_Obs_Screening")
    return

  end subroutine Write_L2B_Mie_Obs_Screening
    !  #]
  subroutine Read_L2B_Mie_Obs_Screening(fileunit, &
             L2B_Mie_Obs_Screening, error_flag)
    !  #[
    !integer,     intent(in)   :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Mie_Obs_Screening_Type), &
                 intent(inout):: L2B_Mie_Obs_Screening
    integer,     intent(out)  :: error_flag

    ! local variable
    integer :: nr_of_zero_bytes

    error_flag = no_error
    
    call read_IntAuc_from_bin_file(fileunit, &
         L2B_Mie_Obs_Screening%L2B_Mie_Obs_QC,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_IntAuc_from_bin_file(fileunit, &
         L2B_Mie_Obs_Screening%L2B_Mie_Obs_QC_Flags, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! 16 spare bytes
    nr_of_zero_bytes = 16
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_L2B_Mie_Obs_Screening")
    return

  end subroutine Read_L2B_Mie_Obs_Screening
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_L2C_Mie_Bin_QC(L2C_Mie_Bin_QC)
    !  #[
    TYPE(L2C_Mie_Bin_QC_Type), intent(out) :: L2C_Mie_Bin_QC ! output

    call Init_L2B_Mie_Obs_Screening(L2C_Mie_Bin_QC%L2B_Mie_Obs_Screening)
    call Init_Assimilation_Model_PCD(L2C_Mie_Bin_QC%Assimilation_Model_PCD)

  end subroutine Init_L2C_Mie_Bin_QC
    !  #]
  subroutine AsciiWrite_L2C_Mie_Bin_QC(L2C_Mie_Bin_QC,&
                                       fileunit,prefix,error_flag)
    !  #[
    TYPE(L2C_Mie_Bin_QC_type),intent(in)  :: L2C_Mie_Bin_QC   ! input
    integer,                  intent(in)  :: fileunit         ! input
    character(len=*),         intent(in)  :: prefix           ! input
    integer,                  intent(out) :: error_flag       ! output

    error_flag = no_error

    call AsciiWrite_L2B_Mie_Obs_Screen(&
         L2C_Mie_Bin_QC%L2B_Mie_Obs_Screening, fileunit, &
         trim(prefix)//"%L2B_Mie_Obs_Screening",error_flag)
    IF (error_flag .ne. no_error) goto 999

    call AsciiWrite_Assim_Model_PCD(&
         L2C_Mie_Bin_QC%Assimilation_Model_PCD, fileunit, &
         trim(prefix)//"%Assimilation_Model_PCD",error_flag)
    IF (error_flag .ne. no_error) goto 999

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2C_Mie_Bin_QC: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2C_Mie_Bin_QC
    !  #]
  function GetByteSize_L2C_Mie_Bin_QC() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = GetByteSize_L2B_Mie_Obs_Scr() + &
                 GetByteSize_Assim_Model_PCD() + &
                 10_IntAl ! spare_bytes

    ! typical sizes
    ! memory size =  4+38    = 42 bytes
    ! file   size = 18+66+10 = 94 bytes

  end function GetByteSize_L2C_Mie_Bin_QC
    !  #]
  subroutine Write_L2C_Mie_Bin_QC(fileunit, &
             L2C_Mie_Bin_QC, error_flag)
    !  #[
    !integer,                   intent(in)  :: fileunit       ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2C_Mie_Bin_QC_Type), intent(in)  :: L2C_Mie_Bin_QC ! input
    integer,                   intent(out) :: error_flag     ! output

    ! local variables
    integer :: nr_of_zero_bytes

    error_flag = no_error

    call Write_L2B_Mie_Obs_Screening(fileunit,&
         L2C_Mie_Bin_QC%L2B_Mie_Obs_Screening, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Write_Assimilation_Model_PCD(fileunit,&
         L2C_Mie_Bin_QC%Assimilation_Model_PCD, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 10 spare bytes
    nr_of_zero_bytes = 10
    call write_SpareBytes_to_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_L2C_Mie_Bin_QC")
    return

  end subroutine Write_L2C_Mie_Bin_QC
    !  #]
  subroutine Read_L2C_Mie_Bin_QC(fileunit, &
             L2C_Mie_Bin_QC, error_flag)
    !  #[
    !integer,                      intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2C_Mie_Bin_QC_Type), intent(inout):: L2C_Mie_Bin_QC
    integer,                      intent(out) :: error_flag

    ! local variables
    integer :: nr_of_zero_bytes

    error_flag = no_error

    call Read_L2B_Mie_Obs_Screening(fileunit,&
         L2C_Mie_Bin_QC%L2B_Mie_Obs_Screening, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Read_Assimilation_Model_PCD(fileunit,&
         L2C_Mie_Bin_QC%Assimilation_Model_PCD, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 10 spare bytes
    nr_of_zero_bytes = 10
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_L2C_Mie_Bin_QC")
    return

  end subroutine Read_L2C_Mie_Bin_QC
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_L2C_Mie_Quality_Params(L2C_Mie_Quality_Params)
    !  #[
    TYPE(L2C_Mie_Quality_Params_Type), &
             intent(out) :: L2C_Mie_Quality_Params ! output

    L2C_Mie_Quality_Params%Obs_Type = Obs_Type_undefined

    call Init_L2C_Mie_Bin_QC(L2C_Mie_Quality_Params%L2C_Mie_Bin_QC)

  end subroutine Init_L2C_Mie_Quality_Params
    !  #]
  subroutine AsciiWrite_L2C_Mie_Qual_Params(&
                                      L2C_Mie_Quality_Params,&
                                      fileunit,prefix,error_flag)
    !  #[
    TYPE(L2C_Mie_Quality_Params_type), &
                      intent(in)  :: L2C_Mie_Quality_Params ! input
    integer,          intent(in)  :: fileunit         ! input
    character(len=*), intent(in)  :: prefix           ! input
    integer,          intent(out) :: error_flag       ! output

    ! local variables
    character(len=maxlen_IntAuc)   :: str_IntAuc

    call SetIntAuc(L2C_Mie_Quality_Params%Obs_Type,str_IntAuc,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Obs_Type = "//trim(str_IntAuc)//" ("//&
         trim(GetObsTypeText(int(L2C_Mie_Quality_Params%Obs_Type)))//")"

    call AsciiWrite_L2C_Mie_Bin_QC(&
         L2C_Mie_Quality_Params%L2C_Mie_Bin_QC, fileunit, &
         trim(prefix)//"%L2C_Mie_Bin_QC", error_flag)
    IF (error_flag .ne. no_error) goto 999

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2C_Mie_Qual_Params: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2C_Mie_Qual_Params
    !  #]
  function GetByteSize_L2C_Mie_Qual_Params() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_IntAuc + &
                 36 + & ! 36 spare bytes
                 GetByteSize_L2C_Mie_Bin_QC()

    ! typical sizes
    ! memory size = 2+   42 =  44 bytes
    ! file   size = 1+36+94 = 131 bytes

  end function GetByteSize_L2C_Mie_Qual_Params
    !  #]
  subroutine Write_L2C_Mie_Quality_Params(fileunit, &
             L2C_Mie_Quality_Params,error_flag)
    !  #[
    !integer,     intent(in)  :: fileunit               ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2C_Mie_Quality_Params_Type), &
                 intent(in)  :: L2C_Mie_Quality_Params ! input
    integer,     intent(out) :: error_flag             ! output

    ! local variables
    integer :: nr_of_zero_bytes

    error_flag = no_error

    ! Obs_Type
    call write_IntAuc_to_bin_file(fileunit, L2C_Mie_Quality_Params%Obs_Type,&
                                  error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 36 spare bytes                                                            
    nr_of_zero_bytes = 36
    call write_SpareBytes_to_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Write_L2C_Mie_Bin_QC(fileunit, &
         L2C_Mie_Quality_Params%L2C_Mie_Bin_QC, error_flag)
    if (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_L2C_Mie_Quality_Params")
    return

  end subroutine Write_L2C_Mie_Quality_Params
    !  #]
  subroutine Read_L2C_Mie_Quality_Params(fileunit, &
             L2C_Mie_Quality_Params, error_flag)
    !  #[
    !integer, intent(in)  :: fileunit               ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2C_Mie_Quality_Params_Type), &
             intent(out) :: L2C_Mie_Quality_Params ! output
    integer, intent(out) :: error_flag             ! output

    ! local variables
    integer :: nr_of_zero_bytes

    error_flag = no_error

    ! Obs_Type
    call read_IntAuc_from_bin_file(fileunit, &
              L2C_Mie_Quality_Params%Obs_Type,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 36 spare bytes                                                            
    nr_of_zero_bytes = 36
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Read_L2C_Mie_Bin_QC(fileunit, &
         L2C_Mie_Quality_Params%L2C_Mie_Bin_QC, error_flag)
    if (error_flag .ne. no_error) goto 998
    
    return

998 call logmsg(log_error,"ABORTING subroutine Read_L2C_Mie_Quality_Params")
    return

  end subroutine Read_L2C_Mie_Quality_Params
    !  #]

  !  #]
  !---------------------------------------------------------------------
  ! subroutines for the L2C_AssimPCD_ADS datastructure    
  !---------------------------------------------------------------------
  !  #[
  subroutine Init_L2C_Mie_AssimPCD_ADS(L2C_Mie_AssimPCD_ADS)
    !  #[
    TYPE(L2C_Mie_AssimPCD_ADS_type), &
         intent(out):: L2C_Mie_AssimPCD_ADS  ! input/output

    L2C_Mie_AssimPCD_ADS%wind_result_id = 0

    !call Init_L2B_Input_Screening(L2C_Mie_AssimPCD_ADS%L2B_Input_Screening)

    call Init_L2C_Mie_Quality_Params(&
         L2C_Mie_AssimPCD_ADS%L2C_Mie_Quality_Params)

  end subroutine Init_L2C_Mie_AssimPCD_ADS
    !  #]
  subroutine Print_L2C_Mie_AssimPCD_ADS(L2C_Mie_AssimPCD_ADS,prefix,&
                                        error_flag)
    !  #[
    TYPE(L2C_Mie_AssimPCD_ADS_Type), &
                      intent(in)  :: L2C_Mie_AssimPCD_ADS ! input
    character(len=*), intent(in)  :: prefix               ! input
    integer,          intent(out) :: error_flag           ! output

    call AsciiWrite_L2C_Mie_AssimPCD_ADS(L2C_Mie_AssimPCD_ADS,&
                                         fileunit_stdout,prefix,error_flag)

  end subroutine Print_L2C_Mie_AssimPCD_ADS
    !  #]
  subroutine AsciiWrite_L2C_Mie_AssimPCD_ADS(L2C_Mie_AssimPCD_ADS,&
                                             fileunit,prefix,error_flag)
    !  #[
    TYPE(L2C_Mie_AssimPCD_ADS_type), &
                      intent(in)  :: L2C_Mie_AssimPCD_ADS ! input
    integer,          intent(in)  :: fileunit             ! input
    character(len=*), intent(in)  :: prefix               ! input
    integer,          intent(out) :: error_flag           ! output

    ! local variables
    character(len=maxlen_IntAul) :: str_IntAul

    error_flag = no_error

    call SetIntAul_or_Missing(L2C_Mie_AssimPCD_ADS%wind_result_id, &
                              str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%wind_result_id = "//trim(str_IntAul)

    !call AsciiWrite_L2B_Input_Screening(&
    !     L2C_AssimPCD_ADS%L2B_Input_Screening, fileunit, &
    !     trim(prefix)//"%L2B_Input_Screening",error_flag)
    !IF (error_flag .ne. no_error) goto 999

    call AsciiWrite_L2C_Mie_Qual_Params(&
         L2C_Mie_AssimPCD_ADS%L2C_Mie_Quality_Params, fileunit, &
         trim(prefix)//"%L2C_Mie_Quality_Params", error_flag)
    IF (error_flag .ne. no_error) goto 999

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2C_Mie_AssimPCD_DS: "//&
         "error while writing to outputfile: "//get_filename(fileunit))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2C_Mie_AssimPCD_ADS
    !  #]
  function GetByteSize_L2C_Mie_AssPCD_ADS() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_IntAul + &
!                 GetByteSize_L2B_Input_Screening() + &
                 GetByteSize_L2C_Mie_Qual_Params() + &
                 20 ! spare_bytes

    ! typical sizes
    ! memory size = 8+ 44    =  52 bytes
    ! file   size = 4+131+20 = 155 bytes

  end function GetByteSize_L2C_Mie_AssPCD_ADS
    !  #]
  subroutine Write_L2C_Mie_AssimPCD_ADS(fileunit,L2C_Mie_AssimPCD_ADS,&
                                        error_flag)
    !  #[
    !integer, intent(in)  :: fileunit             ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2C_Mie_AssimPCD_ADS_type), &
             intent(in)  :: L2C_Mie_AssimPCD_ADS ! input
    integer, intent(out) :: error_flag           ! output

    ! local variables
    integer :: nr_of_zero_bytes

    error_flag = no_error

    call write_IntAul_to_bin_file(fileunit, &
         L2C_Mie_AssimPCD_ADS%wind_result_id,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    !call Write_L2B_Inp_Screening(fileunit, &
    !     L2C_Mie_AssimPCD_ADS%L2B_Input_Screening, error_flag)
    !IF (error_flag .ne. no_error) goto 998

    call Write_L2C_Mie_Quality_Params(fileunit, &
         L2C_Mie_AssimPCD_ADS%L2C_Mie_Quality_Params, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 20 spare bytes
    nr_of_zero_bytes = 20
    call write_SpareBytes_to_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call  logmsg(log_error,"ABORTING subroutine Write_L2C_Mie_AssimPCD_ADS")
    return

  end subroutine Write_L2C_Mie_AssimPCD_ADS
    !  #]
  subroutine Read_L2C_Mie_AssimPCD_ADS(fileunit,L2C_Mie_AssimPCD_ADS,&
                                       error_flag)
    !  #[
    !integer, intent(in)  :: fileunit             ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2C_Mie_AssimPCD_ADS_type), &
             intent(out) :: L2C_Mie_AssimPCD_ADS ! output
    integer, intent(out) :: error_flag           ! output

    ! local variables
    integer :: nr_of_zero_bytes

    error_flag = no_error

    call read_IntAul_from_bin_file(fileunit, &
         L2C_Mie_AssimPCD_ADS%wind_result_id,error_flag)
    IF (error_flag .ne. no_error) goto 998

    !call Read_L2B_Inp_Screening(fileunit, &
    !     L2C_Mie_AssimPCD_ADS%L2B_Input_Screening, &
    !     error_flag)
    !IF (error_flag .ne. no_error) goto 998

    call Read_L2C_Mie_Quality_Params(fileunit, &
         L2C_Mie_AssimPCD_ADS%L2C_Mie_Quality_Params, &
         error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 20 spare bytes
    nr_of_zero_bytes = 20
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_L2C_Mie_AssimPCD_ADS")
    return

  end subroutine Read_L2C_Mie_AssimPCD_ADS
    !  #]
  !  #]
  !---------------------------------------------------------------------
end module L2C_Mie_AssimPCD_ADS
