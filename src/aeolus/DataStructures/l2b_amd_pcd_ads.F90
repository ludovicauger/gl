module L2B_AMD_PCD_ADS
  !  #[ Documentation
  !
  !     a module to handle the L2B Product Confidence Data 
  !     for the AuxMet data input file.
  !     as defined in AE-IF_ECMWF-L2BP-001 (L2B IODD), version ... 
  !     sec. ..., 
  !
  !  History
  !  23-Nov-2011 J. de Kloe  split from l2b_pcd_ads.F90
  !  16-Feb-2012 J. de kloe  simplify Get_ByteSize* functions
  !  23-Feb-2012 J. de Kloe  adapt to changes in l2bc_datastructure
  !  28-Feb-2012 J. de Kloe  phase out usage of Nmeas
  !  07-Mar-2012 J. de Kloe  clean-up, move collocations part to brc_pcd
  !  22-Mar-2012 J. de Kloe  remove some obsolete code
  !  03-Mar-2014 J. de Kloe  move to buffering file IO for binary files
  !
  !  #]
  !  #[ Modules used
  USE l2b_auxpar_datastructure, only: get_scat_ratio_method_text, &
                                      Scat_Ratio_Undefined
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type
  USE EE_CFI_Datatypes, only: &
       FAdoxy, c_bytelen_FAdoxy,   SetFAdoFull_or_Missing, &
       missing_indicator_FAdoxy, &
       IntAl, &
       IntAus, c_bytelen_IntAus,  maxlen_IntAus,  SetIntAus,  &
       IntAuc, c_bytelen_IntAuc, maxlen_IntAuc, SetIntAuc, &
       maxlen_IntAucFlags, SetIntAucFlags, &
       write_IntAs_to_bin_file,  read_IntAs_from_bin_file,  &
       write_IntAus_to_bin_file, read_IntAus_from_bin_file,  &
       write_IntAuc_to_bin_file, read_IntAuc_from_bin_file, &
       write_FAdoxy_to_bin_file, read_FAdoxy_from_bin_file, &
       write_SpareBytes_to_bin_file, read_SpareBytes_from_bin_file, &
       DateTimeType,Construct_KVT_DateTime, DateTimeMissing, &
       InitDateTime, maxlen_DateTime_KVT, c_bytelen_DateTime, &
       write_DateTime_to_bin_file, read_DateTime_from_bin_file

  ! support modules
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE ErrorHandler, only: no_error, error_programming, error_allocate,&
                          error_writing_file
  USE LunManager, only: fileunit_stdout, get_filename
  USE AeolusConstants, only: N_range_gates
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  !  #]
  !  #[ parameter and type definitions
  implicit none
  !---------------------------------------------------------------------
  ! datastructures for L2B_AMD_Screening
  !---------------------------------------------------------------------
  TYPE L2B_AMD_Screening_Type
     !  #[ see table ... in section ... of the iodd
     integer(IntAuc) :: L2B_AMD_Screening_QC ! enum field
     integer(IntAuc) :: L2B_AMD_Screening_QC_Flags ! to be defined later
     ! 20 spare bytes
  END TYPE L2B_AMD_Screening_Type

  ! possible values to be used inside the above enum type
  ! see table ... in section ... of the iodd
  integer(IntAuc), parameter :: L2B_AMD_OK               = 0
  integer(IntAuc), parameter :: L2B_AMD_Corrupt_Profile  = 1
  integer(IntAuc), parameter :: L2B_AMD_Unlikely_Profile = 2
  ! this is our missing value, its not defined in the iodd
  integer(IntAuc), parameter :: L2B_AMD_Undefined        = 255
     !  #]

  TYPE L2B_AMD_PCD_ADS_type 
     !  #[ see table ... in section ... of the iodd
     type(DateTimeType) :: Start_of_Obs_DateTime    ! UTC
     
     TYPE(L2B_AMD_Screening_Type) :: L2B_AMD_Screening
     ! 20 spare bytes
  END TYPE L2B_AMD_PCD_ADS_type
     !  #]

  !  #]
contains
  !---------------------------------------------------------------------
  subroutine Init_L2B_AMD_Screening(L2B_AMD_Screening)
    !  #[
    TYPE(L2B_AMD_Screening_Type), intent(out) :: L2B_AMD_Screening

    L2B_AMD_Screening%L2B_AMD_Screening_QC       = L2B_AMD_Undefined
    L2B_AMD_Screening%L2B_AMD_Screening_QC_Flags = 0

  end subroutine Init_L2B_AMD_Screening
    !  #]
  subroutine Print_L2B_AMD_Screening(L2B_AMD_Screening,prefix,error_flag)
    !  #[
    TYPE(L2B_AMD_Screening_Type), intent(in)  :: L2B_AMD_Screening ! input
    character(len=*),             intent(in)  :: prefix     ! input
    integer,                      intent(out) :: error_flag ! output

    call AsciiWrite_L2B_AMD_Screening(L2B_AMD_Screening,fileunit_stdout,&
                                      prefix,error_flag)

  end subroutine Print_L2B_AMD_Screening
    !  #]
  subroutine AsciiWrite_L2B_AMD_Screening(L2B_AMD_Screening,fileunit,&
                                          prefix,error_flag)
    !  #[
    TYPE(L2B_AMD_Screening_Type), intent(in)  :: L2B_AMD_Screening
    integer,                      intent(in)  :: fileunit   ! input
    character(len=*),             intent(in)  :: prefix     ! input
    integer,                      intent(out) :: error_flag ! output

    ! local variable
    character(len=maxlen_IntAuc)      :: str_IntAuc
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags

    error_flag = no_error

    if ( L2B_AMD_Screening%L2B_AMD_Screening_QC .eq. L2B_AMD_Undefined) then
       str_IntAuc = "[mi]"
    else
       call SetIntAuc(L2B_AMD_Screening%L2B_AMD_Screening_QC,&
                      str_IntAuc,error_flag)
       IF (error_flag .ne. no_error) return
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L2B_AMD_Screening_QC = "//trim(str_IntAuc)

    call SetIntAucFlags(L2B_AMD_Screening%L2B_AMD_Screening_QC_Flags,&
                        str_IntAucFlags,error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L2B_AMD_Screening_QC_Flags = "//trim(str_IntAucFlags)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_AMD_Screening: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_AMD_Screening
    !  #]
  subroutine Write_L2B_AMD_Screening(fileunit, L2B_AMD_Screening, error_flag)
    !  #[
    !integer,                      intent(in)  :: fileunit          ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_AMD_Screening_Type), intent(in)  :: L2B_AMD_Screening ! input
    integer,                      intent(out) :: error_flag        ! output

    ! local variables
    integer :: nr_spare_bytes

    error_flag = no_error
    
    call write_IntAuc_to_bin_file(fileunit, &
         L2B_AMD_Screening%L2B_AMD_Screening_QC,error_flag)
    IF (error_flag .ne. no_error) goto 998
       
    call write_IntAuc_to_bin_file(fileunit, &
         L2B_AMD_Screening%L2B_AMD_Screening_QC_Flags, error_flag)
    IF (error_flag .ne. no_error) goto 998
       
    ! 20 spare bytes
    nr_spare_bytes = 20
    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_L2B_AMD_Screening")
    return

  end subroutine Write_L2B_AMD_Screening
    !  #]
  subroutine Read_L2B_AMD_Screening(fileunit, L2B_AMD_Screening, error_flag)
    !  #[
    !  P. Poli     10-01-2006 Original code
    !integer,                      intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_AMD_Screening_Type), intent(inout) :: L2B_AMD_Screening
    integer,                      intent(out)   :: error_flag

    ! local variable
    integer :: nr_spare_bytes

    error_flag = no_error

    call read_IntAuc_from_bin_file(fileunit, &
         L2B_AMD_Screening%L2B_AMD_Screening_QC,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_IntAuc_from_bin_file(fileunit, &
         L2B_AMD_Screening%L2B_AMD_Screening_QC_Flags, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! 20 spare bytes
    nr_spare_bytes = 20
    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_L2B_AMD_Screening")
    return

  end subroutine Read_L2B_AMD_Screening
    !  #]
  function GetByteSize_L2B_AMD_Screening() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 2*c_bytelen_IntAuc + 20 ! spare_bytes

    ! typical sizes
    ! memory size = 2*2    =  4 bytes
    ! file   size = 2*1+20 = 22 bytes
  end function GetByteSize_L2B_AMD_Screening
    !  #]
  !---------------------------------------------------------------------
  ! subroutines for the L2B_AMD_PCD_ADS datastructure    
  !---------------------------------------------------------------------
  subroutine Init_L2B_AMD_PCD_ADS(L2B_AMD_PCD_ADS)
    !  #[
    TYPE(L2B_AMD_PCD_ADS_type), intent(out) :: L2B_AMD_PCD_ADS  ! output

    call InitDateTime(L2B_AMD_PCD_ADS%Start_of_Obs_DateTime)
    call Init_L2B_AMD_Screening(L2B_AMD_PCD_ADS%L2B_AMD_Screening)

  end subroutine Init_L2B_AMD_PCD_ADS
    !  #]
  subroutine Print_L2B_AMD_PCD_ADS(L2B_AMD_PCD_ADS,prefix,error_flag)
    !  #[
    TYPE(L2B_AMD_PCD_ADS_type), intent(in)  :: L2B_AMD_PCD_ADS ! input
    character(len=*),           intent(in)  :: prefix      ! input
    integer,                    intent(out) :: error_flag  ! output

    call AsciiWrite_L2B_AMD_PCD_ADS(L2B_AMD_PCD_ADS,fileunit_stdout,prefix,&
                                    error_flag)

  end subroutine Print_L2B_AMD_PCD_ADS
    !  #]
  subroutine AsciiWrite_L2B_AMD_PCD_ADS(L2B_AMD_PCD_ADS,fileunit,prefix,&
                                        error_flag)
    !  #[
    TYPE(L2B_AMD_PCD_ADS_type), intent(in)  :: L2B_AMD_PCD_ADS !  input
    integer,                    intent(in)  :: fileunit   ! input
    character(len=*),           intent(in)  :: prefix     ! input
    integer,                    intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_DateTime_KVT) :: str_DateTime

    error_flag = no_error

    if (DateTimeMissing(L2B_AMD_PCD_ADS%start_of_obs_datetime)) then
       str_DateTime = "[missing]"
    else
       str_DateTime = &
            Construct_KVT_DateTime(L2B_AMD_PCD_ADS%start_of_obs_datetime)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_of_obs_datetime = "//trim(str_DateTime)

    call AsciiWrite_L2B_AMD_Screening(L2B_AMD_PCD_ADS%L2B_AMD_Screening,&
         fileunit,trim(prefix)//"%L2B_AMD_Screening",error_flag)
    IF (error_flag .ne. no_error) return

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_AMD_PCD_ADS: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_AMD_PCD_ADS
    !  #]
  subroutine Write_L2B_AMD_PCD_ADS(fileunit,L2B_AMD_PCD_ADS,&
                                   error_flag)
    !  #[
    !integer,                    intent(in)  :: fileunit        ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_AMD_PCD_ADS_type), intent(in)  :: L2B_AMD_PCD_ADS ! input
    integer,                    intent(out) :: error_flag      ! output

    ! local variables
    integer :: nr_spare_bytes

    error_flag = no_error

    ! Start_of_Obs_DateTime
    call write_DateTime_to_bin_file(fileunit, &
         L2B_AMD_PCD_ADS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! L2B_AMD_Screening
    call Write_L2B_AMD_Screening(fileunit, &
         L2B_AMD_PCD_ADS%L2B_AMD_Screening, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 20 spare bytes
    nr_spare_bytes = 20
    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_L2B_AMD_PCD_ADS")
    return

  end subroutine Write_L2B_AMD_PCD_ADS
    !  #]
  subroutine Read_L2B_AMD_PCD_ADS(fileunit,L2B_AMD_PCD_ADS,error_flag)
    !  #[
    !integer,                    intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_AMD_PCD_ADS_type), intent(inout) :: L2B_AMD_PCD_ADS
    integer,                    intent(out)   :: error_flag

    ! local variables
    integer :: nr_spare_bytes

    error_flag = no_error

    ! Start_of_Obs_DateTime
    call read_DateTime_from_bin_file(fileunit,&
              L2B_AMD_PCD_ADS%Start_of_Obs_DateTime,error_flag)

    ! L2B_AMD_Screening
    call Read_L2B_AMD_Screening(fileunit, &
                                L2B_AMD_PCD_ADS%L2B_AMD_Screening, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 20 spare bytes
    nr_spare_bytes = 20
    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_L2B_AMD_PCD_ADS")
    return

  end subroutine Read_L2B_AMD_PCD_ADS
    !  #]
  function GetByteSize_L2B_AMD_PCD_ADS() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_DateTime + &
                 GetByteSize_L2B_AMD_Screening() + &
                 20 ! spare_bytes

    ! typical sizes:
    ! memory:  20 +4      = 24 bytes
    ! file:    12 +22 +20 = 54 bytes

  end function GetByteSize_L2B_AMD_PCD_ADS
    !  #]
  !---------------------------------------------------------------------
end module L2B_AMD_PCD_ADS
