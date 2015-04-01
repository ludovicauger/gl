module L2C_MieVec_MDS
  !  #[ Documentation
  !
  !     a module to handle the L2C Mie VecWind Measurement dataset
  !     as defined inAE-IF_ECMWF-L2BP-001 (L2B/L2C IODD), version 1.40 
  !     section 4.3.6 (dated 28-Feb-2009)
  !     
  !
  !     Written by David Tan, ECMWF
  !     Based on l2b_mie_mds.F90 by  J. de Kloe, KNMI 
  !                              and P. Poli,    Meteo-France
  ! Modifications:
  ! 04-Jul-2006 David Tan   Original version
  ! 02-Mar-2007 J. de Kloe  adapted to parameter type change in call to 
  !                         GetObsTypeText()
  ! 05-Mar-2007 J. de Kloe  adapted to IODD change, 
  !                         and added getBytesize functions
  ! 15-Mar-2007 J. de Kloe  removed use of SummaryVars
  ! 19-Mar-2007 J. de Kloe  added AsciiWrite routines
  ! 23-Apr-2007 J. de Kloe  phase out fillwithzero code
  ! 09-Jan-2007 J. de Kloe  added check for missing_DateTime_KVT
  ! 16-Jan-2008 J. de Kloe  phase out integer kind i_ 
  ! 28-Mar-2011 J. de Kloe  wire print to asciiwrite subroutines
  ! 29-Mar-2011 J. de Kloe  replaced all prints by logmsg() calls
  ! 27-May-2011 J. de Kloe  remove unused N_Meas field
  ! 01-Sep-2011 J. de Kloe  more consistent use of N_range_gates constant
  ! 13-Sep-2011 J. de Kloe  change counters for obs. to IntAus
  ! 15-Feb-2012 J. de Kloe  adapt to changes in l2bc_datastructure
  ! 16-Feb-2012 J. de kloe  simplify Get_ByteSize* functions
  ! 01-Mar-2012 J. de kloe  adapt to changes in l2bc_datastructure
  ! 10-May-2012 J. de Kloe  adapt to CM
  ! 03-Mar-2014 J. de Kloe  move to buffering file IO for binary files
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type
  USE EE_CFI_Datatypes, only: &
       IntAc,  IntAuc, IntAl, &
       IntAs,  maxlen_IntAs,  SetIntAs,  &
       missing_indicator_IntAs, &
       IntAus,  maxlen_IntAus,  SetIntAus,  &
       IntAul,  maxlen_IntAul, SetIntAul, SetIntAul_or_missing, &
       missing_indicator_IntAus, &
       missing_indicator_IntAl, &
       DateTimeType,Construct_KVT_DateTime, &
       maxlen_DateTime_KVT, &
       read_IntAs_from_bin_file,  write_IntAs_to_bin_file, &
       read_IntAus_from_bin_file, write_IntAus_to_bin_file, &
       read_IntAul_from_bin_file, write_IntAul_to_bin_file, &
       read_IntAc_from_bin_file,  write_IntAc_to_bin_file, &
       read_DateTime_from_bin_file, write_DateTime_to_bin_file, &
       InitDateTime, DateTimeMissing, &
       c_bytelen_Bool, c_bytelen_IntAul, &
       c_bytelen_IntAus, c_bytelen_IntAs, &
       c_bytelen_IntAc, c_bytelen_datetime, &
       write_SpareBytes_to_bin_file, &
       read_SpareBytes_from_bin_file, &
       write_Boolean_to_bin_file, read_Boolean_from_bin_file

  USE L2B_parameters, only: Obs_Type_undefined, GetObsTypeText
  USE Logging, only: Init_Logging, logmsg, &
                     log_debug,log_info,log_progress,log_warn,log_error
  USE LunManager, only: fileunit_stdout, get_filename
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
                          error_writing_file
  USE AeolusConstants, only: N_range_gates
  !  #]
  !  #[ type definitions

  implicit none

  TYPE L2C_Height_Bin_VecWind_type
     !  #[
     ! see sec. 4.3.6, L2B/L2C-IODD, vers. 1.1, (draft, 16-Jun-2006)
     logical         :: Validity_Flag                   ! .true. = valid = 1
     integer(IntAs)  :: Background_Zonal_WindVeloc      ! [cm/s]
     integer(IntAs)  :: Background_Meridional_WindVeloc ! [cm/s]
     integer(IntAs)  :: Analysis_Zonal_WindVeloc        ! [cm/s]
     integer(IntAs)  :: Analysis_Meridional_WindVeloc   ! [cm/s]
     ! Spare_1 (20 bytes)
!                       1234567890123456789012345678901
  END TYPE L2C_Height_Bin_VecWind_type
     !  #]

  TYPE L2C_MieVec_MDS_type 
     !  #[
     ! unique L2BC wind result id for this L2BC file
     integer(IntAul) :: wind_result_id

     ! see sec. 4.3.6, L2B/L2C-IODD, vers. 1.1 (draft, 16-Jun-2006)
     type(DateTimeType)  :: Start_of_Obs_DateTime    ! UTC

     TYPE(L2C_Height_Bin_VecWind_type) :: Height_Bin_VecWind
     
  END TYPE L2C_MieVec_MDS_type
     !  #]

  !  #]
contains
  !---------------------------------------------------------------------
  subroutine Init_L2C_Height_Bin_VecWind(L2C_Height_Bin_VecWind)
    !  #[
    TYPE(L2C_Height_Bin_VecWind_type), intent(out) :: L2C_Height_Bin_VecWind

    L2C_Height_Bin_VecWind%Validity_Flag                   = .false.
    L2C_Height_Bin_VecWind%Background_Zonal_WindVeloc      = missing_indicator_IntAs
    L2C_Height_Bin_VecWind%Background_Meridional_WindVeloc = missing_indicator_IntAs
    L2C_Height_Bin_VecWind%Analysis_Zonal_WindVeloc        = missing_indicator_IntAs
    L2C_Height_Bin_VecWind%Analysis_Meridional_WindVeloc   = missing_indicator_IntAs

  end subroutine Init_L2C_Height_Bin_VecWind
    !  #]
  subroutine Print_L2C_Height_Bin_VecWind(L2C_Height_Bin_VecWind, &
                                          prefix, error_flag)
    !  #[
    TYPE(L2C_Height_Bin_VecWind_type), &
                      intent(in)  :: L2C_Height_Bin_VecWind ! input
    character(len=*), intent(in)  :: prefix                 ! input
    integer,          intent(out) :: error_flag             ! output

    call AsciiWrite_L2C_HghtBin_VecWind(L2C_Height_Bin_VecWind, &
                                        fileunit_stdout, prefix, error_flag)

  end subroutine Print_L2C_Height_Bin_VecWind
    !  #]
  subroutine AsciiWrite_L2C_HghtBin_VecWind(L2C_Height_Bin_VecWind, &
                                            fileunit, prefix, error_flag)
    !  #[
    TYPE(L2C_Height_Bin_VecWind_type), &
                      intent(in)  :: L2C_Height_Bin_VecWind ! input
    integer,          intent(in)  :: fileunit               ! input
    character(len=*), intent(in)  :: prefix                 ! input
    integer,          intent(out) :: error_flag             ! output

    ! local variables
    character(len=maxlen_IntAs)  :: str_IntAs
    character(len=10)            :: str_Valid

    error_flag = no_error

    if (L2C_Height_Bin_VecWind%Validity_Flag) then
       str_Valid = "Valid"
    else
       str_Valid = "Not Valid"
    endif
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Validity_Flag                   = "//trim(str_Valid)

    call SetIntAs(L2C_Height_Bin_VecWind%Background_Zonal_WindVeloc,&
                  str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Background_Zonal_WindVeloc      = "//&
         trim(str_IntAs)//" [cm/s]"

    call SetIntAs(L2C_Height_Bin_VecWind%Background_Meridional_WindVeloc,&
                  str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Background_Meridional_WindVeloc = "//&
         trim(str_IntAs)//" [cm/s]"

    call SetIntAs(L2C_Height_Bin_VecWind%Analysis_Zonal_WindVeloc,&
                  str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Analysis_Zonal_WindVeloc        = "//&
         trim(str_IntAs)//" [cm/s]"

    call SetIntAs(L2C_Height_Bin_VecWind%Analysis_Meridional_WindVeloc,&
                  str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Analysis_Meridional_WindVeloc   = "//&
         trim(str_IntAs)//" [cm/s]"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2C_HghtBin_VecWind: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2C_HghtBin_VecWind
    !  #]
  subroutine Write_L2C_Height_Bin_VecWind(fileunit, &
             L2C_Height_Bin_VecWind, error_flag)
    !  #[
    !integer,                           intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2C_Height_Bin_VecWind_type), intent(in)  :: L2C_Height_Bin_VecWind
    integer,                           intent(out) :: error_flag

    ! local variables
    integer :: nr_of_zero_bytes

    error_flag = no_error

    call write_Boolean_to_bin_file(fileunit, &
         L2C_Height_Bin_VecWind%Validity_Flag, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAs_to_bin_file(fileunit, &
         L2C_Height_Bin_VecWind%Background_Zonal_WindVeloc, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAs_to_bin_file(fileunit, &
         L2C_Height_Bin_VecWind%Background_Meridional_WindVeloc, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAs_to_bin_file(fileunit, &
         L2C_Height_Bin_VecWind%Analysis_Zonal_WindVeloc, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_IntAs_to_bin_file(fileunit, &
         L2C_Height_Bin_VecWind%Analysis_Meridional_WindVeloc, error_flag)
    IF (error_flag .ne. no_error) goto 998
    nr_of_zero_bytes = 20 ! Spare_1
    call write_SpareBytes_to_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    !------------------------------
    ! done
    !------------------------------
    return

998 call logmsg(log_error,"ABORTING subroutine Write_L2C_Height_Bin_VecWind")
    return

    end subroutine Write_L2C_Height_Bin_VecWind
    !  #]
  subroutine Read_L2C_Height_Bin_VecWind(fileunit, &
             L2C_Height_Bin_VecWind, error_flag)
    !  #[

    !integer,                           intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2C_Height_Bin_VecWind_type), intent(inout):: L2C_Height_Bin_VecWind
    integer,                           intent(out) :: error_flag

    ! local variables
    integer :: nr_of_zero_bytes

    error_flag = no_error

    call read_Boolean_from_bin_file(fileunit, &
         L2C_Height_Bin_VecWind%Validity_Flag, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAs_from_bin_file(fileunit, &
         L2C_Height_Bin_VecWind%Background_Zonal_WindVeloc, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAs_from_bin_file(fileunit, &
         L2C_Height_Bin_VecWind%Background_Meridional_WindVeloc, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAs_from_bin_file(fileunit, &
         L2C_Height_Bin_VecWind%Analysis_Zonal_WindVeloc, error_flag)
    IF (error_flag .ne. no_error) goto 998
    call read_IntAs_from_bin_file(fileunit, &
         L2C_Height_Bin_VecWind%Analysis_Meridional_WindVeloc, error_flag)
    IF (error_flag .ne. no_error) goto 998
    nr_of_zero_bytes = 20 ! Spare_1
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    !------------------------------
    ! done
    !------------------------------
    return

998 call logmsg(log_error,"ABORTING subroutine Read_L2C_Height_Bin_VecWind")
    return

    end subroutine Read_L2C_Height_Bin_VecWind

    !  #]
  function Get_ByteSize_L2C_Height_Bin_VW() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 1*c_bytelen_Bool   + &
                 4*c_bytelen_IntAs  + &
                 20 ! Spare 1: 20 bytes

    ! typical sizes
    ! memory size = 4+4*2    = 12 bytes
    ! file   size = 1+4*2+20 = 29 bytes

  end function Get_ByteSize_L2C_Height_Bin_VW
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_L2C_MieVec_MDS(MieVec_MDS)
    !  #[
    TYPE(L2C_MieVec_MDS_type), intent(out) :: MieVec_MDS ! output

    MieVec_MDS%wind_result_id = 0
    call InitDateTime(MieVec_MDS%Start_of_Obs_DateTime)
    call Init_L2C_Height_Bin_VecWind(MieVec_MDS%Height_Bin_VecWind)

  end subroutine Init_L2C_MieVec_MDS
    !  #]
  subroutine Print_L2C_MieVec_MDS(MieVec_MDS,prefix,error_flag)
    !  #[
    TYPE(L2C_MieVec_MDS_type), intent(in)  :: MieVec_MDS ! input
    character(len=*),          intent(in)  :: prefix     ! input
    integer,                   intent(out) :: error_flag ! output

    call AsciiWrite_L2C_MieVec_MDS(MieVec_MDS,fileunit_stdout,&
                                   prefix,error_flag)

  end subroutine Print_L2C_MieVec_MDS
    !  #]
  subroutine AsciiWrite_L2C_MieVec_MDS(MieVec_MDS,fileunit,prefix,error_flag)
    !  #[
    TYPE(L2C_MieVec_MDS_type), intent(in)  :: MieVec_MDS ! input
    integer,                   intent(in)  :: fileunit   ! input
    character(len=*),          intent(in)  :: prefix     ! input
    integer,                   intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_DateTime_KVT) :: str_DateTime
    character(len=maxlen_IntAul) :: str_IntAul

    error_flag = no_error

    call SetIntAul_or_missing(MieVec_MDS%wind_result_id,str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%wind_result_id        = "//trim(str_IntAul)

    if (DateTimeMissing(MieVec_MDS%start_of_obs_datetime)) then
       str_DateTime = "[missing]"
    else
       str_DateTime = Construct_KVT_DateTime(MieVec_MDS%start_of_obs_datetime)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_of_obs_datetime = "//trim(str_DateTime)

    call AsciiWrite_L2C_HghtBin_VecWind(MieVec_MDS%Height_Bin_VecWind,&
         fileunit, trim(prefix)//"%Height_Bin_VecWind", error_flag)
    IF (error_flag .ne. no_error) goto 999

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2C_MieVec_MDS: "//&
         "error while writing to outputfile: "//get_filename(fileunit))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2C_MieVec_MDS
    !  #]
  subroutine Write_L2C_MieVec_MDS(fileunit,MieVec_MDS,error_flag)
    !  #[
    !integer,                   intent(in)  :: fileunit           ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2C_MieVec_MDS_type), intent(in)  :: MieVec_MDS         ! input
    integer,                   intent(out) :: error_flag         ! output

    error_flag = no_error

    call write_IntAul_to_bin_file(fileunit, &
         MieVec_MDS%wind_result_id, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_DateTime_to_bin_file(fileunit, &
         MieVec_MDS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Write_L2C_Height_Bin_VecWind(fileunit, &
         MieVec_MDS%Height_Bin_VecWind, error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_L2C_MieVec_MDS")
    return

  end subroutine Write_L2C_MieVec_MDS
    !  #]
  subroutine Read_L2C_MieVec_MDS(fileunit,MieVec_MDS,error_flag)
    !  #[
    !integer,                   intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2C_MieVec_MDS_type), intent(inout) :: MieVec_MDS
    integer,                   intent(out) :: error_flag

    error_flag = no_error

    call read_IntAul_from_bin_file(fileunit, &
         MieVec_MDS%wind_result_id, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_DateTime_from_bin_file(fileunit,&
         MieVec_MDS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Read_L2C_Height_Bin_VecWind(fileunit, &
         MieVec_MDS%Height_Bin_VecWind, error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_L2C_MieVec_MDS")
    return

  end subroutine Read_L2C_MieVec_MDS
    !  #]
  function Get_ByteSize_L2C_MieVec_MDS() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_IntAul + &
                 c_bytelen_DateTime + &
                 Get_ByteSize_L2C_Height_Bin_VW()

    ! typical sizes
    ! memory size = 8 + 20 + 12 + = 40 bytes
    ! file   size = 4 + 12 + 29 + = 45 bytes

  end function Get_ByteSize_L2C_MieVec_MDS
    !  #]
  !---------------------------------------------------------------------
end module L2C_MieVec_MDS
