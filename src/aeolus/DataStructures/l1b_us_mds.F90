module L1B_US_MDS
  !  #[ Documentation
  !
  !     a module to handle the Useful Signal (US) Measurement dataset
  !
  !     See also the L1BP files: 
  !          L1bP_Draft_1/aeolus/common/PFR/src/
  !             PFR_LevelOneBProductUsefulSignalDSR.cc
  !             PFR_LevelOneBProductUsefulSignalDSR.hh
  !     for the code that defines this datablock in the L1BP
  !
  !     Written by J. de Kloe, KNMI 
  !     created:     25-07-2005
  !
  ! Modifications:
  !  05-Sep-2005 D. Tan     Upgrade to DLR TDS v1.2
  !                         Ref AE.TN.DLR.IODD-L1B.050705 (draft).
  !  10-Jan-2006 J. de Kloe new DateTime type
  !  22-Feb-2006 P. Poli    Upgrade to DLR IODD L1B-IODD.231105
  !  28-Mar-2006 P. Poli    Upgrade to DLR IODD AE.TN.DLR.APM-L1B.150206
  !  12-May-2006 D. Tan     Null use of ParKind1 module
  !  03-Nov-2006 P. Poli    moved and cleaned-up reading part
  !  03-Jan-2008 J. de Kloe added nullify statements to make the code
  !                         more robust
  !  16-Jan-2008 J. de Kloe phase out integer kind i_ 
  !  07-Oct-2008 J. de Kloe force input parameters of the btest() function
  !                         to have identical integer type, to prevent 
  !                         ANSI warnings on SUNOS
  !  18-Nov-2010 J. de Kloe updated IODD referencing in comments
  !  10-Mar-2011 J. de Kloe added AsciiWrite and Write subroutines
  !                         and GetByteSize functions
  !  10-mar-2011 J. de Kloe replaced all print statements by logmsg() calls
  !  06-Apr-2011 J. de Kloe reordered some parameter lists to make them more
  !                         consistent with the other datasets
  !  03-Nov-2011 J. de Kloe remove double consistency checks
  !  18-Nov-2011 J. de Kloe move bit handling to the helper routines
  !                         ee_bit_set, ee_bit_clear, ee_bit_test
  !  16-Feb-2012 J. de kloe simplify Get_ByteSize* functions
  !  15-Jan-2014 J. de Kloe adapted to L1B v6.02
  !  06-Mar-2014 J. de Kloe move to buffering file IO for binary files
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Numerics, only: i8_, r8_, real2txt
  USE DataSetDescriptor, only: DSD_type, get_start_of_dsr, get_end_of_dsr
  USE EE_CFI_Datatypes, only: &
       ee_bit_set, ee_bit_clear, ee_bit_test, &
       DateTimeType,Construct_KVT_DateTime, InitDateTime, &
       read_DateTime_from_bin_file, maxlen_DateTime_KVT, &
       write_DateTime_to_bin_file, &
       read_IntAuc_from_bin_file, missing_indicator_IntAuc, IntAuc, &
       read_FAdoxy_from_bin_file, missing_indicator_FAdoxy, FAdoxy, &
       maxlen_IntAucFlags, SetIntAucFlags, maxlen_Fadoxy_full, &
       SetFAdoFull_or_Missing, DateTimeMissing, &
       write_IntAuc_to_bin_file, write_FAdoxy_to_bin_file, &
       IntAl, c_bytelen_IntAuc, c_bytelen_FAdoxy, c_bytelen_DateTime
  USE DirectBinaryIO, only: SetFilePointer, AdvanceFilePointer, &
       DirectBinaryIO_fileunit_type
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
       error_reading_file, error_writing_file
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE LunManager, only: fileunit_stdout, get_filename
  !  #]
  !  #[ type definitions

  implicit none

  TYPE Rangebin_US_Mie_type ! see sec. 6.3.7, table 6-50, of L1B_iodd 4.02
     integer(IntAuc) :: Data_Quality_Flag ! 8 bits flag 
     real(FAdoxy)    :: Useful_Signal     ! PixelLevel
  END TYPE Rangebin_US_Mie_type

  ! see sec. 6.3.7, table 6-51, of L1B_iodd 4.02
  TYPE Rangebin_US_Rayleigh_type
     integer(IntAuc) :: Data_Quality_Flag       ! 8 bits flag 
     real(FAdoxy)    :: Useful_Signal_Channel_A ! PixelLevel
     real(FAdoxy)    :: Useful_Signal_Channel_B ! PixelLevel
  END TYPE Rangebin_US_Rayleigh_type

  ! see sec. 6.3.7, tables 6-195 and 6-48+6-49, of L1B_iodd 4.02
  TYPE US_type
     TYPE(Rangebin_US_Mie_type),      dimension(:), pointer :: Mie
     TYPE(Rangebin_US_Rayleigh_type), dimension(:), pointer :: Rayleigh
  END TYPE US_type

  TYPE L1B_US_MDS_type ! see sec. 6.3.7, table 6-47, of L1B_iodd 4.02
     type(DateTimeType)   :: start_of_obs_datetime ! UTC
     TYPE(US_type)                        :: Obs_US
     TYPE(US_type), dimension(:), pointer :: Meas_US
  END TYPE L1B_US_MDS_type

  !  #]
contains
  !---------------------------------------------------------------------
  subroutine AsciiWrite_Data_Quality_Flags(Flags,fileunit,prefix,error_flag)
    !  #[ this one is common for Mie and Rayleigh channel
    integer(IntAuc),  intent(in)  :: Flags      ! input
    integer,          intent(in)  :: fileunit   ! input
    character(len=*), intent(in)  :: prefix     ! input
    integer,          intent(out) :: error_flag ! output

    ! bit 1: overall validity. Data invalid 1, otherwise 0
    ! bit 2: set to 1 if SNR below SNR threshold, otherwise 0
    ! bit 3: Data saturation found 1, otherwise 0
    ! bit 4: Data spike found 1, otherwise 0
    ! bit 5: 0 [Measurement-level validity spare. Default 0]
    ! bit 6: Source packet invalid 1, otherwise 0
    ! bit 7: 1 if num. of corresponding valid pulses is below
    !        meas_cavity_lock_status_threshold, otherwise 0
    ! bit 8: Spacecraft attitude not on target 1, otherwise 0

    IF (ee_bit_test(Flags, 1)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 1 raised: overall validity. Data invalid"
    END IF
    IF (ee_bit_test(Flags, 2)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 2 raised: SNR below SNR threshold"
    END IF
    IF (ee_bit_test(Flags, 3)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 3 raised: Data saturation found"
    END IF
    IF (ee_bit_test(Flags, 4)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 4 raised: Data spike found"
    END IF
    IF (ee_bit_test(Flags, 5)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 5 raised: spare [this flag should never be set]"
    END IF
    IF (ee_bit_test(Flags, 6)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 6 raised: Source packet invalid"
    END IF
    IF (ee_bit_test(Flags, 7)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 7 raised: num. of corresponding valid pulses is below "//&
            "meas_cavity_lock_status_threshold"
    END IF
    IF (ee_bit_test(Flags, 8)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "==>flag 8 raised: Spacecraft attitude not on target"
    END IF

    return

    999 call logmsg(log_error,"ERROR in AsciiWrite_Data_Quality_Flags: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Data_Quality_Flags
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_Rangebin_US_Mie(Rangebin_US_Mie)
    !  #[

    TYPE(Rangebin_US_Mie_type), intent(out) :: Rangebin_US_Mie

    Rangebin_US_Mie%Data_Quality_Flag = 0
    Rangebin_US_Mie%Useful_Signal = missing_indicator_FAdoxy

  end subroutine Init_Rangebin_US_Mie

    !  #]
  subroutine Print_Rangebin_US_Mie(Rangebin_US_Mie, prefix, error_flag)
    !  #[
    TYPE(Rangebin_US_Mie_type), intent(in)  :: Rangebin_US_Mie ! input
    character(len=*),           intent(in)  :: prefix          ! input
    integer,                    intent(out) :: error_flag      ! output

    call AsciiWrite_Rangebin_US_Mie(Rangebin_US_Mie, &
                                    fileunit_stdout, prefix, error_flag)

  end subroutine Print_Rangebin_US_Mie
    !  #]
  subroutine AsciiWrite_Rangebin_US_Mie(Rangebin_US_Mie, &
                                        fileunit, prefix, error_flag)
    !  #[
    TYPE(Rangebin_US_Mie_type), intent(in)  :: Rangebin_US_Mie ! input
    integer,                    intent(in)  :: fileunit        ! input
    character(len=*),           intent(in)  :: prefix          ! input
    integer,                    intent(out) :: error_flag      ! output

    ! local variables
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy

    call SetIntAucFlags(Rangebin_US_Mie%Data_Quality_Flag,&
                        str_IntAucFlags,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Data_Quality_Flag = "//trim(str_IntAucFlags)

    IF (Rangebin_US_Mie%Data_Quality_Flag .ne. 0) THEN
       call AsciiWrite_Data_Quality_Flags(Rangebin_US_Mie%Data_Quality_Flag,&
            fileunit,trim(prefix)//"%Data_Quality_Flag",error_flag)
       if (error_flag .ne. no_error) return
    END IF

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Rangebin_US_Mie%Useful_Signal,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Useful_Signal     = "//&
         trim(str_FAdoxy)//" [PixelLevel]"

    write(fileunit,"(a)",err=999) "ENDREALACC"
    
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Rangebin_US_Mie: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Rangebin_US_Mie
    !  #]
  subroutine Read_Rangebin_US_Mie(Rangebin_US_Mie,fileunit,error_flag)
    !  #[
    TYPE(Rangebin_US_Mie_type), intent(out) :: Rangebin_US_Mie ! result
    !integer,                    intent(in)  :: fileunit    ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,                    intent(out) :: error_flag  ! result

    ! local variables
    integer(IntAuc) :: value_IntAuc
    real(FAdoxy)    :: value_FAdoxy

    error_flag = no_error

    ! read the byte holding the 8 data quality flags
    call read_IntAuc_from_bin_file(fileunit,value_IntAuc,error_flag)
    IF (error_flag .ne. no_error) return
    Rangebin_US_Mie%Data_Quality_Flag = value_IntAuc

    ! bit 1: overall validity. Data invalid 1, otherwise 0
    ! bit 2: SNR ratio below given threshold 1, otherwise 0
    ! bit 3: Data saturation found 1, otherwise 0
    ! bit 4: Data spike found 1, otherwise 0
    ! bit 5: 0 [Measurement-level validity spare. Default 0]
    ! bit 6: Source packet invalid 1, otherwise 0
    ! bit 7: Laser Frequency not locked 1, otherwise 0
    ! bit 8: Spacecraft attitude not on target 1, otherwise 0

    ! check to make sure that bits 5 is zero
    IF (ee_bit_test(value_IntAuc, 5)) THEN
       call logmsg(log_error,"Error in Read_Rangebin_US_Mie: "//&
            "bit 5 of Rangebin_US_Mie%Data_Quality_Flag was expected "//&
            "to be 0 but this flags seems to be set to 1 !!!!")
       error_flag = error_reading_file
       return
    END IF

    ! read the usefull signal strength
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Rangebin_US_Mie%Useful_Signal = value_FAdoxy
 
  end subroutine Read_Rangebin_US_Mie
    !  #]
  subroutine Write_Rangebin_US_Mie(Rangebin_US_Mie,fileunit,error_flag)
    !  #[
    TYPE(Rangebin_US_Mie_type), intent(in)  :: Rangebin_US_Mie ! input
    !integer,                    intent(in)  :: fileunit    ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,                    intent(out) :: error_flag  ! output

    error_flag = no_error

    call write_IntAuc_to_bin_file(fileunit,&
         Rangebin_US_Mie%Data_Quality_Flag,error_flag)
    IF (error_flag .ne. no_error) return
    
    call write_FAdoxy_to_bin_file(fileunit,&
         Rangebin_US_Mie%Useful_Signal,error_flag)
    IF (error_flag .ne. no_error) return
 
  end subroutine Write_Rangebin_US_Mie
    !  #]
  function GetByteSize_Rangebin_US_Mie() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_IntAuc + c_bytelen_FAdoxy

    ! typical sizes
    ! memory size = 2+8 = 10 bytes
    ! file   size = 1+8 =  9 bytes

  end function GetByteSize_Rangebin_US_Mie
    !  #]
  !---------------------------------
  subroutine Init_Rangebin_US_Rayleigh(Rangebin_US_Rayleigh)
    !  #[

    TYPE(Rangebin_US_Rayleigh_type), intent(out) :: Rangebin_US_Rayleigh

    Rangebin_US_Rayleigh%Data_Quality_Flag = 0
    Rangebin_US_Rayleigh%Useful_Signal_Channel_A = missing_indicator_FAdoxy
    Rangebin_US_Rayleigh%Useful_Signal_Channel_B = missing_indicator_FAdoxy

  end subroutine Init_Rangebin_US_Rayleigh

    !  #]
  subroutine Print_Rangebin_US_Rayleigh(Rangebin_US_Rayleigh, &
                                        prefix, error_flag)
    !  #[
    TYPE(Rangebin_US_Rayleigh_type), intent(in)  :: Rangebin_US_Rayleigh ! input
    character(len=*),                intent(in)  :: prefix          ! input
    integer,                         intent(out) :: error_flag      ! output

    call AsciiWrite_Rangebin_US_Rayleigh(Rangebin_US_Rayleigh, &
                                         fileunit_stdout, prefix, error_flag)

  end subroutine Print_Rangebin_US_Rayleigh
    !  #]
  subroutine AsciiWrite_Rangebin_US_Rayleigh(Rangebin_US_Rayleigh, &
                                             fileunit, prefix, error_flag)
    !  #[
    TYPE(Rangebin_US_Rayleigh_type), &
                      intent(in)  :: Rangebin_US_Rayleigh ! input
    integer,          intent(in)  :: fileunit             ! input
    character(len=*), intent(in)  :: prefix               ! input
    integer,          intent(out) :: error_flag           ! output

    ! local variables
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy

    call SetIntAucFlags(Rangebin_US_Rayleigh%Data_Quality_Flag,&
                        str_IntAucFlags,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Data_Quality_Flag       = "//trim(str_IntAucFlags)

    IF (Rangebin_US_Rayleigh%Data_Quality_Flag .ne. 0) THEN
       call AsciiWrite_Data_Quality_Flags(&
            Rangebin_US_Rayleigh%Data_Quality_Flag,&
            fileunit,trim(prefix)//"%Data_Quality_Flag",error_flag)
       if (error_flag .ne. no_error) return
    END IF

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Rangebin_US_Rayleigh%Useful_Signal_Channel_A,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Useful_Signal_Channel_A = "//&
         trim(str_FAdoxy)//" [PixelLevel]"

    call SetFAdoFull_or_Missing(Rangebin_US_Rayleigh%Useful_Signal_Channel_B,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Useful_Signal_Channel_B = "//&
         trim(str_FAdoxy)//" [PixelLevel]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Rangebin_US_Rayleigh: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Rangebin_US_Rayleigh
    !  #]
  subroutine Read_Rangebin_US_Rayleigh(Rangebin_US_Rayleigh,fileunit,error_flag)
    !  #[
    TYPE(Rangebin_US_Rayleigh_type), intent(out) :: Rangebin_US_Rayleigh ! result
    !integer,                intent(in)  :: fileunit    ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,                intent(out) :: error_flag  ! result

    ! local variables
    integer(IntAuc) :: value_IntAuc
    real(FAdoxy)    :: value_FAdoxy

    error_flag = no_error

    ! read the byte holding the 8 data quality flags
    call read_IntAuc_from_bin_file(fileunit,value_IntAuc,error_flag)
    IF (error_flag .ne. no_error) return
    Rangebin_US_Rayleigh%Data_Quality_Flag = value_IntAuc

    ! bit 1: overall validity. Data invalid 1, otherwise 0
    ! bit 2: SNR ratio below given threshold 1, otherwise 0
    ! bit 3: Data saturation found 1, otherwise 0
    ! bit 4: Data spike found 1, otherwise 0
    ! bit 5: 0 [Measurement-level validity spare. Default 0]
    ! bit 6: Source packet invalid 1, otherwise 0
    ! bit 7: Laser Frequency not locked 1, otherwise 0
    ! bit 8: Spacecraft attitude not on target 1, otherwise 0

    ! check to make sure that bit 5 is zero
    IF (ee_bit_test(value_IntAuc, 5)) THEN
       call logmsg(log_error,"Error in Read_Rangebin_US_Rayleigh: "//&
            "bit 5 of Rangebin_US_Rayleigh%Data_Quality_Flag was "//&
            "expected to be 0 but this flags seems to be set to 1 !!!!")
       error_flag = error_reading_file
       return
    END IF

    ! read the usefull signal strength, Channel A
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Rangebin_US_Rayleigh%Useful_Signal_Channel_A = value_FAdoxy
 
    ! read the usefull signal strength, Channel B
    call read_FAdoxy_from_bin_file(fileunit,value_FAdoxy,error_flag)
    IF (error_flag .ne. no_error) return
    Rangebin_US_Rayleigh%Useful_Signal_Channel_B = value_FAdoxy
 
  end subroutine Read_Rangebin_US_Rayleigh
    !  #]
  subroutine Write_Rangebin_US_Rayleigh(Rangebin_US_Rayleigh,fileunit,&
                                        error_flag)
    !  #[
    TYPE(Rangebin_US_Rayleigh_type), intent(in) :: Rangebin_US_Rayleigh ! input
    !integer, intent(in)  :: fileunit    ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer, intent(out) :: error_flag  ! output

    error_flag = no_error

    call write_IntAuc_to_bin_file(fileunit,&
         Rangebin_US_Rayleigh%Data_Quality_Flag,error_flag)
    IF (error_flag .ne. no_error) return
    
    call write_FAdoxy_to_bin_file(fileunit,&
         Rangebin_US_Rayleigh%Useful_Signal_Channel_A,error_flag)
    IF (error_flag .ne. no_error) return
    
    call write_FAdoxy_to_bin_file(fileunit,&
         Rangebin_US_Rayleigh%Useful_Signal_Channel_B,error_flag)
    IF (error_flag .ne. no_error) return
 
  end subroutine Write_Rangebin_US_Rayleigh
    !  #]
  function GetByteSize_Rangebin_US_Rayl() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize =   c_bytelen_IntAuc + &
                 2*c_bytelen_FAdoxy

    ! typical sizes
    ! memory size = 2+2*8 = 18 bytes
    ! file   size = 1+2*8 = 17 bytes

  end function GetByteSize_Rangebin_US_Rayl
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_US(US, N_range_gates, error_flag)
    !  #[
    TYPE(US_type), intent(out) :: US            ! output
    integer,       intent(in)  :: N_range_gates ! input
    integer,       intent(out) :: error_flag    ! output

        ! local variable
    integer :: r, AllocStatus

    error_flag = no_error

    IF (N_range_gates .eq. 0) THEN
       ! init them to be empty
       nullify(US%Mie)
       nullify(US%Rayleigh)
    ELSE
       allocate(US%Mie(N_range_gates+1),STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine Init_US")
          error_flag = error_allocate
          return
       END IF
       
       allocate(US%Rayleigh(N_range_gates+1),STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine Init_US")
          error_flag = error_allocate
          return
       END IF
       
       DO r=1,N_range_gates+1
          call Init_Rangebin_US_Mie(US%Mie(r))
          call Init_Rangebin_US_Rayleigh(US%Rayleigh(r))
       END DO
    END IF

  end subroutine Init_US
    !  #]
  subroutine Delete_US(US)
    !  #[
    TYPE(US_type), intent(inout) :: US

    IF (associated(US%Mie)) THEN
       deallocate(US%Mie)
       nullify(US%Mie)
    END IF

    IF (associated(US%Rayleigh)) THEN
       deallocate(US%Rayleigh)
       nullify(US%Rayleigh)
    END IF

  end subroutine Delete_US
    !  #]
  subroutine Print_US(US, prefix, PrintAll, error_flag)
    !  #[
    TYPE(US_type),    intent(in)  :: US         ! input
    character(len=*), intent(in)  :: prefix     ! input
    logical,          intent(in)  :: PrintAll   ! input
    integer,          intent(out) :: error_flag ! output

    call AsciiWrite_US(US, fileunit_stdout, prefix, PrintAll, error_flag)

  end subroutine Print_US
    !  #]
  subroutine AsciiWrite_US(US, fileunit, prefix, PrintAll, error_flag)
    !  #[
    TYPE(US_type),    intent(in)  :: US         ! input
    integer,          intent(in)  :: fileunit   ! input
    character(len=*), intent(in)  :: prefix     ! input
    logical,          intent(in)  :: PrintAll   ! input
    integer,          intent(out) :: error_flag ! output

    ! local variables
    integer :: r, s, step
    character(len=2) :: str_cntr

    IF (associated(US%Mie)) THEN
       s = size(US%Mie)
       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF
       DO r=1,s,step
          write(str_cntr,"(i2.2)",err=998) r
          call AsciiWrite_Rangebin_US_Mie(US%Mie(r), fileunit, &
               trim(prefix)//"%Mie("//trim(adjustl(str_cntr))//")",&
               error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie(:) = [not associated]"
    END IF

    IF (associated(US%Rayleigh)) THEN
       s = size(US%Rayleigh)
       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF
       DO r=1,s,step
          write(str_cntr,"(i2.2)",err=998) r
          call AsciiWrite_Rangebin_US_Rayleigh(US%Rayleigh(r), fileunit, &
               trim(prefix)//"%Rayleigh("//trim(adjustl(str_cntr))//")",&
               error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayleigh(:) = [not associated]"
    END IF

    return

998 call logmsg(log_error,"conversion error in AsciiWrite_US: "//&
         "could not convert the counter r to a string ..")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_US: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_US
    !  #]
  subroutine Read_US(US, fileunit, N_range_gates, error_flag)
    !  #[
    TYPE(US_type), intent(inout) :: US          ! result
    !integer,       intent(in)  :: fileunit      ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,       intent(in)  :: N_range_gates ! input
    integer,       intent(out) :: error_flag    ! result

    ! local variables
    integer :: r
    character(len=2) :: txt1, txt2

    error_flag = no_error
    IF (.not. associated(US%Mie)) THEN
       call logmsg(log_error,"ERROR in Read_US: "//&
            "the datastructure US%Mie(:) seems to be not associated ....")
       error_flag = error_programming
       return
    END IF

    IF (.not. associated(US%Rayleigh)) THEN
       call logmsg(log_error,"ERROR in Read_US: "//&
            "the datastructure US%Rayleigh(:) seems to be not associated...")
       error_flag = error_programming
    END IF

    ! check if the struct was initialised with the correct nr of rangegates
    IF (N_range_gates .ne. size(US%Mie)) THEN
       write(txt1,*,err=998) size(US%Mie)
       write(txt2,*,err=999) N_range_gates
       call logmsg(log_error,"ERROR in Read_US: "//&
            "the datastructure US%Mie(:) has room for"//&
            trim(adjustl(txt1))//&
            " rangegates, but the nr of rangegates in the current "//&
            "datafile seems to be "//&
            trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF

    ! read the Rangebin_US_Mie structure for the 25 rangegates
    DO r=1,N_range_gates ! 25
       call Read_Rangebin_US_Mie(US%Mie(r),fileunit,error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! check if the struct was initialised with the correct nr of rangegates
    IF (N_range_gates .ne. size(US%Rayleigh)) THEN
       write(txt1,*,err=997) size(US%Rayleigh)
       write(txt2,*,err=999) N_range_gates
       call logmsg(log_error,"ERROR in Read_US: "//&
            "the datastructure US%Rayleigh(:) has room for"//&
            trim(adjustl(txt1))//&
            " rangegates, but the nr of rangegates in the current "//&
            "datafile seems to be "//&
            trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF

    ! read the Rangebin_US_Rayleigh structure for the 25 rangegates
    DO r=1,N_range_gates ! 25
       call Read_Rangebin_US_Rayleigh(US%Rayleigh(r),fileunit,error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    return

997 call logmsg(log_error,"ERROR in Read_US: could not convert "//&
         "size(US%Rayleigh) from integer to string")
    error_flag = error_programming
    return

998 call logmsg(log_error,"ERROR in Read_US: could not convert "//&
         "size(US%Mie) from integer to string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in Read_US: could not convert "//&
         "N_range_gates from integer to string")
    error_flag = error_programming
    return

  end subroutine Read_US
    !  #]
  subroutine Write_US(US, fileunit, error_flag)
    !  #[
    TYPE(US_type), intent(in)  :: US            ! input
    !integer,       intent(in)  :: fileunit      ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,       intent(out) :: error_flag    ! result

    ! local variables
    integer :: r

    error_flag = no_error
    IF (.not. associated(US%Mie)) THEN
       call logmsg(log_error,"ERROR in Write_US: "//&
            "the datastructure US%Mie(:) seems to be not associated ....")
       error_flag = error_programming
       return
    END IF

    IF (.not. associated(US%Rayleigh)) THEN
       call logmsg(log_error,"ERROR in Write_US: "//&
            "the datastructure US%Rayleigh(:) seems to be not associated...")
       error_flag = error_programming
    END IF

    DO r=1,size(US%Mie)
       call Write_Rangebin_US_Mie(US%Mie(r),fileunit,error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    DO r=1,size(US%Rayleigh)
       call Write_Rangebin_US_Rayleigh(US%Rayleigh(r),fileunit,error_flag)
       IF (error_flag .ne. no_error) return
    END DO

  end subroutine Write_US
    !  #]
  function GetByteSize_US(US) result(c_bytesize)
    !  #[
    TYPE(US_type) :: US ! input
    integer       :: c_bytesize ! result

    c_bytesize = 0

    if (associated(US%Mie)) then
       c_bytesize = c_bytesize + &
            size(US%Mie) * &
            GetByteSize_Rangebin_US_Mie()
    end if

    if (associated(US%Rayleigh)) then
       c_bytesize = c_bytesize + &
            size(US%Rayleigh) * &
            GetByteSize_Rangebin_US_Rayl()
    end if

    ! typical sizes
    ! memory size = 25*10 + 25*18 = 700 bytes
    ! file   size = 25* 9 + 25*17 = 650 bytes

  end function GetByteSize_US
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_L1B_US_MDS(US_MDS, N_meas, N_range_gates, error_flag)
    !  #[
    TYPE(L1B_US_MDS_type), pointer     :: US_MDS
    integer,               intent(in)  :: N_meas        ! input
    integer,               intent(in)  :: N_range_gates ! input
    integer,               intent(out) :: error_flag    ! output

    ! local variable
    integer :: m, AllocStatus

    error_flag = no_error

    IF (.not. associated(US_MDS)) THEN
       call logmsg(log_error,"ERROR in Init_L1B_US_MDS: "//&
            "pointer US_MDS seems not associated !!!")
       error_flag = error_programming
       return
    END IF
    
    call InitDateTime(US_MDS%start_of_obs_datetime)
    call Init_US(US_MDS%Obs_US, N_range_gates, error_flag)
    IF (error_flag .ne. no_error) return

    IF (N_meas .eq. 0) THEN
       ! init it to be empty
       nullify(US_MDS%Meas_US)
    ELSE
       allocate(US_MDS%Meas_US(N_meas),STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Init_L1B_US_MDS")
          error_flag = error_allocate
          return
       END IF
       
       DO m=1,N_meas
          call Init_US(US_MDS%Meas_US(m), N_range_gates, error_flag)
          IF (error_flag .ne. no_error) return
       END DO
    END IF

  end subroutine Init_L1B_US_MDS
    !  #]
  subroutine Delete_L1B_US_MDS(US_MDS)
    !  #[
    TYPE(L1B_US_MDS_type), pointer     :: US_MDS

    ! local variable
    integer :: m

    IF (.not. associated(US_MDS)) return
    
    call Delete_US(US_MDS%Obs_US)

    IF (associated(US_MDS%Meas_US)) THEN
       DO m=1,size(US_MDS%Meas_US) 
          call Delete_US(US_MDS%Meas_US(m))
       END DO
       deallocate(US_MDS%Meas_US)
       nullify(US_MDS%Meas_US)
    END IF

  end subroutine Delete_L1B_US_MDS
    !  #]
  subroutine Print_L1B_US_MDS(US_MDS, prefix, PrintAll, error_flag)
    !  #[
    TYPE(L1B_US_MDS_type), pointer     :: US_MDS     ! input
    character(len=*),      intent(in)  :: prefix     ! input
    logical,               intent(in)  :: PrintAll   ! input
    integer,               intent(out) :: error_flag ! output

    call AsciiWrite_L1B_US_MDS(US_MDS, fileunit_stdout, prefix, &
                               PrintAll, error_flag)

  end subroutine Print_L1B_US_MDS
    !  #]
  subroutine AsciiWrite_L1B_US_MDS(US_MDS, fileunit, prefix, PrintAll, &
                                   error_flag)
    !  #[
    TYPE(L1B_US_MDS_type), pointer     :: US_MDS     ! input
    integer,               intent(in)  :: fileunit   ! input
    character(len=*),      intent(in)  :: prefix     ! input
    logical,               intent(in)  :: PrintAll   ! input
    integer,               intent(out) :: error_flag ! output

    ! local variables
    integer          :: m, s, step
    character(len=2) :: str_cntr
    character(len=maxlen_DateTime_KVT) :: DateTimeString

    IF (.not. associated(US_MDS)) THEN
       call logmsg(log_error,"ERROR in AsciiWrite_L1B_US_MDS: "//&
            "US_MDS seems not associated. This should never happen")
       error_flag = error_programming
       return
    END IF

    ! print the date and time
    if (DateTimeMissing(US_MDS%start_of_obs_datetime)) then
       DateTimeString = "[missing]"
    else
       DateTimeString = Construct_KVT_DateTime(US_MDS%start_of_obs_datetime)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_of_obs_datetime: "//trim(DateTimeString)

    call AsciiWrite_US(US_MDS%Obs_US,fileunit,&
                       trim(prefix)//"%Obs_US",PrintAll,error_flag)
    if (error_flag .ne. no_error) return

    IF (associated(US_MDS%Meas_US)) THEN
       s = size(US_MDS%Meas_US)
       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF

       DO m=1,s,step
          write(str_cntr,"(i2.2)",err=998) m
          call AsciiWrite_US(US_MDS%Meas_US(m),fileunit,&
               trim(prefix)//"%Meas_US("//trim(adjustl(str_cntr))//")",&
               PrintAll,error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
        write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Meas_US(:) = [not associated]"
    END IF

    return

998 call logmsg(log_error,"conversion error in AsciiWrite_L1B_US_MDS: "//&
         "could not convert the counter m to a string ..")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L1B_US_MDS: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L1B_US_MDS
    !  #]
  subroutine Read_L1B_US_MDS(US_DSD,fileunit,N_Meas_Max,&
                             N_range_gates,US_MDS,error_flag)
    !  #[

    TYPE(DSD_type),         pointer     :: US_DSD       ! input
    !integer,                intent(in)  :: fileunit     ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,                intent(in)  :: N_Meas_Max   ! input 
    !                       (used for checking validity of the dataset !)
    integer,                intent(in)  :: N_range_gates ! input
    !                       (used for checking validity of the dataset !)
    TYPE(L1B_US_MDS_type),  pointer     :: US_MDS       ! result
    integer,                intent(out) :: error_flag   ! result    

    ! local variables
    integer           :: m
    character(len=2)  :: txt1, txt2

    error_flag = no_error

    ! See the files: L1bP_Draft_1/aeolus/common/PFR/src/
    !        PFR_LevelOneBProductGroundWindDetectionDSR.cc/.hh       
    ! for the code that defines this datablock in the L1BP

    IF (.not. associated(US_DSD)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_US_MDS: "//&
            "the pointer US_DSD seems not associated")
       error_flag = error_programming
       return
    END IF

    IF (.not. associated(US_MDS)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_US_MDS: "//&
            "the pointer US_MDS seems not associated")
       error_flag = error_programming
       return
    END IF

    ! read the 12 byte datetime field
    call read_DateTime_from_bin_file(fileunit,&
         US_MDS%start_of_obs_datetime,error_flag)
    if (error_flag .ne. no_error) return

    call Read_US(US_MDS%Obs_US, fileunit, N_range_gates+1, error_flag)
    IF (error_flag .ne. no_error) return

    IF (.not. associated(US_MDS%Meas_US)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_US_MDS: "//&
            "the datastructure US_MDS%Meas_US(:) seems to be "//&
            "not associated ....")
       error_flag = error_programming
       return
    END IF

    ! check if the struct was initialised with the correct nr of measurements
    IF (N_meas_Max .ne. size(US_MDS%Meas_US)) THEN
       write(txt1,*,err=998) size(US_MDS%Meas_US)
       write(txt2,*,err=999) N_meas_Max
       call logmsg(log_error,"ERROR in Read_L1B_US_MDS: "//&
            "the datastructure L1B%US_MDS%Meas_US(:) has room for "//&
            trim(adjustl(txt1))//&
            " measurements, but the nr of measurements in the current "//&
            "datafile seems to be "//&
            trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF

    DO m=1,size(US_MDS%Meas_US)
       call Read_US(US_MDS%Meas_US(m), fileunit, N_range_gates+1, error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    return

998 call logmsg(log_error,"ERROR in Read_L1B_US_MDS: could not convert "//&
         "size(US_MDS%Meas_US) from integer to string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in Read_L1B_US_MDS: could not convert "//&
         "N_meas_Max from integer to string")
    error_flag = error_programming
    return

  end subroutine Read_L1B_US_MDS
    !  #]
  subroutine Write_L1B_US_MDS(US_MDS,fileunit,error_flag)
    !  #[
    TYPE(L1B_US_MDS_type),  pointer     :: US_MDS       ! input
    !integer,                intent(in)  :: fileunit     ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,                intent(out) :: error_flag   ! output

    ! local variables
    integer :: m

    error_flag = no_error

    IF (.not. associated(US_MDS)) THEN
       call logmsg(log_error,"ERROR in Write_L1B_US_MDS: "//&
            "the pointer US_MDS seems not associated")
       error_flag = error_programming
       return
    END IF

    call logmsg(log_debug,"writing the binary US_MDS")

    ! write the 12 byte datetime field
    call write_DateTime_to_bin_file(fileunit,&
         US_MDS%start_of_obs_datetime,error_flag)

    call Write_US(US_MDS%Obs_US, fileunit, error_flag)
    IF (error_flag .ne. no_error) return

    IF (.not. associated(US_MDS%Meas_US)) THEN
       call logmsg(log_error,"ERROR in Write_L1B_US_MDS: "//&
            "the datastructure US_MDS%Meas_US(:) seems to be "//&
            "not associated ....")
       error_flag = error_programming
       return
    END IF

    DO m=1,size(US_MDS%Meas_US)
       call Write_US(US_MDS%Meas_US(m), fileunit, error_flag)
       IF (error_flag .ne. no_error) return
    END DO

  end subroutine Write_L1B_US_MDS
    !  #]
  function GetByteSize_L1B_US_MDS(US_MDS) result(c_bytesize)
    !  #[
    TYPE(L1B_US_MDS_type),  pointer :: US_MDS ! input
    integer :: c_bytesize ! result

    c_bytesize = 0

    if (.not. associated(US_MDS)) return

    !                                     file (mem)
    c_bytesize = c_bytelen_DateTime + & ! 12 (20)
                 GetByteSize_US(US_MDS%Obs_US)

    if (associated(US_MDS%Meas_US)) then
       c_bytesize = c_bytesize + &
            size(US_MDS%Meas_US) * &
            GetByteSize_US(US_MDS%Meas_US(1))
    end if

    ! typical sizes
    ! memory size = 20 + 700 + 30*700 = 21720 bytes
    ! file   size = 12 + 650 + 30*650 = 20162 bytes

  end function GetByteSize_L1B_US_MDS
    !  #]
  !---------------------------------------------------------------------
end module L1B_US_MDS
