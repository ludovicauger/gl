module L1B_Meas_ADS
  !  #[ Documentation

  !     a module to handle the Measurement (Meas) annotation dataset
  !
  !     See also the L1BP files: 
  !          L1bP_Draft_1/aeolus/common/PFR/src/
  !             PFR_LevelOneBProductUsefulSignalDSR.cc
  !             PFR_LevelOneBProductUsefulSignalDSR.hh
  !     for the code that defines this datablock in the L1BP
  !
  !     Written by D. Tan, ECMWF
  !       based on L1B_PCD_MDS and L1B_US_MDS written by J. de Kloe, KNMI 
  !     created:     01-09-2005
  !
  !  Modifications:
  !  15-Sep-2005 D. Tan,    Fixed length for reference pulse allocation.
  !  25-Okt-2005 J. de Kloe, corrected end label for L1B_Meas_ADS_type,
  !                          removed some memory leaks, 
  !                          repaired error handling
  !  10-Jan-2006 J. de Kloe new DateTime type
  !  21-Feb-2006 P. Poli    Upgraded to DLR IODD L1B-IODD.231105
  !  28-Mar-2006 P. Poli    Upgrade to DLR IODD AE.TN.DLR.APM-L1B.150206
  !  12-May-2006 D. Tan     Null use of ParKind1 module
  !  03-Nov-2006 P. Poli    upgrade to L1BP v1.04 ;
  !                         moved and cleaned-up reading part
  !  30-Nov-2006 D. Tan     Type change IntAs to IntAus for Mie 
  !                         spectrometer counts
  !  03-Jan-2008 J. de Kloe added nullify statements to make the code
  !                         more robust
  !  16-Jan-2008 J. de Kloe phase out integer kind i_ 
  !  23-Jul-2010 J. de Kloe completely rewritten, added Write, AsciiWrite
  !                         and GetByteSize routines, and reordered all
  !                         subroutines to match the order in which the 
  !                         data structure types are defined
  !  18-Nov-2010 J. de Kloe updated IODD referencing in comments
  !                         and make some integer conversions explicit
  !  13-May-2011 J. de Kloe add a forgotten REALACC command
  !  23-May-2011 J. de Kloe remove an unused PrintAll switch
  !  16-Feb-2012 J. de kloe simplify Get_ByteSize* functions
  !  15-Jan-2014 J. de Kloe adapted to L1B v6.02
  !  06-Mar-2014 J. de Kloe move to buffering file IO for binary files
  !  08-Apr-2014 J. de Kloe remove workaround_allow_nonzerocontent
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Numerics, only: i8_, real2txt
  USE DataSetDescriptor, only: DSD_type
  USE EE_CFI_Datatypes, only: &
       DateTimeType,Construct_KVT_DateTime, InitDateTime,  &
       read_DateTime_from_bin_file, DateTimeMissing, &
       read_IntAus_from_bin_file, missing_indicator_IntAus, IntAus, &
       read_IntAul_from_bin_file, missing_indicator_IntAul, IntAul, &
       read_IntAl_from_bin_file,  missing_indicator_IntAl,  IntAl, &
       read_FAdoxy_from_bin_file, missing_indicator_FAdoxy, FAdoxy, &
       Write_IntAus_to_bin_file, SetIntAus_or_missing, &
       Write_FAdoxy_to_bin_file, SetFAdoFull_or_missing, &
       Write_IntAl_to_bin_file, SetIntAl_or_missing, &
       Write_IntAul_to_bin_file, SetIntAul_or_missing, &
       write_DateTime_to_bin_file, &
       write_sparebytes_to_bin_file, read_sparebytes_from_bin_file, &
       read_Boolean_from_bin_file, write_Boolean_to_bin_file, &
       maxlen_DateTime_KVT, maxlen_IntAus, &
       maxlen_FAdoxy_full, maxlen_IntAl, maxlen_IntAul, &
       c_bytelen_IntAl, c_bytelen_IntAus, c_bytelen_FAdoxy, &
       c_bytelen_Bool, c_bytelen_IntAul, c_bytelen_DateTime
  
  USE DirectBinaryIO, only: SetFilePointer, AdvanceFilePointer, &
       DirectBinaryIO_fileunit_type
  USE LunManager, only: fileunit_stdout
  USE Logging, only: Init_Logging, logmsg, &
                     log_debug,log_info,log_progress,log_warn,log_error
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
                          error_reading_file, error_writing_file
  !  #]
  !  #[ type definitions

  implicit none

  ! see sec. 6.3.4, table 6-17+6-24, of L1B IODD v.4.02
  TYPE Mie_spectrometer_count_type
     integer(IntAus), dimension(20) :: spectrometer_count
  END TYPE Mie_spectrometer_count_type

  ! see sec. 6.3.4, table 6-18, of L1B IODD v.4.02
  TYPE Rayl_spectrometer_count_type
     real(FAdoxy) :: spectrometer_count
  END TYPE Rayl_spectrometer_count_type

  ! see sec. 6.3.4, table 6-19, of L1B IODD v.4.02
  TYPE mie_measurement_spectrum_type
     type(Mie_spectrometer_count_type), &
          dimension(:), pointer :: Mie_spectra_alt_bin
  END TYPE mie_measurement_spectrum_type

  ! see sec. 6.3.4, tables 6-20+6-21+6-22, of L1B IODD v.4.02
  TYPE time_delay_type
     integer(IntAl), dimension(:), pointer :: bin_layer_integration_time  ![TMC]
     integer(IntAl)                        :: background_integration_time ![TMC]
  END TYPE time_delay_type

  ! see sec. 6.3.4, table 6-23, of L1B IODD v.4.02
  TYPE validity_indicator_type
     logical :: measurement_data_present
     logical :: Mie_measurement_sp_valid
     logical :: Rayleigh_measurement_sp_valid
     logical :: measurement_laser_freq_locked
     logical :: spacecraft_attitude_on_target
  END TYPE validity_indicator_type

  ! see sec. 6.3.4, table 6-16, of L1B IODD v.4.02
  TYPE L1B_Meas_ADS_type
     type(DateTimeType)  :: start_of_obs_datetime    ! UTC
     integer(IntAul)     :: Num_of_Reference_Pulses
     ! 4-byte spare
     type(Mie_spectrometer_count_type),  &
          dimension(:), pointer :: Mie_reference_pulses
     type(Rayl_spectrometer_count_type), &
          dimension(:), pointer :: Rayleigh_reference_pulses_A
     type(Rayl_spectrometer_count_type), &
          dimension(:), pointer :: Rayleigh_reference_pulses_B
     type(mie_measurement_spectrum_type), &
          dimension(:), pointer :: Mie_measurement_data
     type(time_delay_type)      :: Mie_time_delays
     type(time_delay_type)      :: Rayleigh_time_delays
     type(validity_indicator_type), &
          dimension(:), pointer :: validity_indicators
  END TYPE L1B_Meas_ADS_type
  !  #]
contains
  !---------------------------------------------------------------------
  subroutine Init_alt_bin_Mie_spectrometer(alt_bin_Mie_spectrometer_counts)
    !  #[
    TYPE(Mie_spectrometer_count_type), &
         intent(out) :: alt_bin_Mie_spectrometer_counts

    alt_bin_Mie_spectrometer_counts%spectrometer_count(:) = &
         missing_indicator_IntAus

  end subroutine Init_alt_bin_Mie_spectrometer
    !  #]
  subroutine Print_alt_bin_Mie_spectrom(alt_bin_Mie_spectrometer_counts, &
                                        PrintAll, prefix, error_flag)
    !  #[
    TYPE(Mie_spectrometer_count_type), &
                      intent(in)  :: alt_bin_Mie_spectrometer_counts ! input
    logical,          intent(in)  :: PrintAll   ! input
    character(len=*), intent(in)  :: prefix     ! input
    integer,          intent(out) :: error_flag ! output

    call AsciiWrite_alt_bin_Mie_spectrom(alt_bin_Mie_spectrometer_counts, &
                                         fileunit_stdout, PrintAll, prefix, &
                                         error_flag)

  end subroutine Print_alt_bin_Mie_spectrom
    !  #]
  subroutine AsciiWrite_alt_bin_Mie_spectrom(alt_bin_Mie_spectrometer_counts, &
                                             fileunit, PrintAll, prefix, &
                                             error_flag)
    !  #[
    TYPE(Mie_spectrometer_count_type), &
                      intent(in)  :: alt_bin_Mie_spectrometer_counts ! input
    integer,          intent(in)  :: fileunit   ! input
    logical,          intent(in)  :: PrintAll   ! input
    character(len=*), intent(in)  :: prefix     ! input
    integer,          intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_IntAus) :: str_IntAus
    character(len=2)             :: str_cntr
    integer                      :: i, s, step

    s = size(alt_bin_Mie_spectrometer_counts%spectrometer_count)
    IF (PrintAll .or. (s .le. 1) ) THEN
       step=1
    ELSE
       step = s-1
    END IF

    do i=1,s,step
       write(str_cntr,"(i2.2)",err=998) i
       
       call SetIntAus_or_missing(&
               alt_bin_Mie_spectrometer_counts%spectrometer_count(i),&
               str_IntAus,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%spectrometer_count("//&
            trim(adjustl(str_cntr))//") = "//trim(str_IntAus)
    enddo
    return

998 call logmsg(log_error,"ERROR in AsciiWrite_alt_bin_Mie_spectrom: "//&
         "could not convert the counter i to a string ..")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_alt_bin_Mie_spectrom: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_alt_bin_Mie_spectrom
    !  #]
  function GetByteSize_alt_bin_Mie_spectr() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 20*c_bytelen_IntAus

    ! typical sizes
    ! memory size = 20*4 = 80 bytes
    ! file   size = 20*2 = 40 bytes

  end function GetByteSize_alt_bin_Mie_spectr
    !  #]
  subroutine Write_alt_bin_Mie_Spectrometer(fileunit, &
                                            alt_bin_Mie_spectrometer_counts,&
                                            error_flag)
    !  #[
    !integer, intent(in)  :: fileunit                        ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(Mie_spectrometer_count_type), &
             intent(in)  :: alt_bin_Mie_spectrometer_counts ! input
    integer, intent(out) :: error_flag                      ! result    

    ! local variables
    integer         :: i, s

    s = size(alt_bin_Mie_spectrometer_counts%spectrometer_count)
    DO i = 1, s
      call write_IntAus_to_bin_file(fileunit,&
           alt_bin_Mie_spectrometer_counts%spectrometer_count(i), error_flag)
      IF (error_flag .ne. no_error) return
      
    END DO
    
  end subroutine Write_alt_bin_Mie_Spectrometer
    !  #]
  subroutine Read_alt_bin_Mie_Spectrometer(fileunit, &
                                           alt_bin_Mie_spectrometer_counts,&
                                           error_flag)
    !  #[
    !integer, intent(in)  :: fileunit                        ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(Mie_spectrometer_count_type), &
             intent(out) :: alt_bin_Mie_spectrometer_counts ! output
    integer, intent(out) :: error_flag                      ! result    

    ! local variables
    integer         :: i, s

    s = size(alt_bin_Mie_spectrometer_counts%spectrometer_count)
    DO i = 1, s
      call read_IntAus_from_bin_file(fileunit,&
           alt_bin_Mie_spectrometer_counts%spectrometer_count(i), error_flag)
      IF (error_flag .ne. no_error) return
      
    END DO
    
  end subroutine Read_alt_bin_Mie_Spectrometer
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_alt_bin_Rayl_spectrometer(altbin_Rayl_spectrometer_counts)
    !  #[
    TYPE(Rayl_spectrometer_count_type), &
         intent(out) :: altbin_Rayl_spectrometer_counts

    altbin_Rayl_spectrometer_counts%spectrometer_count = &
         missing_indicator_FAdoxy

  end subroutine Init_alt_bin_Rayl_spectrometer
    !  #]
  subroutine Print_alt_bin_Rayl_spectrom(altbin_Rayl_spectrometer_counts, &
                                         prefix, error_flag)
    !  #[
    TYPE(Rayl_spectrometer_count_type), &
                      intent(in)  :: altbin_Rayl_spectrometer_counts ! input
    character(len=*), intent(in)  :: prefix     ! input
    integer,          intent(out) :: error_flag ! output

    call AsciiWrite_altbin_Rayl_spectrom(altbin_Rayl_spectrometer_counts, &
                                         fileunit_stdout, prefix, &
                                         error_flag)

  end subroutine Print_alt_bin_Rayl_spectrom
    !  #]
  subroutine AsciiWrite_altbin_Rayl_spectrom(altbin_Rayl_spectrometer_counts, &
                                             fileunit, prefix, &
                                             error_flag)
    !  #[
    TYPE(Rayl_spectrometer_count_type), &
                      intent(in)  :: altbin_Rayl_spectrometer_counts ! input
    integer,          intent(in)  :: fileunit   ! input
    character(len=*), intent(in)  :: prefix     ! input
    integer,          intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy

    call SetFAdoFull_or_missing(&
         altbin_Rayl_spectrometer_counts%spectrometer_count,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%spectrometer_count = "//trim(str_FAdoxy)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_alt_bin_Rayl_spectrom: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_altbin_Rayl_spectrom
    !  #]
  function GetByteSize_alt_bin_Rayl_spectr() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_FAdoxy

    ! typical sizes
    ! memory size = 1*8 = 8 bytes
    ! file   size = 1*8 = 8 bytes

  end function GetByteSize_alt_bin_Rayl_spectr
    !  #]
  subroutine Write_alt_bin_Rayl_spectrometer(fileunit, &
                                             altbin_Rayl_spectrometer_counts,&
                                             error_flag)
    !  #[
    !integer, intent(in)  :: fileunit                        ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(Rayl_spectrometer_count_type), &
             intent(in)  :: altbin_Rayl_spectrometer_counts ! input
    integer, intent(out) :: error_flag                      ! result    

    call write_FAdoxy_to_bin_file(fileunit,&
         altbin_Rayl_spectrometer_counts%spectrometer_count, error_flag)
    IF (error_flag .ne. no_error) return
    
  end subroutine Write_alt_bin_Rayl_spectrometer
    !  #]
  subroutine Read_alt_bin_Rayl_ref_pulses(fileunit, &
                                          altbin_Rayl_spectrometer_counts,&
                                          error_flag)
    !  #[
    !integer, intent(in)  :: fileunit                        ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(Rayl_spectrometer_count_type), &
             intent(out) :: altbin_Rayl_spectrometer_counts ! output
    integer, intent(out) :: error_flag                      ! result    

    call read_FAdoxy_from_bin_file(fileunit,&
         altbin_Rayl_spectrometer_counts%spectrometer_count, error_flag)
    IF (error_flag .ne. no_error) return
    
  end subroutine Read_alt_bin_Rayl_ref_pulses
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_Mie_measurement_data(Mie_measurement_spectrum, N_range_gates, &
                                       error_flag)
    !  #[
    TYPE(mie_measurement_spectrum_type), &
             intent(out) :: Mie_measurement_spectrum ! output
    integer, intent(in)  :: N_range_gates            ! input
    integer, intent(out) :: error_flag               ! output

    ! local variables
    integer :: AllocStatus, r
    integer :: N_rows

    N_rows = N_range_gates + 1 ! include one background radiation sample

    allocate(Mie_measurement_spectrum%Mie_spectra_alt_bin(N_rows),&
             stat=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error,"Allocation failure in subroutine "//&
                   "Init_Mie_measurement_data")
       error_flag = error_allocate
       return
    END IF

    DO r=1,N_rows
       call Init_alt_bin_Mie_spectrometer(&
            Mie_measurement_spectrum%Mie_spectra_alt_bin(r))
    END DO

  end subroutine Init_Mie_measurement_data
    !  #]
  subroutine Delete_Mie_measurement_data(Mie_measurement_spectrum)
    !  #[
    TYPE(mie_measurement_spectrum_type) :: Mie_measurement_spectrum

    IF (associated(Mie_measurement_spectrum%Mie_spectra_alt_bin)) THEN
       deallocate(Mie_measurement_spectrum%Mie_spectra_alt_bin)
       nullify(Mie_measurement_spectrum%Mie_spectra_alt_bin)
    END IF

  end subroutine Delete_Mie_measurement_data
    !  #]
  subroutine Print_Mie_measurement_data(Mie_measurement_spectrum,&
                                        prefix, PrintAll, error_flag)
    !  #[
    TYPE(mie_measurement_spectrum_type), &
                      intent(in)  :: Mie_measurement_spectrum ! input
    character(len=*), intent(in)  :: prefix     ! input
    logical,          intent(in)  :: PrintAll   ! input
    integer,          intent(out) :: error_flag ! output

    call AsciiWrite_Mie_measurement_data(Mie_measurement_spectrum,&
                          fileunit_stdout, prefix, PrintAll, error_flag)

  end subroutine Print_Mie_measurement_data
    !  #]
  subroutine AsciiWrite_Mie_measurement_data(Mie_measurement_spectrum,&
                  fileunit, prefix, PrintAll, error_flag)
    !  #[
    TYPE(mie_measurement_spectrum_type), &
                      intent(in)  :: Mie_measurement_spectrum ! input
    integer,          intent(in)  :: fileunit   ! input
    character(len=*), intent(in)  :: prefix     ! input
    logical,          intent(in)  :: PrintAll   ! input
    integer,          intent(out) :: error_flag ! output

    ! local variables
    integer          :: r, s, step
    character(len=2) :: str_cntr

    IF (associated(Mie_measurement_spectrum%Mie_spectra_alt_bin)) THEN
       s = size(Mie_measurement_spectrum%Mie_spectra_alt_bin)
       
       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF

       DO r=1,s,step
          write(str_cntr,"(i2.2)",err=999) r

          call AsciiWrite_alt_bin_Mie_spectrom(&
               Mie_measurement_spectrum%Mie_spectra_alt_bin(r), fileunit, &
               PrintAll,trim(prefix)//"%Mie_spectra_alt_bin("//&
               trim(adjustl(str_cntr))//")", error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_spectra_alt_bin [not associated]"
    END IF

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Mie_measurement_data: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Mie_measurement_data
    !  #]
  function GetByteSize_Mie_Meas_data(Mie_measurement_spectrum) result(c_bytesize)
    !  #[
    TYPE(mie_measurement_spectrum_type), &
                      intent(in)  :: Mie_measurement_spectrum ! input
    integer :: c_bytesize ! result

    c_bytesize = 0
    
    if (associated(Mie_measurement_spectrum%Mie_spectra_alt_bin)) then
       c_bytesize = c_bytesize + &
            size(Mie_measurement_spectrum%Mie_spectra_alt_bin) * &
            GetByteSize_alt_bin_Mie_spectr()
    end if

    ! typical sizes
    ! memory size = 25*80 = 2000 bytes
    ! file   size = 25*40 = 1000 bytes

  end function GetByteSize_Mie_Meas_data
    !  #]
  subroutine Write_Mie_measurement_data(fileunit,Mie_meas_spec_data,&
                                        error_flag)
    !  #[
    !integer, intent(in)    :: fileunit           ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(mie_measurement_spectrum_type), &
             intent(inout) :: Mie_meas_spec_data ! input
    integer, intent(out)   :: error_flag         ! result    

    ! local variables
    integer  :: r

    IF (.not. associated(Mie_meas_spec_data%Mie_spectra_alt_bin)) THEN
       call logmsg(log_error,"ERROR in Write_Mie_measurement_data(): "//&
            "the datastructure Mie_meas_spec_data%Mie_spectra_alt_bin(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF

    ! write the Mie_spectra_alt_bin structure for the 24+1 rows
    DO r=1,size(Mie_meas_spec_data%Mie_spectra_alt_bin)
       call Write_alt_bin_Mie_Spectrometer(fileunit,&
                         Mie_meas_spec_data%Mie_spectra_alt_bin(r),&
                         error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    return

  end subroutine Write_Mie_measurement_data
    !  #]
  subroutine Read_Mie_measurement_data(fileunit,Mie_meas_spec_data,&
                                       N_range_gates, error_flag)
    !  #[
    !integer, intent(in)    :: fileunit           ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(mie_measurement_spectrum_type), &
             intent(inout) :: Mie_meas_spec_data ! input/output
    integer, intent(in)    :: N_range_gates      ! input
    !                       (used for checking validity of the dataset !)
    integer, intent(out)   :: error_flag         ! result    

    ! local variables
    integer  :: r
    integer :: N_rows
    character(len=30) :: txt1, txt2

    N_rows = N_range_gates + 1 ! include one background radiation sample

    IF (.not. associated(Mie_meas_spec_data%Mie_spectra_alt_bin)) THEN
       call logmsg(log_error,"ERROR in Read_Mie_measurement_data(): "//&
            "the datastructure Mie_meas_spec_data%Mie_spectra_alt_bin(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF

    ! check if the struct was initialised with the correct nr of rangegates
    IF (N_rows .ne. size(Mie_meas_spec_data%Mie_spectra_alt_bin)) THEN
       write(txt1,*,err=998) size(Mie_meas_spec_data%Mie_spectra_alt_bin)
       write(txt2,*,err=999) N_rows

       call logmsg(log_error,"ERROR in Read_Mie_measurement_data(): "//&
            "the datastructure Mie_meas_spec_data(:) has room for "//&
            trim(adjustl(txt1))//" rows, but the nr of rows "//&
            "in the current datafile seems to be "//trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF

    ! read the Mie_spectra_alt_bin structure for the 24+1 rows
    DO r=1,N_rows ! 24+1
       call Read_alt_bin_Mie_Spectrometer(fileunit,&
                         Mie_meas_spec_data%Mie_spectra_alt_bin(r),&
                         error_flag)
       IF (error_flag .ne. no_error) return
    END DO

  return

998 call logmsg(log_error,"ERROR in Read_Mie_measurement_data: could "//&
         "not convert size(Mie_meas_spec_data%Mie_spectra_alt_bin) to string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in Read_Mie_measurement_data: "//&
         "could not convert N_range_gates to string")
    error_flag = error_programming
    return

  end subroutine Read_Mie_measurement_data
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_Measurement_time_delay(time_delays, N_range_gates, &
                                         error_flag)
    !  #[
    TYPE(time_delay_type)             :: time_delays     ! output
    integer,              intent(in)  :: N_range_gates   ! input
    integer,              intent(out) :: error_flag      ! output

    ! local variables
    integer :: AllocStatus, r

    error_flag = no_error

    IF (N_range_gates .eq. 0) THEN
       nullify(time_delays%bin_layer_integration_time)
    ELSE
       allocate(time_delays%bin_layer_integration_time(N_range_gates),&
            stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "Init_Measurement_time_delay")
          error_flag = error_allocate
          return
       END IF

       DO r=1,N_range_gates
          time_delays%bin_layer_integration_time(r) = missing_indicator_IntAl
       END DO
    END IF

    time_delays%background_integration_time = missing_indicator_IntAl

  end subroutine Init_Measurement_time_delay
    !  #]
  subroutine AsciiWrite_Measurem_time_delay(time_delays, fileunit, &
                                            prefix, PrintAll, error_flag)
    !  #[
    TYPE(time_delay_type), intent(in)  :: time_delays ! input
    integer,               intent(in)  :: fileunit    ! input
    character(len=*),      intent(in)  :: prefix      ! input
    logical,               intent(in)  :: PrintAll    ! input
    integer,               intent(out) :: error_flag  ! output

    ! local variables
    integer                     :: m, s, step
    character(len=maxlen_IntAl) :: str_IntAl
    character(len=2)            :: str_cntr

    write(fileunit,"(a)",err=999) "REALACC(12)"

    IF (associated(time_delays%bin_layer_integration_time)) THEN
       s = size(time_delays%bin_layer_integration_time)

       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF

       DO m=1,s,step
          write(str_cntr,"(i2.2)",err=998) m

          call SetIntAl_or_Missing(time_delays%bin_layer_integration_time(m),&
                                   str_IntAl,error_flag)
          if (error_flag .ne. no_error) return
          write(fileunit,"(a)",err=999) &
               trim(prefix)//"%bin_layer_integration_time("//&
               trim(adjustl(str_cntr))//") = "//trim(str_IntAl)//" [TMC]"
       END DO
       
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%bin_layer_integration_time(:) [not associated]"
    END IF

    call SetIntAl_or_Missing(time_delays%background_integration_time,&
                             str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
               trim(prefix)//"%background_integration_time = "//&
               trim(str_IntAl)//" [TMC]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

998 call logmsg(log_error,&
         "conversion error in AsciiWrite_Measurem_time_delay: "//&
         "could not convert the counter m to a string ..")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Measurem_time_delay: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Measurem_time_delay
    !  #]
  subroutine Delete_Measurement_time_delay(time_delays)
    !  #[
    TYPE(time_delay_type) :: time_delays ! output

    IF (associated(time_delays%bin_layer_integration_time)) THEN
       deallocate(time_delays%bin_layer_integration_time)
       nullify(time_delays%bin_layer_integration_time)
    END IF

  end subroutine Delete_Measurement_time_delay
    !  #]
  function GetByteSize_Meas_time_delay(time_delays) result(c_bytesize)
    !  #[
    TYPE(time_delay_type), intent(in) :: time_delays ! input
    integer :: c_bytesize ! result

    c_bytesize = 0
    
    if (associated(time_delays%bin_layer_integration_time)) then
       c_bytesize = c_bytesize + &
            size(time_delays%bin_layer_integration_time) * &
            c_bytelen_IntAl
    end if

    c_bytesize = c_bytesize + c_bytelen_IntAl

    ! typical sizes
    ! memory size = 24*4 + 4 = 100 bytes
    ! file   size = 24*4 + 4 = 100 bytes

  end function GetByteSize_Meas_time_delay
    !  #]
  subroutine Write_measurement_time_delay(fileunit, time_delays, error_flag)
    !  #[
    !integer,               intent(in)  :: fileunit      ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(time_delay_type), intent(in)  :: time_delays   ! input
    integer,               intent(out) :: error_flag    ! output

    ! local variables
    integer :: i, s

   IF (.not. associated(time_delays%bin_layer_integration_time)) THEN
       call logmsg(log_error,"ERROR in Write_measurement_time_delay(): "//&
            "the datastructure time_delays%bin_layer_integration_time(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF

    ! read bin_layer_integration_time
    s = size(time_delays%bin_layer_integration_time)
    do i = 1, s
      call write_IntAl_to_bin_file(fileunit,&
           time_delays%bin_layer_integration_time(i),error_flag)
      IF (error_flag .ne. no_error) return
    enddo

    ! read background_integration_time
    call write_IntAl_to_bin_file(fileunit,&
         time_delays%background_integration_time,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_measurement_time_delay
    !  #]
  subroutine Read_measurement_time_delay(fileunit, time_delays, &
                                         N_range_gates, error_flag)
    !  #[
    !integer,  intent(in)   :: fileunit      ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(time_delay_type), &
             intent(inout) :: time_delays   ! output
    integer, intent(in)    :: N_range_gates ! input
    !                         (used for checking validity of the dataset !)
    integer,  intent(out)  :: error_flag    ! result    

    ! local variables
    integer(IntAl)    :: value_IntAl
    integer           :: i, s
    character(len=30) :: txt1, txt2

   IF (.not. associated(time_delays%bin_layer_integration_time)) THEN
       call logmsg(log_error,"ERROR in Read_measurement_time_delay(): "//&
            "the datastructure time_delays%bin_layer_integration_time(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF

    ! check if the struct was initialised with the correct nr of rangegates
    IF (N_range_gates .ne. size(time_delays%bin_layer_integration_time)) THEN
       write(txt1,*,err=998) size(time_delays%bin_layer_integration_time)
       write(txt2,*,err=999) N_range_gates

       call logmsg(log_error,"ERROR in Read_measurement_time_delay(): "//&
            "the datastructure time_delays%bin_layer_integration_time(:) "//&
            "has room for "//trim(adjustl(txt1))//" rangebins, "//&
            "but the nr of rangebins "//&
            "in the current datafile seems to be "//trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF

    ! read bin_layer_integration_time
    s = size(time_delays%bin_layer_integration_time)
    do i = 1, s
      call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
      IF (error_flag .ne. no_error) return
      time_delays%bin_layer_integration_time(i)=value_IntAl
    enddo

    ! read background_integration_time
    call read_IntAl_from_bin_file(fileunit,value_IntAl,error_flag)
    IF (error_flag .ne. no_error) return
    time_delays%background_integration_time = value_IntAl

    return

998 call logmsg(log_error,"ERROR in Read_measurement_time_delay: could "//&
         "not convertsize(time_delays%bin_layer_integration_time) to string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in Read_measurement_time_delay: "//&
         "could not convert N_range_gates to string")
    error_flag = error_programming
    return

  end subroutine Read_measurement_time_delay
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_validity_indicators( validity_indicators )
    !  #[
    TYPE(validity_indicator_type)       :: validity_indicators ! output

    validity_indicators%measurement_data_present      = .false.
    validity_indicators%Mie_measurement_sp_valid      = .false.
    validity_indicators%Rayleigh_measurement_sp_valid = .false.
    validity_indicators%measurement_laser_freq_locked = .false.
    validity_indicators%spacecraft_attitude_on_target = .false.

  end subroutine Init_validity_indicators
    !  #]
  subroutine Print_validity_indicators(validity_indicators, &
                                       prefix, error_flag)
    !  #[
    TYPE(validity_indicator_type), &
                      intent(in)  :: validity_indicators ! input
    character(len=*), intent(in)  :: prefix      ! input
    integer,          intent(out) :: error_flag  ! output

    call AsciiWrite_validity_indicators(validity_indicators, fileunit_stdout, &
                                        prefix, error_flag)

  end subroutine Print_validity_indicators
    !  #]
  subroutine AsciiWrite_validity_indicators(validity_indicators, fileunit, &
                                            prefix, error_flag)
    !  #[
    TYPE(validity_indicator_type), &
                      intent(in)  :: validity_indicators ! input
    integer,          intent(in)  :: fileunit    ! input
    character(len=*), intent(in)  :: prefix      ! input
    integer,          intent(out) :: error_flag  ! output

    ! local variable
    character(len=5) :: txt

    if (validity_indicators%measurement_data_present) then
       txt = "true"
    else
       txt = "false"
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%measurement_data_present = "//trim(txt)

    if (validity_indicators%Mie_measurement_sp_valid) then
       txt = "true"
    else
       txt = "false"
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_measurement_sp_valid = "//trim(txt)

    if (validity_indicators%Rayleigh_measurement_sp_valid) then
       txt = "true"
    else
       txt = "false"
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_measurement_sp_valid = "//trim(txt)

    if (validity_indicators%measurement_laser_freq_locked) then
       txt = "true"
    else
       txt = "false"
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%measurement_laser_freq_locked = "//trim(txt)

    if (validity_indicators%spacecraft_attitude_on_target) then
       txt = "true"
    else
       txt = "false"
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%spacecraft_attitude_on_target = "//trim(txt)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_validity_indicators: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_validity_indicators
    !  #]
  function GetByteSize_Val_Indicators() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 5*c_bytelen_Bool

    ! typical sizes
    ! memory size = 5*8 = 40 bytes
    ! file   size = 5*1 =  5 bytes

  end function GetByteSize_Val_Indicators
    !  #]
  subroutine Write_validity_indicators(fileunit,validity_indicators,&
                                       error_flag)
    !  #[
    !integer, intent(in)  :: fileunit            ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(validity_indicator_type), &
             intent(in)  :: validity_indicators ! input
    integer, intent(out) :: error_flag          ! result

    call write_Boolean_to_bin_file(fileunit,&
         validity_indicators%measurement_data_present,error_flag)
    IF (error_flag .ne. no_error) return

    call write_Boolean_to_bin_file(fileunit,&
         validity_indicators%Mie_measurement_sp_valid,error_flag)
    IF (error_flag .ne. no_error) return

    call write_Boolean_to_bin_file(fileunit,&
         validity_indicators%Rayleigh_measurement_sp_valid,error_flag)
    IF (error_flag .ne. no_error) return

    call write_Boolean_to_bin_file(fileunit,&
         validity_indicators%measurement_laser_freq_locked,error_flag)
    IF (error_flag .ne. no_error) return

    call write_Boolean_to_bin_file(fileunit,&
         validity_indicators%spacecraft_attitude_on_target,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_validity_indicators
    !  #]
  subroutine Read_validity_indicators(fileunit,validity_indicators,&
                                      error_flag)
    !  #[
    !integer, intent(in)  :: fileunit            ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(validity_indicator_type), &
             intent(out) :: validity_indicators ! output
    integer, intent(out) :: error_flag          ! result

    ! local variables
    logical :: value_l

    call read_Boolean_from_bin_file(fileunit,value_l,error_flag)
    IF (error_flag .ne. no_error) return
    validity_indicators%measurement_data_present      = value_l

    call read_Boolean_from_bin_file(fileunit,value_l,error_flag)
    IF (error_flag .ne. no_error) return
    validity_indicators%Mie_measurement_sp_valid      = value_l

    call read_Boolean_from_bin_file(fileunit,value_l,error_flag)
    IF (error_flag .ne. no_error) return
    validity_indicators%Rayleigh_measurement_sp_valid = value_l

    call read_Boolean_from_bin_file(fileunit,value_l,error_flag)
    IF (error_flag .ne. no_error) return
    validity_indicators%measurement_laser_freq_locked = value_l

    call read_Boolean_from_bin_file(fileunit,value_l,error_flag)
    IF (error_flag .ne. no_error) return
    validity_indicators%spacecraft_attitude_on_target = value_l

  end subroutine Read_validity_indicators
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_L1B_Meas_ADS(Meas_ADS, N_meas, N_range_gates, error_flag)
    !  #[
    TYPE(L1B_Meas_ADS_type), pointer     :: Meas_ADS      ! output
    integer,                 intent(in)  :: N_meas        ! input
    integer,                 intent(in)  :: N_range_gates ! input
    integer,                 intent(out) :: error_flag    ! output
    
    ! local variables
    integer :: AllocStatus, i

    error_flag = no_error
    IF (.not. associated(Meas_ADS) ) THEN
       call logmsg(log_error,"ERROR in Init_L1B_Meas_ADS: "//&
            "pointer Meas_ADS seems not associated !!!")
       error_flag = error_programming
       return
    ENDIF

    call InitDateTime(Meas_ADS%start_of_obs_datetime)

    Meas_ADS%Num_of_Reference_Pulses = missing_indicator_IntAul

    IF (N_meas .eq. 0) THEN
       nullify(Meas_ADS%Mie_reference_pulses,&
               Meas_ADS%Rayleigh_reference_pulses_A,&
               Meas_ADS%Rayleigh_reference_pulses_B,&
               Meas_ADS%Mie_measurement_data,&
               Meas_ADS%validity_indicators)
    ELSE
       ! Allocate the data structure
       allocate(Meas_ADS%Mie_reference_pulses(1:N_meas),&
                Meas_ADS%Rayleigh_reference_pulses_A(1:N_meas),&
                Meas_ADS%Rayleigh_reference_pulses_B(1:N_meas),&
                Meas_ADS%Mie_measurement_data(1:N_meas),&
                Meas_ADS%validity_indicators(1:N_meas),&
                stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Init_L1B_Meas_ADS")
          error_flag = error_allocate
          return
       END IF
       
       ! Initialize the data structure
       do i=1,N_meas
          call Init_alt_bin_Mie_spectrometer(Meas_ADS%Mie_reference_pulses(i))
          call Init_alt_bin_Rayl_spectrometer(Meas_ADS%Rayleigh_reference_pulses_A(i))
          call Init_alt_bin_Rayl_spectrometer(Meas_ADS%Rayleigh_reference_pulses_B(i))
          call Init_Mie_measurement_data(Meas_ADS%Mie_measurement_data(i), &
                                         N_range_gates, error_flag)
          IF (error_flag .ne. no_error) return
          call Init_validity_indicators(Meas_ADS%validity_indicators(i))
       enddo
    END IF

    ! Initialize the time delays - Mie channel
    call Init_Measurement_time_delay(Meas_ADS%Mie_time_delays, &
                                     N_range_gates, error_flag)
    IF (error_flag .ne. no_error) return

    ! Initialize the time delays - Rayleigh channel
    call Init_Measurement_time_delay(Meas_ADS%Rayleigh_time_delays, &
                                     N_range_gates, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Init_L1B_Meas_ADS
    !  #]
  subroutine Delete_L1B_Meas_ADS(Meas_ADS)
    !  #[
    TYPE(L1B_Meas_ADS_type), pointer     :: Meas_ADS

    ! local variable
    integer :: m

    IF (.not. associated(Meas_ADS)) return  ! nothing to do

    IF (associated(Meas_ADS%Mie_reference_pulses)) THEN
       deallocate(Meas_ADS%Mie_reference_pulses)
       nullify(Meas_ADS%Mie_reference_pulses)
    END IF

    ! Rayleigh reference pulses

    IF (associated(Meas_ADS%Rayleigh_reference_pulses_A)) THEN
       deallocate(Meas_ADS%Rayleigh_reference_pulses_A)
       nullify(Meas_ADS%Rayleigh_reference_pulses_A)
    END IF
    IF (associated(Meas_ADS%Rayleigh_reference_pulses_B)) THEN
       deallocate(Meas_ADS%Rayleigh_reference_pulses_B)
       nullify(Meas_ADS%Rayleigh_reference_pulses_B)
    END IF

    ! Mie measurement data
    IF (associated(Meas_ADS%Mie_measurement_data)) THEN
       DO m=1,size(Meas_ADS%Mie_measurement_data) 
          call Delete_Mie_measurement_data(Meas_ADS%Mie_measurement_data(m))
       END DO
       deallocate(Meas_ADS%Mie_measurement_data)
       nullify(Meas_ADS%Mie_measurement_data)
    END IF

    call Delete_Measurement_time_delay(Meas_ADS%Mie_time_delays)
    call Delete_Measurement_time_delay(Meas_ADS%Rayleigh_time_delays)

    IF (associated(Meas_ADS%validity_indicators)) THEN
       deallocate(Meas_ADS%validity_indicators)
       nullify(Meas_ADS%validity_indicators)
    END IF

  end subroutine Delete_L1B_Meas_ADS
    !  #]
  subroutine Print_L1B_Meas_ADS(Meas_ADS, prefix, PrintAll, error_flag)
    !  #[
    TYPE(L1B_Meas_ADS_type), pointer     :: Meas_ADS   ! input
    character(len=*),        intent(in)  :: prefix     ! input
    logical,                 intent(in)  :: PrintAll   ! input
    integer,                 intent(out) :: error_flag ! output

    call AsciiWrite_L1B_Meas_ADS(Meas_ADS, fileunit_stdout, prefix,&
                                 PrintAll, error_flag)

  end subroutine Print_L1B_Meas_ADS
    !  #]
  subroutine AsciiWrite_L1B_Meas_ADS(Meas_ADS, fileunit, prefix,&
                                     PrintAll, error_flag)
    !  #[
    TYPE(L1B_Meas_ADS_type), pointer     :: Meas_ADS   ! input
    integer,                 intent(in)  :: fileunit   ! input
    character(len=*),        intent(in)  :: prefix     ! input
    logical,                 intent(in)  :: PrintAll   ! input
    integer,                 intent(out) :: error_flag ! output

     ! local variables
    integer           :: m, s, step
    character(len=maxlen_DateTime_KVT) :: DateTimeString
    character(len=maxlen_IntAul)       :: str_IntAul
    character(len=2)                   :: str_cntr

    IF (.not. associated(Meas_ADS)) THEN
       call logmsg(log_error,"ERROR in AsciiWrite_L1B_Meas_ADS: "//&
            "Meas_ADS seems not associated. This should never happen")
       error_flag = error_programming
       return
    END IF

    ! print the date and time
    if (DateTimeMissing(Meas_ADS%start_of_obs_datetime)) then
       DateTimeString = "[missing]"
    else
       DateTimeString = Construct_KVT_DateTime(Meas_ADS%start_of_obs_datetime)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_of_obs_datetime   = "//trim(DateTimeString)

    call SetIntAul_or_missing(Meas_ADS%Num_of_Reference_Pulses,&
                              str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_of_Reference_Pulses = "//trim(str_IntAul)

    ! Print the Mie reference pulses
    IF (associated(Meas_ADS%Mie_reference_pulses)) THEN
       s = size(Meas_ADS%Mie_reference_pulses)

       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF

       DO m=1,s,step
          write(str_cntr,"(i2.2)",err=998) m
          call AsciiWrite_alt_bin_Mie_spectrom(&
               Meas_ADS%Mie_reference_pulses(m), fileunit, PrintAll, &
               trim(prefix)//"%Mie_reference_pulses("//&
               trim(adjustl(str_cntr))//")", error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_reference_pulses(:) [not associated]"
    END IF

    write(fileunit,"(a)",err=999) "REALACC(12)"

    ! Print the Rayleigh reference pulses
    IF (associated(Meas_ADS%Rayleigh_reference_pulses_A)) THEN
       s = size(Meas_ADS%Rayleigh_reference_pulses_A)

       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF

       DO m=1,s,step
          write(str_cntr,"(i2.2)",err=998) m
          call AsciiWrite_altbin_Rayl_spectrom(&
               Meas_ADS%Rayleigh_reference_pulses_A(m), fileunit, &
               trim(prefix)//"%Rayleigh_reference_pulses_A("//&
               trim(adjustl(str_cntr))//")", error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayleigh_reference_pulses_A(:) [not associated]"
    END IF

    IF (associated(Meas_ADS%Rayleigh_reference_pulses_B)) THEN
       s = size(Meas_ADS%Rayleigh_reference_pulses_B)

       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF

       DO m=1,s,step
          write(str_cntr,"(i2.2)",err=998) m
          call AsciiWrite_altbin_Rayl_spectrom(&
               Meas_ADS%Rayleigh_reference_pulses_B(m), fileunit, &
               trim(prefix)//"%Rayleigh_reference_pulses_B("//&
               trim(adjustl(str_cntr))//")", error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Rayleigh_reference_pulses_B(:) [not associated]"
    END IF

    write(fileunit,"(a)",err=999) "ENDREALACC"

    ! Print the Mie measurement data
    IF (associated(Meas_ADS%Mie_measurement_data)) THEN
       s = size(Meas_ADS%Mie_measurement_data)

       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF

       DO m=1,s,step
          write(str_cntr,"(i2.2)",err=998) m
          call AsciiWrite_Mie_measurement_data(&
               Meas_ADS%Mie_measurement_data(m), fileunit, &
               trim(prefix)//"%Mie_measurement_data("//&
               trim(adjustl(str_cntr))//")", PrintAll, error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Mie_measurement_data(:) [not associated]"
    END IF

    ! Print the time delays - Mie channel
    call AsciiWrite_Measurem_time_delay(Meas_ADS%Mie_time_delays, fileunit, &
         trim(prefix)//"%Mie_time_delays", PrintAll, error_flag)
    if (error_flag .ne. no_error) return

    ! Print the time delays - Rayleigh channel
    call AsciiWrite_Measurem_time_delay(Meas_ADS%Rayleigh_time_delays,fileunit,&
         trim(prefix)//"%Rayleigh_time_delays", PrintAll, error_flag)
    if (error_flag .ne. no_error) return

    ! Print the validity indicators
    IF (associated(Meas_ADS%validity_indicators)) THEN
       s = size(Meas_ADS%validity_indicators)

       IF (PrintAll .or. (s .le. 1) ) THEN
          step=1
       ELSE
          step = s-1
       END IF

       DO m=1,s,step
          write(str_cntr,"(i2.2)",err=998) m
          call AsciiWrite_validity_indicators(&
               Meas_ADS%validity_indicators(m), fileunit, &
               trim(prefix)//"%validity_indicators("//&
               trim(adjustl(str_cntr))//")", error_flag)
          if (error_flag .ne. no_error) return
       END DO
    ELSE
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%validity_indicators(:) [not associated]"
    END IF

    return

998 call logmsg(log_error,"conversion error in AsciiWrite_L1B_Meas_ADS: "//&
         "could not convert the counter m to a string ..")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L1B_Meas_ADS: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L1B_Meas_ADS
    !  #]
  function GetByteSize_L1B_Meas_ADS(Meas_ADS) result(c_bytesize)
    !  #[
    TYPE(L1B_Meas_ADS_type), pointer :: Meas_ADS   ! input
    integer :: c_bytesize ! result

    c_bytesize = 0

    IF (.not. associated(Meas_ADS)) return
    
    !                                     file (mem)
    c_bytesize = c_bytelen_DateTime + & ! 12 (20)
                 c_bytelen_IntAul + &   !  4 (8)
                 4 ! spare bytes        !  4 (0)
        
    if (associated(Meas_ADS%Mie_reference_pulses)) then
       c_bytesize = c_bytesize + &
            size(Meas_ADS%Mie_reference_pulses) * & ! 30
            GetByteSize_alt_bin_Mie_spectr() ! 40 (80)
    end if

    if (associated(Meas_ADS%Rayleigh_reference_pulses_A)) then
       c_bytesize = c_bytesize + &
            int(size(Meas_ADS%Rayleigh_reference_pulses_A),IntAl) * & ! 30
            GetByteSize_alt_bin_Rayl_spectr() ! 8 (8)
    end if

    if (associated(Meas_ADS%Rayleigh_reference_pulses_B)) then
       c_bytesize = c_bytesize + &
            int(size(Meas_ADS%Rayleigh_reference_pulses_B),IntAl) * & ! 30
            GetByteSize_alt_bin_Rayl_spectr() ! 8 (8)
    end if

    if (associated(Meas_ADS%Mie_measurement_data)) then
       c_bytesize = c_bytesize + &
            int(size(Meas_ADS%Mie_measurement_data),IntAl) * & ! 30
            GetByteSize_Mie_Meas_data(Meas_ADS%Mie_measurement_data(1))
                                                    ! 1000 (2000)
    end if

    c_bytesize = c_bytesize + &
         GetByteSize_Meas_time_delay(Meas_ADS%Mie_time_delays) ! 100 (100)
    
    c_bytesize = c_bytesize + &
         GetByteSize_Meas_time_delay(Meas_ADS%Rayleigh_time_delays) ! 100 (100)

    if (associated(Meas_ADS%validity_indicators)) then
       c_bytesize = c_bytesize + &
            int(size(Meas_ADS%validity_indicators),IntAl) * & ! 30
            GetByteSize_Val_Indicators() ! 5 (40)
    end if

    ! typical sizes
    ! memory size = 20+8+0+30*(80+8+8+2000)+100+100+30*40 = 64308 bytes
    ! file   size = 12+4+4+30*(40+8+8+1000)+100+100+30* 5 = 32050 bytes

  end function GetByteSize_L1B_Meas_ADS
    !  #]
  subroutine Write_L1B_Meas_ADS(fileunit, Meas_ADS,error_flag)
    !  #[
    !integer,                intent(in)  :: fileunit     ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(L1B_Meas_ADS_type),pointer     :: Meas_ADS     ! result
    integer,                intent(out) :: error_flag   ! result    

    ! local variables
    integer           :: m

    error_flag = no_error

    ! See the files: L1bP_Draft_1/aeolus/common/PFR/src/
    !        PFR_LevelOneBProductGroundWindDetectionDSR.cc/.hh       
    ! for the code that defines this datablock in the L1BP

    IF (.not. associated(Meas_ADS)) THEN
       call logmsg(log_error,"ERROR in Write_L1B_Meas_ADS: "//&
            "the pointer Meas_ADS seems not associated")
       error_flag = error_programming
       return
    END IF

    call logmsg(log_debug,"writing the binary Meas_ADS")

    ! write the 12 byte datetime field
    call write_DateTime_to_bin_file(fileunit,&
         Meas_ADS%start_of_obs_datetime,error_flag)

    ! write Num_of_Reference_Pulses
    call write_IntAul_to_bin_file(fileunit,&
         Meas_ADS%Num_of_Reference_Pulses,error_flag)
    IF (error_flag .ne. no_error) return

    ! write the 4 spare bytes
    call write_SpareBytes_to_bin_file(fileunit,4,error_flag)
    IF (error_flag .ne. no_error) return

    ! write the List_of_Mie_Reference_Pulses
    IF (.not. associated(Meas_ADS%Mie_reference_pulses)) THEN
       call logmsg(log_error,"ERROR in Write_L1B_Meas_ADS(): "//&
            "the datastructure L1B%Meas_ADS%Mie_reference_pulses(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF

    DO m=1,size(Meas_ADS%Mie_reference_pulses) ! N_meas
       call Write_alt_bin_Mie_Spectrometer(&
            fileunit,Meas_ADS%Mie_reference_pulses(m),error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! write List_of_Rayleigh_Reference_Pulses
    IF (.not. associated(Meas_ADS%Rayleigh_reference_pulses_A)) THEN
       call logmsg(log_error,"ERROR in Write_L1B_Meas_ADS(): "//&
            "the datastructure L1B%Meas_ADS%Rayleigh_reference_pulses_A(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF

    IF (.not. associated(Meas_ADS%Rayleigh_reference_pulses_B)) THEN
       call logmsg(log_error,"ERROR in Write_L1B_Meas_ADS(): "//&
            "the datastructure L1B%Meas_ADS%Rayleigh_reference_pulses_B(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF

    ! write the Measurement_PCD structure for the N_meas ref pulses (Rayleigh)
    DO m=1,size(Meas_ADS%Rayleigh_reference_pulses_A) !N_meas_Max
       call Write_alt_bin_Rayl_spectrometer(&
            fileunit,Meas_ADS%Rayleigh_reference_pulses_A(m), error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    DO m=1,size(Meas_ADS%Rayleigh_reference_pulses_B) !N_meas_Max
       call Write_alt_bin_Rayl_spectrometer(&
            fileunit,Meas_ADS%Rayleigh_reference_pulses_B(m),error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! write Mie_Measurement_Data
    IF (.not. associated(Meas_ADS%Mie_measurement_data)) THEN
       call logmsg(log_error,"ERROR in Write_L1B_Meas_ADS(): "//&
            "the datastructure L1B%Meas_ADS%Mie_measurement_data(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF

    ! write the validity_indicator structure for each measurement
    DO m=1,size(Meas_ADS%Mie_measurement_data) !N_meas_Max
      call Write_Mie_measurement_data(fileunit,&
              Meas_ADS%Mie_measurement_data(m),error_flag)
      IF (error_flag .ne. no_error) return
    END DO

    ! write Mie_Time_Delays
    call Write_measurement_time_delay(fileunit,Meas_ADS%Mie_time_delays,&
                                      error_flag)
    IF (error_flag .ne. no_error) return

    ! write Rayleigh_Time_Delays
    call Write_measurement_time_delay(fileunit,Meas_ADS%Rayleigh_time_delays,&
                                      error_flag)
    IF (error_flag .ne. no_error) return

    ! write List_of_Measurement_Validity_Indicators
    IF (.not. associated(Meas_ADS%validity_indicators)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS(): "//&
            "the datastructure L1B%Meas_ADS%validity_indicators(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF

    ! write the validity_indicator structure for each measurement
    DO m=1,size(Meas_ADS%validity_indicators)
       call Write_validity_indicators(fileunit,Meas_ADS%validity_indicators(m),&
                                      error_flag)
       IF (error_flag .ne. no_error) return
    END DO

  end subroutine Write_L1B_Meas_ADS
    !  #]
  subroutine Read_L1B_Meas_ADS(fileunit, N_Meas_Max, N_range_gates, &
                               Meas_ADS, error_flag)
    !  #[
    !integer,                intent(in)  :: fileunit     ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    integer,                intent(in)  :: N_Meas_Max   ! input 
    !                       (used for checking validity of the dataset !)
    integer,                intent(in)  :: N_range_gates ! input
    !                       (used for checking validity of the dataset !)
    TYPE(L1B_Meas_ADS_type),pointer     :: Meas_ADS     ! result
    integer,                intent(out) :: error_flag   ! result    

    ! local variables
    integer(IntAul)   :: value_IntAul
    integer           :: m
    character(len=30) :: txt1, txt2

    error_flag = no_error

    ! See the files: L1bP_Draft_1/aeolus/common/PFR/src/
    !        PFR_LevelOneBProductGroundWindDetectionDSR.cc/.hh       
    ! for the code that defines this datablock in the L1BP

    IF (.not. associated(Meas_ADS)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS: "//&
            "the pointer Meas_ADS seems not associated")
       error_flag = error_programming
       return
    END IF

    ! read the 12 byte datetime field
    call read_DateTime_from_bin_file(fileunit,&
         Meas_ADS%start_of_obs_datetime,error_flag)

    ! read Num_of_Reference_Pulses
    call read_IntAul_from_bin_file(fileunit,value_IntAul,error_flag)
    IF (error_flag .ne. no_error) return
    Meas_ADS%Num_of_Reference_Pulses = value_IntAul

    ! skip the 4 spare bytes
    call read_SpareBytes_from_bin_file(fileunit,4,error_flag)
    IF (error_flag .ne. no_error) return

    ! read List_of_Mie_Reference_Pulses

    IF (.not. associated(Meas_ADS%Mie_reference_pulses)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS(): "//&
            "the datastructure L1B%Meas_ADS%Mie_reference_pulses(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF

    ! check if the struct was initialised with the correct nr of 
    ! reference pulses (Mie)
    IF (N_meas_Max .ne. size(Meas_ADS%Mie_reference_pulses)) THEN
       write(txt1,*,err=990) size(Meas_ADS%Mie_reference_pulses)
       write(txt2,*,err=991) N_meas_Max

       call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS(): "//&
            "the datastructure L1B%Meas_ADS%Mie_reference_pulses(:) "//&
            "has room for "//trim(adjustl(txt1))//&
            "measurements, but the nr of measurements in the current "//&
            "datafile seems to be "//trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF

    ! read the Measurement_PCD structure for the N_meas reference pulses (Mie)
    DO m=1,size(Meas_ADS%Mie_reference_pulses) !N_meas ! 67
       call Read_alt_bin_Mie_Spectrometer(&
            fileunit,Meas_ADS%Mie_reference_pulses(m),error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! read List_of_Rayleigh_Reference_Pulses

    IF (.not. associated(Meas_ADS%Rayleigh_reference_pulses_A)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS(): "//&
            "the datastructure L1B%Meas_ADS%Rayleigh_reference_pulses_A(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF

    IF (.not. associated(Meas_ADS%Rayleigh_reference_pulses_B)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS(): "//&
            "the datastructure L1B%Meas_ADS%Rayleigh_reference_pulses_B(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF

    ! check if the struct was initialised with the correct nr of 
    ! reference pulses (Rayleigh)
    IF (N_meas_Max .ne. size(Meas_ADS%Rayleigh_reference_pulses_A)) THEN
       write(txt1,*,err=992) size(Meas_ADS%Rayleigh_reference_pulses_A)
       write(txt2,*,err=993) N_meas_Max

       call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS(): "//&
            "the datastructure L1B%Meas_ADS%Rayleigh_reference_pulses_A(:): "//&
            "has room for "//trim(adjustl(txt1))//&
            "measurements, but the nr of measurements in the current "//&
            "datafile seems to be "//trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF
    IF (N_meas_Max .ne. size(Meas_ADS%Rayleigh_reference_pulses_B)) THEN
       write(txt1,*,err=994) size(Meas_ADS%Rayleigh_reference_pulses_B)
       write(txt2,*,err=995) N_meas_Max

       call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS(): "//&
            "the datastructure L1B%Meas_ADS%Rayleigh_reference_pulses_B(:): "//&
            "has room for "//trim(adjustl(txt1))//&
            "measurements, but the nr of measurements in the current "//&
            "datafile seems to be "//trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF

    ! read the Measurement_PCD structure for the N_meas 
    ! reference pulses (Rayleigh)
    DO m=1,size(Meas_ADS%Rayleigh_reference_pulses_A) !N_meas_Max ! 67
       call Read_alt_bin_Rayl_ref_pulses(fileunit,&
                         Meas_ADS%Rayleigh_reference_pulses_A(m),&
                         error_flag)
       IF (error_flag .ne. no_error) return
    END DO
    DO m=1,size(Meas_ADS%Rayleigh_reference_pulses_B) !N_meas_Max ! 67
       call Read_alt_bin_Rayl_ref_pulses(fileunit,&
                         Meas_ADS%Rayleigh_reference_pulses_B(m),&
                         error_flag)
       IF (error_flag .ne. no_error) return
    END DO

    ! read Mie_Measurement_Data

    IF (.not. associated(Meas_ADS%Mie_measurement_data)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS(): "//&
            "the datastructure L1B%Meas_ADS%Mie_measurement_data(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF

    ! check if the struct was initialised with the correct nr of measurements
    IF (N_meas_Max .ne. size(Meas_ADS%Mie_measurement_data)) THEN
       write(txt1,*,err=996) size(Meas_ADS%Mie_measurement_data)
       write(txt2,*,err=997) N_meas_Max

       call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS(): "//&
            "the datastructure L1B%Meas_ADS%Mie_measurement_data(:) "//&
            "has room for "//trim(adjustl(txt1))//&
            "measurements, but the nr of measurements in the current "//&
            "datafile seems to be "//trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF

    ! read the measurement data structure for each measurement
    DO m=1,size(Meas_ADS%Mie_measurement_data) !N_meas_Max ! 67
      call Read_Mie_measurement_data(fileunit,&
                    Meas_ADS%Mie_measurement_data(m),N_range_gates,&
                    error_flag)
      IF (error_flag .ne. no_error) return
    END DO

    ! read Mie_Time_Delays
    call Read_measurement_time_delay(fileunit,Meas_ADS%Mie_time_delays,&
                                     N_range_gates, error_flag)
    IF (error_flag .ne. no_error) return

    ! read Rayleigh_Time_Delays
    call Read_measurement_time_delay(fileunit,Meas_ADS%Rayleigh_time_delays,&
                                     N_range_gates, error_flag)
    IF (error_flag .ne. no_error) return

    ! read List_of_Measurement_Validity_Indicators

    IF (.not. associated(Meas_ADS%validity_indicators)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS(): "//&
            "the datastructure L1B%Meas_ADS%validity_indicators(:) "//&
            "seems to be not associated ....")
       error_flag = error_programming
       return
    END IF

    ! check if the struct was initialised with the correct nr of measurements
    IF (N_meas_Max .ne. size(Meas_ADS%validity_indicators)) THEN
       write(txt1,*,err=998) size(Meas_ADS%validity_indicators)
       write(txt2,*,err=999) N_meas_Max

       call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS(): "//&
            "the datastructure L1B%Meas_ADS%validity_indicators(:) "//&
            "has room for "//trim(adjustl(txt1))//&
            " measurements, but the nr of measurements in the current "//&
            "datafile seems to be "//trim(adjustl(txt2)))
       error_flag = error_programming
       return
    END IF

    ! read the validity_indicator structure for the 67 measurements
    DO m=1,N_meas_Max ! 67
      call Read_validity_indicators(fileunit,Meas_ADS%validity_indicators(m),&
                                         error_flag)
      IF (error_flag .ne. no_error) return
    END DO

    return

990 call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS: "//&
         "could not convert integer size(Meas_ADS%Mie_reference_pulses) "//&
         "to string")
    error_flag = error_programming
    return

991 call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS: "//&
         "could not convert integer N_meas_Max to string")
    error_flag = error_programming
    return

992 call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS: could not "//&
         "convert integer size(Meas_ADS%Rayleigh_reference_pulses_A) to string")
    error_flag = error_programming
    return

993 call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS: "//&
         "could not convert integer N_meas_Max to string")
    error_flag = error_programming
    return

994 call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS: could not "//&
         "convert integer  size(Meas_ADS%Rayleigh_reference_pulses_B) to string")
    error_flag = error_programming
    return

995 call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS: "//&
         "could not convert integer N_meas_Max to string")
    error_flag = error_programming
    return

996 call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS: could not "//&
         "convert integer size(Meas_ADS%Mie_measurement_data) to string")
    error_flag = error_programming
    return

997 call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS: "//&
         "could not convert integer N_meas_Max to string")
    error_flag = error_programming
    return

998 call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS: could not "//&
         "convert integer size(Meas_ADS%validity_indicators) to string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in Read_L1B_Meas_ADS: "//&
         "could not convert integer N_meas_Max to string")
    error_flag = error_programming
    return

  end subroutine Read_L1B_Meas_ADS
    !  #]
  !---------------------------------------------------------------------
end module L1B_Meas_ADS
