module L1B_MieCorePars_ADS
  !  #[ Documentation
  !
  !  a module to handle the L1B Mie Core Parameters Global Annotation Dataset
  !
  !  See also the L1BP files: 
  !       L1bP_Draft_1/aeolus/common/PFR/src/
  !          PFR_LevelOneBProduct???MieCoreParams???DSR.cc/.hh
  !
  !  for the code that defines this datablock in the L1BP
  !
  !  Written by J. de Kloe, KNMI 
  !  created:     24-Jun-2010
  !
  !  Modifications:
  !  18-Nov-2010 J. de Kloe  updated IODD referencing in comments
  !                          and make some integer constants explicitely
  !                          4 byte precision
  !  16-May-2011 J. de Kloe  added some missing REALACC commands
  !  16-Feb-2012 J. de kloe  simplify Get_ByteSize* functions
  !  15-Jan-2014 J. de Kloe  adapted to L1B v6.02
  !  06-Mar-2014 J. de Kloe  move to buffering file IO for binary files
  !  24-Jul-2017 M. Rennie   Adapt to L1B v7.00, IODD 4/07
  !
  !  #]
  !  #[ Modules used
  USE Numerics, only: real2txt
  USE DataSetDescriptor, only: DSD_type
  USE EE_CFI_Datatypes, only: IntAuc, IntAul, IntAl, IntAd, FAdoxy, &
       maxlen_IntAuc, maxlen_IntAul, maxlen_FAdoxy, &
       SetIntAuc_or_missing, SetIntAul_or_missing, SetFAdoFull_or_missing, &
       missing_indicator_IntAuc, missing_indicator_IntAul, &
       missing_indicator_FAdoxy, &
       maxlen_Fadoxy_full, maxlen_BoolXML, &
       read_FAdoxy_from_bin_file, read_IntAul_from_bin_file, &
       read_IntAuc_from_bin_file, read_boolean_from_bin_file, &
       write_FAdoxy_to_bin_file, write_IntAul_to_bin_file, &
       write_IntAuc_to_bin_file, write_boolean_to_bin_file, &
       c_bytelen_FAdoxy, c_bytelen_IntAuc, c_bytelen_IntAul, &
       c_bytelen_Bool
  USE DirectBinaryIO, only: SetFilePointer, AdvanceFilePointer, &
       DirectBinaryIO_fileunit_type
  USE LunManager, only: fileunit_stdout
  USE Logging, only: Init_Logging, logmsg, &
                     log_debug,log_info,log_progress,log_warn,log_error
  USE ErrorHandler, only: no_error, error_programming, &
                          error_reading_file, error_writing_file
  !  #]
  !  #[ type definitions

  implicit none

  TYPE L1B_MieCorePars_ADS_type ! see sec. 6.3.5, table 6-27, of L1B_iodd 4/07
     !                  1234567890123456789012345678901
     real(FAdoxy)    :: gaussian_width_A               ! 
     real(FAdoxy)    :: peak_error_threshold           !
     real(FAdoxy)    :: peak_error_threshold_r_p       ! r_p = reference pulse
     integer(IntAul) :: max_num_iterations             ! 
     real(FAdoxy)    :: SNR_threshold                  ! 
     real(FAdoxy)    :: start_FWHM                     ! ACCD pixel
     real(FAdoxy)    :: residual_error_threshold       ! a.u.
     integer(IntAuc) :: max_iterations_Lorentz_fit     ! 
     real(FAdoxy)    :: FWHM_upper_threshold           ! ACCD pixel
     real(FAdoxy)    :: FWHM_lower_threshold           ! ACCD pixel
     real(FAdoxy)    :: peak_height_upper_threshold    ! ACCD counts
     real(FAdoxy)    :: peak_height_lower_threshold    ! ACCD counts
     real(FAdoxy)    :: peak_location_threshold        ! ACCD pixel
     real(FAdoxy)    :: nonlinear_opt_threshold        ! a.u.
     integer(IntAul) :: max_iterations_nonlin_opt      ! a.u.
     integer(IntAul) :: num_spectral_sub_samples       ! a.u.
     real(FAdoxy)    :: SNR_threshold_r_p              !
     real(FAdoxy)    :: start_FWHM_r_p                 ! ACCD pixel
     real(FAdoxy)    :: residual_error_threshold_r_p   ! a.u.
     integer(IntAuc) :: max_iterations_Lorentz_fit_r_p !
     real(FAdoxy)    :: FWHM_upper_threshold_r_p        ! ACCD pixel
     real(FAdoxy)    :: FWHM_lower_threshold_r_p        ! ACCD pixel 
     real(FAdoxy)    :: peak_height_upper_threshold_r_p ! ACCD counts
     real(FAdoxy)    :: peak_height_lower_threshold_r_p ! ACCD counts
     real(FAdoxy)    :: peak_location_threshold_r_p     ! ACCD pixel
     real(FAdoxy)    :: nonlinear_opt_threshold_r_p     ! a.u.
     integer(IntAul) :: max_iterations_nonlin_opt_r_p   ! a.u.
     integer(IntAul) :: num_spectral_sub_samples_r_p    ! a.u.
     logical         :: downhill_simplex_on             ! 
  END TYPE L1B_MieCorePars_ADS_type

  !  #]
contains
  !---------------------------------------------------------------------
  subroutine Init_L1B_MieCorePars_ADS(L1B_MieCorePars_ADS, error_flag)
    !  #[
    TYPE(L1B_MieCorePars_ADS_type), pointer     :: L1B_MieCorePars_ADS ! output
    integer,                        intent(out) :: error_flag          ! output

    error_flag = no_error

    IF (.not. associated(L1B_MieCorePars_ADS)) THEN
       call logmsg(log_error,"ERROR in Init_L1B_MieCorePars_ADS: "//&
                   "pointer L1B_MieCorePars_ADS seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    L1B_MieCorePars_ADS%gaussian_width_A                = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%peak_error_threshold            = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%peak_error_threshold_r_p        = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%max_num_iterations              = missing_indicator_IntAul
    L1B_MieCorePars_ADS%SNR_threshold                   = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%start_FWHM                      = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%residual_error_threshold        = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%max_iterations_Lorentz_fit      = missing_indicator_IntAuc
    L1B_MieCorePars_ADS%FWHM_upper_threshold            = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%FWHM_lower_threshold            = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%peak_height_upper_threshold     = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%peak_height_lower_threshold     = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%peak_location_threshold         = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%nonlinear_opt_threshold         = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%max_iterations_nonlin_opt       = missing_indicator_IntAul
    L1B_MieCorePars_ADS%num_spectral_sub_samples        = missing_indicator_IntAul
    L1B_MieCorePars_ADS%SNR_threshold_r_p               = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%start_FWHM_r_p                  = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%residual_error_threshold_r_p    = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%max_iterations_Lorentz_fit_r_p  = missing_indicator_IntAuc
    L1B_MieCorePars_ADS%FWHM_upper_threshold_r_p        = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%FWHM_lower_threshold_r_p        = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%peak_height_upper_threshold_r_p = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%peak_height_lower_threshold_r_p = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%peak_location_threshold_r_p     = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%nonlinear_opt_threshold_r_p     = missing_indicator_FAdoxy
    L1B_MieCorePars_ADS%max_iterations_nonlin_opt_r_p   = missing_indicator_IntAul
    L1B_MieCorePars_ADS%num_spectral_sub_samples_r_p    = missing_indicator_IntAul
    L1B_MieCorePars_ADS%downhill_simplex_on             = .false.

  end subroutine Init_L1B_MieCorePars_ADS
    !  #]
  !subroutine Delete_L1B_MieCorePars_ADS(L1B_MieCorePars_ADS)
    !  #[
  !  TYPE(L1B_MieCorePars_ADS_type), pointer :: L1B_MieCorePars_ADS

    ! nothing to do here

  !end subroutine Delete_L1B_MieCorePars_ADS
    !  #]
  subroutine Print_L1B_MieCorePars_ADS(L1B_MieCorePars_ADS, prefix, error_flag)
    !  #[
    TYPE(L1B_MieCorePars_ADS_type), pointer     :: L1B_MieCorePars_ADS ! input
    character(len=*),               intent(in)  :: prefix              ! input
    integer,                        intent(out) :: error_flag          ! output

    call AsciiWrite_L1B_MieCorePars_ADS(L1B_MieCorePars_ADS, fileunit_stdout, &
                                        prefix, error_flag)

  end subroutine Print_L1B_MieCorePars_ADS
    !  #]
  subroutine AsciiWrite_L1B_MieCorePars_ADS(L1B_MieCorePars_ADS, fileunit, &
                                            prefix, error_flag)
    !  #[
    TYPE(L1B_MieCorePars_ADS_type), pointer     :: L1B_MieCorePars_ADS ! input
    integer,                        intent(in)  :: fileunit            ! input
    character(len=*),               intent(in)  :: prefix              ! input
    integer,                        intent(out) :: error_flag          ! output

    ! local variables
    character(len=maxlen_Fadoxy_full) :: str_FAdoxy
    character(len=maxlen_IntAuc)      :: str_IntAuc
    character(len=maxlen_IntAul)      :: str_IntAul
    character(len=maxlen_BoolXML)     :: str_bool

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%gaussian_width_A,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%gaussian_width_A            = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%peak_error_threshold,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%peak_error_threshold        = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%peak_error_threshold_r_p,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%peak_error_threshold_r_p    = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAul_or_Missing(L1B_MieCorePars_ADS%max_num_iterations,&
                              str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%max_num_iterations          = "//trim(str_IntAul)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%SNR_threshold,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%SNR_threshold               = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%start_FWHM ,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_FWHM                  = "//trim(str_FAdoxy)//&
         " [ACCD pixel index]"

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%residual_error_threshold,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%residual_error_threshold    = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAuc_or_Missing(L1B_MieCorePars_ADS%max_iterations_Lorentz_fit,&
                              str_IntAuc,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%max_iterations_Lorentz_fit  = "//trim(str_IntAuc)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%FWHM_upper_threshold,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%FWHM_upper_threshold        = "//trim(str_FAdoxy)//&
         " [ACCD pixel]"

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%FWHM_lower_threshold,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%FWHM_lower_threshold        = "//trim(str_FAdoxy)//&
         " [ACCD pixel]"

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%peak_height_upper_threshold,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%peak_height_upper_threshold = "//trim(str_FAdoxy)//&
         " [ACCD counts]"

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%peak_height_lower_threshold,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%peak_height_lower_threshold = "//trim(str_FAdoxy)//&
         " [ACCD counts]"

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%peak_location_threshold,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%peak_location_threshold     = "//trim(str_FAdoxy)//&
         " [ACCD pixel]"

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%nonlinear_opt_threshold,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nonlinear_opt_threshold     = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAul_or_Missing(L1B_MieCorePars_ADS%max_iterations_nonlin_opt,&
                              str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%max_iterations_nonlin_opt   = "//trim(str_IntAul)

    call SetIntAul_or_Missing(L1B_MieCorePars_ADS%num_spectral_sub_samples,&
                              str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%num_spectral_sub_samples    = "//trim(str_IntAul)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%SNR_threshold_r_p,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%SNR_threshold_r_p           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%start_FWHM_r_p ,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_FWHM_r_p              = "//trim(str_FAdoxy)//&
         " [ACCD pixel index]"

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%residual_error_threshold_r_p,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%residual_error_threshold_r_p    = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAuc_or_Missing(L1B_MieCorePars_ADS%max_iterations_Lorentz_fit_r_p,&
                              str_IntAuc,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%max_iterations_Lorentz_fit_r_p  = "//trim(str_IntAuc)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%FWHM_upper_threshold_r_p,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%FWHM_upper_threshold_r_p        = "//trim(str_FAdoxy)//&
         " [ACCD pixel]"

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%FWHM_lower_threshold_r_p,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%FWHM_lower_threshold_r_p        = "//trim(str_FAdoxy)//&
         " [ACCD pixel]"

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%peak_height_upper_threshold_r_p,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%peak_height_upper_threshold_r_p = "//trim(str_FAdoxy)//&
         " [ACCD counts]"

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%peak_height_lower_threshold_r_p,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%peak_height_lower_threshold_r_p = "//trim(str_FAdoxy)//&
         " [ACCD counts]"

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%peak_location_threshold_r_p,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%peak_location_threshold_r_p    = "//trim(str_FAdoxy)//&
         " [ACCD pixel]"

    call SetFAdoFull_or_Missing(L1B_MieCorePars_ADS%nonlinear_opt_threshold_r_p,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nonlinear_opt_threshold_r_p    = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAul_or_Missing(L1B_MieCorePars_ADS%max_iterations_nonlin_opt_r_p,&
                              str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%max_iterations_nonlin_opt_r_p  = "//trim(str_IntAul)

    call SetIntAul_or_Missing(L1B_MieCorePars_ADS%num_spectral_sub_samples_r_p,&
                              str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%num_spectral_sub_samples_r_p   = "//trim(str_IntAul)
                           
    if (L1B_MieCorePars_ADS%downhill_simplex_on) then
       str_bool = "True"
    else
       str_bool = "False"
    end if

    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%downhill_simplex_on         = "//trim(str_bool)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L1B_MieCorePars_ADS: "//&
         "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L1B_MieCorePars_ADS
    !  #]
  subroutine Read_L1B_MieCorePars_ADS(L1B_MieCorePars_ADS,&
                                      fileunit,error_flag)
    !  #[
    !integer,                        intent(in)  :: fileunit            ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(L1B_MieCorePars_ADS_type), pointer     :: L1B_MieCorePars_ADS ! result
    integer,                        intent(out) :: error_flag          ! output

    error_flag = no_error

    ! See the files: L1bP_Draft_1/aeolus/common/PFR/src/
    !        PFR_LevelOneBProduct???MieCoreParametersDSR.cc/.hh       
    ! for the code that defines this datablock in the L1BP

    IF (.not. associated(L1B_MieCorePars_ADS)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_MieCorePars_ADS: "//&
                   "the pointer L1B_MieCorePars_ADS seems not associated")
       error_flag = error_programming
       return
    END IF

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%gaussian_width_A,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%peak_error_threshold,error_flag)
    IF (error_flag .ne. no_error) return
    
    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%peak_error_threshold_r_p,error_flag)
    IF (error_flag .ne. no_error) return    

    call read_IntAul_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%max_num_iterations,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%SNR_threshold,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%start_FWHM,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%residual_error_threshold,error_flag)
    IF (error_flag .ne. no_error) return

    call read_IntAuc_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%max_iterations_Lorentz_fit,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%FWHM_upper_threshold,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%FWHM_lower_threshold,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%peak_height_upper_threshold,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%peak_height_lower_threshold,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%peak_location_threshold,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%nonlinear_opt_threshold,error_flag)
    IF (error_flag .ne. no_error) return

    call read_IntAul_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%max_iterations_nonlin_opt,error_flag)
    IF (error_flag .ne. no_error) return

    call read_IntAul_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%num_spectral_sub_samples,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%SNR_threshold_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%start_FWHM_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%residual_error_threshold_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call read_IntAuc_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%max_iterations_Lorentz_fit_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%FWHM_upper_threshold_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%FWHM_lower_threshold_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%peak_height_upper_threshold_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%peak_height_lower_threshold_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%peak_location_threshold_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call read_FAdoxy_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%nonlinear_opt_threshold_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call read_IntAul_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%max_iterations_nonlin_opt_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call read_IntAul_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%num_spectral_sub_samples_r_p,error_flag)
    IF (error_flag .ne. no_error) return    
    
    call read_Boolean_from_bin_file(fileunit,&
         L1B_MieCorePars_ADS%downhill_simplex_on,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Read_L1B_MieCorePars_ADS
    !  #]
  subroutine Write_L1B_MieCorePars_ADS(L1B_MieCorePars_ADS,&
                                       fileunit,error_flag)
    !  #[
    !integer,                        intent(in)  :: fileunit            ! input
    TYPE(DirectBinaryIO_fileunit_type) :: fileunit ! input
    TYPE(L1B_MieCorePars_ADS_type), pointer     :: L1B_MieCorePars_ADS ! input
    integer,                        intent(out) :: error_flag          ! output

    error_flag = no_error

    IF (.not. associated(L1B_MieCorePars_ADS)) THEN
       call logmsg(log_error,"ERROR in Write_L1B_MieCorePars_ADS: "//&
                   "the pointer L1B_MieCorePars_ADS seems not associated")
       error_flag = error_programming
       return
    END IF

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%gaussian_width_A,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%peak_error_threshold,error_flag)
    IF (error_flag .ne. no_error) return
    
    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%peak_error_threshold_r_p,error_flag)
    IF (error_flag .ne. no_error) return    

    call write_IntAul_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%max_num_iterations,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%SNR_threshold,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%start_FWHM,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%residual_error_threshold,error_flag)
    IF (error_flag .ne. no_error) return

    call write_IntAuc_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%max_iterations_Lorentz_fit,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%FWHM_upper_threshold,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%FWHM_lower_threshold,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%peak_height_upper_threshold,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%peak_height_lower_threshold,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%peak_location_threshold,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%nonlinear_opt_threshold,error_flag)
    IF (error_flag .ne. no_error) return

    call write_IntAul_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%max_iterations_nonlin_opt,error_flag)
    IF (error_flag .ne. no_error) return

    call write_IntAul_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%num_spectral_sub_samples,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%SNR_threshold_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%start_FWHM_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%residual_error_threshold_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call write_IntAuc_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%max_iterations_Lorentz_fit_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%FWHM_upper_threshold_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%FWHM_lower_threshold_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%peak_height_upper_threshold_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%peak_height_lower_threshold_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%peak_location_threshold_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call write_FAdoxy_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%nonlinear_opt_threshold_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call write_IntAul_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%max_iterations_nonlin_opt_r_p,error_flag)
    IF (error_flag .ne. no_error) return

    call write_IntAul_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%num_spectral_sub_samples_r_p,error_flag)
    IF (error_flag .ne. no_error) return    
    
    call write_Boolean_to_bin_file(fileunit,&
         L1B_MieCorePars_ADS%downhill_simplex_on,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Write_L1B_MieCorePars_ADS
    !  #]
  function GetByteSize_L1B_MieCorePars_ADS() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_FAdoxy*3 + &
                 c_bytelen_IntAul   + &
                 c_bytelen_FAdoxy*3 + &
                 c_bytelen_IntAuc   + &
                 c_bytelen_FAdoxy*6 + &
                 c_bytelen_IntAul*2 + &
                 c_bytelen_FAdoxy*3 + &
                 c_bytelen_IntAuc   + &
                 c_bytelen_FAdoxy*6 + &
                 c_bytelen_IntAul*2 + &
                 c_bytelen_Bool

    ! typical sizes
    ! memory size = 3*8 + 8 + 3*8 + 2 + 6*8 + 2*4 +  3*8 + 2 + 6*8 + 2*4 + 4 = 200
    ! file   size = 3*8 + 4 + 3*8 + 1 + 6*8 + 2*4 +  3*8 + 1 + 6*8 + 2*4  +1 = 191

    return

  end function GetByteSize_L1B_MieCorePars_ADS
    !  #]
  !---------------------------------------------------------------------
end module L1B_MieCorePars_ADS
