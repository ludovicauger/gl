module L2C_Common_AssimPCD
  !  #[ Documentation
  !
  !     a module to handle the 
  !     L2C AssimilationProduct Confidence Data Annotation dataset
  !     as defined in AE-IF_ECMWF-L2BP-001 (L2B/L2C IODD), version 1.40 
  !     section 4.3.5  (dated 28-Feb-2009)
  !
  !     This part contains subroutines for the Assimilation_Model_PCD
  !     sub-datastructure, which is common to both L2C_Mie_Quality_Params
  !     and L2C_Rayleigh_Quality_Params
  !---------------------------------------------------------------------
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
       IntAl, &
       IntAs,  c_bytelen_IntAs,  maxlen_IntAs,  SetIntAs_or_Missing,  &
       missing_indicator_IntAs,  &
       !IntAuc, c_bytelen_IntAuc, maxlen_IntAuc, SetIntAuc, &
       IntAus, c_bytelen_IntAus, maxlen_IntAus, SetIntAus_or_Missing, &
       missing_indicator_IntAus, &
       FAdoxy, c_bytelen_FAdoxy, SetFAdoFull_or_Missing, &
       missing_indicator_FAdoxy, maxlen_FAdoxy_full, &
       write_FAdoxy_to_bin_file,  read_FAdoxy_from_bin_file, &
       !write_IntAuc_to_bin_file,  read_IntAuc_from_bin_file, &
       write_IntAus_to_bin_file,  read_IntAus_from_bin_file, &
       write_IntAs_to_bin_file,   read_IntAs_from_bin_file, &
       write_SpareBytes_to_bin_file, read_SpareBytes_from_bin_file!, &
       !DateTimeType,Construct_KVT_DateTime, DateTimeMissing, &
       !InitDateTime, maxlen_DateTime_KVT, c_bytelen_DateTime, &
       !write_DateTime_to_bin_file, read_DateTime_from_bin_file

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

  ! comon assimilation pcd datastructures
  TYPE HLOS_Observation_Errors_Type
     !  #[
     integer(IntAus) :: persistence_error           ! [cm/s]
     integer(IntAus) :: representativity_error      ! [cm/s]
     integer(IntAus) :: final_error                 ! [cm/s]
     integer(IntAs)  :: estimated_obs_bias          ! [cm/s]
     ! Spare_1: 20 spare bytes
  END TYPE HLOS_Observation_Errors_Type
     !  #]

  TYPE Assimilation_Model_PCD_Type
     !  #[
     TYPE(HLOS_Observation_Errors_Type) :: HLOS_Observation_Errors
     integer(IntAs)  :: background_hlos                 ! [cm/s]
     integer(IntAus) :: background_hlos_error           ! [cm/s]
     real(FAdoxy)    :: L2B_hlos_reliability            ! [Between zero and one]
     integer(IntAs)  :: analysis_hlos                   ! [cm/s]
     integer(IntAus) :: zonal_wind_background_error     ! [cm/s]
     integer(IntAus) :: meridional_wind_background_err  ! [cm/s]
     ! Spare_1: 20 spare bytes
  END TYPE Assimilation_Model_PCD_Type
     !  #]

  !  #]
contains
  subroutine Init_HLOS_Observation_Errors(HLOS_Observation_Errors)
    !  #[
    TYPE(HLOS_Observation_Errors_Type), &
         intent(out) :: HLOS_Observation_Errors ! output

    HLOS_Observation_Errors%persistence_error      = missing_indicator_IntAus
    HLOS_Observation_Errors%representativity_error = missing_indicator_IntAus
    HLOS_Observation_Errors%final_error            = missing_indicator_IntAus
    HLOS_Observation_Errors%estimated_obs_bias     = missing_indicator_IntAs

  end subroutine Init_HLOS_Observation_Errors
    !  #]
  subroutine AsciiWrite_HLOS_Obs_Errors(HLOS_Observation_Errors,&
                                        fileunit,prefix,error_flag)
    !  #[
    TYPE(HLOS_Observation_Errors_type), &
         intent(in) :: HLOS_Observation_Errors ! input
    integer,                  intent(in)  :: fileunit         ! input
    character(len=*),         intent(in)  :: prefix           ! input
    integer,                  intent(out) :: error_flag       ! output

    ! local variables
    character(len=maxlen_IntAs )    :: str_IntAs
    character(len=maxlen_IntAus)    :: str_IntAus

    error_flag = no_error

    call SetIntAus_or_Missing(HLOS_Observation_Errors%persistence_error,&
                              str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%persistence_error      = "//trim(str_IntAus)//" [cm/s]"

    call SetIntAus_or_Missing(HLOS_Observation_Errors%representativity_error,&
                              str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%representativity_error = "//trim(str_IntAus)//" [cm/s]"

    call SetIntAus_or_Missing(HLOS_Observation_Errors%final_error,&
                              str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%final_error            = "//trim(str_IntAus)//" [cm/s]"

    call SetIntAs_or_Missing(HLOS_Observation_Errors%estimated_obs_bias,&
                             str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%estimated_obs_bias     = "//trim(str_IntAs)//" [cm/s]"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_HLOS_Obs_Errors: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_HLOS_Obs_Errors
    !  #]
  function GetByteSize_HLOS_Obs_Errors() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 3 * c_bytelen_IntAus + & ! 3 types of error
                 c_bytelen_IntAs      + & ! estimated_obs_bias
                 20                       ! Spare_1

    ! typical sizes
    ! memory size = 3*4+2    = 14 bytes
    ! file   size = 3*2+2+20 = 28 bytes

  end function GetByteSize_HLOS_Obs_Errors
    !  #]
  subroutine Write_HLOS_Observation_Errors(fileunit, &
             HLOS_Observation_Errors, error_flag)
    !  #[
    !  Writes the HLOS_Observation_Errors in binary format
    
    !integer,     intent(in)  :: fileunit      ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(HLOS_Observation_Errors_Type), &
                 intent(in)  :: HLOS_Observation_Errors ! input
    integer,     intent(out) :: error_flag    ! output

    ! local variable
    integer :: nr_of_zero_bytes

    !-----------------------------------
    ! writing the HLOS_Observation_Errors elements
    !-----------------------------------

    error_flag = no_error
    
    ! fill with actual values
    
    ! persistence_error
    ! integer(IntAus) :: persistence_error
    call write_IntAus_to_bin_file(fileunit, &
         HLOS_Observation_Errors%persistence_error,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! representativity_error
    ! integer(IntAus) :: representativity_error
    call write_IntAus_to_bin_file(fileunit, &
         HLOS_Observation_Errors%representativity_error,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! final_error
    ! integer(IntAus) :: final_error
    call write_IntAus_to_bin_file(fileunit, &
         HLOS_Observation_Errors%final_error,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! estimated_obs_bias
    ! integer(IntAs) :: estimated_obs_bias
    call write_IntAs_to_bin_file(fileunit, &
         HLOS_Observation_Errors%estimated_obs_bias,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! 20 spare bytes
    nr_of_zero_bytes = 20
    call write_SpareBytes_to_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    return

998 call logmsg(log_error,"ABORTING subroutine Write_HLOS_Observation_Errors")
    return

  end subroutine Write_HLOS_Observation_Errors
    !  #]
  subroutine Read_HLOS_Observation_Errors(fileunit, &
             HLOS_Observation_Errors, error_flag)
    !  #[
    !integer,     intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(HLOS_Observation_Errors_Type), &
                 intent(inout) :: HLOS_Observation_Errors
    integer,     intent(out)   :: error_flag

    ! local variable
    integer :: nr_of_zero_bytes

    !-----------------------------------
    ! reading the HLOS_Observation_Errors elements
    !-----------------------------------

    error_flag = no_error
    
    ! fill with actual values
    
    ! persistence_error
    ! integer(IntAus) :: persistence_error
    call read_IntAus_from_bin_file(fileunit, &
         HLOS_Observation_Errors%persistence_error,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! representativity_error
    ! integer(IntAus) :: representativity_error
    call read_IntAus_from_bin_file(fileunit, &
         HLOS_Observation_Errors%representativity_error,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! final_error
    ! integer(IntAus) :: final_error
    call read_IntAus_from_bin_file(fileunit, &
         HLOS_Observation_Errors%final_error,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! estimated_obs_bias
    ! integer(IntAs) :: estimated_obs_bias
    call read_IntAs_from_bin_file(fileunit, &
         HLOS_Observation_Errors%estimated_obs_bias,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! 20 spare bytes
    nr_of_zero_bytes = 20
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    return

998 call logmsg(log_error,"ABORTING subroutine Read_HLOS_Observation_Errors")
    return

  end subroutine Read_HLOS_Observation_Errors
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_Assimilation_Model_PCD(Assim_Model_PCD)
    !  #[
    TYPE(Assimilation_Model_PCD_Type), intent(out) :: Assim_Model_PCD ! output

    call Init_HLOS_Observation_Errors(Assim_Model_PCD%HLOS_Observation_Errors)

    Assim_Model_PCD%Background_hlos                = missing_indicator_IntAs
    Assim_Model_PCD%Background_hlos_error          = missing_indicator_IntAus
    Assim_Model_PCD%L2B_hlos_reliability           = missing_indicator_FAdoxy
    Assim_Model_PCD%Analysis_hlos                  = missing_indicator_IntAs
    Assim_Model_PCD%Zonal_Wind_Background_error    = missing_indicator_IntAus
    Assim_Model_PCD%Meridional_Wind_Background_err = missing_indicator_IntAus

  end subroutine Init_Assimilation_Model_PCD
    !  #]
  subroutine AsciiWrite_Assim_Model_PCD(Assimilation_Model_PCD,&
                                        fileunit,prefix,error_flag)
    !  #[
    TYPE(Assimilation_Model_PCD_type), intent(in) :: &
                                             Assimilation_Model_PCD ! input
    integer,                  intent(in)  :: fileunit         ! input
    character(len=*),         intent(in)  :: prefix           ! input
    integer,                  intent(out) :: error_flag       ! output

    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=maxlen_IntAs )      :: str_IntAs
    character(len=maxlen_IntAus)      :: str_IntAus

    error_flag = no_error

    call AsciiWrite_HLOS_Obs_Errors(&
         Assimilation_Model_PCD%HLOS_Observation_Errors, fileunit, &
         trim(prefix)//"%HLOS_Observation_Errors",error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAs_or_Missing(Assimilation_Model_PCD%Background_hlos,&
                             str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Background_hlos       = "//trim(str_IntAs)//" [cm/s]"

    call SetIntAus_or_Missing(Assimilation_Model_PCD%Background_hlos_error,&
                              str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Background_hlos_error = "//trim(str_IntAus)//" [cm/s]"

    call SetFAdoFull_or_Missing(Assimilation_Model_PCD%L2B_hlos_reliability,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) "REALACC(12)"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L2B_hlos_reliability  = "//trim(str_FAdoxy)
    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAs_or_Missing(Assimilation_Model_PCD%Analysis_hlos,&
                             str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Analysis_hlos         = "//trim(str_IntAs)//" [cm/s]"

    call SetIntAus_or_Missing(Assimilation_Model_PCD%&
                              Zonal_Wind_Background_error,&
                              str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Zonal_Wind_background_error      = "//&
                     trim(str_IntAus)//" [cm/s]"

    call SetIntAus_or_Missing(Assimilation_Model_PCD%&
                              Meridional_Wind_Background_err,&
                              str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meridional_Wind_background_error = "//&
                     trim(str_IntAus)//" [cm/s]"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Assim_Model_PCD: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Assim_Model_PCD
    !  #]
  function GetByteSize_Assim_Model_PCD() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = GetByteSize_HLOS_Obs_Errors() + &
                 c_bytelen_IntAs   + & ! Background_hlos
                 c_bytelen_IntAus  + & ! Background_hlos_error
                 c_bytelen_FAdoxy  + & ! L2B_hlos_reliability
                 c_bytelen_IntAs   + & ! Analysis_hlos
                 c_bytelen_IntAus  + & ! Zonal_Wind_brackground_error
                 c_bytelen_IntAus  + & ! Meridional_Wind_brackground_error
                 20                    ! Spare_1

    ! typical sizes
    ! memory size = 14+2+4+8+2+2*4    = 38 bytes
    ! file   size = 28+2+2+8+2+2*2+20 = 66 bytes

  end function GetByteSize_Assim_Model_PCD
    !  #]
  subroutine Write_Assimilation_Model_PCD(fileunit, &
             Assimilation_Model_PCD, error_flag)
    !  #[
    !  Writes the Assimilation_Model_PCD in binary format
    
    !integer,     intent(in)  :: fileunit      ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Assimilation_Model_PCD_Type), &
                 intent(in)  :: Assimilation_Model_PCD ! input
    integer,     intent(out) :: error_flag    ! output

    ! local variable
    integer :: nr_of_zero_bytes

    !-----------------------------------
    ! writing the Assimilation_Model_PCD elements
    !-----------------------------------

    error_flag = no_error
    
    ! fill with actual values
    
    call write_HLOS_observation_errors(fileunit, &
         Assimilation_Model_PCD%HLOS_observation_errors,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Background_hlos
    ! integer(IntAs) :: Background_hlos
    call write_IntAs_to_bin_file(fileunit, &
         Assimilation_Model_PCD%Background_hlos,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Background_hlos_error
    ! integer(IntAus) :: Background_hlos_error
    call write_IntAus_to_bin_file(fileunit, &
         Assimilation_Model_PCD%Background_hlos_error,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! L2B_hlos_reliability
    ! real(FAdoxy) :: L2B_hlos_reliability
    call write_FAdoxy_to_bin_file(fileunit, &
         Assimilation_Model_PCD%L2B_hlos_reliability,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Analysis_hlos
    ! integer(IntAs) :: Analysis_hlos
    call write_IntAs_to_bin_file(fileunit, &
         Assimilation_Model_PCD%Analysis_hlos,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Zonal_Wind_Background_error
    ! integer(IntAus) :: Zonal_Wind_Background_error
    call write_IntAus_to_bin_file(fileunit, &
         Assimilation_Model_PCD%Zonal_Wind_Background_error,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Meridional_Wind_Background_error
    ! integer(IntAus) :: Meridional_Wind_Background_err
    call write_IntAus_to_bin_file(fileunit, &
         Assimilation_Model_PCD%Meridional_Wind_Background_err,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! 20 spare bytes
    nr_of_zero_bytes = 20
    call write_SpareBytes_to_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    return

998 call logmsg(log_error,"ABORTING subroutine Write_Assimilation_Model_PCD")
    return

  end subroutine Write_Assimilation_Model_PCD
    !  #]
  subroutine Read_Assimilation_Model_PCD(fileunit, &
             Assimilation_Model_PCD, error_flag)
    !  #[
    !integer,     intent(in)   :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Assimilation_Model_PCD_Type), &
                 intent(inout):: Assimilation_Model_PCD
    integer,     intent(out)  :: error_flag

    ! local variable
    integer :: nr_of_zero_bytes

    !-----------------------------------
    ! reading the Assimilation_Model_PCD elements
    !-----------------------------------

    error_flag = no_error
    
    ! fill with actual values
    
    call read_HLOS_observation_errors(fileunit, &
         Assimilation_Model_PCD%HLOS_observation_errors,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Background_hlos
    ! integer(IntAs) :: Background_hlos
    call read_IntAs_from_bin_file(fileunit, &
         Assimilation_Model_PCD%Background_hlos,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Background_hlos_error
    ! integer(IntAus) :: Background_hlos_error
    call read_IntAus_from_bin_file(fileunit, &
         Assimilation_Model_PCD%Background_hlos_error,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! L2B_hlos_reliability
    ! real(FAdoxy) :: L2B_hlos_reliability
    call read_FAdoxy_from_bin_file(fileunit, &
         Assimilation_Model_PCD%L2B_hlos_reliability,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Analysis_hlos
    ! integer(IntAs) :: Analysis_hlos
    call read_IntAs_from_bin_file(fileunit, &
         Assimilation_Model_PCD%Analysis_hlos,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Zonal_Wind_Background_error
    ! integer(IntAus) :: Zonal_Wind_Background_error
    call read_IntAus_from_bin_file(fileunit, &
         Assimilation_Model_PCD%Zonal_Wind_Background_error,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Meridional_Wind_Background_error
    ! integer(IntAus) :: Meridional_Wind_Background_err
    call read_IntAus_from_bin_file(fileunit, &
         Assimilation_Model_PCD%Meridional_Wind_Background_err,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! 20 spare bytes
    nr_of_zero_bytes = 20
    call read_SpareBytes_from_bin_file(fileunit,nr_of_zero_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    return

998 call logmsg(log_error,"ABORTING subroutine Read_Assimilation_Model_PCD")
    return

  end subroutine Read_Assimilation_Model_PCD
    !  #]
  !---------------------------------------------------------------------
end module L2C_Common_AssimPCD
