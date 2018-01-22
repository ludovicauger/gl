module L2B_Rayleigh_Wind_PCD_ADS
  !  #[ Documentation
  !
  !     a module to handle the L2B Rayleigh Wind Product Confidence Data
  !     Annotation dataset
  !
  !  Written by J. de Kloe, KNMI 
  !
  !  History
  !  17-Feb-2012 J. de Kloe Initial version; code split
  !                         from l2b_mie_wind_pcd_ads.F90
  !  29-Mar-2012 J. de Kloe Implement AsciiWrite_Flags_Rayl_Wind_QC
  !  09-May-2012 J. de Kloe define an additional QC flag
  !  03-Mar-2014 J. de Kloe move to buffering file IO for binary files
  !  15-Jun-2016 J. de Kloe reduce precision of Scattering_Ratio test print
  !                         to allow the tests to pass on all compilers
  !  14-Dec-2016 J. de Kloe define bit 8 of flags3
  !
  !  #]
  !  #[ Modules used
  USE l2b_auxpar_datastructure, only: get_scat_ratio_method_text, &
                                      Scat_Ratio_Undefined
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type
  USE EE_CFI_Datatypes, only: &
       ee_bit_set, ee_bit_clear, ee_bit_test, &
       FAdoxy, c_bytelen_FAdoxy,   SetFAdoFull_or_Missing, &
       missing_indicator_FAdoxy, maxlen_IntAul, missing_indicator_IntAuc, &
       IntAl, IntAul, SetIntAul_or_missing, c_bytelen_IntAul, &
       IntAus, c_bytelen_IntAus,  maxlen_IntAus,  SetIntAus_or_missing,  &
       IntAuc, c_bytelen_IntAuc, maxlen_IntAuc, SetIntAuc_or_missing, &
       maxlen_IntAucFlags, SetIntAucFlags, maxlen_FAdoxy_full, &
       write_IntAs_to_bin_file,  read_IntAs_from_bin_file,  &
       write_IntAus_to_bin_file, read_IntAus_from_bin_file,  &
       write_IntAuc_to_bin_file, read_IntAuc_from_bin_file, &
       write_IntAul_to_bin_file, read_IntAul_from_bin_file, &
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
  !  #]
  !  #[ parameter and type definitions
  implicit none
  !---------------------------------------------------------------------
  TYPE Rayleigh_Wind_QC_Type
     !  #[ see table ... in section ... of the L2BC IODD
     real(FAdoxy)    :: Hlos_Error_Estimate     ! [m/s]
     integer(IntAuc) :: flags1
     integer(IntAuc) :: flags2
     integer(IntAuc) :: flags3
     ! extinction is not used for rayleigh processing, only for 
     ! classification on measurement level, so it does not belong here.
     !real(FAdoxy)    :: Extinction              ! [1/m]
     real(FAdoxy)    :: Scattering_Ratio
     !real(FAdoxy)    :: Variability_Measure
     !integer(IntAuc) :: Extinction_Method       ! enum field
     integer(IntAuc) :: Scattering_Ratio_Method ! enum field
     integer(IntAuc) :: Rayleigh_Background_High
     ! 1 spare byte
  END TYPE Rayleigh_Wind_QC_Type

  ! possible values for the above enum types
  ! see table ... in section ... of the iodd
  
  ! flags1=>flag 1: missing useful ref. pulse signal Rayl. Channel A
  ! flags1=>flag 2: missing useful ref. pulse signal Rayl. Channel B
  ! flags1=>flag 3: missing useful signal Rayl. Channel A
  ! flags1=>flag 4: missing useful signal Rayl. Channel B
  ! flags1=>flag 5: threshold check on RRmes_weighted failed
  ! flags1=>flag 6: missing RRmes_weighted value
  ! flags1=>flag 7: missing RR_RefPulse_weighted value
  ! flags1=>flag 8: missing p_ref value
  !
  ! flags2=>flag 1: missing T_ref value
  ! flags2=>flag 2: missing rho_weighted value
  ! flags2=>flag 3: corr0 threshold failed
  ! flags2=>flag 4: corr0dR threshold failed
  ! flags2=>flag 5: corr0dT threshold failed
  ! flags2=>flag 6: corr0dP threshold failed
  ! flags2=>flag 7: corr0drho threshold failed
  ! flags2=>flag 8: corr0_RefPulse threshold failed
  !
  ! flags3=>flag 1: missing iliad_los_velocity value
  ! flags3=>flag 2: missing spacecraft_los_velocity value
  ! flags3=>flag 3: missing ground_corr_velocity value
  ! flags3=>flag 4: missing internal_reference_los_velocity value
  ! flags3=>flag 5: t.b.d.
  ! flags3=>flag 6: t.b.d.
  ! flags3=>flag 7: t.b.d.
  ! flags3=>flag 8: flag as untrusted at user request
  ! note: a SNR threshold test is not (yet) defined for this channel

  
  ! see table ... in section ... of the iodd
  ! TODO: fill these items in the IODD table
  !integer(IntAuc), parameter :: Extinction_Meth_Undefined = 0
  !integer(IntAuc), parameter :: Extinction_Not_Available  = 1
  !integer(IntAuc), parameter :: Extinction_From_NWP_Comp  = 2
  !...

  ! see table ... in section ... of the iodd
  ! TODO: fill these items in the IODD table
  integer(IntAuc), parameter :: Scat_Ratio_Meth_Undefined    = 0
  integer(IntAuc), parameter :: Scat_Ratio_Meth_UseAverage   = 1
  !integer(IntAuc), parameter :: Scat_Ratio_Meth_From_ACCD    = 2

  ! definition of the bits inside the above flags1 field:
  ! bit 1 set: t.b.d.
  ! bit 2 set: t.b.d.
  ! etc.

     !  #]

  TYPE L2B_Rayleigh_Wind_PCD_ADS_type 
     !  #[ see table ... in section ... of the L2BC IODD

     ! unique L2B wind result id for this L2B file                              
     integer(IntAul) :: wind_result_id

     ! we have a requirement to have this field in each DSR!
     type(DateTimeType) :: Start_of_Obs_DateTime ! UTC

     TYPE(Rayleigh_Wind_QC_Type) :: Rayleigh_Wind_QC
     ! 20 spare bytes
  END TYPE L2B_Rayleigh_Wind_PCD_ADS_type
     !  #]

  !  #]
contains
  !---------------------------------------------------------------------
  subroutine Init_Rayleigh_Wind_QC(Rayleigh_Wind_QC)
    !  #[
    TYPE(Rayleigh_Wind_QC_Type), intent(out) :: Rayleigh_Wind_QC

    Rayleigh_Wind_QC%Hlos_Error_Estimate      = missing_indicator_FAdoxy
    Rayleigh_Wind_QC%flags1                   = 0
    Rayleigh_Wind_QC%flags2                   = 0
    Rayleigh_Wind_QC%flags3                   = 0
    !Rayleigh_Wind_QC%Extinction               = missing_indicator_FAdoxy
    Rayleigh_Wind_QC%Scattering_Ratio         = missing_indicator_FAdoxy
    !Rayleigh_Wind_QC%Variability_Measure      = missing_indicator_FAdoxy
    !Rayleigh_Wind_QC%Extinction_Method        = Extinction_Meth_Undefined
    Rayleigh_Wind_QC%Scattering_Ratio_Method  = Scat_Ratio_Meth_Undefined
    Rayleigh_Wind_QC%Rayleigh_Background_High = missing_indicator_IntAuc

  end subroutine Init_Rayleigh_Wind_QC
  !  #]
  subroutine Print_Rayleigh_Wind_QC(Rayleigh_Wind_QC,prefix,error_flag)
    !  #[
    TYPE(Rayleigh_Wind_QC_Type), intent(in)  :: Rayleigh_Wind_QC ! input
    character(len=*),            intent(in)  :: prefix     ! input
    integer,                     intent(out) :: error_flag ! output

    call AsciiWrite_Rayleigh_Wind_QC(Rayleigh_Wind_QC,fileunit_stdout,&
                                     prefix,error_flag)

  end subroutine Print_Rayleigh_Wind_QC
    !  #]
  subroutine AsciiWrite_Rayleigh_Wind_QC(Rayleigh_Wind_QC,fileunit,&
                                         prefix,error_flag)
    !  #[
    TYPE(Rayleigh_Wind_QC_Type), intent(in)  :: Rayleigh_Wind_QC
    integer,                     intent(in)  :: fileunit   ! input
    character(len=*),            intent(in)  :: prefix     ! input
    integer,                     intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags
    character(len=maxlen_IntAuc)      :: str_IntAuc
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"
 
    call SetFAdoFull_or_Missing(Rayleigh_Wind_QC%Hlos_Error_Estimate,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Hlos_Error_Estimate     = "//&
         trim(str_FAdoxy)//" [m/s]"

    call SetIntAucFlags(Rayleigh_Wind_QC%flags1,str_IntAucFlags,error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags1                  = "//trim(str_IntAucFlags)

    call SetIntAucFlags(Rayleigh_Wind_QC%flags2,str_IntAucFlags,error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2                  = "//trim(str_IntAucFlags)

    call SetIntAucFlags(Rayleigh_Wind_QC%flags3,str_IntAucFlags,error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags3                  = "//trim(str_IntAucFlags)

    call AsciiWrite_Flags_Rayl_Wind_QC(Rayleigh_Wind_QC, &
                                       fileunit,prefix,error_flag)
    if (error_flag .ne. no_error) return

    !call SetFAdoFull_or_Missing(Rayleigh_Wind_QC%Extinction,&
    !                            str_FAdoxy,error_flag)
    !if (error_flag .ne. no_error) return
    !write(fileunit,"(a)",err=999) &
    !     trim(prefix)//"%Extinction               = "//&
    !     trim(str_FAdoxy)//" [1/m]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    ! the OptProp. algorithm to estimate backscatter_ratio has
    ! limited convergence, and is only reproducible upto 4 digits precision
    ! when run with identical input and different fortran compilers ...
    write(fileunit,"(a)",err=999) "REALACC(4)"
    
    call SetFAdoFull_or_Missing(Rayleigh_Wind_QC%Scattering_Ratio,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Scattering_Ratio         = "//trim(str_FAdoxy)

    !call SetFAdoFull_or_Missing(Rayleigh_Wind_QC%Variability_Measure,&
    !                            str_FAdoxy,error_flag)
    !if (error_flag .ne. no_error) return
    !write(fileunit,"(a)",err=999) &
    !     trim(prefix)//"%Variability_Measure      = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    !if ( Rayleigh_Wind_QC%Extinction_Method .eq. &
    !     Extinction_Meth_Undefined ) then
    !   str_IntAuc = "[mi]"
    !else
    !   call SetIntAuc_or_missing(Rayleigh_Wind_QC%Extinction_Method,&
    !                             str_IntAuc,error_flag)
    !   if (error_flag .ne. no_error) return
    !end if
    !write(fileunit,"(a)",err=999) &
    !     trim(prefix)//"%Extinction_Method        = "//trim(str_IntAuc)

    if ( Rayleigh_Wind_QC%Scattering_Ratio_Method .eq. &
         Scat_Ratio_Meth_Undefined ) then
       str_IntAuc = "[mi]"
    else
       call SetIntAuc_or_missing(Rayleigh_Wind_QC%Scattering_Ratio_Method,&
                                 str_IntAuc,error_flag)
       if (error_flag .ne. no_error) return
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Scattering_Ratio_Method  = "//trim(str_IntAuc)

    call SetIntAuc_or_missing(Rayleigh_Wind_QC%Rayleigh_Background_High,&
                              str_IntAuc,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_Background_High = "//trim(str_IntAuc)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Rayleigh_Wind_QC: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Rayleigh_Wind_QC
    !  #]
  subroutine AsciiWrite_Flags_Rayl_Wind_QC(Rayleigh_Wind_QC, &
                                           fileunit,prefix,error_flag)
    !  #[
    TYPE(Rayleigh_Wind_QC_Type), intent(in)  :: Rayleigh_Wind_QC
    integer,                     intent(in)  :: fileunit   ! input
    character(len=*),            intent(in)  :: prefix     ! input
    integer,                     intent(out) :: error_flag ! output

    if (ee_bit_test(Rayleigh_Wind_QC%flags1,1)) &
         write(fileunit,"(a)",err=999) trim(prefix)//"%flags1"//&
         "; bit 1 set: missing useful ref. pulse signal Rayl. Channel A"

    if (ee_bit_test(Rayleigh_Wind_QC%flags1,2)) &
         write(fileunit,"(a)",err=999) trim(prefix)//"%flags1"//&
         "; bit 2 set: missing useful ref. pulse signal Rayl. Channel B"

    if (ee_bit_test(Rayleigh_Wind_QC%flags1,3)) &
         write(fileunit,"(a)",err=999) trim(prefix)//"%flags1"//&
         "; bit 3 set: missing useful signal Rayl. Channel A"

    if (ee_bit_test(Rayleigh_Wind_QC%flags1,4)) &
         write(fileunit,"(a)",err=999) trim(prefix)//"%flags1"//&
         "; bit 4 set: missing useful signal Rayl. Channel B"

    if (ee_bit_test(Rayleigh_Wind_QC%flags1,5)) &
         write(fileunit,"(a)",err=999) trim(prefix)//"%flags1"//&
         "; bit 5 set: threshold check on RRmes_weighted failed"

    if (ee_bit_test(Rayleigh_Wind_QC%flags1,6)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags1"//"; bit 6 set: missing RRmes_weighted value"

    if (ee_bit_test(Rayleigh_Wind_QC%flags1,7)) &
         write(fileunit,"(a)",err=999) trim(prefix)//"%flags1"//&
         "; bit 7 set: missing RR_RefPulse_weighted value"

    if (ee_bit_test(Rayleigh_Wind_QC%flags1,8)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags1"//"; bit 8 set: missing p_ref value"

    if (ee_bit_test(Rayleigh_Wind_QC%flags2,1)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2"//"; bit 1 set: missing T_ref value"

    if (ee_bit_test(Rayleigh_Wind_QC%flags2,2)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2"//"; bit 2 set: missing rho_weighted value"

    if (ee_bit_test(Rayleigh_Wind_QC%flags2,3)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2"//"; bit 3 set: corr0 threshold failed"

    if (ee_bit_test(Rayleigh_Wind_QC%flags2,4)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2"//"; bit 4 set: corr0dR threshold failed"

    if (ee_bit_test(Rayleigh_Wind_QC%flags2,5)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2"//"; bit 5 set: corr0dT threshold failed"

    if (ee_bit_test(Rayleigh_Wind_QC%flags2,6)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2"//"; bit 6 set: corr0dP threshold failed"

    if (ee_bit_test(Rayleigh_Wind_QC%flags2,7)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2"//"; bit 7 set: corr0drho threshold failed"

    if (ee_bit_test(Rayleigh_Wind_QC%flags2,8)) &
         write(fileunit,"(a)",err=999) trim(prefix)//"%flags2"//&
         "; bit 8 set: corr0_RefPulse threshold failed"

    if (ee_bit_test(Rayleigh_Wind_QC%flags3,1)) &
         write(fileunit,"(a)",err=999) trim(prefix)//"%flags3"//&
         "; bit 1 set: missing iliad_los_velocity value"

    if (ee_bit_test(Rayleigh_Wind_QC%flags3,2)) &
         write(fileunit,"(a)",err=999) trim(prefix)//"%flags3"//&
         "; bit 2 set: missing spacecraft_los_velocity value"

    if (ee_bit_test(Rayleigh_Wind_QC%flags3,3)) &
         write(fileunit,"(a)",err=999) trim(prefix)//"%flags3"//&
         "; bit 3 set: missing ground_corr_velocity value"

    if (ee_bit_test(Rayleigh_Wind_QC%flags3,4)) &
         write(fileunit,"(a)",err=999) trim(prefix)//"%flags3"//&
         "; bit 4 set: missing internal_reference_los_velocity value"

    if (ee_bit_test(Rayleigh_Wind_QC%flags3,5)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags3"//"; bit 5 set: [not yet defined]"

    if (ee_bit_test(Rayleigh_Wind_QC%flags3,6)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags3"//"; bit 6 set: [not yet defined]"

    if (ee_bit_test(Rayleigh_Wind_QC%flags3,7)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags3"//"; bit 7 set: [not yet defined]"

    if (ee_bit_test(Rayleigh_Wind_QC%flags3,8)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags3"//"; bit 8 set: the wind was flagged "//&
         "invalid because the classification cloudy is not trusted for "//&
         "the Rayleigh channel (the user has set "//&
         "Flag_Clear_Mie_Results_Invalid to True)"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Flags_Mie_Rayl_QC: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Flags_Rayl_Wind_QC
    !  #]
  subroutine Write_Rayleigh_Wind_QC(fileunit, &
                                    Rayleigh_Wind_QC, error_flag)
    !  #[
    !integer,                     intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Rayleigh_Wind_QC_Type), intent(in)  :: Rayleigh_Wind_QC
    integer,                     intent(out) :: error_flag 

    ! local variable
    integer :: nr_spare_bytes

    error_flag = no_error

    call write_FAdoxy_to_bin_file(fileunit, &
         Rayleigh_Wind_QC%Hlos_Error_Estimate, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_IntAuc_to_bin_file(fileunit, &
         Rayleigh_Wind_QC%flags1, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_IntAuc_to_bin_file(fileunit, &
         Rayleigh_Wind_QC%flags2, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_IntAuc_to_bin_file(fileunit, &
         Rayleigh_Wind_QC%flags3, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    !call write_FAdoxy_to_bin_file(fileunit, &
    !     Rayleigh_Wind_QC%Extinction, error_flag)
    !IF (error_flag .ne. no_error) goto 998
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Rayleigh_Wind_QC%Scattering_Ratio, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    !call write_FAdoxy_to_bin_file(fileunit, &
    !     Rayleigh_Wind_QC%Variability_Measure, error_flag)
    !IF (error_flag .ne. no_error) goto 998
    
    !call write_IntAuc_to_bin_file(fileunit, &
    !     Rayleigh_Wind_QC%Extinction_Method, error_flag)
    !IF (error_flag .ne. no_error) goto 998
    
    call write_IntAuc_to_bin_file(fileunit, &
         Rayleigh_Wind_QC%Scattering_Ratio_Method, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_IntAuc_to_bin_file(fileunit, &
         Rayleigh_Wind_QC%Rayleigh_Background_High, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! 1 spare byte
    nr_spare_bytes = 1
    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_Rayleigh_Wind_QC")
    return

  end subroutine Write_Rayleigh_Wind_QC
    !  #]
  subroutine Read_Rayleigh_Wind_QC(fileunit, &
                                   Rayleigh_Wind_QC, error_flag)
    !  #[
    !integer,                     intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Rayleigh_Wind_QC_Type), intent(inout) :: Rayleigh_Wind_QC
    integer,                     intent(out)   :: error_flag 

    ! local variable
    integer :: nr_spare_bytes

    error_flag = no_error

    call read_FAdoxy_from_bin_file(fileunit, &
         Rayleigh_Wind_QC%Hlos_Error_Estimate, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAuc_from_bin_file(fileunit, &
         Rayleigh_Wind_QC%flags1, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAuc_from_bin_file(fileunit, &
         Rayleigh_Wind_QC%flags2, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAuc_from_bin_file(fileunit, &
         Rayleigh_Wind_QC%flags3, error_flag)
    IF (error_flag .ne. no_error) goto 998

    !call read_FAdoxy_from_bin_file(fileunit, &
    !     Rayleigh_Wind_QC%Extinction, error_flag)
    !IF (error_flag .ne. no_error) goto 998

    call read_FAdoxy_from_bin_file(fileunit, &
         Rayleigh_Wind_QC%Scattering_Ratio, error_flag)
    IF (error_flag .ne. no_error) goto 998

    !call read_FAdoxy_from_bin_file(fileunit, &
    !     Rayleigh_Wind_QC%Variability_Measure, error_flag)
    !IF (error_flag .ne. no_error) goto 998

    !call read_IntAuc_from_bin_file(fileunit, &
    !     Rayleigh_Wind_QC%Extinction_Method, error_flag)
    !IF (error_flag .ne. no_error) goto 998

    call read_IntAuc_from_bin_file(fileunit, &
         Rayleigh_Wind_QC%Scattering_Ratio_Method, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_IntAuc_from_bin_file(fileunit, &
         Rayleigh_Wind_QC%Rayleigh_Background_High, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 1 spare byte
    nr_spare_bytes = 1
    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_Rayleigh_Wind_QC")
    return

  end subroutine Read_Rayleigh_Wind_QC
    !  #]
  function GetByteSize_Rayleigh_Wind_QC () result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = 5*c_bytelen_IntAuc + &
                 2*c_bytelen_FAdoxy + &
                 1 ! spare byte

    ! typical sizes
    ! memory size = 2*8 +5*2    = 26 bytes
    ! file   size = 2*8 +5*1 +1 = 22 bytes
  end function GetByteSize_Rayleigh_Wind_QC
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_L2B_Rayleigh_Wind_PCD_ADS(L2B_Rayleigh_Wind_PCD_ADS)
    !  #[
    TYPE(L2B_Rayleigh_Wind_PCD_ADS_type), &
         intent(out) :: L2B_Rayleigh_Wind_PCD_ADS  ! output

    L2B_Rayleigh_Wind_PCD_ADS%wind_result_id = 0
    call InitDateTime(L2B_Rayleigh_Wind_PCD_ADS%Start_of_Obs_DateTime)
    call Init_Rayleigh_Wind_QC(L2B_Rayleigh_Wind_PCD_ADS%Rayleigh_Wind_QC)

  end subroutine Init_L2B_Rayleigh_Wind_PCD_ADS
    !  #]
  subroutine Print_L2B_Rayleigh_Wind_PCD_ADS(L2B_Rayleigh_Wind_PCD_ADS,&
                                             prefix,error_flag)
    !  #[
    TYPE(L2B_Rayleigh_Wind_PCD_ADS_type), &
                      intent(in)  :: L2B_Rayleigh_Wind_PCD_ADS ! input
    character(len=*), intent(in)  :: prefix      ! input
    integer,          intent(out) :: error_flag  ! output

    call AsciiWrite_L2B_RaylWind_PCD_ADS(L2B_Rayleigh_Wind_PCD_ADS,&
                                         fileunit_stdout,prefix,error_flag)

  end subroutine Print_L2B_Rayleigh_Wind_PCD_ADS
    !  #]
  subroutine AsciiWrite_L2B_RaylWind_PCD_ADS(L2B_Rayleigh_Wind_PCD_ADS,&
                                             fileunit,prefix,error_flag)
    !  #[
    TYPE(L2B_Rayleigh_Wind_PCD_ADS_type), &
                      intent(in)  :: L2B_Rayleigh_Wind_PCD_ADS ! input
    integer,          intent(in)  :: fileunit   ! input
    character(len=*), intent(in)  :: prefix     ! input
    integer,          intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_IntAul) :: str_IntAul
    character(len=maxlen_DateTime_KVT) :: str_DateTime

    error_flag = no_error

    call SetIntAul_or_missing(L2B_Rayleigh_Wind_PCD_ADS%wind_result_id,&
                              str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%wind_result_id = "//trim(str_IntAul)

    if (DateTimeMissing(L2B_Rayleigh_Wind_PCD_ADS%Start_of_Obs_DateTime)) then
       str_DateTime = "[missing]"
    else
       str_DateTime = Construct_KVT_DateTime(L2B_Rayleigh_Wind_PCD_ADS%&
                                             Start_of_Obs_DateTime)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_of_obs_datetime = "//trim(str_DateTime)

    call AsciiWrite_Rayleigh_Wind_QC(&
         L2B_Rayleigh_Wind_PCD_ADS%Rayleigh_Wind_QC,&
         fileunit,trim(prefix)//"%Rayleigh_Wind_QC",error_flag)
    IF (error_flag .ne. no_error) return
    
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_RaylWind_PCD_ADS: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_RaylWind_PCD_ADS
    !  #]
  subroutine Write_L2B_Rayleigh_Wind_PCD_ADS(fileunit,&
                                L2B_Rayleigh_Wind_PCD_ADS,error_flag)
    !  #[
    !integer, intent(in)  :: fileunit                  ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Rayleigh_Wind_PCD_ADS_type), &
             intent(in)  :: L2B_Rayleigh_Wind_PCD_ADS ! input
    integer, intent(out) :: error_flag                ! output

    ! local variables
    integer :: nr_spare_bytes

    error_flag = no_error

    call write_IntAul_to_bin_file(fileunit, &
         L2B_Rayleigh_Wind_PCD_ADS%wind_result_id,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_DateTime_to_bin_file(fileunit, &
         L2B_Rayleigh_Wind_PCD_ADS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Write_Rayleigh_Wind_QC(fileunit, &
               L2B_Rayleigh_Wind_PCD_ADS%Rayleigh_Wind_QC,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 20 spare bytes
    nr_spare_bytes = 20
    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,&
         "ABORTING subroutine Write_L2B_Rayleigh_Wind_PCD_ADS")
    return

  end subroutine Write_L2B_Rayleigh_Wind_PCD_ADS
    !  #]
  subroutine Read_L2B_Rayleigh_Wind_PCD_ADS(fileunit,&
                                L2B_Rayleigh_Wind_PCD_ADS,error_flag)
    !  #[
    !integer, intent(in)  :: fileunit                  ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Rayleigh_Wind_PCD_ADS_type), &
             intent(out) :: L2B_Rayleigh_Wind_PCD_ADS ! output
    integer, intent(out) :: error_flag                ! output

    ! local variables
    integer :: nr_spare_bytes

    error_flag = no_error

    call read_IntAul_from_bin_file(fileunit, &
         L2B_Rayleigh_Wind_PCD_ADS%wind_result_id,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_DateTime_from_bin_file(fileunit, &
         L2B_Rayleigh_Wind_PCD_ADS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Read_Rayleigh_Wind_QC(fileunit, &
         L2B_Rayleigh_Wind_PCD_ADS%Rayleigh_Wind_QC, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 20 spare bytes
    nr_spare_bytes = 20
    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,&
         "ABORTING subroutine Read_L2B_Rayleigh_Wind_PCD_ADS")
    return

  end subroutine Read_L2B_Rayleigh_Wind_PCD_ADS
    !  #]
  function GetByteSize_L2BRaylWind_PCDADS() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_IntAul + &
                 c_bytelen_DateTime + &
                 GetByteSize_Rayleigh_Wind_QC() + &
                 20 ! spare_bytes

    ! typical sizes
    ! memory size = 8 +20 +26     = 54 bytes
    ! file   size = 4 +12 +22 +20 = 58 bytes

  end function GetByteSize_L2BRaylWind_PCDADS
    !  #]
  !---------------------------------------------------------------------
end module L2B_Rayleigh_Wind_PCD_ADS
