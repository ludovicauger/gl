module L2B_Mie_Wind_PCD_ADS
  !  #[ Documentation
  !
  !     a module to handle the L2B Mie Wind Product Confidence Data
  !     Annotation dataset
  !
  !  Written by J. de Kloe, KNMI 
  !  23-Nov-2011 J. de Kloe     split from l2b_pcd_ads.F90
  !  15-Feb-2012 J. de Kloe     adapt to changes in l2bc_datastructure
  !  16-Feb-2012 J. de kloe     simplify Get_ByteSize* functions
  !  17-Feb-2012 J. de Kloe     rewritten to remove profiles and observations
  !                             and moved rayleigh funcionality to its own
  !                             l2b_rayleigh_wind_pcd_ads module
  !  29-Feb-2012 J. de Kloe     a small bugfix in the write routine
  !  05-Mar-2012 J. de Kloe     added some new flag and MieCore result fields
  !  28-Mar-2012 J. de Kloe     implement AsciiWrite for flags
  !  06-Dec-2012 J. de Kloe     correct typo in AsciiWrite_Mie_Wind_QC
  !  03-Mar-2014 J. de Kloe     move to buffering file IO for binary files
  !  14-Dec-2016 J. de Kloe     define bit 8 of flags3
  !
  !  #]
  !  #[ Modules used
  USE l2b_auxpar_datastructure, only: get_scat_ratio_method_text, &
                                      Scat_Ratio_Undefined
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type
  USE EE_CFI_Datatypes, only: &
       ee_bit_set, ee_bit_clear, ee_bit_test, &
       FAdoxy, c_bytelen_FAdoxy,   SetFAdoFull_or_Missing, &
       missing_indicator_FAdoxy, maxlen_FAdoxy_full, &
       IntAl, missing_indicator_IntAuc, &
       IntAul, c_bytelen_IntAul, maxlen_IntAul, SetIntAul_or_missing,  &
       IntAus, c_bytelen_IntAus, maxlen_IntAus, SetIntAus_or_missing,  &
       IntAuc, c_bytelen_IntAuc, maxlen_IntAuc, SetIntAuc_or_missing, &
       maxlen_IntAucFlags, SetIntAucFlags, &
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
  TYPE Mie_Wind_QC_Type
     !  #[ see table 45 in section 4.3.2 of the iodd
     real(FAdoxy)    :: Hlos_Error_Estimate ! [m/s]
     ! DON'T KNOW YET HOW TO FILL THIS ONE!
     ! disabled it for now. Maybe it should be removed?
     !real(FAdoxy)    :: Reliability_Number
     integer(IntAuc) :: flags1
     integer(IntAuc) :: flags2
     integer(IntAuc) :: flags3
     real(FAdoxy)    :: IntRef_Fitting_Amplitude
     real(FAdoxy)    :: IntRef_Fitting_Residual
     real(FAdoxy)    :: IntRef_Fitting_Offset
     real(FAdoxy)    :: IntRef_Fitting_FWHM
     real(FAdoxy)    :: Fitting_Amplitude
     real(FAdoxy)    :: Fitting_Residual
     real(FAdoxy)    :: Fitting_Offset
     real(FAdoxy)    :: Fitting_FWHM
     real(FAdoxy)    :: Mie_SNR
     real(FAdoxy)    :: Extinction ! [1/m]
     real(FAdoxy)    :: Scattering_Ratio
     ! DON'T KNOW YET HOW TO FILL THIS ONE!
     ! disabled it for now. Maybe it should be removed?
     !real(FAdoxy)    :: Variability_Measure
     integer(IntAuc) :: Mie_Background_High
     ! 1 spare byte
  END TYPE Mie_Wind_QC_Type

  ! definition of the bits inside the above flags field:

  ! flags1=>flag 1: flag_MaxItLorFit_meas
  ! flags1=>flag 2: flag_ResErrThresh_meas
  ! flags1=>flag 3: flag_MaxItNonLinOpt_meas
  ! flags1=>flag 4: flag_PeakHeightLoThresh_meas
  ! flags1=>flag 5: flag_PeakHeightUpThresh_meas
  ! flags1=>flag 6: flag_FWHMLoThresh_meas
  ! flags1=>flag 7: flag_FWHMUpThresh_meas
  ! flags1=>flag 8: flag_PeakLocThresh_meas
  !
  ! flags2=>flag 1: flag_MaxItLorFit_ref
  ! flags2=>flag 2: flag_ResErrThresh_ref
  ! flags2=>flag 3: flag_MaxItNonLinOpt_ref
  ! flags2=>flag 4: flag_PeakHeightLoThresh_ref
  ! flags2=>flag 5: flag_PeakHeightUpThresh_ref
  ! flags2=>flag 6: flag_FWHMLoThresh_ref
  ! flags2=>flag 7: flag_FWHMUpThresh_ref
  ! flags2=>flag 8: flag_PeakLocThresh_ref
  !
  ! flags3=>flag 1: SNR threshold test failed! signal too low."
  ! flags3=>flag 2: t.b.d.
  ! flags3=>flag 3: t.b.d.
  ! flags3=>flag 4: t.b.d.
  ! flags3=>flag 5: t.b.d.
  ! flags3=>flag 6: t.b.d.
  ! flags3=>flag 7: t.b.d.
  ! flags3=>flag 8: flag as untrusted at user request
     !  #]

  TYPE L2B_Mie_Wind_PCD_ADS_type 
     !  #[ see table ... in section ... of the L2BC IODD

     ! unique L2B wind result id for this L2B file                              
     integer(IntAul) :: wind_result_id

     ! we have a requirement to have this field in each DSR!
     type(DateTimeType) :: Start_of_Obs_DateTime ! UTC

     TYPE(Mie_Wind_QC_Type) :: Mie_Wind_QC
     ! 20 spare bytes
  END TYPE L2B_Mie_Wind_PCD_ADS_type
     !  #]

  !  #]
contains
  !---------------------------------------------------------------------
  subroutine Init_Mie_Wind_QC(Mie_Wind_QC)
    !  #[
    TYPE(Mie_Wind_QC_Type), intent(out) :: Mie_Wind_QC

    Mie_Wind_QC%Hlos_Error_Estimate = missing_indicator_FAdoxy
    !Mie_Wind_QC%Reliability_Number  = missing_indicator_FAdoxy
    Mie_Wind_QC%flags1 = 0
    Mie_Wind_QC%flags2 = 0
    Mie_Wind_QC%flags3 = 0
    Mie_Wind_QC%IntRef_Fitting_Amplitude   = missing_indicator_FAdoxy
    Mie_Wind_QC%IntRef_Fitting_Residual    = missing_indicator_FAdoxy
    Mie_Wind_QC%IntRef_Fitting_Offset      = missing_indicator_FAdoxy
    Mie_Wind_QC%IntRef_Fitting_FWHM        = missing_indicator_FAdoxy
    Mie_Wind_QC%Fitting_Amplitude   = missing_indicator_FAdoxy
    Mie_Wind_QC%Fitting_Residual    = missing_indicator_FAdoxy
    Mie_Wind_QC%Fitting_Offset      = missing_indicator_FAdoxy
    Mie_Wind_QC%Fitting_FWHM        = missing_indicator_FAdoxy
    Mie_Wind_QC%Mie_SNR             = missing_indicator_FAdoxy
    Mie_Wind_QC%Extinction          = missing_indicator_FAdoxy
    Mie_Wind_QC%Scattering_Ratio    = missing_indicator_FAdoxy
    !Mie_Wind_QC%Variability_Measure = missing_indicator_FAdoxy
    Mie_Wind_QC%Mie_Background_High = missing_indicator_IntAuc

  end subroutine Init_Mie_Wind_QC
  !  #]
  subroutine Print_Mie_Wind_QC(Mie_Wind_QC,prefix,error_flag)
    !  #[
    TYPE(Mie_Wind_QC_Type), intent(in)  :: Mie_Wind_QC ! input
    character(len=*),       intent(in)  :: prefix      ! input
    integer,                intent(out) :: error_flag  ! output

    call AsciiWrite_Mie_Wind_QC(Mie_Wind_QC,&
                                fileunit_stdout,prefix,error_flag)

  end subroutine Print_Mie_Wind_QC
    !  #]
  subroutine AsciiWrite_Mie_Wind_QC(Mie_Wind_QC,&
                                    fileunit,prefix,error_flag)
    !  #[
    TYPE(Mie_Wind_QC_Type), intent(in)  :: Mie_Wind_QC
    integer,                intent(in)  :: fileunit   ! input
    character(len=*),       intent(in)  :: prefix     ! input
    integer,                intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags
    character(len=maxlen_IntAuc)      :: str_IntAuc
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(6)"

    call SetFAdoFull_or_Missing(Mie_Wind_QC%Hlos_Error_Estimate,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Hlos_Error_Estimate = "//trim(str_FAdoxy)//" [m/s]"

    !call SetFAdoFull_or_Missing(Mie_Wind_QC%Reliability_Number,&
    !                            str_FAdoxy,error_flag)
    !if (error_flag .ne. no_error) return
    !write(fileunit,"(a)",err=999) &
    !     trim(prefix)//"%Reliability_Number  = "//trim(str_FAdoxy)

    call SetIntAucFlags(Mie_Wind_QC%flags1,str_IntAucFlags,error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags1              = "//trim(str_IntAucFlags)

    call SetIntAucFlags(Mie_Wind_QC%flags2,str_IntAucFlags,error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2               = "//trim(str_IntAucFlags)

    call SetIntAucFlags(Mie_Wind_QC%flags3,str_IntAucFlags,error_flag)
    IF (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags3               = "//trim(str_IntAucFlags)

    call AsciiWrite_Flags_Mie_Wind_QC(Mie_Wind_QC, &
                                      fileunit,prefix,error_flag)
    if (error_flag .ne. no_error) return

    call SetFAdoFull_or_Missing(Mie_Wind_QC%IntRef_Fitting_Amplitude,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%IntRef_Fitting_Amplitude   = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Wind_QC%IntRef_Fitting_Residual,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%IntRef_Fitting_Residual    = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Wind_QC%IntRef_Fitting_Offset,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%IntRef_Fitting_Offset      = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Wind_QC%IntRef_Fitting_FWHM,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%IntRef_Fitting_FWHM        = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Wind_QC%Fitting_Amplitude,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Fitting_Amplitude   = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Wind_QC%Fitting_Residual,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Fitting_Residual    = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Wind_QC%Fitting_Offset,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Fitting_Offset      = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Wind_QC%Fitting_FWHM,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Fitting_FWHM        = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Wind_QC%Mie_SNR,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_SNR             = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Wind_QC%Extinction,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Extinction          = "//trim(str_FAdoxy)//" [1/m]"

    call SetFAdoFull_or_Missing(Mie_Wind_QC%Scattering_Ratio,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Scattering_Ratio    = "//trim(str_FAdoxy)

    !call SetFAdoFull_or_Missing(Mie_Wind_QC%Variability_Measure,&
    !                            str_FAdoxy,error_flag)
    !if (error_flag .ne. no_error) return
    !write(fileunit,"(a)",err=999) &
    !     trim(prefix)//"%Variability_Measure = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAuc_or_Missing(Mie_Wind_QC%Mie_Background_High,&
                              str_IntAuc,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Background_High = "//trim(str_FAdoxy)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Mie_Wind_QC: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Mie_Wind_QC
    !  #]
  subroutine AsciiWrite_Flags_Mie_Wind_QC(Mie_Wind_QC, &
                                          fileunit,prefix,error_flag)
    !  #[
    TYPE(Mie_Wind_QC_Type), intent(in)  :: Mie_Wind_QC ! input
    integer,                intent(in)  :: fileunit    ! input
    character(len=*),       intent(in)  :: prefix      ! input
    integer,                intent(out) :: error_flag  ! output

    if (ee_bit_test(Mie_Wind_QC%flags1,1)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags1"//"; bit 1 set: flag_MaxItLorFit_meas"

    if (ee_bit_test(Mie_Wind_QC%flags1,2)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags1"//"; bit 2 set: flag_ResErrThresh_meas"

    if (ee_bit_test(Mie_Wind_QC%flags1,3)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags1"//"; bit 3 set: flag_MaxItNonLinOpt_meas"

    if (ee_bit_test(Mie_Wind_QC%flags1,4)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags1"//"; bit 4 set: flag_PeakHeightLoThresh_meas"

    if (ee_bit_test(Mie_Wind_QC%flags1,5)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags1"//"; bit 5 set: flag_PeakHeightUpThresh_meas"

    if (ee_bit_test(Mie_Wind_QC%flags1,6)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags1"//"; bit 6 set: flag_FWHMLoThresh_meas"

    if (ee_bit_test(Mie_Wind_QC%flags1,7)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags1"//"; bit 7 set: flag_FWHMUpThresh_meas"

    if (ee_bit_test(Mie_Wind_QC%flags1,8)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags1"//"; bit 8 set: flag_PeakLocThresh_meas"

    if (ee_bit_test(Mie_Wind_QC%flags2,1)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2"//"; bit 1 set: flag_MaxItLorFit_ref"

    if (ee_bit_test(Mie_Wind_QC%flags2,2)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2"//"; bit 2 set: flag_ResErrThresh_ref"

    if (ee_bit_test(Mie_Wind_QC%flags2,3)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2"//"; bit 3 set: flag_MaxItNonLinOpt_ref"

    if (ee_bit_test(Mie_Wind_QC%flags2,4)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2"//"; bit 4 set: flag_PeakHeightLoThresh_ref"

    if (ee_bit_test(Mie_Wind_QC%flags2,5)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2"//"; bit 5 set: flag_PeakHeightUpThresh_ref"

    if (ee_bit_test(Mie_Wind_QC%flags2,6)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2"//"; bit 6 set: flag_FWHMLoThresh_ref"

    if (ee_bit_test(Mie_Wind_QC%flags2,7)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2"//"; bit 7 set: flag_FWHMUpThresh_ref"

    if (ee_bit_test(Mie_Wind_QC%flags2,8)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2"//"; bit 8 set: flag_PeakLocThresh_ref"

    if (ee_bit_test(Mie_Wind_QC%flags3,1)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags3"//"; bit 1 set: SNR_threshold_failed"

    if (ee_bit_test(Mie_Wind_QC%flags3,2)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags3"//"; bit 2 set: "

    if (ee_bit_test(Mie_Wind_QC%flags3,3)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags3"//"; bit 3 set: "

    if (ee_bit_test(Mie_Wind_QC%flags3,4)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags3"//"; bit 4 set: "

    if (ee_bit_test(Mie_Wind_QC%flags3,5)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags3"//"; bit 5 set: "

    if (ee_bit_test(Mie_Wind_QC%flags3,6)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags3"//"; bit 6 set: "

    if (ee_bit_test(Mie_Wind_QC%flags3,7)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags3"//"; bit 7 set: "

    if (ee_bit_test(Mie_Wind_QC%flags3,8)) &
         write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags3"//"; bit 8 set: the wind was flagged "//&
         "invalid because the classification clear is not trusted for "//&
         "the Mie channel (the user has set Flag_Clear_Mie_Results_Invalid "//&
         "to True)"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Flags_Mie_Wind_QC: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Flags_Mie_Wind_QC
    !  #]
  subroutine Write_Mie_Wind_QC(fileunit, Mie_Wind_QC, error_flag)
    !  #[
    !integer,                intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Mie_Wind_QC_Type), intent(in)  :: Mie_Wind_QC
    integer,                intent(out) :: error_flag 

    ! local variable
    integer :: nr_spare_bytes

    error_flag = no_error

    call write_FAdoxy_to_bin_file(fileunit, &
         Mie_Wind_QC%Hlos_Error_Estimate, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    !call write_FAdoxy_to_bin_file(fileunit, &
    !     Mie_Wind_QC%Reliability_Number, error_flag)
    !IF (error_flag .ne. no_error) goto 998
    
    call write_IntAuc_to_bin_file(fileunit, &
         Mie_Wind_QC%flags1, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_IntAuc_to_bin_file(fileunit, &
         Mie_Wind_QC%flags2, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_IntAuc_to_bin_file(fileunit, &
         Mie_Wind_QC%flags3, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Mie_Wind_QC%IntRef_Fitting_Amplitude, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_FAdoxy_to_bin_file(fileunit, &
         Mie_Wind_QC%IntRef_Fitting_Residual, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Mie_Wind_QC%IntRef_Fitting_Offset, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Mie_Wind_QC%IntRef_Fitting_FWHM, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Mie_Wind_QC%Fitting_Amplitude, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_FAdoxy_to_bin_file(fileunit, &
         Mie_Wind_QC%Fitting_Residual, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Mie_Wind_QC%Fitting_Offset, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Mie_Wind_QC%Fitting_FWHM, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Mie_Wind_QC%Mie_SNR, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Mie_Wind_QC%Extinction, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call write_FAdoxy_to_bin_file(fileunit, &
         Mie_Wind_QC%Scattering_Ratio, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    !call write_FAdoxy_to_bin_file(fileunit, &
    !     Mie_Wind_QC%Variability_Measure, error_flag)
    !IF (error_flag .ne. no_error) goto 998

    call write_IntAuc_to_bin_file(fileunit, &
         Mie_Wind_QC%Mie_Background_High, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 1 spare byte
    nr_spare_bytes = 1
    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998
   
    return

998 call logmsg(log_error,"ABORTING subroutine Write_Mie_Wind_QC")
    return

  end subroutine Write_Mie_Wind_QC
    !  #]
  subroutine Read_Mie_Wind_QC(fileunit, Mie_Wind_QC, error_flag)
    !  #[
    !integer,                intent(in)    :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(Mie_Wind_QC_Type), intent(inout) :: Mie_Wind_QC
    integer,                intent(out)   :: error_flag 

    ! local variable
    integer :: nr_spare_bytes

    error_flag = no_error

    call read_FAdoxy_from_bin_file(fileunit, &
         Mie_Wind_QC%Hlos_Error_Estimate, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    !call read_FAdoxy_from_bin_file(fileunit, &
    !     Mie_Wind_QC%Reliability_Number, error_flag)
    !IF (error_flag .ne. no_error) goto 998

    call read_IntAuc_from_bin_file(fileunit, &
         Mie_Wind_QC%flags1, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_IntAuc_from_bin_file(fileunit, &
         Mie_Wind_QC%flags2, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_IntAuc_from_bin_file(fileunit, &
         Mie_Wind_QC%flags3, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_FAdoxy_from_bin_file(fileunit, &
         Mie_Wind_QC%IntRef_Fitting_Amplitude, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_FAdoxy_from_bin_file(fileunit, &
         Mie_Wind_QC%IntRef_Fitting_Residual, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_FAdoxy_from_bin_file(fileunit, &
         Mie_Wind_QC%IntRef_Fitting_Offset, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_FAdoxy_from_bin_file(fileunit, &
         Mie_Wind_QC%IntRef_Fitting_FWHM, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_FAdoxy_from_bin_file(fileunit, &
         Mie_Wind_QC%Fitting_Amplitude, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_FAdoxy_from_bin_file(fileunit, &
         Mie_Wind_QC%Fitting_Residual, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_FAdoxy_from_bin_file(fileunit, &
         Mie_Wind_QC%Fitting_Offset, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_FAdoxy_from_bin_file(fileunit, &
         Mie_Wind_QC%Fitting_FWHM, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_FAdoxy_from_bin_file(fileunit, &
         Mie_Wind_QC%Mie_SNR, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_FAdoxy_from_bin_file(fileunit, &
         Mie_Wind_QC%Extinction, error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    call read_FAdoxy_from_bin_file(fileunit, &
         Mie_Wind_QC%Scattering_Ratio, error_flag)
    IF (error_flag .ne. no_error) goto 998

    !call read_FAdoxy_from_bin_file(fileunit, &
    !     Mie_Wind_QC%Variability_Measure, error_flag)
    !IF (error_flag .ne. no_error) goto 998

    call read_IntAuc_from_bin_file(fileunit, &
         Mie_Wind_QC%Mie_Background_High, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 1 spare byte
    nr_spare_bytes = 1
    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_Mie_Wind_QC")
    return

  end subroutine Read_Mie_Wind_QC
    !  #]
  function GetByteSize_Mie_Wind_QC () result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize =    c_bytelen_FAdoxy + &
                  3*c_bytelen_IntAuc + &
                 11*c_bytelen_FAdoxy + &
                    c_bytelen_IntAuc + 1 ! spare byte
                 ! 12 items in total

    ! typical sizes
    ! memory size = 8 +3*2 +11*8 +2    = 104 bytes
    ! file   size = 8 +3*1 +11*8 +1 +1 = 101 bytes

  end function GetByteSize_Mie_Wind_QC
    !  #]
  !---------------------------------------------------------------------
  subroutine Init_L2B_Mie_Wind_PCD_ADS(L2B_Mie_Wind_PCD_ADS)
    !  #[
    TYPE(L2B_Mie_Wind_PCD_ADS_type), &
         intent(out) :: L2B_Mie_Wind_PCD_ADS ! output

    L2B_Mie_Wind_PCD_ADS%wind_result_id = 0
    call InitDateTime(L2B_Mie_Wind_PCD_ADS%Start_of_Obs_DateTime)
    call Init_Mie_Wind_QC(L2B_Mie_Wind_PCD_ADS%Mie_Wind_QC)

  end subroutine Init_L2B_Mie_Wind_PCD_ADS
    !  #]
  subroutine Print_L2B_Mie_Wind_PCD_ADS(L2B_Mie_Wind_PCD_ADS,&
                                        prefix,error_flag)
    !  #[
    TYPE(L2B_Mie_Wind_PCD_ADS_type), &
                      intent(in)  :: L2B_Mie_Wind_PCD_ADS ! input
    character(len=*), intent(in)  :: prefix               ! input
    integer,          intent(out) :: error_flag           ! output

    call AsciiWrite_L2B_Mie_Wind_PCD_ADS(L2B_Mie_Wind_PCD_ADS, &
                                         fileunit_stdout,prefix,error_flag)

  end subroutine Print_L2B_Mie_Wind_PCD_ADS
    !  #]
  subroutine AsciiWrite_L2B_Mie_Wind_PCD_ADS(L2B_Mie_Wind_PCD_ADS,&
                                             fileunit,prefix,error_flag)
    !  #[
    TYPE(L2B_Mie_Wind_PCD_ADS_type), &
                      intent(in)  :: L2B_Mie_Wind_PCD_ADS ! input
    integer,          intent(in)  :: fileunit             ! input
    character(len=*), intent(in)  :: prefix               ! input
    integer,          intent(out) :: error_flag           ! output

    ! local variables
    character(len=maxlen_IntAul) :: str_IntAul
    character(len=maxlen_DateTime_KVT) :: str_DateTime

    error_flag = no_error

    call SetIntAul_or_missing(L2B_Mie_Wind_PCD_ADS%wind_result_id,&
                              str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%wind_result_id     = "//trim(str_IntAul)

    if (DateTimeMissing(L2B_Mie_Wind_PCD_ADS%Start_of_Obs_DateTime)) then
       str_DateTime = "[missing]"
    else
       str_DateTime = &
            Construct_KVT_DateTime(L2B_Mie_Wind_PCD_ADS%Start_of_Obs_DateTime)
    end if
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_of_obs_datetime = "//trim(str_DateTime)

    call AsciiWrite_Mie_Wind_QC(L2B_Mie_Wind_PCD_ADS%Mie_Wind_QC, &
         fileunit, trim(prefix)//"%Mie_Wind_QC",error_flag)
    IF (error_flag .ne. no_error) return

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_Mie_Wind_PCD_ADS: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_Mie_Wind_PCD_ADS
    !  #]
  subroutine Write_L2B_Mie_Wind_PCD_ADS(fileunit,&
                                        L2B_Mie_Wind_PCD_ADS,error_flag)
    !  #[
    !integer, intent(in)  :: fileunit             ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Mie_Wind_PCD_ADS_type), &
             intent(in)  :: L2B_Mie_Wind_PCD_ADS ! input
    integer, intent(out) :: error_flag           ! output

    ! local variables
    integer :: nr_spare_bytes

    error_flag = no_error

    call write_IntAul_to_bin_file(fileunit, &
         L2B_Mie_Wind_PCD_ADS%wind_result_id, error_flag)
    IF (error_flag .ne. no_error) goto 998

    call write_DateTime_to_bin_file(fileunit, &
         L2B_Mie_Wind_PCD_ADS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Write_Mie_Wind_QC(fileunit, L2B_Mie_Wind_PCD_ADS%Mie_Wind_QC, &
                           error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 20 spare bytes
    nr_spare_bytes = 20
    call write_SpareBytes_to_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Write_L2B_Mie_Wind_PCD_ADS")
    return

  end subroutine Write_L2B_Mie_Wind_PCD_ADS
    !  #]
  subroutine Read_L2B_Mie_Wind_PCD_ADS(fileunit,&
                                       L2B_Mie_Wind_PCD_ADS,error_flag)
    !  #[
    !integer, intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit   ! input
    TYPE(L2B_Mie_Wind_PCD_ADS_type), &
             intent(out) :: L2B_Mie_Wind_PCD_ADS
    integer, intent(out) :: error_flag

    ! local variables
    integer :: nr_spare_bytes

    error_flag = no_error

    call read_IntAul_from_bin_file(fileunit, &
         L2B_Mie_Wind_PCD_ADS%wind_result_id,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call read_DateTime_from_bin_file(fileunit, &
         L2B_Mie_Wind_PCD_ADS%Start_of_Obs_DateTime,error_flag)
    IF (error_flag .ne. no_error) goto 998

    call Read_Mie_Wind_QC(fileunit, &
         L2B_Mie_Wind_PCD_ADS%Mie_Wind_QC, error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! 20 spare bytes
    nr_spare_bytes = 20
    call read_SpareBytes_from_bin_file(fileunit,nr_spare_bytes,error_flag)
    IF (error_flag .ne. no_error) goto 998

    return

998 call logmsg(log_error,"ABORTING subroutine Read_L2B_Mie_Wind_PCD_ADS")
    return

  end subroutine Read_L2B_Mie_Wind_PCD_ADS
    !  #]
  function GetByteSize_L2B_MieWind_PCD_ADS() result(c_bytesize)
    !  #[
    integer :: c_bytesize ! result

    c_bytesize = c_bytelen_IntAul + &
                 c_bytelen_DateTime + &
                 GetByteSize_Mie_Wind_QC() + &
                 20 ! spare_bytes

    ! typical sizes
    ! memory size = 8 +20 +104     = 132 bytes
    ! file   size = 4 +12 +101 +20 = 137 bytes

  end function GetByteSize_L2B_MieWind_PCD_ADS
    !  #]
  !---------------------------------------------------------------------
end module L2B_Mie_Wind_PCD_ADS
