module screening_checks
  !  #[ Description:
  !
  !     A module with some help routines that can be shared between
  !     the input_screening of the different file types
  !     
  ! Modifications:
  ! 26-Sep-2008 J. de Kloe Initial version, holding 2 routines taken from
  !                        screening_l1b_data.F90
  ! 13-Nov-2014 M. Rennie  Added new checks ThresholdCheck_Int{Aul,Aus}
  !                        for use with AMD screening
  !
  !  #]
  !  #[ Modules used:
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE EE_CFI_Datatypes, only: IntAl, SetIntAl, missing_indicator_IntAl,&
                              FAdoxy, missing_indicator_FAdoxy,&
                              maxlen_IntAl,&
                              SetFAdoFull_or_Missing, &
                              IntAus, SetIntAus, missing_indicator_IntAus,&
                              maxlen_IntAus, &
                              IntAul, SetIntAul, missing_indicator_IntAul,&
                              maxlen_IntAul 
                              !,&
  !                            IntAuc
  USE Numerics, only: missing_real !,r8_
  USE ErrorHandler, only: no_error!, error_programming
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  !  #]
  !  #[ Parameter/Variable/Type declarations

  implicit none
   
  ! a quick hack to suppress the huge amount of output of this module
  ! in case I want to test with the TLE 
  ! (set it to .true. if you want to suppress the output)
  logical, parameter :: Silent = .false.

  ! this type allows using the ThresholdChecks as function, and makes it
  ! possible to export the 2 values anyway. Note that the previous solution
  ! (i.e. changing one of the input parameters of the function) is bad 
  ! coding practice and should be avoided.
  type CheckResultType
     logical :: CheckOK
     integer :: error_flag
  end type CheckResultType

  !  #]
  !  #[ Module interface

  ! make all module contents public, unless explicitely stated otherwise
  public

  !  #]
contains
  !-----------------------------
  subroutine InitCheckResult(CheckResult)
    !  #[
    type(CheckResultType), intent(out) :: CheckResult

    CheckResult%CheckOK    = .true.
    CheckResult%error_flag = no_error

  end subroutine InitCheckResult
    !  #]
  !-----------------------------
  function ThresholdCheck_IntAl(value,string_param,screening_type,&
                                upper_thr,lower_thr,&
                                AllowMissing) result(CheckResult)
    !
    !  #[
    !  Description:
    !          Check if parameter value is missing. If not check if the 
    !          value fits the lower and upper threshold limits.
    !          The function output is a struct CheckResult containing the
    !          boolean CheckOK, which is set to:
    !            -true if the value passes all checks and 
    !            -false if not all checks are passed.
    !          this struct also contains the usual error_flag
    !          to allow signalling a major problem after which the 
    !          program should be aborted
    
    ! interface
    integer(IntAl),        intent(in)  :: value          ! input
    character(len=*),      intent(in)  :: string_param   ! input
    character(len=*),      intent(in)  :: screening_type ! input
    integer(IntAl),        intent(in)  :: upper_thr      ! input
    integer(IntAl),        intent(in)  :: lower_thr      ! input
    type(CheckResultType)              :: CheckResult    ! output
    logical,     optional, intent(in)   :: AllowMissing   ! optional input    

    ! local variables
    character(maxlen_IntAl)     :: txt_value,txt_upper_thr,txt_lower_thr
    
    ! Initiate threshold check
    call InitCheckResult(CheckResult)
    
    IF (value .eq. missing_indicator_IntAl) THEN

       ! a missing value should not be further processed, so set the flag
       CheckResult%CheckOK = .false.

       ! this return is just to suppress the logmsg call below
       if (present(AllowMissing)) then
          if (AllowMissing) return
       end if

       ! remark: missing indicators are not used at the moment for most
       ! elements of the L1B file. For the few exceptions, the optional
       ! AllowMissing switch should be passed on.
       ! For elements that are not supposed to use a missing indicator
       ! print the next warning, and set the CheckOK flag to false
       IF (.not. Silent) THEN
          call logmsg(log_warn,"Warning in "//trim(screening_type)//": "//&
               trim(string_param)//" is missing! "//&
               "threshold not applied")
       END IF
    ELSE
       !
       IF (value .gt. upper_thr) THEN
          IF (.not. Silent) THEN
             call SetIntAl(value,    txt_value,    CheckResult%error_flag)
             IF (CheckResult%error_flag .ne. no_error) return
             call SetIntAl(upper_thr,txt_upper_thr,CheckResult%error_flag)
             IF (CheckResult%error_flag .ne. no_error) return
             call logmsg(log_warn,"Warning in "//trim(screening_type)//": "//&
                  "Threshold failed for "//&
                  trim(string_param)//": val= "//trim(txt_value)//&
                  " upper threshold= "//trim(txt_upper_thr))
          END IF
          CheckResult%CheckOK = .false.
       ENDIF
       
       IF (value .lt. lower_thr) THEN
          IF (.not. Silent) THEN
             call SetIntAl(value,    txt_value,    CheckResult%error_flag)
             IF (CheckResult%error_flag .ne. no_error) return
             call SetIntAl(lower_thr,txt_lower_thr,CheckResult%error_flag)
             IF (CheckResult%error_flag .ne. no_error) return
             call logmsg(log_warn,"Warning in "//trim(screening_type)//": "//&
                  "Threshold failed for "//&
                  trim(string_param)//": val= "//trim(txt_value)//&
                  " lower threshold= "//trim(txt_lower_thr))
          END IF
          CheckResult%CheckOK = .false.
       ENDIF
    ENDIF ! value .eq. missing_indicator_IntAl

  end function ThresholdCheck_IntAl
  !  #]
  !-----------------------------
  function ThresholdCheck_IntAus(value,string_param,screening_type,&
                                upper_thr,lower_thr,&
                                AllowMissing) result(CheckResult)
    !
    !  #[
    !  Description:
    !          Check if parameter value is missing. If not check if the 
    !          value fits the lower and upper threshold limits.
    !          The function output is a struct CheckResult containing the
    !          boolean CheckOK, which is set to:
    !            -true if the value passes all checks and 
    !            -false if not all checks are passed.
    !          this struct also contains the usual error_flag
    !          to allow signalling a major problem after which the 
    !          program should be aborted
    
    ! interface
    integer(IntAus),        intent(in)  :: value          ! input
    character(len=*),       intent(in)  :: string_param   ! input
    character(len=*),       intent(in)  :: screening_type ! input
    integer(IntAus),        intent(in)  :: upper_thr      ! input
    integer(IntAus),        intent(in)  :: lower_thr      ! input
    type(CheckResultType)              :: CheckResult    ! output
    logical,     optional, intent(in)   :: AllowMissing   ! optional input    

    ! local variables
    character(maxlen_IntAus)     :: txt_value,txt_upper_thr,txt_lower_thr
    
    ! Initiate threshold check
    call InitCheckResult(CheckResult)
    
    IF (value .eq. missing_indicator_IntAus) THEN

       ! a missing value should not be further processed, so set the flag
       CheckResult%CheckOK = .false.

       ! this return is just to suppress the logmsg call below
       if (present(AllowMissing)) then
          if (AllowMissing) return
       end if

       ! remark: missing indicators are not used at the moment for most
       ! elements of the L1B file. For the few exceptions, the optional
       ! AllowMissing switch should be passed on.
       ! For elements that are not supposed to use a missing indicator
       ! print the next warning, and set the CheckOK flag to false
       IF (.not. Silent) THEN
          call logmsg(log_warn,"Warning in "//trim(screening_type)//": "//&
               trim(string_param)//" is missing! "//&
               "threshold not applied")
       END IF
    ELSE
       !
       IF (value .gt. upper_thr) THEN
          IF (.not. Silent) THEN
             call SetIntAus(value,    txt_value,    CheckResult%error_flag)
             IF (CheckResult%error_flag .ne. no_error) return
             call SetIntAus(upper_thr,txt_upper_thr,CheckResult%error_flag)
             IF (CheckResult%error_flag .ne. no_error) return
             call logmsg(log_warn,"Warning in "//trim(screening_type)//": "//&
                  "Threshold failed for "//&
                  trim(string_param)//": val= "//trim(txt_value)//&
                  " upper threshold= "//trim(txt_upper_thr))
          END IF
          CheckResult%CheckOK = .false.
       ENDIF
       
       IF (value .lt. lower_thr) THEN
          IF (.not. Silent) THEN
             call SetIntAus(value,    txt_value,    CheckResult%error_flag)
             IF (CheckResult%error_flag .ne. no_error) return
             call SetIntAus(lower_thr,txt_lower_thr,CheckResult%error_flag)
             IF (CheckResult%error_flag .ne. no_error) return
             call logmsg(log_warn,"Warning in "//trim(screening_type)//": "//&
                  "Threshold failed for "//&
                  trim(string_param)//": val= "//trim(txt_value)//&
                  " lower threshold= "//trim(txt_lower_thr))
          END IF
          CheckResult%CheckOK = .false.
       ENDIF
    ENDIF ! value .eq. missing_indicator_IntAus

  end function ThresholdCheck_IntAus
  !  #]
  !-----------------------------
  function ThresholdCheck_IntAul(value,string_param,screening_type,&
                                upper_thr,lower_thr,&
                                AllowMissing) result(CheckResult)
    !
    !  #[
    !  Description:
    !          Check if parameter value is missing. If not check if the 
    !          value fits the lower and upper threshold limits.
    !          The function output is a struct CheckResult containing the
    !          boolean CheckOK, which is set to:
    !            -true if the value passes all checks and 
    !            -false if not all checks are passed.
    !          this struct also contains the usual error_flag
    !          to allow signalling a major problem after which the 
    !          program should be aborted
    
    ! interface
    integer(IntAul),        intent(in)  :: value          ! input
    character(len=*),       intent(in)  :: string_param   ! input
    character(len=*),       intent(in)  :: screening_type ! input
    integer(IntAul),        intent(in)  :: upper_thr      ! input
    integer(IntAul),        intent(in)  :: lower_thr      ! input
    type(CheckResultType)              :: CheckResult    ! output
    logical,     optional, intent(in)   :: AllowMissing   ! optional input    

    ! local variables
    character(maxlen_IntAul)     :: txt_value,txt_upper_thr,txt_lower_thr
    
    ! Initiate threshold check
    call InitCheckResult(CheckResult)
    
    IF (value .eq. missing_indicator_IntAul) THEN

       ! a missing value should not be further processed, so set the flag
       CheckResult%CheckOK = .false.

       ! this return is just to suppress the logmsg call below
       if (present(AllowMissing)) then
          if (AllowMissing) return
       end if

       ! remark: missing indicators are not used at the moment for most
       ! elements of the L1B file. For the few exceptions, the optional
       ! AllowMissing switch should be passed on.
       ! For elements that are not supposed to use a missing indicator
       ! print the next warning, and set the CheckOK flag to false
       IF (.not. Silent) THEN
          call logmsg(log_warn,"Warning in "//trim(screening_type)//": "//&
               trim(string_param)//" is missing! "//&
               "threshold not applied")
       END IF
    ELSE
       !
       IF (value .gt. upper_thr) THEN
          IF (.not. Silent) THEN
             call SetIntAul(value,    txt_value,    CheckResult%error_flag)
             IF (CheckResult%error_flag .ne. no_error) return
             call SetIntAul(upper_thr,txt_upper_thr,CheckResult%error_flag)
             IF (CheckResult%error_flag .ne. no_error) return
             call logmsg(log_warn,"Warning in "//trim(screening_type)//": "//&
                  "Threshold failed for "//&
                  trim(string_param)//": val= "//trim(txt_value)//&
                  " upper threshold= "//trim(txt_upper_thr))
          END IF
          CheckResult%CheckOK = .false.
       ENDIF
       
       IF (value .lt. lower_thr) THEN
          IF (.not. Silent) THEN
             call SetIntAul(value,    txt_value,    CheckResult%error_flag)
             IF (CheckResult%error_flag .ne. no_error) return
             call SetIntAul(lower_thr,txt_lower_thr,CheckResult%error_flag)
             IF (CheckResult%error_flag .ne. no_error) return
             call logmsg(log_warn,"Warning in "//trim(screening_type)//": "//&
                  "Threshold failed for "//&
                  trim(string_param)//": val= "//trim(txt_value)//&
                  " lower threshold= "//trim(txt_lower_thr))
          END IF
          CheckResult%CheckOK = .false.
       ENDIF
    ENDIF ! value .eq. missing_indicator_IntAus

  end function ThresholdCheck_IntAul  
    !  #]
  function ThresholdCheck_FAdoxy(value,string_param,screening_type,&
                                 upper_thr,lower_thr,&
                                 AllowMissing)  result(CheckResult)
    !
    !  #[
    !  Description:
    !          Check if parameter value is missing. If not check if the 
    !          value fits the lower and upper threshold limits.
    !          The function output is a struct CheckResult containing the
    !          boolean CheckOK, which is set to:
    !            -true if the value passes all checks and 
    !            -false if not all checks are passed.
    !          this struct also contains the usual error_flag
    !          to allow signalling a major problem after which the 
    !          program should be aborted
    !
    
    ! interface
    real(FAdoxy),          intent(in) :: value          ! input
    character(len=*),      intent(in) :: string_param   ! input
    character(len=*),      intent(in) :: screening_type ! input
    real(FAdoxy),          intent(in) :: upper_thr      ! input
    real(FAdoxy),          intent(in) :: lower_thr      ! input
    type(CheckResultType)             :: CheckResult    ! output
    logical,     optional, intent(in) :: AllowMissing   ! optional input
    
    ! local variables
    character(len=50)           :: txt_value,txt_upper_thr,txt_lower_thr
    
    ! Initiate threshold check
    call InitCheckResult(CheckResult)

    IF (missing_real(value)) THEN

       ! a missing value should not be further processed, so set the flag
       CheckResult%CheckOK = .false.

       ! this return is just to suppress the logmsg call below
       if (present(AllowMissing)) then
          if (AllowMissing) return
       end if

       ! remark: missing indicators are not used at the moment for most
       ! elements of the L1B file. For the few exceptions, the optional
       ! AllowMissing switch should be passed on.
       ! For elements that are not supposed to use a missing indicator
       ! print the next warning, and set the CheckOK flag to false
       IF (.not.Silent) THEN
          call logmsg(log_warn,"Warning in "//trim(screening_type)//": "//&
               trim(string_param)//" is missing! "//&
               "threshold not applied")
       END IF
    ELSE
       !
       IF (value .gt. upper_thr) THEN
          IF (.not.Silent) THEN
             call SetFAdoFull_or_Missing(value,    txt_value,    CheckResult%error_flag)
             IF (CheckResult%error_flag .ne. no_error) return
             call SetFAdoFull_or_Missing(upper_thr,txt_upper_thr,CheckResult%error_flag)
             IF (CheckResult%error_flag .ne. no_error) return
             call logmsg(log_warn,"Warning in "//trim(screening_type)//": "//&
                  "Threshold failed for "//&
                  trim(string_param)//": val= "//trim(txt_value)//&
                  " upper threshold= "//trim(txt_upper_thr),realacc_on=.true.)
          END IF
          CheckResult%CheckOK = .false.
       ENDIF
       
       IF (value .lt. lower_thr) THEN
          IF (.not.Silent) THEN
             call SetFAdoFull_or_Missing(value,    txt_value,    CheckResult%error_flag)
             IF (CheckResult%error_flag .ne. no_error) return
             call SetFAdoFull_or_Missing(lower_thr,txt_lower_thr,CheckResult%error_flag)
             IF (CheckResult%error_flag .ne. no_error) return
             call logmsg(log_warn,"Warning in "//trim(screening_type)//": "//&
                  "Threshold failed for "//&
                  trim(string_param)//": val= "//trim(txt_value)//&
                  " lower threshold= "//trim(txt_lower_thr),realacc_on=.true.)
          END IF
          CheckResult%CheckOK = .false.
       ENDIF
    ENDIF ! value .eq. missing_indicator_FAdoxy

  end function ThresholdCheck_FAdoxy
    !  #]
  !-----------------------------
end module screening_checks
