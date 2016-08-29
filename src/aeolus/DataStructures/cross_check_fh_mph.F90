module cross_check_fh_mph
  !  #[ Description
  !
  !     a module to do cross-checks between the FixedHeader and
  !     MainProductheader datastructures, since ESA wishes some of the
  !     datetime fields to be synchronised between them.
  !     (see the new requirement in AE-IPF-197)
  !
  ! Written by J. de Kloe (KNMI)
  !
  ! Modifications:
  !   08-Jul-2015  J. de Kloe   Initial version
  !
  !  #]
  !  #[ Modules used
  use ParKind1, only: ! For compatability with ECMWF-IFS build.
  use EE_CFI_Datatypes, only: DateTimeType, Convert_KVT_to_Num_DateTime, &
       Compare_DateTimes
  use FixedHeader, only: FH_type, Convert_FH_XML_to_Num_DateTime
  use MainProductHeader, only: MPH_type
  use Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,&
       log_error,CheckIfFatalErrorOccurred,GetFatalError
  use ErrorHandler, only: no_error
  use Numerics, only: r8_
  
  implicit none
  !  #]
contains
  !-----------------------
  subroutine cross_check_fh_mph_datetimes(FH, MPH, filename, error_flag)
    !  #[ check validity against sensing datetimes
    TYPE(FH_type),    intent(in)  :: FH
    TYPE(MPH_type),   intent(in)  :: MPH
    character(len=*), intent(in)  :: filename
    integer,          intent(out) :: error_flag

    ! local variables
    TYPE(DateTimeType) :: FH_Validity_Start
    TYPE(DateTimeType) :: FH_Validity_Stop
    TYPE(DateTimeType) :: MPH_Sensing_Start
    TYPE(DateTimeType) :: MPH_Sensing_Stop

    ! allow a delta of 1 second + rounding accuracy of 1 microsecond
    ! this is needed because fixed header does not store the microsecond
    ! part of the datetime, but just truncates the value
    real(r8_) :: delta = 1.000001_r8_
    
    error_flag = no_error

    ! FH xml format: 'UTC=2016-03-07T09:00:00'
    ! MPH kvt format: '07-MAR-2016 08:59:59.999999'
    ! so we cannot just compare the bare strings

    FH_Validity_Start = &
         Convert_FH_XML_to_Num_DateTime(FH%Validity_Period%Validity_Start, &
                                        'Validity_Start')
    if (CheckIfFatalErrorOccurred()) then
       error_flag = GetFatalError()
       return
    end if

    FH_Validity_Stop  = &
         Convert_FH_XML_to_Num_DateTime(FH%Validity_Period%Validity_Stop, &
                                        'Validity_Stop')
    if (CheckIfFatalErrorOccurred()) then
       error_flag = GetFatalError()
       return
    end if

    MPH_Sensing_Start = Convert_KVT_to_Num_DateTime(MPH%Sensing_Start)
    if (CheckIfFatalErrorOccurred()) then
       error_flag = GetFatalError()
       return
    end if

    MPH_Sensing_Stop  = Convert_KVT_to_Num_DateTime(MPH%Sensing_Stop)
    if (CheckIfFatalErrorOccurred()) then
       error_flag = GetFatalError()
       return
    end if
    
    if (.not. Compare_DateTimes(FH_Validity_Start,&
                                MPH_Sensing_Start,delta=delta)) then
       call logmsg(log_warn,"WARNING in cross_check_fh_mph_datetimes "//&
            "for file: "//trim(filename)//" ; "//&
            "FH%Validity_Period%Validity_Start = "//&
            trim(FH%Validity_Period%Validity_Start)//" differs from "//&
            "MPH%Sensing_Start = "//trim(MPH%Sensing_Start)//&
            " but ESA/PDGS requires them to be identical!")
    end if

    if (.not. Compare_DateTimes(FH_Validity_Stop,&
                                MPH_Sensing_Stop,delta=delta)) then
       call logmsg(log_warn,"WARNING in cross_check_fh_mph_datetimes "//&
            "for file: "//trim(filename)//" ; "//&
            "FH%Validity_Period%Validity_Stop = "//&
            trim(FH%Validity_Period%Validity_Stop)//" differs from "//&
            "MPH%Sensing_Stop = "//trim(MPH%Sensing_Stop)//&
            " but ESA/PDGS requires them to be identical!")
    end if
    
  end subroutine cross_check_fh_mph_datetimes
    !  #]
  !-----------------------
end module cross_check_fh_mph
