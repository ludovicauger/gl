!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_ErrorReport (ErrStatus, ErrMessage, NameOfRoutine)
  ! Description:
  !   Write out fatal and warning error messages to unit 6.
  !   Execution is stopped in the event of a fatal error.
  !
  !
  ! Copyright:
  !
  !    This software is based on software developed within the context of 
  !    the EUMETSAT Satellite Application Facility on 
  !    Numerical Weather Prediction (NWP SAF), under the 
  !    Cooperation Agreement dated 25 November 1998, between 
  !    EUMETSAT and the Met Office, UK, by one or more partners 
  !    within the NWP SAF. The partners in the NWP SAF are 
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  ! 
  !
  !
  ! History:
  ! Version  Date      Comment
  !
  !  1.0   04/10/2004  Original, adapted from rttov_errorreport (N. Bormann)
  !
  ! Code Description:
  !   FORTRAN 90, following AAPP standards
  !
  ! Declarations
  !
  ! Global variables:
  ! Modules used:
  !
  Use rtlimb_const, Only :  &
       ErrorStatus_text,    &
       NerrorStatus,        &
       verbose_message,     &
       err_init,            &
       error_unit


  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit None
#include "rtlimb_errorhandling.h"
  !
  ! Subroutine arguments
  !   Scalar arguments with intent(in):
  Integer(Kind=jpim), Intent (in) :: ErrStatus     ! +ve => fatal error, -ve => warning
  Character (len=*),  Intent (in) :: ErrMessage    ! ..to output
  Character (len=*),  Intent (in) :: NameOfRoutine ! ..calling this one

  Character (len=8) :: date
  Character (len=10):: time

  Real(Kind=jprb)   :: zhook_handle

  !- End of header --------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_ERRORREPORT',0,zhook_handle)

  Call DATE_AND_Time(date, time)

  ! If globlal variables not defined then use default values
  if( .not. err_init ) then
     call rtlimb_errorhandling ( -1, -1 )
  endif


  If ( ErrStatus >= 0 .And. ErrStatus <=nerrorstatus ) Then
     ! Display message only if allowed by verbose_message flag
     if( verbose_message (ErrStatus) ) then
        Write(Error_Unit,"(1X,a4,'/',a2,'/',a2,2x,2(a2,':'),a2,2x,a,a,a)") &
             & date(1:4), date(5:6), date(7:8), &
             & time(1:2), time(3:4), time(5:6), &
             & ErrorStatus_text(errstatus),&
             & " in module ",Trim(NameOfRoutine)
        Write(Error_Unit,"(5X,A)") Trim(ErrMessage)
     Endif
  Else
     ! This error level is different from predefined
     ! Output it anyway
     Write(Error_Unit,"(1X,a4,'/',a2,'/',a2,2x,2(a2,':'),a2,2x,i6,a,a)") &
          & date(1:4), date(5:6), date(7:8), &
          & time(1:2), time(3:4), time(5:6), &
          & errstatus                      ,&
          & " in module ",Trim(NameOfRoutine)
     Write(Error_Unit,"(5X,A)") Trim(ErrMessage)
  Endif

  If (lhook) Call dr_hook('RTLIMB_ERRORREPORT',1,zhook_handle)

  Return

End Subroutine rtlimb_ErrorReport
