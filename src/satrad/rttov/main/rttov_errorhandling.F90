!
Subroutine rttov_errorhandling (err_unit)
  ! Description:
  ! Handling of error messages.
  ! Error messages will be sent on the optional unit number errunit.
  !      Default is the value defined in the module for constants.
  !
  ! Copyright:
  !
  !    This software was developed within the context of
  !    the EUMETSAT Satellite Application Facility on
  !    Numerical Weather Prediction (NWP SAF), under the
  !    Cooperation Agreement dated 25 November 1998, between
  !    EUMETSAT and the Met Office, UK, by one or more partners
  !    within the NWP SAF. The partners in the NWP SAF are
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  !
  !    Copyright 2002, EUMETSAT, All Rights Reserved.
  !
  !
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version    Date       Comment
  !  1.0    10/03/2003   Original code (P Brunel)
  !  1.1    07/12/2007   add argument for control of checkinput warnings P.B.
  !
  ! Code Description:
  !   FORTRAN 90, following AAPP standards
  !
  ! Declarations
  !
  ! Global variables:
  ! Modules used:
  !

  Use parkind1, Only : jpim

!INTF_OFF
  Use rttov_const, Only : &
      default_err_unit
  
  Use rttov_global, Only : &
      err_init,&
      error_unit
!INTF_ON

  Implicit None
  !
  ! Subroutine arguments
  !   Scalar arguments with intent(in):
  Integer(Kind=jpim), Intent (in) :: err_unit       ! Logical error unit

!INTF_END

  !- End of header --------------------------------------------------------

  ! Definition of the error message logical unit
  ! default is taken from the module for constants
  If( err_unit >= 0 ) then
     error_unit = err_unit
  Else
     error_unit = default_err_unit
  EndIf

  ! Setup initialisation flag
  ! This flag is tested by the rttov_errorreport subroutine
  err_init = .true.

End Subroutine rttov_errorhandling
