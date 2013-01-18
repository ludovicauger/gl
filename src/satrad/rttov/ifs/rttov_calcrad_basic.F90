!
SUBROUTINE rttov_calcrad_basic( &
            & chanprof,    &
            & coeffs,      &
            & tb,  &
            & rad)

! Description:
! To convert an array of atmospheric temperatures
!   to planck radiances in many channels
!
! Copyright:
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
! Method: Uses band correction factors to convert T to radiance
!         which have been precomputed for each channel and are read from
!         the RT coefficient file.
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
! 2     08-Mar-2011  N Bormann: RTTOV-10
!
! Code Description:
!   Language:           Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
!
! Declarations:
! Modules used:
! Imported Parameters:
! Imported Type Definitions:
  USE rttov_types, ONLY : rttov_chanprof, rttov_coef
  USE parkind1, ONLY : jprb
  USE PARKIND1, ONLY : JPRB
!INTF_OFF
  USE parkind1, ONLY : jpim
  USE YOMANCS, ONLY : RMDI
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
!INTF_ON
  IMPLICIT NONE
!subroutine arguments:
  TYPE(rttov_coef    ), INTENT(IN)  :: coeffs                     ! coefficients (Planck)
  TYPE(rttov_chanprof), INTENT(IN)  :: chanprof(:)                ! Array of channel indices.
  REAL(KIND=jprb)     , INTENT(IN)  :: tb(size(chanprof)) 
  REAL(KIND=jprb)     , INTENT(OUT) :: rad(size(chanprof)) 
!INTF_END
! radiances are expressed in mw/cm-1/ster/sq.m
! and temperatures in Kelvin
!local variables:
  REAL   (KIND=jprb) :: t_effective                                       ! effective temperature
  INTEGER(KIND=jpim) :: chan     , i                                      ! loop indices
  INTEGER(KIND=jpim) :: nchannels                                         ! Number of radiances computed (channels used * profiles)
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
!- End of header ------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RTTOV_CALCRAD_BASIC',0,ZHOOK_HANDLE)
  nchannels = size(chanprof)
  Do i = 1, nchannels
     If ( tb(i) /= RMDI .And. tb(i) > 2._JPRB .And. tb(i) < 700._JPRB) Then
       chan = chanprof(i)%chan
       t_effective = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * tb(i)
       rad(i) = coeffs%planck1(chan) / &
           & ( Exp( coeffs%planck2(chan)/t_effective ) - 1.0_JPRB ) 
     Else
       rad(i) = RMDI
     EndIf
  End Do
IF (LHOOK) CALL DR_HOOK('RTTOV_CALCRAD_BASIC',1,ZHOOK_HANDLE)
END SUBROUTINE rttov_calcrad_basic
