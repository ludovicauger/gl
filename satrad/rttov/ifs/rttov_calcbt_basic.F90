!
SUBROUTINE rttov_calcbt_basic(chanprof, coeffs, rad, tb)
! Description:
! To convert an array of radiances in many channels
! to equivalent black body brightness temperatures.
! Planck function is applied with a "central wave number"
! Temperature is corrected by "band corrections" coefficients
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
! Method: Uses band correction coefficients for each channel
!         read in from RT coefficient file.
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
! 2     08-Mar-2011  N Bormann: RTTOV-10
! 3     28-Feb-2017  C Lupu: RTTOV 12.1 updates
!
! Code Description:
!   Language:           Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
!
! Declarations:
! Modules used:
! Imported Type Definitions:
  USE rttov_types, ONLY : rttov_chanprof, rttov_coef, rttov_radiance
!INTF_OFF
  USE rttov_const, ONLY : sensor_id_po
  USE YOMANCS, ONLY : RMDI
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE parkind1, ONLY : jpim
!INTF_ON
  USE parkind1, ONLY : jprb
  IMPLICIT NONE
!subroutine arguments:
  TYPE(rttov_chanprof), INTENT(IN)    :: chanprof(:)! Array of channel indices.
  TYPE(rttov_coef    ), INTENT(IN)    :: coeffs     ! Coefficients
  REAL(KIND=jprb)                     :: rad(:)
  REAL(KIND=jprb)                     :: tb(:)
  
!INTF_END
! radiances are expressed in mw/cm-1/ster/sq.m
! and temperatures in Kelvin
!local variables:
  REAL   (KIND=jprb) :: tstore
  INTEGER(KIND=jpim) :: nchannels    ! Number of radiances computed (channels used * profiles)
  INTEGER(KIND=jpim) :: chan, i
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
!- End of header ------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_CALCBT_BASIC',0,ZHOOK_HANDLE)
  nchannels = size(chanprof)
  DO i = 1, nchannels
    If ( rad(i) /= RMDI .AND. rad(i) > 0.0_JPRB ) Then
      chan    = chanprof(i)%chan
      tstore  = coeffs%planck2(chan) / Log(1 + coeffs%planck1(chan) / rad(i))
      tb(i)   = (tstore - coeffs%ff_bco(chan)) / coeffs%ff_bcs(chan)
    ELSE
      tb(i) = RMDI
    ENDIF
  ENDDO
  IF (LHOOK) CALL DR_HOOK('RTTOV_CALCBT_BASIC',1,ZHOOK_HANDLE)
END SUBROUTINE rttov_calcbt_basic
