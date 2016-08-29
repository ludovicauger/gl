SUBROUTINE rttov_make_radiance_inc( &
            & coef,         &
            & radiance_inc, &
            & channels,     &
            & nchannels,    &
            & opts)
! Description:
!   Computes a sensible radiance variation, either
!   in brightness temperature or in radiance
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
!    Copyright 2010, EUMETSAT, All Rights Reserved.
!
! Method:
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
!
!
! Code Description:
!   Language:           Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
  USE parkind1, ONLY : jpim
  USE rttov_types, ONLY : rttov_coef, radiance_type, rttov_options
!INTF_OFF
  USE parkind1, ONLY : jprb
!INTF_ON
  IMPLICIT NONE
  TYPE(rttov_coef   ), INTENT(IN)    :: coef
  TYPE(radiance_type), INTENT(INOUT) :: radiance_inc
  INTEGER(KIND=jpim) , INTENT(IN)    :: nchannels
  INTEGER(KIND=jpim) , INTENT(IN)    :: channels(nchannels)
  TYPE(rttov_options), INTENT(IN)    :: opts
!INTF_END
  INTEGER(KIND=jpim) :: ichan

  IF (opts%rt_all%switchrad) radiance_inc%bt = .1_jprb

  DO ichan = 1, nchannels
    IF (coef%ss_val_chn(channels(ichan)) < 2) THEN
      radiance_inc%total(ichan) = .1_jprb * dbdt(coef%ff_cwn(channels(ichan)), 280._jprb)
    ELSE
      radiance_inc%total(ichan) = .1_jprb
    ENDIF
  ENDDO

CONTAINS
  REAL(KIND=jprb) FUNCTION dbdt(nu, t)
    REAL(KIND=jprb), INTENT(IN) :: nu                     ! wavenumber cm-1
    REAL(KIND=jprb), INTENT(IN) :: t                      ! temperature K
    REAL(KIND=jprb), PARAMETER  :: c1 = .000011910659_jprb
    REAL(KIND=jprb), PARAMETER  :: c2 = 1.438833_jprb
    REAL(KIND=jprb) :: c1_nu3, c2_nu
    REAL(KIND=jprb) :: b
    c1_nu3 = c1 * nu ** 3
    c2_nu  = c2 * nu
    b = c1_nu3 / (exp(c2_nu / t) - 1)
    dbdt   = (c2_nu * b * (c1_nu3 + b)) / (c1_nu3 * t ** 2)
  END FUNCTION dbdt
END SUBROUTINE 
