!
SUBROUTINE rttov_setgeometry_tl( &
            & opts,          &
            & profiles,      &
            & profiles_tl,   &
            & aux,           &
            & coef,          &
            & angles,        &
            & raytracing,    &
            & raytracing_tl)
! Description:
! compute all profile related viewing geometry
! The only profile input value is profile%zenangle (zenith angle)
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
! Method:
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
!  1.0       01/06/2005  New code. Marco Matricardi (ECMWF).
!  1.1       30/11/2005  Changed raytracing+profiles to inout (R Saunders)
!  1.2       14/10/2010  Remove rt8_mode (J Hocking)
!
! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
!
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
  USE rttov_types, ONLY :  &
       & rttov_coef,      &
       & profile_Type,    &
       & profile_aux,     &
       & geometry_Type,   &
       & raytracing_type, &
       & rttov_options
!INTF_OFF
  USE yomhook, ONLY : LHOOK, DR_HOOK
  USE parkind1, ONLY : jpim, jprb
  USE parkind1, ONLY : JPRB
!INTF_ON
  IMPLICIT NONE
!subroutine arguments:
  TYPE(rttov_options  ), INTENT(IN)    :: opts
  TYPE(profile_Type   ), INTENT(IN)    :: profiles   (:)             ! profile
  TYPE(profile_Type   ), INTENT(INOUT) :: profiles_tl(size(profiles))
  TYPE(rttov_coef     ), INTENT(IN)    :: coef                       ! coefficient
  TYPE(profile_aux    ), INTENT(IN)    :: aux
  TYPE(geometry_Type  ), INTENT(IN)    :: angles(size(profiles))     ! angles
  TYPE(raytracing_type), INTENT(IN)    :: raytracing
  TYPE(raytracing_type), INTENT(INOUT) :: raytracing_tl
!INTF_END
#include "rttov_locpat_tl.intfb.h"
!local arguments
  INTEGER(KIND=jpim) :: i           ! loop index
  INTEGER(KIND=jpim) :: nprofiles   ! Number of profiles
  REAL   (KIND=JPRB) :: ZHOOK_HANDLE
  IF (LHOOK) CALL DR_HOOK('RTTOV_SETGEOMETRY_TL', 0_jpim, ZHOOK_HANDLE)
  nprofiles = size(profiles)
  CALL RTTOV_LOCPAT_TL( &
        & OPTS,          &
        & PROFILES,      &
        & PROFILES_TL,   &
        & AUX,           &
        & COEF,          &
        & ANGLES,        &
        & RAYTRACING,    &
        & RAYTRACING_TL)
  IF (LHOOK) CALL DR_HOOK('RTTOV_SETGEOMETRY_TL', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE rttov_setgeometry_tl
