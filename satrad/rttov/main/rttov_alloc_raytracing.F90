! Description:
!> @file
!!   Allocate/deallocate internal raytracing structure.
!
!> @brief
!!   Allocate/deallocate internal raytracing structure.
!!
!! @details
!!   The raytracing structure contains information related to the
!!   calculation of the local angles of the radiation path through
!!   the atmosphere.
!!
!! @param[out]    err            status on exit
!! @param[in]     nprofiles      number of profiles
!! @param[in]     addsolar       flag indicating whether solar simulations are being performed
!! @param[in,out] raytracings    raytracing structure
!! @param[in]     nlevels        number of nlevels in input profiles
!! @param[in]     asw            1_jpim => allocate; 0_jpim => deallocate
!! @param[in]     init           set .TRUE. to initialise newly allocated structures, optional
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
!    Copyright 2015, EUMETSAT, All Rights Reserved.
!
SUBROUTINE rttov_alloc_raytracing( &
              err,          &
              nprofiles,    &
              addsolar,     &
              raytracings,  &
              nlevels,      &
              asw,          &
              init)

!INTF_OFF
#include "throw.h"
!INTF_ON

  USE rttov_types, ONLY : rttov_raytracing
  USE parkind1, ONLY : jpim, jplm
  IMPLICIT NONE

  INTEGER(KIND=jpim),     INTENT(OUT)          :: err
  INTEGER(KIND=jpim),     INTENT(IN)           :: nprofiles
  LOGICAL(KIND=jplm),     INTENT(IN)           :: addsolar
  INTEGER(KIND=jpim),     INTENT(IN)           :: nlevels
  TYPE(rttov_raytracing), INTENT(INOUT)        :: raytracings
  INTEGER(KIND=jpim),     INTENT(IN)           :: asw         ! 1=allocate, 0=deallocate
  LOGICAL(KIND=jplm),     INTENT(IN), OPTIONAL :: init
!INTF_END
#include "rttov_errorreport.intfb.h"
#include "rttov_init_raytracing.intfb.h"

  INTEGER(KIND=jpim) :: nlayers
  LOGICAL(KIND=jplm) :: init1
!- End of header --------------------------------------------------------

  TRY
  nlayers = nlevels - 1
  init1   = .FALSE.
  IF (PRESENT(init)) init1 = init

  IF (asw == 1) THEN
    ALLOCATE (                                                                                  &
      & raytracings%HGPL(nlevels, nprofiles), raytracings%DMAIR(nlevels, nprofiles),            &
      & raytracings%R(nlevels, nprofiles), raytracings%REFRACTIVITY(nlevels, nprofiles),        &
      & raytracings%R_R(nlevels, nprofiles), raytracings%Z_R(nlayers, nprofiles),               &
      & raytracings%RATOESAT(nlayers, nprofiles), raytracings%ZASAT(nlayers, nprofiles),        &
      & raytracings%INT(nlevels, nprofiles), raytracings%ZTEMP(nlevels, nprofiles),             &
      & raytracings%PPW(nlevels, nprofiles), raytracings%DISPCO2(nlevels, nprofiles),           &
      & raytracings%PATHSAT(nlayers, nprofiles), raytracings%PATHSAT_rsqrt(nlayers, nprofiles), &
      & raytracings%PATHSAT_sqrt(nlayers, nprofiles), raytracings%LTICK(nlayers, nprofiles),    &
      & raytracings%CO2_CM(nprofiles), STAT = err)
    THROWM(err .NE. 0,"Allocation of raytracing failed")

    IF (addsolar) THEN
      ALLOCATE (                                    &
        & raytracings%RATOESUN(nlayers, nprofiles), &
        & raytracings%ZASUN(nlayers, nprofiles),    &
        & raytracings%PATHSUN(nlayers, nprofiles),  &
        & raytracings%PATHEFF(nlayers, nprofiles), STAT = err)
      THROWM(err .NE. 0,"Allocation of solar raytracing failed")
    ENDIF

    IF (init1) CALL rttov_init_raytracing(addsolar, raytracings)
  ENDIF

  IF (asw == 0) THEN
    DEALLOCATE (                                        &
      & raytracings%HGPL, raytracings%DMAIR,            &
      & raytracings%R, raytracings%REFRACTIVITY,        &
      & raytracings%R_R, raytracings%Z_R,               &
      & raytracings%RATOESAT, raytracings%ZASAT,        &
      & raytracings%INT, raytracings%ZTEMP,             &
      & raytracings%PPW, raytracings%DISPCO2,           &
      & raytracings%PATHSAT, raytracings%PATHSAT_rsqrt, &
      & raytracings%PATHSAT_sqrt, raytracings%LTICK,    &
      & raytracings%CO2_CM,  STAT = err)
    THROWM(err .NE. 0,"Deallocation of raytracing failed")

    IF (addsolar) THEN
      DEALLOCATE (              &
        & raytracings%RATOESUN, &
        & raytracings%ZASUN,    &
        & raytracings%PATHSUN,  &
        & raytracings%PATHEFF, STAT = err)
      THROWM(err .NE. 0,"Deallocation of solar raytracing failed")
    ENDIF

    NULLIFY (raytracings%HGPL)
    NULLIFY (raytracings%DMAIR)
    NULLIFY (raytracings%R)
    NULLIFY (raytracings%REFRACTIVITY)
    NULLIFY (raytracings%R_R)
    NULLIFY (raytracings%Z_R)
    NULLIFY (raytracings%RATOESUN)
    NULLIFY (raytracings%RATOESAT)
    NULLIFY (raytracings%ZASUN)
    NULLIFY (raytracings%ZASAT)
    NULLIFY (raytracings%INT)
    NULLIFY (raytracings%ZTEMP)
    NULLIFY (raytracings%PPW)
    NULLIFY (raytracings%DISPCO2)
    NULLIFY (raytracings%PATHSAT)
    NULLIFY (raytracings%PATHSAT_SQRT)
    NULLIFY (raytracings%PATHSAT_RSQRT)
    NULLIFY (raytracings%PATHSUN)
    NULLIFY (raytracings%PATHEFF)
    NULLIFY (raytracings%LTICK)
    NULLIFY (raytracings%CO2_CM)
  ENDIF
  CATCH
END SUBROUTINE rttov_alloc_raytracing
