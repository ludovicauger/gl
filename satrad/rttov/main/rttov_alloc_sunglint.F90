! Description:
!> @file
!!   Allocate/deallocate internal sunglint structure.
!
!> @brief
!!   Allocate/deallocate internal sunglint structure.
!!
!! @details
!!   The sunglint structure contains information related to the
!!   internal sea surface BRDF model. Not all members of the
!!   need to be allocated for the TL/AD/K structures hence the
!!   optional direct argument.
!!
!! @param[out]    err            status on exit
!! @param[in,out] sunglint       sunglint structure
!! @param[in]     nprofiles      number of profiles
!! @param[in]     nomega         size of the wave spectrum array
!! @param[in]     asw            1_jpim => allocate; 0_jpim => deallocate
!! @param[in]     init           set .TRUE. to initialise newly allocated structures, optional
!! @param[in]     direct         flag indicating whether this is the direct model structure, optional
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
!    Copyright 2016, EUMETSAT, All Rights Reserved.
!
SUBROUTINE rttov_alloc_sunglint( &
              err,       &
              sunglint,  &
              nprofiles, &
              nomega,    &
              asw,       &
              init,      &
              direct)
!INTF_OFF
#include "throw.h"
!INTF_ON
  USE parkind1, ONLY : jpim, jplm
  USE rttov_types, ONLY : rttov_sunglint
  INTEGER(KIND=jpim),   INTENT(INOUT)        :: err
  TYPE(rttov_sunglint), INTENT(INOUT)        :: sunglint
  INTEGER(KIND=jpim),   INTENT(IN)           :: nprofiles
  INTEGER(KIND=jpim),   INTENT(IN)           :: nomega
  INTEGER(KIND=jpim),   INTENT(IN)           :: asw
  LOGICAL(KIND=jplm),   INTENT(IN), OPTIONAL :: init
  LOGICAL(KIND=jplm),   INTENT(IN), OPTIONAL :: direct
!INTF_END
#include "rttov_errorreport.intfb.h"
#include "rttov_init_sunglint.intfb.h"

  LOGICAL(KIND=jplm) :: init1, direct1

  TRY

  init1 = .FALSE.
  IF (PRESENT(init)) init1 = init
  direct1 = .FALSE.
  IF (PRESENT(direct)) direct1 = direct
  IF (asw == 1) THEN
    NULLIFY (sunglint%s, sunglint%beta, sunglint%psi)
    ALLOCATE (sunglint%s(nprofiles), STAT = err)
    THROWM(err.NE.0,"Allocation of sunglint failed")
    IF (direct1) THEN
      ALLOCATE (sunglint%beta(nomega, nprofiles), sunglint%psi(nomega, nprofiles), STAT = err)
      THROWM(err.NE.0,"Allocation of sunglint failed")
    ENDIF
    IF (init1) CALL rttov_init_sunglint(sunglint)
  ENDIF
  IF (asw == 0) THEN
    IF (ASSOCIATED(sunglint%s)) DEALLOCATE (sunglint%s, STAT = err)
    THROWM(err.NE.0,"Deallocation of sunglint%s failed")
    IF (ASSOCIATED(sunglint%beta)) DEALLOCATE (sunglint%beta, STAT = err)
    THROWM(err.NE.0,"Deallocation of sunglint%beta failed")
    IF (ASSOCIATED(sunglint%psi)) DEALLOCATE (sunglint%psi, STAT = err)
    THROWM(err.NE.0,"Deallocation of sunglint%psi failed")
    NULLIFY (sunglint%s, sunglint%beta, sunglint%psi)
  ENDIF

  CATCH

END SUBROUTINE 
