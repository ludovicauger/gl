Subroutine rttov_dealloc_allcoef ( nsat )

  ! Description:
  ! de-allocation of a coefficients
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
  !  1.0       10/11/2004  New F90 code (J Hague)
  !  2.0       08/03/2011  RTTOV-10 (N Bormann)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Parameters:
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use mod_cparam, Only : coef
  Use parkind1, Only : jpim     ,jprb
  Implicit None

#include "rttov_dealloc_coefs.intfb.h"

  ! subroutine arguments
  ! scalar arguments with intent(in):
  Integer(Kind=jpim)           , Intent (in)   :: nsat


  ! Local Arrays and Scalars:
  Integer(Kind=jpim) :: isat, err
  REAL(KIND=JPRB)    :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('RTTOV_DEALLOC_ALLCOEF',0,ZHOOK_HANDLE)

  Do isat=1,nsat
    call rttov_dealloc_coefs( err, coef(isat))
  End do

  IF (LHOOK) CALL DR_HOOK('RTTOV_DEALLOC_ALLCOEF',1,ZHOOK_HANDLE)

  Return

End Subroutine rttov_dealloc_allcoef
