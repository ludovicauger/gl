!
SUBROUTINE rttov_alloc_predictor( &
            & ERR,         &
            & npredictors, &
            & predictors,  &
            & coef,        &
            & asw,         &
            & addsolar,    &
            & init)
! Description:
! allocation/deallocation of a profile structure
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
!    Copyright 2007, EUMETSAT, All Rights Reserved.
!
! Method:
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
!  1.0       01/12/2002  New F90 code
!  1.1       11/10/2007  Add addclouds, addaerosl, init logicals
!                        nullify unused pointers P.Marguinaud
! Code Description:
!   Language:           Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
!
! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
!
!
! Declarations:
! Modules used:
! Imported Parameters:
!INTF_OFF
#include "throw.h"
!INTF_ON
! Imported Type Definitions:
  USE rttov_types, ONLY : rttov_coef, predictors_Type
  USE parkind1, ONLY : jpim, jplm
  IMPLICIT NONE
! subroutine arguments
! scalar arguments with intent(out):
  INTEGER(KIND=jpim)   , INTENT(OUT)             :: ERR                  ! return code
  INTEGER(KIND=jpim)   , INTENT(IN)              :: npredictors
  TYPE(predictors_Type), INTENT(INOUT)           :: predictors
  TYPE(rttov_coef     ), INTENT(IN)              :: coef
  INTEGER(KIND=jpim)   , INTENT(IN)              :: asw                  ! 1=allocate, 0=deallocate
  LOGICAL(KIND=jplm)   , INTENT(IN)              :: addsolar
  LOGICAL(KIND=jplm)   , INTENT(IN)   , OPTIONAL :: init
!INTF_END
#include "rttov_errorreport.intfb.h"
#include "rttov_init_predictor.intfb.h"
! Local Arrays and Scalars:
  INTEGER(KIND=jpim) :: nlayers
  LOGICAL(KIND=jplm) :: init1
!- End of header --------------------------------------------------------
  TRY
  init1 = .FALSE.
  IF (Present(init)) init1 = init
  nlayers   = coef%nlayers
!  Allocate section
  IF (asw .EQ. 1) THEN
    NULLIFY (predictors%path1%mixedgas)
    NULLIFY (predictors%path1%watervapour)
    NULLIFY (predictors%path1%ozone)
    NULLIFY (predictors%path1%wvcont)
    NULLIFY (predictors%path1%co2)
    NULLIFY (predictors%path1%n2o)
    NULLIFY (predictors%path1%co)
    NULLIFY (predictors%path1%ch4)
    NULLIFY (predictors%path1%clw)
    NULLIFY (predictors%path1%pmc)
    NULLIFY (predictors%path2%mixedgas)
    NULLIFY (predictors%path2%watervapour)
    NULLIFY (predictors%path2%ozone)
    NULLIFY (predictors%path2%wvcont)
    NULLIFY (predictors%path2%co2)
    NULLIFY (predictors%path2%n2o)
    NULLIFY (predictors%path2%co)
    NULLIFY (predictors%path2%ch4)
    NULLIFY (predictors%path2%clw)
    NULLIFY (predictors%path2%pmc)
    predictors%nlevels = coef%nlevels
    predictors%nmixed  = coef%nmixed
    predictors%nwater  = coef%nwater
    predictors%nozone  = coef%nozone
    predictors%nwvcont = coef%nwvcont
    predictors%nco2    = coef%nco2
    predictors%nn2o    = coef%nn2o
    predictors%nco     = coef%nco
    predictors%nch4    = coef%nch4
    predictors%ncloud  = 0
    predictors%npmc    = coef%pmc_nvar
  ENDIF
  IF (asw .EQ. 1) THEN
    ALLOCATE (predictors%path1%mixedgas(coef%nmixed, nlayers, npredictors), STAT = ERR)
    THROWM( ERR .NE. 0 , "allocation of predictors%path1%mixedgas")
    ALLOCATE (predictors%path1%watervapour(coef%nwater, nlayers, npredictors), STAT = ERR)
    THROWM( ERR .NE. 0 , "allocation of predictors%path1%watervapour")
    ALLOCATE (predictors%path1%clw(nlayers, npredictors), STAT = ERR)
    THROWM( ERR .NE. 0 , "allocation of predictors%path1%clw")
    IF (coef%nozone > 0) THEN
      ALLOCATE (predictors%path1%ozone(coef%nozone, nlayers, npredictors), STAT = ERR)
      THROWM( ERR .NE. 0 , "allocation of predictors%path1%ozone")
    ENDIF
    IF (coef%nwvcont > 0) THEN
      ALLOCATE (predictors%path1%wvcont(coef%nwvcont, nlayers, npredictors), STAT = ERR)
      THROWM( ERR .NE. 0 , "allocation of predictors%path1%wvcont")
    ENDIF
    IF (coef%nco2 > 0) THEN
      ALLOCATE (predictors%path1%co2(coef%nco2, nlayers, npredictors), STAT = ERR)
      THROWM( ERR .NE. 0 , "allocation of predictors%path1%co2")
    ENDIF
    IF (coef%nn2o > 0) THEN
      ALLOCATE (predictors%path1%n2o(coef%nn2o, nlayers, npredictors), STAT = ERR)
      THROWM( ERR .NE. 0 , "allocation of predictors%path1%n2o")
    ENDIF
    IF (coef%nco > 0) THEN
      ALLOCATE (predictors%path1%co(coef%nco, nlayers, npredictors), STAT = ERR)
      THROWM( ERR .NE. 0 , "allocation of predictors%path1%co")
    ENDIF
    IF (coef%nch4 > 0) THEN
      ALLOCATE (predictors%path1%ch4(coef%nch4, nlayers, npredictors), STAT = ERR)
      THROWM( ERR .NE. 0 , "allocation of predictors%path1%ch4")
    ENDIF
    IF (coef%pmc_shift) THEN
      ALLOCATE (predictors%path1%pmc(coef%pmc_nvar, nlayers+1, npredictors, coef%fmv_chn), STAT = ERR)
      THROWM( ERR .NE. 0 , "allocation of predictors%path1%pmc")
    ENDIF
    IF (addsolar) THEN
      ALLOCATE (predictors%path2%mixedgas(coef%nmixed, nlayers, npredictors), STAT = ERR)
      THROWM( ERR .NE. 0 , "allocation of predictors%path2%mixedgas")
      ALLOCATE (predictors%path2%watervapour(coef%nwater, nlayers, npredictors), STAT = ERR)
      THROWM( ERR .NE. 0 , "allocation of predictors%path2%watervapour")
      IF (coef%nozone > 0) THEN
        ALLOCATE (predictors%path2%ozone(coef%nozone, nlayers, npredictors), STAT = ERR)
        THROWM( ERR .NE. 0 , "allocation of predictors%path2%ozone")
      ENDIF
      IF (coef%nwvcont > 0) THEN
        ALLOCATE (predictors%path2%wvcont(coef%nwvcont, nlayers, npredictors), STAT = ERR)
        THROWM( ERR .NE. 0 , "allocation of predictors%path2%wvcont")
      ENDIF
      IF (coef%nco2 > 0) THEN
        ALLOCATE (predictors%path2%co2(coef%nco2, nlayers, npredictors), STAT = ERR)
        THROWM( ERR .NE. 0 , "allocation of predictors%path2%co2")
      ENDIF
      IF (coef%nn2o > 0) THEN
        ALLOCATE (predictors%path2%n2o(coef%nn2o, nlayers, npredictors), STAT = ERR)
        THROWM( ERR .NE. 0 , "allocation of predictors%path2%n2o")
      ENDIF
      IF (coef%nco > 0) THEN
        ALLOCATE (predictors%path2%co(coef%nco, nlayers, npredictors), STAT = ERR)
        THROWM( ERR .NE. 0 , "allocation of predictors%path2%co")
      ENDIF
      IF (coef%nch4 > 0) THEN
        ALLOCATE (predictors%path2%ch4(coef%nch4, nlayers, npredictors), STAT = ERR)
        THROWM( ERR .NE. 0 , "allocation of predictors%path2%ch4")
      ENDIF
    ENDIF
  ENDIF
  IF (asw .EQ. 0) THEN
    DEALLOCATE (predictors%path1%mixedgas, STAT = ERR)
    THROWM( ERR .NE. 0 , "deallocation of predictors%path1%mixedgas")
    DEALLOCATE (predictors%path1%watervapour, STAT = ERR)
    THROWM( ERR .NE. 0 , "deallocation of predictors%path1%watervapour")
    DEALLOCATE (predictors%path1%clw, STAT = ERR)
    THROWM( ERR .NE. 0 , "deallocation of predictors%path1%clw")
    IF (coef%nozone > 0) THEN
      DEALLOCATE (predictors%path1%ozone, STAT = ERR)
      THROWM( ERR .NE. 0 , "deallocation of predictors%path1%ozone")
    ENDIF
    IF (coef%nwvcont > 0) THEN
      DEALLOCATE (predictors%path1%wvcont, STAT = ERR)
      THROWM( ERR .NE. 0 , "deallocation of predictors%path1%wvcont")
    ENDIF
    IF (coef%nco2 > 0) THEN
      DEALLOCATE (predictors%path1%co2, STAT = ERR)
      THROWM( ERR .NE. 0 , "deallocation of predictors%path1%co2")
    ENDIF
    IF (coef%nn2o > 0) THEN
      DEALLOCATE (predictors%path1%n2o, STAT = ERR)
      THROWM( ERR .NE. 0 , "deallocation of predictors%path1%n2o")
    ENDIF
    IF (coef%nco > 0) THEN
      DEALLOCATE (predictors%path1%co, STAT = ERR)
      THROWM( ERR .NE. 0 , "deallocation of predictors%path1%co")
    ENDIF
    IF (coef%nch4 > 0) THEN
      DEALLOCATE (predictors%path1%ch4, STAT = ERR)
      THROWM( ERR .NE. 0 , "deallocation of predictors%path1%ch4")
    ENDIF
    IF (coef%pmc_shift) THEN
      DEALLOCATE (predictors%path1%pmc, STAT = ERR)
      THROWM( ERR .NE. 0 , "deallocation of predictors%path1%pmc")
    ENDIF
    IF (addsolar) THEN
      DEALLOCATE (predictors%path2%mixedgas, STAT = ERR)
      THROWM( ERR .NE. 0 , "deallocation of predictors%path2%mixedgas")
      DEALLOCATE (predictors%path2%watervapour, STAT = ERR)
      THROWM( ERR .NE. 0 , "deallocation of predictors%path2%watervapour")
      IF (coef%nozone > 0) THEN
        DEALLOCATE (predictors%path2%ozone, STAT = ERR)
        THROWM( ERR .NE. 0 , "deallocation of predictors%path2%ozone")
      ENDIF
      IF (coef%nwvcont > 0) THEN
        DEALLOCATE (predictors%path2%wvcont, STAT = ERR)
        THROWM( ERR .NE. 0 , "deallocation of predictors%path2%wvcont")
      ENDIF
      IF (coef%nco2 > 0) THEN
        DEALLOCATE (predictors%path2%co2, STAT = ERR)
        THROWM( ERR .NE. 0 , "deallocation of predictors%path2%co2")
      ENDIF
      IF (coef%nn2o > 0) THEN
        DEALLOCATE (predictors%path2%n2o, STAT = ERR)
        THROWM( ERR .NE. 0 , "deallocation of predictors%path2%n2o")
      ENDIF
      IF (coef%nco > 0) THEN
        DEALLOCATE (predictors%path2%co, STAT = ERR)
        THROWM( ERR .NE. 0 , "deallocation of predictors%path2%co")
      ENDIF
      IF (coef%nch4 > 0) THEN
        DEALLOCATE (predictors%path2%ch4, STAT = ERR)
        THROWM( ERR .NE. 0 , "deallocation of predictors%path2%ch4")
      ENDIF
    ENDIF
  ENDIF
  IF (init1 .AND. (asw .EQ. 1)) THEN
    CALL rttov_init_predictor(addsolar,predictors)
  ENDIF
  IF (asw .EQ. 0) THEN
    NULLIFY (predictors%path1%mixedgas)
    NULLIFY (predictors%path1%watervapour)
    NULLIFY (predictors%path1%ozone)
    NULLIFY (predictors%path1%wvcont)
    NULLIFY (predictors%path1%co2)
    NULLIFY (predictors%path1%n2o)
    NULLIFY (predictors%path1%co)
    NULLIFY (predictors%path1%ch4)
    NULLIFY (predictors%path1%clw)
    NULLIFY (predictors%path2%mixedgas)
    NULLIFY (predictors%path2%watervapour)
    NULLIFY (predictors%path2%ozone)
    NULLIFY (predictors%path2%wvcont)
    NULLIFY (predictors%path2%co2)
    NULLIFY (predictors%path2%n2o)
    NULLIFY (predictors%path2%co)
    NULLIFY (predictors%path2%ch4)
    NULLIFY (predictors%path2%clw)
  ENDIF
  CATCH
END SUBROUTINE rttov_alloc_predictor
