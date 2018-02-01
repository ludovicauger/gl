!+ Parameters used in RTTOV-7 suite
!
MODULE MOD_CPARAM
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
  ! Description:
  ! Set up parameters that define the maximum dimension of some arrays
  !  used in the RTTOV suite.
  !
  ! Compatible with RTTOV9 library but only able to
  ! run with coefficients created on RTTOV7 43 pressure levels
  !
  ! Owner:
  ! SAF NWP
  !
  ! History:
  ! Version      Date        Comment
  ! 1            01/05/2000  Original code. .
  ! 2            21/08/2000  jpnssv increased from 1 to 6. Stephen English.
  ! 3            12/02/2001  fundamental constants added Roger Saunders
  ! 4            18/04/2001  new coefficient file Pascal Brunel
  ! 5            08/08/2001  updated to include AIRS Roger Saunders
  ! 6            20/09/2001  remove fileunit variable.  Andrew Collard.
  ! 7            01/12/2002  New F90 code with structures (P Brunel A Smith) 
  !                               add pointer on coefficient structure
  !
  ! Code description:
  ! Language:              Fortran 90.
  ! Software Standards:    "European Standards for Writing and Documenting
  !                              Exchangeable Fortran 90 code".
  !
  ! Imported Type Definitions:
  use rttov_types, only : &  ! for coefficient structure
    & rttov_coefs

  use mod_rttov_emis_atlas, only : rttov_emis_atlas_data

  Use parkind1, Only : jpim     ,jprb
  IMPLICIT NONE

  SAVE
  !----------------------------------------------------------------------
  ! Global parameters which users may want to edit to optimise
  ! for their application
  Integer(Kind=jpim), PARAMETER :: jpnsat = 60       ! Max no sensors to be used 

  type( rttov_coefs ), target :: coef(jpnsat)    ! combined coefficients 

  Real(Kind=jprb), parameter  :: default_ocean_salinity = 35.0_JPRB  ! in %o

  type( rttov_emis_atlas_data ) :: atlas_mw
  type( rttov_emis_atlas_data ) :: atlas_ir
  
 
  !-----End of header----------------------------------------------------


END MODULE MOD_CPARAM
