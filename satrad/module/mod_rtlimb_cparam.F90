!+ Parameters used in RTLIMB suite
!
MODULE MOD_RTLIMB_CPARAM
  !
  !    This software is based on software developed within the context of 
  !    the EUMETSAT Satellite Application Facility on 
  !    Numerical Weather Prediction (NWP SAF), under the 
  !    Cooperation Agreement dated 25 November 1998, between 
  !    EUMETSAT and the Met Office, UK, by one or more partners 
  !    within the NWP SAF. The partners in the NWP SAF are 
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  ! 
  ! Description:
  ! Set up parameters that define the maximum dimension of some arrays
  !  used in the RTLIMB suite.
  !
  ! History:
  ! Version      Date        Comment
  ! 1            10/11/2004  Original code. .
  !
  ! Code description:
  ! Language:              Fortran 90.
  ! Software Standards:    "European Standards for Writing and Documenting
  !                              Exchangeable Fortran 90 code".
  !
  ! Imported Type Definitions:
  Use rtlimb_types, only : &  ! for coefficient structure
    rtlimb_coef

  Use parkind1, Only : jpim     ,jprb

  IMPLICIT NONE

  Save

  ! Missing value indicator, set to IFS value in rtlimb_init
  Real(Kind=jprb)   :: badval

  ! Some switches:
  Logical, Parameter:: lcalc_z   = .false.   ! Recalculate height in RTLIMB?
  Logical, Parameter:: ltan_pres = .true.    ! Use tangent pressures?
  Integer(Kind=jpim),Parameter:: verbosity_level = 3 ! Level of info/warnings 

  !----------------------------------------------------------------------
  ! Global parameters which users may want to edit to optimise
  ! for their application
  Integer(Kind=jpim), PARAMETER :: jppf   =  3       ! Max no. profiles per RTLIMB call
  Integer(Kind=jpim), PARAMETER :: jpnsat =  1       ! Max no sensors to be used 
  Integer(Kind=jpim), PARAMETER :: jpmxtan = 17      ! Maximum number of tangent heigths

  !----------------------------------------------------------------------
  !Global parameters normally not changed by users
  Integer(Kind=jpim), PARAMETER :: jpnav  =  4       ! No. of profile variables
  !
  type( rtlimb_coef ), target :: coef(jpnsat)         ! coefficients 
  !-----End of header----------------------------------------------------


END MODULE MOD_RTLIMB_CPARAM
