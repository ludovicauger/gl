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
    & rttov_coef,           &
    & rttov_coef_scatt_ir,  &
    & rttov_optpar_ir

  Use parkind1, Only : jpim     ,jprb
  IMPLICIT NONE
  !----------------------------------------------------------------------
  ! Global parameters which users may want to edit to optimise
  ! for their application
#ifdef NECSX
  Integer(Kind=jpim), PARAMETER :: jppf   = 256      ! Max no. profiles per RTTOV call
#else
  Integer(Kind=jpim), PARAMETER :: jppf   = 8        ! Max no. profiles per RTTOV call
#endif
  Integer(Kind=jpim), PARAMETER :: jpch   = 8461     ! Max. no. of channels 
  Integer(Kind=jpim), PARAMETER :: jpchus = 8461     ! Max. no. of channels computed/call 
  Integer(Kind=jpim), PARAMETER :: jpnsat = 50       ! Max no sensors to be used 
  !----------------------------------------------------------------------
  !Global parameters normally not changed by users
  Integer(Kind=jpim), PARAMETER :: jplev  = 43       ! No. of pressure levels
  Integer(Kind=jpim), PARAMETER :: jpnav  =  8       ! No. of profile variables
  Integer(Kind=jpim), PARAMETER :: jpnsav =  5       ! No. of surface air variables
  Integer(Kind=jpim), PARAMETER :: jpnssv =  6       ! No. of skin variables
  Integer(Kind=jpim), PARAMETER :: jpncv  =  2       ! No. of cloud variables
  Integer(Kind=jpim), PARAMETER :: jpchpf = jppf*jpchus ! Max no. of profs * chans used
  Integer(Kind=jpim), PARAMETER :: iu1    = 10       ! Default Unit for rt coeff files
  Integer(Kind=jpim), PARAMETER :: nulout = 0        ! Unit for error messages

  Integer(Kind=jpim), parameter :: jpplat=15         ! No of platforms
  Integer(Kind=jpim), parameter :: jpinst=30         ! No of instruments (starting at 0)
  !

  ! Global scalars:F
  Integer(Kind=jpim) :: njpnsat     ! Total max sats to be used
  Integer(Kind=jpim) :: njplev      ! No. of pressure levels
  Integer(Kind=jpim) :: njpnav      ! No. of profile variables
  Integer(Kind=jpim) :: njpnsav     ! No. of surface air variables
  Integer(Kind=jpim) :: njpnssv     ! No. of skin variables
  Integer(Kind=jpim) :: njpncv      ! No. of cloud variables
  Integer(Kind=jpim) :: njppf       ! Max no. profiles
  Integer(Kind=jpim) :: njpch       ! Max. no. of tovs channels 
  Integer(Kind=jpim) :: njpchus     ! Max. no. of channels used tovs
  Integer(Kind=jpim) :: njpchpf     ! Max no. of profs * chans used
  Integer(Kind=jpim) :: njpcofm     ! Mixed gas coeffs (max)
  Integer(Kind=jpim) :: njpcofw     ! Water vapour coeffs (max)
  Integer(Kind=jpim) :: njpcofo     ! Ozone coeffs (max)
  Integer(Kind=jpim) :: nmwcldtop   ! Upper level for lwp calcs

  type( rttov_coef ), target :: coef(jpnsat)         ! coefficients 
  type( rttov_coef_scatt_ir ), target :: coef_scatt_ir(jpnsat)
  type( rttov_optpar_ir)    , target :: optp(jpnsat)

  !-----End of header----------------------------------------------------


END MODULE MOD_CPARAM
