MODULE mod_antenna_correct

  USE parkind1, only: jpim, jprb

  REAL (KIND=jprb), PARAMETER :: &
    C_1 = 1.1910427E-5,          &  !1st radiation constant, mW/m2/ster/cm^-4 (AAPP-5)
    C_2 = 1.4387752                 !2nd radiation constant, K/cm^-1 (AAPP-5)

  REAL (KIND=jprb), PARAMETER :: &
    tspace = 2.73

  REAL (KIND=jprb) :: amsua_spacerad(15)
  REAL (KIND=jprb) :: mhs_spacerad(5)

  ! Version number

  INTEGER (KIND=jpim) :: antcor_version

  ! AMSU-A antenna efficiencies (fov,channel)

  REAL (KIND=jprb) :: amsua_eff_earth (30,15)
  REAL (KIND=jprb) :: amsua_eff_platf (30,15)
  REAL (KIND=jprb) :: amsua_eff_space (30,15)

  ! MHS antenna efficiencies (fov,chn)

  REAL (KIND=jprb) :: mhs_eff_earth (90,5)
  REAL (KIND=jprb) :: mhs_eff_platf (90,5)
  REAL (KIND=jprb) :: mhs_eff_space (90,5)

  ! precomputed values (C2*v, C1*v^3) used
  ! in Planck / inverse Planck function
  ! C1,C2 - radiation constants
  ! v - channel central wavenumber

  REAL (KIND=jprb) :: amsua_C2v(15)
  REAL (KIND=jprb) :: amsua_C1v3(15)
  REAL (KIND=jprb) :: mhs_C2v(5)
  REAL (KIND=jprb) :: mhs_C1v3(5)

  ! bandwidth correction coefficients

  REAL (KIND=jprb) :: amsua_bandcor1(15)    ! offset
  REAL (KIND=jprb) :: amsua_bandcor2(15)    ! slope
  REAL (KIND=jprb) :: mhs_bandcor1(5)       ! offset
  REAL (KIND=jprb) :: mhs_bandcor2(5)       ! slope

END MODULE
