module RBC_Table_Dimensions
  !  #[ documentation
  ! a module to hold a number of table properties for the RBC data
  ! (taken from the aeolusconstants module).
  ! These constants are only needed for creating RBC files,
  ! and are used nowhere else in the L2Bp code (except in the RBC
  ! input screening, which links to this module as well)
  !
  ! Modifications:
  ! 29-Sep-2008 J. de Kloe  Initial version
  ! 31-Jan-2013 M. Rennie   Update USR and FSR according to
  !                         latest settings from AD
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:     ! For compatability with ECMWF-IFS build.
  USE Numerics, only: r8_
  !  #]
  !  #[ global constants
  IMPLICIT NONE

  real(r8_), parameter :: FSR=10.938e9_r8_ ! Fabry-Perot Free Spectral Range [Hz]
  real(r8_), parameter :: USR=1.594e9_r8_ ! Useful Spectral Range [Hz]
  real(r8_), parameter :: df=25.e6_r8_  ! frequency step
  real(r8_), parameter :: dT=1._r8_     ! temperature step
  real(r8_), parameter :: Tmin=170._r8_,Tmax=330._r8_ ! min/max temperatures
  real(r8_), parameter :: dP=50._r8_ ! pressure step
  real(r8_), parameter :: Pmin=10._r8_,Pmax=1100._r8_ ! min/max pressures
  real(r8_), parameter :: dRR=0.01_r8_ ! response step
  real(r8_), parameter :: RRmin=-0.6_r8_ ! min response
  real(r8_), parameter :: RRmax=0.6_r8_ ! max response

  !  #]
end module RBC_Table_Dimensions
