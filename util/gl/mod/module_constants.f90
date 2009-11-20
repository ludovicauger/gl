 MODULE constants

  USE glkind, ONLY: jpim,jprb

  !
  ! Physical and other use glkind, only: jpim,jprb
  ! Physical and other useful constants
  !

  IMPLICIT NONE

  SAVE

  REAL(KIND=jprb), PARAMETER :: gravit    = 9.80665                ! Constant of gravity
  REAL(KIND=jprb), PARAMETER :: rearth    = 6.37122e6              ! (m) Radius of earth
  REAL(KIND=jprb), PARAMETER :: cp        = 1004.67                ! (J/(Kg*K) Specific heat for dry air
  REAL(KIND=jprb), PARAMETER :: levap     = 2.5e6                  ! (J/Kg) Latent heat of
                                                        ! evaporation at 0 degree Celcius
  REAL(KIND=jprb), PARAMETER :: rho       = 1.225                  ! (Kg/M^3 ) Standard density of air Kg/M^3
  REAL(KIND=jprb), PARAMETER :: rair      = 2.8704E2
  REAL(KIND=jprb), PARAMETER :: cpair     = 1.0046E3
  REAL(KIND=jprb), PARAMETER :: epsilo    = 0.622
  REAL(KIND=jprb), PARAMETER :: tzero     = 273.15                 ! (K) Freezing point of water
  REAL(KIND=jprb), PARAMETER :: melt_heat = 3.34e5                 ! (J/Kg) latent heat of melting ice

  REAL(KIND=jprb)            :: pi        = 3.141593               ! PI
  REAL(KIND=jprb)            :: degm      = 111198.8               ! (m) Length of 1 degree of a 
                                                        ! great circle
  REAL(KIND=jprb)            :: radi      = 1.7453292E-02          ! pi / 180.

  REAL(KIND=jprb)            :: refpres   = 101325.                ! Reference pressure (Pa)
  ! Aladin ISBA

  REAL(KIND=jprb)            :: gconv     = 1.e3                   ! Density of water
  REAL(KIND=jprb)            :: rd1       = 1.e-2                  ! First soil layer depth

  CONTAINS

  !
  ! -----------------------------------------------------------------
  !

  SUBROUTINE ini_constants

     IMPLICIT NONE

     ! Recalulate pi if you are fuzzy

     pi   = 4.*atan(1.)

     degm = rearth * 2. * pi / 360.

     radi = pi / 180.

     RETURN

  END SUBROUTINE ini_constants

  !
  ! -----------------------------------------------------------------
  !

 END MODULE constants

