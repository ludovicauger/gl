 MODULE constants

  !
  ! Physical and other useful constants
  !

  IMPLICIT NONE

  SAVE

  REAL, PARAMETER :: gravit    = 9.80665                ! Constant of gravity
  REAL, PARAMETER :: rearth    = 6.37122e6              ! (m) Radius of earth
  REAL, PARAMETER :: cp        = 1004.67                ! (J/(Kg*K) Specific heat for dry air
  REAL, PARAMETER :: levap     = 2.5e6                  ! (J/Kg) Latent heat of
                                                        ! evaporation at 0 degree Celcius
  REAL, PARAMETER :: rho       = 1.225                  ! (Kg/M^3 ) Standard density of air Kg/M^3
  REAL, PARAMETER :: rair      = 2.8704E2
  REAL, PARAMETER :: cpair     = 1.0046E3
  REAL, PARAMETER :: epsilo    = 0.622
  REAL, PARAMETER :: tzero     = 273.15                 ! (K) Freezing point of water
  REAL, PARAMETER :: melt_heat = 3.34e5                 ! (J/Kg) latent heat of melting ice

  REAL            :: pi        = 3.141593               ! PI
  REAL*8          :: pi_d      = 3.14159274101257       ! PI double precision
  REAL            :: degm      = 111198.8               ! (m) Length of 1 degree of a 
                                                        ! great circle
  REAL            :: radi      = 1.7453292E-02          ! pi / 180.

  REAL            :: refpres   = 101325.                ! Reference pressure (Pa)
  ! Aladin ISBA

  REAL            :: gconv     = 1.e3                   ! Density of water
  REAL            :: rd1       = 1.e-2                  ! First soil layer depth
 ! for soil moisture
REAL, PARAMETER :: PPZD1=0.07
REAL, PARAMETER :: PPZD2=0.21
REAL, PARAMETER :: PPZD3=0.72
REAL, PARAMETER :: PPZD4=1.89
REAL, PARAMETER :: PPWSAT_CEP=0.472
REAL, PARAMETER :: SDEPX=8.0
REAL, PARAMETER :: NTVGLA=2
REAL, PARAMETER :: G1WSAT=-1.08E-3
REAL, PARAMETER :: G2WSAT=494.31E-3
REAL, PARAMETER :: TSRESERV1=273.15
REAL, PARAMETER :: TSRESERV2=273.15
REAL, PARAMETER :: TDELTA1=3.0
REAL, PARAMETER :: TDELTA2=7.0
INTEGER, PARAMETER :: JPNTVMER=1
INTEGER, PARAMETER :: JPNTVTER=3


  CONTAINS

  !
  ! -----------------------------------------------------------------
  !

  SUBROUTINE ini_constants

     IMPLICIT NONE

     ! Recalulate pi if you are fuzzy

     pi   = 4.*atan(1.)
     pi_d = 4.*atan(1.)

     degm = rearth * 2. * pi / 360.

     radi = pi / 180.

     RETURN

  END SUBROUTINE ini_constants

  !
  ! -----------------------------------------------------------------
  !

 END MODULE constants

