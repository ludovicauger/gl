MODULE YOS_CST

USE PARKIND1  ,ONLY : JPIM     ,JPRB
  
IMPLICIT NONE

SAVE

REAL(KIND=JPRB) :: RTT     ! RT0=273.16= TRIPLE POINT TEMPERATURE
REAL(KIND=JPRB) :: RPI     ! PI=3.14...
REAL(KIND=JPRB) :: RDAY    ! Astronomical constants
REAL(KIND=JPRB) :: R       ! Thermodynamic gas phase
REAL(KIND=JPRB) :: RLSTT   ! Thermodynamic transition of phase
REAL(KIND=JPRB) :: RLMLT   ! Thermodynamic transition of phase
REAL(KIND=JPRB) :: RLVTT   ! Thermodynamic transition of phase
REAL(KIND=JPRB) :: RCPD    ! Thermodynamic gas phase
REAL(KIND=JPRB) :: RCPV    ! Thermodynamic gas phase
REAL(KIND=JPRB) :: RSIGMA  ! Geoide

END MODULE YOS_CST
