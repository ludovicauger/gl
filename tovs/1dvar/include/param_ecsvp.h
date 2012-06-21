! Declarations and Parameters for ECSVP Function
! ----------------------------------------------

! Brett Harris (June 97)

      IMPLICIT NONE

!  Parameter statements

      REAL, PARAMETER :: RKBOL = 1.380658E-23
      REAL, PARAMETER :: RNAVO = 6.0221367E+23
      REAL, PARAMETER :: RMD = 28.9644
      REAL, PARAMETER :: RMV  =  18.0153
      REAL, PARAMETER :: R = RNAVO*RKBOL
      REAL, PARAMETER :: RD = 1000.0*R/RMD
      REAL, PARAMETER :: RV = 1000.0*R/RMV
      REAL, PARAMETER :: RETV = RV/RD - 1.0
      REAL, PARAMETER :: R1ES = 611.21
      REAL, PARAMETER :: R2ES = 611.21*RD/RV
      REAL, PARAMETER :: R3LES = 17.502
      REAL, PARAMETER :: R3IES = 22.587
      REAL, PARAMETER :: R4LES = 32.19
      REAL, PARAMETER :: R4IES = -0.7
      REAL, PARAMETER :: RTT = 273.16
      REAL, PARAMETER :: RTWAT = RTT
      REAL, PARAMETER :: RTICE = RTT - 23.0


