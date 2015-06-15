MODULE PARMWAVE

USE PARKIND1, ONLY: JPIM, JPRB

IMPLICIT NONE

SAVE

INTEGER (KIND=JPIM), PARAMETER :: NMAX_CHAN = 24  ! max number of channels allowed

! Number of diagnostics variables: 
INTEGER (KIND=JPIM), PARAMETER :: NMWAVE_DIAG = 11 

! Number of variables contributing to gradient norm
INTEGER (KIND=JPIM), PARAMETER :: NMWAVE_GNRM = 10 

! Indices for the diagnostics array
INTEGER (KIND=JPIM), PARAMETER :: IMWAVE_RAIN_SFC = 1 
INTEGER (KIND=JPIM), PARAMETER :: IMWAVE_SNOW_SFC = 2 
INTEGER (KIND=JPIM), PARAMETER :: IMWAVE_TCWV     = 3 
INTEGER (KIND=JPIM), PARAMETER :: IMWAVE_TCLW     = 4 
INTEGER (KIND=JPIM), PARAMETER :: IMWAVE_TCIW     = 5 
INTEGER (KIND=JPIM), PARAMETER :: IMWAVE_RWP      = 6 
INTEGER (KIND=JPIM), PARAMETER :: IMWAVE_SWP      = 7 
INTEGER (KIND=JPIM), PARAMETER :: IMWAVE_CFRAC    = 8 
INTEGER (KIND=JPIM), PARAMETER :: IMWAVE_THETA700 = 9 
INTEGER (KIND=JPIM), PARAMETER :: IMWAVE_THETASFC = 10
INTEGER (KIND=JPIM), PARAMETER :: IMWAVE_UTH      = 11 

! Normalised polarisation difference arrays - internal storage
INTEGER (KIND=JPIM), PARAMETER :: NMWAVE_P = 2 ! Observed ; simulated 
INTEGER (KIND=JPIM), PARAMETER :: IMWAVE_P_OBS = 1 
INTEGER (KIND=JPIM), PARAMETER :: IMWAVE_P_SIM = 2 

REAL (KIND=JPRB), PARAMETER :: RMISSING_ANGLE= -999.0_JPRB

! could be set to 0.02 to safely allow a lot more island and coastal data
! to be assimilated:
REAL (KIND=JPRB), PARAMETER :: RMOSTLY_OCEAN = 0.0_JPRB
! lsm > rmostly_land obs considered over land, for passive monitoring or active assimilation
REAL (KIND=JPRB), PARAMETER :: RMOSTLY_LAND  = 0.95_JPRB

! Wavenumber above which snow is a problem (1cm-1 = approx. 30GHz)
REAL (KIND=JPRB), PARAMETER :: WN_SNOW_RT_PROBLEM = 1.0_JPRB 

! Emissivity value that turns off emissivity estimation and uses
! RTTOV emissivity model instead
REAL (KIND=JPRB), PARAMETER :: RMWAVE_NO_EMIS = 2.0_JPRB 

END MODULE PARMWAVE
