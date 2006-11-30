INTERFACE
      SUBROUTINE ARO_MNHC(PRSVS, PRHODREF, PTSTEP, &
                          PTHT, PABST,             &
                          PRHODJ, PRT, PLAT, PLON,             &
                          PALB_UV, PZS, PZENITH, PZZ,          &
                          KYEAR, KMONTH, KDAY, PTIME,          &
                          KLON,KLEV,NSV, KRR,                  &
                          KTCOUNT, KLUOUT )
!!
!!*** *ARO_MNHC*  monitor of the chemical module of MesoNH-C
!!
!!    PURPOSE
!!    -------
!!       The purpose of this subroutine is to control the chemical module
!!    i.e. to pass the meteorological parameters from MesoNH to its chemical
!!    part and to call the different subroutines (calculation of rate constants,
!!    photolysis rates, stiff solver,..)
!!
!!    METHOD
!!    ------
!!       The calculation  of the chemical terms is performed using a loop
!!    over all spatial dimensions. 
!!
!!       For each single grid point, all necessary meteorological parameters are
!!    passed into the chemical core system (variable TZM). This variable is
!!    then passed on to the subroutines that calculate the reaction and
!!    photolysis rates. Then the chemical solver is called. As the chemistry
!!    part works with different units than MesoNH (MesoNH uses mixing ratio,
!!    the chemisty part uses molec/cm3) some unit conversion is also performed.
!!
!!       Temporal integration is performed over a double timestep 2*PTSTEP
!!    (except in the case of a cold start). If the timestep of MesoNH
!!    is too large for the chemical solver, several smaller steps can
!!    be taken using the NCH_SUBSTEPS parameter.
!!    "SPLIT"  : from PRSVS the scalar variable at t+dt is calculated and
!!               given as input to the solver; the result is rewritten 
!!               into PRSVS; this corresponds to applying first only dynamics
!!               and then only chemistry; this option assures positivity, but
!!               degrades the order of the temporal integration.
!!               In fact, an overhead of a factor two is produced here.
!!               A future solution will be to calculate the dynamics
!!               of the scalar variables not using leapfrog, but forward
!!               temporal integration.
!!     Vectorization Mask : Need ISVECMASK for photolysis (input(IN))
!!     ISVECNMASK = Nb of vector 
!!     IDT1       = Nb of points for the first dimension  (for arome = size of vector)
!!     IDT2       = Nb of points for the second dimension (for arome = 1)
!!     IDT3       = Nb of points in vertical
!!
!!
!!
!!    REFERENCE
!!    ---------
!!    Book 1, 2, 3 of MesoNH-chemistry
!!
!!    AUTHOR
!!    ------
!!    P. Tulet  *CNRM / GMEI* and contributors of MesoNH-C (K. Shure, C. Mari, V. Crassier)
!!
!!    MODIFICATIONS
!!    -------------
!!    Original 10/11/04
!!
!!    EXTERNAL
!!    --------
USE MODI_CH_METEO_TRANS
USE MODI_CH_SET_RATES
USE MODI_CH_SET_PHOTO_RATES_n
USE MODI_CH_SOLVER_n
USE MODI_CH_AER_SEDIMENTATION_n 
USE MODI_CH_ORILAM
USE MODI_CH_INI_ORILAM
USE MODI_CH_AER_EQM_CORMASS
!USE MODI_CH_AER_SURF
USE MODI_CH_AER_INIT

USE MODD_CH_M9_SCHEME, ONLY: JP_CO, JP_O3, JP_NO, JP_NO2
USE MODD_CH_M9,     ONLY: NEQ,            &! number of prognostic chem. species
                          NMETEOVARS,     &! number of meteorological variables
                          CNAMES,         &! names of the chem. species
                          METEOTRANSTYPE   ! type for meteo . transfer
!!
USE MODD_CH_INIT_JVALUES, ONLY: JPJVMAX    ! number of photolysis reactions in TUVMAIN
USE MODD_CH_MNHC_n, ONLY: NCH_SUBSTEPS
                  ! number of chemical timesteps to be taken during one
                  ! double timestep of MesoNH (MesoNH integrates with timesteps
                  ! of lenght 2*PTSTEP using leapfrog), the timestep of the
                  ! solver will be calculated as
                  ! ZDTSOLVER = 2*PTSTEP/NCH_SUBSTEPS
USE MODD_CH_MNHC_n, ONLY: LCH_INIT_FIELD
USE MODD_CH_MNHC_n, ONLY: CCH_VEC_METHOD
USE MODD_CH_SOLVER_n
USE MODD_CH_MNHC_n, ONLY: LCH_TUV_ONLINE, CCH_TUV_LOOKUP, CCH_TUV_CLOUDS,  &
                          XCH_TUV_ALBNEW, XCH_TUV_DOBNEW, XCH_TUV_TUPDATE

!!
USE MODD_CONF,      ONLY: CCONF, & ! Configuration of models (START/RESTART)
                          NVERB    ! Level of informations on output-listing

!!
USE MODD_CST,       ONLY: XAVOGADRO, &! Avogadro number
                          XMD,&         ! Molar mass of dry air
                          XP00, XRD, XCPD, XPI
!
USE MODD_NSV,       ONLY: NSV_CHEMBEG, NSV_CHEMEND, NSV_CHEM, &
                          NSV_AERBEG, NSV_AEREND, NSV_AER
USE MODD_GRID_AROME,ONLY: XLAT0, XLON0
USE MODD_PARAMETERS,ONLY: JPVEXT
USE MODD_CH_AEROSOL
USE PARKIND1  ,ONLY : JPIM, JPRB
!
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
IMPLICIT NONE
!
!*      0.1    declarations of arguments
INTEGER(KIND=JPIM),   INTENT(IN)   :: KLON     !NPROMA under CPG
INTEGER(KIND=JPIM),   INTENT(IN)   :: KLEV     !Number of vertical levels
INTEGER(KIND=JPIM),   INTENT(IN)   :: NSV     ! Number of passive scalar
INTEGER(KIND=JPIM),   INTENT(IN)   :: KRR      ! Number of moist variables
REAL(KIND=JPRB), DIMENSION(KLON,1,KLEV+2,NSV),  INTENT(INOUT) :: PRSVS       ! source of scalar variable
REAL(KIND=JPRB), DIMENSION(KLON,1,KLEV+2),    INTENT(IN)    :: PRHODREF    ! iteration count
REAL(KIND=JPRB),    INTENT(IN)    :: PTSTEP      ! time step of MesoNH
REAL(KIND=JPRB), DIMENSION(KLON,1,KLEV+2),    INTENT(IN)    :: PTHT, PABST ! theta and pressure at t
REAL(KIND=JPRB), DIMENSION(KLON,1,KLEV+2),    INTENT(IN)    :: PRHODJ      ! ( rhod J ) = dry density
REAL(KIND=JPRB), DIMENSION(KLON,1,KLEV+2,KRR),  INTENT(IN)    :: PRT         ! moist variables at t
REAL(KIND=JPRB), DIMENSION(KLON,1),   INTENT(IN)    :: PLAT, PLON  ! lat, lon of each points
REAL(KIND=JPRB), DIMENSION(KLON,1),   INTENT(IN)    :: PALB_UV, PZS, PZENITH
REAL(KIND=JPRB), DIMENSION(KLON,1,KLEV+2),   INTENT(IN)    :: PZZ
INTEGER(KIND=JPIM), INTENT(IN)    :: KYEAR       ! Current Year
INTEGER(KIND=JPIM), INTENT(IN)    :: KMONTH      ! Current Month
INTEGER(KIND=JPIM), INTENT(IN)    :: KDAY        ! Current Day
REAL(KIND=JPRB),    INTENT(IN)    :: PTIME       ! Current time in second
INTEGER(KIND=JPIM), INTENT(IN)    :: KTCOUNT     ! iteration count
INTEGER(KIND=JPIM), INTENT(IN)    :: KLUOUT      ! unit for output listing count
!
!
END SUBROUTINE ARO_MNHC
END INTERFACE
