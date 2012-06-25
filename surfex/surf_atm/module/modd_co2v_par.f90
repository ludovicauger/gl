!     ####################
      MODULE MODD_CO2V_PAR
!     ####################
!
!!*****MODD_CO2V_PAR*  
!!
!!    PURPOSE
!!    -------
!!    Supply constants and parameter values as
!!    a function of vegetation class to describe
!!    the vgegtation cover and for the
!!    stomatal conductance model of Jacobs.
!!    (Calvet et al. 1997, Agrig. and For. Met.)
!!     
!!    IMPLICIT ARGUMENTS
!!    ------------------ 
!!
!!      
!!    REFERENCE
!!    ---------
!!      
!!    AUTHOR
!!    ------
!!	A. Boone           * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    26/10/97 
!!      Modified    12/03/04  by P LeMoigne: XAMMIN in (kg m-2 s-1)
!!      Modified    12/03/04  by P LeMoigne: XFZERO taken from Calvet 98
!!      Modified    18/10/04  by P LeMoigne: XFZERO splitted into 2
!!      P Le Moigne 09/2005 AGS modifs of L. Jarlan
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
!                           *** First, CO2 parameters ***
!                               ---------------------
!
IMPLICIT NONE
!
INTEGER                              :: NGROUND_CO2_GAUS_LAYERS
!                                       number of Gaussian intervals for integration over canopy
!
!
REAL, PARAMETER                      :: XMCO2 = 44.0E-3, XMC   = 12.0E-3
!                                       molecular mass of CO2, 
!                                       and C (Carbon), respectively
!                                       (used for conversions)
!
REAL, PARAMETER                      :: XDMAX_AGS = 0.045
!                                       maximum specific humidity deficit (kg kg-1)
!                                       for standard ISBA AGS (CPHOTO = 'AGS' or 'LAI')
!
REAL, PARAMETER                      :: XPARCF = 0.48
!                                       coefficient: PAR fraction of incoming solar radiation
!
REAL, PARAMETER                      :: XRACCF = 1.00
!                                       Factor for aerodynamic resistance for CO2
!
REAL, PARAMETER                      :: XPCCO2 = 0.40
!	                                	proportion of Carbon in dry plant biomass
!
REAL, PARAMETER                      :: XIAOPT = 500.,  XDSPOPT = 0.0
!	                                	optimum/initial values for absorbed global 
!                                       radiation, saturation deficit, respectively.
!
REAL, PARAMETER                      :: XXGT = 0.5
!                                       spherical distribution of leaves
!
REAL, PARAMETER                      :: XDIFRACF = 0.25
!                                       used in computation of fraction of diffusion
!
REAL, PARAMETER                      :: XXBOMEGA = 0.9442719
!                                       Factor Assuming the albedo from simple diffusion 
!                                       of the leaf (PAR) or 'omega'=0.2
!
REAL, PARAMETER                      :: XRDCF = 0.111111
!                                       Dark respiration factor/coefficient
!                                       or (1/9)
!
REAL, PARAMETER                      :: XCONDCTMIN = 0.0002
!                                       minimum canopy conductance
!                                       or (1/5000)
!
REAL, PARAMETER                      :: XCONDSTMIN = 1.0E-5
!                                       minimum stomatal conductance for CO2
!                                       or (1/100000)
!
REAL, PARAMETER                      :: XANFMINIT = 1.E-8
!                                       initial maximum leaf assimilation
!
REAL, PARAMETER                      :: XAIRTOH2O = 1.606
!                                       ratio XMD (AIR)/XMV (H2O)
!
!
REAL, PARAMETER                      :: XCO2TOH2O = 1.6
!                                       ratio of the binary diffusivities of CO2 and H2O in air
!
!
REAL, PARAMETER                      :: XAW = 4.7, XASW = 2.8, XBW = 7.0
!                                       coefficient of stress universal relationship
!                                       for Woody species 
!
REAL, PARAMETER                      :: XDMAXN = 3.0E-2, XDMAXX = 3.0E-1
!                                       minimum and maximum air deficit stress parameters
!                                       used for Herbaceous offensive and defensive strategy
!
!
!                      Parameter values [C3,C4] at 25 C:
!
REAL, PARAMETER, DIMENSION(2) :: XTOPT   = (/25.0, 35.0/)
!                                       optimum/initial temperatures for evaluating 
!                                       compensation points
!
REAL, PARAMETER, DIMENSION(2) :: XFZERO1  = (/0.85, 0.50/)   ! AGS LAI
REAL, PARAMETER, DIMENSION(2) :: XFZERO2  = (/0.95, 0.60/)   ! AST, LST, NIT 
!                                       ideal value of F, no photorespiration or 
!                                       saturation deficit
!
REAL, PARAMETER, DIMENSION(2) :: XEPSO   = (/1.417E-8, 1.167E-8/)
!                                       maximum initial quantum use efficiency 
!                                       (kgCO2 J-1 PAR m3 kgAir-1)
!
REAL, PARAMETER, DIMENSION(2) :: XGAMM   = (/6.851E-5, 4.263E-6/)
!                                       CO2 conpensation concentration (kgCO2 kgAir-1)
!
REAL, PARAMETER, DIMENSION(2) :: XQDGAMM = (/1.5, 1.5/)
!                                       Q10 function for CO2 conpensation concentration
!
REAL, PARAMETER, DIMENSION(2) :: XQDGMES = (/2.0, 2.0/)
!                                       Q10 function for mesophyll conductance 
!
REAL, PARAMETER, DIMENSION(2) :: XT1GMES = (/5.0, 13.0/)
!                                       reference temperature for computing compensation
!                                       concentration function for mesophyll conductance:
!                                       minimum temperature 
!
REAL, PARAMETER, DIMENSION(2) :: XT2GMES = (/36.0, 36.0/)
!                                       reference temperature for computing compensation
!                                       concentration function for mesophyll conductance: 
!                                       maximum temperature
!
REAL, PARAMETER, DIMENSION(2) :: XAMAX   = (/1.833E-6, 1.417E-6/)
!                                       leaf photosynthetic capacity (kgCO2 kgAir-1 m s-1)
!
REAL, PARAMETER, DIMENSION(2) :: XQDAMAX = (/2.0, 2.0/)
!                                       Q10 function for leaf photosynthetic capacity
!
REAL, PARAMETER, DIMENSION(2) :: XT1AMAX = (/8.0, 13.0/)
!                                       reference temperature for computing compensation
!                                       concentration function for leaf photosynthetic 
!                                       capacity: minimum temperature
!
REAL, PARAMETER, DIMENSION(2) :: XT2AMAX = (/38.0, 38.0/)
!                                       reference temperature for computing compensation
!                                       concentration function for leaf photosynthetic
!                                       capacity: maximum temperature
!
REAL, PARAMETER, DIMENSION(2) :: XAH     = (/2.381, 5.323/)
!										
!
REAL, PARAMETER, DIMENSION(2) :: XBH     = (/-0.6103, -0.8929/)
!										coefficient of stress universal relationship
!										for herbaceous plants
!
!
! Nitrogen option (YPHOTO='NIT') parameters:
!
REAL, PARAMETER               :: XRESPFACTOR_NIT = 1.16E-7
!                                maintenance respiration rate (1% per day)
!                                of structural biomass (Faurie, 1994) [s-1]
!
REAL, PARAMETER               :: XCNS_NIT = 0.8
!                                Nitrogen concentration of structural biomass [%]
!
REAL, PARAMETER               :: XCA_1x_CO2_NIT = 0.38 
REAL, PARAMETER               :: XCA_2x_CO2_NIT = 0.52  
!                                rate of nitrogen dilution of above-ground
!                                biomass at ambiant (1x) [CO2] (Calvet and Soussana 2001)
!                                biomass at doubled (2x) [CO2] (Calvet and Soussana 2001)
!
REAL, PARAMETER               :: XCC_NIT = 0.753846
!                                Proportion of active biomass for 1t ha-1
!                                of total above-ground biomass [-]
!
REAL, PARAMETER               :: XCO2_STD_NIT = 6.2E-4
!                                Standard atmospheric concentration of
!                                CO2 at present time (year 2000)  (kgCO2)
!
END MODULE MODD_CO2V_PAR






