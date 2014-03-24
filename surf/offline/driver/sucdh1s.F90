SUBROUTINE SUCDH1S

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMDPHY   , ONLY : NCSS
USE YOMCDH1S   ,ONLY : NLEVSN   ,NLEVI   , &
     &  NDHVTLS,NDHFTLS,NDHVTSS,NDHFTSS, &
     &  NDHVTTS,NDHFTTS,NDHVTIS,NDHFTIS, &
     &  NDHVSSS,NDHFSSS,NDHVIIS,NDHFIIS, &
     &  NDHVWLS,NDHFWLS,NDHVRESS,NDHFRESS, &
     &  NDHVCO2S,NDHFCO2S, &
     &  NDHVBIOS,NDHFBIOS,NDHVVEGS,NDHFVEGS


IMPLICIT NONE

NLEVSN  = 1  ! nr of snow layers
NLEVI   = NCSS  ! nr of ice layers
! tiles
NDHVTLS = 3  ! fraction, tskin, albedo
NDHFTLS = 8  ! swdn, swup, lwdn, lwup, sens, lat, ground, evap
! snow temp
NDHVTSS = 6  ! heatcap, temp, energy/surface, thermal depth, density, alb
NDHFTSS = 9  ! swdn, swup, lwdn, lwup, sens, lat, ground, phase change,
             ! snow heat content change 
NDHFTSS = NDHFTSS + 1 !heat due to rainf interception freezing (on the snowpack)
! snow mass
NDHVSSS = 1  ! depth
NDHFSSS = 4  ! ls sfall, cv sfall, evap, melt
NDHFSSS = NDHFSSS + 2 ! mass advected by rainf, diagnostic liquid water 
! soil temp
NDHVTTS = 4  ! heat cap, temp, energy/surface, depth
NDHFTTS = 11 ! swdn, swup, lwdn, lwup, sens, lat, (ground)"soil-layers", 
              ! phase change, snow-soil flux, ground, soil heat content change
! sea ice
NDHVTIS = 4  ! heat cap, temp, energy/surface, depth
NDHFTIS = 9  ! swdn, swup, lwdn, lwup, sens, lat, ground, phase change, ice-soil
! interception
NDHVIIS = 1  ! depth
NDHFIIS = 3  ! ls net interc, cv net interc, evap
! soil water
NDHVWLS = 2  ! total soil water, frozen soil water
NDHFWLS = 8  ! ls tfallm, cv tfall, melt tfall, runoff, root extr, gw flux,
             ! bare ground evap incl mismatches, tile 7 condensation
NDHVRESS = 2 ! Canopy resistance, Aerodynamic resisitance
NDHFRESS = 0

! CO2 (per vegetation type, not normalized to grid square)
NDHVCO2S = 0
NDHFCO2S = 6 ! gross assimilation, dark respiration, net assimilation,
             ! soil+structural biomass respiration, ecosystem respiration, net CO2 flux
! Biomass (per vegetation type, not normalized to grid square)
NDHVBIOS = 0
NDHFBIOS = 5 ! leaf biomass, leaf biomass loss, leaf biomass gain, above ground
             ! structural biomass, below ground structural biomass
! Variables per vegetation type, not normalized to grid square	   
NDHVVEGS = 7 ! fraction, LAI (m2/m2), 
	     ! Canopy conductance, Aerodynamic conductance, stress function F2,
	     ! Ds (spec. humidity deficit at canopy level),Dmax 	
NDHFVEGS = 1 ! Latent heat flux (W/m2) 
 
RETURN
END SUBROUTINE SUCDH1S
