MODULE YOMCMEMTYPES

! This module contains all variables needed to run CMEM
! organized as
 
! general fields  (cmem_surface type)
! and subtypes:
!      soil variables  (cmem_soils type)
!      vegetation variables (cmem_veget type)
!      atmosphere variables (cmem_atmos type)
  
! Description :
! 1.- Module containing CMEM I/O datafields (cmem_surface type)
 
! ftair : Air temperature at screen level (2m) (K)
! ftskin : skin temperature
! ftlake : mixed-layer lake temperature (K)
! ftveg : Canopy temperature (K)
! ftskin : Skin Temperature (K)
! ftsurf : Surface Temperature 0-10cm (K)
! ftl2 : Soil Temperature layer 2 at 10-35cm (K)
! ftdeep : Deep soil Temperature at 35-100cm (K)
 
! fwc : water content of surface layer 1 [m3/m3]
! fwc2 : water content of layer 2 [m3/m3]
! fwc3 : water content of layer 3 [m3/m3]
 
! ftb_soil  surface brightness temperature (K)
! ftb_toa  TOA brightness temperature (K)
! fsurf_emis : global surface emissivity [-]
 
! fsand [%]
! fclay [%]
! frho_b : bulk density  [kg/m3]
! fp : porosity [%]
! fWP : Wilting point [%]
! falpha : alpha for WANG dielectric model
 
! ftau_atm
! ftb_ad [K]
! ftb_au [K]
 
! fsnowd : snow depth, water equivalent (m)
! frsnow : snow density (kg/m3)
! fLSM(:)   
! fTVL(:)    
! fTVH(:)    
! ftfrac(:,:)  
! fwater : water fraction (0-1)
! mask(:) : point on which TB is going to be computed (1), or masked (0)
!  fs_laiL : global LAI for Low vegetation of ecoclimap
!  fs_laiH : global LAI for High vegetation of ecoclimap, NOT USED
 
! fwc_veg : vegetation water content for low (1) and high vegetation (2) [kg/m3]
! fh : effective roughness height [cm]
! fb : b parameter (Jackson)
! fsal_wat : salinity of water  (psu = ppt(weight) )
! ftauN: vegetation optical thickness at Nadir
 
! Control variables :
!  N : number of data cells in field
!  JJ : current field cell of computation
!  JCMEMTILE : current tile
! for ascci input/outputs : doy,ndate,ntime,nbpt,NFCASCMAX
 

! 2.- Variables containing the soil emissivity model for a single cell (cmem_soil type)
 
! Soil variables :
!   tb_soil : soil brightness temperature (K), Index 1 = hor. pol., 2 = ver. pol.
!   tsoil : temperature of each soil layer (K)
!   tsoildeep : temperature of deep soil layer (10-35cm?) (K)
!   tc : soil temperature in Celsius (C)
!   zsoil :  thickness of the soil layers (cm)
!   z1: depth of center of layer 1 (m)
!   z2: depth of center of layer 2 (m)
!   z3: depth of center of layer 3 (m)
!   wc1 :  volumetric soil water content of surface (cm3/cm3)
!   wcsoil :  volumetric soil water content of profile (cm3/cm3)
!   wc :  volumetric soil water content of layer (cm3/cm3)
!   t_eff : effective soil temperature (K), Index 1 = hor. pol., 2 = ver. pol.
!   surf_emis : surface emissivity  (-), Index 1 = hor. pol., 2 = ver. pol.
!   r_s : reflectivity of smooth soil surface (-), index 1 = h-pol., 2 = v-pol.
!   r_r : reflectivity of rough soil surface (-),  index 1 = h-pol., 2 = v-pol.
!   tsd : thermal sampling depth (cm), Index 1 = hor. pol., 2 = ver. pol.
 
! Snow variables :
!   XMV : snow moisture [cm3/cm3]
 
! Soil Texture Parameters:
!   p : porosity of dry soil (cm3/cm3)
!   rho_b : soil bulk density (g/cm3) ~1.3,  f(soiltexture) 
!   rho_s : soil specific density (g/cm3), ATBD 2.664
!   sand  : sand fraction (% of dry weight of soil)
!   clay  : clay fraction (% of dry weight of soil)
!   wp : wilting point (cm3/cm3)
!   alpha : fitting parameter (Wang and Schmugge, 1980)
 
!   sal_soil : soil water salinity (psu = ppt(weight) ) , ATBD 0, (~0.65)
!   sal_sea : sea water salinity (psu = ppt(weight) ) , lmeb 32.5, range 6-60psu
!   sal_wat : water salinity (psu = ppt(weight) )   
!   Q : Cross polarization parameter [-]
!   Nrv : exponent in surface roughness expression
!   Nrh
 
! parameters for effective temperature :
!   w0 : teff wign parameter (f(texture)) avignon (0.3) smosrex (0.33) ATBD (0.3)
!   bw : teff wign parameter (f(texture)) avignon (0.3) smosrex (0.63) ATBD (0.3)
!   eps0 : teff holm parameter (f(texture))  smosrex (0.08) 
!   bh : teff holm parameter (f(texture)) smosrex (0.87) 
!            
! Dielectric Properties :
!   eps : Dielectric constant of the soil layer
!   eps_soil : Dielectric constant for each soil layer
!   eps_winf : dielectric constant at infinite frequency (Stogryn 1971) 
!       also called: high frequency dielectric constant (4.9 Lane and Saxton )
!   eps_0 : permittivity of free space (Klein and Swift 1977) [Farads/meter] 
!   ea : dielectric constant of air
!   er : dielectric constant of rock
!   ef :  dielectric constant of frozen soil (Hallikainen et al. 1984, 1985)
 
! Control variables :
!   layer : current soil layer of computation

!3.- Variables containing the variables for the vegetation model for a single cell
 
!   t_veg   : vegetation temperature (K)
!   wc_veg  : vegetation water content (kg/m2)
!   sal_vw  : salinity of vegetation water (psu = ppt (weight))
!   bj       : b-parameter Jackson (tauN=bj*wc_veg)
!   w_eff   : single scattering albedo of vegetation (index 1.h-pol, 2.v-pol)
!             ATBD (0,0) ,  C-band (0.06)
!   w_effL   : single scattering albedo of LOW vegetation 
!   w_effH   : single scattering albedo of HIGH vegetation 
!   a_geo   : vegetation structure coefficient (index 1.h-pol, 2.v-pol)
!   a_geoL   : LOW vegetation structure coefficient (index 1.h-pol, 2.v-pol)
!   a_geoH   : HIGH vegetation structure coefficient (index 1.h-pol, 2.v-pol)
!   tau_veg : effective vegetation opacity (index 1.h-pol, 2.v-pol)
!   tb_veg  : microwave emission from vegetation (K) (index 1.h-pol, 2.v-pol)
! tth, ttv  : empirical parameter to account for incidence angle in tau at horiz. and vertical pol.
!   eps_vw  : dielectric constant of vegetation water

!4. Variables needed for the atmosphere and vegetation for a single cell
 
! Atmosphere variables :
!   tb_toa :: top-of-atmosphere brightness temperature (K)
!   tb_tov :: top-of-atmosphere brightness temperature (K)
!   tb_au :: upward atmospheric radiation
!   tb_ad :: downward atmospheric radiation
!   tau_atm :: optical thickness of atmosphere (zenith opacity / costheta)
! tair : 2m air temperature (K)
! spres : surface pressure (Pa)
! Z :  Average altitude above sea level for the pixel (km)
!   twv          scaling factor for water vapor absorption
!                  (1.0 = normal absorption)
!   to2          scaling factor for oxygen absorption
!                  (1.0 = normal absorption)
!  r_atm : density of air kg/m3
!  z_atm : observation layer height (m)
!  t_atm : observation layer temperature (K)
!  tc_atm : observation layer temperature (C)
!  p_atm : observation layer pressure (Pa)
!  rh_atm : observation layer relative humidity (%)
!  ah : observation layer absolute humidity (kg/m3)

! t_sky : cosmic background radiation (K)
! rw : gas constant for water vapor (J/(kg*K))
!---------------------------------------------------------------------------
 
!---------------------------------------------------------------------------------
      
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMCMEMPAR

IMPLICIT NONE

SAVE

TYPE CMEM_SOILS
  REAL(KIND = JPRB) :: TB_SOIL(2) 
  REAL(KIND = JPRB), POINTER :: TSOIL(:) 
  REAL(KIND = JPRB) :: TSOILDEEP
  REAL(KIND = JPRB) :: TC 
  REAL(KIND = JPRB), POINTER :: ZSOIL(:)
  REAL(KIND = JPRB) :: Z1 
  REAL(KIND = JPRB) :: Z2 
  REAL(KIND = JPRB) :: Z3 
  REAL(KIND = JPRB) :: WC1 
  REAL(KIND = JPRB), POINTER  :: WCSOIL(:) 
  REAL(KIND = JPRB) :: WC 
  REAL(KIND = JPRB) :: T_EFF(2)  
  REAL(KIND = JPRB) :: SURF_EMIS(2)
  REAL(KIND = JPRB) :: R_R(2)
  REAL(KIND = JPRB) :: R_S(2)
  REAL(KIND = JPRB) :: TSD(2)
  REAL(KIND = JPRB) :: XMV
  REAL(KIND = JPRB) :: P
  REAL(KIND = JPRB) :: RHO_B
  REAL(KIND = JPRB) :: RHO_S
  REAL(KIND = JPRB) :: SAND
  REAL(KIND = JPRB) :: CLAY
  REAL(KIND = JPRB) :: WP
  REAL(KIND = JPRB) :: ALPHA
  REAL(KIND = JPRB) :: SAL_SOIL
  REAL(KIND = JPRB) :: SAL_SEA
  REAL(KIND = JPRB) :: SAL_WAT
  REAL(KIND = JPRB) :: NRV
  REAL(KIND = JPRB) :: NRH
  REAL(KIND = JPRB) :: HRMODEL
  REAL(KIND = JPRB) :: W0
  REAL(KIND = JPRB) :: BW 
  REAL(KIND = JPRB) :: EPS0
  REAL(KIND = JPRB) :: BH
  REAL(KIND = JPRB) :: EPS_WINF
  REAL(KIND = JPRB) :: EPS_0
  COMPLEX(KIND = JPRB) :: EPS
  COMPLEX(KIND = JPRB), POINTER :: EPS_SOIL(:)
  COMPLEX(KIND = JPRB) :: EA
  COMPLEX(KIND = JPRB) :: ER
  COMPLEX(KIND = JPRB) :: EF
  INTEGER(KIND = JPIM) :: JLAYER
END TYPE CMEM_SOILS


TYPE CMEM_VEGET
  REAL(KIND = JPRB) :: T_VEG
  REAL(KIND = JPRB) :: WC_VEG
  REAL(KIND = JPRB) :: SAL_VW
  REAL(KIND = JPRB) :: BJ
  REAL(KIND = JPRB) :: W_EFF(2)
  REAL(KIND = JPRB) :: W_EFFL(2)
  REAL(KIND = JPRB) :: W_EFFH(2)
  REAL(KIND = JPRB) :: A_GEO(2)
  REAL(KIND = JPRB) :: A_GEOL(2)
  REAL(KIND = JPRB) :: A_GEOH(2)
  REAL(KIND = JPRB) :: TAU_VEG(2)
  REAL(KIND = JPRB) :: TAUN
  REAL(KIND = JPRB) :: TTV
  REAL(KIND = JPRB) :: TTH
  REAL(KIND = JPRB) :: TB_VEG(2)
  COMPLEX(KIND = JPRB) :: EPS_VW
END TYPE CMEM_VEGET

TYPE CMEM_ATMOS
  REAL(KIND = JPRB) :: TB_TOA(2)
  REAL(KIND = JPRB) :: TB_TOV(2)
  REAL(KIND = JPRB) :: TB_AU
  REAL(KIND = JPRB) :: TB_AD
  REAL(KIND = JPRB) :: TAU_ATM
  REAL(KIND = JPRB) :: TAIR
  REAL(KIND = JPRB) :: SPRES
  REAL(KIND = JPRB) :: Z
  REAL(KIND = JPRB) :: TWV
  REAL(KIND = JPRB) :: TO2
  REAL(KIND = JPRB), POINTER  :: FZ (:) 
  REAL(KIND = JPRB), POINTER  :: FS_TATM (:,:) 
  REAL(KIND = JPRB), POINTER  :: FS_SPRES (:)
  REAL(KIND = JPRB), POINTER  :: FS_R (:,:) 
  REAL(KIND = JPRB), POINTER  :: R_ATM (:)
  REAL(KIND = JPRB), POINTER  :: Z_ATM (:)
  REAL(KIND = JPRB), POINTER  :: P_ATM (:)
  REAL(KIND = JPRB), POINTER  :: T_ATM (:)
  REAL(KIND = JPRB) :: TC_ATM
  REAL(KIND = JPRB), POINTER  :: RH_ATM (:)
  REAL(KIND = JPRB), POINTER  :: AH (:)
  REAL(KIND = JPRB) :: T_SKY
  REAL(KIND = JPRB) :: RW
END TYPE CMEM_ATMOS



TYPE CMEM_FIELDS

  REAL(KIND = JPRB),POINTER :: FTAIR(:) 
  REAL(KIND = JPRB),POINTER :: FTVEG(:) 
  REAL(KIND = JPRB),POINTER :: FTSKIN(:) 
  REAL(KIND = JPRB),POINTER :: FTLAKE(:)
  REAL(KIND = JPRB),POINTER :: FTSURF(:) 
  REAL(KIND = JPRB),POINTER :: FTL2(:) 
  REAL(KIND = JPRB),POINTER :: FTDEEP(:) 
  REAL(KIND = JPRB),POINTER :: FWC(:)    
  REAL(KIND = JPRB),POINTER :: FWC2(:)  
  REAL(KIND = JPRB),POINTER :: FWC3(:)  
  REAL(KIND = JPRB),POINTER :: FTB_SOIL(:,:)      
  REAL(KIND = JPRB),POINTER :: FTB_TOA(:,:)       
  REAL(KIND = JPRB),POINTER :: FSURF_EMIS(:,:)    
  REAL(KIND = JPRB),POINTER :: FSAND(:)    
  REAL(KIND = JPRB),POINTER :: FCLAY(:)    
  REAL(KIND = JPRB),POINTER :: FRHO_B(:)   
  REAL(KIND = JPRB),POINTER :: FP(:)   
  REAL(KIND = JPRB),POINTER :: FWP(:)  
  REAL(KIND = JPRB),POINTER :: FALPHA(:)  
  REAL(KIND = JPRB),POINTER :: FTEFFC(:,:)  
  REAL(KIND = JPRB),POINTER :: FTAU_ATM(:)  
  REAL(KIND = JPRB),POINTER :: FTB_AU(:)  
  REAL(KIND = JPRB),POINTER :: FTB_AD(:)  
  REAL(KIND = JPRB),POINTER :: FSNOWD(:) 
  REAL(KIND = JPRB),POINTER :: FRSNOW(:) 
  REAL(KIND = JPRB),POINTER :: FLSM(:)   
  INTEGER(KIND=JPIM),POINTER :: FTVL(:)    
  INTEGER(KIND=JPIM),POINTER :: FTVH(:)    
  INTEGER(KIND=JPIM),POINTER :: MASK(:)    
  REAL(KIND = JPRB),POINTER :: FTFRAC(:,:)  
  REAL(KIND = JPRB),POINTER :: FWATER(:)    
  REAL(KIND = JPRB),POINTER :: FS_LAIL(:)  
  !real(kind = jprb),pointer :: fs_laiH(:)  
  REAL(KIND = JPRB),POINTER :: FNRH_L(:)
  REAL(KIND = JPRB),POINTER :: FNRH_H(:)
  REAL(KIND = JPRB),POINTER :: FNRV_L(:)
  REAL(KIND = JPRB),POINTER :: FNRV_H(:)
  REAL(KIND = JPRB),POINTER :: FTAU_VEG(:,:)  
  REAL(KIND = JPRB),POINTER :: FTTH(:,:)
  REAL(KIND = JPRB),POINTER :: FTTV(:,:)
  REAL(KIND = JPRB),POINTER :: FW_EFFL(:,:)
  REAL(KIND = JPRB),POINTER :: FW_EFFH(:,:)
  REAL(KIND = JPRB),POINTER :: FHRMODEL(:,:)
  REAL(KIND = JPRB),POINTER :: FWC_VEG(:,:) 
  REAL(KIND = JPRB),POINTER :: FH(:) 
  REAL(KIND = JPRB),POINTER :: FB(:,:) 
  REAL(KIND = JPRB),POINTER :: FTAUN(:,:) 
  REAL(KIND = JPRB),POINTER :: FSAL_WAT(:) 
  REAL(KIND = JPRB),POINTER :: FTHETA(:) 
  REAL(KIND = JPRB),POINTER :: FCOSTHETA(:) 
  REAL(KIND = JPRB),POINTER :: FSINTHETA(:)
  INTEGER(KIND=JPIM) :: N
  INTEGER(KIND=JPIM) :: JJ
  INTEGER(KIND=JPIM) :: JCMEMTILE
  CHARACTER(LEN=80)  :: CLNAME
     TYPE(CMEM_SOILS):: SOILS
     TYPE(CMEM_VEGET):: VEGET
     TYPE(CMEM_ATMOS):: ATMOS
END TYPE CMEM_FIELDS


END MODULE YOMCMEMTYPES
