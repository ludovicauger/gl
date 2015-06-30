module varno_module
USE PARKIND1 , ONLY : JPIM
implicit none
type odb_varno
   integer(kind=JPIM) :: u                                       = 3   !    upper air u component     
   integer(kind=JPIM) :: v                                       = 4   !    upper air v component     
   integer(kind=JPIM) :: z                                       = 1   !    geopotential              
   integer(kind=JPIM) :: dz                                      = 57  !    thickness                 
   integer(kind=JPIM) :: rh                                      = 29  !    upper air rel. humidity   
   integer(kind=JPIM) :: pwc                                     = 9   !    precipitable water content      
   integer(kind=JPIM) :: rh2m                                    = 58  !    2m rel. humidity          
   integer(kind=JPIM) :: t                                       = 2   !    upper air temperature (K)
   integer(kind=JPIM) :: td                                      = 59  !    upper air dew point (K) 
   integer(kind=JPIM) :: t2m                                     = 39  !    2m temperature (K)           
   integer(kind=JPIM) :: td2m                                    = 40  !    2m dew point (K)             
   integer(kind=JPIM) :: ts                                      = 11  !    surface temperature (K)      
   integer(kind=JPIM) :: ptend                                   = 30  !    pressure tendency         
   integer(kind=JPIM) :: w                                       = 60  !    past weather (w)          
   integer(kind=JPIM) :: ww                                      = 61  !    present weather (ww)      
   integer(kind=JPIM) :: vv                                      = 62  !    visibility                
   integer(kind=JPIM) :: ch                                      = 63  !    type of high clouds (ch)  
   integer(kind=JPIM) :: cm                                      = 64  !    type of middle clouds (cm)   
   integer(kind=JPIM) :: cl                                      = 65  !    type of low clouds (cl)   
   integer(kind=JPIM) :: nh                                      = 66  !    cloud base height (nh)    
   integer(kind=JPIM) :: nn                                      = 67  !    low cloud amount (n)      
   integer(kind=JPIM) :: hshs                                    = 68  !    additional cloud group height (hh)   
   integer(kind=JPIM) :: c                                       = 69  !    additional cloud group type (c)   
   integer(kind=JPIM) :: ns                                      = 70  !    additional cloud group amount (ns)   
   integer(kind=JPIM) :: sdepth                                  = 71  !    snow depth                
   integer(kind=JPIM) :: e                                       = 72  !    state of ground (e)       
   integer(kind=JPIM) :: tgtg                                    = 73  !    ground temperature (tgtg)   
   integer(kind=JPIM) :: spsp1                                   = 74  !    special phenomena (spsp)#1   
   integer(kind=JPIM) :: spsp2                                   = 75  !    special phenomena (spsp)#2   
   integer(kind=JPIM) :: rs                                      = 76  !    ice code type (rs)        
   integer(kind=JPIM) :: eses                                    = 77  !    ice thickness (eses)      
   integer(kind=JPIM) :: is                                      = 78  !    ice (is)                  
   integer(kind=JPIM) :: trtr                                    = 79  !    original time period of rain obs. (trtr)   
   integer(kind=JPIM) :: rr                                      = 80  !    6hr rain (liquid part)    
   integer(kind=JPIM) :: jj                                      = 81  !    max. temperature (jj)     
   integer(kind=JPIM) :: vs                                      = 82  !    ship speed (vs)           
   integer(kind=JPIM) :: ds                                      = 83  !    ship direction (ds)       
   integer(kind=JPIM) :: hwhw                                    = 84  !    wave height               
   integer(kind=JPIM) :: pwpw                                    = 85  !    wave period               
   integer(kind=JPIM) :: dwdw                                    = 86  !    wave direction            
   integer(kind=JPIM) :: gclg                                    = 87  !    general cloud group       
   integer(kind=JPIM) :: rhlc                                    = 88  !    rel. humidity from low clouds      
   integer(kind=JPIM) :: rhmc                                    = 89  !    rel. humidity from middle clouds   
   integer(kind=JPIM) :: rhhc                                    = 90  !    rel. humidity from high clouds     
   integer(kind=JPIM) :: n                                       = 91  !    total amount of clouds    
   integer(kind=JPIM) :: sfall                                   = 92  !    6hr snowfall (solid part of rain)   
   integer(kind=JPIM) :: ps                                      = 110 !    surface pressure          
   integer(kind=JPIM) :: dd                                      = 111 !    wind direction            
   integer(kind=JPIM) :: ff                                      = 112 !    wind force                
   integer(kind=JPIM) :: rawbt                                   = 119 !    brightness temperature (K)
   integer(kind=JPIM) :: rawra                                   = 120 !    raw radiance              
   integer(kind=JPIM) :: satcl                                   = 121 !    cloud amount from satellite   
   integer(kind=JPIM) :: scatss                                  = 122 !    sigma 0   
   integer(kind=JPIM) :: du                                      = 5   !    wind shear (du)   
   integer(kind=JPIM) :: dv                                      = 6   !    wind shear (dv)   
   integer(kind=JPIM) :: u10m                                    = 41  !    10m u component (m/s)
   integer(kind=JPIM) :: v10m                                    = 42  !    10m v component (m/s)  
   integer(kind=JPIM) :: rhlay                                   = 19  !    layer rel. humidity   
   integer(kind=JPIM) :: cllqw                                   = 123 !    cloud liquid water   
   integer(kind=JPIM) :: scatdd                                  = 124 !    ambiguous v component   
   integer(kind=JPIM) :: scatff                                  = 125 !    ambiguous u component   
   integer(kind=JPIM) :: q                                       = 7   !    specific humidity (q)   
   integer(kind=JPIM) :: scatwd                                  = 126 !    ambiguous wind direction   
   integer(kind=JPIM) :: scatws                                  = 127 !    ambiguous wind speed       
   integer(kind=JPIM) :: vsp                                     = 8   !    vertical speed   
   integer(kind=JPIM) :: vt                                      = 56  !    virtual temperature   
   integer(kind=JPIM) :: o3lay                                   = 206 !    layer ozone   
   integer(kind=JPIM) :: height                                  = 156 !    height   
   integer(kind=JPIM) :: onedvar                                 = 215 !    1d-var model level (pseudo)-variable   
   integer(kind=JPIM) :: w2                                      = 160 !    past weather 2 (used in synoptic maps)   
   integer(kind=JPIM) :: cpt                                     = 130 !    characteristic of pressure tendency (used in synoptic maps)   
   integer(kind=JPIM) :: tsts                                    = 12  !    sea water temperature (used in synoptic maps)   
   integer(kind=JPIM) :: refl                                    = 192 !    radar reflectivity  
   integer(kind=JPIM) :: apdss                                   = 128 !    atmospheric path delay in satellite signal   
   integer(kind=JPIM) :: bend_angle                              = 162 !    radio occultation bending angle   
   integer(kind=JPIM) :: los                                     = 187 !    horizontal line-of-sight wind component     
   integer(kind=JPIM) :: aerod                                   = 174 !    aerosol optical depth at 0.55 microns  
   integer(kind=JPIM) :: limb_radiance                           = 163 !    Limb Radiances  
   integer(kind=JPIM) :: chem1                                   = 181 !    chem1: no2/nox   
   integer(kind=JPIM) :: chem2                                   = 182 !    chem2: so2   
   integer(kind=JPIM) :: chem3                                   = 183 !    chem3: so   
   integer(kind=JPIM) :: chem4                                   = 184 !    chem4: hcho   
   integer(kind=JPIM) :: chem5                                   = 185 !    chem5: go3   
   integer(kind=JPIM) :: cod                                     = 175 !    cloud optical depth   
   integer(kind=JPIM) :: rao                                     = 176 !    Ratio of fine mode to total aerosol optical depth at 0.55 microns   
   integer(kind=JPIM) :: od                                      = 177 !    optical depth   
   integer(kind=JPIM) :: rfltnc                                  = 178 !    Aerosol reflectance multi-channel   
   integer(kind=JPIM) :: nsoilm                                  = 179 !    normalized soil moisture  (0-100%) 
   integer(kind=JPIM) :: soilm                                   = 180 !    soil moisture   
   integer(kind=JPIM) :: flgt_phase                              = 201 !    phase of aircraft flight  
   integer(kind=JPIM) :: height_assignment_method                = 211 !   Height assignment method   
   integer(kind=JPIM) :: dopp                                    = 195 !    radar doppler wind   
   integer(kind=JPIM) :: ghg1                                    = 186 !    ghg1: carbon dioxide   
   integer(kind=JPIM) :: ghg2                                    = 188 !    ghg2: methane   
   integer(kind=JPIM) :: ghg3                                    = 189 !    ghg3: nitrous oxide   
   integer(kind=JPIM) :: bt_real                                 = 190 !    brightness temperature real part  
   integer(kind=JPIM) :: bt_imaginary                            = 191 !    brightness temperature imaginary part  
   integer(kind=JPIM) :: prc                                     = 202 !    radar rain rate   
   integer(kind=JPIM) :: lnprc                                   = 203 !    log(radar rain rate mm/h + epsilon)   
   integer(kind=JPIM) :: libksc                                  = 222 !    lidar backscattering  
   integer(kind=JPIM) :: ralt_swh                                = 220 !    significant wave height (m)           
   integer(kind=JPIM) :: ralt_sws                                = 221 !    surface wind speed (m/s)              
   integer(kind=JPIM) :: rawbt_clear                             = 193 !    brightness temperature for clear  (K) 
   integer(kind=JPIM) :: rawbt_cloudy                            = 194 !    brightness temperature for cloudy (K)
   integer(kind=JPIM) :: binary_snow_cover                       = 223 !    binary snow cover (0: no snow / 1: presence of snow)
   integer(kind=JPIM) :: salinity                                = 224 !    ocean salinity (PSU)
   integer(kind=JPIM) :: potential_temp                          = 225 !    potential temperature (Kelvin)
   integer(kind=JPIM) :: humidity_mixing_ratio                   = 226 !  humidity mixing ratio (kg/kg)
   integer(kind=JPIM) :: airframe_icing                          = 227 !  airframe icing
   integer(kind=JPIM) :: turbulence_index                        = 228 !  turbulence index
end type
type(odb_varno)    :: varno
end module varno_module
