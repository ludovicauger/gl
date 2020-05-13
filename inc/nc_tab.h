!
! Template for FA 2 NETCDF translation
!
!TYPE nctrans
!        CHARACTER(LEN=clen)          :: full_name =' ' ! Full FA name
!        CHARACTER(LEN=clen)          :: ncname =' '    ! NETCDF name
!        CHARACTER(LEN=clen)          :: unit =' '      ! Unit as given in NETCDF file
!        CHARACTER(LEN=full_name_len) :: s_name =' '    ! NETCDF standard name
!        CHARACTER(LEN=full_name_len) :: l_name =' '    ! NETCDF long name
!        CHARACTER(LEN=clen)          :: lev_type =' '  ! NETCDF lev type
!        CHARACTER(LEN=clen)          :: positive =' '  ! NETCDF direction of fluxes on output (d|u), when u, flux is multiplied by -1
!END TYPE nctrans
!
!
! Surface and near surface
!
i=i+1
nc_tab( i ) = nctrans('INTSURFGEOPOTENT','phis_i','m2 s-2','surface_geopotential_int','Surface Geopotential Interpolated','','')
i=i+1
nc_tab( i ) = nctrans('SPECSURFGEOPOTEN','phis_s','m2 s-2','surface_geopotential_spec','Surface Geopotential Spectral','','')
i=i+1
nc_tab( i ) = nctrans('SURFIND.TERREMER','sftlf','1','land_area_fraction','Land Area Fraction','','')
i=i+1
nc_tab( i ) = nctrans('MSLPRESSURE','psl','Pa','air_pressure_at_sea_level','Sea Level Pressure','','')
i=i+1
nc_tab( i ) = nctrans('CLSTEMPERATURE','tas','K','air_temperature','Near-Surface Air Temperature','','')
i=i+1
nc_tab( i ) = nctrans('CLSMAXI.TEMPERAT','tasmax','K','air_temperature','Maximum Near-Surface Air Temperature','','')
i=i+1
nc_tab( i ) = nctrans('CLSMINI.TEMPERAT','tasmin','K','air_temperature','Minimum Near-Surface Air Temperature','','')
i=i+1
nc_tab( i ) = nctrans('CLSVENT.G.ZONAL','uas','m s-1','eastward_wind','Eastward Near-Surface Wind Velocity','','')
i=i+1
nc_tab( i ) = nctrans('CLSVENT.G.MER','vas','m s-1','northward_wind','Northward Near-Surface Wind Velocity','','')
i=i+1
nc_tab( i ) = nctrans('CLSVENT.ZONAL','uasm','m s-1','eastward_wind_model',&
 & 'Eastward Near-Surface Wind Velocity in model coordinates','','')
i=i+1
nc_tab( i ) = nctrans('CLSVENT.MERIDIEN','vasm','m s-1','northward_wind_model',&
 & 'Northward Near-Surface Wind Velocity in model coordinates','','')
i=i+1
nc_tab( i ) = nctrans('CLSHUMI.SPECIFIQ','huss','kg kg-1','specific_humidity','Near-Surface Specific Humidity','','')
i=i+1
nc_tab( i ) = nctrans('CLSHUMI.RELATIVE','hurs','1','relative_humidity','Near-Surface Relative Humidity','','')
i=i+1
nc_tab( i ) = nctrans('SURFPRESSION','ps','Pa','surface_air_pressure','Surface Air Pressure','','')
i=i+1
nc_tab( i ) = nctrans('SURFTEMPERATURE','ts_rad','K','radiative_surface_temperature','Radiative Surface Temperature','','')
i=i+1
nc_tab( i ) = nctrans('SURFPREC.EAU.GEC','sr','kg m-2','accumulated_stratiform_rain','Accumulated Stratiform Rain','','')
i=i+1
nc_tab( i ) = nctrans('SURFPREC.EAU.CON','cr','kg m-2','accumulated_convective_rain','Accumulated Convective Rain','','')
i=i+1
nc_tab( i ) = nctrans('SURFPREC.NEI.GEC','ssn','kg m-2','accumulated_stratiform_snow','Accumulated Stratiform Snow','','')
i=i+1
nc_tab( i ) = nctrans('SURFPREC.NEI.CON','csn','kg m-2','accumulated_convective_snow','Accumulated Convective Snow','','')
i=i+1
nc_tab( i ) = nctrans('SURFRESERV.NEIGE','snw','kg m-2','surface_snow_amount','Snow Depth In Liquid Water Equivalent','','')
i=i+1
nc_tab( i ) = nctrans('SURFNEBUL.TOTALE','clt','1','cloud_area_fraction','Total Cloud Fraction','','')
i=i+1
nc_tab( i ) = nctrans('SURFNEBUL.CONVEC','clc','1','convective_cloud_area_fraction','Convective Cloud Fraction','','')
i=i+1
nc_tab( i ) = nctrans('SURFNEBUL.HAUTE','clh','1','cloud_area_fraction_in_atmosphere_layer','High Cloud Cover','','')
i=i+1
nc_tab( i ) = nctrans('SURFNEBUL.MOYENN','clm','1','cloud_area_fraction_in_atmosphere_layer','Medium Cloud Cover','','')
i=i+1
nc_tab( i ) = nctrans('SURFNEBUL.BASSE','cll','1','cloud_area_fraction_in_atmosphere_layer','Low Cloud Cover','','')
i=i+1
nc_tab( i ) = nctrans('ATMONEBUL.TOTALE','clt_acc','s','accumulated_cloud_area_fraction','Accumulated Total Cloud Fraction','','')
i=i+1
nc_tab( i ) = nctrans('ATMONEBUL.HAUTE','clh_acc','s','accumulated_cloud_area_fraction_in_atmosphere_layer',&
 & 'Accumulated High Cloud Fraction','','')
i=i+1
nc_tab( i ) = nctrans('ATMONEBUL.MOYENN','clm_acc','s','accumulated_cloud_area_fraction_in_atmosphere_layer',&
 & 'Accumulated Medium Cloud Fraction','','')
i=i+1
nc_tab( i ) = nctrans('ATMONEBUL.BASSE','cll_acc','s','accumulated_cloud_area_fraction_in_atmosphere_layer',&
 & 'Accumulated Low Cloud Fraction','','')
i=i+1
nc_tab( i ) = nctrans('CLSU.RAF.MOD.XFU','ugsm','m s-1','eastward_wind_speed_of_gust_model',&
 & 'Eastward Near-Surface Wind Gust Velocity in model coordinates','','')
i=i+1
nc_tab( i ) = nctrans('CLSV.RAF.MOD.XFU','vgsm','m s-1','northward_wind_speed_of_gust_model',&
 &'Northward Near-Surface Wind Gust Velocity in model coordinates','','')
i=i+1
nc_tab( i ) = nctrans('CLSRAFALES.POS','wsgsmax','m s-1','max_near_surface_wind_speed_of_gust',&
 &'Maximum Near Surface Wind Speed of Gust','')
i=i+1
nc_tab( i ) = nctrans('SURFTENS.TURB.ZO','tauu','kg m-1 s-1','accumulated_surface_downward_eastward_stress_model_coordinates',&
 &'Accumulated Surface Downward Eastward Stress in model coordinates','','d')
i=i+1
nc_tab( i ) = nctrans('SURFTENS.TURB.ME','tauv','kg m-1 s-1','accumulated_surface_downward_northward_stress_model_coordinates',&
 &'Accumulated Surface Downward Northward Stress in model coordinates','','d')
i=i+1
nc_tab( i ) = nctrans('SURFFLU.RAY.THER','rlns','J m-2','accumulated_surface_net_longwave_flux_in_air',&
 &'Accumulated Surface Net Longwave Radiation','','d')
i=i+1
nc_tab( i ) = nctrans('SURFFLU.RAY.SOLA','rsns','J m-2','accumulated_surface_net_shortwave_flux_in_air',&
 &'Accumulated Surface Net Shortwave Radiation','','d')
i=i+1
nc_tab( i ) = nctrans('SURFDIR NORM IRR','rids','J m-2','accumulated_surface_direct_normal_irradiance',&
 &'Accumulated Surface Direct Normal Irradiance','','d')
i=i+1
nc_tab( i ) = nctrans('SURFRAYT DIR SUR','rsdsdir','J m-2','accumulated_surface_downwelling_direct_shortwave_flux_in_air',&
 &'Accumulated Surface Downwelling Direct Shortwave Radiation','','d')
i=i+1
nc_tab( i ) = nctrans('SURFRAYT THER DE','rlds','J m-2','accumulated_surface_downwelling_longwave_flux_in_air',&
 &'Accumulated Surface Downwelling Longwave Radiation','','d')
i=i+1
nc_tab( i ) = nctrans('SURFRAYT SOLA DE','rsds','J m-2','accumulated_surface_downwelling_shortwave_flux_in_air',&
 &'Accumulated Surface Downwelling Shortwave Radiation','','d')
i=i+1
nc_tab( i ) = nctrans('SURFRAYT THER CL','rlnscs','J m-2','accumulated_surface_net_longwave_flux_in_air_assuming_clear_sky',&
 &'Accumulated Surface Net Clear-Sky Longwave Radiation','','d')
i=i+1
nc_tab( i ) = nctrans('SURFRAYT SOL CL','rsnscs','J m-2','accumulated_surface_net_shortwave_flux_in_air_assuming_clear_sky',&
 &'Accumulated Surface Net Clear-Sky Shortwave Radiation','','d')
i=i+1
nc_tab( i ) = nctrans('SURFFLU.CHA.SENS','hfss','J m-2','accumulated_surface_upward_sensible_heat_flux',&
 &'Accumulated Surface Upward Sensible Heat Flux','','u')
i=i+1
nc_tab( i ) = nctrans('SURFCHAL LATENTE','hfls','J m-2','accumulated_surface_upward_latent_heat_flux',&
 &'Accumulated Surface Upward Latent Heat Flux','','u')
i=i+1
nc_tab( i ) = nctrans('SURFFLU.LAT.MEVA','hfls_eva','J m-2','accumulated_surface_upward_latent_heat_flux_evaporation',&
 &'Accumulated Surface Upward Latent Heat Flux Of Evaporation','','u')
i=i+1
nc_tab( i ) = nctrans('SURFFLU.LAT.MSUB','hfls_sbl','J m-2','accumulated_surface_upward_latent_heat_flux_sublimation',&
 &'Accumulated Surface Upward Latent Heat Flux Of Sublimation','','u')
i=i+1
nc_tab( i ) = nctrans('SURFFLU.MEVAP.EA','evspsbl','kg m-2','accumulated_water_evaporation_flux',&
 &'Accumulated Surface Water Evaporation Flux','','')
i=i+1
nc_tab( i ) = nctrans('SURFFLU.MSUBL.NE','sbl_snow','kg m-2','accumulated_surface_snow_sublimation_flux',&
 &'Accumulated Surface Snow Sublimation Flux','','')

! Arome specific
i=i+1
nc_tab( i ) = nctrans('SURFACCPLUIE','prrain','kg m-2','rainfall_amount','Accumulated Rain','','')
i=i+1
nc_tab( i ) = nctrans('SURFACCNEIGE','prsnow','kg m-2','snowfall_amount','Accumulated Snow','','')
i=i+1
nc_tab( i ) = nctrans('SURFACCGRAUPEL','prgrpl','kg m-2','graupel_amount','Accumulated Graupel','','')
i=i+1
nc_tab( i ) = nctrans('SURFACCHAIL','prha','kg m-2','hail_amount','Accumulated Hail','','')

!
! 2D diagnostic
!
i=i+1
nc_tab( i ) = nctrans('SURFCAPE.MOD.XFU','mcape','J kg-1','atmosphere_convective_available_potential_energy',&
 &'Atmosphere Convective Available Potential Energy SURFCAPE.MOD.XFU','','')
i=i+1
nc_tab( i ) = nctrans('SURFCAPE.POS.F00','cape','J kg-1','atmosphere_convective_available_potential_energy',&
 &'Atmosphere Convective Available Potential Energy','','')
i=i+1
nc_tab( i ) = nctrans('SURFCIEN.POS.F00','cin','J kg-1','atmosphere_convective_inhibition',&
 &'Atmosphere Convective Inhibition','','')
i=i+1
nc_tab( i ) = nctrans('CAPE.POS','pcape','J kg-1','postprocessed_cape','Postprocessed CAPE','')
i=i+1
nc_tab( i ) = nctrans('CIEN.POS','pcin','J kg-1','postprocessed cin','Postprocessed CIN','')
i=i+1
nc_tab( i ) = nctrans('CLPMHAUT.MOD.XFU','zmla','m','atmosphere_boundary_layer_thickness','Boundary Layer Height','','')
i=i+1
nc_tab( i ) = nctrans('SURFTOT.WAT.VAPO','prw','kg m-2','atmosphere_water_vapor_content','Water Vapor Path','','')


!
! Top Of Atmosphere
!

i=i+1
nc_tab( i ) = nctrans('TOPRAYT DIR SOM','rsdt','J m-2','accumulated_toa_incoming_shortwave_flux',&
 &'Accumulated TOA Incident Shortwave Radiation','','d')
i=i+1
nc_tab( i ) = nctrans('SOMMFLU.RAY.SOLA','rsnt','J m-2','accumulated_toa_net_shortwave_flux',&
 &'Accumulated TOA Net Shortwave Radiation','','d')
i=i+1
nc_tab( i ) = nctrans('SOMMFLU.RAY.THER','rlnt','J m-2','accumulated_toa_net_longwave_flux',&
 &'Accumulated TOA Net Longwave Radiation','','d')
i=i+1
nc_tab( i ) = nctrans('S001RAYT THER CL','rlntcs_1','J m-2','TOA LW clear sky radiation','','d')
i=i+1
nc_tab( i ) = nctrans('S001RAYT SOL CL','rsntcs_1','J m-2','TOA SW clear sky radiation','d')
i=i+1
nc_tab( i ) = nctrans('SOMMRAYT SOL CL','rsntcs','J m-2','accumulated_clear_sky_toa_net_shortwave_flux', &
                      'Accumulated Clear Sky TOA Net Shortwave Radiation','','d')
i=i+1
nc_tab( i ) = nctrans('SOMMRAYT THER CL','rlntcs','J m-2','accumulated_clear_sky_toa_net_longwave_flux', &
                      'Accumulated Clear Sky TOA Net Longwave Radiation','','d')


!
! SURFEX
!

i=i+1
nc_tab( i ) = nctrans('ZON10M','uas','m s-1','eastward_wind','Eastward Near-Surface Wind Velocity','','')
i=i+1
nc_tab( i ) = nctrans('MER10M','vas','m s-1','northward_wind','Northward Near-Surface Wind Velocity','','')
i=i+1
nc_tab( i ) = nctrans('W10M','sfcWind','m s-1','wind_speed','Near-Surface Wind Speed','','')
i=i+1
nc_tab( i ) = nctrans('W10MMAX','sfcWindmax','m s-1','wind_speed','Maximum Near-Surface Wind Speed','','')
i=i+1
nc_tab( i ) = nctrans('T2MMAX','tasmax','K','air_temperature','Maximum Near-Surface Air Temperature','','')
i=i+1
nc_tab( i ) = nctrans('T2MMIN','tasmin','K','air_temperature','Minimum Near-Surface Air Temperature','','')
i=i+1
nc_tab( i ) = nctrans('T2M','tas','K','air_temperature','Near-Surface Air Temperature','','')
i=i+1
nc_tab( i ) = nctrans('TS','ts','K','surface_temperature','Surface Temperature','','')
i=i+1
nc_tab( i ) = nctrans('TSRAD','ts_rad','K','radiative_surface_temperature','Radiative Surface Temperature','','')
i=i+1
nc_tab( i ) = nctrans('Q2M','huss','kg kg-1','specific_humidity','Near-surface Specific Humidity','','')
i=i+1
nc_tab( i ) = nctrans('HU2M','hurs','1','relative_humidity','Near-surface Relative Humidity','','')
i=i+1
nc_tab( i ) = nctrans('HU2MMIN','hursmin','1','relative_humidity','Minimum Near-surface Relative Humidity','','')
i=i+1
nc_tab( i ) = nctrans('HU2MMAX','hursmax','1','relative_humidity','Maximum Near-surface Relative Humidity','','')
i=i+1
nc_tab( i ) = nctrans('SWUC','rsus','J m-2','accumulated_surface_upwelling_shortwave_flux_in_air',&
 &'Accumulated Surface Upwelling Shortwave Radiation','','')
i=i+1
nc_tab( i ) = nctrans('LWUC','rlus','J m-2','accumulated_surface_upwelling_longwave_flux_in_air',&
 &'Accumulated Surface Upwelling Longwave Radiation','','')
i=i+1
nc_tab( i ) = nctrans('LWDC','rlds','J m-2','accumulated_surface_downwelling_longwave_flux_in_air',&
 &'Accumulated Surface Downwelling Longwave Radiation','','')
i=i+1
nc_tab( i ) = nctrans('SWDC','rsds','J m-2','accumulated_surface_downwelling_shortwave_flux_in_air',&
 &'Accumulated Surface Downwelling Shortwave Radiation','','')
i=i+1
nc_tab( i ) = nctrans('HC','hfss','J m-2','accumulated_surface_upward_sensible_heat_flux',&
 &'Accumulated Surface Upward Sensible Heat Flux','','')
i=i+1
nc_tab( i ) = nctrans('LEC','hfls','J m-2','accumulated_surface_upward_latent_heat_flux',&
 &'Accumulated Surface Upward latent heat flux','','')
i=i+1
nc_tab( i ) = nctrans('RNC','rns','J m-2','accumulated_surface_net_radiation','Accumulated Surface Net Radiation','','')
i=i+1
nc_tab( i ) = nctrans('FMUC','tauu','kg m-1 s-1','accumulated_surface_downward_eastward_wind_stress',&
 &'Accumulated Surface Downward Eastward Wind Stress','','d')
i=i+1
nc_tab( i ) = nctrans('FMVC','tauv','kg m-1 s-1','accumulated_surface_downward_northward_wind_stress',&
 &'Accumulated Surface Downward Northward Wind Stress','','d')
i=i+1
nc_tab( i ) = nctrans('H','hfssi','J m-2 s-1','instantaneous_surface_upward_sensible_heat_flux',&
 &'Accumulated Surface Upward Sensible Heat Flux','','')
i=i+1
nc_tab( i ) = nctrans('LE','hflsi','J m-2 s-1','instantaneous_surface_upward_latent_heat_flux',&
 &'Accumulated Surface Upward latent heat flux','','')
i=i+1
nc_tab( i ) = nctrans('RN','rnsi','J m-2 s-1','instantaneous_surface_net_radiation','Accumulated Surface Net Radiation','','')
i=i+1
nc_tab( i ) = nctrans('FMU','tauui','kg m-1 s-2','instantaneous_surface_downward_eastward_wind_stress',&
 &'Accumulated Surface Downward Eastward Wind Stress','','d')
i=i+1
nc_tab( i ) = nctrans('FMV','tauvi','kg m-1 s-2','instantaneous_surface_downward_northward_wind_stress',&
 &'Accumulated Surface Downward Northward Wind Stress','','d')
i=i+1
nc_tab( i ) = nctrans('CD','cddr','-','drag_coefficient_for_momentum','Drag coefficient for momentum','','')
i=i+1
nc_tab( i ) = nctrans('CE','cedr','-','drag_coefficient_for_humidity','Drag coefficient for humidity','','')
i=i+1
nc_tab( i ) = nctrans('CH','chdr','-','drag_coefficient_for_heat','Drag coefficient for heat','','')
i=i+1
nc_tab( i ) = nctrans('GFLUXC','gfl','J m-2','accumulated_ground_conduct_flux','Accumulated Surface Conduct Flux','','')
i=i+1
nc_tab( i ) = nctrans('GFLUX','gfli','J m-2 s-1','instantaneous_ground_conduct_flux','Instantaneous Surface Conduct Flux','','')
i=i+1
nc_tab( i ) = nctrans('Z0','z0','m','surface_roughness_length','Surface Roughness Length','','')
i=i+1
nc_tab( i ) = nctrans('Z0H','z0h','m','surface_roughness_length_for_heat_in_air','Surface Roughness Length For Heat In Air','','')
i=i+1
nc_tab( i ) = nctrans('ZS','orog','m','surface_altitude','Geometrical Height','','')
i=i+1
nc_tab( i ) = nctrans('FRAC_SEA','sftof','1','sea_area_fraction','Sea Area Fraction','','')
i=i+1
nc_tab( i ) = nctrans('FRAC_WATER','sftwf','1','inland_water_area_fraction','Inland Water Area Fraction','','')
i=i+1
nc_tab( i ) = nctrans('FRAC_NATURE','sftnf','1','nature_area_fraction','Nature Area Fraction','','')
i=i+1
nc_tab( i ) = nctrans('FRAC_TOWN','sfttf','1','town_area_fraction','Town Area Fraction','','')
i=i+1
nc_tab( i ) = nctrans('RI','rin','-','Richardson_number','Richardson Number','','')
i=i+1
nc_tab( i ) = nctrans('EMIS','emis','1','surface_emissivity','Surface Emissivity','','')

! Ecoclimap

i=i+1
nc_tab( i ) = nctrans('COVER001','lsm','-','land_sea_mask','Land Sea Mask','')

! Layers

i=i+1
nc_tab( i ) = nctrans('TG1','tg_L01','K','soil_temperature','Soil Layer 1 Temperature','X','')
i=i+1
nc_tab( i ) = nctrans('TG2','tg_L02','K','soil_temperature','Soil Layer 2 Temperature','X','')
i=i+1
nc_tab( i ) = nctrans('TG3','tg_L03','K','soil_temperature','Soil Layer 3 Temperature','X','')
i=i+1
nc_tab( i ) = nctrans('TG4','tg_L04','K','soil_temperature','Soil Layer 4 Temperature','X','')
i=i+1
nc_tab( i ) = nctrans('TG5','tg_L05','K','soil_temperature','Soil Layer 5 Temperature','X','')
i=i+1
nc_tab( i ) = nctrans('TG6','tg_L06','K','soil_temperature','Soil Layer 6 Temperature','X','')
i=i+1
nc_tab( i ) = nctrans('TG7','tg_L07','K','soil_temperature','Soil Layer 7 Temperature','X','')
i=i+1
nc_tab( i ) = nctrans('TG8','tg_L08','K','soil_temperature','Soil Layer 8 Temperature','X','')
i=i+1
nc_tab( i ) = nctrans('TG9','tg_L09','K','soil_temperature','Soil Layer 9 Temperature','X','')
i=i+1
nc_tab( i ) = nctrans('TG10','tg_L10','K','soil_temperature','Soil Layer 10 Temperature','X','')
i=i+1
nc_tab( i ) = nctrans('TG11','tg_L11','K','soil_temperature','Soil Layer 11 Temperature','X','')
i=i+1
nc_tab( i ) = nctrans('TG12','tg_L12','K','soil_temperature','Soil Layer 12 Temperature','X','')
i=i+1
nc_tab( i ) = nctrans('TG13','tg_L13','K','soil_temperature','Soil Layer 13 Temperature','X','')
i=i+1
nc_tab( i ) = nctrans('TG14','tg_L14','K','soil_temperature','Soil Layer 14 Temperature','X','')
i=i+1
nc_tab( i ) = nctrans('WG1','wsa_L01','m3 m-3','volume_fraction_of_liquid_water_in_soil_layer',&
 &'Volume Fraction Of Liquid Water In Soil Layer 1','x','')
i=i+1
nc_tab( i ) = nctrans('WG2','wsa_L02','m3 m-3','volume_fraction_of_liquid_water_in_soil_layer',&
 &'Volume Fraction Of Liquid Water In Soil Layer 2','X','')
i=i+1
nc_tab( i ) = nctrans('WG3','wsa_L03','m3 m-3','volume_fraction_of_liquid_water_in_soil_layer',&
 &'Volume Fraction Of Liquid Water In Soil Layer 3','X','')
i=i+1
nc_tab( i ) = nctrans('WG4','wsa_L04','m3 m-3','volume_fraction_of_liquid_water_in_soil_layer',&
 &'Volume Fraction Of Liquid Water In Soil Layer 4','X','')
i=i+1
nc_tab( i ) = nctrans('WG5','wsa_L05','m3 m-3','volume_fraction_of_liquid_water_in_soil_layer',&
 &'Volume Fraction Of Liquid Water In Soil Layer 5','X','')
i=i+1
nc_tab( i ) = nctrans('WG6','wsa_L06','m3 m-3','volume_fraction_of_liquid_water_in_soil_layer',&
 &'Volume Fraction Of Liquid Water In Soil Layer 6','X','')
i=i+1
nc_tab( i ) = nctrans('WG7','wsa_L07','m3 m-3','volume_fraction_of_liquid_water_in_soil_layer',&
 &'Volume Fraction Of Liquid Water In Soil Layer 7','X','')
i=i+1
nc_tab( i ) = nctrans('WG8','wsa_L08','m3 m-3','volume_fraction_of_liquid_water_in_soil_layer',&
 &'Volume Fraction Of Liquid Water In Soil Layer 8','X','')
i=i+1
nc_tab( i ) = nctrans('WG9','wsa_L09','m3 m-3','volume_fraction_of_liquid_water_in_soil_layer',&
 &'Volume Fraction Of Liquid Water In Soil Layer 9','X','')
i=i+1
nc_tab( i ) = nctrans('WG10','wsa_L10','m3 m-3','volume_fraction_of_liquid_water_in_soil_layer',&
 &'Volume Fraction Of Liquid Water In Soil Layer 10','X','')
i=i+1
nc_tab( i ) = nctrans('WG11','wsa_L11','m3 m-3','volume_fraction_of_liquid_water_in_soil_layer',&
 &'Volume Fraction Of Liquid Water In Soil Layer 11','X','')
i=i+1
nc_tab( i ) = nctrans('WG12','wsa_L12','m3 m-3','volume_fraction_of_liquid_water_in_soil_layer',&
 &'Volume Fraction Of Liquid Water In Soil Layer 12','X','')
i=i+1
nc_tab( i ) = nctrans('WG13','wsa_L13','m3 m-3','volume_fraction_of_liquid_water_in_soil_layer',&
 &'Volume Fraction Of Liquid Water In Soil Layer 13','X','')
i=i+1
nc_tab( i ) = nctrans('WG14','wsa_L14','m3 m-3','volume_fraction_of_liquid_water_in_soil_layer',&
 &'Volume Fraction Of Liquid Water In Soil Layer 14','X','')
i=i+1
nc_tab( i ) = nctrans('WGI1','isa_L01','m3 m-3','volume_fraction_of_frozen_water_in_soil_layer',&
 &'Volume Fraction Of Frozen Water In Soil Layer 1','X','')
i=i+1
nc_tab( i ) = nctrans('WGI2','isa_L02','m3 m-3','volume_fraction_of_frozen_water_in_soil_layer',&
 &'Volume Fraction Of Frozen Water In Soil Layer 2','X','')
i=i+1
nc_tab( i ) = nctrans('WGI3','isa_L03','m3 m-3','volume_fraction_of_frozen_water_in_soil_layer',&
 &'Volume Fraction Of Frozen Water In Soil Layer 3','X','')
i=i+1
nc_tab( i ) = nctrans('WGI4','isa_L04','m3 m-3','volume_fraction_of_frozen_water_in_soil_layer',&
 &'Volume Fraction Of Frozen Water In Soil Layer 4','X','')
i=i+1
nc_tab( i ) = nctrans('WGI5','isa_L05','m3 m-3','volume_fraction_of_frozen_water_in_soil_layer',&
 &'Volume Fraction Of Frozen Water In Soil Layer 5','X','')
i=i+1
nc_tab( i ) = nctrans('WGI6','isa_L06','m3 m-3','volume_fraction_of_frozen_water_in_soil_layer',&
 &'Volume Fraction Of Frozen Water In Soil Layer 6','X','')
i=i+1
nc_tab( i ) = nctrans('WGI7','isa_L07','m3 m-3','volume_fraction_of_frozen_water_in_soil_layer',&
 &'Volume Fraction Of Frozen Water In Soil Layer 7','X','')
i=i+1
nc_tab( i ) = nctrans('WGI8','isa_L08','m3 m-3','volume_fraction_of_frozen_water_in_soil_layer',&
 &'Volume Fraction Of Frozen Water In Soil Layer 8','X','')
i=i+1
nc_tab( i ) = nctrans('WGI9','isa_L09','m3 m-3','volume_fraction_of_frozen_water_in_soil_layer',&
 &'Volume Fraction Of Frozen Water In Soil Layer 9','X','')
i=i+1
nc_tab( i ) = nctrans('WGI10','isa_L10','m3 m-3','volume_fraction_of_frozen_water_in_soil_layer',&
 &'Volume Fraction Of Frozen Water In Soil Layer 10','X','')
i=i+1
nc_tab( i ) = nctrans('WGI11','isa_L11','m3 m-3','volume_fraction_of_frozen_water_in_soil_layer',&
 &'Volume Fraction Of Frozen Water In Soil Layer 11','X','')
i=i+1
nc_tab( i ) = nctrans('WGI12','isa_L12','m3 m-3','volume_fraction_of_frozen_water_in_soil_layer',&
 &'Volume Fraction Of Frozen Water In Soil Layer 12','X','')
i=i+1
nc_tab( i ) = nctrans('WGI13','isa_L13','m3 m-3','volume_fraction_of_frozen_water_in_soil_layer',&
 &'Volume Fraction Of Frozen Water In Soil Layer 13','X','')
i=i+1
nc_tab( i ) = nctrans('WGI14','isa_L14','m3 m-3','volume_fraction_of_frozen_water_in_soil_layer',&
 &'Volume Fraction Of Frozen Water In Soil Layer 14','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI1','tswi_L01','-','total_soil_wetness_index','Total Soil Wetness Index Layer 1','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI2','tswi_L02','-','total_soil_wetness_index','Total Soil Wetness Index Layer 2','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI3','tswi_L03','-','total_soil_wetness_index','Total Soil Wetness Index Layer 3','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI4','tswi_L04','-','total_soil_wetness_index','Total Soil Wetness Index Layer 4','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI5','tswi_L05','-','total_soil_wetness_index','Total Soil Wetness Index Layer 5','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI6','tswi_L06','-','total_soil_wetness_index','Total Soil Wetness Index Layer 6','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI7','tswi_L07','-','total_soil_wetness_index','Total Soil Wetness Index Layer 7','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI8','tswi_L08','-','total_soil_wetness_index','Total Soil Wetness Index Layer 8','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI9','tswi_L09','-','total_soil_wetness_index','Total Soil Wetness Index Layer 9','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI10','tswi_L10','-','total_soil_wetness_index','Total Soil Wetness Index Layer 10','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI11','tswi_L11','-','total_soil_wetness_index','Total Soil Wetness Index Layer 11','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI12','tswi_L12','-','total_soil_wetness_index','Total Soil Wetness Index Layer 12','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI13','tswi_L13','-','total_soil_wetness_index','Total Soil Wetness Index Layer 13','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI14','tswi_L14','-','total_soil_wetness_index','Total Soil Wetness Index Layer 14','X','')
i=i+1
nc_tab( i ) = nctrans('TICE_1','ti_L01','K','ice_temperature','Ice Layer 1 Temperature','X','')
i=i+1
nc_tab( i ) = nctrans('TICE_2','ti_L02','K','ice_temperature','Ice Layer 2 Temperature','X','')
i=i+1
nc_tab( i ) = nctrans('TICE_3','ti_L03','K','ice_temperature','Ice Layer 3 Temperature','X','')
i=i+1
nc_tab( i ) = nctrans('TICE_4','ti_L04','K','ice_temperature','Ice Layer 4 Temperature','X','')
i=i+1
nc_tab( i ) = nctrans('WSNOW_VEG1','snrl_L01','kg m-2','snow_reservoir','Snow Reservoir over Land Layer 1','X','')
i=i+1
nc_tab( i ) = nctrans('RSNOW_VEG1','rsnl_L01','kg m-3','snow_density','Snow density over Land Layer 1','X','')
i=i+1
nc_tab( i ) = nctrans('WSN_VEG1','snrl_L01','kg m-2','snow_reservoir','Snow Reservoir over Land Layer 1','X','')
i=i+1
nc_tab( i ) = nctrans('RSN_VEG1','rsnl_L01','kg m-3','snow_density','Snow density over Land Layer 1','X','')
i=i+1
nc_tab( i ) = nctrans('ASN_VEG','asnl_L01','kg m-3','snow_albedo','Snow albedo over Land','X','')
i=i+1
nc_tab( i ) = nctrans('WR','wr','unknown','canopy_liquid_water_amount','Liquid Water Retained By Foliage','X','')

! ISBA

i=i+1
nc_tab( i ) = nctrans('T2M_ISBA','tas_nature','K','near_surface_land_temperature','Near Surface Land Temperature','','')
i=i+1
nc_tab( i ) = nctrans('T2MMIN_ISBA','tasmin_nature','K','near_surface_land_temperature',&
 &'Minimum Near Surface Land Temperature','','')
i=i+1
nc_tab( i ) = nctrans('T2MMAX_ISBA','tasmax_nature','K','near_surface_land_temperature',&
 &'Maximum Near Surface Land Temperature','','')
i=i+1
nc_tab( i ) = nctrans('ZON10M_ISBA','uas_isba','m s-1','eastward_wind_over_land','Eastward Wind Over Land','','')
i=i+1
nc_tab( i ) = nctrans('MER10M_ISBA','vas_isba','m s-1','northward_wind_over_land','Northward Wind Over Land','','')
i=i+1
nc_tab( i ) = nctrans('Q2M_ISBA','huss_nature','kg kg-1','specific_humidity','Near-surface Specific Humidity Over Land','','')
i=i+1
nc_tab( i ) = nctrans('HU2M_ISBA','hurs_nature','1','relative_humidity','Near-surface Relative humidity Over Land','','')
i=i+1
nc_tab( i ) = nctrans('TS_ISBA','ts_nature','K','surface_land_temperature','Surface Temperature over Land','','')
i=i+1
nc_tab( i ) = nctrans('W10M_ISBA','sfcWindl','m s-1','wind_speed','Near-surface Wind Speed Over Land','','')
i=i+1
nc_tab( i ) = nctrans('W10MMAX_ISBA','sfcWindmaxl','m s-1','wind_speed','Maximum Near-surface Wind Speed Over Land','','')
i=i+1
nc_tab( i ) = nctrans('PSN_ISBA','sncl','1','surface_snow_area_fraction_over_land','Snow Area Fraction Over Land','','')
i=i+1
nc_tab( i ) = nctrans('PSNG_ISBA','sncg','1','surface_snow_area_fraction_over_ground','Snow Area Fraction Over Ground','','')
i=i+1
nc_tab( i ) = nctrans('PSNV_ISBA','sncv','1','surface_snow_area_fraction_over_vegetation','Snow Area Fraction Over Veg','','')
i=i+1
nc_tab( i ) = nctrans('TALB_ISBA','albl','-','surface_total_albedo','Surface Total Albedo Over Land','','')
i=i+1
nc_tab( i ) = nctrans('WSNOW_T_ISBA','snrl','kg m-2','total_snow_reservoir','Total Snow Reservoir over Land','','')
i=i+1
nc_tab( i ) = nctrans('DSNOW_T_ISBA','sndl','m','snow_depth_land','Snow Depth Over Land','','')
i=i+1
nc_tab( i ) = nctrans('TSWI_T_ISBA','tswi','-','total_soil_wetness_index','Total Soil Wetness Index','','')
i=i+1
nc_tab( i ) = nctrans('WGTOT_T_ISBA','mrso','kg m-2','soil_moisture_content','Soil Moisture Content','','')
i=i+1
nc_tab( i ) = nctrans('WGI_T_ISBA','mrfso','kg m-2','total_ice_content','Total Ice Content over the soil column','','')
i=i+1
nc_tab( i ) = nctrans('RNC_ISBA','rnsl','J m-2','accumulated_surface_net_radiation','Accumulated Surface Net Radiation Land','','')
i=i+1
nc_tab( i ) = nctrans('SWUC_ISBA','rsusl','J m-2','accumulated_surface_upwelling_shortwave_flux_in_air',&
 &'Accumulated Surface Upwelling Shortwave Radiation Over Land','','')
i=i+1
nc_tab( i ) = nctrans('LWUC_ISBA','rlusl','J m-2','accumulated_surface_upwelling_longwave_flux_in_air',&
 &'Accumulated Surface Upwelling Longwave Radiation Over Land','','')
i=i+1
nc_tab( i ) = nctrans('LWDC_ISBA','rldsl','J m-2','accumulated_surface_downwelling_longwave_flux_in_air',&
 &'Accumulated Surface Downwelling Longwave Radiation Over Land','','')
i=i+1
nc_tab( i ) = nctrans('SWDC_ISBA','rsdsl','J m-2','accumulated_surface_downwelling_shortwave_flux_in_air',&
 &'Accumulated Surface Downwelling Shortwave Radiation Over Land','','')
i=i+1
nc_tab( i ) = nctrans('HC_ISBA','hfssl','J m-2','surface_upward_sensible_heat_flux',&
 &'Accumulated Surface Upward Sensible Heat Flux Over Land','','')
i=i+1
nc_tab( i ) = nctrans('LEC_ISBA','hflsl','J m-2','surface_upward_latent_heat_flux',&
 &'Accumulated Surface Upward latent heat flux Over Land','','')
i=i+1
nc_tab( i ) = nctrans('RUNOFFC_ISBA','mrros','kg m-2','accumulated_surface_runoff_flux','Accumulated Surface Runoff','','')
i=i+1
nc_tab( i ) = nctrans('DRAINC_ISBA','mrrod','kg m-2','accumulated_subsurface_runoff_flux','Accumulated Subsurface Runoff','','')
i=i+1
nc_tab( i ) = nctrans('EVAPC_ISBA','evspsbl','kg m-2','accumulated_evapotranspiration_land',&
 &'Accumulated Evapotranspiration Land','','')
i=i+1
nc_tab( i ) = nctrans('SNOMLTC_ISBA','snm','kg m-2 s-1','accumulated_snow_melt_flux','Accumulated Snow Melt Flux','','')
i=i+1
nc_tab( i ) = nctrans('TSWI_R_ISBA','tswir','-','total_soil_wetness_index_root_zone',&
 &'total soil wetness index over the root zone','')
i=i+1
nc_tab( i ) = nctrans('WGTOT_R_ISBA','twcr','kg m-2','total_water_content_root_zone',&
 &'total water content (liquid+solid) over the root zone','')
i=i+1
nc_tab( i ) = nctrans('WGI_R_ISBA','ticr','kg m-2','total_ice_content_root_zone',&
 &'total ice content (solid) over the root zone','')
i=i+1
nc_tab( i ) = nctrans('FMUC_ISBA','tauu','kg m-1 s-1','accumulated_surface_downward_eastward_wind_stress',&
 &'Accumulated Surface Downward Eastward Wind Stress','','d')
i=i+1
nc_tab( i ) = nctrans('FMVC_ISBA','tauv','kg m-1 s-1','accumulated_surface_downward_northward_wind_stress',&
 &'Accumulated Surface Downward Northward Wind Stress','','d')

! Layers (isba)

i=i+1
nc_tab( i ) = nctrans('TG1_ISBA','tgl_L01','K','soil_temperature','Soil Layer 1 Temperature Land','X','')
i=i+1
nc_tab( i ) = nctrans('TG2_ISBA','tgl_L02','K','soil_temperature','Soil Layer 2 Temperature Land','X','')
i=i+1
nc_tab( i ) = nctrans('TG3_ISBA','tgl_L03','K','soil_temperature','Soil Layer 3 Temperature Land','X','')
i=i+1
nc_tab( i ) = nctrans('TG4_ISBA','tgl_L04','K','soil_temperature','Soil Layer 4 Temperature Land','X','')
i=i+1
nc_tab( i ) = nctrans('TG5_ISBA','tgl_L05','K','soil_temperature','Soil Layer 5 Temperature Land','X','')
i=i+1
nc_tab( i ) = nctrans('TG6_ISBA','tgl_L06','K','soil_temperature','Soil Layer 6 Temperature Land','X','')
i=i+1
nc_tab( i ) = nctrans('TG7_ISBA','tgl_L07','K','soil_temperature','Soil Layer 7 Temperature Land','X','')
i=i+1
nc_tab( i ) = nctrans('TG8_ISBA','tgl_L08','K','soil_temperature','Soil Layer 8 Temperature Land','X','')
i=i+1
nc_tab( i ) = nctrans('TG9_ISBA','tgl_L09','K','soil_temperature','Soil Layer 9 Temperature Land','X','')
i=i+1
nc_tab( i ) = nctrans('TG10_ISBA','tgl_L10','K','soil_temperature','Soil Layer 10 Temperature Land','X','')
i=i+1
nc_tab( i ) = nctrans('TG11_ISBA','tgl_L11','K','soil_temperature','Soil Layer 11 Temperature Land','X','')
i=i+1
nc_tab( i ) = nctrans('TG12_ISBA','tgl_L12','K','soil_temperature','Soil Layer 12 Temperature Land','X','')
i=i+1
nc_tab( i ) = nctrans('TG13_ISBA','tgl_L13','K','soil_temperature','Soil Layer 13 Temperature Land','X','')
i=i+1
nc_tab( i ) = nctrans('TG14_ISBA','tgl_L14','K','soil_temperature','Soil Layer 14 Temperature Land','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI1_ISBA','tswil_L01','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 1','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI2_ISBA','tswil_L02','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 2','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI3_ISBA','tswil_L03','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 3','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI4_ISBA','tswil_L04','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 4','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI5_ISBA','tswil_L05','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 5','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI6_ISBA','tswil_L06','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 6','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI7_ISBA','tswil_L07','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 7','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI8_ISBA','tswil_L08','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 8','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI9_ISBA','tswil_L09','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 9','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI10_ISBA','tswil_L10','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 10','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI11_ISBA','tswil_L11','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 11','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI12_ISBA','tswil_L12','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 12','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI13_ISBA','tswil_L13','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 13','X','')
i=i+1
nc_tab( i ) = nctrans('TSWI14_ISBA','tswil_L14','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 14','X','')


! Sea

i=i+1
nc_tab( i ) = nctrans('Z0SEA','z0_sea','m','roughness_length','Roughness Length For Momentum Over Sea','','')
i=i+1
nc_tab( i ) = nctrans('T2M_SEA','tas_sea','K','near_surface_air_temperature_over_sea','Near-surface Air Temperature Over Sea','','')
i=i+1
nc_tab( i ) = nctrans('ZON10M_SEA','uas_sea','m s-1','eastward_wind_over_sea','Eastward Wind Over Sea','','')
i=i+1
nc_tab( i ) = nctrans('MER10M_SEA','vas_sea','m s-1','northward_wind_over_sea','Northward Wind Over Sea','','')
i=i+1
nc_tab( i ) = nctrans('W10M_SEA','sfcWindSea','m s-1','wind_speed','Near-surface Wind Speed Over Sea','','')
i=i+1
nc_tab( i ) = nctrans('W10MMAX_SEA','sfcWindmaxSea','m s-1','wind_speed','Maximum Near-surface Wind Speed Over Sea','','')
i=i+1
nc_tab( i ) = nctrans('T2M_SEAICE','tas_seaice','K','near_surface_air_temperature_over_seaice',&
 &'Near-surface Air Temperature Over Sea-ice','','')
i=i+1
nc_tab( i ) = nctrans('W10M_SEAICE','sfcWindSeaice','m s-1','wind_speed','Near-surface Wind Speed Over Sea-ice','','')
i=i+1
nc_tab( i ) = nctrans('SST','sst','K','surface_temperature','Sea Surface Temperature','','')
i=i+1
nc_tab( i ) = nctrans('SURFSEA.TEMPERA','sst_b','K','surface_temperature','Sea Surface Temperature SURFSEA.TEMPERA','','')
i=i+1
nc_tab( i ) = nctrans('SIC','sic','-','sea_ice_concentration','Sea Ice Concentration','','')
i=i+1
nc_tab( i ) = nctrans('SURFSEA.ICECONC','sic_b','-','sea_ice_concentration','Sea Ice Concentration SURFSEA.ICECONC','','')
i=i+1
nc_tab( i ) = nctrans('RNC_SEA','rnss','J m-2','accumulated_surface_net_radiation','Accumulated Surface Net Radiation Sea','','')
i=i+1
nc_tab( i ) = nctrans('SWUC_SEA','rsuss','J m-2','accumulated_surface_upwelling_shortwave_flux_in_air',&
 &'Accumulated Surface Upwelling Shortwave Radiation Over Sea','','')
i=i+1
nc_tab( i ) = nctrans('LWUC_SEA','rluss','J m-2','accumulated_surface_upwelling_longwave_flux_in_air',&
 &'Accumulated Surface Upwelling Longwave Radiation Over Sea','','')
i=i+1
nc_tab( i ) = nctrans('LWDC_SEA','rldss','J m-2','accumulated_surface_downwelling_longwave_flux_in_air',&
 &'Accumulated Surface Downwelling Longwave Radiation Over Sea','','')
i=i+1
nc_tab( i ) = nctrans('SWDC_SEA','rsdss','J m-2','accumulated_surface_downwelling_shortwave_flux_in_air',&
 &'Accumulated Surface Downwelling Shortwave Radiation Over Sea','','')
i=i+1
nc_tab( i ) = nctrans('HC_SEA','hfsss','J m-2','surface_upward_sensible_heat_flux',&
 &'Accumulated Surface Upward Sensible Heat Flux Over Sea','','')
i=i+1
nc_tab( i ) = nctrans('LEC_SEA','hflss','J m-2','surface_upward_latent_heat_flux',&
 &'Accumulated Surface Upward latent heat flux Over Sea','','')
i=i+1
nc_tab( i ) = nctrans('EVAPC_SEA','evspsbs','kg m-2','accumulated_evapotranspiration_sea',&
 &'Accumulated Evapotranspiration SEA','','')
i=i+1
nc_tab( i ) = nctrans('HU2M_SEA','hurs_sea','1','relative_humidity_sea','Near-surface Relative Humidity Over Sea','','')
i=i+1
nc_tab( i ) = nctrans('Q2M_SEA','huss_sea','kg kg-1','specific_humidity_sea','Near-surface Specific Humidity Over Sea','','')

! Water

i=i+1
nc_tab( i ) = nctrans('Z0WATER','z0_water','m','roughness_length','Roughness Length For Momentum Over Water','','')
i=i+1
nc_tab( i ) = nctrans('T2M_WAT','tas_water','K','near_surface_air_temperature_over_inland_water',&
 &'Near-surface Air Temperature Over Inland Water','','')
i=i+1
nc_tab( i ) = nctrans('ZON10M_WAT','uas_water','m s-1','eastward_wind_over_inland_water','Eastward Wind Over Inland Water','','')
i=i+1
nc_tab( i ) = nctrans('MER10M_WAT','vas_water','m s-1','northward_wind_over_inland_water','Northward Wind Over Inland Water','','')
i=i+1
nc_tab( i ) = nctrans('HU2M_WAT','hurs_water','1','relative_humidity_water','Near-surface Relative Humidity Over Water','','')
i=i+1
nc_tab( i ) = nctrans('Q2M_WAT','huss_water','kg kg-1','specific_humidity_water','Near-surface Specific Humidity Over Water','','')
i=i+1
nc_tab( i ) = nctrans('TS_WATER','ts_water','K','surface_temperature_water','Surface Temperature over Lakes','','')
i=i+1
nc_tab( i ) = nctrans('T_WML','twml','K','mixed_layer_temperature_water','Mixed Layer Water Temperature','','')
i=i+1
nc_tab( i ) = nctrans('T_BOT','twb','K','bottom_layer_temperature_water','Bottom Layer Water Temperature','','')
i=i+1
nc_tab( i ) = nctrans('H_ML','hml','m','mixed_layer_height_water','Water Mixed Layer Height','','')
i=i+1
nc_tab( i ) = nctrans('H_SNOW','sndw','m','snow_depth_water','Snow Depth Over Water','','')
i=i+1
nc_tab( i ) = nctrans('H_ICE','hiw','m','ice_thickness_water','Ice Thickness Over Water','','')


! Town

i=i+1
nc_tab( i ) = nctrans('T2M_TEB','tas_town','K','near_surface_town_temperature','Near-surface Air Temperature In Town','','')
i=i+1
nc_tab( i ) = nctrans('Q2M_TEB','huss_town','kg kg-1','specific_humidity_town','Near-surface Specific Humidity In Town','','')
i=i+1
nc_tab( i ) = nctrans('HU2M_TEB','hurs_town','1','relative_humidity_town','Near-surface Relative Humidity In Town','','')
i=i+1
nc_tab( i ) = nctrans('ZON10M_TEB','uas_town','m s-1','eastward_wind_town','Eastward Near-surface Wind Velocity In Town','','')
i=i+1
nc_tab( i ) = nctrans('MER10M_TEB','vas_town','m s-1','northward_wind_town','Northward Near-surface Wind Velocity In Town','','')


! Patch

i=i+1
nc_tab( i ) = nctrans('T2M_P','tas','K','near_surface_air_temperature','Near-surface Air Temperature','','')
i=i+1
nc_tab( i ) = nctrans('T2MMAX_P','tasmax','K','air_temperature','Maximum Near-surface air temperature','','')
i=i+1
nc_tab( i ) = nctrans('T2MMIN_P','tasmin','K','air_temperature','Minimum Near-surface air temperature','','')
i=i+1
nc_tab( i ) = nctrans('Q2M_P','huss','kg kg-1','specific_humidity','Near-surface Specific Humidity','','')
i=i+1
nc_tab( i ) = nctrans('HU2M_P','hurs','1','relative_humidity','Near-surface Relative humidity','','')
i=i+1
nc_tab( i ) = nctrans('W10M_P','sfcWind','m s-1','wind_speed','Near-surface wind speed','','')
i=i+1
nc_tab( i ) = nctrans('PSN_P','snc','1','snow_fraction_over_land','Snow Fraction','','')
i=i+1
nc_tab( i ) = nctrans('TALB_P','alb','-','surface_total_albedo','Surface Total Albedo','','')
i=i+1
nc_tab( i ) = nctrans('WSNOW_VEGT','snw_b','kg m-2','total_snow_reservoir','Total Snow Reservoir','','')
i=i+1
nc_tab( i ) = nctrans('DSNOW_VEGT','snd','m','snow_depth','Snow Depth','','')
i=i+1
nc_tab( i ) = nctrans('RNC_P','rns','J m-2','accumulated_surface_net_radiation','Accumulated Surface Net Radiation Land','','')
i=i+1
nc_tab( i ) = nctrans('GFLUXC_P','gfl','J m-2','accumulated_ground_conduct_flux','Accumulated Surface Conduct Flux','','')
i=i+1
nc_tab( i ) = nctrans('SWUC_P','rsus','J m-2','accumulated_surface_upwelling_shortwave_flux_in_air',&
 &'Accumulated Surface Upwelling Shortwave Radiation','','')
i=i+1
nc_tab( i ) = nctrans('LWUC_P','rlus','J m-2','accumulated_surface_upwelling_longwave_flux_in_air',&
 &'Accumulated Surface Upwelling Longwave Radiation','','')
i=i+1
nc_tab( i ) = nctrans('LWDC_P','rlds','J m-2','accumulated_surface_downwelling_longwave_flux_in_air',&
 &'Accumulated Surface Downwelling Longwave Radiation','','')
i=i+1
nc_tab( i ) = nctrans('SWDC_P','rsds','J m-2','accumulated_surface_downwelling_shortwave_flux_in_air',&
 &'Accumulated Surface Downwelling Shortwave Radiation','','')
i=i+1
nc_tab( i ) = nctrans('HC_P','hfss','J m-2','surface_upward_sensible_heat_flux','Accumulated Surface Upward Sensible Heat','','')
i=i+1
nc_tab( i ) = nctrans('LEC_P','hfls','J m-2','surface_upward_latent_heat_flux','Accumulated Surface Upward latent heat flux','','')
i=i+1
nc_tab( i ) = nctrans('H_P','hfssi','J m-2 s-1','instantaneous_surface_upward_sensible_heat_flux',&
 &'Instantaneous Surface Upward Sensible Heat','','')
i=i+1
nc_tab( i ) = nctrans('LE_P','hflsi','J m-2 s-1','instantaneous_surface_upward_latent_heat_flux',&
 &'Instantaneous Surface Upward latent heat flux','','')
i=i+1
nc_tab( i ) = nctrans('EVAPC_P','evspsbl','kg m-2','accumulated_evapotranspiration','Accumulated Evapotranspiration','','')
i=i+1
nc_tab( i ) = nctrans('DRAINC_P','drain','kg m-2','accumulated_soil_drainage_flux','Accumulated Soil Drainage Flux','','')
i=i+1
nc_tab( i ) = nctrans('RUNOFFC_P','runoff','kg m-2','accumulated_runoff','Accumulated Supersaturation Runoff','','')
i=i+1
nc_tab( i ) = nctrans('HORTONC_P','horton','kg m-2','accumulated_runoff_horton','Accumulated Horton Runoff','','')
i=i+1
nc_tab( i ) = nctrans('SNOMLTC_P','snmlt','kg m-2','accumulated_snow_melt_flux','Accumulated Snow Melt Flux','','')
i=i+1
nc_tab( i ) = nctrans('FMUC_P','tauu','kg m-1 s-1','accumulated_surface_downward_eastward_wind_stress',&
 &'Accumulated Surface Downward Eastward Wind Stress','','d')
i=i+1
nc_tab( i ) = nctrans('FMVC_P','tauv','kg m-1 s-1','accumulated_surface_downward_northward_wind_stress',&
 &'Accumulated Surface Downward Northward Wind Stress','','d')
i=i+1
nc_tab( i ) = nctrans('LAI','lai','-','leaf_area_index','Leaf Area Index','','')
i=i+1
nc_tab( i ) = nctrans('VEG','vegf','-','vegetation_fraction_of_total_patch_value','Vegetation Fraction','','')
i=i+1
nc_tab( i ) = nctrans('ZON10M_P','uas','m s-1','eastward_wind','Eastward Near-Surface Wind Velocity','','')
i=i+1
nc_tab( i ) = nctrans('MER10M_P','vas','m s-1','northward_wind','Northward Near-Surface Wind Velocity','','')


!
! Atmosphere
!

! Pressure levels

i=i+1
nc_tab( i ) = nctrans('PNNNNNPOT_VORTIC','pv','s-1','potential_vorticity','Potential Vorticity','P','')
i=i+1
nc_tab( i ) = nctrans('PNNNNNTHETA_PRIM','thetaE','K','equivivalent_potential_temperature',&
 &'Equivivalent Potential Temperature','P','')
i=i+1
nc_tab( i ) = nctrans('PNNNNNTEMPE_POTE','theta','K','potential_temperature','Potential Temperature','P','')
i=i+1
nc_tab( i ) = nctrans('PNNNNNVITESSE_VE','omega','Pa s-1','vertical_velocity','Vertical Velocity','P','')
i=i+1
nc_tab( i ) = nctrans('PNNNNNHUMI.SPECI','hus','kg kg-1','specific_humidity','Specific Humidity','P','')
i=i+1
nc_tab( i ) = nctrans('PNNNNNHUMI_RELAT','hur','1','relative_humidity','Relative Humidity','P','')
i=i+1
nc_tab( i ) = nctrans('PNNNNNWIND_DIREC','wdir','degree','wind_from_direction','Wind From Direction','P','')
i=i+1
nc_tab( i ) = nctrans('PNNNNNWIND_VELOC','wspeed','m s-1','wind_speed','Wind Speed','P','')
i=i+1
nc_tab( i ) = nctrans('PNNNNNWIND.U.PHY','uam','m s-1','eastward_wind_model','Eastward Wind in model coordinates','P','')
i=i+1
nc_tab( i ) = nctrans('PNNNNNWIND.V.PHY','vam','m s-1','northward_wind_model','Northward wind in model coordinates','P','')
i=i+1
nc_tab( i ) = nctrans('PNNNNNWIND.UG.PH','ua','m s-1','eastward_wind','Eastward Wind','P','')
i=i+1
nc_tab( i ) = nctrans('PNNNNNWIND.VG.PH','va','m s-1','northward_wind','Northward wind','P','')
i=i+1
nc_tab( i ) = nctrans('PNNNNNGEOPOTENTI','phi','m2 s-2','geopotential','Geopotential','P','')
i=i+1
nc_tab( i ) = nctrans('PNNNNNGEOPOTHEIG','zg','m','geopotential_height','Geopotential Height','P','')
i=i+1
nc_tab( i ) = nctrans('PNNNNNSOLID_WATE','cli','kg kg-1','cloud_ice','Cloud Ice','P','')
i=i+1
nc_tab( i ) = nctrans('PNNNNNLIQUID_WAT','clw','kg kg-1','cloud_water','Cloud Water','P','')
i=i+1
nc_tab( i ) = nctrans('PNNNNNTEMPERATUR','ta','K','air_temperature','Air Temperature','P','')

!
! Height levels
!

i=i+1
nc_tab( i ) = nctrans('HNNNNNPRESSURE','p','Pa','air_pressure','Air Pressure','H','')
i=i+1
nc_tab( i ) = nctrans('HNNNNNWIND_DIREC','wdir','degree','wind_from_direction','Wind From Direction','H','')
i=i+1
nc_tab( i ) = nctrans('HNNNNNWIND_VELOC','wspeed','m s-1','wind_speed','Wind Speed','H','')
i=i+1
nc_tab( i ) = nctrans('HNNNNNWIND.U.PHY','uam','m s-1','eastward_wind_model','Eastward Wind in model coordinates','H','')
i=i+1
nc_tab( i ) = nctrans('HNNNNNWIND.V.PHY','vam','m s-1','northward_wind_model','Northward Wind in model coordinates','H','')
i=i+1
nc_tab( i ) = nctrans('HNNNNNWIND.UG.PH','ua','m s-1','eastward_wind','Eastward Wind','H','')
i=i+1
nc_tab( i ) = nctrans('HNNNNNWIND.VG.PH','va','m s-1','northward_wind','Northward wind','H','')
i=i+1
nc_tab( i ) = nctrans('HNNNNNHUMI.SPECI','hus','kg kg-1','specific_humidity','Specific Humidity','H','')
i=i+1
nc_tab( i ) = nctrans('HNNNNNHUMI_RELAT','hur','1','relative_humidity','Relative Humidity','H','')
i=i+1
nc_tab( i ) = nctrans('HNNNNNTEMPERATUR','ta','K','air_temperature','Air Temperature','H','')
i=i+1
nc_tab( i ) = nctrans('HNNNNNSOLID_WATE','cli','kg kg-1','cloud_ice','Cloud Ice','H','')
i=i+1
nc_tab( i ) = nctrans('HNNNNNLIQUID_WAT','clw','kg kg-1','cloud_water','Cloud Water','H','')
i=i+1
nc_tab( i ) = nctrans('HNNNNNCLOUD_FRAC','clt','1','cloud_fraction','Cloud Fraction','H','')
i=i+1
nc_tab( i ) = nctrans('HNNNNNTKE','tke','m2 s-2','turbulent_kinetic_energy','Turbulent Kinetic Energy','H','')
i=i+1
nc_tab( i ) = nctrans('HNNNNNVERT.VELOC','w','m s-1','vertical_velocity','Vertical Velocity','H','')

! non-hydrostatic

i=i+1
nc_tab( i ) = nctrans('PNNNNNVERT.VELOC','w','m s-1','vertical_velocity','Vertical Velocity','P','')

!
! Model levels
!

i=i+1
nc_tab( i ) = nctrans('SNNNPRESSURE','p','Pa','air_pressure','Air Pressure','S','')
i=i+1
nc_tab( i ) = nctrans('SNNNGEOPOTENTIEL','phi','m2 s-2','geopotential','Geopotential','S','')
i=i+1
nc_tab( i ) = nctrans('SNNNWIND.U.PHYS','uam','m s-1','eastward_wind_model','Eastward Wind in model coordinates','S','')
i=i+1
nc_tab( i ) = nctrans('SNNNWIND.V.PHYS','vam','m s-1','northward_wind_model','Northward wind in model coordinates','S','')
i=i+1
nc_tab( i ) = nctrans('SNNNWIND.UG.PHYS','ua','m s-1','eastward_wind','Eastward Wind','P','')
i=i+1
nc_tab( i ) = nctrans('SNNNWIND.VG.PHYS','va','m s-1','northward_wind','Northward wind','P','')
i=i+1
nc_tab( i ) = nctrans('SNNNHUMI.SPECIFI','hus','kg kg-1','specific_humidity','Specific Humidity','S','')
i=i+1
nc_tab( i ) = nctrans('SNNNTEMPERATURE','ta','K','air_temperature','Air Temperature','S','')
i=i+1
nc_tab( i ) = nctrans('SNNNCLOUD_FRACTI','clt','1','cloud_area_fraction_in_atmosphere_layer','Cloud Area Fraction','S','')
i=i+1
nc_tab( i ) = nctrans('SNNNSOLID_WATER','cli','kg kg-1','mass_fraction_of_cloud_ice_in_air','Cloud Ice','S','')
i=i+1
nc_tab( i ) = nctrans('SNNNLIQUID_WATER','clw','kg kg-1','mass_fraction_of_cloud_liquid_water_in_air','Cloud Water','S','')
i=i+1
nc_tab( i ) = nctrans('SNNNTKE','tke','m2 s-2','tke','Turbulent Kinetic Energy','S','')
i=i+1
nc_tab( i ) = nctrans('SNNNVERT.VELOCIT','w','m s-1','vertical_velocity','Vertical Velocity','S','')


!
! Derived quantities names
!

i=i+1
nc_tab( i ) = nctrans('TOT.WATER.PRECIP','pr','kg m-2','precipitation_amount','Accumulated Precipitation','','')
i=i+1
nc_tab( i ) = nctrans('TOT.SOLID.PRECIP','spr','kg m-2','solid_precipitation_amount','Accumulated Total Solid Precipitation','','')
i=i+1
nc_tab( i ) = nctrans('TOT.NEB.WAT','clwvi','kg m-2','atmosphere_cloud_condensed_water_content','Condensed Water Path','','')
i=i+1
nc_tab( i ) = nctrans('TOT.NEB.ICE','clivi','kg m-2','atmosphere_cloud_ice_content','Ice Water Path','','')
i=i+1
nc_tab( i ) = nctrans('SURFRAYT THER AS','rlus','J m-2','accumulated_surface_upwelling_longwave_flux_in_air',&
 &'Accumulated Surface Upwelling Longwave Radiation','','u')
i=i+1
nc_tab( i ) = nctrans('SURFRAYT SOLA AS','rsus','J m-2','accumulated_surface_upwelling_shortwave_flux_in_air',&
 &'Accumulated Surface Upwelling Shortwave Radiation','','u')
i=i+1
nc_tab( i ) = nctrans('CLSWIND.VELOCITY','sfcWind','m s-1','wind_speed','Wind speed','')
i=i+1
nc_tab( i ) = nctrans('CLSWIND.DIRECT','sfcWindDir','-','wind_direction','Wind Direction','')


!
! Misc
!
i=i+1
nc_tab( i ) = nctrans('PATCH','patchf','-','patch_fraction_of_total_grid_value','Patch Fraction','','')
