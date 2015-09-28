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
!END TYPE nctrans
!
!
! Surface
!
i=i+1 
nc_tab( i ) = nctrans('SURFIND.TERREMER','sftlf','%','Land_area_fraction','Land area fraction','')
i=i+1 
nc_tab( i ) = nctrans('MSLPRESSURE','psl','hPa','air_pressure_at_sea_level','Sea Level Pressure','')
i=i+1 
nc_tab( i ) = nctrans('CLSTEMPERATURE','T2m','K','air_temperature','Near-surface air temperature','')
i=i+1 
nc_tab( i ) = nctrans('SURFPRESSION','ps','hPa','surface_air_pressure','Surface Air Pressure','')
i=i+1 
nc_tab( i ) = nctrans('SURFPREC.EAU.GEC','sr','kg m-2','acc_stratiform_rain','Accumulated stratiform rain','')
i=i+1 
nc_tab( i ) = nctrans('SURFPREC.EAU.CON','cr','kg m-2','acc_convective_rain','Accumulated convective rain','')
i=i+1 
nc_tab( i ) = nctrans('SURFPREC.NEI.GEC','ssn','kg m-2','acc_convective_snow','Accumulated stratiform snow','')
i=i+1 
nc_tab( i ) = nctrans('SURFPREC.NEI.CON','csn','kg m-2','acc_convective_snow','Accumulated convective snow','')
i=i+1 
nc_tab( i ) = nctrans('SURFNEBUL.TOTALE','clt','%','cloud_area_fraction','Total Cloud Fraction','')
i=i+1 
nc_tab( i ) = nctrans('SURFNEBUL.CONVEC','clc','%','convective_cloud_area_fraction','Convective Cloud Fraction','')
i=i+1 
nc_tab( i ) = nctrans('SURFNEBUL.HAUTE','clh','%','cloud_area_fraction_in_atmosphere_layer','High Cloud Cover','')
i=i+1 
nc_tab( i ) = nctrans('SURFNEBUL.MOYENN','clm','%','cloud_area_fraction_in_atmosphere_layer','Medium Cloud Cover','')
i=i+1 
nc_tab( i ) = nctrans('SURFNEBUL.BASSE','cll','%','cloud_area_fraction_in_atmosphere_layer','Low Cloud Cover','')
i=i+1 
nc_tab( i ) = nctrans('CLSU.RAF.MOD.XFU','ugs','m s-1','eastward_wind_speed_of_gust','Eastward Near-Surface Wind Gust Velocity','')
i=i+1 
nc_tab( i ) = nctrans('CLSV.RAF.MOD.XFU','vgs','m s-1','northward_wind_speed_of_gust',&
 &'Northward Near-Surface Wind Gust Velocity','')
i=i+1 
nc_tab( i ) = nctrans('SURFTENS.TURB.ZO','tauu','kg m-1 s-1','accumulated_surface_downward_eastward_stress',&
 &'Accumulated Surface Downward Eastward Stress','')
i=i+1 
nc_tab( i ) = nctrans('SURFTENS.TURB.ME','tauv','kg m-1 s-1','accumulated_surface_downward_northward_stress',&
 &'Accumulated Surface Downward Northward Stress','')
i=i+1 
nc_tab( i ) = nctrans('SURFRAYT THER CL','rlcs','J m-2','Surface LW clear sky radiation')
i=i+1 
nc_tab( i ) = nctrans('SURFRAYT SOL CL','rscs','J m-2','Surface SW clear sky radiation')
i=i+1


! Arome specific
i=i+1 
nc_tab( i ) = nctrans('SURFACCPLUIE','pr','kg m-2','accumulated_rain','Accumulated rain','')
i=i+1 
nc_tab( i ) = nctrans('SURFACCNEIGE','snw','kg m-2','accumulated_snow','Accumulated snow','')
i=i+1 
nc_tab( i ) = nctrans('SURFACCGRAUPEL','sgr','kg m-2','accumulated_graupel','Accumulated graupel','')
i=i+1 
nc_tab( i ) = nctrans('SURFACCHAIL','sha','kg m-2','accumulated_hail','Accumulated hail','')

!
! 2D diagnostic
!
i=i+1 
nc_tab( i ) = nctrans('SURFCAPE.MOD.XFU','cape','J kg-1','cape','CAPE','')
i=i+1 
nc_tab( i ) = nctrans('CLPMHAUT.MOD.XFU','zmla','m','Boundary layer height','')
i=i+1 
nc_tab( i ) = nctrans('SPECSURFGEOPOTEN','zr','m2 s-2','geopotential_height_relative_msl','Geopotential Height Relative to msl','')
i=i+1 
nc_tab( i ) = nctrans('SURFTOT.WAT.VAPO','prw','kg m-2','atmosphere_water_vapor_content','Water Vapor Path','')


!
! Top Of Atmosphere
!

i=i+1 
nc_tab( i ) = nctrans('TOPRAYT DIR SOM','rsdt','J m-2','accumulated_toa_incoming_shortwave_flux',&
 &'Accumulated TOA Incident Shortwave Radiation','')
i=i+1 
nc_tab( i ) = nctrans('SOMMFLU.RAY.SOLA','rsnt','J m-2','accumulated_toa_net_shortwave_flux',&
 &'Accumulated TOA Net Shortwave Radiation','')
i=i+1 
nc_tab( i ) = nctrans('SOMMFLU.RAY.THER','rlnt','J m-2','accumulated_toa_net_longwave_flux',&
 &'Accumulated TOA Net Longwave Radiation','')
i=i+1 
nc_tab( i ) = nctrans('S001RAYT THER CL','rlct','J m-2','TOA LW clear sky radiation')
i=i+1 
nc_tab( i ) = nctrans('S001RAYT SOL CL','rsct','J m-2','TOA SW clear sky radiation')
i=i+1 
nc_tab( i ) = nctrans('SOMMRAYT SOL CL','rsct','J m-2','accumulated_clear_sky_toa_net_shortwave_flux', &
                      'Accumulated Clear Sky TOA Net Shortwave Radiation','')
i=i+1 
nc_tab( i ) = nctrans('SOMMRAYT THER CL','rlct','J m-2','accumulated_clear_sky_toa_net_longwave_flux', &
                      'Accumulated Clear Sky TOA Net Longwave Radiation','')


!
! SURFEX
!

i=i+1 
nc_tab( i ) = nctrans('ZON10M','uas','m s-1','eastward_wind','Eastward Near-Surface Wind Velocity','')
i=i+1 
nc_tab( i ) = nctrans('MER10M','vas','m s-1','northward_wind','Northward Near-Surface Wind Velocity','')
i=i+1 
nc_tab( i ) = nctrans('W10M','sfcWind','m s-1','wind_speed','Near-surface wind speed','')
i=i+1 
nc_tab( i ) = nctrans('W10MAX','sfcWindmax','m s-1','wind_speed','Maximum Near-surface wind speed','')
i=i+1 
nc_tab( i ) = nctrans('T2MMAX','tasmax','K','air_temperature','Maximum Near-surface air temperature','')
i=i+1 
nc_tab( i ) = nctrans('T2MMIN','tasmin','K','air_temperature','Minimum Near-surface air temperature','')
i=i+1 
nc_tab( i ) = nctrans('T2M','tas','K','air_temperature','Near-surface air temperature','')
i=i+1 
nc_tab( i ) = nctrans('TS','ts','K','surface_temperature','Surface Temperature','')
i=i+1 
nc_tab( i ) = nctrans('Q2M','huss','kg kg-1','specific_humidity','Near-surface Specific Humidity','')
i=i+1 
nc_tab( i ) = nctrans('HU2M','hurs','%','relative_humidity','Near-surface Relative humidity','')
i=i+1 
nc_tab( i ) = nctrans('HU2MMIN','hursmin','%','relative_humidity','Minimum Near-surface Relative humidity','')
i=i+1 
nc_tab( i ) = nctrans('HU2MMAX','hursmax','%','relative_humidity','Maximum Near-surface Relative humidity','')
i=i+1 
nc_tab( i ) = nctrans('SWUC','rsus','J m-2','accumulated_surface_upwelling_shortwave_flux_in_air',&
 &'Accumulated Surface Upwelling Shortwave Radiation','')
i=i+1 
nc_tab( i ) = nctrans('LWUC','rlus','J m-2','accumulated_surface_upwelling_longwave_flux_in_air',&
 &'Accumulated Surface Upwelling Longwave Radiation','')
i=i+1 
nc_tab( i ) = nctrans('LWDC','rlds','J m-2','accumulated_surface_downwelling_longwave_flux_in_air',&
 &'Accumulated Surface Downwelling Longwave Radiation','')
i=i+1 
nc_tab( i ) = nctrans('SWDC','rsds','J m-2','accumulated_surface_downwelling_shortwave_flux_in_air',&
 &'Accumulated Surface Downwelling Shortwave Radiation','')
i=i+1 
nc_tab( i ) = nctrans('HC','hfss','J m-2','surface_upward_sensible_heat_flux','Accumulated Surface Upward Sensible Heat Flux','')
i=i+1 
nc_tab( i ) = nctrans('LEC','hfls','J m-2','surface_upward_latent_heat_flux','Accumulated Surface Upward latent heat flux','')
i=i+1 
nc_tab( i ) = nctrans('Z0','z0','m','roughness_length','Roughness Length For Momentum','')
i=i+1 
nc_tab( i ) = nctrans('RNC','rns','J m-2','accumulated_surface_net_radiation','Accumulated Surface Net Radiation','')

! Layers

i=i+1 
nc_tab( i ) = nctrans('TG1','tg_L01','K','soil_temperature','Soil Layer 1 Temperature','X')
i=i+1 
nc_tab( i ) = nctrans('TG2','tg_L02','K','soil_temperature','Soil Layer 2 Temperature','X')
i=i+1 
nc_tab( i ) = nctrans('TG3','tg_L03','K','soil_temperature','Soil Layer 3 Temperature','X')
i=i+1 
nc_tab( i ) = nctrans('TG4','tg_L04','K','soil_temperature','Soil Layer 4 Temperature','X')
i=i+1 
nc_tab( i ) = nctrans('TG5','tg_L05','K','soil_temperature','Soil Layer 5 Temperature','X')
i=i+1 
nc_tab( i ) = nctrans('TG6','tg_L06','K','soil_temperature','Soil Layer 6 Temperature','X')
i=i+1 
nc_tab( i ) = nctrans('TG7','tg_L07','K','soil_temperature','Soil Layer 7 Temperature','X')
i=i+1 
nc_tab( i ) = nctrans('TG8','tg_L08','K','soil_temperature','Soil Layer 8 Temperature','X')
i=i+1 
nc_tab( i ) = nctrans('TG9','tg_L09','K','soil_temperature','Soil Layer 9 Temperature','X')
i=i+1 
nc_tab( i ) = nctrans('TG10','tg_L10','K','soil_temperature','Soil Layer 10 Temperature','X')
i=i+1 
nc_tab( i ) = nctrans('TG11','tg_L11','K','soil_temperature','Soil Layer 11 Temperature','X')
i=i+1 
nc_tab( i ) = nctrans('TG12','tg_L12','K','soil_temperature','Soil Layer 12 Temperature','X')
i=i+1 
nc_tab( i ) = nctrans('TG13','tg_L13','K','soil_temperature','Soil Layer 13 Temperature','X')
i=i+1 
nc_tab( i ) = nctrans('TG14','tg_L14','K','soil_temperature','Soil Layer 14 Temperature','X')
i=i+1 
nc_tab( i ) = nctrans('WG1','wg_L01','kg m-2','soil_moisture','Soil Layer 1 Moisture','X')
i=i+1 
nc_tab( i ) = nctrans('WG2','wg_L02','kg m-2','soil_moisture','Soil Layer 2 Moisture','X')
i=i+1 
nc_tab( i ) = nctrans('WG3','wg_L03','kg m-2','soil_moisture','Soil Layer 3 Moisture','X')
i=i+1 
nc_tab( i ) = nctrans('WG4','wg_L04','kg m-2','soil_moisture','Soil Layer 4 Moisture','X')
i=i+1 
nc_tab( i ) = nctrans('WG5','wg_L05','kg m-2','soil_moisture','Soil Layer 5 Moisture','X')
i=i+1 
nc_tab( i ) = nctrans('WG6','wg_L06','kg m-2','soil_moisture','Soil Layer 6 Moisture','X')
i=i+1 
nc_tab( i ) = nctrans('WG7','wg_L07','kg m-2','soil_moisture','Soil Layer 7 Moisture','X')
i=i+1 
nc_tab( i ) = nctrans('WG8','wg_L08','kg m-2','soil_moisture','Soil Layer 8 Moisture','X')
i=i+1 
nc_tab( i ) = nctrans('WG9','wg_L09','kg m-2','soil_moisture','Soil Layer 9 Moisture','X')
i=i+1 
nc_tab( i ) = nctrans('WG10','wg_L10','kg m-2','soil_moisture','Soil Layer 10 Moisture','X')
i=i+1 
nc_tab( i ) = nctrans('WG11','wg_L11','kg m-2','soil_moisture','Soil Layer 11 Moisture','X')
i=i+1 
nc_tab( i ) = nctrans('WG12','wg_L12','kg m-2','soil_moisture','Soil Layer 12 Moisture','X')
i=i+1 
nc_tab( i ) = nctrans('WG13','wg_L13','kg m-2','soil_moisture','Soil Layer 13 Moisture','X')
i=i+1 
nc_tab( i ) = nctrans('WG14','wg_L14','kg m-2','soil_moisture','Soil Layer 14 Moisture','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI1','tswi_L01','-','total_soil_wetness_index','Total Soil Wetness Index Layer 1','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI2','tswi_L02','-','total_soil_wetness_index','Total Soil Wetness Index Layer 2','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI3','tswi_L03','-','total_soil_wetness_index','Total Soil Wetness Index Layer 3','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI4','tswi_L04','-','total_soil_wetness_index','Total Soil Wetness Index Layer 4','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI5','tswi_L05','-','total_soil_wetness_index','Total Soil Wetness Index Layer 5','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI6','tswi_L06','-','total_soil_wetness_index','Total Soil Wetness Index Layer 6','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI7','tswi_L07','-','total_soil_wetness_index','Total Soil Wetness Index Layer 7','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI8','tswi_L08','-','total_soil_wetness_index','Total Soil Wetness Index Layer 8','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI9','tswi_L09','-','total_soil_wetness_index','Total Soil Wetness Index Layer 9','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI10','tswi_L10','-','total_soil_wetness_index','Total Soil Wetness Index Layer 10','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI11','tswi_L11','-','total_soil_wetness_index','Total Soil Wetness Index Layer 11','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI12','tswi_L12','-','total_soil_wetness_index','Total Soil Wetness Index Layer 12','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI13','tswi_L13','-','total_soil_wetness_index','Total Soil Wetness Index Layer 13','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI14','tswi_L14','-','total_soil_wetness_index','Total Soil Wetness Index Layer 14','X')
i=i+1 
nc_tab( i ) = nctrans('TICE_1','ti_L01','K','ice_temperature','Ice Layer 1 Temperature','X')
i=i+1 
nc_tab( i ) = nctrans('TICE_2','ti_L02','K','ice_temperature','Ice Layer 2 Temperature','X')
i=i+1 
nc_tab( i ) = nctrans('TICE_3','ti_L03','K','ice_temperature','Ice Layer 3 Temperature','X')
i=i+1 
nc_tab( i ) = nctrans('TICE_4','ti_L04','K','ice_temperature','Ice Layer 4 Temperature','X')
i=i+1 
nc_tab( i ) = nctrans('WSNOW_VEG1','snrl_L01','kg m-2','snow_reservoir','Snow Reservoir over Land Layer 1','X')

! ISBA

i=i+1 
nc_tab( i ) = nctrans('T2M_ISBA','tasl','K','near_surface_land_temperature','Near Surface Land Temperature','')
i=i+1 
nc_tab( i ) = nctrans('T2MMIN_ISBA','taslmin','K','near_surface_land_temperature','Minimum Near Surface Land Temperature','')
i=i+1 
nc_tab( i ) = nctrans('T2MMAX_ISBA','taslmax','K','near_surface_land_temperature','Maximum Near Surface Land Temperature','')
i=i+1 
nc_tab( i ) = nctrans('Q2M_ISBA','hussl','kg kg-1','specific_humidity','Near-surface Specific Humidity Over Land','')
i=i+1 
nc_tab( i ) = nctrans('HU2M_ISBA','hursl','%','relative_humidity','Near-surface Relative humidity Over Land','')
i=i+1 
nc_tab( i ) = nctrans('W10M_ISBA','sfcWindl','m s-1','wind_speed','Near-surface Wind Speed Over Land','')
i=i+1 
nc_tab( i ) = nctrans('W10MAX_ISBA','sfcWindmaxl','m s-1','wind_speed','Maximum Near-surface Wind Speed Over Land','')
i=i+1 
nc_tab( i ) = nctrans('PSN_ISBA','stl','-','snow_fraction_over_land','Snow Fraction Over Land','')
i=i+1 
nc_tab( i ) = nctrans('TALB_ISBA','albl','-','surface_total_albedo','Surface Total Albedo Over Land','')
i=i+1 
nc_tab( i ) = nctrans('WSNOW_T_ISBA','snrl','kg m-2','total_snow_reservoir','Total Snow Reservoir over Land','')
i=i+1 
nc_tab( i ) = nctrans('TSWI_T_ISBA','tswi','-','total_soil_wetness_index','Total Soil Wetness Index','')
i=i+1 
nc_tab( i ) = nctrans('DSNOW_T_ISBA','sndl','m','snow_depth_land','Snow Depth Over Land','')
i=i+1 
nc_tab( i ) = nctrans('RNC_ISBA','rnsl','J m-2','accumulated_surface_net_radiation','Accumulated Surface Net Radiation Land','')
i=i+1 
nc_tab( i ) = nctrans('SWUC_ISBA','rsusl','J m-2','accumulated_surface_upwelling_shortwave_flux_in_air',&
 &'Accumulated Surface Upwelling Shortwave Radiation Over Land','')
i=i+1 
nc_tab( i ) = nctrans('LWUC_ISBA','rlusl','J m-2','accumulated_surface_upwelling_longwave_flux_in_air',&
 &'Accumulated Surface Upwelling Longwave Radiation Over Land','')
i=i+1 
nc_tab( i ) = nctrans('LWDC_ISBA','rldsl','J m-2','accumulated_surface_downwelling_longwave_flux_in_air',&
 &'Accumulated Surface Downwelling Longwave Radiation Over Land','')
i=i+1 
nc_tab( i ) = nctrans('SWDC_ISBA','rsdsl','J m-2','accumulated_surface_downwelling_shortwave_flux_in_air',&
 &'Accumulated Surface Downwelling Shortwave Radiation Over Land','')
i=i+1 
nc_tab( i ) = nctrans('HC_ISBA','hfssl','J m-2','surface_upward_sensible_heat_flux',&
 &'Accumulated Surface Upward Sensible Heat Flux Over Land','')
i=i+1 
nc_tab( i ) = nctrans('LEC_ISBA','hflsl','J m-2','surface_upward_latent_heat_flux',&
 &'Accumulated Surface Upward latent heat flux Over Land','')

! Layers (isba)

i=i+1 
nc_tab( i ) = nctrans('TG1_ISBA','tgl_L01','K','soil_temperature','Soil Layer 1 Temperature Land','X')
i=i+1 
nc_tab( i ) = nctrans('TG2_ISBA','tgl_L02','K','soil_temperature','Soil Layer 2 Temperature Land','X')
i=i+1 
nc_tab( i ) = nctrans('TG3_ISBA','tgl_L03','K','soil_temperature','Soil Layer 3 Temperature Land','X')
i=i+1 
nc_tab( i ) = nctrans('TG4_ISBA','tgl_L04','K','soil_temperature','Soil Layer 4 Temperature Land','X')
i=i+1 
nc_tab( i ) = nctrans('TG5_ISBA','tgl_L05','K','soil_temperature','Soil Layer 5 Temperature Land','X')
i=i+1 
nc_tab( i ) = nctrans('TG6_ISBA','tgl_L06','K','soil_temperature','Soil Layer 6 Temperature Land','X')
i=i+1 
nc_tab( i ) = nctrans('TG7_ISBA','tgl_L07','K','soil_temperature','Soil Layer 7 Temperature Land','X')
i=i+1 
nc_tab( i ) = nctrans('TG8_ISBA','tgl_L08','K','soil_temperature','Soil Layer 8 Temperature Land','X')
i=i+1 
nc_tab( i ) = nctrans('TG9_ISBA','tgl_L09','K','soil_temperature','Soil Layer 9 Temperature Land','X')
i=i+1 
nc_tab( i ) = nctrans('TG10_ISBA','tgl_L10','K','soil_temperature','Soil Layer 10 Temperature Land','X')
i=i+1 
nc_tab( i ) = nctrans('TG11_ISBA','tgl_L11','K','soil_temperature','Soil Layer 11 Temperature Land','X')
i=i+1 
nc_tab( i ) = nctrans('TG12_ISBA','tgl_L12','K','soil_temperature','Soil Layer 12 Temperature Land','X')
i=i+1 
nc_tab( i ) = nctrans('TG13_ISBA','tgl_L13','K','soil_temperature','Soil Layer 13 Temperature Land','X')
i=i+1 
nc_tab( i ) = nctrans('TG14_ISBA','tgl_L14','K','soil_temperature','Soil Layer 14 Temperature Land','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI1_ISBA','tswil_L01','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 1','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI2_ISBA','tswil_L02','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 2','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI3_ISBA','tswil_L03','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 3','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI4_ISBA','tswil_L04','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 4','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI5_ISBA','tswil_L05','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 5','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI6_ISBA','tswil_L06','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 6','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI7_ISBA','tswil_L07','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 7','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI8_ISBA','tswil_L08','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 8','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI9_ISBA','tswil_L09','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 9','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI10_ISBA','tswil_L10','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 10','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI11_ISBA','tswil_L11','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 11','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI12_ISBA','tswil_L12','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 12','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI13_ISBA','tswil_L13','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 13','X')
i=i+1 
nc_tab( i ) = nctrans('TSWI14_ISBA','tswil_L14','-','total_soil_wetness_index','Total Soil Wetness Index Land Layer 14','X')


! Sea

i=i+1 
nc_tab( i ) = nctrans('Z0SEA','z0s','m','roughness_length','Roughness Length For Momentum Over Sea','')
i=i+1 
nc_tab( i ) = nctrans('T2M_SEA','tass','K','near_surface_air_temperature_over_sea','Near-surface Air Temperature Over Sea','')
i=i+1 
nc_tab( i ) = nctrans('W10M_SEA','sfcWindSea','m s-1','wind_speed','Near-surface Wind Speed Over Sea','')
i=i+1 
nc_tab( i ) = nctrans('W10MMAX_SEA','sfcWindmaxSea','m s-1','wind_speed','Maximum Near-surface Wind Speed Over Sea','')
i=i+1 
nc_tab( i ) = nctrans('T2M_SEAICE','tassi','K','near_surface_air_temperature_over_seaice',&
 &'Near-surface Air Temperature Over Sea-ice','')
i=i+1 
nc_tab( i ) = nctrans('W10M_SEAICE','sfcWindSeaice','m s-1','wind_speed','Near-surface Wind Speed Over Sea-ice','')
i=i+1 
nc_tab( i ) = nctrans('SST','sst','K','surface_temperature','Sea Surface Temperature','')
i=i+1 
nc_tab( i ) = nctrans('SIC','sic','-','sea_ice_concentration','Sea Ice Concentration','')
i=i+1 
nc_tab( i ) = nctrans('RNC_SEA','rnss','J m-2','accumulated_surface_net_radiation','Accumulated Surface Net Radiation Sea','')
i=i+1 
nc_tab( i ) = nctrans('SWUC_SEA','rsuss','J m-2','accumulated_surface_upwelling_shortwave_flux_in_air',&
 &'Accumulated Surface Upwelling Shortwave Radiation Over Sea','')
i=i+1 
nc_tab( i ) = nctrans('LWUC_SEA','rluss','J m-2','accumulated_surface_upwelling_longwave_flux_in_air',&
 &'Accumulated Surface Upwelling Longwave Radiation Over Sea','')
i=i+1 
nc_tab( i ) = nctrans('LWDC_SEA','rldss','J m-2','accumulated_surface_downwelling_longwave_flux_in_air',&
 &'Accumulated Surface Downwelling Longwave Radiation Over Sea','')
i=i+1 
nc_tab( i ) = nctrans('SWDC_SEA','rsdss','J m-2','accumulated_surface_downwelling_shortwave_flux_in_air',&
 &'Accumulated Surface Downwelling Shortwave Radiation Over Sea','')
i=i+1 
nc_tab( i ) = nctrans('HC_SEA','hfsss','J m-2','surface_upward_sensible_heat_flux',&
 &'Accumulated Surface Upward Sensible Heat Flux Over Sea','')
i=i+1 
nc_tab( i ) = nctrans('LEC_SEA','hflss','J m-2','surface_upward_latent_heat_flux',&
 &'Accumulated Surface Upward latent heat flux Over Sea','')


! Water

i=i+1 
nc_tab( i ) = nctrans('Z0WATER','z0w','m','roughness_length','Roughness Length For Momentum Over Water','')
i=i+1 
nc_tab( i ) = nctrans('T2M_WAT','tasw','K','near_surface_air_temperature_over_inland_water',&
 &'Near-surface Air Temperature Over Inland Water','')
i=i+1 
nc_tab( i ) = nctrans('HU2M_WAT','hursw','%','relative_humidity_water','Near-surface Relative Humidity Over Water','')
i=i+1 
nc_tab( i ) = nctrans('Q2M_WAT','hussw','kg kg-1','specific_humidity_water','Near-surface Specific Humidity Over Water','')
i=i+1 
nc_tab( i ) = nctrans('TS_WATER','tsw','K','surface_temperature_water','Surface Temperature over Lakes','')
i=i+1 
nc_tab( i ) = nctrans('T_WML','twml','K','mixed_layer_temperature_water','Mixed Layer Water Temperature','')
i=i+1 
nc_tab( i ) = nctrans('T_BOT','twb','K','bottom_layer_temperature_water','Bottom Layer Water Temperature','')
i=i+1 
nc_tab( i ) = nctrans('H_ML','hml','m','mixed_layer_height_water','Water Mixed Layer Height','')
i=i+1 
nc_tab( i ) = nctrans('H_SNOW','sndw','m','snow_depth_water','Snow Depth Over Water','')
i=i+1 
nc_tab( i ) = nctrans('H_ICE','hiw','m','ice_thickness_water','Ice Thickness Over Water','')


! Town

i=i+1 
nc_tab( i ) = nctrans('T2M_TEB','tast','K','near_surface_town_temperature','Near-surface Air Temperature In Town','')
i=i+1 
nc_tab( i ) = nctrans('Q2M_TEB','husst','kg kg-1','specific_humidity_town','Near-surface Specific Humidity In Town','')
i=i+1 
nc_tab( i ) = nctrans('HU2M_TEB','hurst','%','relative_humidity_town','Near-surface Relative Humidity In Town','')


! Patch

i=i+1 
nc_tab( i ) = nctrans('T2M_P','tas','K','near_surface_air_temperature','Near-surface Air Temperature','')
i=i+1 
nc_tab( i ) = nctrans('T2MMAX_P','tasmax','K','air_temperature','Maximum Near-surface air temperature','')
i=i+1 
nc_tab( i ) = nctrans('T2MMIN_P','tasmin','K','air_temperature','Minimum Near-surface air temperature','')
i=i+1 
nc_tab( i ) = nctrans('Q2M_P','huss','kg kg-1','specific_humidity','Near-surface Specific Humidity','')
i=i+1 
nc_tab( i ) = nctrans('HU2M_P','hurs','%','relative_humidity','Near-surface Relative humidity','')
i=i+1 
nc_tab( i ) = nctrans('W10M_P','sfcWind','m s-1','wind_speed','Near-surface wind speed','')
i=i+1 
nc_tab( i ) = nctrans('PSN_P','st','-','snow_fraction_over_land','Snow Fraction','')
i=i+1 
nc_tab( i ) = nctrans('TALB_P','alb','-','surface_total_albedo','Surface Total Albedo','')
i=i+1 
nc_tab( i ) = nctrans('WSNOW_VEGT','snd','kg m-2','total_snow_reservoir','Total Snow Reservoir','')
i=i+1 
nc_tab( i ) = nctrans('DSNOW_VEGT','snd','m','snow_depth','Snow Depth','')
i=i+1 
nc_tab( i ) = nctrans('RNC_P','rns','J m-2','accumulated_surface_net_radiation','Accumulated Surface Net Radiation Land','')
i=i+1 
nc_tab( i ) = nctrans('SWUC_P','rsus','J m-2','accumulated_surface_upwelling_shortwave_flux_in_air',&
 &'Accumulated Surface Upwelling Shortwave Radiation','')
i=i+1 
nc_tab( i ) = nctrans('LWUC_P','rlus','J m-2','accumulated_surface_upwelling_longwave_flux_in_air',&
 &'Accumulated Surface Upwelling Longwave Radiation','')
i=i+1 
nc_tab( i ) = nctrans('LWDC_P','rlds','J m-2','accumulated_surface_downwelling_longwave_flux_in_air',&
 &'Accumulated Surface Downwelling Longwave Radiation','')
i=i+1 
nc_tab( i ) = nctrans('SWDC_P','rsds','J m-2','accumulated_surface_downwelling_shortwave_flux_in_air',&
 &'Accumulated Surface Downwelling Shortwave Radiation','')
i=i+1 
nc_tab( i ) = nctrans('HC_P','hfss','J m-2','surface_upward_sensible_heat_flux','Accumulated Surface Upward Sensible Heat','')
i=i+1 
nc_tab( i ) = nctrans('LEC_P','hfls','J m-2','surface_upward_latent_heat_flux','Accumulated Surface Upward latent heat flux','')
i=i+1 
nc_tab( i ) = nctrans('EVAPC_P','evap','kg m-2','accumulated_evapotranspiration','Accumulated Evapotranspiration','')
i=i+1 
nc_tab( i ) = nctrans('DRAINC_P','drain','kg m-2','accumulated_soil_drainage_flux','Accumulated Soil Drainage Flux','')
i=i+1 
nc_tab( i ) = nctrans('RUNOFFC_P','runoff','kg m-2','accumulated_runoff','Accumulated Supersaturation Runoff','')
i=i+1 
nc_tab( i ) = nctrans('HORTONC_P','horton','kg m-2','accumulated_runoff_horton','Accumulated Horton Runoff','')
i=i+1 
nc_tab( i ) = nctrans('SNOMLTC_P','snmlt','kg m-2','accumulated_snow_melt_flux','Accumulated Snow Melt Flux','')


! 
! Atmosphere 
! 

! Pressure levels

i=i+1 
nc_tab( i ) = nctrans('PNNNNNPOT_VORTICIT','pv','s-1','potential_vorticity','Potential Vorticity','P')
i=i+1 
nc_tab( i ) = nctrans('PNNNNNTHETA_PRIM_W','thetaE','K','equivivalent_potential_temperature',&
 &'Equivivalent Potential Temperature','P')
i=i+1 
nc_tab( i ) = nctrans('PNNNNNTEMPE_POTENT','theta','K','potential_temperature','Potential Temperature','P')
i=i+1 
nc_tab( i ) = nctrans('PNNNNNVITESSE_VE','omega','Pa s-1','vertical_velocity','Vertical Velocity','P')
i=i+1 
nc_tab( i ) = nctrans('PNNNNNHUMI.SPECIFI','hus','kg kg-1','specific_humidity','Specific Humidity','P')
i=i+1 
nc_tab( i ) = nctrans('PNNNNNHUMI_RELAT','hur','%','relative_humidity','Relative Humidity','P')
i=i+1 
nc_tab( i ) = nctrans('PNNNNNWIND.U.PHY','ua','m s-1','eastward_wind','Eastward Wind','P')
i=i+1 
nc_tab( i ) = nctrans('PNNNNNWIND.V.PHY','va','m s-1','northward_wind','Northward wind','P')
i=i+1 
nc_tab( i ) = nctrans('PNNNNNGEOPOTENTI','phi','m2 s-2','geopotential','Geopotential','P')
i=i+1 
nc_tab( i ) = nctrans('PNNNNNGEOPOTENTI','phi','m2 s-2','geopotential','Geopotential','P')
i=i+1 
nc_tab( i ) = nctrans('PNNNNNSOLID_WATER','cli','kg kg-1','cloud_ice','Cloud Ice','P')
i=i+1 
nc_tab( i ) = nctrans('PNNNNNLIQUID_WATER','clw','kg kg-1','cloud_water','Cloud Water','P')
i=i+1 
nc_tab( i ) = nctrans('PNNNNNTEMPERATURE','t','K','temperature','Temperature','P')

!
! Height levels
!

i=i+1 
nc_tab( i ) = nctrans('HNNNNNWIND.U.PHY','ua','m s-1','eastward_wind','Eastward Wind','H')
i=i+1 
nc_tab( i ) = nctrans('HNNNNNWIND.V.PHY','va','m s-1','northward_wind','Northward wind','H')
i=i+1 
nc_tab( i ) = nctrans('HNNNNNHUMI.SPECIFI','hus','kg kg-1','specific_humidity','Specific Humidity','H')
i=i+1 
nc_tab( i ) = nctrans('HNNNNNTEMPERATURE','t','K','temperature','Temperature','H')

! non-hydrostatic

i=i+1 
nc_tab( i ) = nctrans('PNNNNNVERT.VELOC','w','m s-1','vertical_velocity','Vertical Velocity','P')

!
! Model levels
!

i=i+1 
nc_tab( i ) = nctrans('SNNNWIND.U.PHYS','ua','m s-1','eastward_wind','Eastward Wind','S')
i=i+1 
nc_tab( i ) = nctrans('SNNNWIND.V.PHYS','va','m s-1','northward_wind','Northward wind','S')
i=i+1 
nc_tab( i ) = nctrans('SNNNHUMI.SPECIFI','hus','kg kg-1','specific_humidity','Specific Humidity','S')
i=i+1 
nc_tab( i ) = nctrans('SNNNTEMPERATURE','t','K','temperature','Temperature','S')
i=i+1 
nc_tab( i ) = nctrans('SNNNSOLID_WATER','cli','kg kg-1','cloud_ice','Cloud Ice','S')
i=i+1 
nc_tab( i ) = nctrans('SNNNLIQUID_WATER','clw','kg kg-1','cloud_water','Cloud Water','S')


!
! Derived quantities names
!

i=i+1 
nc_tab( i ) = nctrans('TOT.WATER.PRECIP','twpr','kg m-2','total_water_precipitation','Total Precipitation Water','')
i=i+1 
nc_tab( i ) = nctrans('TOT.SOLID.PRECIP','tspr','kg m-2','total_solid_precipitation','Total Solid Precipitation','')
i=i+1 
nc_tab( i ) = nctrans('TOT.NEB.WAT','tclw','kg m-2','cloud_water','Vertical Integral of Cloud Water','')
i=i+1 
nc_tab( i ) = nctrans('TOT.NEB.ICE','tcli','kg m-2','cloud_ice','Vertical Integral of Cloud Ice','')


!
! Misc
!
i=i+1 
nc_tab( i ) = nctrans('PATCH','pf','-','patch_fraction_of_total_grid_value','Patch Fraction','')
