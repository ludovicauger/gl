from math import *
import copy

# define MARS attributes
attr={}
attr["STRF"]={"grb":"1", "descr":"Stream function" , "units": "[m**2 s**-1]", "table": "128"}
attr["VP"]={"grb":"2", "descr":"Velocity potential" , "units": "[m**2 s**-1]", "table": "128"}
attr["PT"]={"grb":"3", "descr":"Potential temperature" , "units": "[K]", "table": "128"}
attr["EQPT"]={"grb":"4", "descr":"Equivalent potential temperature" , "units": "[K]", "table": "128"}
attr["SEPT"]={"grb":"5", "descr":"Saturated equivalent potential temperature" , "units": "[K]", "table": "128"}
attr["SSFR"]={"grb":"6", "descr":"Soil sand fraction" , "units": "[(0 - 1)]", "table": "128"}
attr["SCFR"]={"grb":"7", "descr":"Soil clay fraction" , "units": "[(0 - 1)]", "table": "128"}
attr["SRO"]={"grb":"8", "descr":"Surface runoff" , "units": "[m]", "table": "128"}
attr["SSRO"]={"grb":"9", "descr":"Sub-surface runoff" , "units": "[m]", "table": "128"}
attr["WS"]={"grb":"10", "descr":"Wind speed" , "units": "[m s**-1]", "table": "128"}
attr["UDVW"]={"grb":"11", "descr":"U component of divergent wind" , "units": "[m s**-1]", "table": "128"}
attr["VDVW"]={"grb":"12", "descr":"V component of divergent wind" , "units": "[m s**-1]", "table": "128"}
attr["URTW"]={"grb":"13", "descr":"U component of rotational wind" , "units": "[m s**-1]", "table": "128"}
attr["VRTW"]={"grb":"14", "descr":"V component of rotational wind" , "units": "[m s**-1]", "table": "128"}
attr["ALUVP"]={"grb":"15", "descr":"UV visible albedo for direct radiation" , "units": "[(0 - 1)]", "table": "128"}
attr["ALUVD"]={"grb":"16", "descr":"UV visible albedo for diffuse radiation" , "units": "[(0 - 1)]", "table": "128"}
attr["ALNIP"]={"grb":"17", "descr":"Near IR albedo for direct radiation" , "units": "[(0 - 1)]", "table": "128"}
attr["ALNID"]={"grb":"18", "descr":"Near IR albedo for diffuse radiation" , "units": "[(0 - 1)]", "table": "128"}
attr["UVCS"]={"grb":"19", "descr":"Clear sky surface UV" , "units": "[J m**-2]", "table": "128"}
attr["PARCS"]={"grb":"20", "descr":"Clear sky surface photosynthetically active radiation" , "units": "[J m**-2]", "table": "128"}
attr["UCTP"]={"grb":"21", "descr":"Unbalanced component of temperature" , "units": "[K]", "table": "128"}
attr["UCLN"]={"grb":"22", "descr":"Unbalanced component of logarithm of surface pressure" , "units": "[~]", "table": "128"}
attr["UCDV"]={"grb":"23", "descr":"Unbalanced component of divergence" , "units": "[s**-1]", "table": "128"}
attr["CL"]={"grb":"26", "descr":"Lake cover" , "units": "[(0 - 1)]", "table": "128"}
attr["CVL"]={"grb":"27", "descr":"Low vegetation cover" , "units": "[(0 - 1)]", "table": "128"}
attr["CVH"]={"grb":"28", "descr":"High vegetation cover" , "units": "[(0 - 1)]", "table": "128"}
attr["TVL"]={"grb":"29", "descr":"Type of low vegetation" , "units": "[~]", "table": "128"}
attr["TVH"]={"grb":"30", "descr":"Type of high vegetation" , "units": "[~]", "table": "128"}
attr["CI"]={"grb":"31", "descr":"Sea-ice cover" , "units": "[(0 - 1)]", "table": "128"}
attr["ASN"]={"grb":"32", "descr":"Snow albedo" , "units": "[(0 - 1)]", "table": "128"}
attr["RSN"]={"grb":"33", "descr":"Snow density" , "units": "[kg m**-3]", "table": "128"}
attr["SST"]={"grb":"34", "descr":"Sea surface temperature" , "units": "[K]", "table": "128"}
attr["ISTL1"]={"grb":"35", "descr":"Ice temperature layer 1" , "units": "[K]", "table": "128"}
attr["ISTL2"]={"grb":"36", "descr":"Ice temperature layer 2" , "units": "[K]", "table": "128"}
attr["ISTL3"]={"grb":"37", "descr":"Ice temperature layer 3" , "units": "[K]", "table": "128"}
attr["ISTL4"]={"grb":"38", "descr":"Ice temperature layer 4" , "units": "[K]", "table": "128"}
attr["SWVL1"]={"grb":"39", "descr":"Volumetric soil water layer 1" , "units": "[m**3 m**-3]", "table": "128"}
attr["SWVL2"]={"grb":"40", "descr":"Volumetric soil water layer 2" , "units": "[m**3 m**-3]", "table": "128"}
attr["SWVL3"]={"grb":"41", "descr":"Volumetric soil water layer 3" , "units": "[m**3 m**-3]", "table": "128"}
attr["SWVL4"]={"grb":"42", "descr":"Volumetric soil water layer 4" , "units": "[m**3 m**-3]", "table": "128"}
attr["SLT"]={"grb":"43", "descr":"Soil type" , "units": "[~]", "table": "128"}
attr["ES"]={"grb":"44", "descr":"Snow evaporation" , "units": "[m of water equivalent]", "table": "128"}
attr["SMLT"]={"grb":"45", "descr":"Snowmelt" , "units": "[m of water equivalent]", "table": "128"}
attr["SDUR"]={"grb":"46", "descr":"Solar duration" , "units": "[s]", "table": "128"}
attr["DSRP"]={"grb":"47", "descr":"Direct solar radiation" , "units": "[W m**-2]", "table": "128"}
attr["MAGSS"]={"grb":"48", "descr":"Magnitude of surface stress" , "units": "[N m**-2 s]", "table": "128"}
attr["10FG"]={"grb":"49", "descr":"10 metre wind gust" , "units": "[m s**-1]", "table": "128"}
attr["LSPF"]={"grb":"50", "descr":"Large-scale precipitation fraction" , "units": "[s]", "table": "128"}
attr["MX2T24"]={"grb":"51", "descr":"Maximum temperature at 2 metres in the last 24 hours" , "units": "[K]", "table": "128"}
attr["MN2T24"]={"grb":"52", "descr":"Minimum temperature at 2 metres in the last 24 hours" , "units": "[K]", "table": "128"}
attr["MONT"]={"grb":"53", "descr":"Montgomery potential" , "units": "[m**2 s**-2]", "table": "128"}
attr["PRES"]={"grb":"54", "descr":"Pressure" , "units": "[Pa]", "table": "128"}
attr["MEAN2T24"]={"grb":"55", "descr":"Mean temperature at 2 metres in the last 24 hours" , "units": "[K]", "table": "128"}
attr["MN2D24"]={"grb":"56", "descr":"Mean 2 metre dewpoint temperature in the last 24 hours" , "units": "[K]", "table": "128"}
attr["UVB"]={"grb":"57", "descr":"Downward UV radiation at the surface" , "units": "[J m**-2]", "table": "128"}
attr["PAR"]={"grb":"58", "descr":"Photosynthetically active radiation at the surface" , "units": "[J m**-2]", "table": "128"}
attr["CAPE"]={"grb":"59", "descr":"Convective available potential energy" , "units": "[J kg**-1]", "table": "128"}
attr["PV"]={"grb":"60", "descr":"Potential vorticity" , "units": "[K m**2 kg**-1 s**-1]", "table": "128"}
attr["OBCT"]={"grb":"62", "descr":"Observation count" , "units": "[~]", "table": "128"}
attr["STSKTD"]={"grb":"63", "descr":"Start time for skin temperature difference" , "units": "[s]", "table": "128"}
attr["FTSKTD"]={"grb":"64", "descr":"Finish time for skin temperature difference" , "units": "[s]", "table": "128"}
attr["SKTD"]={"grb":"65", "descr":"Skin temperature difference" , "units": "[K]", "table": "128"}
attr["LAI_LV"]={"grb":"66", "descr":"Leaf area index, low vegetation" , "units": "[m**2 m**-2]", "table": "128"}
attr["LAI_HV"]={"grb":"67", "descr":"Leaf area index, high vegetation" , "units": "[m**2 m**-2]", "table": "128"}
attr["MSR_LV"]={"grb":"68", "descr":"Minimum stomatal resistance, low vegetation" , "units": "[s m**-1]", "table": "128"}
attr["MSR_HV"]={"grb":"69", "descr":"Minimum stomatal resistance, high vegetation" , "units": "[s m**-1]", "table": "128"}
attr["BC_LV"]={"grb":"70", "descr":"Biome cover, low vegetation" , "units": "[(0 - 1)]", "table": "128"}
attr["BC_HV"]={"grb":"71", "descr":"Biome cover, high vegetation" , "units": "[(0 - 1)]", "table": "128"}
attr["ISSRD"]={"grb":"72", "descr":"Instantaneous surface solar radiation downwards" , "units": "[W m**-2]", "table": "128"}
attr["ISTRD"]={"grb":"73", "descr":"Instantaneous surface thermal radiation downwards" , "units": "[W m**-2]", "table": "128"}
attr["SDFOR"]={"grb":"74", "descr":"Standard deviation of filtered subgrid orography" , "units": "[m]", "table": "128"}
attr["CRWC"]={"grb":"75", "descr":"Specific rain water content" , "units": "[kg kg**-1]", "table": "128"}
attr["CSWC"]={"grb":"76", "descr":"Specific snow water content" , "units": "[kg kg**-1]", "table": "128"}
attr["ETADOT"]={"grb":"77", "descr":"Eta-coordinate vertical velocity" , "units": "[s**-1]", "table": "128"}
attr["TCLW"]={"grb":"78", "descr":"Total column liquid water" , "units": "[kg m**-2]", "table": "128"}
attr["TCIW"]={"grb":"79", "descr":"Total column ice water" , "units": "[kg m**-2]", "table": "128"}
attr["MX2T6"]={"grb":"121", "descr":"Maximum temperature at 2 metres in the last 6 hours" , "units": "[K]", "table": "128"}
attr["MN2T6"]={"grb":"122", "descr":"Minimum temperature at 2 metres in the last 6 hours" , "units": "[K]", "table": "128"}
attr["10FG6"]={"grb":"123", "descr":"10 metre wind gust in the last 6 hours" , "units": "[m s**-1]", "table": "128"}
attr["EMIS"]={"grb":"124", "descr":"Surface emissivity" , "units": "[dimensionless]", "table": "128"}
attr["VITE"]={"grb":"125", "descr":"Vertically integrated total energy" , "units": "[J m**-2]", "table": "128"}
attr["AT"]={"grb":"127", "descr":"Atmospheric tide" , "units": "[~]", "table": "128"}
attr["BV"]={"grb":"128", "descr":"Budget values" , "units": "[~]", "table": "128"}
attr["Z"]={"grb":"129", "descr":"Geopotential" , "units": "[m**2 s**-2]", "table": "128"}
attr["T"]={"grb":"130", "descr":"Temperature" , "units": "[K]", "table": "128"}
attr["U"]={"grb":"131", "descr":"U component of wind" , "units": "[m s**-1]", "table": "128"}
attr["V"]={"grb":"132", "descr":"V component of wind" , "units": "[m s**-1]", "table": "128"}
attr["Q"]={"grb":"133", "descr":"Specific humidity" , "units": "[kg kg**-1]", "table": "128"}
attr["SP"]={"grb":"134", "descr":"Surface pressure" , "units": "[Pa]", "table": "128"}
attr["W"]={"grb":"135", "descr":"Vertical velocity" , "units": "[Pa s**-1]", "table": "128"}
attr["TCW"]={"grb":"136", "descr":"Total column water" , "units": "[kg m**-2]", "table": "128"}
attr["TCWV"]={"grb":"137", "descr":"Total column water vapour" , "units": "[kg m**-2]", "table": "128"}
attr["VO"]={"grb":"138", "descr":"Vorticity (relative)" , "units": "[s**-1]", "table": "128"}
attr["STL1"]={"grb":"139", "descr":"Soil temperature level 1" , "units": "[K]", "table": "128"}
attr["SWL1"]={"grb":"140", "descr":"Soil wetness level 1" , "units": "[m of water equivalent]", "table": "128"}
attr["SD"]={"grb":"141", "descr":"Snow depth" , "units": "[m of water equivalent]", "table": "128"}
attr["LSP"]={"grb":"142", "descr":"Large-scale precipitation" , "units": "[m]", "table": "128"}
attr["CP"]={"grb":"143", "descr":"Convective precipitation" , "units": "[m]", "table": "128"}
attr["SF"]={"grb":"144", "descr":"Snowfall" , "units": "[m of water equivalent]", "table": "128"}
attr["BLD"]={"grb":"145", "descr":"Boundary layer dissipation" , "units": "[J m**-2]", "table": "128"}
attr["SSHF"]={"grb":"146", "descr":"Surface sensible heat flux" , "units": "[J m**-2]", "table": "128"}
attr["SLHF"]={"grb":"147", "descr":"Surface latent heat flux" , "units": "[J m**-2]", "table": "128"}
attr["CHNK"]={"grb":"148", "descr":"Charnock" , "units": "[~]", "table": "128"}
attr["SNR"]={"grb":"149", "descr":"Surface net radiation" , "units": "[J m**-2]", "table": "128"}
attr["TNR"]={"grb":"150", "descr":"Top net radiation" , "units": "[W m**-2]", "table": "128"}
attr["MSL"]={"grb":"151", "descr":"Mean sea level pressure" , "units": "[Pa]", "table": "128"}
attr["LNSP"]={"grb":"152", "descr":"Logarithm of surface pressure" , "units": "[~]", "table": "128"}
attr["SWHR"]={"grb":"153", "descr":"Short-wave heating rate" , "units": "[K]", "table": "128"}
attr["LWHR"]={"grb":"154", "descr":"Long-wave heating rate" , "units": "[K]", "table": "128"}
attr["D"]={"grb":"155", "descr":"Divergence" , "units": "[s**-1]", "table": "128"}
attr["GH"]={"grb":"156", "descr":"Geopotential Height" , "units": "[gpm]", "table": "128"}
attr["R"]={"grb":"157", "descr":"Relative humidity" , "units": "[%]", "table": "128"}
attr["TSP"]={"grb":"158", "descr":"Tendency of surface pressure" , "units": "[Pa s**-1]", "table": "128"}
attr["BLH"]={"grb":"159", "descr":"Boundary layer height" , "units": "[m]", "table": "128"}
attr["SDOR"]={"grb":"160", "descr":"Standard deviation of orography" , "units": "[~]", "table": "128"}
attr["ISOR"]={"grb":"161", "descr":"Anisotropy of sub-gridscale orography" , "units": "[~]", "table": "128"}
attr["ANOR"]={"grb":"162", "descr":"Angle of sub-gridscale orography" , "units": "[radians]", "table": "128"}
attr["SLOR"]={"grb":"163", "descr":"Slope of sub-gridscale orography" , "units": "[~]", "table": "128"}
attr["TCC"]={"grb":"164", "descr":"Total cloud cover" , "units": "[(0 - 1)]", "table": "128"}
attr["10U"]={"grb":"165", "descr":"10 metre U wind component" , "units": "[m s**-1]", "table": "128"}
attr["10V"]={"grb":"166", "descr":"10 metre V wind component" , "units": "[m s**-1]", "table": "128"}
attr["2T"]={"grb":"167", "descr":"2 metre temperature" , "units": "[K]", "table": "128"}
attr["2D"]={"grb":"168", "descr":"2 metre dewpoint temperature" , "units": "[K]", "table": "128"}
attr["SSRD"]={"grb":"169", "descr":"Surface solar radiation downwards" , "units": "[J m**-2]", "table": "128"}
attr["STL2"]={"grb":"170", "descr":"Soil temperature level 2" , "units": "[K]", "table": "128"}
attr["SWL2"]={"grb":"171", "descr":"Soil wetness level 2" , "units": "[m of water equivalent]", "table": "128"}
attr["LSM"]={"grb":"172", "descr":"Land-sea mask" , "units": "[(0 - 1)]", "table": "128"}
attr["SR"]={"grb":"173", "descr":"Surface roughness" , "units": "[m]", "table": "128"}
attr["AL"]={"grb":"174", "descr":"Albedo" , "units": "[(0 - 1)]", "table": "128"}
attr["STRD"]={"grb":"175", "descr":"Surface thermal radiation downwards" , "units": "[J m**-2]", "table": "128"}
attr["SSR"]={"grb":"176", "descr":"Surface net solar radiation" , "units": "[J m**-2]", "table": "128"}
attr["STR"]={"grb":"177", "descr":"Surface thermal radiation" , "units": "[J m**-2]", "table": "128"}
attr["TSR"]={"grb":"178", "descr":"Top solar radiation" , "units": "[J m**-2]", "table": "128"}
attr["TTR"]={"grb":"179", "descr":"Top thermal radiation" , "units": "[J m**-2]", "table": "128"}
attr["EWSS"]={"grb":"180", "descr":"East-West surface stress" , "units": "[N m**-2 s]", "table": "128"}
attr["NSSS"]={"grb":"181", "descr":"North-South surface stress" , "units": "[N m**-2 s]", "table": "128"}
attr["E"]={"grb":"182", "descr":"Evaporation" , "units": "[m of water equivalent]", "table": "128"}
attr["STL3"]={"grb":"183", "descr":"Soil temperature level 3" , "units": "[K]", "table": "128"}
attr["SWL3"]={"grb":"184", "descr":"Soil wetness level 3" , "units": "[m of water equivalent]", "table": "128"}
attr["CCC"]={"grb":"185", "descr":"Convective cloud cover" , "units": "[(0 - 1)]", "table": "128"}
attr["LCC"]={"grb":"186", "descr":"Low cloud cover" , "units": "[(0 - 1)]", "table": "128"}
attr["MCC"]={"grb":"187", "descr":"Medium cloud cover" , "units": "[(0 - 1)]", "table": "128"}
attr["HCC"]={"grb":"188", "descr":"High cloud cover" , "units": "[(0 - 1)]", "table": "128"}
attr["SUND"]={"grb":"189", "descr":"Sunshine duration" , "units": "[s]", "table": "128"}
attr["EWOV"]={"grb":"190", "descr":"East-West component of sub-gridscale orographic variance" , "units": "[m**2]", "table": "128"}
attr["NSOV"]={"grb":"191", "descr":"North-South component of sub-gridscale orographic variance" , "units": "[m**2]", "table": "128"}
attr["NWOV"]={"grb":"192", "descr":"North-West/South-East component of sub-gridscale orographic variance" , "units": "[m**2]", "table": "128"}
attr["NEOV"]={"grb":"193", "descr":"North-East/South-West component of sub-gridscale orographic variance" , "units": "[m**2]", "table": "128"}
attr["BTMP"]={"grb":"194", "descr":"Brightness temperature" , "units": "[K]", "table": "128"}
attr["LGWS"]={"grb":"195", "descr":"Longitudinal component of gravity wave stress" , "units": "[N m**-2 s]", "table": "128"}
attr["MGWS"]={"grb":"196", "descr":"Meridional component of gravity wave stress" , "units": "[N m**-2 s]", "table": "128"}
attr["GWD"]={"grb":"197", "descr":"Gravity wave dissipation" , "units": "[J m**-2]", "table": "128"}
attr["SRC"]={"grb":"198", "descr":"Skin reservoir content" , "units": "[m of water equivalent]", "table": "128"}
attr["VEG"]={"grb":"199", "descr":"Vegetation fraction" , "units": "[(0 - 1)]", "table": "128"}
attr["VSO"]={"grb":"200", "descr":"Variance of sub-gridscale orography" , "units": "[m**2]", "table": "128"}
attr["MX2T"]={"grb":"201", "descr":"Maximum temperature at 2 metres since previous post-processing" , "units": "[K]", "table": "128"}
attr["MN2T"]={"grb":"202", "descr":"Minimum temperature at 2 metres since previous post-processing" , "units": "[K]", "table": "128"}
attr["O3"]={"grb":"203", "descr":"Ozone mass mixing ratio" , "units": "[kg kg**-1]", "table": "128"}
attr["PAW"]={"grb":"204", "descr":"Precipitation analysis weights" , "units": "[~]", "table": "128"}
attr["RO"]={"grb":"205", "descr":"Runoff" , "units": "[m]", "table": "128"}
attr["TCO3"]={"grb":"206", "descr":"Total column ozone" , "units": "[kg m**-2]", "table": "128"}
attr["10SI"]={"grb":"207", "descr":"10 metre wind speed" , "units": "[m s**-1]", "table": "128"}
attr["TSRC"]={"grb":"208", "descr":"Top net solar radiation, clear sky" , "units": "[J m**-2]", "table": "128"}
attr["TTRC"]={"grb":"209", "descr":"Top net thermal radiation, clear sky" , "units": "[J m**-2]", "table": "128"}
attr["SSRC"]={"grb":"210", "descr":"Surface net solar radiation, clear sky" , "units": "[J m**-2]", "table": "128"}
attr["STRC"]={"grb":"211", "descr":"Surface net thermal radiation, clear sky" , "units": "[J m**-2]", "table": "128"}
attr["TISR"]={"grb":"212", "descr":"TOA incident solar radiation" , "units": "[J m**-2]", "table": "128"}
attr["VIMD"]={"grb":"213", "descr":"Vertically integrated moisture divergence" , "units": "[kg m**-2]", "table": "128"}
attr["DHR"]={"grb":"214", "descr":"Diabatic heating by radiation" , "units": "[K]", "table": "128"}
attr["DHVD"]={"grb":"215", "descr":"Diabatic heating by vertical diffusion" , "units": "[K]", "table": "128"}
attr["DHCC"]={"grb":"216", "descr":"Diabatic heating by cumulus convection" , "units": "[K]", "table": "128"}
attr["DHLC"]={"grb":"217", "descr":"Diabatic heating large-scale condensation" , "units": "[K]", "table": "128"}
attr["VDZW"]={"grb":"218", "descr":"Vertical diffusion of zonal wind" , "units": "[m s**-1]", "table": "128"}
attr["VDMW"]={"grb":"219", "descr":"Vertical diffusion of meridional wind" , "units": "[m s**-1]", "table": "128"}
attr["EWGD"]={"grb":"220", "descr":"East-West gravity wave drag tendency" , "units": "[m s**-1]", "table": "128"}
attr["NSGD"]={"grb":"221", "descr":"North-South gravity wave drag tendency" , "units": "[m s**-1]", "table": "128"}
attr["CTZW"]={"grb":"222", "descr":"Convective tendency of zonal wind" , "units": "[m s**-1]", "table": "128"}
attr["CTMW"]={"grb":"223", "descr":"Convective tendency of meridional wind" , "units": "[m s**-1]", "table": "128"}
attr["VDH"]={"grb":"224", "descr":"Vertical diffusion of humidity" , "units": "[kg kg**-1]", "table": "128"}
attr["HTCC"]={"grb":"225", "descr":"Humidity tendency by cumulus convection" , "units": "[kg kg**-1]", "table": "128"}
attr["HTLC"]={"grb":"226", "descr":"Humidity tendency by large-scale condensation" , "units": "[kg kg**-1]", "table": "128"}
attr["CRNH"]={"grb":"227", "descr":"Tendency due to removal of negative humidity" , "units": "[kg kg**-1]", "table": "128"}
attr["TP"]={"grb":"228", "descr":"Total precipitation" , "units": "[m]", "table": "128"}
attr["IEWS"]={"grb":"229", "descr":"Instantaneous X surface stress" , "units": "[N m**-2]", "table": "128"}
attr["INSS"]={"grb":"230", "descr":"Instantaneous Y surface stress" , "units": "[N m**-2]", "table": "128"}
attr["ISHF"]={"grb":"231", "descr":"Instantaneous surface heat flux" , "units": "[W m**-2]", "table": "128"}
attr["IE"]={"grb":"232", "descr":"Instantaneous moisture flux" , "units": "[kg m**-2 s**-1]", "table": "128"}
attr["ASQ"]={"grb":"233", "descr":"Apparent surface humidity" , "units": "[kg kg**-1]", "table": "128"}
attr["LSRH"]={"grb":"234", "descr":"Logarithm of surface roughness length for heat" , "units": "[~]", "table": "128"}
attr["SKT"]={"grb":"235", "descr":"Skin temperature" , "units": "[K]", "table": "128"}
attr["STL4"]={"grb":"236", "descr":"Soil temperature level 4" , "units": "[K]", "table": "128"}
attr["SWL4"]={"grb":"237", "descr":"Soil wetness level 4" , "units": "[m]", "table": "128"}
attr["TSN"]={"grb":"238", "descr":"Temperature of snow layer" , "units": "[K]", "table": "128"}
attr["CSF"]={"grb":"239", "descr":"Convective snowfall" , "units": "[m of water equivalent]", "table": "128"}
attr["LSF"]={"grb":"240", "descr":"Large-scale snowfall" , "units": "[m of water equivalent]", "table": "128"}
attr["ACF"]={"grb":"241", "descr":"Accumulated cloud fraction tendency" , "units": "[(-1 to 1)]", "table": "128"}
attr["ALW"]={"grb":"242", "descr":"Accumulated liquid water tendency" , "units": "[(-1 to 1)]", "table": "128"}
attr["FAL"]={"grb":"243", "descr":"Forecast albedo" , "units": "[(0 - 1)]", "table": "128"}
attr["FSR"]={"grb":"244", "descr":"Forecast surface roughness" , "units": "[m]", "table": "128"}
attr["FLSR"]={"grb":"245", "descr":"Forecast logarithm of surface roughness for heat" , "units": "[~]", "table": "128"}
attr["CLWC"]={"grb":"246", "descr":"Specific cloud liquid water content" , "units": "[kg kg**-1]", "table": "128"}
attr["CIWC"]={"grb":"247", "descr":"Specific cloud ice water content" , "units": "[kg kg**-1]", "table": "128"}
attr["CC"]={"grb":"248", "descr":"Cloud cover" , "units": "[(0 - 1)]", "table": "128"}
attr["AIW"]={"grb":"249", "descr":"Accumulated ice water tendency" , "units": "[(-1 to 1)]", "table": "128"}
attr["ICE"]={"grb":"250", "descr":"Ice age" , "units": "[(0 - 1)]", "table": "128"}
attr["ATTE"]={"grb":"251", "descr":"Adiabatic tendency of temperature" , "units": "[K]", "table": "128"}
attr["ATHE"]={"grb":"252", "descr":"Adiabatic tendency of humidity" , "units": "[kg kg**-1]", "table": "128"}
attr["ATZE"]={"grb":"253", "descr":"Adiabatic tendency of zonal wind" , "units": "[m s**-1]", "table": "128"}
attr["ATMW"]={"grb":"254", "descr":"Adiabatic tendency of meridional wind" , "units": "[m s**-1]", "table": "128"}
attr["AERMR01"]={"grb":"001", "descr":"Sea Salt Aerosol (0.03 - 0.5 um) Mixing Ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AERMR02"]={"grb":"002", "descr":"Sea Salt Aerosol (0.5 - 5 um) Mixing Ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AERMR03"]={"grb":"003", "descr":"Sea Salt Aerosol (5 - 20 um) Mixing Ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AERMR04"]={"grb":"004", "descr":"Dust Aerosol (0.03 - 0.55 um) Mixing Ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AERMR05"]={"grb":"005", "descr":"Dust Aerosol (0.55 - 0.9 um) Mixing Ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AERMR06"]={"grb":"006", "descr":"Dust Aerosol (0.9 - 20 um) Mixing Ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AERMR07"]={"grb":"007", "descr":"Hydrophobic Organic Matter Aerosol Mixing Ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AERMR08"]={"grb":"008", "descr":"Hydrophilic Organic Matter Aerosol Mixing Ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AERMR09"]={"grb":"009", "descr":"Hydrophobic Black Carbon Aerosol Mixing Ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AERMR10"]={"grb":"010", "descr":"Hydrophilic Black Carbon Aerosol Mixing Ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AERMR11"]={"grb":"011", "descr":"Sulphate Aerosol Mixing Ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AERMR12"]={"grb":"012", "descr":"Aerosol type 12 mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AERMR13"]={"grb":"013", "descr":"Aerosol type 13 mass mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AERMR14"]={"grb":"014", "descr":"Aerosol type 14 mass mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AERMR15"]={"grb":"015", "descr":"Aerosol type 15 mass mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AERGN01"]={"grb":"016", "descr":"Aerosol type 1 source/gain accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERGN02"]={"grb":"017", "descr":"Aerosol type 2 source/gain accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERGN03"]={"grb":"018", "descr":"Aerosol type 3 source/gain accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERGN04"]={"grb":"019", "descr":"Aerosol type 4 source/gain accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERGN05"]={"grb":"020", "descr":"Aerosol type 5 source/gain accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERGN06"]={"grb":"021", "descr":"Aerosol type 6 source/gain accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERGN07"]={"grb":"022", "descr":"Aerosol type 7 source/gain accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERGN08"]={"grb":"023", "descr":"Aerosol type 8 source/gain accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERGN09"]={"grb":"024", "descr":"Aerosol type 9 source/gain accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERGN10"]={"grb":"025", "descr":"Aerosol type 10 source/gain accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERGN11"]={"grb":"026", "descr":"Aerosol type 11 source/gain accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERGN12"]={"grb":"027", "descr":"Aerosol type 12 source/gain accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERPR03"]={"grb":"028", "descr":"SO4 aerosol precursor mass mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AERWV01"]={"grb":"029", "descr":"Water vapour mixing ratio for hydrophilic aerosols in mode 1" , "units": "[kg kg**-1]", "table": "210"}
attr["AERWV02"]={"grb":"030", "descr":"Water vapour mixing ratio for hydrophilic aerosols in mode 2" , "units": "[kg kg**-1]", "table": "210"}
attr["AERLS01"]={"grb":"031", "descr":"Aerosol type 1 sink/loss accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERLS02"]={"grb":"032", "descr":"Aerosol type 2 sink/loss accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERLS03"]={"grb":"033", "descr":"Aerosol type 3 sink/loss accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERLS04"]={"grb":"034", "descr":"Aerosol type 4 sink/loss accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERLS05"]={"grb":"035", "descr":"Aerosol type 5 sink/loss accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERLS06"]={"grb":"036", "descr":"Aerosol type 6 sink/loss accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERLS07"]={"grb":"037", "descr":"Aerosol type 7 sink/loss accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERLS08"]={"grb":"038", "descr":"Aerosol type 8 sink/loss accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERLS09"]={"grb":"039", "descr":"Aerosol type 9 sink/loss accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERLS10"]={"grb":"040", "descr":"Aerosol type 10 sink/loss accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERLS11"]={"grb":"041", "descr":"Aerosol type 11 sink/loss accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["AERLS12"]={"grb":"042", "descr":"Aerosol type 12 sink/loss accumulated" , "units": "[kg m**-2]", "table": "210"}
attr["EMDMS"]={"grb":"043", "descr":"DMS surface emission" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["AERWV03"]={"grb":"044", "descr":"Water vapour mixing ratio for hydrophilic aerosols in mode 3" , "units": "[kg kg**-1]", "table": "210"}
attr["AERWV04"]={"grb":"045", "descr":"Water vapour mixing ratio for hydrophilic aerosols in mode 4" , "units": "[kg kg**-1]", "table": "210"}
attr["AERPR"]={"grb":"046", "descr":"Aerosol precursor mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AERSM"]={"grb":"047", "descr":"Aerosol small mode mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AERLG"]={"grb":"048", "descr":"Aerosol large mode mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["AODPR"]={"grb":"049", "descr":"Aerosol precursor optical depth" , "units": "[dimensionless]", "table": "210"}
attr["AODSM"]={"grb":"050", "descr":"Aerosol small mode optical depth" , "units": "[dimensionless]", "table": "210"}
attr["AODLG"]={"grb":"051", "descr":"Aerosol large mode optical depth" , "units": "[dimensionless]", "table": "210"}
attr["AERDEP"]={"grb":"052", "descr":"Dust emission potential" , "units": "[kg s**2 m**-5]", "table": "210"}
attr["AERLTS"]={"grb":"053", "descr":"Lifting threshold speed" , "units": "[m s**-1]", "table": "210"}
attr["AERSCC"]={"grb":"054", "descr":"Soil clay content" , "units": "[%]", "table": "210"}
attr["OCNUC"]={"grb":"057", "descr":"Mixing ration of organic carbon aerosol, nucleation mode" , "units": "[kg kg**-1]", "table": "210"}
attr["MONOT"]={"grb":"058", "descr":"Monoterpene precursor mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["SOAPR"]={"grb":"059", "descr":"Secondary organic precursor mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["CO2"]={"grb":"061", "descr":"Carbon Dioxide" , "units": "[kg kg**-1]", "table": "210"}
attr["CH4"]={"grb":"062", "descr":"Methane" , "units": "[kg kg**-1]", "table": "210"}
attr["N2O"]={"grb":"063", "descr":"Nitrous oxide" , "units": "[kg kg**-1]", "table": "210"}
attr["TCCO2"]={"grb":"064", "descr":"Total column Carbon Dioxide" , "units": "[kg m**-2]", "table": "210"}
attr["TCCH4"]={"grb":"065", "descr":"Total column Methane" , "units": "[kg m**-2]", "table": "210"}
attr["TCN2O"]={"grb":"066", "descr":"Total column Nitrous oxide" , "units": "[kg m**-2]", "table": "210"}
attr["CO2OF"]={"grb":"067", "descr":"Ocean flux of Carbon Dioxide" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["CO2NBF"]={"grb":"068", "descr":"Natural biosphere flux of Carbon Dioxide" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["CO2APF"]={"grb":"069", "descr":"Anthropogenic emissions of Carbon Dioxide" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["CH4F"]={"grb":"070", "descr":"Methane Surface Fluxes" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["KCH4"]={"grb":"071", "descr":"Methane loss rate due to radical hydroxyl (OH)" , "units": "[s**-1]", "table": "210"}
attr["PM1"]={"grb":"072", "descr":"Particulate matter d < 1 um" , "units": "[kg m**-3]", "table": "210"}
attr["PM2P5"]={"grb":"073", "descr":"Particulate matter d < 2.5 um" , "units": "[kg m**-3]", "table": "210"}
attr["PM10"]={"grb":"074", "descr":"Particulate matter d < 10 um" , "units": "[kg m**-3]", "table": "210"}
attr["CO2FIRE"]={"grb":"080", "descr":"Wildfire flux of Carbon Dioxide" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["COFIRE"]={"grb":"081", "descr":"Wildfire flux of Carbon Monoxide" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["CH4FIRE"]={"grb":"082", "descr":"Wildfire flux of Methane" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["NMHCFIRE"]={"grb":"083", "descr":"Wildfire flux of Non-Methane Hydro-Carbons" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["H2FIRE"]={"grb":"084", "descr":"Wildfire flux of Hydrogen" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["NOXFIRE"]={"grb":"085", "descr":"Wildfire flux of Nitrogen Oxides NOx" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["N2OFIRE"]={"grb":"086", "descr":"Wildfire flux of Nitrous Oxide" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["PM2P5FIRE"]={"grb":"087", "descr":"Wildfire flux of Particulate Matter PM2.5" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["TPMFIRE"]={"grb":"088", "descr":"Wildfire flux of Total Particulate Matter" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["TCFIRE"]={"grb":"089", "descr":"Wildfire flux of Total Carbon in Aerosols" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["OCFIRE"]={"grb":"090", "descr":"Wildfire flux of Organic Carbon" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["BCFIRE"]={"grb":"091", "descr":"Wildfire flux of Black Carbon" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["CFIRE"]={"grb":"092", "descr":"Wildfire overall flux of burnt Carbon" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C4FFIRE"]={"grb":"093", "descr":"Wildfire fraction of C4 plants" , "units": "[dimensionless]", "table": "210"}
attr["VEGFIRE"]={"grb":"094", "descr":"Wildfire vegetation map index" , "units": "[dimensionless]", "table": "210"}
attr["CCFIRE"]={"grb":"095", "descr":"Wildfire Combustion Completeness" , "units": "[dimensionless]", "table": "210"}
attr["FLFIRE"]={"grb":"096", "descr":"Wildfire Fuel Load: Carbon per unit area" , "units": "[kg m**-2]", "table": "210"}
attr["BFFIRE"]={"grb":"097", "descr":"Wildfire fraction of area burnt" , "units": "[dimensionless]", "table": "210"}
attr["OAFIRE"]={"grb":"098", "descr":"Wildfire observed area" , "units": "[m**2]", "table": "210"}
attr["FRPFIRE"]={"grb":"099", "descr":"Wildfire radiative power" , "units": "[W m**-2]", "table": "210"}
attr["CRFIRE"]={"grb":"100", "descr":"Wildfire combustion rate" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["MAXFRPFIRE"]={"grb":"101", "descr":"Wildfire radiative power maximum" , "units": "[W]", "table": "210"}
attr["SO2FIRE"]={"grb":"102", "descr":"Wildfire flux of Sulfur Dioxide" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["CH3OHFIRE"]={"grb":"103", "descr":"Wildfire Flux of Methanol (CH3OH)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C2H5OHFIRE"]={"grb":"104", "descr":"Wildfire Flux of Ethanol (C2H5OH)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C3H8FIRE"]={"grb":"105", "descr":"Wildfire Flux of Propane (C3H8)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C2H4FIRE"]={"grb":"106", "descr":"Wildfire Flux of Ethene (C2H4)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C3H6FIRE"]={"grb":"107", "descr":"Wildfire Flux of Propene (C3H6)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C5H8FIRE"]={"grb":"108", "descr":"Wildfire Flux of Isoprene (C5H8)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["TERPENESFIRE"]={"grb":"109", "descr":"Wildfire Flux of Terpenes (C5H8)n" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["TOLUENEFIRE"]={"grb":"110", "descr":"Wildfire Flux of Toluene_lump (C7H8+ C6H6 + C8H10)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["HIALKENESFIRE"]={"grb":"111", "descr":"Wildfire Flux of Higher Alkenes (CnH2n, C>=4)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["HIALKANESFIRE"]={"grb":"112", "descr":"Wildfire Flux of Higher Alkanes (CnH2n+2, C>=4)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["CH2OFIRE"]={"grb":"113", "descr":"Wildfire Flux of Formaldehyde (CH2O)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C2H4OFIRE"]={"grb":"114", "descr":"Wildfire Flux of Acetaldehyde (C2H4O)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C3H6OFIRE"]={"grb":"115", "descr":"Wildfire Flux of Acetone (C3H6O)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["NH3FIRE"]={"grb":"116", "descr":"Wildfire Flux of Ammonia (NH3)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C2H6SFIRE"]={"grb":"117", "descr":"Wildfire Flux of Dimethyl Sulfide (DMS) (C2H6S)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C2H6FIRE"]={"grb":"118", "descr":"Wildfire Flux of Ethane (C2H6)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["ALE"]={"grb":"119", "descr":"Altitude of emitter" , "units": "[m above sea level]", "table": "210"}
attr["APT"]={"grb":"120", "descr":"Altitude of plume top" , "units": "[m above sea level]", "table": "210"}
attr["NO2"]={"grb":"121", "descr":"Nitrogen dioxide" , "units": "[kg kg**-1]", "table": "210"}
attr["SO2"]={"grb":"122", "descr":"Sulphur dioxide" , "units": "[kg kg**-1]", "table": "210"}
attr["CO"]={"grb":"123", "descr":"Carbon monoxide" , "units": "[kg kg**-1]", "table": "210"}
attr["HCHO"]={"grb":"124", "descr":"Formaldehyde" , "units": "[kg kg**-1]", "table": "210"}
attr["TCNO2"]={"grb":"125", "descr":"Total column Nitrogen dioxide" , "units": "[kg m**-2]", "table": "210"}
attr["TCSO2"]={"grb":"126", "descr":"Total column Sulphur dioxide" , "units": "[kg m**-2]", "table": "210"}
attr["TCCO"]={"grb":"127", "descr":"Total column Carbon monoxide" , "units": "[kg m**-2]", "table": "210"}
attr["TCHCHO"]={"grb":"128", "descr":"Total column Formaldehyde" , "units": "[kg m**-2]", "table": "210"}
attr["NOX"]={"grb":"129", "descr":"Nitrogen Oxides" , "units": "[kg kg**-1]", "table": "210"}
attr["TCNOX"]={"grb":"130", "descr":"Total Column Nitrogen Oxides" , "units": "[kg m**-2]", "table": "210"}
attr["GRG1"]={"grb":"131", "descr":"Reactive tracer 1 mass mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["TCGRG1"]={"grb":"132", "descr":"Total column GRG tracer 1" , "units": "[kg m**-2]", "table": "210"}
attr["GRG2"]={"grb":"133", "descr":"Reactive tracer 2 mass mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["TCGRG2"]={"grb":"134", "descr":"Total column GRG tracer 2" , "units": "[kg m**-2]", "table": "210"}
attr["GRG3"]={"grb":"135", "descr":"Reactive tracer 3 mass mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["TCGRG3"]={"grb":"136", "descr":"Total column GRG tracer 3" , "units": "[kg m**-2]", "table": "210"}
attr["GRG4"]={"grb":"137", "descr":"Reactive tracer 4 mass mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["TCGRG4"]={"grb":"138", "descr":"Total column GRG tracer 4" , "units": "[kg m**-2]", "table": "210"}
attr["GRG5"]={"grb":"139", "descr":"Reactive tracer 5 mass mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["TCGRG5"]={"grb":"140", "descr":"Total column GRG tracer 5" , "units": "[kg m**-2]", "table": "210"}
attr["GRG6"]={"grb":"141", "descr":"Reactive tracer 6 mass mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["TCGRG6"]={"grb":"142", "descr":"Total column GRG tracer 6" , "units": "[kg m**-2]", "table": "210"}
attr["GRG7"]={"grb":"143", "descr":"Reactive tracer 7 mass mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["TCGRG7"]={"grb":"144", "descr":"Total column GRG tracer 7" , "units": "[kg m**-2]", "table": "210"}
attr["GRG8"]={"grb":"145", "descr":"Reactive tracer 8 mass mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["TCGRG8"]={"grb":"146", "descr":"Total column GRG tracer 8" , "units": "[kg m**-2]", "table": "210"}
attr["GRG9"]={"grb":"147", "descr":"Reactive tracer 9 mass mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["TCGRG9"]={"grb":"148", "descr":"Total column GRG tracer 9" , "units": "[kg m**-2]", "table": "210"}
attr["GRG10"]={"grb":"149", "descr":"Reactive tracer 10 mass mixing ratio" , "units": "[kg kg**-1]", "table": "210"}
attr["TCGRG10"]={"grb":"150", "descr":"Total column GRG tracer 10" , "units": "[kg m**-2]", "table": "210"}
attr["SFNOX"]={"grb":"151", "descr":"Surface flux Nitrogen oxides" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["SFNO2"]={"grb":"152", "descr":"Surface flux Nitrogen dioxide" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["SFSO2"]={"grb":"153", "descr":"Surface flux Sulphur dioxide" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["SFCO2"]={"grb":"154", "descr":"Surface flux Carbon monoxide" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["SFHCHO"]={"grb":"155", "descr":"Surface flux Formaldehyde" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["SFGO3"]={"grb":"156", "descr":"Surface flux GEMS Ozone" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["SFGR1"]={"grb":"157", "descr":"Surface flux reactive tracer 1" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["SFGR2"]={"grb":"158", "descr":"Surface flux reactive tracer 2" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["SFGR3"]={"grb":"159", "descr":"Surface flux reactive tracer 3" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["SFGR4"]={"grb":"160", "descr":"Surface flux reactive tracer 4" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["SFGR5"]={"grb":"161", "descr":"Surface flux reactive tracer 5" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["SFGR6"]={"grb":"162", "descr":"Surface flux reactive tracer 6" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["SFGR7"]={"grb":"163", "descr":"Surface flux reactive tracer 7" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["SFGR8"]={"grb":"164", "descr":"Surface flux reactive tracer 8" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["SFGR9"]={"grb":"165", "descr":"Surface flux reactive tracer 9" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["SFGR10"]={"grb":"166", "descr":"Surface flux reactive tracer 10" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["RA"]={"grb":"181", "descr":"Radon" , "units": "[kg kg**-1]", "table": "210"}
attr["SF6"]={"grb":"182", "descr":"Sulphur Hexafluoride" , "units": "[kg kg**-1]", "table": "210"}
attr["TCRA"]={"grb":"183", "descr":"Total column Radon" , "units": "[kg m**-2]", "table": "210"}
attr["TCSF6"]={"grb":"184", "descr":"Total column Sulphur Hexafluoride" , "units": "[kg m**-2]", "table": "210"}
attr["SF6APF"]={"grb":"185", "descr":"Anthropogenic Emissions of Sulphur Hexafluoride" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["ALUVPI"]={"grb":"186", "descr":"UV visible albedo for direct radiation, isotropic component" , "units": "[(0 - 1)]", "table": "210"}
attr["ALUVPV"]={"grb":"187", "descr":"UV visible albedo for direct radiation, volumetric component" , "units": "[(0 - 1)]", "table": "210"}
attr["ALUVPG"]={"grb":"188", "descr":"UV visible albedo for direct radiation, geometric component" , "units": "[(0 - 1)]", "table": "210"}
attr["ALNIPI"]={"grb":"189", "descr":"Near IR albedo for direct radiation, isotropic component" , "units": "[(0 - 1)]", "table": "210"}
attr["ALNIPV"]={"grb":"190", "descr":"Near IR albedo for direct radiation, volumetric component" , "units": "[(0 - 1)]", "table": "210"}
attr["ALNIPG"]={"grb":"191", "descr":"Near IR albedo for direct radiation, geometric component" , "units": "[(0 - 1)]", "table": "210"}
attr["ALUVDI"]={"grb":"192", "descr":"UV visible albedo for diffuse radiation, isotropic component" , "units": "[(0 - 1)]", "table": "210"}
attr["ALUVDV"]={"grb":"193", "descr":"UV visible albedo for diffuse radiation, volumetric component" , "units": "[(0 - 1)]", "table": "210"}
attr["ALUVDG"]={"grb":"194", "descr":"UV visible albedo for diffuse radiation, geometric component" , "units": "[(0 - 1)]", "table": "210"}
attr["ALNIDI"]={"grb":"195", "descr":"Near IR albedo for diffuse radiation, isotropic component" , "units": "[(0 - 1)]", "table": "210"}
attr["ALNIDV"]={"grb":"196", "descr":"Near IR albedo for diffuse radiation, volumetric component" , "units": "[(0 - 1)]", "table": "210"}
attr["ALNIDG"]={"grb":"197", "descr":"Near IR albedo for diffuse radiation, geometric component" , "units": "[(0 - 1)]", "table": "210"}
attr["GO3"]={"grb":"203", "descr":"GEMS Ozone" , "units": "[kg kg**-1]", "table": "210"}
attr["GTCO3"]={"grb":"206", "descr":"GEMS Total column ozone" , "units": "[kg m**-2]", "table": "210"}
attr["AOD550"]={"grb":"207", "descr":"Total Aerosol Optical Depth at 550nm" , "units": "[~]", "table": "210"}
attr["SSAOD550"]={"grb":"208", "descr":"Sea Salt Aerosol Optical Depth at 550nm" , "units": "[~]", "table": "210"}
attr["DUAOD550"]={"grb":"209", "descr":"Dust Aerosol Optical Depth at 550nm" , "units": "[~]", "table": "210"}
attr["OMAOD550"]={"grb":"210", "descr":"Organic Matter Aerosol Optical Depth at 550nm" , "units": "[~]", "table": "210"}
attr["BCAOD550"]={"grb":"211", "descr":"Black Carbon Aerosol Optical Depth at 550nm" , "units": "[~]", "table": "210"}
attr["SUAOD550"]={"grb":"212", "descr":"Sulphate Aerosol Optical Depth at 550nm" , "units": "[~]", "table": "210"}
attr["AOD469"]={"grb":"213", "descr":"Total Aerosol Optical Depth at 469nm" , "units": "[~]", "table": "210"}
attr["AOD670"]={"grb":"214", "descr":"Total Aerosol Optical Depth at 670nm" , "units": "[~]", "table": "210"}
attr["AOD865"]={"grb":"215", "descr":"Total Aerosol Optical Depth at 865nm" , "units": "[~]", "table": "210"}
attr["AOD1240"]={"grb":"216", "descr":"Total Aerosol Optical Depth at 1240nm" , "units": "[~]", "table": "210"}
attr["AOD340"]={"grb":"217", "descr":"Total aerosol optical depth at 340 nm" , "units": "[~]", "table": "210"}
attr["AOD355"]={"grb":"218", "descr":"Total aerosol optical depth at 355 nm" , "units": "[~]", "table": "210"}
attr["AOD380"]={"grb":"219", "descr":"Total aerosol optical depth at 380 nm" , "units": "[~]", "table": "210"}
attr["AOD400"]={"grb":"220", "descr":"Total aerosol optical depth at 400 nm" , "units": "[~]", "table": "210"}
attr["AOD440"]={"grb":"221", "descr":"Total aerosol optical depth at 440 nm" , "units": "[~]", "table": "210"}
attr["AOD500"]={"grb":"222", "descr":"Total aerosol optical depth at 500 nm" , "units": "[~]", "table": "210"}
attr["AOD532"]={"grb":"223", "descr":"Total aerosol optical depth at 532 nm" , "units": "[~]", "table": "210"}
attr["AOD645"]={"grb":"224", "descr":"Total aerosol optical depth at 645 nm" , "units": "[~]", "table": "210"}
attr["AOD800"]={"grb":"225", "descr":"Total aerosol optical depth at 800 nm" , "units": "[~]", "table": "210"}
attr["AOD858"]={"grb":"226", "descr":"Total aerosol optical depth at 858 nm" , "units": "[~]", "table": "210"}
attr["AOD1020"]={"grb":"227", "descr":"Total aerosol optical depth at 1020 nm" , "units": "[~]", "table": "210"}
attr["AOD1064"]={"grb":"228", "descr":"Total aerosol optical depth at 1064 nm" , "units": "[~]", "table": "210"}
attr["AOD1640"]={"grb":"229", "descr":"Total aerosol optical depth at 1640 nm" , "units": "[~]", "table": "210"}
attr["AOD2130"]={"grb":"230", "descr":"Total aerosol optical depth at 2130 nm" , "units": "[~]", "table": "210"}
attr["C7H8FIRE"]={"grb":"231", "descr":"Wildfire Flux of Toluene (C7H8)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C6H6FIRE"]={"grb":"232", "descr":"Wildfire Flux of Benzene (C6H6)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C8H10FIRE"]={"grb":"233", "descr":"Wildfire Flux of Xylene (C8H10)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C4H8FIRE"]={"grb":"234", "descr":"Wildfire Flux of Butenes (C4H8)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C5H10FIRE"]={"grb":"235", "descr":"Wildfire Flux of Pentenes (C5H10)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C6H12FIRE"]={"grb":"236", "descr":"Wildfire Flux of Hexene (C6H12)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C8H16FIRE"]={"grb":"237", "descr":"Wildfire Flux of Octene (C8H16)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C4H10FIRE"]={"grb":"238", "descr":"Wildfire Flux of Butanes (C4H10)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C5H12FIRE"]={"grb":"239", "descr":"Wildfire Flux of Pentanes (C5H12)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C6H14FIRE"]={"grb":"240", "descr":"Wildfire Flux of Hexanes (C6H14)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["C7H16FIRE"]={"grb":"241", "descr":"Wildfire Flux of Heptane (C7H16)" , "units": "[kg m**-2 s**-1]", "table": "210"}
attr["CIN"]={"grb":"001", "descr":"Convective inhibition" , "units": "[J kg**-1]", "table": "228"}
attr["OROG"]={"grb":"002", "descr":"Orography" , "units": "[m]", "table": "228"}
attr["ZUST"]={"grb":"003", "descr":"Friction velocity" , "units": "[m s**-1]", "table": "228"}
attr["MEAN2T"]={"grb":"004", "descr":"Mean temperature at 2 metres" , "units": "[K]", "table": "228"}
attr["MEAN10WS"]={"grb":"005", "descr":"Mean of 10 metre wind speed" , "units": "[m s**-1]", "table": "228"}
attr["MEANTCC"]={"grb":"006", "descr":"Mean total cloud cover" , "units": "[(0 - 1)]", "table": "228"}
attr["DL"]={"grb":"007", "descr":"Lake depth" , "units": "[m]", "table": "228"}
attr["LMLT"]={"grb":"008", "descr":"Lake mix-layer temperature" , "units": "[K]", "table": "228"}
attr["LMLD"]={"grb":"009", "descr":"Lake mix-layer depth" , "units": "[m]", "table": "228"}
attr["LBLT"]={"grb":"010", "descr":"Lake bottom temperature" , "units": "[K]", "table": "228"}
attr["LTLT"]={"grb":"011", "descr":"Lake total layer temperature" , "units": "[K]", "table": "228"}
attr["LSHF"]={"grb":"012", "descr":"Lake shape factor" , "units": "[dimensionless]", "table": "228"}
attr["LICT"]={"grb":"013", "descr":"Lake ice temperature" , "units": "[K]", "table": "228"}
attr["LICD"]={"grb":"014", "descr":"Lake ice depth" , "units": "[m]", "table": "228"}
attr["DNDZN"]={"grb":"015", "descr":"Minimum vertical gradient of refractivity inside trapping layer" , "units": "[m**-1]", "table": "228"}
attr["DNDZA"]={"grb":"016", "descr":"Mean vertical gradient of refractivity inside trapping layer" , "units": "[m**-1]", "table": "228"}
attr["DCTB"]={"grb":"017", "descr":"Duct base height" , "units": "[m]", "table": "228"}
attr["TPLB"]={"grb":"018", "descr":"Trapping layer base height" , "units": "[m]", "table": "228"}
attr["TPLT"]={"grb":"019", "descr":"Trapping layer top height" , "units": "[m]", "table": "228"}
attr["FDIR"]={"grb":"021", "descr":"Total sky direct solar radiation at surface" , "units": "[J m**-2]", "table": "228"}
attr["CDIR"]={"grb":"022", "descr":"Clear-sky direct solar radiation at surface" , "units": "[J m**-2]", "table": "228"}
attr["CBH"]={"grb":"023", "descr":"Cloud base height" , "units": "[m]", "table": "228"}
attr["DEG0L"]={"grb":"024", "descr":"Zero degree level" , "units": "[m]", "table": "228"}
attr["HVIS"]={"grb":"025", "descr":"Horizontal visibility" , "units": "[m]", "table": "228"}
attr["MX2T3"]={"grb":"026", "descr":"Maximum temperature at 2 metres in the last 3 hours" , "units": "[K]", "table": "228"}
attr["MN2T3"]={"grb":"027", "descr":"Minimum temperature at 2 metres in the last 3 hours" , "units": "[K]", "table": "228"}
attr["10FG3"]={"grb":"028", "descr":"10 metre wind gust in the last 3 hours" , "units": "[m s**-1]", "table": "228"}
attr["SM"]={"grb":"039", "descr":"Soil Moisture" , "units": "[kg m**-3]", "table": "228"}
attr["SWI1"]={"grb":"040", "descr":"Soil wetness index in layer 1" , "units": "[dimensionless]", "table": "228"}
attr["SWI2"]={"grb":"041", "descr":"Soil wetness index in layer 2" , "units": "[dimensionless]", "table": "228"}
attr["SWI3"]={"grb":"042", "descr":"Soil wetness index in layer 3" , "units": "[dimensionless]", "table": "228"}
attr["SWI4"]={"grb":"043", "descr":"Soil wetness index in layer 4" , "units": "[dimensionless]", "table": "228"}
attr["ACO2NEE"]={"grb":"080", "descr":"Accumulated Carbon Dioxide Net Ecosystem Exchange" , "units": "[kg m**-2]", "table": "228"}
attr["ACO2GPP"]={"grb":"081", "descr":"Accumulated Carbon Dioxide Gross Primary Production" , "units": "[kg m**-2]", "table": "228"}
attr["ACO2REC"]={"grb":"082", "descr":"Accumulated Carbon Dioxide Ecosystem Respiration" , "units": "[kg m**-2]", "table": "228"}
attr["FCO2NEE"]={"grb":"083", "descr":"Flux of Carbon Dioxide Net Ecosystem Exchange" , "units": "[kg m**-2 s**-1]", "table": "228"}
attr["FCO2GPP"]={"grb":"084", "descr":"Flux of Carbon Dioxide Gross Primary Production" , "units": "[kg m**-2 s**-1]", "table": "228"}
attr["FCO2REC"]={"grb":"085", "descr":"Flux of Carbon Dioxide Ecosystem Respiration" , "units": "[kg m**-2 s**-1]", "table": "228"}
attr["TCRW"]={"grb":"089", "descr":"Total column rain water" , "units": "[kg m**-2]", "table": "228"}
attr["TCSW"]={"grb":"090", "descr":"Total column snow water" , "units": "[kg m**-2]", "table": "228"}
attr["CCF"]={"grb":"091", "descr":"Canopy cover fraction" , "units": "[(0 - 1)]", "table": "228"}
attr["STF"]={"grb":"092", "descr":"Soil texture fraction" , "units": "[(0 - 1)]", "table": "228"}
attr["SWV"]={"grb":"093", "descr":"Volumetric soil moisture" , "units": "[m**3 m**-3]", "table": "228"}
attr["IST"]={"grb":"094", "descr":"Ice temperature" , "units": "[K]", "table": "228"}
attr["SSRDC"]={"grb":"129", "descr":"Surface solar radiation downward clear-sky" , "units": "[J m**-2]", "table": "228"}
attr["STRDC"]={"grb":"130", "descr":"Surface thermal radiation downward clear-sky" , "units": "[J m**-2]", "table": "228"}
attr["U10N"]={"grb":"131", "descr":"Neutral wind at 10 m u-component" , "units": "[m s**-1]", "table": "228"}
attr["V10N"]={"grb":"132", "descr":"Neutral wind at 10 m v-component" , "units": "[m s**-1]", "table": "228"}
attr["VTNOWD"]={"grb":"134", "descr":"V-tendency from non-orographic wave drag" , "units": "[m s**-2]", "table": "228"}
attr["UTNOWD"]={"grb":"136", "descr":"U-tendency from non-orographic wave drag" , "units": "[m s**-2]", "table": "228"}
attr["ST"]={"grb":"139", "descr":"Soil Temperature" , "units": "[K]", "table": "228"}
attr["CAP"]={"grb":"170", "descr":"Field capacity" , "units": "[kg m**-3]", "table": "228"}
attr["WILT"]={"grb":"171", "descr":"Wilting point" , "units": "[kg m**-3]", "table": "228"}
attr["FDIF"]={"grb":"242", "descr":"Surface solar radiation diffuse total sky" , "units": "[J m**-2]", "table": "228"}
attr["CDIF"]={"grb":"243", "descr":"Surface solar radiation diffuse clear-sky" , "units": "[J m**-2]", "table": "228"}
attr["ALDR"]={"grb":"244", "descr":"Surface albedo of direct radiation" , "units": "[(0 - 1)]", "table": "228"}
attr["ALDF"]={"grb":"245", "descr":"Surface albedo of diffuse radiation" , "units": "[(0 - 1)]", "table": "228"}
attr["100U"]={"grb":"246", "descr":"100 metre U wind component" , "units": "[m s**-1]", "table": "228"}
attr["100V"]={"grb":"247", "descr":"100 metre V wind component" , "units": "[m s**-1]", "table": "228"}
attr["100SI"]={"grb":"249", "descr":"100 metre wind speed" , "units": "[m s**-1]", "table": "228"}
attr["IRRFR"]={"grb":"250", "descr":"Irrigation fraction" , "units": "[Proportion]", "table": "228"}
attr["PEV"]={"grb":"251", "descr":"Potential evaporation" , "units": "[m]", "table": "228"}
attr["IRR"]={"grb":"252", "descr":"Irrigation" , "units": "[m]", "table": "228"}
attr["ASCAT_SM_CDFA"]={"grb":"253", "descr":"ASCAT first soil moisture CDF matching parameter" , "units": "[m**3 m**-3]", "table": "228"}
attr["ASCAT_SM_CDFB"]={"grb":"254", "descr":"ASCAT second soil moisture CDF matching parameter" , "units": "[m**3 m**-3]", "table": "228"}
attr["KX"]={"grb":"121", "descr":"K index" , "units": "[K]", "table": "260"}
attr["TOTALX"]={"grb":"123", "descr":"Total totals index" , "units": "[K]", "table": "260"}

# Define some constants
contour_count_max = 10
huge = 1.0e+20
epsilon = 1.0e-8

# Define some nice looking colours
colours_neg = ["rgb(0,0,0.5)"   ,"rgb(0,0,0.85)" ,"rgb(0.25,0,1)",
               "blue_purple"    ,"greenish_blue" ,"blue_green",
               "bluish_green"   ,"yellow_green"  ,"greenish_yellow"]

colour_zero = ["yellow"]

colours_pos = ["orangish_yellow","orange_yellow" ,"yellowish_orange",
               "orange"         ,"reddish_orange","red_orange",
               "orangish_red"   ,"red"           ,"magenta"]

favorites={}
favorites[1]=[8]
favorites[2]=[4,8]
favorites[3]=[4,8,9]
favorites[4]=[2,6,8,9]
favorites[5]=[2,4,6,8,9]
favorites[6]=[1,3,5,7,8,9]
favorites[7]=[1,2,4,6,7,8,9]
favorites[8]=[1,2,3,5,6,7,8,9]
favorites[9]=[1,2,3,4,5,6,7,8,9]
favorites[10]=[1,2,3,4,5,6,7,8,9,0]

# Useful stuff...
global data_sav,sequence

def get_percentile(data,perc,goodrange=[-huge,huge]):
	global data_sav,sequence
	lnew=False
	try:
		if data_sav<>data:
			lnew=True
	except:
		lnew=True
	if lnew:
		data_sav=copy.deepcopy(data)
		gooddata=list()
		for data_savi in data_sav:
			if goodrange[0] < data_savi and data_savi < goodrange[1]:
				gooddata.append(data_savi)
		sequence=sorted(gooddata)
	if perc<0. or perc>100.:
		print "ERROR!! percentile is not between 0--100",perc
		stop
	element_idx = max([0,min([int(len(sequence) * (perc / 100.0)),len(sequence)-1])])
	try:
		value = sequence[element_idx]
	except:
		print element_idx
		print len(sequence)
		print len(data)
		print len(gooddata)
		print len(data_sav)
		print lnew
		print "ERROR..."
		stop
	return value

def get_min(x,perc=3.):
	if perc>0.:
   		return get_percentile(x,perc)
	else:
		return min(x)

def get_max(x,perc=97.):
	if perc<100.:
		return get_percentile(x,perc)
	else:
		return max(x)

def mmin(x):
   xmin=huge
   for y in x:
      if -huge<y and y<huge:
         if y<xmin: xmin=y
   if xmin==huge:
      raise ValueError, "Cannot find min"
   return xmin

def mmax(x):
   xmax=-huge
   for y in x:
      if -huge<y and y<huge:
         if y>xmax: xmax=y
   if xmax==huge:
      raise ValueError, "Cannot find max"
   return xmax

def get_up(x):
   if x==0.0:
      y=0.0
   elif x<0:
      y=-get_down(abs(x))
   else:
      e=floor(log10(x))
      m=x*pow(10,-e)
      y=ceil(m)+epsilon
      y*=pow(10,e)
   return y

def get_down(x):
   if x==0.0:
      y=0.0
   elif x<0:
      y=-get_up(abs(x))
   else:
      e=floor(log10(x))
      m=x*pow(10,-e)
      y=floor(m)-epsilon
      y*=pow(10,e)
   return y

# Find appropriate interval to get count contours at most.
# Maximum number of contours must verify 1<=count<=100.

def get_cont_list(max,min=0.0,count=contour_count_max,first=1):
   intvlist=[100.0,80.0,50.0,40.0,25.0,20.0,
              10.0, 8.0, 5.0, 4.0, 2.5, 2.0, 1.0]
   shift={}
   shift[2]=[ 20.0,20.0,10.0,10.0, 5.0, 5.0,
               2.0, 2.0, 1.0, 1.0, 0.5, 0.5, 0.2]
   shift[3]=[ 50.0,40.0,20.0,20.0,10.0,10.0,
               5.0, 4.0, 2.0, 2.0, 1.0, 1.0, 0.5]

# first=0: skip first contour
# first=1: first contour at min
# first=2: shift first contour from min
# first=3: shift first contour more from min

   if count<2  : raise ValueError, "count<=1"
   if count>100: raise ValueError, "count>100"
   if min>=max : raise ValueError, "min>=max"
   if first not in [0,1,2,3]: raise ValueError, "unknown first"

   x=max-min
   e=ceil(log10(x))-2
   m=x*pow(10,-e)

   if first==0:
      ncont=count
   else:
      ncont=count-1

   ii=-1
   for dx in intvlist:
      icont=ceil(m/dx)
      if icont<=ncont:
         ii += 1
   dx = intvlist[ii]
   dy = dx * pow(10,e)

   contlist = []

   if first==1:
      yfirst = min
      contlist.append(yfirst)
   if first>1:
      dmin = shift[first][ii]
      ymin = dmin * pow(10,e)
      yfirst = min + ymin
      contlist.append(yfirst)

   y = min
   while y<max:
      y += dy
      contlist.append(y)

   return contlist

# Get nice colours

def get_colours(count,mode="full",yello=False):

   if count<1: raise ValueError, "Error count<1"
   colours = []

   if mode=="pos":
      if yello: count -= 1
      if count>10: raise ValueError, "Error: count too large"
      if yello: colours += colour_zero
      for ii in favorites[count]:
         colours.append(colours_pos[ii-1])

   elif mode=="neg":
      if yello: count -= 1
      if count>10: raise ValueError, "Error: count too large"
      for ii in favorites[count]:
         colours.append(colours_neg[ii-1])
      if yello: colours += colour_zero

   elif mode=="full":
      if count>19: raise ValueError, "Error: count too large"
      nn=count//2
      if yello and count%2==0: nn -= 1
      colours += get_colours(count=nn,mode="neg")
      if yello or count%2==1: colours += colour_zero
      np=count//2
      colours += get_colours(count=np,mode="pos")

   else:
      raise ValueError, "Unknown mode"

   return colours

