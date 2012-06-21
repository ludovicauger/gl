MODULE YOMAFN

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARFPOS, ONLY : JPOSDYN, JPOSSCVA, JPOSPHY, JPOSVX2, JPOSFSU
USE FULLPOS_TYPES, ONLY : FULLPOS_TYPE
USE TYPE_FPDSPHYS, ONLY : FPDSPHY

IMPLICIT NONE

SAVE

!  All fields for dynamics : 

TYPE(FULLPOS_TYPE) :: TFP_DYNDS(JPOSDYN)

!  Individual 3D dynamic :

TYPE(FULLPOS_TYPE) :: TFP_Z     ! Geopotential
TYPE(FULLPOS_TYPE) :: TFP_T     ! Temperature
TYPE(FULLPOS_TYPE) :: TFP_U     ! U-momentum
TYPE(FULLPOS_TYPE) :: TFP_V     ! V-momentum
TYPE(FULLPOS_TYPE) :: TFP_Q     ! Specific Humidity
TYPE(FULLPOS_TYPE) :: TFP_HU    ! Relative Humidity
TYPE(FULLPOS_TYPE) :: TFP_VV    ! Vertical velocity
TYPE(FULLPOS_TYPE) :: TFP_VOR   ! Vorticity
TYPE(FULLPOS_TYPE) :: TFP_DIV   ! Divergence
TYPE(FULLPOS_TYPE) :: TFP_PSI   ! Velocity potential
TYPE(FULLPOS_TYPE) :: TFP_KHI   ! Stream function
TYPE(FULLPOS_TYPE) :: TFP_W     ! atmospheric liquid water
TYPE(FULLPOS_TYPE) :: TFP_S     ! atmospheric solid water
TYPE(FULLPOS_TYPE) :: TFP_TH    ! Potential temperature
TYPE(FULLPOS_TYPE) :: TFP_THPW  ! wet bulb potential temperature
TYPE(FULLPOS_TYPE) :: TFP_CLF   ! cloud fraction
TYPE(FULLPOS_TYPE) :: TFP_O3MX  ! ozone mixing ratio
TYPE(FULLPOS_TYPE) :: TFP_WND   ! Wind velocity
TYPE(FULLPOS_TYPE) :: TFP_ETH   ! Equivalent potential temperature
TYPE(FULLPOS_TYPE) :: TFP_ABS   ! Absolute Vorticity
TYPE(FULLPOS_TYPE) :: TFP_STD   ! Stretching Deformation
TYPE(FULLPOS_TYPE) :: TFP_PV    ! Potential Vorticity
TYPE(FULLPOS_TYPE) :: TFP_SHD   ! Shearing Deformation
TYPE(FULLPOS_TYPE) :: TFP_P     ! Pressure
TYPE(FULLPOS_TYPE) :: TFP_MG    ! Montgomery geopotential
TYPE(FULLPOS_TYPE) :: TFP_PD    ! Pressure departure (NH)
TYPE(FULLPOS_TYPE) :: TFP_VD    ! Vertical Divergence (NH)
TYPE(FULLPOS_TYPE) :: TFP_VW    ! true vertical velocity w (NH)
TYPE(FULLPOS_TYPE) :: TFP_FUA(JPOSVX2)  ! Free upper air fields
TYPE(FULLPOS_TYPE) :: TFP_GFL(JPOSSCVA) ! Passive scalars

! Individual 2D dynamic :

TYPE(FULLPOS_TYPE) :: TFP_SP    ! Surface pressure
TYPE(FULLPOS_TYPE) :: TFP_MSL   ! Mean sea level pressure
TYPE(FULLPOS_TYPE) :: TFP_FIS   ! Spectral Surface geopotential
TYPE(FULLPOS_TYPE) :: TFP_GM    ! Map factor
TYPE(FULLPOS_TYPE) :: TFP_FOL   ! Tropopause Folding Indicator
TYPE(FULLPOS_TYPE) :: TFP_WWS   ! Surface vertical velocity (NH)
TYPE(FULLPOS_TYPE) :: TFP_LNSP  ! Log of surface pressure
TYPE(FULLPOS_TYPE) :: TFP_UCLS  ! U cls
TYPE(FULLPOS_TYPE) :: TFP_VCLS  ! V cls
TYPE(FULLPOS_TYPE) :: TFP_TCLS  ! T cls
TYPE(FULLPOS_TYPE) :: TFP_QCLS  ! Q cls
TYPE(FULLPOS_TYPE) :: TFP_RCLS  ! HU cls
TYPE(FULLPOS_TYPE) :: TFP_FCLS  ! module of wind cls
TYPE(FULLPOS_TYPE) :: TFP_TX    ! maxi temperature
TYPE(FULLPOS_TYPE) :: TFP_TN    ! mini temperature
TYPE(FULLPOS_TYPE) :: TFP_CAPE  ! CAPE
TYPE(FULLPOS_TYPE) :: TFP_CIEN  ! CIEN
TYPE(FULLPOS_TYPE) :: TFP_MOCO  ! MOCON
TYPE(FULLPOS_TYPE) :: TFP_TWV   ! Total water vapour
TYPE(FULLPOS_TYPE) :: TFP_UGST  ! U gusts
TYPE(FULLPOS_TYPE) :: TFP_VGST  ! V gusts
TYPE(FULLPOS_TYPE) :: TFP_FGST  ! module of gusts
TYPE(FULLPOS_TYPE) :: TFP_HCLP  ! Height of the PBL
TYPE(FULLPOS_TYPE) :: TFP_UJET  ! ICAO jet U
TYPE(FULLPOS_TYPE) :: TFP_VJET  ! ICAO jet V
TYPE(FULLPOS_TYPE) :: TFP_PJET  ! ICAO jet pressure
TYPE(FULLPOS_TYPE) :: TFP_TCAO  ! ICAO tropopause temperature
TYPE(FULLPOS_TYPE) :: TFP_PCAO  ! ICAO tropopause pressure
TYPE(FULLPOS_TYPE) :: TFP_PT0B  ! Pressure of iso-T=0 Kelvin, from bottom
TYPE(FULLPOS_TYPE) :: TFP_HT0B  ! altitude of iso-T=0 Kelvin, from bottom
TYPE(FULLPOS_TYPE) :: TFP_HTPW  ! altitude of iso-T'w=0 Kelvin, from bottom
TYPE(FULLPOS_TYPE) :: TFP_HUX   ! Recomputed maximum relative moisture at 2 meters
TYPE(FULLPOS_TYPE) :: TFP_HUN   ! Recomputed minimum relative moisture at 2 meters
TYPE(FULLPOS_TYPE) :: TFP_IET   ! Virtual potential temperature
TYPE(FULLPOS_TYPE) :: TFP_PT1B  ! Pressure of iso-T=-10 Celsius, from bottom
TYPE(FULLPOS_TYPE) :: TFP_HT1B  ! Altitude of iso-T=-10 Celsius, from bottom
TYPE(FULLPOS_TYPE) :: TFP_SMC   ! Surface moisture convergence
TYPE(FULLPOS_TYPE) :: TFP_ASMC  ! Analysed surface moisture convergence
TYPE(FULLPOS_TYPE) :: TFP_FSU(JPOSFSU) ! Free surface field

!  All fields for physics :

TYPE(FPDSPHY) :: GFP_PHYDS(JPOSPHY)

! Individual surface physical fields :

TYPE(FPDSPHY) :: GFP_LSM   !Land/sea mask
TYPE(FPDSPHY) :: GFP_GFIS  !OUTPUT Grid-point orography (times g)
TYPE(FPDSPHY) :: GFP_SFIS  !INPUT Grid-point orography (times g)
TYPE(FPDSPHY) :: GFP_ST    !Surface temperature
TYPE(FPDSPHY) :: GFP_DST   !Deep soil temperature
TYPE(FPDSPHY) :: GFP_RDST  !INTERPOLATED surface temperature
TYPE(FPDSPHY) :: GFP_SSW   !Surface soil wetness
TYPE(FPDSPHY) :: GFP_DSW   !Deep soil wetness
TYPE(FPDSPHY) :: GFP_FSSW  !Frozen superficial soil wetness
TYPE(FPDSPHY) :: GFP_FDSW  !Frozen deep soil wetness
TYPE(FPDSPHY) :: GFP_RDSW  !Climatology relaxation relative soil wetness
TYPE(FPDSPHY) :: GFP_CSSW  !Climatology relative surface soil wetness
TYPE(FPDSPHY) :: GFP_CDSW  !Climatology relative deep soil wetness
TYPE(FPDSPHY) :: GFP_SD    !Snow depth
TYPE(FPDSPHY) :: GFP_SR    !Surface roughness (times g)
TYPE(FPDSPHY) :: GFP_BSR   !Roughness length of the bare surface (times g)
TYPE(FPDSPHY) :: GFP_AL    !Albedo
TYPE(FPDSPHY) :: GFP_EMIS  !Emissivity
TYPE(FPDSPHY) :: GFP_SDOG  !Standart deviation of orography (times g)
TYPE(FPDSPHY) :: GFP_VEG   !percentage of vegetation
TYPE(FPDSPHY) :: GFP_LAN   !percentage of land
TYPE(FPDSPHY) :: GFP_ACOT  !Anisotropy coefficient of topography
TYPE(FPDSPHY) :: GFP_DPAT  !Direction of the principal axis of the topography
TYPE(FPDSPHY) :: GFP_IVEG  !Stomatal minimum resistance
TYPE(FPDSPHY) :: GFP_RSMIN !Stomatal minimum resistance
TYPE(FPDSPHY) :: GFP_ARG   !Silt Percentage within soil
TYPE(FPDSPHY) :: GFP_SAB   !Percentage of sand within soil
TYPE(FPDSPHY) :: GFP_D2    !Soil Depth
TYPE(FPDSPHY) :: GFP_LAI   !Leaf area index
TYPE(FPDSPHY) :: GFP_HV    !Resistance to evapotranspiration
TYPE(FPDSPHY) :: GFP_Z0H   !Roughness length for heat (times g)
TYPE(FPDSPHY) :: GFP_IC    !Interception content
TYPE(FPDSPHY) :: GFP_ALSN  !Surface snow albedo
TYPE(FPDSPHY) :: GFP_SNDE  !Surface snow density
TYPE(FPDSPHY) :: GFP_BAAL  !Albedo of the bare surface (old)
TYPE(FPDSPHY) :: GFP_ALS   !Albedo of bare ground
TYPE(FPDSPHY) :: GFP_ALV   !Albedo of vegetation
TYPE(FPDSPHY) :: GFP_PSRHU !Surface relative moisture
TYPE(FPDSPHY) :: GFP_PADOU !U-component of vector anisotropy
TYPE(FPDSPHY) :: GFP_PADOV !V-component of vector anisotropy
TYPE(FPDSPHY) :: GFP_PCAAG !Analysed RMS of geopotential (out of CANARI)
TYPE(FPDSPHY) :: GFP_PCAPG !Forecasted RMS of geopotential (out of CANARI)
TYPE(FPDSPHY) :: GFP_IDZ0  !Interpolated dynamic surface roughness length 
TYPE(FPDSPHY) :: GFP_ITZ0  !Interpolated thermal surface roughness length
TYPE(FPDSPHY) :: GFP_PVGMX !Maximum proportion of vegetation
TYPE(FPDSPHY) :: GFP_Z0V   !Roughness length for vegetation (times g)
TYPE(FPDSPHY) :: GFP_PURB  !Proportion of urbanisation
TYPE(FPDSPHY) :: GFP_D2MX  !Maximum soil depth
TYPE(FPDSPHY) :: GFP_STL1  !?
TYPE(FPDSPHY) :: GFP_STL2  !?
TYPE(FPDSPHY) :: GFP_STL3  !?
TYPE(FPDSPHY) :: GFP_STL4  !?
TYPE(FPDSPHY) :: GFP_SWL1  !?
TYPE(FPDSPHY) :: GFP_SWL2  !?
TYPE(FPDSPHY) :: GFP_SWL3  !?
TYPE(FPDSPHY) :: GFP_SWL4  !?
TYPE(FPDSPHY) :: GFP_TSN   !?
TYPE(FPDSPHY) :: GFP_ISOR  !?
TYPE(FPDSPHY) :: GFP_ANOR  !?
TYPE(FPDSPHY) :: GFP_SLOR  !?
TYPE(FPDSPHY) :: GFP_LSRH  !?
TYPE(FPDSPHY) :: GFP_SRC   !?
TYPE(FPDSPHY) :: GFP_SKT   !?
TYPE(FPDSPHY) :: GFP_LSP   !?
TYPE(FPDSPHY) :: GFP_CP    !?
TYPE(FPDSPHY) :: GFP_SF    !?
TYPE(FPDSPHY) :: GFP_BLD   !?
TYPE(FPDSPHY) :: GFP_SSHF  !?
TYPE(FPDSPHY) :: GFP_SLHF  !?
TYPE(FPDSPHY) :: GFP_MSLD  !?
TYPE(FPDSPHY) :: GFP_TCC   !?
TYPE(FPDSPHY) :: GFP_10U   !?
TYPE(FPDSPHY) :: GFP_10V   !?
TYPE(FPDSPHY) :: GFP_2T    !?
TYPE(FPDSPHY) :: GFP_2D    !?
TYPE(FPDSPHY) :: GFP_SSR   !?
TYPE(FPDSPHY) :: GFP_STR   !?
TYPE(FPDSPHY) :: GFP_TSR   !?
TYPE(FPDSPHY) :: GFP_TTR   !?
TYPE(FPDSPHY) :: GFP_EWSS  !?
TYPE(FPDSPHY) :: GFP_NSSS  !?
TYPE(FPDSPHY) :: GFP_E     !?
TYPE(FPDSPHY) :: GFP_CCC   !?
TYPE(FPDSPHY) :: GFP_LCC   !?
TYPE(FPDSPHY) :: GFP_MCC   !?
TYPE(FPDSPHY) :: GFP_HCC   !?
TYPE(FPDSPHY) :: GFP_LGWS  !?
TYPE(FPDSPHY) :: GFP_MGWS  !?
TYPE(FPDSPHY) :: GFP_GWD   !?
TYPE(FPDSPHY) :: GFP_MX2T  !?
TYPE(FPDSPHY) :: GFP_MN2T  !?
TYPE(FPDSPHY) :: GFP_RO    !?
TYPE(FPDSPHY) :: GFP_ALB   !?
TYPE(FPDSPHY) :: GFP_IEWSS !?
TYPE(FPDSPHY) :: GFP_INSSS !?
TYPE(FPDSPHY) :: GFP_ISSHF !?
TYPE(FPDSPHY) :: GFP_IE    !?
TYPE(FPDSPHY) :: GFP_CSF   !?
TYPE(FPDSPHY) :: GFP_LSF   !?
TYPE(FPDSPHY) :: GFP_Z0F   !?
TYPE(FPDSPHY) :: GFP_LZ0H  !?
TYPE(FPDSPHY) :: GFP_TCW   !?
TYPE(FPDSPHY) :: GFP_TCWV  !?
TYPE(FPDSPHY) :: GFP_SSRD  !?
TYPE(FPDSPHY) :: GFP_STRD  !?
TYPE(FPDSPHY) :: GFP_TCO3  !?
TYPE(FPDSPHY) :: GFP_SUND  !?
TYPE(FPDSPHY) :: GFP_CHAR  !?
TYPE(FPDSPHY) :: GFP_BLH   !?
TYPE(FPDSPHY) :: GFP_BV    !?
TYPE(FPDSPHY) :: GFP_VX2(JPOSVX2) ! Extra surface fields
TYPE(FPDSPHY) :: GFP_FSU(JPOSFSU) ! Free surface fields
TYPE(FPDSPHY) :: GFP_CVL   !Low vegetation cover
TYPE(FPDSPHY) :: GFP_CVH   !High vegetation cover
TYPE(FPDSPHY) :: GFP_TVL   !Low vegetation type
TYPE(FPDSPHY) :: GFP_TVH   !High vegetation type
TYPE(FPDSPHY) :: GFP_CI    !Sea ice cover
TYPE(FPDSPHY) :: GFP_ASN   !Snow albedo
TYPE(FPDSPHY) :: GFP_RSN   !Snow density
TYPE(FPDSPHY) :: GFP_SST   !Sea surface temperature
TYPE(FPDSPHY) :: GFP_ISTL1 !Ice surface temperature - layer 1
TYPE(FPDSPHY) :: GFP_ISTL2 !Ice surface temperature - layer 2
TYPE(FPDSPHY) :: GFP_ISTL3 !Ice surface temperature - layer 3
TYPE(FPDSPHY) :: GFP_ISTL4 !Ice surface temperature - layer 4
TYPE(FPDSPHY) :: GFP_TSRC  !Top solar radiation clear sky
TYPE(FPDSPHY) :: GFP_TTRC  !Top thermal radiation clear sky
TYPE(FPDSPHY) :: GFP_SSRC  !Surface solar radiation clear sky
TYPE(FPDSPHY) :: GFP_STRC  !Surface thermal radiation clear sky
TYPE(FPDSPHY) :: GFP_ES    !Evaporation of snow
TYPE(FPDSPHY) :: GFP_SMLT  !Snow melt
TYPE(FPDSPHY) :: GFP_LSPF  !large scale precipitation fraction
TYPE(FPDSPHY) :: GFP_10FG  !Wind gust at 10 m (max since previous pp)
TYPE(FPDSPHY) :: GFP_SPAR  !Surface PARadiation
TYPE(FPDSPHY) :: GFP_SUVB  !Surface UV-B radiation
TYPE(FPDSPHY) :: GFP_CAPE  !Conv.avail.potential energy

! Individual surface cumulated fluxes :

TYPE(FPDSPHY) :: GFP_CLSP  !Large Scale Precipitation
TYPE(FPDSPHY) :: GFP_CCP   !Convective precipitation
TYPE(FPDSPHY) :: GFP_CLSS  !Large Scale Snow fall
TYPE(FPDSPHY) :: GFP_CCSF  !Convective Snow Fall
TYPE(FPDSPHY) :: GFP_CUSS  !U-stress
TYPE(FPDSPHY) :: GFP_CVSS  !V-stress
TYPE(FPDSPHY) :: GFP_CSSH  !Surface Sensible Heat Flux
TYPE(FPDSPHY) :: GFP_CSLH  !Surface Latent Heat Flux
TYPE(FPDSPHY) :: GFP_CTSP  !Tendency of Surface pressure
TYPE(FPDSPHY) :: GFP_CTCC  !Total Cloud cover
TYPE(FPDSPHY) :: GFP_CBLD  !Boundary Layer Dissipation
TYPE(FPDSPHY) :: GFP_CSMR  !Surface downward moon radiation
TYPE(FPDSPHY) :: GFP_CSSR  !Surface solar radiation
TYPE(FPDSPHY) :: GFP_CSTR  !Surface Thermal radiation
TYPE(FPDSPHY) :: GFP_CTSR  !Top Solar radiation
TYPE(FPDSPHY) :: GFP_CTTR  !Top Thermal radiation
TYPE(FPDSPHY) :: GFP_CCCC  !Convective Cloud Cover
TYPE(FPDSPHY) :: GFP_CHCC  !High Cloud Cover
TYPE(FPDSPHY) :: GFP_CMCC  !Medium Cloud ;over
TYPE(FPDSPHY) :: GFP_CLCC  !Low Cloud Cover
TYPE(FPDSPHY) :: GFP_CUGW  !U-Gravity-Wave Stress
TYPE(FPDSPHY) :: GFP_CVGW  !V-Gravity-Wave Stress
TYPE(FPDSPHY) :: GFP_CE    !Water Evaporation
TYPE(FPDSPHY) :: GFP_CS    !Snow Sublimation
TYPE(FPDSPHY) :: GFP_CLHE  !Latent Heat Evaporation
TYPE(FPDSPHY) :: GFP_CLHS  !Latent Heat Sublimation
TYPE(FPDSPHY) :: GFP_CWS   !Soil Moisture
TYPE(FPDSPHY) :: GFP_CSNS  !Snow mass
TYPE(FPDSPHY) :: GFP_CQTO  !Total precipitable water
TYPE(FPDSPHY) :: GFP_CTO3  !Total Ozone
TYPE(FPDSPHY) :: GFP_CTME  !Top mesospheric enthalpy
TYPE(FPDSPHY) :: GFP_CICE  !Solid specific moisture
TYPE(FPDSPHY) :: GFP_CLI   !Liquid specific moisture
TYPE(FPDSPHY) :: GFP_CCVU  !Contribution of Convection to U
TYPE(FPDSPHY) :: GFP_CCVV  !Contribution of Convection to V
TYPE(FPDSPHY) :: GFP_CCVQ  !Contribution of Convection to Q
TYPE(FPDSPHY) :: GFP_CCVS  !Contribution of Convection to Cp.T
TYPE(FPDSPHY) :: GFP_CTUQ  !Contribution of Turbulence to Q
TYPE(FPDSPHY) :: GFP_CTUS  !Contribution of Turbulence to Cp.T
TYPE(FPDSPHY) :: GFP_CSOC  !Surface clear sky shortwave radiative flux
TYPE(FPDSPHY) :: GFP_CTSOC !Top clear sky shortwave radiative flux
TYPE(FPDSPHY) :: GFP_CTHC  !Surface clear sky longwave radiative flux
TYPE(FPDSPHY) :: GFP_CTTHC !Top clear sky longwave radiative flux
TYPE(FPDSPHY) :: GFP_CSOP  !SURFACE PARALLEL SOLAR FLUX
TYPE(FPDSPHY) :: GFP_CTOP  !TOP PARALLEL SOLAR FLUX
TYPE(FPDSPHY) :: GFP_CSOD  !SURFACE DOWN SOLAR FLUX
TYPE(FPDSPHY) :: GFP_CTHD  !SURFACE DOWN THERMIC FLUX
TYPE(FPDSPHY) :: GFP_CFON  !FLUX DE FONTE DE LA NEIGE
TYPE(FPDSPHY) :: GFP_CCHS  !FLUX DE CHALEUR DANS LE SOL
TYPE(FPDSPHY) :: GFP_CEAS  !FLUX D'EAU DANS LE SOL
TYPE(FPDSPHY) :: GFP_CSRU  !RUISELLEMENT DU RESERVOIR SUPERFICIEL
TYPE(FPDSPHY) :: GFP_CDRU  !RUISELLEMENT DU RESERVOIR PROFOND
TYPE(FPDSPHY) :: GFP_CIRU  !RUISELLEMENT DU RESERVOIR D'INTERCEPTION
TYPE(FPDSPHY) :: GFP_CETP  !FLUX D'EVAPOTRANSPIRATION
TYPE(FPDSPHY) :: GFP_CTP   !FLUX DE TRANSPIRATION
TYPE(FPDSPHY) :: GFP_CDUTP !Duration of total precipitations

! Individual surface instantaneous fluxes/diagnostics :

TYPE(FPDSPHY) :: GFP_XTCC  !Total Cloud cover
TYPE(FPDSPHY) :: GFP_X10U  !10 meters U
TYPE(FPDSPHY) :: GFP_X10V  !10 meters V
TYPE(FPDSPHY) :: GFP_X10FF !10 meters wind
TYPE(FPDSPHY) :: GFP_X2T   !2 meters Temerature
TYPE(FPDSPHY) :: GFP_X2SH  !2 meters Specific Humidity
TYPE(FPDSPHY) :: GFP_X2RH  !2 meters Relative Humidity
TYPE(FPDSPHY) :: GFP_XCCC  !Convective Cloud Cover
TYPE(FPDSPHY) :: GFP_XHCC  !High Cloud Cover
TYPE(FPDSPHY) :: GFP_XMCC  !Medium Cloud ;over
TYPE(FPDSPHY) :: GFP_XLCC  !Low Cloud Cover
TYPE(FPDSPHY) :: GFP_XX2T  !Maximum Temperature at 2 meters since previous post-processing
TYPE(FPDSPHY) :: GFP_XN2T  !Minimum Temperature at 2 meters since previous post-processing
TYPE(FPDSPHY) :: GFP_XCVU  !Contribution of Convection to U
TYPE(FPDSPHY) :: GFP_XCVV  !Contribution of Convection to V
TYPE(FPDSPHY) :: GFP_XCVQ  !Contribution of Convection to Q
TYPE(FPDSPHY) :: GFP_XCVS  !Contribution of Convection to Cp.T
TYPE(FPDSPHY) :: GFP_XTUU  !Contribution of Turbulence to U
TYPE(FPDSPHY) :: GFP_XTUV  !Contribution of Turbulence to V
TYPE(FPDSPHY) :: GFP_XTUQ  !Contribution of Turbulence to Q
TYPE(FPDSPHY) :: GFP_XTUS  !Contribution of Turbulence to Cp.T
TYPE(FPDSPHY) :: GFP_XGDU  !Contribution of Gravity Wave drag to U
TYPE(FPDSPHY) :: GFP_XGDV  !Contribution of Gravity Wave drag to V
TYPE(FPDSPHY) :: GFP_XLSP  !Large Scale Precipitation
TYPE(FPDSPHY) :: GFP_XCP   !Convective precipitation
TYPE(FPDSPHY) :: GFP_XLSS  !Large Scale Snow fall
TYPE(FPDSPHY) :: GFP_XCSF  !Convective Snow Fall
TYPE(FPDSPHY) :: GFP_XSSR  !Surface solar radiation
TYPE(FPDSPHY) :: GFP_XSTR  !Surface Thermal radiation
TYPE(FPDSPHY) :: GFP_XTSR  !Top Solar radiation
TYPE(FPDSPHY) :: GFP_XTTR  !Top Thermal radiation
TYPE(FPDSPHY) :: GFP_XCAPE !CAPE out of the model
TYPE(FPDSPHY) :: GFP_XMOCO !MOCON out of the model
TYPE(FPDSPHY) :: GFP_XCLPH !Height (in meters) of the PBL out of the model
TYPE(FPDSPHY) :: GFP_XGUST !Gusts out of the model
TYPE(FPDSPHY) :: GFP_XUGST !U-momentum of gusts out of the model
TYPE(FPDSPHY) :: GFP_XVGST !V-momentum of gusts out of the model
TYPE(FPDSPHY) :: GFP_XX2HU !Maximum relative moisture at 2 meters
TYPE(FPDSPHY) :: GFP_XN2HU !Minimum relative moisture at 2 meters
TYPE(FPDSPHY) :: GFP_INCTX !Increment to maxi temperature
TYPE(FPDSPHY) :: GFP_INCTN !Increment to mini temperature
TYPE(FPDSPHY) :: GFP_INCHX !Increment to maxi relative moisture
TYPE(FPDSPHY) :: GFP_INCHN !Increment to mini temperature

!     ------------------------------------------------------------------
END MODULE YOMAFN
