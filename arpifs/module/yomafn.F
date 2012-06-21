      MODULE YOMAFN

      USE PARFPOS

      IMPLICIT NONE

!     ------------------------------------------------------------------

!*    ARPEGE fields descriptors

!     Fields names :
!     CNAM3DS, C1NAM3 : 3D dynamic
!     CNAM2DS, C1NAM2 : 2D dynamic
!     CNAMPDS, C1NAMP : physical
!     CNAMCDS, C1NAMC : CFU fluxes
!     CNAMXDS, C1NAMX : XFU fluxes

!     ECMWF gribcode field descriptors:

!     MNAM3DS: 3D dynamic
!     MNAM2DS: 2D dynamic
!     MNAMPDS: physical
!     MNAMCDS: CFU fluxes
!     MNAMXDS: XFU fluxes

!     3D dynamic :
!     * Fields 1 to 33 used at MF and ECMWF
!       (fields 28, 29, 30 not yet used at ECMWF).
!     01) CNZ : Geopotential
!     02) CNT : Temperature
!     03) CNU : U-momentum
!     04) CNV : V-momentum
!     05) CNQ : Specific Humidity
!     06) CNR : Relative Humidity
!     07) CNS  : atmospheric solid water
!     08) CNVV: Vertical velocity
!     09) CNVOR: Vorticity
!     10) CNDIV: Divergence
!     11) CNTH : Potential temperature
!     12) CNPSI: Potential velocity
!     13) CNKHI: Stream function
!     14) CNW  : atmospheric liquid water
!     15) CNTPW: theta'w
!     16) CNCLF: cloud fraction
!     17) CNWND: Wind velocity
!     18) CNETH: Equivalent potential temperature
!     19) CNABS: Absolute Vorticity
!     20) CNSTD: Stretching Deformation
!     21) CNSHD: Shearing Deformation
!     22) CNPV : Potential Vorticity
!     23) CNWPV: Wet Potential Vorticity
!     24 to 26) CNSCVA: Passive scalars 1 to 3
!     27) CNP  : Pressure
!     28) CNPD : Pressure departure (NH)
!     29) CNVD : Vertical Divergence (NH)
!     30) CNVW : true vertical velocity w (NH)
!     31) CNUA1: Free upper air field nr 1
!     32) CNUA2: Free upper air field nr 2
!     33) CNUA3: Free upper air field nr 3
!     * Additional fields 34 to 46 used at ECMWF only.
!     34) CNUA4: Free upper air field nr 4
!     35) CNUA5: Free upper air field nr 5
!     36) CNUA6: Free upper air field nr 6
!     37) CNUA7: Free upper air field nr 7
!     38) CNUA8: Free upper air field nr 8
!     39) CNUA9: Free upper air field nr 9
!     40) CNUA10: Free upper air field nr 10
!     41) CNUA11: Free upper air field nr 11
!     42) CNUA12: Free upper air field nr 12
!     43) CNUA13: Free upper air field nr 13
!     44) CNUA14: Free upper air field nr 14
!     45) CNUA15: Free upper air field nr 15
!     46) CNUA16: Free upper air field nr 16
!     * Remark: CNAM3DS(1) to CNAM3DS(46) has to contain CNZ to CNUA16.

!     2D dynamic :
!     * Fields 1 to 10 used at MF and ECMWF.
!     01) CNSP: Surface pressure
!     02) CNMSL: Mean sea level pressure
!     03) CNFIS: Spectral Surface geopotential
!     04) CNGM : Map factor
!     05) CNFOL: Tropopause Folding Indicator
!     06) CNSU1: Free surface field nr 1
!     07) CNSU2: Free surface field nr 2
!     08) CNSU3: Free surface field nr 3
!     09) CNSU4: Free surface field nr 4
!     10) CNSU5: Free surface field nr 5
!     * Additional field 11 used at MF only.
!     11) CNWWS: Surface vertical velocity (NH)
!     * Additional field 12 used at ECMWF only.
!     12) CNLNSP: Log of surface pressure
!     * Remark: CNAM2DS(1) to CNAM2DS(12) has to contain CNSP to CNLNSP.

!     Physics :
!     * Fields 1 to 20 used at MF and ECMWF.
!     01) CNLSM : Land/sea mask
!     02) CNGFIS: OUTPUT Grid-point orography (times g)
!     03) CNST  : Surface temperature
!     04) CNDST : Deep soil temperature
!     05) CNRDST: INTERPOLATED surface temperature
!     06) CNSSW : Surface soil wetness
!     07) CNDSW : Deep soil wetness
!     08) CNRDSW: Relaxation deep soil wetness
!     09) CNCSSW: Climatological relative surface soil wetness
!     10) CNCDSW: Climatological relative deep soil wetness
!     11) CNSD  : Snow depth
!     12) CNSR  : Surface roughness (times g)
!     13) CNBSR : Roughness length of the bare surface (times g)
!     14) CNAL  : Albedo
!     15) CNEMIS: Emissivity
!     16) CNSDOG: Standart deviation of orography (times g)
!     17) CNVEG : percentage of vegetation
!     18) CNLAN : percentage of land
!     19) CNACOT: Anisotropy coefficient of topography
!     20) CNDPAT: Direction of the principal axis of the topography
!     * Fields 21 to 32 used at MF (ISBA).
!     21) CNIVEG: Type of vegetation
!     22) CNRSMIN:Stomatal minimum resistance
!     23) CNARG : Silt Percentage within soil
!     24) CNSAB : Percentage of sand within soil
!     25) CND2  : Soil Depth
!     26) CNLAI : Leaf area index
!     27) CNHV  : Resistance to evapotranspiration
!     28) CNZ0H : Roughness length for heat (times g)
!     29) CNIC  : Interception content
!     30) CNALSN: Surface snow albedo
!     31) CNSNDE: Surface snow density
!     32) CNBAAL: Surface albedo for non snowed areas
!     33) CNFDSW: Frozen deep soil water
!     * Additional fields 33 to 121 used at ECMWF only (comments
!       not detailed): CNSTL1 to CNPSU30.
!     * Remark: CNAMPDS(1) to CNAMPDS(121) has to contain CNLSM to CNPSU30.

!     Surface Cumulated fluxes :
!     01) CNCLSP: Large Scale Precipitation                           (+3D)
!     02) CNCCP : Convective precipitation                            (+3D)
!     03) CNCLSS: Large Scale Snow fall                               (+3D)
!     04) CNCCSF: Convective Snow Fall                                (+3D)
!     05) CNCUSS: U-stress                                            (+3D)
!     06) CNCVSS: V-stress                                            (+3D)
!     07) CNCSSH: Surface Sensible Heat Flux
!     08) CNCSLH: Surface Latent Heat Flux
!     09) CNCTSP: Tendency of Surface pressure
!     10) CNCTCC: Total Cloud cover
!     11) CNCBLD: Boundary Layer Dissipation
!     12) CNCSSR: Surface solar radiation                             (+3D)
!     13) CNCSTR: Surface Thermal radiation                           (+3D)
!     14) CNCTSR: Top Solar radiation
!     15) CNCTTR: Top Thermal radiation
!     16) CNCCCC: Convective Cloud Cover
!     17) CNCHCC: High Cloud Cover
!     18) CNCMCC: Medium Cloud Cover
!     19) CNCLCC: Low Cloud Cover
!     20) CNCUGW: U-Gravity-Wave Stress                               (+3D)
!     21) CNCVGW: V-Gravity-Wave Stress                               (+3D)
!     22) CNCE  : Water Evaporation
!     23) CNCS  : Snow Sublimation
!     24) CNCLHE: Latent Heat Evaporation
!     25) CNCLHS: Latent Heat Sublimation
!     26) CNCC  : Cloudiness                                          (+3D)
!     27) CNCWS : Soil Moisture
!     28) CNCSNS: Snow mass
!     29) CNCQTO: Total precipitable water
!     30) CNCTO3: Total Ozone
!     31) CNCTME: Top mesospheric enthalpy
!     32) CNCICE: Solid specific moisture
!     33) CNCLI : Liquid specific moisture
!     34) CNCCVU: Contribution of Convection to U                     (+3D)
!     35) CNCCVV: Contribution of Convection to V                     (+3D)
!     36) CNCCVQ: Contribution of Convection to Q                     (+3D)
!     37) CNCCVS: Contribution of Convection to Cp.T                  (+3D)
!     38) CNCTUQ: Contribution of Turbulence to Q                     (+3D)
!     39) CNCTUS: Contribution of Turbulence to Cp.T                  (+3D)
!     40) CNCSOC: CLEAR SKY SHORTWAVE RADIARIVE FLUX                  (+3D)
!     41) CNCTHC: CLEAR SKY LONGWAVE RADIATIVE FLUX                   (+3D)
!     42) CNCSOP: SURFACE PARALLEL SOLAR FLUX
!     43) CNCTOP: TOP PARALLEL SOLAR FLUX
!     44) CNCSOD: SURFACE DOWN SOLAR FLUX
!     45) CNCTHD: SURFACE DOWN THERMIC FLUX
!     46) CNCFON: FLUX DE FONTE DE LA NEIGE
!     47) CNCCHS: FLUX DE CHALEUR DANS LE SOL
!     48) CNCEAS: FLUX D'EAU DANS LE SOL
!     49) CNCSRU: RUISELLEMENT DU RESERVOIR SUPERFICIEL
!     50) CNCDRU: RUISELLEMENT DU RESERVOIR PROFOND
!     51) CNCIRU: RUISELLEMENT DU RESERVOIR D'INTERCEPTION
!     52) CNCETP: FLUX D'EVAPOTRANSPIRATION
!     53) CNCTP : FLUX DE TRANSPIRATION
!     * Remark: CNAMCDS(1) to CNAMCDS(53) has to contain CNCLSP to CNCTP.

!     Surface Instantaneous fluxes :
!     01) CNXTCC: Total Cloud cover
!     02) CNX10U: 10 meters U
!     03) CNX10V: 10 meters V
!     04) CNX2T : 2 meters Temerature
!     05) CNX2SH: 2 meters Specific Humidity
!     06) CNX2RH: 2 meters Relative Humidity
!     07) CNXCCC: Convective Cloud Cover
!     08) CNXHCC: High Cloud Cover
!     09) CNXMCC: Medium Cloud Cover
!     10) CNXLCC: Low Cloud Cover
!     11) CNXX2T: Maximum Temperature at 2 meters since previous post-processing
!     12) CNXN2T: Minimum Temperature at 2 meters since previous post-processing
!     13) CNXC  : Cloudiness                                          (+3D)
!     14) CNXCVU: Contribution of Convection to U                     (+3D)
!     15) CNXCVV: Contribution of Convection to V                     (+3D)
!     16) CNXCVQ: Contribution of Convection to Q                     (+3D)
!     17) CNXCVS: Contribution of Convection to Cp.T                  (+3D)
!     18) CNXTUU: Contribution of Turbulence to U                     (+3D)
!     19) CNXTUV: Contribution of Turbulence to V                     (+3D)
!     20) CNXTUQ: Contribution of Turbulence to Q                     (+3D)
!     21) CNXTUS: Contribution of Turbulence to Cp.T                  (+3D)
!     22) CNXGDU: Contribution of Gravity Wave drag to U              (+3D)
!     23) CNXGDV: Contribution of Gravity Wave drag to V              (+3D)
!     24) CNXLSP: Large Scale Precipitation                           (+3D)
!     25) CNXCP : Convective precipitation                            (+3D)
!     26) CNXLSS: Large Scale Snow fall                               (+3D)
!     27) CNXCSF: Convective Snow Fall                                (+3D)
!     28) CNXSSR: Surface solar radiation                             (+3D)
!     29) CNXSTR: Surface Thermal radiation                           (+3D)
!     30) CNXTSR: Top Solar radiation
!     31) CNXTTR: Top Thermal radiation
!     32) CNXUBL: U at bottom level
!     33) CNXVBL: V at bottom level
!     34) CNXTBL: T at bottom level
!     35) CNXQBL: Q at bottom level
!     36) CNXGBL: Geopotential at bottom level
!     37) CNXST : Surface temperature
!     38) CNXDT : Deep Soil temperature
!     39) CNXSW : Surface Water content
!     40) CNXDW : Deep Soil Water content
!     41) CNXSNS: Snow mass
!     * Remark: CNAMXDS(1) to CNAMXDS(41) has to contain CNXTCC to CNXSNS.


!     Scalar/vector descriptor (0=scalar ; 1=vector)
!     NVECPDS : physical   
!               NVECPDS(1) to NVECPDS(32) has to contain NVLSM to NVBAAL.
!     NVECCDS : CFU fluxes
!               NVECCDS(1) to NVECCDS(53) has to contain NVCLSP to NVCTP.
!     NVECXDS : XFU fluxes
!               NVECXDS(1) to NVECXDS(41) has to contain NVXTCC to NVXSNS.

!     Number of bits for coding in Full-POS :
!     NBIT3DS : 3D dynamic
!               NBIT3DS(1) to NBIT3DS(46) has to contain NBZ to NBUA16.
!     NBIT2DS : 2D dynamic
!               NBIT2DS(1) to NBIT2DS(12) has to contain NBSP to NBLNSP.
!     NBITPDS : physical
!               NBITPDS(1) to NBITPDS(32) has to contain NBLSM to NBBAAL.
!     NBITCDS : CFU fluxes
!               NBITCDS(1) to NBITCDS(53) has to contain NBCLSP to NBCTP.
!     NBITXDS : XFU fluxes
!               NBITXDS(1) to NBITXDS(41) has to contain NBXTCC to NBXSNS.

!     Use of land-sea mask for horizontal interpolations : (0=no ; 1=yes)
!     NITMPDS : physical
!               NITMPDS(1) to NITMPDS(32) has to contain NILSM to NIBAAL.
!     NITMCDS : CFU fluxes
!               NITMCDS(1) to NITMCDS(53) has to contain NICLSP to NICTP.
!     NITMXDS : XFU fluxes
!               NBITXDS(1) to NBITXDS(41) has to contain NBXTCC to NBXSNS.


      CHARACTER*12 CNAM3DS(JPOS3DF) 
      CHARACTER*16 CNAM2DS(JPOS2DF) 
      CHARACTER*16 CNAMPDS(JPOSPHY) 
      CHARACTER*16 CNAMCDS(JPOSCFU) 
      CHARACTER*16 CNAMXDS(JPOSXFU) 
      CHARACTER*(12*JPOS3DF) C1NAM3 
      CHARACTER*(16*JPOS2DF) C1NAM2 
      CHARACTER*(16*JPOSPHY) C1NAMP 
      CHARACTER*(16*JPOSCFU) C1NAMC 
      CHARACTER*(16*JPOSXFU) C1NAMX 


      CHARACTER*12 CNZ 
      CHARACTER*12 CNT 
      CHARACTER*12 CNU 
      CHARACTER*12 CNV 
      CHARACTER*12 CNQ 
      CHARACTER*12 CNR 
      CHARACTER*12 CNVV 
      CHARACTER*12 CNVOR 
      CHARACTER*12 CNDIV 
      CHARACTER*12 CNPSI 
      CHARACTER*12 CNKHI 
      CHARACTER*12 CNW 
      CHARACTER*12 CNS 
      CHARACTER*12 CNTH 
      CHARACTER*12 CNTPW 
      CHARACTER*12 CNCLF 
      CHARACTER*12 CNWND 
      CHARACTER*12 CNETH 
      CHARACTER*12 CNABS 
      CHARACTER*12 CNSTD 
      CHARACTER*12 CNPV 
      CHARACTER*12 CNWPV 
      CHARACTER*12 CNSCVA(JPOSSCVA) 
      CHARACTER*12 CNSHD 
      CHARACTER*12 CNP 
      CHARACTER*12 CNPD
      CHARACTER*12 CNVD
      CHARACTER*12 CNVW
      CHARACTER*12 CNUA1 
      CHARACTER*12 CNUA2 
      CHARACTER*12 CNUA3 
      CHARACTER*12 CNUA4 
      CHARACTER*12 CNUA5 
      CHARACTER*12 CNUA6 
      CHARACTER*12 CNUA7 
      CHARACTER*12 CNUA8 
      CHARACTER*12 CNUA9 
      CHARACTER*12 CNUA10 
      CHARACTER*12 CNUA11 
      CHARACTER*12 CNUA12 
      CHARACTER*12 CNUA13 
      CHARACTER*12 CNUA14 
      CHARACTER*12 CNUA15 
      CHARACTER*12 CNUA16 

      CHARACTER*16 CNSP 
      CHARACTER*16 CNMSL 
      CHARACTER*16 CNFIS 
      CHARACTER*16 CNGM 
      CHARACTER*16 CNFOL 
      CHARACTER*16 CNSU1 
      CHARACTER*16 CNSU2 
      CHARACTER*16 CNSU3 
      CHARACTER*16 CNSU4 
      CHARACTER*16 CNSU5 
      CHARACTER*16 CNWWS
      CHARACTER*16 CNLNSP 

      CHARACTER*16 CNLSM 
      CHARACTER*16 CNGFIS 
      CHARACTER*16 CNST 
      CHARACTER*16 CNDST 
      CHARACTER*16 CNRDST 
      CHARACTER*16 CNSSW 
      CHARACTER*16 CNDSW 
      CHARACTER*16 CNFDSW 
      CHARACTER*16 CNRDSW 
      CHARACTER*16 CNCSSW 
      CHARACTER*16 CNCDSW 
      CHARACTER*16 CNSD 
      CHARACTER*16 CNSR 
      CHARACTER*16 CNBSR 
      CHARACTER*16 CNAL 
      CHARACTER*16 CNEMIS 
      CHARACTER*16 CNSDOG 
      CHARACTER*16 CNVEG 
      CHARACTER*16 CNLAN 
      CHARACTER*16 CNACOT 
      CHARACTER*16 CNDPAT 
      CHARACTER*16 CNIVEG
      CHARACTER*16 CNRSMIN
      CHARACTER*16 CNARG
      CHARACTER*16 CNSAB
      CHARACTER*16 CND2
      CHARACTER*16 CNLAI
      CHARACTER*16 CNHV
      CHARACTER*16 CNZ0H
      CHARACTER*16 CNIC
      CHARACTER*16 CNALSN
      CHARACTER*16 CNSNDE
      CHARACTER*16 CNBAAL
      CHARACTER*16 CNSTL1 
      CHARACTER*16 CNSTL2 
      CHARACTER*16 CNSTL3 
      CHARACTER*16 CNSTL4 
      CHARACTER*16 CNSWL1 
      CHARACTER*16 CNSWL2 
      CHARACTER*16 CNSWL3 
      CHARACTER*16 CNSWL4 
      CHARACTER*16 CNTSN 
      CHARACTER*16 CNISOR 
      CHARACTER*16 CNANOR 
      CHARACTER*16 CNSLOR 
      CHARACTER*16 CNLSRH 
      CHARACTER*16 CNSRC 
      CHARACTER*16 CNASQ 
      CHARACTER*16 CNSKT 
      CHARACTER*16 CNLSP 
      CHARACTER*16 CNCP 
      CHARACTER*16 CNSF 
      CHARACTER*16 CNBLD 
      CHARACTER*16 CNSSHF 
      CHARACTER*16 CNSLHF 
      CHARACTER*16 CNMSLD 
      CHARACTER*16 CNTCC 
      CHARACTER*16 CN10U 
      CHARACTER*16 CN10V 
      CHARACTER*16 CN2T 
      CHARACTER*16 CN2D 
      CHARACTER*16 CNSSR 
      CHARACTER*16 CNSTR 
      CHARACTER*16 CNTSR 
      CHARACTER*16 CNTTR 
      CHARACTER*16 CNEWSS 
      CHARACTER*16 CNNSSS 
      CHARACTER*16 CNE 
      CHARACTER*16 CNCCC 
      CHARACTER*16 CNLCC 
      CHARACTER*16 CNMCC 
      CHARACTER*16 CNHCC 
      CHARACTER*16 CNLGWS 
      CHARACTER*16 CNMGWS 
      CHARACTER*16 CNGWD 
      CHARACTER*16 CNMX2T 
      CHARACTER*16 CNMN2T 
      CHARACTER*16 CNRO 
      CHARACTER*16 CNALB 
      CHARACTER*16 CNIEWSS 
      CHARACTER*16 CNINSSS 
      CHARACTER*16 CNISSHF 
      CHARACTER*16 CNIE 
      CHARACTER*16 CNCSF 
      CHARACTER*16 CNLSF 
      CHARACTER*16 CNZ0F 
      CHARACTER*16 CNLZ0H 
      CHARACTER*16 CNTCW 
      CHARACTER*16 CNTCWV 
      CHARACTER*16 CNSSRD 
      CHARACTER*16 CNSTRD 
      CHARACTER*16 CNTCO3 
      CHARACTER*16 CNPSU1 
      CHARACTER*16 CNCHAR 
      CHARACTER*16 CNPSU3 
      CHARACTER*16 CNPSU4 
      CHARACTER*16 CNPSU5 
      CHARACTER*16 CNPSU6 
      CHARACTER*16 CNPSU7 
      CHARACTER*16 CNPSU8 
      CHARACTER*16 CNPSU9 
      CHARACTER*16 CNPSU10 
      CHARACTER*16 CNPSU11 
      CHARACTER*16 CNPSU12 
      CHARACTER*16 CNPSU13 
      CHARACTER*16 CNPSU14 
      CHARACTER*16 CNPSU15 
      CHARACTER*16 CNPSU16 
      CHARACTER*16 CNPSU17 
      CHARACTER*16 CNPSU18 
      CHARACTER*16 CNPSU19 
      CHARACTER*16 CNPSU20 
      CHARACTER*16 CNPSU21 
      CHARACTER*16 CNPSU22 
      CHARACTER*16 CNPSU23 
      CHARACTER*16 CNPSU24 
      CHARACTER*16 CNPSU25 
      CHARACTER*16 CNPSU26 
      CHARACTER*16 CNPSU27 
      CHARACTER*16 CNPSU28 
      CHARACTER*16 CNPSU29 
      CHARACTER*16 CNPSU30 

      CHARACTER*16 CNCLSP 
      CHARACTER*16 CNCCP 
      CHARACTER*16 CNCLSS 
      CHARACTER*16 CNCCSF 
      CHARACTER*16 CNCUSS 
      CHARACTER*16 CNCVSS 
      CHARACTER*16 CNCSSH 
      CHARACTER*16 CNCSLH 
      CHARACTER*16 CNCTSP 
      CHARACTER*16 CNCTCC 
      CHARACTER*16 CNCBLD 
      CHARACTER*16 CNCSSR 
      CHARACTER*16 CNCSTR 
      CHARACTER*16 CNCTSR 
      CHARACTER*16 CNCTTR 
      CHARACTER*16 CNCCCC 
      CHARACTER*16 CNCHCC 
      CHARACTER*16 CNCMCC 
      CHARACTER*16 CNCLCC 
      CHARACTER*16 CNCUGW 
      CHARACTER*16 CNCVGW 
      CHARACTER*16 CNCE 
      CHARACTER*16 CNCS 
      CHARACTER*16 CNCLHE 
      CHARACTER*16 CNCLHS 
      CHARACTER*16 CNCC 
      CHARACTER*16 CNCWS 
      CHARACTER*16 CNCSNS 
      CHARACTER*16 CNCQTO 
      CHARACTER*16 CNCTO3 
      CHARACTER*16 CNCTME 
      CHARACTER*16 CNCICE 
      CHARACTER*16 CNCLI 
      CHARACTER*16 CNCCVU 
      CHARACTER*16 CNCCVV 
      CHARACTER*16 CNCCVQ 
      CHARACTER*16 CNCCVS 
      CHARACTER*16 CNCTUQ 
      CHARACTER*16 CNCTUS 
      CHARACTER*16 CNCSOC 
      CHARACTER*16 CNCTHC 
      CHARACTER*16 CNCSOP 
      CHARACTER*16 CNCTOP 
      CHARACTER*16 CNCSOD 
      CHARACTER*16 CNCTHD 
      CHARACTER*16 CNCFON 
      CHARACTER*16 CNCCHS 
      CHARACTER*16 CNCEAS 
      CHARACTER*16 CNCSRU 
      CHARACTER*16 CNCDRU 
      CHARACTER*16 CNCIRU 
      CHARACTER*16 CNCETP 
      CHARACTER*16 CNCTP 

      CHARACTER*16 CNXTCC 
      CHARACTER*16 CNX10U 
      CHARACTER*16 CNX10V 
      CHARACTER*16 CNX2T 
      CHARACTER*16 CNX2SH 
      CHARACTER*16 CNX2RH 
      CHARACTER*16 CNXCCC 
      CHARACTER*16 CNXHCC 
      CHARACTER*16 CNXMCC 
      CHARACTER*16 CNXLCC 
      CHARACTER*16 CNXX2T 
      CHARACTER*16 CNXN2T 
      CHARACTER*16 CNXC 
      CHARACTER*16 CNXCVU 
      CHARACTER*16 CNXCVV 
      CHARACTER*16 CNXCVQ 
      CHARACTER*16 CNXCVS 
      CHARACTER*16 CNXTUU 
      CHARACTER*16 CNXTUV 
      CHARACTER*16 CNXTUQ 
      CHARACTER*16 CNXTUS 
      CHARACTER*16 CNXGDU 
      CHARACTER*16 CNXGDV 
      CHARACTER*16 CNXLSP 
      CHARACTER*16 CNXCP 
      CHARACTER*16 CNXLSS 
      CHARACTER*16 CNXCSF 
      CHARACTER*16 CNXSSR 
      CHARACTER*16 CNXSTR 
      CHARACTER*16 CNXTSR 
      CHARACTER*16 CNXTTR 
      CHARACTER*16 CNXUBL 
      CHARACTER*16 CNXVBL 
      CHARACTER*16 CNXTBL 
      CHARACTER*16 CNXQBL 
      CHARACTER*16 CNXGBL 
      CHARACTER*16 CNXST 
      CHARACTER*16 CNXDT 
      CHARACTER*16 CNXSW 
      CHARACTER*16 CNXDW 
      CHARACTER*16 CNXSNS 

      INTEGER MNAM3DS(JPOS3DF) 
      INTEGER MNAM2DS(JPOS2DF) 
      INTEGER MNAMPDS(JPOSPHY) 
      INTEGER MNAMCDS(JPOSCFU) 
      INTEGER MNAMXDS(JPOSXFU) 

      INTEGER NVECPDS(JPOSPHY) 
      INTEGER NVECCDS(JPOSCFU) 
      INTEGER NVECXDS(JPOSXFU) 

      INTEGER NVLSM 
      INTEGER NVGFIS 
      INTEGER NVST 
      INTEGER NVDST 
      INTEGER NVRDST 
      INTEGER NVSSW 
      INTEGER NVDSW 
      INTEGER NVFDSW 
      INTEGER NVRDSW 
      INTEGER NVCSSW 
      INTEGER NVCDSW 
      INTEGER NVSD 
      INTEGER NVSR 
      INTEGER NVBSR 
      INTEGER NVAL 
      INTEGER NVEMIS 
      INTEGER NVSDOG 
      INTEGER NVVEG 
      INTEGER NVLAN 
      INTEGER NVACOT 
      INTEGER NVDPAT 
      INTEGER NVIVEG
      INTEGER NVRSMIN
      INTEGER NVARG
      INTEGER NVSAB
      INTEGER NVD2
      INTEGER NVLAI
      INTEGER NVHV
      INTEGER NVZ0H
      INTEGER NVIC
      INTEGER NVALSN
      INTEGER NVSNDE
      INTEGER NVBAAL

      INTEGER NVCLSP 
      INTEGER NVCCP 
      INTEGER NVCLSS 
      INTEGER NVCCSF 
      INTEGER NVCUSS 
      INTEGER NVCVSS 
      INTEGER NVCSSH 
      INTEGER NVCSLH 
      INTEGER NVCTSP 
      INTEGER NVCTCC 
      INTEGER NVCBLD 
      INTEGER NVCSSR 
      INTEGER NVCSTR 
      INTEGER NVCTSR 
      INTEGER NVCTTR 
      INTEGER NVCCCC 
      INTEGER NVCHCC 
      INTEGER NVCMCC 
      INTEGER NVCLCC 
      INTEGER NVCUGW 
      INTEGER NVCVGW 
      INTEGER NVCE 
      INTEGER NVCS 
      INTEGER NVCLHE 
      INTEGER NVCLHS 
      INTEGER NVCC 
      INTEGER NVCWS 
      INTEGER NVCSNS 
      INTEGER NVCQTO 
      INTEGER NVCTO3 
      INTEGER NVCTME 
      INTEGER NVCICE 
      INTEGER NVCLI 
      INTEGER NVCCVU 
      INTEGER NVCCVV 
      INTEGER NVCCVQ 
      INTEGER NVCCVS 
      INTEGER NVCTUQ 
      INTEGER NVCTUS 
      INTEGER NVCSOC 
      INTEGER NVCTHC 
      INTEGER NVCSOP 
      INTEGER NVCTOP 
      INTEGER NVCSOD 
      INTEGER NVCTHD 
      INTEGER NVCFON 
      INTEGER NVCCHS 
      INTEGER NVCEAS 
      INTEGER NVCSRU 
      INTEGER NVCDRU 
      INTEGER NVCIRU 
      INTEGER NVCETP 
      INTEGER NVCTP 

      INTEGER NVXTCC 
      INTEGER NVX10U 
      INTEGER NVX10V 
      INTEGER NVX2T 
      INTEGER NVX2SH 
      INTEGER NVX2RH 
      INTEGER NVXCCC 
      INTEGER NVXHCC 
      INTEGER NVXMCC 
      INTEGER NVXLCC 
      INTEGER NVXX2T 
      INTEGER NVXN2T 
      INTEGER NVXC 
      INTEGER NVXCVU 
      INTEGER NVXCVV 
      INTEGER NVXCVQ 
      INTEGER NVXCVS 
      INTEGER NVXTUU 
      INTEGER NVXTUV 
      INTEGER NVXTUQ 
      INTEGER NVXTUS 
      INTEGER NVXGDU 
      INTEGER NVXGDV 
      INTEGER NVXLSP 
      INTEGER NVXCP 
      INTEGER NVXLSS 
      INTEGER NVXCSF 
      INTEGER NVXSSR 
      INTEGER NVXSTR 
      INTEGER NVXTSR 
      INTEGER NVXTTR 
      INTEGER NVXUBL 
      INTEGER NVXVBL 
      INTEGER NVXTBL 
      INTEGER NVXQBL 
      INTEGER NVXGBL 
      INTEGER NVXST 
      INTEGER NVXDT 
      INTEGER NVXSW 
      INTEGER NVXDW 
      INTEGER NVXSNS 

      INTEGER NITMPDS(JPOSPHY) 
      INTEGER NITMCDS(JPOSCFU) 
      INTEGER NITMXDS(JPOSXFU) 

      INTEGER NILSM 
      INTEGER NIGFIS 
      INTEGER NIST 
      INTEGER NIDST 
      INTEGER NIRDST 
      INTEGER NISSW 
      INTEGER NIDSW 
      INTEGER NIFDSW 
      INTEGER NIRDSW 
      INTEGER NICSSW 
      INTEGER NICDSW 
      INTEGER NISD 
      INTEGER NISR 
      INTEGER NIBSR 
      INTEGER NIAL 
      INTEGER NIEMIS 
      INTEGER NISDOG 
      INTEGER NIVEG 
      INTEGER NILAN 
      INTEGER NIACOT 
      INTEGER NIDPAT 
      INTEGER NIIVEG
      INTEGER NIRSMIN
      INTEGER NIARG
      INTEGER NISAB
      INTEGER NID2
      INTEGER NILAI
      INTEGER NIHV
      INTEGER NIZ0H
      INTEGER NIIC
      INTEGER NIALSN
      INTEGER NISNDE
      INTEGER NIBAAL

      INTEGER NICLSP 
      INTEGER NICCP 
      INTEGER NICLSS 
      INTEGER NICCSF 
      INTEGER NICUSS 
      INTEGER NICVSS 
      INTEGER NICSSH 
      INTEGER NICSLH 
      INTEGER NICTSP 
      INTEGER NICTCC 
      INTEGER NICBLD 
      INTEGER NICSSR 
      INTEGER NICSTR 
      INTEGER NICTSR 
      INTEGER NICTTR 
      INTEGER NICCCC 
      INTEGER NICHCC 
      INTEGER NICMCC 
      INTEGER NICLCC 
      INTEGER NICUGW 
      INTEGER NICVGW 
      INTEGER NICE 
      INTEGER NICS 
      INTEGER NICLHE 
      INTEGER NICLHS 
      INTEGER NICC 
      INTEGER NICWS 
      INTEGER NICSNS 
      INTEGER NICQTO 
      INTEGER NICTO3 
      INTEGER NICTME 
      INTEGER NICICE 
      INTEGER NICLI 
      INTEGER NICCVU 
      INTEGER NICCVV 
      INTEGER NICCVQ 
      INTEGER NICCVS 
      INTEGER NICTUQ 
      INTEGER NICTUS 
      INTEGER NICSOC 
      INTEGER NICTHC 
      INTEGER NICSOP 
      INTEGER NICTOP 
      INTEGER NICSOD 
      INTEGER NICTHD 
      INTEGER NICFON 
      INTEGER NICCHS 
      INTEGER NICEAS 
      INTEGER NICSRU 
      INTEGER NICDRU 
      INTEGER NICIRU 
      INTEGER NICETP 
      INTEGER NICTP 

      INTEGER NIXTCC 
      INTEGER NIX10U 
      INTEGER NIX10V 
      INTEGER NIX2T 
      INTEGER NIX2SH 
      INTEGER NIX2RH 
      INTEGER NIXCCC 
      INTEGER NIXHCC 
      INTEGER NIXMCC 
      INTEGER NIXLCC 
      INTEGER NIXX2T 
      INTEGER NIXN2T 
      INTEGER NIXC 
      INTEGER NIXCVU 
      INTEGER NIXCVV 
      INTEGER NIXCVQ 
      INTEGER NIXCVS 
      INTEGER NIXTUU 
      INTEGER NIXTUV 
      INTEGER NIXTUQ 
      INTEGER NIXTUS 
      INTEGER NIXGDU 
      INTEGER NIXGDV 
      INTEGER NIXLSP 
      INTEGER NIXCP 
      INTEGER NIXLSS 
      INTEGER NIXCSF 
      INTEGER NIXSSR 
      INTEGER NIXSTR 
      INTEGER NIXTSR 
      INTEGER NIXTTR 
      INTEGER NIXUBL 
      INTEGER NIXVBL 
      INTEGER NIXTBL 
      INTEGER NIXQBL 
      INTEGER NIXGBL 
      INTEGER NIXST 
      INTEGER NIXDT 
      INTEGER NIXSW 
      INTEGER NIXDW 
      INTEGER NIXSNS 

      INTEGER NBIT3DS(JPOS3DF) 
      INTEGER NBIT2DS(JPOS2DF) 
      INTEGER NBITPDS(JPOSPHY) 
      INTEGER NBITCDS(JPOSCFU) 
      INTEGER NBITXDS(JPOSXFU) 

      INTEGER NBZ 
      INTEGER NBT 
      INTEGER NBU 
      INTEGER NBV 
      INTEGER NBQ 
      INTEGER NBR 
      INTEGER NBS 
      INTEGER NBVV 
      INTEGER NBVOR 
      INTEGER NBDIV 
      INTEGER NBTH 
      INTEGER NBPSI 
      INTEGER NBKHI 
      INTEGER NBW 
      INTEGER NBTPW 
      INTEGER NBCLF 
      INTEGER NBWND 
      INTEGER NBETH 
      INTEGER NBABS 
      INTEGER NBSTD 
      INTEGER NBSHD 
      INTEGER NBPV 
      INTEGER NBWPV 
      INTEGER NBSCVA(JPOSSCVA) 
      INTEGER NBP 
      INTEGER NBPD
      INTEGER NBVD
      INTEGER NBVW
      INTEGER NBUA1 
      INTEGER NBUA2 
      INTEGER NBUA3 
      INTEGER NBUA4 
      INTEGER NBUA5 
      INTEGER NBUA6 
      INTEGER NBUA7 
      INTEGER NBUA8 
      INTEGER NBUA9 
      INTEGER NBUA10 
      INTEGER NBUA11 
      INTEGER NBUA12 
      INTEGER NBUA13 
      INTEGER NBUA14 
      INTEGER NBUA15 
      INTEGER NBUA16 

      INTEGER NBSP 
      INTEGER NBMSL 
      INTEGER NBFIS 
      INTEGER NBGM 
      INTEGER NBFOL 
      INTEGER NBSU1 
      INTEGER NBSU2 
      INTEGER NBSU3 
      INTEGER NBSU4 
      INTEGER NBSU5 
      INTEGER NBWWS
      INTEGER NBLNSP 

      INTEGER NBLSM 
      INTEGER NBGFIS 
      INTEGER NBST 
      INTEGER NBDST 
      INTEGER NBRDST 
      INTEGER NBSSW 
      INTEGER NBDSW 
      INTEGER NBFDSW 
      INTEGER NBRDSW 
      INTEGER NBCSSW 
      INTEGER NBCDSW 
      INTEGER NBSD 
      INTEGER NBSR 
      INTEGER NBBSR 
      INTEGER NBAL 
      INTEGER NBEMIS 
      INTEGER NBSDOG 
      INTEGER NBVEG 
      INTEGER NBLAN 
      INTEGER NBACOT 
      INTEGER NBDPAT 
      INTEGER NBIVEG
      INTEGER NBRSMIN
      INTEGER NBARG
      INTEGER NBSAB
      INTEGER NBD2
      INTEGER NBLAI
      INTEGER NBHV
      INTEGER NBZ0H
      INTEGER NBIC
      INTEGER NBALSN
      INTEGER NBSNDE
      INTEGER NBBAAL

      INTEGER NBCLSP 
      INTEGER NBCCP 
      INTEGER NBCLSS 
      INTEGER NBCCSF 
      INTEGER NBCUSS 
      INTEGER NBCVSS 
      INTEGER NBCSSH 
      INTEGER NBCSLH 
      INTEGER NBCTSP 
      INTEGER NBCTCC 
      INTEGER NBCBLD 
      INTEGER NBCSSR 
      INTEGER NBCSTR 
      INTEGER NBCTSR 
      INTEGER NBCTTR 
      INTEGER NBCCCC 
      INTEGER NBCHCC 
      INTEGER NBCMCC 
      INTEGER NBCLCC 
      INTEGER NBCUGW 
      INTEGER NBCVGW 
      INTEGER NBCE 
      INTEGER NBCS 
      INTEGER NBCLHE 
      INTEGER NBCLHS 
      INTEGER NBCC 
      INTEGER NBCWS 
      INTEGER NBCSNS 
      INTEGER NBCQTO 
      INTEGER NBCTO3 
      INTEGER NBCTME 
      INTEGER NBCICE 
      INTEGER NBCLI 
      INTEGER NBCCVU 
      INTEGER NBCCVV 
      INTEGER NBCCVQ 
      INTEGER NBCCVS 
      INTEGER NBCTUQ 
      INTEGER NBCTUS 
      INTEGER NBCSOC 
      INTEGER NBCTHC 
      INTEGER NBCSOP 
      INTEGER NBCTOP 
      INTEGER NBCSOD 
      INTEGER NBCTHD 
      INTEGER NBCFON 
      INTEGER NBCCHS 
      INTEGER NBCEAS 
      INTEGER NBCSRU 
      INTEGER NBCDRU 
      INTEGER NBCIRU 
      INTEGER NBCETP 
      INTEGER NBCTP 

      INTEGER NBXTCC 
      INTEGER NBX10U 
      INTEGER NBX10V 
      INTEGER NBX2T 
      INTEGER NBX2SH 
      INTEGER NBX2RH 
      INTEGER NBXCCC 
      INTEGER NBXHCC 
      INTEGER NBXMCC 
      INTEGER NBXLCC 
      INTEGER NBXX2T 
      INTEGER NBXN2T 
      INTEGER NBXC 
      INTEGER NBXCVU 
      INTEGER NBXCVV 
      INTEGER NBXCVQ 
      INTEGER NBXCVS 
      INTEGER NBXTUU 
      INTEGER NBXTUV 
      INTEGER NBXTUQ 
      INTEGER NBXTUS 
      INTEGER NBXGDU 
      INTEGER NBXGDV 
      INTEGER NBXLSP 
      INTEGER NBXCP 
      INTEGER NBXLSS 
      INTEGER NBXCSF 
      INTEGER NBXSSR 
      INTEGER NBXSTR 
      INTEGER NBXTSR 
      INTEGER NBXTTR 
      INTEGER NBXUBL 
      INTEGER NBXVBL 
      INTEGER NBXTBL 
      INTEGER NBXQBL 
      INTEGER NBXGBL 
      INTEGER NBXST 
      INTEGER NBXDT 
      INTEGER NBXSW 
      INTEGER NBXDW 
      INTEGER NBXSNS 



!     ------------------------------------------------------------------
      END MODULE YOMAFN
