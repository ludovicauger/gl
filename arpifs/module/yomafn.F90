MODULE YOMAFN

#include "tsmbkind.h"

USE PARFPOS


IMPLICIT NONE

SAVE

!     ------------------------------------------------------------

!*                                    Fields descriptors
!-----------------------------------------------------------------
!          !  ARPEGE/ALADIN !  ECMWF   ! Number of  ! Number of  !
!          !  Fields names  ! gribcode ! GP bits in ! SP bits in !
!          !                !          !   FULLPOS  !   FULLPOS  !
!          !                !          !   outputs  !   outputs  !
!          !                !          !            !            !
!-----------------------------------------------------------------
!    3D    ! CNAM3DS,C1NAM3 ! MNAM3DS  !   NBIT3DS  !   NCSP3DS  !
! dynamic  ! CNAM3DS,C1NAM3 ! MNAM3DS  !   NBIT3DS  !   NCSP3DS  !
!-----------------------------------------------------------------
!    2D    ! CNAM2DS,C1NAM2 ! MNAM2DS  !   NBIT2DS  !   NCSP2DS  !
! dynamic  ! CNAM2DS,C1NAM2 ! MNAM2DS  !   NBIT2DS  !   NCSP2DS  !
!-----------------------------------------------------------------
!          ! CNAMPDS,C1NAMP ! MNAMPDS  !   NBITPDS  !            !
! physical ! CNAMPDS,C1NAMP ! MNAMPDS  !   NBITPDS  !            !
!-----------------------------------------------------------------
!   CFU    ! CNAMCDS,C1NAMC ! MNAMCDS  !   NBITCDS  !            !
! fluxes   ! CNAMCDS,C1NAMC ! MNAMCDS  !   NBITCDS  !            !
!-----------------------------------------------------------------
!   XFU    ! CNAMXDS,C1NAMX ! MNAMXDS  !   NBITXDS  !            !
! fluxes   ! CNAMXDS,C1NAMX ! MNAMXDS  !   NBITXDS  !            !
!-----------------------------------------------------------------


!     3D dynamic :

CHARACTER*12 CNAM3DS(JPOS3DF)
CHARACTER*(12*JPOS3DF) C1NAM3
INTEGER_M :: NBIT3DS(JPOS3DF),NCSP3DS(JPOS3DF),MNAM3DS(JPOS3DF)

CHARACTER*12 CNZ    ; INTEGER :: NBZ   ,NSZ    !Geopotential
CHARACTER*12 CNT    ; INTEGER :: NBT   ,NST    !Temperature
CHARACTER*12 CNU    ; INTEGER :: NBU   ,NSU    !U-momentum
CHARACTER*12 CNV    ; INTEGER :: NBV   ,NSV    !V-momentum
CHARACTER*12 CNQ    ; INTEGER :: NBQ   ,NSQ    !Specific Humidity
CHARACTER*12 CNR    ; INTEGER :: NBR   ,NSR    !Relative Humidity
CHARACTER*12 CNVV   ; INTEGER :: NBS   ,NSS    !atmospheric solid water
CHARACTER*12 CNVOR  ; INTEGER :: NBVV  ,NSVV   !Vertical velocity
CHARACTER*12 CNDIV  ; INTEGER :: NBVOR ,NSVOR  !Vorticity
CHARACTER*12 CNPSI  ; INTEGER :: NBDIV ,NSDIV  !Divergence
CHARACTER*12 CNKHI  ; INTEGER :: NBTH  ,NSTH   !Potential temperature
CHARACTER*12 CNW    ; INTEGER :: NBPSI ,NSPSI  !Potential velocity
CHARACTER*12 CNS    ; INTEGER :: NBKHI ,NSKHI  !Stream function
CHARACTER*12 CNTH   ; INTEGER :: NBW   ,NSW    !atmospheric liquid water
CHARACTER*12 CNTPW  ; INTEGER :: NBTPW ,NSTPW  !theta'w
CHARACTER*12 CNCLF  ; INTEGER :: NBCLF ,NSCLF  !cloud fraction
CHARACTER*12 CNO3MX ; INTEGER :: NBO3MX,NSO3MX !ozone mixing ratio
CHARACTER*12 CNWND  ; INTEGER :: NBWND ,NSWND  !Wind velocity
CHARACTER*12 CNETH  ; INTEGER :: NBETH ,NSETH  !Equivalent potential temperature
CHARACTER*12 CNABS  ; INTEGER :: NBABS ,NSABS  !Absolute Vorticity
CHARACTER*12 CNSTD  ; INTEGER :: NBSTD ,NSSTD  !Stretching Deformation
CHARACTER*12 CNPV   ; INTEGER :: NBSHD ,NSSHD  !Shearing Deformation
CHARACTER*12 CNWPV  ; INTEGER :: NBPV  ,NSPV   !Potential Vorticity
CHARACTER*12 CNSHD  ; INTEGER :: NBWPV ,NSWPV  !Wet Potential Vorticity
CHARACTER*12 CNP    ; INTEGER :: NBP   ,NSP    !Pressure
CHARACTER*12 CNPD   ; INTEGER :: NBPD  ,NSPD   !Pressure departure (NH)
CHARACTER*12 CNVD   ; INTEGER :: NBVD  ,NSVD   !Vertical Divergence (NH)
CHARACTER*12 CNVW   ; INTEGER :: NBVW  ,NSVW   !true vertical velocity w (NH)
CHARACTER*12 CNMG   ; INTEGER :: NBMG  ,NSMG   !Montgomery geopotential
CHARACTER*12 CNUA1  ; INTEGER :: NBUA1 ,NSUA1  !Free upper air field nr 1
CHARACTER*12 CNUA2  ; INTEGER :: NBUA2 ,NSUA2  !Free upper air field nr 2
CHARACTER*12 CNUA3  ; INTEGER :: NBUA3 ,NSUA3  !Free upper air field nr 3
CHARACTER*12 CNUA4  ; INTEGER :: NBUA4 ,NSUA4  !Free upper air field nr 4
CHARACTER*12 CNUA5  ; INTEGER :: NBUA5 ,NSUA5  !Free upper air field nr 5
CHARACTER*12 CNUA6  ; INTEGER :: NBUA6 ,NSUA6  !Free upper air field nr 6
CHARACTER*12 CNUA7  ; INTEGER :: NBUA7 ,NSUA7  !Free upper air field nr 7
CHARACTER*12 CNUA8  ; INTEGER :: NBUA8 ,NSUA8  !Free upper air field nr 8
CHARACTER*12 CNUA9  ; INTEGER :: NBUA9 ,NSUA9  !Free upper air field nr 9
CHARACTER*12 CNUA10 ; INTEGER :: NBUA10,NSUA10 !Free upper air field nr 10
CHARACTER*12 CNUA11 ; INTEGER :: NBUA11,NSUA11 !Free upper air field nr 11
CHARACTER*12 CNUA12 ; INTEGER :: NBUA12,NSUA12 !Free upper air field nr 12
CHARACTER*12 CNUA13 ; INTEGER :: NBUA13,NSUA13 !Free upper air field nr 13
CHARACTER*12 CNUA14 ; INTEGER :: NBUA14,NSUA14 !Free upper air field nr 14
CHARACTER*12 CNUA15 ; INTEGER :: NBUA15,NSUA15 !Free upper air field nr 15
CHARACTER*12 CNUA16 ; INTEGER :: NBUA16,NSUA16 !Free upper air field nr 16
CHARACTER*12 CNSCVA(JPOSSCVA)
INTEGER_M :: NBSCVA(JPOSSCVA),NSSCVA(JPOSSCVA)      !Passive scalars



!     2D dynamic :

CHARACTER*16 CNAM2DS(JPOS2DF)
CHARACTER*(16*JPOS2DF) C1NAM2
INTEGER_M :: NBIT2DS(JPOS2DF),NCSP2DS(JPOS2DF),MNAM2DS(JPOS2DF)

CHARACTER*16 CNSP   ; INTEGER :: NBSP  ,NSSP   !Surface pressure
CHARACTER*16 CNMSL  ; INTEGER :: NBMSL ,NSMSL  !Mean sea level pressure
CHARACTER*16 CNFIS  ; INTEGER :: NBFIS ,NSFIS  !Spectral Surface geopotential
CHARACTER*16 CNGM   ; INTEGER :: NBGM  ,NSGM   !Map factor
CHARACTER*16 CNFOL  ; INTEGER :: NBFOL ,NSFOL  !Tropopause Folding Indicator
CHARACTER*16 CNSU1  ; INTEGER :: NBSU1 ,NSSU1  !Free surface field nr 1
CHARACTER*16 CNSU2  ; INTEGER :: NBSU2 ,NSSU2  !Free surface field nr 2
CHARACTER*16 CNSU3  ; INTEGER :: NBSU3 ,NSSU3  !Free surface field nr 3
CHARACTER*16 CNSU4  ; INTEGER :: NBSU4 ,NSSU4  !Free surface field nr 4
CHARACTER*16 CNSU5  ; INTEGER :: NBSU5 ,NSSU5  !Free surface field nr 5
CHARACTER*16 CNWWS  ; INTEGER :: NBWWS ,NSWWS  !Surface vertical velocity (NH)
CHARACTER*16 CNLNSP ; INTEGER :: NBLNSP,NSLNSP !Log of surface pressure



!     Physics :

CHARACTER*16 CNAMPDS(JPOSPHY)
CHARACTER*(16*JPOSPHY) C1NAMP
INTEGER_M :: NBITPDS(JPOSPHY), MNAMPDS(JPOSPHY)

CHARACTER*16 CNLSM   ; INTEGER :: NBLSM   !Land/sea mask
CHARACTER*16 CNGFIS  ; INTEGER :: NBGFIS  !OUTPUT Grid-point orography (times g)
CHARACTER*16 CNST    ; INTEGER :: NBST    !Surface temperature
CHARACTER*16 CNDST   ; INTEGER :: NBDST   !Deep soil temperature
CHARACTER*16 CNRDST  ; INTEGER :: NBRDST  !INTERPOLATED surface temperature
CHARACTER*16 CNSSW   ; INTEGER :: NBSSW   !Surface soil wetness
CHARACTER*16 CNDSW   ; INTEGER :: NBDSW   !Deep soil wetness
CHARACTER*16 CNFSSW  ; INTEGER :: NBFSSW  !Frozen superficial soil wetness
CHARACTER*16 CNFDSW  ; INTEGER :: NBFDSW  !Frozen deep soil wetness
CHARACTER*16 CNRDSW  ; INTEGER :: NBRDSW  !Climatology relaxation relative soil wetness
CHARACTER*16 CNCSSW  ; INTEGER :: NBCSSW  !Climatology relative surface soil wetness
CHARACTER*16 CNCDSW  ; INTEGER :: NBCDSW  !Climatology relative deep soil wetness
CHARACTER*16 CNSD    ; INTEGER :: NBSD    !Snow depth
CHARACTER*16 CNSR    ; INTEGER :: NBSR    !Surface roughness (times g)
CHARACTER*16 CNBSR   ; INTEGER :: NBBSR   !Roughness length of the bare surface (times g)
CHARACTER*16 CNAL    ; INTEGER :: NBAL    !Albedo
CHARACTER*16 CNEMIS  ; INTEGER :: NBEMIS  !Emissivity
CHARACTER*16 CNSDOG  ; INTEGER :: NBSDOG  !Standart deviation of orography (times g)
CHARACTER*16 CNVEG   ; INTEGER :: NBVEG   !percentage of vegetation
CHARACTER*16 CNLAN   ; INTEGER :: NBLAN   !percentage of land
CHARACTER*16 CNACOT  ; INTEGER :: NBACOT  !Anisotropy coefficient of topography
CHARACTER*16 CNDPAT  ; INTEGER :: NBDPAT  !Direction of the principal axis of the topography
CHARACTER*16 CNIVEG  ; INTEGER :: NBIVEG  !Stomatal minimum resistance
CHARACTER*16 CNRSMIN ; INTEGER :: NBRSMIN !Stomatal minimum resistance
CHARACTER*16 CNARG   ; INTEGER :: NBARG   !Silt Percentage within soil
CHARACTER*16 CNSAB   ; INTEGER :: NBSAB   !Percentage of sand within soil
CHARACTER*16 CND2    ; INTEGER :: NBD2    !Soil Depth
CHARACTER*16 CNLAI   ; INTEGER :: NBLAI   !Leaf area index
CHARACTER*16 CNHV    ; INTEGER :: NBHV    !Resistance to evapotranspiration
CHARACTER*16 CNZ0H   ; INTEGER :: NBZ0H   !Roughness length for heat (times g)
CHARACTER*16 CNIC    ; INTEGER :: NBIC    !Interception content
CHARACTER*16 CNALSN  ; INTEGER :: NBALSN  !Surface snow albedo
CHARACTER*16 CNSNDE  ; INTEGER :: NBSNDE  !Surface snow density
CHARACTER*16 CNBAAL  ; INTEGER :: NBBAAL  !Albedo of the bare surface
CHARACTER*16 CNPSRHU ; INTEGER :: NBPSRHU !Surface relative moisture
CHARACTER*16 CNPADOU ; INTEGER :: NBPADOU !U-component of vector anisotropy
CHARACTER*16 CNPADOV ; INTEGER :: NBPADOV !V-component of vector anisotropy
CHARACTER*16 CNPCAAG ; INTEGER :: NBPCAAG !Analysed RMS of geopotential (out of CANARI)
CHARACTER*16 CNPCAPG ; INTEGER :: NBPCAPG !Forecasted RMS of geopotential (out of CANARI)
CHARACTER*16 CNSTL1  ; INTEGER :: NBSTL1  !?
CHARACTER*16 CNSTL2  ; INTEGER :: NBSTL2  !?
CHARACTER*16 CNSTL3  ; INTEGER :: NBSTL3  !?
CHARACTER*16 CNSTL4  ; INTEGER :: NBSTL4  !?
CHARACTER*16 CNSWL1  ; INTEGER :: NBSWL1  !?
CHARACTER*16 CNSWL2  ; INTEGER :: NBSWL2  !?
CHARACTER*16 CNSWL3  ; INTEGER :: NBSWL3  !?
CHARACTER*16 CNSWL4  ; INTEGER :: NBSWL4  !?
CHARACTER*16 CNTSN   ; INTEGER :: NBTSN   !?
CHARACTER*16 CNISOR  ; INTEGER :: NBISOR  !?
CHARACTER*16 CNANOR  ; INTEGER :: NBANOR  !?
CHARACTER*16 CNSLOR  ; INTEGER :: NBSLOR  !?
CHARACTER*16 CNLSRH  ; INTEGER :: NBLSRH  !?
CHARACTER*16 CNSRC   ; INTEGER :: NBSRC   !?
CHARACTER*16 CNSKT   ; INTEGER :: NBSKT   !?
CHARACTER*16 CNLSP   ; INTEGER :: NBLSP   !?
CHARACTER*16 CNCP    ; INTEGER :: NBCP    !?
CHARACTER*16 CNSF    ; INTEGER :: NBSF    !?
CHARACTER*16 CNBLD   ; INTEGER :: NBBLD   !?
CHARACTER*16 CNSSHF  ; INTEGER :: NBSSHF  !?
CHARACTER*16 CNSLHF  ; INTEGER :: NBSLHF  !?
CHARACTER*16 CNMSLD  ; INTEGER :: NBMSLD  !?
CHARACTER*16 CNTCC   ; INTEGER :: NBTCC   !?
CHARACTER*16 CN10U   ; INTEGER :: NB10U   !?
CHARACTER*16 CN10V   ; INTEGER :: NB10V   !?
CHARACTER*16 CN2T    ; INTEGER :: NB2T    !?
CHARACTER*16 CN2D    ; INTEGER :: NB2D    !?
CHARACTER*16 CNSSR   ; INTEGER :: NBSSR   !?
CHARACTER*16 CNSTR   ; INTEGER :: NBSTR   !?
CHARACTER*16 CNTSR   ; INTEGER :: NBTSR   !?
CHARACTER*16 CNTTR   ; INTEGER :: NBTTR   !?
CHARACTER*16 CNEWSS  ; INTEGER :: NBEWSS  !?
CHARACTER*16 CNNSSS  ; INTEGER :: NBNSSS  !?
CHARACTER*16 CNE     ; INTEGER :: NBE     !?
CHARACTER*16 CNCCC   ; INTEGER :: NBCCC   !?
CHARACTER*16 CNLCC   ; INTEGER :: NBLCC   !?
CHARACTER*16 CNMCC   ; INTEGER :: NBMCC   !?
CHARACTER*16 CNHCC   ; INTEGER :: NBHCC   !?
CHARACTER*16 CNLGWS  ; INTEGER :: NBLGWS  !?
CHARACTER*16 CNMGWS  ; INTEGER :: NBMGWS  !?
CHARACTER*16 CNGWD   ; INTEGER :: NBGWD   !?
CHARACTER*16 CNMX2T  ; INTEGER :: NBMX2T  !?
CHARACTER*16 CNMN2T  ; INTEGER :: NBMN2T  !?
CHARACTER*16 CNRO    ; INTEGER :: NBRO    !?
CHARACTER*16 CNALB   ; INTEGER :: NBALB   !?
CHARACTER*16 CNIEWSS ; INTEGER :: NBIEWSS !?
CHARACTER*16 CNINSSS ; INTEGER :: NBINSSS !?
CHARACTER*16 CNISSHF ; INTEGER :: NBISSHF !?
CHARACTER*16 CNIE    ; INTEGER :: NBIE    !?
CHARACTER*16 CNCSF   ; INTEGER :: NBCSF   !?
CHARACTER*16 CNLSF   ; INTEGER :: NBLSF   !?
CHARACTER*16 CNZ0F   ; INTEGER :: NBZ0F   !?
CHARACTER*16 CNLZ0H  ; INTEGER :: NBLZ0H  !?
CHARACTER*16 CNTCW   ; INTEGER :: NBTCW   !?
CHARACTER*16 CNTCWV  ; INTEGER :: NBTCWV  !?
CHARACTER*16 CNSSRD  ; INTEGER :: NBSSRD  !?
CHARACTER*16 CNSTRD  ; INTEGER :: NBSTRD  !?
CHARACTER*16 CNTCO3  ; INTEGER :: NBTCO3  !?
CHARACTER*16 CNSUND  ; INTEGER :: NBSUND  !?
CHARACTER*16 CNCHAR  ; INTEGER :: NBCHAR  !?
CHARACTER*16 CNBLH   ; INTEGER :: NBBLH   !?
CHARACTER*16 CNBV    ; INTEGER :: NBBV    !?
CHARACTER*16 CNPVX2(JPOSVX2) ; INTEGER :: NBVX2(JPOSVX2) ! Extra surface fields
CHARACTER*16 CNPFSU(JPOSFSU) ; INTEGER :: NBFSU(JPOSFSU) ! Free surface fields
CHARACTER*16 CNCVL   ; INTEGER :: NBCVL   !Low vegetation cover
CHARACTER*16 CNCVH   ; INTEGER :: NBCVH   !High vegetation cover
CHARACTER*16 CNTVL   ; INTEGER :: NBTVL   !Low vegetation type
CHARACTER*16 CNTVH   ; INTEGER :: NBTVH   !High vegetation type
CHARACTER*16 CNCI    ; INTEGER :: NBCI    !Sea ice cover
CHARACTER*16 CNASN   ; INTEGER :: NBASN   !Snow albedo
CHARACTER*16 CNRSN   ; INTEGER :: NBRSN   !Snow density
CHARACTER*16 CNSST   ; INTEGER :: NBSST   !Sea surface temperature
CHARACTER*16 CNISTL1 ; INTEGER :: NBISTL1 !Ice surface temperature - layer 1
CHARACTER*16 CNISTL2 ; INTEGER :: NBISTL2 !Ice surface temperature - layer 2
CHARACTER*16 CNISTL3 ; INTEGER :: NBISTL3 !Ice surface temperature - layer 3
CHARACTER*16 CNISTL4 ; INTEGER :: NBISTL4 !Ice surface temperature - layer 4
CHARACTER*16 CNTSRC  ; INTEGER :: NBTSRC  !Top solar radiation clear sky
CHARACTER*16 CNTTRC  ; INTEGER :: NBTTRC  !Top thermal radiation clear sky
CHARACTER*16 CNSSRC  ; INTEGER :: NBSSRC  !Surface solar radiation clear sky
CHARACTER*16 CNSTRC  ; INTEGER :: NBSTRC  !Surface thermal radiation clear sky
CHARACTER*16 CNES    ; INTEGER :: NBES    !Evaporation of snow
CHARACTER*16 CNSMLT  ; INTEGER :: NBSMLT  !Snow melt
CHARACTER*16 CNLSPF  ; INTEGER :: NBLSPF  !large scale precipitation fraction
CHARACTER*16 CN10FG  ; INTEGER :: NB10FG  !Wind gust at 10 m (max since previous pp)


!     Surface Cumulated fluxes :

CHARACTER*16 CNAMCDS(JPOSCFU)
CHARACTER*(16*JPOSCFU) C1NAMC
INTEGER_M :: NBITCDS(JPOSCFU), MNAMCDS(JPOSCFU)

CHARACTER*16 CNCLSP  ; INTEGER :: NBCLSP  !Large Scale Precipitation
CHARACTER*16 CNCCP   ; INTEGER :: NBCCP   !Convective precipitation
CHARACTER*16 CNCLSS  ; INTEGER :: NBCLSS  !Large Scale Snow fall
CHARACTER*16 CNCCSF  ; INTEGER :: NBCCSF  !Convective Snow Fall
CHARACTER*16 CNCUSS  ; INTEGER :: NBCUSS  !U-stress
CHARACTER*16 CNCVSS  ; INTEGER :: NBCVSS  !V-stress
CHARACTER*16 CNCSSH  ; INTEGER :: NBCSSH  !Surface Sensible Heat Flux
CHARACTER*16 CNCSLH  ; INTEGER :: NBCSLH  !Surface Latent Heat Flux
CHARACTER*16 CNCTSP  ; INTEGER :: NBCTSP  !Tendency of Surface pressure
CHARACTER*16 CNCTCC  ; INTEGER :: NBCTCC  !Total Cloud cover
CHARACTER*16 CNCBLD  ; INTEGER :: NBCBLD  !Boundary Layer Dissipation
CHARACTER*16 CNCSMR  ; INTEGER :: NBCSMR  !Surface downward moon radiation
CHARACTER*16 CNCSSR  ; INTEGER :: NBCSSR  !Surface solar radiation
CHARACTER*16 CNCSTR  ; INTEGER :: NBCSTR  !Surface Thermal radiation
CHARACTER*16 CNCTSR  ; INTEGER :: NBCTSR  !Top Solar radiation
CHARACTER*16 CNCTTR  ; INTEGER :: NBCTTR  !Top Thermal radiation
CHARACTER*16 CNCCCC  ; INTEGER :: NBCCCC  !Convective Cloud Cover
CHARACTER*16 CNCHCC  ; INTEGER :: NBCHCC  !High Cloud Cover
CHARACTER*16 CNCMCC  ; INTEGER :: NBCMCC  !Medium Cloud ;over
CHARACTER*16 CNCLCC  ; INTEGER :: NBCLCC  !Low Cloud Cover
CHARACTER*16 CNCUGW  ; INTEGER :: NBCUGW  !U-Gravity-Wave Stress
CHARACTER*16 CNCVGW  ; INTEGER :: NBCVGW  !V-Gravity-Wave Stress
CHARACTER*16 CNCE    ; INTEGER :: NBCE    !Water Evaporation
CHARACTER*16 CNCS    ; INTEGER :: NBCS    !Snow Sublimation
CHARACTER*16 CNCLHE  ; INTEGER :: NBCLHE  !Latent Heat Evaporation
CHARACTER*16 CNCLHS  ; INTEGER :: NBCLHS  !Latent Heat Sublimation
CHARACTER*16 CNCC    ; INTEGER :: NBCC    !Cloudiness
CHARACTER*16 CNCWS   ; INTEGER :: NBCWS   !Soil Moisture
CHARACTER*16 CNCSNS  ; INTEGER :: NBCSNS  !Snow mass
CHARACTER*16 CNCQTO  ; INTEGER :: NBCQTO  !Total precipitable water
CHARACTER*16 CNCTO3  ; INTEGER :: NBCTO3  !Total Ozone
CHARACTER*16 CNCTME  ; INTEGER :: NBCTME  !Top mesospheric enthalpy
CHARACTER*16 CNCICE  ; INTEGER :: NBCICE  !Solid specific moisture
CHARACTER*16 CNCLI   ; INTEGER :: NBCLI   !Liquid specific moisture
CHARACTER*16 CNCCVU  ; INTEGER :: NBCCVU  !Contribution of Convection to U
CHARACTER*16 CNCCVV  ; INTEGER :: NBCCVV  !Contribution of Convection to V
CHARACTER*16 CNCCVQ  ; INTEGER :: NBCCVQ  !Contribution of Convection to Q
CHARACTER*16 CNCCVS  ; INTEGER :: NBCCVS  !Contribution of Convection to Cp.T
CHARACTER*16 CNCTUQ  ; INTEGER :: NBCTUQ  !Contribution of Turbulence to Q
CHARACTER*16 CNCTUS  ; INTEGER :: NBCTUS  !Contribution of Turbulence to Cp.T
CHARACTER*16 CNCSOC  ; INTEGER :: NBCSOC  !Surface clear sky shortwave radiative flux
CHARACTER*16 CNCTSOC ; INTEGER :: NBCTSOC !Top clear sky shortwave radiative flux
CHARACTER*16 CNCTHC  ; INTEGER :: NBCTHC  !Surface clear sky longwave radiative flux
CHARACTER*16 CNCTTHC ; INTEGER :: NBCTTHC !Top clear sky longwave radiative flux
CHARACTER*16 CNCSOP  ; INTEGER :: NBCSOP  !SURFACE PARALLEL SOLAR FLUX
CHARACTER*16 CNCTOP  ; INTEGER :: NBCTOP  !TOP PARALLEL SOLAR FLUX
CHARACTER*16 CNCSOD  ; INTEGER :: NBCSOD  !SURFACE DOWN SOLAR FLUX
CHARACTER*16 CNCTHD  ; INTEGER :: NBCTHD  !SURFACE DOWN THERMIC FLUX
CHARACTER*16 CNCFON  ; INTEGER :: NBCFON  !FLUX DE FONTE DE LA NEIGE
CHARACTER*16 CNCCHS  ; INTEGER :: NBCCHS  !FLUX DE CHALEUR DANS LE SOL
CHARACTER*16 CNCEAS  ; INTEGER :: NBCEAS  !FLUX D'EAU DANS LE SOL
CHARACTER*16 CNCSRU  ; INTEGER :: NBCSRU  !RUISELLEMENT DU RESERVOIR SUPERFICIEL
CHARACTER*16 CNCDRU  ; INTEGER :: NBCDRU  !RUISELLEMENT DU RESERVOIR PROFOND
CHARACTER*16 CNCIRU  ; INTEGER :: NBCIRU  !RUISELLEMENT DU RESERVOIR D'INTERCEPTION
CHARACTER*16 CNCETP  ; INTEGER :: NBCETP  !FLUX D'EVAPOTRANSPIRATION
CHARACTER*16 CNCTP   ; INTEGER :: NBCTP   !FLUX DE TRANSPIRATION
CHARACTER*16 CNCCAPE ; INTEGER :: NBCCAPE !CAPE out of the model
CHARACTER*16 CNCMOCO ; INTEGER :: NBCMOCO !MOCON out of the model



!     Surface Instantaneous fluxes :

CHARACTER*16 CNAMXDS(JPOSXFU)
CHARACTER*(16*JPOSXFU) C1NAMX
INTEGER_M :: NBITXDS(JPOSXFU), MNAMXDS(JPOSXFU)

CHARACTER*16 CNXTCC  ; INTEGER :: NBXTCC  !Total Cloud cover
CHARACTER*16 CNX10U  ; INTEGER :: NBX10U  !10 meters U
CHARACTER*16 CNX10V  ; INTEGER :: NBX10V  !10 meters V
CHARACTER*16 CNX10FF ; INTEGER :: NBX10FF !10 meters wind
CHARACTER*16 CNX2T   ; INTEGER :: NBX2T   !2 meters Temerature
CHARACTER*16 CNX2SH  ; INTEGER :: NBX2SH  !2 meters Specific Humidity
CHARACTER*16 CNX2RH  ; INTEGER :: NBX2RH  !2 meters Relative Humidity
CHARACTER*16 CNXCCC  ; INTEGER :: NBXCCC  !Convective Cloud Cover
CHARACTER*16 CNXHCC  ; INTEGER :: NBXHCC  !High Cloud Cover
CHARACTER*16 CNXMCC  ; INTEGER :: NBXMCC  !Medium Cloud ;over
CHARACTER*16 CNXLCC  ; INTEGER :: NBXLCC  !Low Cloud Cover
CHARACTER*16 CNXX2T  ; INTEGER :: NBXX2T  !Maximum Temperature at 2 meters since previous post-processing
CHARACTER*16 CNXN2T  ; INTEGER :: NBXN2T  !Minimum Temperature at 2 meters since previous post-processing
CHARACTER*16 CNXC    ; INTEGER :: NBXC    !Cloudiness
CHARACTER*16 CNXCVU  ; INTEGER :: NBXCVU  !Contribution of Convection to U
CHARACTER*16 CNXCVV  ; INTEGER :: NBXCVV  !Contribution of Convection to V
CHARACTER*16 CNXCVQ  ; INTEGER :: NBXCVQ  !Contribution of Convection to Q
CHARACTER*16 CNXCVS  ; INTEGER :: NBXCVS  !Contribution of Convection to Cp.T
CHARACTER*16 CNXTUU  ; INTEGER :: NBXTUU  !Contribution of Turbulence to U
CHARACTER*16 CNXTUV  ; INTEGER :: NBXTUV  !Contribution of Turbulence to V
CHARACTER*16 CNXTUQ  ; INTEGER :: NBXTUQ  !Contribution of Turbulence to Q
CHARACTER*16 CNXTUS  ; INTEGER :: NBXTUS  !Contribution of Turbulence to Cp.T
CHARACTER*16 CNXGDU  ; INTEGER :: NBXGDU  !Contribution of Gravity Wave drag to U
CHARACTER*16 CNXGDV  ; INTEGER :: NBXGDV  !Contribution of Gravity Wave drag to V
CHARACTER*16 CNXLSP  ; INTEGER :: NBXLSP  !Large Scale Precipitation
CHARACTER*16 CNXCP   ; INTEGER :: NBXCP   !Convective precipitation
CHARACTER*16 CNXLSS  ; INTEGER :: NBXLSS  !Large Scale Snow fall
CHARACTER*16 CNXCSF  ; INTEGER :: NBXCSF  !Convective Snow Fall
CHARACTER*16 CNXSSR  ; INTEGER :: NBXSSR  !Surface solar radiation
CHARACTER*16 CNXSTR  ; INTEGER :: NBXSTR  !Surface Thermal radiation
CHARACTER*16 CNXTSR  ; INTEGER :: NBXTSR  !Top Solar radiation
CHARACTER*16 CNXTTR  ; INTEGER :: NBXTTR  !Top Thermal radiation
CHARACTER*16 CNXCAPE ; INTEGER :: NBXCAPE !CAPE out of the model
CHARACTER*16 CNXMOCO ; INTEGER :: NBXMOCO !MOCON out of the model
CHARACTER*16 CNXPBLG ; INTEGER :: NBXPBLG !Height (as a geopotential) of the PBL out of the model
CHARACTER*16 CNXGUST ; INTEGER :: NBXGUST !Gusts out of the model
CHARACTER*16 CNXUGST ; INTEGER :: NBXUGST !U-momentum of gusts out of the model
CHARACTER*16 CNXVGST ; INTEGER :: NBXVGST !V-momentum of gusts out of the model

!     ------------------------------------------------------------------
END MODULE YOMAFN
