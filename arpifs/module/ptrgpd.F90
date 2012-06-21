MODULE PTRGPD




#include "tsmbkind.h"

IMPLICIT NONE

SAVE


!*    Grid point array for one timelevel physics fields


! GPD    : generic for one timelevel physics fields

! VARSF  : generic for climatological/geographical parametersr
! VCLIP  : generic for deep soil parameters
! VCLIV  : generic for vegetation parameters (DMN)
! VCLIN  : generic for cloudiness predictors
! VCLIA  : generic for aerosol parameters
! VCLIG  : generic for ice-coupler parameters
! VCLIU  : generic for nudging
! VRADF  : generic for radiation fields (ECMWF)
! VEXTRA : generic for extra 3-d fields
! VEXTR2 : generic for extra 2-d fields
! VDIAG  : generic for (ECMWF) diagnostic fields
! VCLIX  : generic for auxilary climatological parameters
! VO3ABC : generic for A,B and C (Climatological ozone profiles)

!  GPD --I--VARSF---I--VFZOF
!        I          I--VF...
!        I
!        I--VCLIP---I--VPTPC
!        I          I--VP...
!        I
!        I--VCLIV---I--VVIVEG
!        I          I--VV...
!        I
!        I--VCLIN---I--VNTOP
!        I          I--VN...
!        I
!        I--VCLIA---I--VAESEA
!        I          I--VA...
!        I
!        I--VCLIG---I--VGICFR
!        I          I--VG...
!        I
!        I--VCLIU---I--VUST
!        I          I--VU...
!        I
!        I--VRADF---I--VREMTD
!        I          I--VR...
!        I
!        I--VEXTRA
!        I
!        I
!        I--VEXTR2
!        I
!        I
!        I--VDIAG---I--VDLSP
!        I          I--VD...
!        I
!        I
!        I--VCLIX---I--VXTSC
!        I          I--VX...

! VFZ0F   - gravity * surface roughness length
! VFALBF  - surface shortwave albedo
! VFEMISF - surface longwave emmisivity
! VFGETRL - standard deviation of orography
! VFITM   - land-sea mask
! VFVEG   - vegetation cover
! VFVRLAN - anisotropy of the sub-grid scale orography
! VFVRLDI - angle of the direction of orography with the x axis
! VFSIG   - characteristic orographic slope                      (ECMWF)
! VFLZ0H  - logarithm of roughness length for heat               (ECMWF)
! VFCVL   - low vegetation cover                                 (ECMWF) 
! VFCVH   - high vegetation cover                                (ECMWF)
! VFTVL   - low vegetation type                                  (ECMWF)
! VFTVH   - high vegetation cover                                (ECMWF)
! VFCI    - sea ice fraction                                     (ECMWF)
! VFSST   - (open) sea surface temperature                       (ECMWF)
! VFZ0RLF - gravity * vegetation roughness length                 (DMN)
! VFALBSF - soil shortwave albedo                                (DMN)
! VFCONT  - fraction of land                                    (DMN)
! VFSST   - sea (or sea-ice) surface temperature                (DMN)

! VPTPC   - climatological layer temperature        (DMN)
! VPWPC   - climatological layer moisture           (DMN)

! VVIVEG  - type of vegetation                      (DMN)
! VVRSMIN - stomatal minimum resistance             (DMN)
! VVARG   - silt percentage within soil             (DMN)
! VVSAB   - percentage of sand within the soil      (DMN)
! VVD2    - soil depth                              (DMN)
! VVLAI   - leaf area index                         (DMN)
! VVHV    - resistance to evapotranspiration        (DMN)
! VVZ0H   - gravity * roughness length for heat     (DMN)
! VVALS   - albedo of bare ground                   (DMN)
! VVALV   - albedo of vegetation                    (DMN)

! VNTOP   - index of convective cloud top           (ECMWF)
! VNBAS   - index of convective cloud base          (ECMWF)
! VNACPR  - averaged convective precipitaion rate   (ECMWF)
! VNTCCH  - convective cloudiness                   (DMN)
! VNSCCH  - convective cloudiness top               (DMN)
! VNBCCH  - convective cloudiness bottom            (DMN)
! VNPBLH  - PBL height                              (DMN)

! VAESEA  - aerosol : sea                           (DMN)
! VAELAN  - aerosol : land                          (DMN)
! VAEURB  - aerosol : urban                         (DMN)
! VAEDES  - aerosol : desert                        (DMN)

! VGICFR  - sea-ice fraction                         (DMN)
! VGSOUP  - upward solar flux over sea-ice           (DMN)
! VGIRUP  - upward IR flux over sea-ice              (DMN)
! VGCHSS  - sensible heat over sea-ice               (DMN)
! VGEVAP  - evaporation over sea-ice                 (DMN)
! VGTAUX  - U-component of stress over sea-ice       (DMN)
! VGTAUY  - V-component of stress over sea-ice       (DMN)

! VUST    - Reference surface temperature for nudging (DMN)
! VUSM    - Reference surface moisture for nudging    (DMN)
! VURM    - Reference root zone moisture for nudging  (DMN)
! VUSD    - Reference snow depth for nudging          (DMN)

! VREMTD  - downword longwave emmisivity            (ECMWF)
! VREMTU  - upward longwave emmisivity              (ECMWF)
! VRTRSW  - net shortwave tranmissivity             (ECMWF)
! VREMTC  - clear-sky longwave emmisivity           (ECMWF)
! VRTRSC  - net clear-sky shortwave tranmissivity   (ECMWF)

! VDLSP   - large scale precipitation               (ECMWF)
! VDCP    - convective precipitation                (ECMWF)
! VDSF    - snow fall                               (ECMWF)
! VDBLD   - boundary layer dissipitaion             (ECMWF)
! VDSSHF  - surface sensible heat flux              (ECMWF)
! VDSLHF  - surface latent heat flux                (ECMWF)
! VDMSL   - mean sea level pressure                 (ECMWF)
! VDTCC   - total cloud cover                       (ECMWF)
! VD10U   - 10 metre u                              (ECMWF)
! VD10V   - 10 metre v                              (ECMWF)
! VD2T    - 2 metre temperature                     (ECMWF)
! VD2D    - 2 metre dewpoint temperature            (ECMWF)
! VDSSR   - surface solar radiation                 (ECMWF)
! VDSTR   - surface thermal radiation               (ECMWF)
! VDTSR   - top solar radiation                     (ECMWF)
! VDTTR   - top thermal radiation                   (ECMWF)
! VDEWSS  - U-sterss                                (ECMWF)
! VDNSSS  - V-stress                                (ECMWF)
! VDE     - evaporation                             (ECMWF)
! VDCCC   - convective cloud cover                  (ECMWF)
! VDLCC   - low cloud cover                         (ECMWF)
! VDMCC   - medium cloud cover                      (ECMWF)
! VDHCC   - high cloud cover                        (ECMWF)
! VDLGWS  - lat. comp. of gravity wave stress       (ECMWF)
! VDMGWS  - mer. comp. of gravity wave stress       (ECMWF)
! VDGWD   - gravity wave dissipation                (ECMWF)
! VDMX2T  - max temp. at 2 m since prev. p.p.       (ECMWF)
! VDMN2T  - min temp. at 2 m since prev. p.p.       (ECMWF)
! VDRO    - runoff                                  (ECMWF)
! VDALB   - surface shortwave albedo as seen by model (ECMWF)
! VDIEWSS - instantaneous U stress                  (ECMWF)
! VDINSSS - instantaneous V stress                  (ECMWF)
! VDISSHF - instantaneous sensible heat flux        (ECMWF)
! VDIE    - instantaneous evaporation               (ECMWF)
! VDCSF   - convective snow fall                    (ECMWF)
! VDLSSF  - large scale snow fall                   (ECMWF)
! VDZ0F   - gravity * surface roughness length      (ECMWF)
! VDLZ0H  - logarithm of roughness length for heat  (ECMWF)
! VDTCW   - total column water (all phases)         (ECMWF)
! VDTCWV  - total column water vapour               (ECMWF)
! VDTCO3  - total column ozone                      (ECMWF)
! VDSSRD  - surface solar radiation downward        (ECMWF)
! VDSTRD  - surface thermal radiation downward      (ECMWF)
! VDBLH   - boundary layer height                   (ECMWF)
! VDSUND  - sunshine duration                       (ECMWF)
! VDEWSSTL - U-stress for each tile                 (ECMWF)
! VDNSSSTL - V-stress for each tile                 (ECMWF)
! VDSSHFTL - surface sensible heat flux for each tile (ECMWF)
! VDETL   -  surface evaporation for each tile      (ECMWF)
! VDSKTTL - skin temperature for each tile          (ECMWF)
! VDTTRC  - top thermal radiation clear sky         (ECMWF)
! VDTSRC  - top solar radiation clear sky           (ECMWF)
! VDSTRC  - surface thermal radiation clear sky     (ECMWF)
! VDSSRC  - surface solar radiation clear sky       (ECMWF)
! VDES    - evaporation of snow                     (ECMWF)
! VDSMLT  - snow melt                               (ECMWF)
! VD10FG  - gust at 10 m level                      (ECMWF)
! VDLSPF  - large scale precipitation fraction      (ECMWF)

! VDSPAR  - surface downward PARadiation            (ECMWF)
! VDSUVB  - surface downward UV-B radiation         (ECMWF)
! VDCAPE  - CAPE                                    (ECMWF)

! VXTSC   - climatological surface temperature
! VXWSC   - climatological surface moisture
! VXSNO   - climatological snow cover
! VXPWS   - climatological surface max. prop. moisture
! VXPWP   - climatological deep soil max. prop. moisture
! VXORO   - climatological surface geopotential
! VXTPC   - climatological deep soil temperature    (ECMWF)
! VXWPC   - climatological deep soil moisture       (ECMWF)

!     REAL GPD    (NPROMA,NVPD)
!     REAL VARSF  (NPROMA,NVSF)
!     REAL VCLIP  (NPROMA,NVCLIP)
!     REAL VCLIV  (NPROMA,NVCLIV)
!     REAL VCLIN  (NPROMA,NVCLIN)
!     REAL VCLIA  (NPROMA,NVCLIA)
!     REAL VCLIU  (NPROMA,NVCLIU)
!     REAL VRADF  (NPROMA,NCRADF,NVRADF)
!     REAL VEXTRA (NPROMA,NCEXTR,NVEXTR)
!     REAL VEXTR2 (NPROMA,NVXTR2)
!     REAL VDIAG  (NPROMA,NVDIAG)
!     REAL VCLIX  (NPROMA,NVCLIX)
!     REAL VO3ABC (NPROMA,NVO3ABC)

!     REAL VFZ0F  (NPROMA)
!     REAL VFALBF (NPROMA)
!     REAL VFEMISF(NPROMA)
!     REAL VFGETRL(NPROMA)
!     REAL VFITM  (NPROMA)
!     REAL VFVEG  (NPROMA)
!     REAL VFVRLAN(NPROMA)
!     REAL VFVRLDI(NPROMA)
!     REAL VFSIG  (NPROMA)
!     REAL VFLZ0H (NPROMA)
!     REAL VFZ0RLF(NPROMA)
!     REAL VFALBSF(NPROMA)
!     REAL VFCONT (NPROMA)
!     REAL VFSST  (NPROMA)

!     REAL VPTPC  (NPROMA)
!     REAL VPWPC  (NPROMA)

!     REAL VVIVEG (NPROMA)
!     REAL VVRSMIN(NPROMA)
!     REAL VVARG  (NPROMA)
!     REAL VVSAB  (NPROMA)
!     REAL VVD2   (NPROMA)
!     REAL VVLAI  (NPROMA)
!     REAL VVHV   (NPROMA)
!     REAL VVZ0H  (NPROMA)
!     REAL VVALS  (NPROMA)
!     REAL VVALV  (NPROMA)

!     REAL VNTOP  (NPROMA)
!     REAL VNBAS  (NPROMA)
!     REAL VNACPR (NPROMA)
!     REAL VNTCCH (NPROMA)
!     REAL VNSCCH (NPROMA)
!     REAL VNBCCH (NPROMA)
!     REAL VNPBLH (NPROMA)

!     REAL VAESEA (NPROMA)
!     REAL VAELAN (NPROMA)
!     REAL VAEURB (NPROMA)
!     REAL VAEDES (NPROMA)

!     REAL VGICFR (NPROMA)
!     REAL VGSOUP (NPROMA)
!     REAL VGIRUP (NPROMA)
!     REAL VGCHSS (NPROMA)
!     REAL VGEVAP (NPROMA)
!     REAL VGTAUX (NPROMA)
!     REAL VGTAUY (NPROMA)

!     REAL VUST (NPROMA,NFNUDG)
!     REAL VUSM (NPROMA,NFNUDG)
!     REAL VURM (NPROMA,NFNUDG)
!     REAL VUSD (NPROMA,NFNUDG)

!     REAL VREMTD (NPROMA,0:NFLEVG)
!     REAL VREMTU (NPROMA,0:NFLEVG)
!     REAL VRTRSW (NPROMA,0:NFLEVG)
!     REAL VREMTC (NPROMA,0:NFLEVG)
!     REAL VRTRSC (NPROMA,0:NFLEVG)
!     REAL VRCLFR (NPROMA,0:NFLEVG)
!     REAL VRCLLW (NPROMA,0:NFLEVG)
!     REAL VRCLIW (NPROMA,0:NFLEVG)

!     REAL VDLSP  (NPROMA)
!     REAL VDCP   (NPROMA)
!     REAL VDSF   (NPROMA)
!     REAL VDBLD  (NPROMA)
!     REAL VDSSHF (NPROMA)
!     REAL VDSLHF (NPROMA)
!     REAL VDMSL  (NPROMA)
!     REAL VDTCC  (NPROMA)
!     REAL VD10U  (NPROMA)
!     REAL VD10V  (NPROMA)
!     REAL VD2T   (NPROMA)
!     REAL VD2D   (NPROMA)
!     REAL VDSSR  (NPROMA)
!     REAL VDSTR  (NPROMA)
!     REAL VDTSR  (NPROMA)
!     REAL VDTTR  (NPROMA)
!     REAL VDEWSS (NPROMA)
!     REAL VDNSSS (NPROMA)
!     REAL VDE    (NPROMA)
!     REAL VDCCC  (NPROMA)
!     REAL VDLCC  (NPROMA)
!     REAL VDMCC  (NPROMA)
!     REAL VDHCC  (NPROMA)
!     REAL VDLGWS (NPROMA)
!     REAL VDMGWS (NPROMA)
!     REAL VDGWD  (NPROMA)
!     REAL VDMX2T (NPROMA)
!     REAL VDMN2T (NPROMA)
!     REAL VDRO   (NPROMA)
!     REAL VDALB  (NPROMA)
!     REAL VDIEWSS(NPROMA)
!     REAL VDINSSS(NPROMA)
!     REAL VDISSHF(NPROMA)
!     REAL VDIE   (NPROMA)
!     REAL VDCSF  (NPROMA)
!     REAL VDLSSF (NPROMA)
!     REAL VDZ0F  (NPROMA)
!     REAL VDLZ0H (NPROMA)
!     REAL VDPWC  (NPROMA)
!     REAL VDSSRD (NPROMA)
!     REAL VDSTRD (NPROMA)
!     REAL VDTCO3 (NPROMA)

!     REAL VDSPAR (NPROMA)
!     REAL VDSUVB (NPROMA)
!     REAL VDCAPE (NPROMA)

!     REAL VXTSC  (NPROMA)
!     REAL VXWSC  (NPROMA)
!     REAL VXSNO  (NPROMA)
!     REAL VXPWS  (NPROMA)
!     REAL VXPWP  (NPROMA)
!     REAL VXORO  (NPROMA)
!     REAL VXTPC  (NPROMA)
!     REAL VXWPC  (NPROMA)
!     REAL VXSAB  (NPROMA)
!     REAL VXD2   (NPROMA)

INTEGER_M :: MGPD
INTEGER_M :: MVARSF
INTEGER_M :: MVCLIP
INTEGER_M :: MVCLIV
INTEGER_M :: MVCLIN
INTEGER_M :: MVCLIA
INTEGER_M :: MVCLIG
INTEGER_M :: MVCLIU
INTEGER_M :: MVRADF
INTEGER_M :: MVEXTRA
INTEGER_M :: MVEXTR2
INTEGER_M :: MVFZ0F
INTEGER_M :: MVFZ0RLF
INTEGER_M :: MVFALBF
INTEGER_M :: MVFALBSF
INTEGER_M :: MVFCONT
INTEGER_M :: MVFEMISF
INTEGER_M :: MVFGETRL
INTEGER_M :: MVFITM
INTEGER_M :: MVFSST
INTEGER_M :: MVFVEG
INTEGER_M :: MVFVRLAN
INTEGER_M :: MVFVRLDI
INTEGER_M :: MVFSIG
INTEGER_M :: MVFLZ0H
INTEGER_M :: MVFCVL
INTEGER_M :: MVFCVH
INTEGER_M :: MVFTVL
INTEGER_M :: MVFTVH
INTEGER_M :: MVFCI
INTEGER_M :: MVVIVEG
INTEGER_M :: MVVRSMIN
INTEGER_M :: MVVARG
INTEGER_M :: MVVSAB
INTEGER_M :: MVVD2
INTEGER_M :: MVVLAI
INTEGER_M :: MVVHV
INTEGER_M :: MVVZ0H
INTEGER_M :: MVVALS
INTEGER_M :: MVVALV
INTEGER_M :: MVPTPC
INTEGER_M :: MVPWPC
INTEGER_M :: MVNTOP
INTEGER_M :: MVNBAS
INTEGER_M :: MVNACPR
INTEGER_M :: MVTCCH
INTEGER_M :: MVSCCH
INTEGER_M :: MVBCCH
INTEGER_M :: MVPBLH
INTEGER_M :: MVAESEA
INTEGER_M :: MVAELAN
INTEGER_M :: MVAEURB
INTEGER_M :: MVAEDES
INTEGER_M :: MVGICFR
INTEGER_M :: MVGSOUP
INTEGER_M :: MVGIRUP
INTEGER_M :: MVGCHSS
INTEGER_M :: MVGEVAP
INTEGER_M :: MVGTAUX
INTEGER_M :: MVGTAUY
INTEGER_M :: MVUST
INTEGER_M :: MVUSM
INTEGER_M :: MVURM
INTEGER_M :: MVUSD
INTEGER_M :: MVREMTD
INTEGER_M :: MVREMTU
INTEGER_M :: MVRTRSW
INTEGER_M :: MVREMTC
INTEGER_M :: MVRTRSC
INTEGER_M :: MVRCLFR
INTEGER_M :: MVRCLLW
INTEGER_M :: MVRCLIW
INTEGER_M :: MVDIAG
INTEGER_M :: MVDLSP
INTEGER_M :: MVDCP
INTEGER_M :: MVDSF
INTEGER_M :: MVDBLD
INTEGER_M :: MVDSSHF
INTEGER_M :: MVDSLHF
INTEGER_M :: MVDMSL
INTEGER_M :: MVDTCC
INTEGER_M :: MVD10U
INTEGER_M :: MVD10V
INTEGER_M :: MVD2T
INTEGER_M :: MVD2D
INTEGER_M :: MVDSSR
INTEGER_M :: MVDSTR
INTEGER_M :: MVDTSR
INTEGER_M :: MVDTTR
INTEGER_M :: MVDEWSS
INTEGER_M :: MVDNSSS
INTEGER_M :: MVDE
INTEGER_M :: MVDCCC
INTEGER_M :: MVDLCC
INTEGER_M :: MVDMCC
INTEGER_M :: MVDHCC
INTEGER_M :: MVDLGWS
INTEGER_M :: MVDMGWS
INTEGER_M :: MVDGWD
INTEGER_M :: MVDMX2T
INTEGER_M :: MVDMN2T
INTEGER_M :: MVDRO
INTEGER_M :: MVDALB
INTEGER_M :: MVDIEWSS
INTEGER_M :: MVDINSSS
INTEGER_M :: MVDISSHF
INTEGER_M :: MVDIE
INTEGER_M :: MVDCSF
INTEGER_M :: MVDLSSF
INTEGER_M :: MVDZ0F
INTEGER_M :: MVDLZ0H
INTEGER_M :: MVDTCW
INTEGER_M :: MVDTCWV
INTEGER_M :: MVDTCO3
INTEGER_M :: MVDSSRD
INTEGER_M :: MVDSTRD
INTEGER_M :: MVDBLH
INTEGER_M :: MVDSUND
INTEGER_M :: MVDSPAR
INTEGER_M :: MVDSUVB
INTEGER_M :: MVDCAPE
INTEGER_M :: MVDEWSSTL
INTEGER_M :: MVDNSSSTL
INTEGER_M :: MVDSSHFTL
INTEGER_M :: MVDETL
INTEGER_M :: MVDSKTTL
INTEGER_M :: MVDTTRC
INTEGER_M :: MVDTSRC
INTEGER_M :: MVDSTRC
INTEGER_M :: MVDSSRC
INTEGER_M :: MVDES  
INTEGER_M :: MVDSMLT
INTEGER_M :: MVD10FG
INTEGER_M :: MVDLSPF
INTEGER_M :: MVCLIX
INTEGER_M :: MVO3ABC
INTEGER_M :: MVO3A
INTEGER_M :: MVO3B
INTEGER_M :: MVO3C
INTEGER_M :: MVXTSC
INTEGER_M :: MVXWSC
INTEGER_M :: MVXSNO
INTEGER_M :: MVXPWS
INTEGER_M :: MVXPWP
INTEGER_M :: MVXORO
INTEGER_M :: MVXTPC
INTEGER_M :: MVXWPC
INTEGER_M :: MVTEND
INTEGER_M :: MVXSAB
INTEGER_M :: MVXD2
INTEGER_M :: MVRRCV
INTEGER_M :: MVRRST
END MODULE PTRGPD
