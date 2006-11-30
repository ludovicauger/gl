MODULE PTRGPD

USE PARKIND1  ,ONLY : JPIM     ,JPRB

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
! VRMOON : generic for moon radiation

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
! VAESOO  - aerosol : soot                          (DMN)
! VAEDES  - aerosol : desert                        (DMN)
! VAENUD  - nudging (temporary)                     (DMN)
! VAESUL  - aerosol : sulfate                       (DMN)
! VAEVOL  - aerosol : volcano                       (DMN)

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

! VUTG    - Reference to GP temperature for nudging   (DMN)
! VUQG    - Reference to GP specific humidity for nudging(DMN)
! VUUG    - Reference to U-wind for nudging           (DMN)
! VUVG    - Reference to V-wind for nudging           (DMN)
! VUPG    - Reference to surface pressure for nudging (DMN)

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
! VDTCLW  - total column liquid water               (ECMWF)
! VDTCIW  - total column ice water                  (ECMWF)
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
!     REAL VRMOON (NPROMA)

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
!     REAL VAESOO (NPROMA)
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
!     REAL VXLSM  (NPROMA)
!     REAL VXIVEG (NPROMA)

INTEGER(KIND=JPIM) :: MGPD
INTEGER(KIND=JPIM) :: MVARSF
INTEGER(KIND=JPIM) :: MVCLIP
INTEGER(KIND=JPIM) :: MVCLIV
INTEGER(KIND=JPIM) :: MVCLIN
INTEGER(KIND=JPIM) :: MVCLIA
INTEGER(KIND=JPIM) :: MVCLIG
INTEGER(KIND=JPIM) :: MVCLIU
INTEGER(KIND=JPIM) :: MVRADF
INTEGER(KIND=JPIM) :: MVEXTRA
INTEGER(KIND=JPIM) :: MVEXTR2
INTEGER(KIND=JPIM) :: MVFZ0F
INTEGER(KIND=JPIM) :: MVFZ0RLF
INTEGER(KIND=JPIM) :: MVFALBF
INTEGER(KIND=JPIM) :: MVFALBSF
INTEGER(KIND=JPIM) :: MVFCONT
INTEGER(KIND=JPIM) :: MVFEMISF
INTEGER(KIND=JPIM) :: MVFGETRL
INTEGER(KIND=JPIM) :: MVFITM
INTEGER(KIND=JPIM) :: MVFSST
INTEGER(KIND=JPIM) :: MVFUCUR
INTEGER(KIND=JPIM) :: MVFVCUR
INTEGER(KIND=JPIM) :: MVFVEG
INTEGER(KIND=JPIM) :: MVFVRLAN
INTEGER(KIND=JPIM) :: MVFVRLDI
INTEGER(KIND=JPIM) :: MVFSIG
INTEGER(KIND=JPIM) :: MVFLZ0H
INTEGER(KIND=JPIM) :: MVFCVL
INTEGER(KIND=JPIM) :: MVFCVH
INTEGER(KIND=JPIM) :: MVFTVL
INTEGER(KIND=JPIM) :: MVFTVH
INTEGER(KIND=JPIM) :: MVFCI
INTEGER(KIND=JPIM) :: MVVIVEG
INTEGER(KIND=JPIM) :: MVVRSMIN
INTEGER(KIND=JPIM) :: MVVARG
INTEGER(KIND=JPIM) :: MVVSAB
INTEGER(KIND=JPIM) :: MVVD2
INTEGER(KIND=JPIM) :: MVVLAI
INTEGER(KIND=JPIM) :: MVVHV
INTEGER(KIND=JPIM) :: MVVZ0H
INTEGER(KIND=JPIM) :: MVVALS
INTEGER(KIND=JPIM) :: MVVALV
INTEGER(KIND=JPIM) :: MVPTPC
INTEGER(KIND=JPIM) :: MVPWPC
INTEGER(KIND=JPIM) :: MVNTOP
INTEGER(KIND=JPIM) :: MVNBAS
INTEGER(KIND=JPIM) :: MVNACPR
INTEGER(KIND=JPIM) :: MVTCCH
INTEGER(KIND=JPIM) :: MVSCCH
INTEGER(KIND=JPIM) :: MVBCCH
INTEGER(KIND=JPIM) :: MVPBLH
INTEGER(KIND=JPIM) :: MVAESEA
INTEGER(KIND=JPIM) :: MVAELAN
INTEGER(KIND=JPIM) :: MVAESOO
INTEGER(KIND=JPIM) :: MVAEDES
INTEGER(KIND=JPIM) :: MVAENUD
INTEGER(KIND=JPIM) :: MVAESUL
INTEGER(KIND=JPIM) :: MVAEVOL
INTEGER(KIND=JPIM) :: MVGICFR
INTEGER(KIND=JPIM) :: MVGSOUP
INTEGER(KIND=JPIM) :: MVGIRUP
INTEGER(KIND=JPIM) :: MVGCHSS
INTEGER(KIND=JPIM) :: MVGEVAP
INTEGER(KIND=JPIM) :: MVGTAUX
INTEGER(KIND=JPIM) :: MVGTAUY
INTEGER(KIND=JPIM) :: MVUST
INTEGER(KIND=JPIM) :: MVUSM
INTEGER(KIND=JPIM) :: MVURM
INTEGER(KIND=JPIM) :: MVUSD
INTEGER(KIND=JPIM) :: MVUTG
INTEGER(KIND=JPIM) :: MVUQG
INTEGER(KIND=JPIM) :: MVUUG
INTEGER(KIND=JPIM) :: MVUVG
INTEGER(KIND=JPIM) :: MVUPG
INTEGER(KIND=JPIM) :: MVREMTD
INTEGER(KIND=JPIM) :: MVREMTU
INTEGER(KIND=JPIM) :: MVRTRSW
INTEGER(KIND=JPIM) :: MVREMTC
INTEGER(KIND=JPIM) :: MVRTRSC
INTEGER(KIND=JPIM) :: MVRCLFR
INTEGER(KIND=JPIM) :: MVRCLLW
INTEGER(KIND=JPIM) :: MVRCLIW
INTEGER(KIND=JPIM) :: MVDIAG
INTEGER(KIND=JPIM) :: MVDLSP
INTEGER(KIND=JPIM) :: MVDCP
INTEGER(KIND=JPIM) :: MVDSF
INTEGER(KIND=JPIM) :: MVDBLD
INTEGER(KIND=JPIM) :: MVDSSHF
INTEGER(KIND=JPIM) :: MVDSLHF
INTEGER(KIND=JPIM) :: MVDMSL
INTEGER(KIND=JPIM) :: MVDTCC
INTEGER(KIND=JPIM) :: MVD10U
INTEGER(KIND=JPIM) :: MVD10V
INTEGER(KIND=JPIM) :: MVD2T
INTEGER(KIND=JPIM) :: MVD2D
INTEGER(KIND=JPIM) :: MVDSSR
INTEGER(KIND=JPIM) :: MVDSTR
INTEGER(KIND=JPIM) :: MVDTSR
INTEGER(KIND=JPIM) :: MVDTTR
INTEGER(KIND=JPIM) :: MVDEWSS
INTEGER(KIND=JPIM) :: MVDNSSS
INTEGER(KIND=JPIM) :: MVDE
INTEGER(KIND=JPIM) :: MVDCCC
INTEGER(KIND=JPIM) :: MVDLCC
INTEGER(KIND=JPIM) :: MVDMCC
INTEGER(KIND=JPIM) :: MVDHCC
INTEGER(KIND=JPIM) :: MVDLGWS
INTEGER(KIND=JPIM) :: MVDMGWS
INTEGER(KIND=JPIM) :: MVDGWD
INTEGER(KIND=JPIM) :: MVDMX2T
INTEGER(KIND=JPIM) :: MVDMN2T
INTEGER(KIND=JPIM) :: MVDRO
INTEGER(KIND=JPIM) :: MVDALB
INTEGER(KIND=JPIM) :: MVDIEWSS
INTEGER(KIND=JPIM) :: MVDINSSS
INTEGER(KIND=JPIM) :: MVDISSHF
INTEGER(KIND=JPIM) :: MVDIE
INTEGER(KIND=JPIM) :: MVDCSF
INTEGER(KIND=JPIM) :: MVDLSSF
INTEGER(KIND=JPIM) :: MVDZ0F
INTEGER(KIND=JPIM) :: MVDLZ0H
INTEGER(KIND=JPIM) :: MVDTCW
INTEGER(KIND=JPIM) :: MVDTCWV
INTEGER(KIND=JPIM) :: MVDTCLW
INTEGER(KIND=JPIM) :: MVDTCIW
INTEGER(KIND=JPIM) :: MVDTCO3
INTEGER(KIND=JPIM) :: MVDSSRD
INTEGER(KIND=JPIM) :: MVDSTRD
INTEGER(KIND=JPIM) :: MVDBLH
INTEGER(KIND=JPIM) :: MVDSUND
INTEGER(KIND=JPIM) :: MVDSPAR
INTEGER(KIND=JPIM) :: MVDSUVB
INTEGER(KIND=JPIM) :: MVDCAPE
INTEGER(KIND=JPIM) :: MVDEWSSTL
INTEGER(KIND=JPIM) :: MVDNSSSTL
INTEGER(KIND=JPIM) :: MVDSSHFTL
INTEGER(KIND=JPIM) :: MVDETL
INTEGER(KIND=JPIM) :: MVDSKTTL
INTEGER(KIND=JPIM) :: MVDTTRC
INTEGER(KIND=JPIM) :: MVDTSRC
INTEGER(KIND=JPIM) :: MVDSTRC
INTEGER(KIND=JPIM) :: MVDSSRC
INTEGER(KIND=JPIM) :: MVDES  
INTEGER(KIND=JPIM) :: MVDSMLT
INTEGER(KIND=JPIM) :: MVD10FG
INTEGER(KIND=JPIM) :: MVDLSPF
INTEGER(KIND=JPIM) :: MVCLIX
INTEGER(KIND=JPIM) :: MVO3ABC
INTEGER(KIND=JPIM) :: MVO3A
INTEGER(KIND=JPIM) :: MVO3B
INTEGER(KIND=JPIM) :: MVO3C
INTEGER(KIND=JPIM) :: MVRMOON
INTEGER(KIND=JPIM) :: MVXTSC
INTEGER(KIND=JPIM) :: MVXWSC
INTEGER(KIND=JPIM) :: MVXSNO
INTEGER(KIND=JPIM) :: MVXPWS
INTEGER(KIND=JPIM) :: MVXPWP
INTEGER(KIND=JPIM) :: MVXORO
INTEGER(KIND=JPIM) :: MVXTPC
INTEGER(KIND=JPIM) :: MVXWPC
INTEGER(KIND=JPIM) :: MVTEND
INTEGER(KIND=JPIM) :: MVXSAB
INTEGER(KIND=JPIM) :: MVXD2
INTEGER(KIND=JPIM) :: MVXLSM
INTEGER(KIND=JPIM) :: MVXIVEG
END MODULE PTRGPD
