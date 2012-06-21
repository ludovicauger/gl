      MODULE PTRGPD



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
! VFASQ   - apparent surface spec. humidity (not climatological) (ECMWF)
! VFLZ0H  - logarithm of roughness length for heat               (ECMWF)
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

! VNTOP   - index of convective cloud top           (ECMWF)
! VNBAS   - index of convective cloud base          (ECMWF)
! VNACPR  - averaged convective precipitaion rate   (ECMWF)
! VNNEBH  - convective cloudiness                   (DMN)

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

!     REAL VFZ0F  (NPROMA)
!     REAL VFALBF (NPROMA)
!     REAL VFEMISF(NPROMA)
!     REAL VFGETRL(NPROMA)
!     REAL VFITM  (NPROMA)
!     REAL VFVEG  (NPROMA)
!     REAL VFVRLAN(NPROMA)
!     REAL VFVRLDI(NPROMA)
!     REAL VFSIG  (NPROMA)
!     REAL VFASQ  (NPROMA)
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

!     REAL VNTOP  (NPROMA)
!     REAL VNBAS  (NPROMA)
!     REAL VNACPR (NPROMA)
!     REAL VNNEBH (NPROMA,NVCLIN)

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

!     REAL VREMTD (NPROMA,0:NFLEV)
!     REAL VREMTU (NPROMA,0:NFLEV)
!     REAL VRTRSW (NPROMA,0:NFLEV)
!     REAL VRCLFR (NPROMA,0:NFLEV)
!     REAL VRCLLW (NPROMA,0:NFLEV)
!     REAL VRCLIW (NPROMA,0:NFLEV)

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

      INTEGER MGPD 
      INTEGER MVARSF 
      INTEGER MVCLIP 
      INTEGER MVCLIV 
      INTEGER MVCLIN 
      INTEGER MVCLIA 
      INTEGER MVCLIG 
      INTEGER MVCLIU 
      INTEGER MVRADF 
      INTEGER MVEXTRA 
      INTEGER MVEXTR2 
      INTEGER MVFZ0F 
      INTEGER MVFZ0RLF 
      INTEGER MVFALBF 
      INTEGER MVFALBSF 
      INTEGER MVFCONT 
      INTEGER MVFEMISF 
      INTEGER MVFGETRL 
      INTEGER MVFITM 
      INTEGER MVFSST 
      INTEGER MVFVEG 
      INTEGER MVFVRLAN 
      INTEGER MVFVRLDI 
      INTEGER MVFSIG 
      INTEGER MVFASQ 
      INTEGER MVFLZ0H 
      INTEGER MVVIVEG 
      INTEGER MVVRSMIN 
      INTEGER MVVARG 
      INTEGER MVVSAB 
      INTEGER MVVD2 
      INTEGER MVVLAI 
      INTEGER MVVHV 
      INTEGER MVVZ0H 
      INTEGER MVPTPC 
      INTEGER MVPWPC 
      INTEGER MVNTOP 
      INTEGER MVNBAS 
      INTEGER MVNACPR 
      INTEGER MVNNEBH 
      INTEGER MVAESEA 
      INTEGER MVAELAN 
      INTEGER MVAEURB 
      INTEGER MVAEDES 
      INTEGER MVGICFR 
      INTEGER MVGSOUP 
      INTEGER MVGIRUP 
      INTEGER MVGCHSS 
      INTEGER MVGEVAP 
      INTEGER MVGTAUX 
      INTEGER MVGTAUY 
      INTEGER MVUST 
      INTEGER MVUSM 
      INTEGER MVURM 
      INTEGER MVUSD 
      INTEGER MVREMTD 
      INTEGER MVREMTU 
      INTEGER MVRTRSW 
      INTEGER MVRCLFR 
      INTEGER MVRCLLW 
      INTEGER MVRCLIW 
      INTEGER MVDIAG 
      INTEGER MVDLSP 
      INTEGER MVDCP 
      INTEGER MVDSF 
      INTEGER MVDBLD 
      INTEGER MVDSSHF 
      INTEGER MVDSLHF 
      INTEGER MVDMSL 
      INTEGER MVDTCC 
      INTEGER MVD10U 
      INTEGER MVD10V 
      INTEGER MVD2T 
      INTEGER MVD2D 
      INTEGER MVDSSR 
      INTEGER MVDSTR 
      INTEGER MVDTSR 
      INTEGER MVDTTR 
      INTEGER MVDEWSS 
      INTEGER MVDNSSS 
      INTEGER MVDE 
      INTEGER MVDCCC 
      INTEGER MVDLCC 
      INTEGER MVDMCC 
      INTEGER MVDHCC 
      INTEGER MVDLGWS 
      INTEGER MVDMGWS 
      INTEGER MVDGWD 
      INTEGER MVDMX2T 
      INTEGER MVDMN2T 
      INTEGER MVDRO 
      INTEGER MVDALB 
      INTEGER MVDIEWSS 
      INTEGER MVDINSSS 
      INTEGER MVDISSHF 
      INTEGER MVDIE 
      INTEGER MVDCSF 
      INTEGER MVDLSSF 
      INTEGER MVDZ0F 
      INTEGER MVDLZ0H 
      INTEGER MVDTCW 
      INTEGER MVDTCWV 
      INTEGER MVDTCO3 
      INTEGER MVDSSRD 
      INTEGER MVDSTRD 
      INTEGER MVCLIX 
      INTEGER MVXTSC 
      INTEGER MVXWSC 
      INTEGER MVXSNO 
      INTEGER MVXPWS 
      INTEGER MVXPWP 
      INTEGER MVXORO 
      INTEGER MVXTPC 
      INTEGER MVXWPC 
      INTEGER MVXSAB
      INTEGER MVXD2
      END MODULE PTRGPD
