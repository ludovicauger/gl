MODULE SURFACE_FIELDS_MIX

!     Purpose.
!     --------

!      SURFACE_FIELDS_MIX contains data structures and manipulation routines
!      for the surface (physics) fields in the IFS            

!      This module is a mix of declarations, type definitions and 
!       subroutines linked with surface fields. There are four parts:
!       1/ Declaration of dimensions (including some parameter variables).
!       2/ Definition of types.
!       3/ Declarations:
!          Declaration of variables SP_[group], YSP_[group]D, YSP_[group]
!           (prognostic surface fields).
!          Declaration of variables SD_[group], YSD_[group]D, YSD_[group]
!           (diagnostic surface fields).
!       4/ Some routines linked to the surface data flow:
!          * INI_SFLP3: Initialize 3-D surface field group
!          * SETUP_SFLP3: Setup 3-D surface field
!          * INI_SFLP2: Initialize 2-D surface field group
!          * SETUP_SFLP2: Setup 2-D surface field
!          * GPPOPER: Operations on prognostic surface fields
!          * GPOPER: Operations on ALL surface groups
!          * GPOPER_2: Operations on 2-D surface groups
!          * GPOPER_3: Operations on 3-D surface groups
!          * SURF_STORE: Store all surface fields
!          * SURF_RESTORE: Restore all surface fields
!          * ALLO_SURF: Allocate surface field arrays
!          * DEALLO_SURF: Deallocate surface field arrays

!     Author.
!     -------
!     Mats Hamrud(ECMWF)

!     Modifications.
!     --------------
!        Original : 2006-07-01
!        Modifications:
!        K. Yessad (25 Oct 2006): rephase ALARO0 contribution.
!        K. Yessad (26 Oct 2006): add missing comments.
!        G. Balsamo (14 Mar 2007): add soil type pointer (SOTY).
!        Jean Bidlot (June 2007):  named pointer for fields to wave model.
!        S. Serrar (17 Jul 2007) methane surface fields pointers
!        Y. Takaya (?? Nov 2008): add ocean mixed layer model fields
!        A. Alias  (07 Aug 2009) move field Nudging mask from group VCLIA to VARSF
!        JJMorcrette 20091201 Total and clear-sky direct SW radiation flux at surface 
!        H. Hersbach (04-Dec-2009): 10m-neutral wind and friction velocity,
!                                   introduce YDUPD, SETPERTOVAL in GPOPEN
!        S. Boussetta/G.Balsamo (May 2009): add high/low vegetation LAI pointer (LAIH/LAIL)
!        Y. Takaya/P. de Rosnay May 2010: SSS for SMOS
!        R. Forbes (01-Mar-2010): Added TCRW,TCSW diagnostics
!        JJMorcrette 20100212 PP of CBASE, 0DEGL and VISIH
!        T. Wilhelmsson (25 Mar 2010) add 6 hourly min/max fields
!        A. Alias  (07 Aug 2009) move field Nudging mask from group VCLIA to VARSF
!        Y. Bouteloup (20 Oct 2010) Surface forcing for 1D model : SFORC
!        Y. Bouteloup (04 Jan 2011) Surface flux for EDKF and 1D model surface forcing : SFLUX
!        K. Yessad (Aug 2010) add variables saying if fields are active.
!        G.Balsamo/S.Boussetta (Apr 2011): add land carbon dioxide fluxes
!        H. Hersbach (01 April 2011): auxiliary diagnostic radiation fields
!        P. Marguinaud (07 November 2012): Fix uninitialized component
!-------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMDIM    ,ONLY : NPROMA, NGPBLKS, NUNDEFLD
USE YOMLUN    ,ONLY : NULOUT, NULERR
USE YOMCT0    ,ONLY : LTWOTL
USE YOMDYN    ,ONLY : REPSP1
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
IMPLICIT NONE
SAVE

#include "abor1.intfb.h"
!     -------------------------------------------------------------------------

INTEGER(KIND=JPIM), PARAMETER :: JPMAXSFLDS=600 ! Max number of fields in individual group  !KPP
INTEGER(KIND=JPIM), PARAMETER :: JPMAXSTRAJ=100 ! Dimension of NSTRAJGRIB
INTEGER(KIND=JPIM) :: NSURF=0                   ! Number of surf var.
INTEGER(KIND=JPIM) :: NSURFL=0                  ! Number of surf flds (fields*levels)
INTEGER(KIND=JPIM) :: NDIMSURF=0                ! Total of surf var (includes timelevels etc)
INTEGER(KIND=JPIM) :: NDIMSURFL=0               ! Total dimension of all surface variables
INTEGER(KIND=JPIM) :: NPROGSURF=0               ! Number of prognostic surf var.
INTEGER(KIND=JPIM) :: NPROGSURFL=0              ! Number of prognostic surf flds (fields*levels)
INTEGER(KIND=JPIM) :: NOFFTRAJ                  ! Offset in surf trajectory
INTEGER(KIND=JPIM) :: NOFFTRAJ_CST              ! Offset in "constant" surf trajectory
INTEGER(KIND=JPIM) :: NPTRSURF                  ! Used by routine GPOPER
INTEGER(KIND=JPIM) :: NSTRAJGRIB(JPMAXSTRAJ)    ! Used in trajectory setup

REAL(KIND=JPRB),ALLOCATABLE   :: SURF_STORE_ARRAY(:,:,:) ! Backup array for surf (see routineSURF_STORE )
! General type defintions

! 2D surface field structure
TYPE TYPE_SURF_MTL_2D
INTEGER(KIND=JPIM) :: MP                   ! Basic field pointer
INTEGER(KIND=JPIM) :: MP0                  ! Field pointer timelevel  0 (prognostic fields)
INTEGER(KIND=JPIM) :: MP9                  ! Field pointer timelevel -1 (prognostic fields)
INTEGER(KIND=JPIM) :: MP1                  ! Field pointer timelevel +1 (prognostic fields)
INTEGER(KIND=JPIM) :: MP5                  ! Field pointer trajectory
INTEGER(KIND=JPIM) :: IGRBCODE             ! GRIB parameter code (default: -999)
CHARACTER(LEN=16)  :: CNAME = '                ' 
                                           ! ARPEGE field name   (default: all spaces)
REAL(KIND=JPRB)    :: REFVALI              ! Default value       (default: 0.0)
INTEGER(KIND=JPIM) :: NREQIN               ! -1 - initial value from default (default)
                                           ! +1 - initial value from reading file
                                           !  0 - no initial value
INTEGER(KIND=JPIM) :: ITRAJ                !  0 not in trajectory (default)
                                           !  1 in trajectory
                                           !  2 in "constant" trajectory
END TYPE TYPE_SURF_MTL_2D

! 3D surface field structure
TYPE TYPE_SURF_MTL_3D
  INTEGER(KIND=JPIM) :: MP   ! Basic field pointer
  INTEGER(KIND=JPIM) :: MP0  ! Field pointer timelevel  0 (prognostic fields)
  INTEGER(KIND=JPIM) :: MP9  ! Field pointer timelevel -1 (prognostic fields)
  INTEGER(KIND=JPIM) :: MP1  ! Field pointer timelevel +1 (prognostic fields)
  INTEGER(KIND=JPIM) :: MP5  ! Field pointer trajectory
  INTEGER(KIND=JPIM),POINTER :: IGRBCODE(:)  ! GRIB parameter code (default: -999)
  CHARACTER(LEN=16) ,POINTER :: CNAME(:)     ! ARPEGE field name   (default: all spaces)
  REAL(KIND=JPRB)   ,POINTER :: REFVALI(:)   ! Default value       (default: 0.0)
  INTEGER(KIND=JPIM),POINTER :: NREQIN(:)    ! -1 - initial value from default (default)
                                             ! +1 - initial value from reading file
                                             !  0 - no initial value
  INTEGER(KIND=JPIM) :: ITRAJ                !  0 not in trajectory (default)
                                             !  1 in trajectory
                                             !  2 in "constant" trajectory
END TYPE TYPE_SURF_MTL_3D

! Descriptor pertaining to group
TYPE TYPE_SURF_GEN
  INTEGER(KIND=JPIM) :: NUMFLDS         ! Number of field in group
  INTEGER(KIND=JPIM) :: NDIM            ! Field dimension
  INTEGER(KIND=JPIM) :: NLEVS           ! Number of levels (for multi level groups)
  INTEGER(KIND=JPIM) :: IPTR            ! Internal use
  INTEGER(KIND=JPIM) :: IPTR5           ! Internal use
  INTEGER(KIND=JPIM) :: NDIM5           ! Dimension of trajectory array
  INTEGER(KIND=JPIM) :: NOFFTRAJ        ! Internal use
  INTEGER(KIND=JPIM) :: NOFFTRAJ_CST    ! Internal use
  CHARACTER(LEN=16)  :: CGRPNAME        ! Name of group (for prints)
  LOGICAL            :: L3D             ! TRUE if multi-level field (3-D)
  LOGICAL            :: LMTL            ! TRUE if prognostic field (multi time level)
END TYPE TYPE_SURF_GEN

! Type descriptor for derived type for communicating with GPOPER (see below)
TYPE TYPE_SFL_COMM
  INTEGER(KIND=JPIM) :: IGRBCODE
  LOGICAL            :: L_OK 
  CHARACTER(LEN=16)  :: CNAME
  INTEGER(KIND=JPIM) :: IFLDNUM
  REAL(KIND=JPRB)    :: VALUE
  INTEGER(KIND=JPIM) :: IPTRSURF
  INTEGER(KIND=JPIM) :: ICODES(JPMAXSFLDS)
  INTEGER(KIND=JPIM) :: ICOUNT
END TYPE TYPE_SFL_COMM

! Information on status of tl perturbations
TYPE(TYPE_SFL_COMM) :: YDUPD

! Group specific type definitions: pronostic groups (SB, SG, RR, CL, OM, EP, X2, CI)

! * Group SB=SOILB: soil prognostic quantities for the different reservoirs
!    (four reservoirs at ECMWF, deep reservoir at METEO-FRANCE):
TYPE TYPE_SFL_SOILB
  TYPE(TYPE_SURF_MTL_3D),POINTER :: YT    ! temperature
  TYPE(TYPE_SURF_MTL_3D),POINTER :: YQ    ! liquid water content
  TYPE(TYPE_SURF_MTL_3D),POINTER :: YTL   ! ice water content (for MF)
  TYPE(TYPE_SURF_MTL_3D),POINTER :: YSB(:)
END TYPE TYPE_SFL_SOILB
TYPE TYPE_ACT_SOILB
  LOGICAL :: L_T
  LOGICAL :: L_Q
  LOGICAL :: L_TL
END TYPE TYPE_ACT_SOILB

! * Group SG=SNOWG: surface snow prognostic quantities:
TYPE TYPE_SFL_SNOWG
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YF    ! content of surface snow
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YA    ! snow albedo
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YR    ! snow density
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YT    ! total albedo (diagnostic for MF for LVGSN)
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSG(:)
END TYPE TYPE_SFL_SNOWG
TYPE TYPE_ACT_SNOWG
  LOGICAL :: L_F
  LOGICAL :: L_A
  LOGICAL :: L_R
  LOGICAL :: L_T
END TYPE TYPE_ACT_SNOWG

! * Group RR=RESVR: surface prognostic quantities (ECMWF) or
!   surface + superficial reservoir prognostic quantities (MF):
!   Remark:
!    at ECMWF there are 4 soil reservoirs and there is a
!    clear distinction between the soil reservoirs (group SOILB)
!    and the surface (group RESVR);
!    at METEO-FRANCE there is a deep reservoir (group SOILB) and a
!    superficial reservoir (group RESVR):
!    - there is a skin surface temperature (Ts) which is the temperature at the
!      interface surface/superficial reservoir (and not two separate quantities
!      for superficial reservoir and surface)
!    - there is a skin surface water content (denoted by Wl) and a superficial
!      reservoir water content (denoted by Ws).
!    - there is a superficial reservoir ice content but no surface ice content.
!    (remark k.y.: it would have been more logical to use group name
!    RESVR for internal reservoirs and group name SOILB for surface!).
TYPE TYPE_SFL_RESVR
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YT    ! skin temperature (Ts)
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YW    ! skin water content (Wskin) at ECMWF
                                          ! superficial reservoir water content (Ws) at MF
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YFC   ! skin water content (Wl) at MF
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YIC   ! superficial reservoir ice
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YFP1  ! interpolated Ts for 2nd part of 927-FULLPOS
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YRR(:)
END TYPE TYPE_SFL_RESVR
TYPE TYPE_ACT_RESVR
  LOGICAL :: L_T
  LOGICAL :: L_W
  LOGICAL :: L_FC
  LOGICAL :: L_IC
  LOGICAL :: L_FP1
END TYPE TYPE_ACT_RESVR

! * Group CL=CLS: surface boundary layer prognostic quantities:
TYPE TYPE_SFL_CLS
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTCLS    ! 2m temperature
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YHUCLS   ! 2m humidity
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCL(:)
END TYPE TYPE_SFL_CLS
TYPE TYPE_ACT_CLS
  LOGICAL :: L_TCLS
  LOGICAL :: L_HUCLS
END TYPE TYPE_ACT_CLS

! * Group OM=OML: prognostic quantities for ocean mixed layer model (KPP):
TYPE TYPE_SFL_OML
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YTO     ! temperature
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YSO     ! salinity
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YUO     ! U velocity
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YVO     ! V velocity
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YOM(:)  ! all
END TYPE TYPE_SFL_OML 
TYPE TYPE_ACT_OML
  LOGICAL :: L_TO
  LOGICAL :: L_SO
  LOGICAL :: L_UO
  LOGICAL :: L_VO
END TYPE TYPE_ACT_OML

! * Group EP=EXTRP: extra 3-d prognostic fields:
TYPE TYPE_SFL_EXTRP
  TYPE(TYPE_SURF_MTL_3D),POINTER :: YEP(:)
END TYPE TYPE_SFL_EXTRP
TYPE TYPE_ACT_EXTRP
  LOGICAL :: L_EP(JPMAXSFLDS)
END TYPE TYPE_ACT_EXTRP

! * Group X2=XTRP2: extra 2-d prognostic fields:
!   (is used for precipitation fields in CANARI)
TYPE TYPE_SFL_XTRP2
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YX2(:)
END TYPE TYPE_SFL_XTRP2
TYPE TYPE_ACT_XTRP2
  LOGICAL :: L_X2(JPMAXSFLDS)
  LOGICAL :: LREQIN(JPMAXSFLDS) = .TRUE. ! TRUE if required on input
END TYPE TYPE_ACT_XTRP2

! * Group CI=CANRI: 2-d prognostic fields for CANARI:
TYPE TYPE_SFL_CANRI
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCI(:)
END TYPE TYPE_SFL_CANRI
TYPE TYPE_ACT_CANRI
  LOGICAL :: L_CI(JPMAXSFLDS)
END TYPE TYPE_ACT_CANRI

! Group specific type definitions: diagnostic groups 

! * Group VF=VARSF: climatological/geographical diagnostic fields:
TYPE TYPE_SFL_VARSF
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YZ0F    ! gravity * surface roughness length
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YALBF   ! surface shortwave albedo
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YEMISF  ! surface longwave emissivity
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YGETRL  ! standard deviation of orography
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YLSM    ! land-sea mask
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVEG    ! vegetation cover
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVRLAN  ! anisotropy of the sub-grid scale orography
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVRLDI  ! angle of the direction of orography with the x axis
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSIG    ! characteristic orographic slope
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YALBSF  ! soil shortwave albedo
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YLAN    ! fraction of land
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSST    ! (open) sea surface temperature
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSSS    ! sea surface salinity
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YLZ0H   ! logarithm of roughness length for heat
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCVL    ! low vegetation cover
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCVH    ! high vegetation cover
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTVL    ! low vegetation type
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTVH    ! high vegetation type
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YLAIL   ! low vegetation LAI
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YLAIH   ! high vegetation LAI
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSOTY   ! soil type
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCI     ! sea ice fraction
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YUCUR   ! U-component of the ocean current
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVCUR   ! V-component of the ocean current
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YZ0RLF  ! gravity * vegetation roughness length
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCO2O   ! oceanic CO2 flux
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCO2B   ! biosphere CO2 flux
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCO2A   ! anthropogenic CO2 flux
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCO2F   ! CO2 fire emissions
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCH4AG  ! CH4 surface fluxes - aggregated field
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCH4F   ! CH4 fire emissions
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSDFOR  ! SD filtered orography
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YALUVP  ! MODIS-derived parallel albedo for shortwave radiation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YALUVD  ! MODIS-derived diffuse albedo for shortwave radiation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YALNIP  ! MODIS-derived parallel albedo for longwave radiation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YALNID  ! MODIS-derived diffuse albedo for longwave radiation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSF6    ! anthropogenic SF6 flux
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YFP1    ! surface orography in the 2nd part of FULLPOS-927
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YBCBF   ! black carbon biogenic
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YBCFF   ! black carbon fossil fuel
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YBCGF   ! black carbon GFED
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YOMBF   ! organic matter biogenic
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YOMFF   ! organic matter fossil fuel
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YOMGF   ! organic matter GFED
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSO2L   ! sulphate low-level 
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSO2H   ! sulphate higher-level 
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSOGF   ! sulphate GFED
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSOA    ! secondary organic
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVOLC   ! volcanic continuous
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVOLE   ! volcanic explosive
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YAERDEP ! dust emission potential 
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YAERLTS ! dust lifting threshold speed 
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YAERSCC ! dust soil clay content 
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YGRGFLX(:) ! GRG emissions 1:NGRG  
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTRACFLX(:) ! TRAC emissions 1:NTRAC  
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YNUDM   ! nudging mask
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVF(:)
END TYPE TYPE_SFL_VARSF
TYPE TYPE_ACT_VARSF
  LOGICAL :: L_Z0F
  LOGICAL :: L_ALBF
  LOGICAL :: L_EMISF
  LOGICAL :: L_GETRL
  LOGICAL :: L_LSM
  LOGICAL :: L_VEG
  LOGICAL :: L_VRLAN
  LOGICAL :: L_VRLDI
  LOGICAL :: L_SIG
  LOGICAL :: L_ALBSF
  LOGICAL :: L_LAN
  LOGICAL :: L_SST
  LOGICAL :: L_SSS
  LOGICAL :: L_LZ0H
  LOGICAL :: L_CVL
  LOGICAL :: L_CVH
  LOGICAL :: L_TVL
  LOGICAL :: L_TVH
  LOGICAL :: L_LAIL
  LOGICAL :: L_LAIH
  LOGICAL :: L_SOTY
  LOGICAL :: L_CI
  LOGICAL :: L_UCUR
  LOGICAL :: L_VCUR
  LOGICAL :: L_Z0RLF
  LOGICAL :: L_CO2O
  LOGICAL :: L_CO2B
  LOGICAL :: L_CO2A
  LOGICAL :: L_CO2F
  LOGICAL :: L_CH4AG
  LOGICAL :: L_CH4F
  LOGICAL :: L_SDFOR
  LOGICAL :: L_ALUVP
  LOGICAL :: L_ALUVD
  LOGICAL :: L_ALNIP
  LOGICAL :: L_ALNID
  LOGICAL :: L_SF6
  LOGICAL :: L_FP1
  LOGICAL :: L_BCBF
  LOGICAL :: L_BCFF
  LOGICAL :: L_BCGF
  LOGICAL :: L_OMBF
  LOGICAL :: L_OMFF
  LOGICAL :: L_OMGF
  LOGICAL :: L_SO2L
  LOGICAL :: L_SO2H
  LOGICAL :: L_SOGF
  LOGICAL :: L_SOA
  LOGICAL :: L_VOLC
  LOGICAL :: L_VOLE
  LOGICAL :: L_AERDEP
  LOGICAL :: L_AERLTS
  LOGICAL :: L_AERSCC
  LOGICAL :: L_GRGFLX
  LOGICAL :: L_TRACFLX
  LOGICAL :: L_NUDM
END TYPE TYPE_ACT_VARSF

! * Group VP=VCLIP: deep soil diagnostic fields:
TYPE TYPE_SFL_VCLIP
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTPC    ! climatological deep layer temperature
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YWPC    ! climatological deep layer moisture
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVP(:)
END TYPE TYPE_SFL_VCLIP
TYPE TYPE_ACT_VCLIP
  LOGICAL :: L_TPC
  LOGICAL :: L_WPC
END TYPE TYPE_ACT_VCLIP

! * Group VV=VCLIV: vegetation diagnostic fields:
TYPE TYPE_SFL_VCLIV
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YARG    ! silt percentage within soil
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSAB    ! percentage of sand within the soil
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YD2     ! soil depth
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YIVEG   ! type of vegetation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YRSMIN  ! stomatal minimum resistance
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YLAI    ! leaf area index
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YHV     ! resistance to evapotranspiration
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YZ0H    ! gravity * roughness length for heat
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YALS    ! albedo of bare ground
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YALV    ! albedo of vegetation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVV(:)
END TYPE TYPE_SFL_VCLIV
TYPE TYPE_ACT_VCLIV
  LOGICAL :: L_ARG
  LOGICAL :: L_SAB
  LOGICAL :: L_D2
  LOGICAL :: L_IVEG
  LOGICAL :: L_RSMIN
  LOGICAL :: L_LAI
  LOGICAL :: L_HV
  LOGICAL :: L_Z0H
  LOGICAL :: L_ALS
  LOGICAL :: L_ALV
END TYPE TYPE_ACT_VCLIV

! * Group VN=VCLIN: cloudiness diagnostic predictors:
TYPE TYPE_SFL_VCLIN
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTOP    ! index of convective cloud top
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YBAS    ! index of convective cloud base
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YACPR   ! averaged convective precipitaion rate
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YACCPR  ! accumulated total precipitaion for assimilation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVN(:)
END TYPE TYPE_SFL_VCLIN
TYPE TYPE_ACT_VCLIN
  LOGICAL :: L_TOP
  LOGICAL :: L_BAS
  LOGICAL :: L_ACPR
  LOGICAL :: L_ACCPR
END TYPE TYPE_ACT_VCLIN

! * Group VH=VCLIH: convective cloud diagnostic fields:
TYPE TYPE_SFL_VCLIH
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTCCH   ! total convective cloudiness
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSCCH   ! convective cloud summit
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YBCCH   ! convective cloud base
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YPBLH   ! PBL height
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSPSH   ! variable for prognostic convection scheme (ALARO)
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YQSH    ! surface moisture historic variable (used by TOUCANS)
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVH(:)
END TYPE TYPE_SFL_VCLIH
TYPE TYPE_ACT_VCLIH
  LOGICAL :: L_TCCH
  LOGICAL :: L_SCCH
  LOGICAL :: L_BCCH
  LOGICAL :: L_PBLH
  LOGICAL :: L_SPSH
  LOGICAL :: L_QSH
END TYPE TYPE_ACT_VCLIH

! * Group VA=VCLIA: aerosol diagnostic fields:
TYPE TYPE_SFL_VCLIA
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSEA    ! aerosol: sea
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YLAN    ! aerosol: land
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSOO    ! aerosol: soot
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YDES    ! aerosol: desert
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSUL    ! aerosol: sulfate
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVOL    ! aerosol: volcano
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVA(:)
END TYPE TYPE_SFL_VCLIA
TYPE TYPE_ACT_VCLIA
  LOGICAL :: L_SEA
  LOGICAL :: L_LAN
  LOGICAL :: L_SOO
  LOGICAL :: L_DES
  LOGICAL :: L_SUL
  LOGICAL :: L_VOL
END TYPE TYPE_ACT_VCLIA

! * Group VG=VCLIG: ice-coupler diagnostic fields:
!   ky: currently not used, missing setup in su_surf_flds.F90
TYPE TYPE_SFL_VCLIG
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YICFR   ! sea-ice fraction
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSOUP   ! upward solar flux over sea-ice
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YIRUP   ! upward IR flux over sea-ice
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCHSS   ! sensible heat over sea-ice
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YEVAP   ! evaporation over sea-ice
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTAUX   ! U-component of stress over sea-ice
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTAUY   ! V-component of stress over sea-ice
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVG(:)
END TYPE TYPE_SFL_VCLIG
! type TYPE_ACT_VCLIG to be defined later

! * Group VC=VO3ABC: A,B and C (Climatological ozone profiles) diagnostic fields:
TYPE TYPE_SFL_VO3ABC
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YA      ! A climatological ozone profile
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YB      ! B climatological ozone profile
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YC      ! C climatological ozone profile
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVC(:)
END TYPE TYPE_SFL_VO3ABC
TYPE TYPE_ACT_VO3ABC
  LOGICAL :: L_A
  LOGICAL :: L_B
  LOGICAL :: L_C
END TYPE TYPE_ACT_VO3ABC

! * Group V2=VDIAGO2: 2-D climatological/diagnostic fields for an ocean mixed layer model (KPP):
TYPE TYPE_SFL_VDIAGO2
  TYPE (TYPE_SURF_MTL_2D), POINTER :: YOCDEP  ! bottom layer depth
  TYPE (TYPE_SURF_MTL_2D), POINTER :: YUSTRC  ! taux clim.
  TYPE (TYPE_SURF_MTL_2D), POINTER :: YVSTRC  ! tauy clim.
  TYPE (TYPE_SURF_MTL_2D), POINTER :: YV2(:)  ! all
END TYPE TYPE_SFL_VDIAGO2 
TYPE TYPE_ACT_VDIAGO2
  LOGICAL :: L_OCDEP
  LOGICAL :: L_USTRC
  LOGICAL :: L_VSTRC
END TYPE TYPE_ACT_VDIAGO2

! * Group V3=VDIAGO3: 3-D climatological/diagnostic fields for an ocean mixed layer model (KPP):
TYPE TYPE_SFL_VDIAGO3 
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YDIFM   ! viscosity
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YDIFT   ! diff. coef. of temp
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YDIFS   ! diff. coef. of salinity
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YADVT   ! correction term for temp.
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YADVS   ! correction term for sal.
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YTRI0   ! coef. for solving matrix.
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YTRI1   ! coef. for solving matrix.
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YSWDK   ! radiation term
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YZO     ! depth of layer
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YHO     ! depth of interface layer
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YDO     ! layer thickness
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YHO_INV ! 1 / YHO
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YUOC    ! U velocity clim.
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YVOC    ! V velocity clim.
  TYPE (TYPE_SURF_MTL_3D), POINTER :: YV3(:)  ! all
END TYPE TYPE_SFL_VDIAGO3 
TYPE TYPE_ACT_VDIAGO3 
  LOGICAL :: L_DIFM
  LOGICAL :: L_DIFT
  LOGICAL :: L_DIFS
  LOGICAL :: L_ADVT
  LOGICAL :: L_ADVS
  LOGICAL :: L_TRI0
  LOGICAL :: L_TRI1
  LOGICAL :: L_SWDK
  LOGICAL :: L_ZO
  LOGICAL :: L_HO
  LOGICAL :: L_DO
  LOGICAL :: L_HO_INV
  LOGICAL :: L_UOC
  LOGICAL :: L_VOC
END TYPE TYPE_ACT_VDIAGO3

! * Group VD=VDIAG: (ECMWF) diagnostic fields:
TYPE TYPE_SFL_VDIAG
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YLSP       ! Large scale precipitation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCP        ! Convective precipitation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSF        ! Snowfall
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YBLD       ! Boundary layer dissipation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSSHF      ! Surface sensible heat flux
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSLHF      ! Surface latent heat flux
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YNEE       ! Surface net ecosystem exchange of CO2
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YGPP       ! Surface gross primary production of CO2
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YREC       ! Surface ecosystem respiration of CO2
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YMSL       ! Mean sea level pressure
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSP        ! Surface pressure
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTCC       ! Total cloud cover
  TYPE(TYPE_SURF_MTL_2D),POINTER :: Y10U       ! U-wind at 10 m
  TYPE(TYPE_SURF_MTL_2D),POINTER :: Y10V       ! V-wind at 10 m
  TYPE(TYPE_SURF_MTL_2D),POINTER :: Y2T        ! Temperature at 2 m
  TYPE(TYPE_SURF_MTL_2D),POINTER :: Y2D        ! Dewpoint temperature at 2 m
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSSR       ! Surface solar radiation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSTR       ! Surface thermal radiation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTSR       ! Top solar radiation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTTR       ! Top thermal radiation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YEWSS      ! Instantaneous surface U-wind stress
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YNSSS      ! Instantaneous surface V-wind stress
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YE         ! Water evaporation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCCC       ! Convective cloud cover
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YLCC       ! Low cloud cover
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YMCC       ! Medium cloud cover
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YHCC       ! High cloud cover
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YLGWS      ! Zonal gravity wave stress
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YMGWS      ! Meridian gravity wave stress
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YGWD       ! Gravity wave dissipation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YMX2T      ! Maximum temperature at 2 m
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YMN2T      ! Minimum temperature at 2 m
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YMX2T6(:)  ! Bins for maximum temperature at 2 m since last 6 hours
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YMN2T6(:)  ! Bins for minimum temperature at 2 m since last 6 hours
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YRO        ! Runoff (total)
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSRO       ! Runoff surface
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSSRO      ! Runoff sub-surface
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YALB       ! (surface shortwave) albedo
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YIEWSS     ! Instantaneous surface zonal component of stress
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YINSSS     ! Instantaneous surface meridian component of stress
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YISSHF     ! Instantaneous surface heat flux
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YIE        ! Instantaneous surface moisture flux
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YINEE      ! Instantaneous net ecosystem exchange of CO2
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YIGPP      ! Instantaneous gross primary production of CO2
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YIREC      ! Instantaneous ecosystem respiration of CO2
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCSF       ! Convective snow fall
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YLSSF      ! Large scale snowfall
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YZ0F       ! Gravity * surface roughness length
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YLZ0H      ! Logarithm of z0 times heat flux
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTCW       ! Total water content in a vertical column
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTCWV      ! Total water vapor content in a vertical column
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTCLW      ! Total liquid water content in a vertical column
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTCIW      ! Total ice water content in a vertical column
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTCRW      ! Total rain water content in a vertical column
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTCSW      ! Total snow water content in a vertical column
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSSRD      ! Downward surface solar radiation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSTRD      ! Downward surface thermic radiation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YBLH       ! Height of boundary layer
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSUND      ! Sunshine duration
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSPAR      ! Surface downward PARadiation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSUVB      ! Surface downward UV-B radiation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSFDIR     ! Surface total sky direct downward SW radiation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSCDIR     ! Surface clear-sky direct downward SW radiation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCAPE      ! Conv.avail.potential energy (CAPE)
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTSRC      ! Top solar radiation clear sky
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTTRC      ! Top thermal radiation clear sky
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSSRC      ! Surface solar radiation clear sky
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSTRC      ! Surface thermal radiation clear sky
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YES        ! Evaporation of snow
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSMLT      ! Snow melt
  TYPE(TYPE_SURF_MTL_2D),POINTER :: Y10FG      ! Wind gust at 10 m (max since previous pp)
  TYPE(TYPE_SURF_MTL_2D),POINTER :: Y10FG6(:)  ! Bins for wind gust at 10 m (max since last 6 hours)
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YLSPF      ! Large scale precipitation fraction
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTCO3      ! Total ozone content in a vertical column
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVIMD      ! Vertically integrated mass divergence
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSPARC     ! Surface clear-sky parallel radiation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSTINC     ! Top of atmosphere incident solar radiation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCBASE     ! Cloud base level
  TYPE(TYPE_SURF_MTL_2D),POINTER :: Y0DEGL     ! Zero deg. level
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVISIH     ! Horizontal visibility
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTCGHG(:)  ! Total column greenhouse gases
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTCGRG(:)  ! Total column reactive gases
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTCTRAC(:) ! Total column tracers
  TYPE(TYPE_SURF_MTL_2D),POINTER :: Y100U      ! 100m zonal wind
  TYPE(TYPE_SURF_MTL_2D),POINTER :: Y100V      ! 100m meridional wind
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YZUST      ! Friction velocity
  TYPE(TYPE_SURF_MTL_2D),POINTER :: Y10NU      ! 10m zonal neutral wind
  TYPE(TYPE_SURF_MTL_2D),POINTER :: Y10NV      ! 10m meridional neutral wind
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YDNDZN     ! Minimum vertical refractivity gradient
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YDNDZA     ! Mean vertical refractivity gradient
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YDCTB      ! Duct base height
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTPLB      ! Trapping layer base height
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTPLT      ! Trapping layer top height
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVD(:)
END TYPE TYPE_SFL_VDIAG
TYPE TYPE_ACT_VDIAG
  LOGICAL :: L_LSP
  LOGICAL :: L_CP
  LOGICAL :: L_SF
  LOGICAL :: L_BLD
  LOGICAL :: L_SSHF
  LOGICAL :: L_SLHF
  LOGICAL :: L_NEE
  LOGICAL :: L_GPP
  LOGICAL :: L_REC
  LOGICAL :: L_MSL
  LOGICAL :: L_SP
  LOGICAL :: L_TCC
  LOGICAL :: L_10U
  LOGICAL :: L_10V
  LOGICAL :: L_2T
  LOGICAL :: L_2D
  LOGICAL :: L_SSR
  LOGICAL :: L_STR
  LOGICAL :: L_TSR
  LOGICAL :: L_TTR
  LOGICAL :: L_EWSS
  LOGICAL :: L_NSSS
  LOGICAL :: L_E
  LOGICAL :: L_CCC
  LOGICAL :: L_LCC
  LOGICAL :: L_MCC
  LOGICAL :: L_HCC
  LOGICAL :: L_LGWS
  LOGICAL :: L_MGWS
  LOGICAL :: L_GWD
  LOGICAL :: L_MX2T
  LOGICAL :: L_MN2T
  LOGICAL :: L_MX2T6
  LOGICAL :: L_MN2T6
  LOGICAL :: L_RO
  LOGICAL :: L_SRO
  LOGICAL :: L_SSRO
  LOGICAL :: L_ALB
  LOGICAL :: L_IEWSS
  LOGICAL :: L_INSSS
  LOGICAL :: L_ISSHF
  LOGICAL :: L_IE
  LOGICAL :: L_INEE
  LOGICAL :: L_IGPP
  LOGICAL :: L_IREC
  LOGICAL :: L_CSF
  LOGICAL :: L_LSSF
  LOGICAL :: L_Z0F
  LOGICAL :: L_LZ0H
  LOGICAL :: L_TCW
  LOGICAL :: L_TCWV
  LOGICAL :: L_TCLW
  LOGICAL :: L_TCIW
  LOGICAL :: L_TCRW
  LOGICAL :: L_TCSW
  LOGICAL :: L_SSRD
  LOGICAL :: L_STRD
  LOGICAL :: L_BLH
  LOGICAL :: L_SUND
  LOGICAL :: L_SPAR
  LOGICAL :: L_SUVB
  LOGICAL :: L_SFDIR
  LOGICAL :: L_SCDIR
  LOGICAL :: L_CAPE
  LOGICAL :: L_TSRC
  LOGICAL :: L_TTRC
  LOGICAL :: L_SSRC
  LOGICAL :: L_STRC
  LOGICAL :: L_ES
  LOGICAL :: L_SMLT
  LOGICAL :: L_10FG
  LOGICAL :: L_10FG6
  LOGICAL :: L_LSPF
  LOGICAL :: L_TCO3
  LOGICAL :: L_VIMD
  LOGICAL :: L_SPARC
  LOGICAL :: L_STINC
  LOGICAL :: L_CBASE
  LOGICAL :: L_0DEGL
  LOGICAL :: L_VISIH
  LOGICAL :: L_TCGHG
  LOGICAL :: L_TCGRG
  LOGICAL :: L_TCTRAC
  LOGICAL :: L_100U
  LOGICAL :: L_100V
  LOGICAL :: L_ZUST
  LOGICAL :: L_10NU
  LOGICAL :: L_10NV
  LOGICAL :: L_DNDZN
  LOGICAL :: L_DNDZA
  LOGICAL :: L_DCTB
  LOGICAL :: L_TPLB
  LOGICAL :: L_TPLT
END TYPE TYPE_ACT_VDIAG

! * Group WS=WAVES: surface prognostic quantities over sea (used by IFS):
TYPE TYPE_SFL_WAVES
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YWS(:)
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCHAR      ! Charnock parameter as modified by the wave model.
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YUSTOKES   ! U-component of the surface Stokes drift.
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVSTOKES   ! V-component of the surface Stokes drift.
END TYPE TYPE_SFL_WAVES
TYPE TYPE_ACT_WAVES
  LOGICAL :: L_CHAR
  LOGICAL :: L_USTOKES
  LOGICAL :: L_VSTOKES
END TYPE TYPE_ACT_WAVES

! * Group WW=WAM: surface prognostic quantities over sea (used by WAM):
TYPE TYPE_SFL_WAM
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YWW(:)
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YU10N      ! 10m neutral wind U-component passed to the wave model (WAM).
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YV10N      ! 10m neutral wind V-component passed to the wave model (WAM).
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YRHO       ! surface density passed to the wave model (WAM).
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YZIL       ! ZI/L passed to the wave model (used for gustiness in WAM).
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YCIF       ! Sea ice fraction passed to the wave model (WAM).
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YUCURW     ! Ocean current    U-component passed to the wave model (WAM).
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVCURW     ! Ocean current    V-component passed to the wave model (WAM).
END TYPE TYPE_SFL_WAM
TYPE TYPE_ACT_WAM
  LOGICAL :: L_U10N
  LOGICAL :: L_V10N
  LOGICAL :: L_RHO
  LOGICAL :: L_ZIL
  LOGICAL :: L_CIF
  LOGICAL :: L_UCURW
  LOGICAL :: L_VCURW
END TYPE TYPE_ACT_WAM

! * Group VX=VCLIX: auxilary climatological diagnostic fields:
TYPE TYPE_SFL_VCLIX
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YORO    ! climatological surface geopotential
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTSC    ! climatological surface temperature
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YPWS    ! climatological surface max. prop. moisture
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YPWP    ! climatological deep soil max. prop. moisture
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSNO    ! climatological snow cover
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YTPC    ! climatological deep soil temperature
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSAB    ! climatologic percentage of sand within the soil
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YXD2    ! climatologic soil depth
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YLSM    ! climatologic land sea mask
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YIVEG   ! climatologic type of vegetation
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YVX(:)
END TYPE TYPE_SFL_VCLIX
TYPE TYPE_ACT_VCLIX
  LOGICAL :: L_ORO
  LOGICAL :: L_TSC
  LOGICAL :: L_PWS
  LOGICAL :: L_PWP
  LOGICAL :: L_SNO
  LOGICAL :: L_TPC
  LOGICAL :: L_SAB
  LOGICAL :: L_XD2
  LOGICAL :: L_LSM
  LOGICAL :: L_IVEG
END TYPE TYPE_ACT_VCLIX

! * Group XA=VEXTRA: extra 3-d diagnostic fields:
TYPE TYPE_SFL_VEXTRA
  TYPE(TYPE_SURF_MTL_3D),POINTER :: YXA(:)
END TYPE TYPE_SFL_VEXTRA
! type TYPE_ACT_VEXTRA currently useless

! * Group X2=VEXTR2: extra 2-d diagnostic fields:
TYPE TYPE_SFL_VEXTR2
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YX2(:)
END TYPE TYPE_SFL_VEXTR2
! type TYPE_ACT_VEXTR2 currently useless

! * Group SFL:SFLUX Surface flux for EDKF 
TYPE TYPE_SFL_SFLUX
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSFL(:)
END TYPE TYPE_SFL_SFLUX
! type TYPE_ACT_SFLUX currently useless

! * Group SFO:SFORC Surface forcing for 1D model (MUSC)
TYPE TYPE_SFL_SFORC
  TYPE(TYPE_SURF_MTL_2D),POINTER :: YSFO(:)
END TYPE TYPE_SFL_SFORC
! type TYPE_ACT_SFORC currently useless

! End of type definitions

! Data structures

! Prognostic (multi time level) fields (SB, SG, RR, CL, OM, EP, X2, CI)

! Soilb
REAL(KIND=JPRB),POINTER :: SP_SB (:,:,:,:) => NULL()
TYPE(TYPE_SURF_GEN)     :: YSP_SBD
TYPE(TYPE_SFL_SOILB)    :: YSP_SB
TYPE(TYPE_ACT_SOILB)    :: YSP_ACT_SB

! Snowg
REAL(KIND=JPRB),POINTER :: SP_SG (:,:,:)   => NULL()
TYPE(TYPE_SURF_GEN)     :: YSP_SGD
TYPE(TYPE_SFL_SNOWG)    :: YSP_SG
TYPE(TYPE_ACT_SNOWG)    :: YSP_ACT_SG

! Resvr
REAL(KIND=JPRB),POINTER :: SP_RR (:,:,:)   => NULL()
TYPE(TYPE_SURF_GEN)     :: YSP_RRD
TYPE(TYPE_SFL_RESVR)    :: YSP_RR
TYPE(TYPE_ACT_RESVR)    :: YSP_ACT_RR

! Cls
REAL(KIND=JPRB),POINTER :: SP_CL (:,:,:)   => NULL()
TYPE(TYPE_SURF_GEN)     :: YSP_CLD
TYPE(TYPE_SFL_CLS)      :: YSP_CL
TYPE(TYPE_ACT_CLS)      :: YSP_ACT_CL

! Oml (used by ocean mixed layer model (KPP))
REAL(KIND=JPRB),POINTER :: SP_OM (:,:,:,:) => NULL()
TYPE(TYPE_SURF_GEN)     :: YSP_OMD 
TYPE(TYPE_SFL_OML)      :: YSP_OM
TYPE(TYPE_ACT_OML)      :: YSP_ACT_OM

! Extrp
REAL(KIND=JPRB),POINTER :: SP_EP (:,:,:,:) => NULL()
TYPE(TYPE_SURF_GEN)     :: YSP_EPD
TYPE(TYPE_SFL_EXTRP)    :: YSP_EP 
TYPE(TYPE_ACT_EXTRP)    :: YSP_ACT_EP

! Xtrp2
REAL(KIND=JPRB),POINTER :: SP_X2 (:,:,:)   => NULL()
TYPE(TYPE_SURF_GEN)     :: YSP_X2D
TYPE(TYPE_SFL_XTRP2)    :: YSP_X2
TYPE(TYPE_ACT_XTRP2)    :: YSP_ACT_X2

! Canri
REAL(KIND=JPRB),POINTER :: SP_CI (:,:,:)   => NULL()
TYPE(TYPE_SURF_GEN)     :: YSP_CID
TYPE(TYPE_SFL_CANRI)    :: YSP_CI
TYPE(TYPE_ACT_CANRI)    :: YSP_ACT_CI

! Diagnostic (one time level) fields

! Varsf
REAL(KIND=JPRB),POINTER :: SD_VF (:,:,:)   => NULL()
TYPE(TYPE_SURF_GEN)     :: YSD_VFD
TYPE(TYPE_SFL_VARSF)    :: YSD_VF
TYPE(TYPE_ACT_VARSF)    :: YSD_ACT_VF

! Vclip
REAL(KIND=JPRB),POINTER :: SD_VP (:,:,:)   => NULL()
TYPE(TYPE_SURF_GEN)     :: YSD_VPD
TYPE(TYPE_SFL_VCLIP)    :: YSD_VP
TYPE(TYPE_ACT_VCLIP)    :: YSD_ACT_VP

! Vcliv
REAL(KIND=JPRB),POINTER :: SD_VV (:,:,:)   => NULL()
TYPE(TYPE_SURF_GEN)     :: YSD_VVD
TYPE(TYPE_SFL_VCLIV)    :: YSD_VV
TYPE(TYPE_ACT_VCLIV)    :: YSD_ACT_VV

! Vclin
REAL(KIND=JPRB),POINTER :: SD_VN (:,:,:)   => NULL()
TYPE(TYPE_SURF_GEN)     :: YSD_VND
TYPE(TYPE_SFL_VCLIN)    :: YSD_VN
TYPE(TYPE_ACT_VCLIN)    :: YSD_ACT_VN

! Vclih
REAL(KIND=JPRB),POINTER :: SD_VH (:,:,:)   => NULL()
TYPE(TYPE_SURF_GEN)     :: YSD_VHD
TYPE(TYPE_SFL_VCLIH)    :: YSD_VH
TYPE(TYPE_ACT_VCLIH)    :: YSD_ACT_VH

! Vclia
REAL(KIND=JPRB),POINTER :: SD_VA (:,:,:)   => NULL()
TYPE(TYPE_SURF_GEN)     :: YSD_VAD
TYPE(TYPE_SFL_VCLIA)    :: YSD_VA
TYPE(TYPE_ACT_VCLIA)    :: YSD_ACT_VA

! Vclig
! currently nothing declared

! Vo3abc
REAL(KIND=JPRB),POINTER :: SD_VC (:,:,:)   => NULL()
TYPE(TYPE_SURF_GEN)     :: YSD_VCD
TYPE(TYPE_SFL_VO3ABC)   :: YSD_VC
TYPE(TYPE_ACT_VO3ABC)   :: YSD_ACT_VC

! Vdiago2 (used by ocean mixed layer model (KPP)) 
REAL(KIND=JPRB),POINTER :: SD_V2 (:,:,:)   => NULL()
TYPE(TYPE_SURF_GEN)     :: YSD_V2D 
TYPE(TYPE_SFL_VDIAGO2)  :: YSD_V2 
TYPE(TYPE_ACT_VDIAGO2)  :: YSD_ACT_V2

! Vdiago3 (used by ocean mixed layer model (KPP))
REAL(KIND=JPRB),POINTER :: SD_V3 (:,:,:,:) => NULL()
TYPE(TYPE_SURF_GEN)     :: YSD_V3D 
TYPE(TYPE_SFL_VDIAGO3)  :: YSD_V3 
TYPE(TYPE_ACT_VDIAGO3)  :: YSD_ACT_V3

! Vdiag
REAL(KIND=JPRB),POINTER :: SD_VD (:,:,:)   => NULL()
TYPE(TYPE_SURF_GEN)     :: YSD_VDD
TYPE(TYPE_SFL_VDIAG)    :: YSD_VD
TYPE(TYPE_ACT_VDIAG)    :: YSD_ACT_VD

! Waves (used by IFS)
REAL(KIND=JPRB),POINTER :: SD_WS (:,:,:)   => NULL()
TYPE(TYPE_SURF_GEN)     :: YSD_WSD
TYPE(TYPE_SFL_WAVES)    :: YSD_WS
TYPE(TYPE_ACT_WAVES)    :: YSD_ACT_WS

! Waves (used by WAM)
REAL(KIND=JPRB),POINTER :: SD_WW (:,:,:)   => NULL()
TYPE(TYPE_SURF_GEN)     :: YSD_WWD
TYPE(TYPE_SFL_WAM)      :: YSD_WW
TYPE(TYPE_ACT_WAM)      :: YSD_ACT_WW

! Vclix
REAL(KIND=JPRB),POINTER :: SD_VX (:,:,:)   => NULL()
TYPE(TYPE_SURF_GEN)     :: YSD_VXD
TYPE(TYPE_SFL_VCLIX)    :: YSD_VX
TYPE(TYPE_ACT_VCLIX)    :: YSD_ACT_VX

! Vextra
REAL(KIND=JPRB),POINTER :: SD_XA (:,:,:,:) => NULL()
TYPE(TYPE_SURF_GEN)     :: YSD_XAD
TYPE(TYPE_SFL_VEXTRA)   :: YSD_XA

! Vextra-radiation
REAL(KIND=JPRB),POINTER :: SD_XR (:,:,:,:)
TYPE(TYPE_SURF_GEN)     :: YSD_XRD
TYPE(TYPE_SFL_VEXTRA)   :: YSD_XR

! Vextr2
REAL(KIND=JPRB),POINTER :: SD_X2 (:,:,:)   => NULL()
TYPE(TYPE_SURF_GEN)     :: YSD_X2D
TYPE(TYPE_SFL_VEXTR2)   :: YSD_X2

! SFLUX
REAL(KIND=JPRB),POINTER :: SD_SFL (:,:,:)
TYPE(TYPE_SURF_GEN)     :: YSD_SFLD
TYPE(TYPE_SFL_SFLUX)    :: YSD_SFL

! SFORC
REAL(KIND=JPRB),POINTER :: SD_SFO (:,:,:)
TYPE(TYPE_SURF_GEN)     :: YSD_SFOD
TYPE(TYPE_SFL_SFORC)    :: YSD_SFO

!-------------------------------------------------------------------------

TYPE TYPE_SURF
  PRIVATE
  INTEGER(KIND=JPIM) :: NSURF=0
  INTEGER(KIND=JPIM) :: NSURFL=0
  INTEGER(KIND=JPIM) :: NDIMSURF=0
  INTEGER(KIND=JPIM) :: NDIMSURFL=0
  INTEGER(KIND=JPIM) :: NPROGSURF=0
  INTEGER(KIND=JPIM) :: NPROGSURFL=0
  INTEGER(KIND=JPIM) :: NOFFTRAJ
  INTEGER(KIND=JPIM) :: NOFFTRAJ_CST
  INTEGER(KIND=JPIM) :: NPTRSURF
  INTEGER(KIND=JPIM) :: NSTRAJGRIB(JPMAXSTRAJ)

  TYPE(TYPE_SFL_COMM) :: YDUPD

  ! pronostic groups:
  REAL(KIND=JPRB),POINTER :: SP_SB (:,:,:,:) => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSP_SBD
  TYPE(TYPE_SFL_SOILB)    :: YSP_SB
  TYPE(TYPE_ACT_SOILB)    :: YSP_ACT_SB
  REAL(KIND=JPRB),POINTER :: SP_SG (:,:,:)   => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSP_SGD
  TYPE(TYPE_SFL_SNOWG)    :: YSP_SG
  TYPE(TYPE_ACT_SNOWG)    :: YSP_ACT_SG
  REAL(KIND=JPRB),POINTER :: SP_RR (:,:,:)   => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSP_RRD
  TYPE(TYPE_SFL_RESVR)    :: YSP_RR
  TYPE(TYPE_ACT_RESVR)    :: YSP_ACT_RR
  REAL(KIND=JPRB),POINTER :: SP_CL (:,:,:)   => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSP_CLD
  TYPE(TYPE_SFL_CLS)      :: YSP_CL
  TYPE(TYPE_ACT_CLS)      :: YSP_ACT_CL
  REAL(KIND=JPRB),POINTER :: SP_OM (:,:,:,:) => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSP_OMD 
  TYPE(TYPE_SFL_OML)      :: YSP_OM
  TYPE(TYPE_ACT_OML)      :: YSP_ACT_OM
  REAL(KIND=JPRB),POINTER :: SP_EP (:,:,:,:) => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSP_EPD
  TYPE(TYPE_SFL_EXTRP)    :: YSP_EP 
  TYPE(TYPE_ACT_EXTRP)    :: YSP_ACT_EP
  REAL(KIND=JPRB),POINTER :: SP_X2 (:,:,:)   => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSP_X2D
  TYPE(TYPE_SFL_XTRP2)    :: YSP_X2
  TYPE(TYPE_ACT_XTRP2)    :: YSP_ACT_X2
  REAL(KIND=JPRB),POINTER :: SP_CI (:,:,:)   => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSP_CID
  TYPE(TYPE_SFL_CANRI)    :: YSP_CI
  TYPE(TYPE_ACT_CANRI)    :: YSP_ACT_CI

  ! diagnostic groups:
  REAL(KIND=JPRB),POINTER :: SD_VF (:,:,:)   => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSD_VFD
  TYPE(TYPE_SFL_VARSF)    :: YSD_VF
  TYPE(TYPE_ACT_VARSF)    :: YSD_ACT_VF
  REAL(KIND=JPRB),POINTER :: SD_VP (:,:,:)   => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSD_VPD
  TYPE(TYPE_SFL_VCLIP)    :: YSD_VP
  TYPE(TYPE_ACT_VCLIP)    :: YSD_ACT_VP
  REAL(KIND=JPRB),POINTER :: SD_VV (:,:,:)   => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSD_VVD
  TYPE(TYPE_SFL_VCLIV)    :: YSD_VV
  TYPE(TYPE_ACT_VCLIV)    :: YSD_ACT_VV
  REAL(KIND=JPRB),POINTER :: SD_VN (:,:,:)   => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSD_VND
  TYPE(TYPE_SFL_VCLIN)    :: YSD_VN
  TYPE(TYPE_ACT_VCLIN)    :: YSD_ACT_VN
  REAL(KIND=JPRB),POINTER :: SD_VH (:,:,:)   => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSD_VHD
  TYPE(TYPE_SFL_VCLIH)    :: YSD_VH
  TYPE(TYPE_ACT_VCLIH)    :: YSD_ACT_VH
  REAL(KIND=JPRB),POINTER :: SD_VA (:,:,:)   => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSD_VAD
  TYPE(TYPE_SFL_VCLIA)    :: YSD_VA
  TYPE(TYPE_ACT_VCLIA)    :: YSD_ACT_VA
  REAL(KIND=JPRB),POINTER :: SD_VC (:,:,:)   => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSD_VCD
  TYPE(TYPE_SFL_VO3ABC)   :: YSD_VC
  TYPE(TYPE_ACT_VO3ABC)   :: YSD_ACT_VC
  REAL(KIND=JPRB),POINTER :: SD_V2 (:,:,:)   => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSD_V2D 
  TYPE(TYPE_SFL_VDIAGO2)  :: YSD_V2 
  TYPE(TYPE_ACT_VDIAGO2)  :: YSD_ACT_V2
  REAL(KIND=JPRB),POINTER :: SD_V3 (:,:,:,:) => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSD_V3D 
  TYPE(TYPE_SFL_VDIAGO3)  :: YSD_V3 
  TYPE(TYPE_ACT_VDIAGO3)  :: YSD_ACT_V3
  REAL(KIND=JPRB),POINTER :: SD_VD (:,:,:)   => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSD_VDD
  TYPE(TYPE_SFL_VDIAG)    :: YSD_VD
  TYPE(TYPE_ACT_VDIAG)    :: YSD_ACT_VD
  REAL(KIND=JPRB),POINTER :: SD_WS (:,:,:)   => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSD_WSD
  TYPE(TYPE_SFL_WAVES)    :: YSD_WS
  TYPE(TYPE_ACT_WAVES)    :: YSD_ACT_WS
  REAL(KIND=JPRB),POINTER :: SD_WW (:,:,:)   => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSD_WWD
  TYPE(TYPE_SFL_WAM)      :: YSD_WW
  TYPE(TYPE_ACT_WAM)      :: YSD_ACT_WW
  REAL(KIND=JPRB),POINTER :: SD_VX (:,:,:)   => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSD_VXD
  TYPE(TYPE_SFL_VCLIX)    :: YSD_VX
  TYPE(TYPE_ACT_VCLIX)    :: YSD_ACT_VX
  REAL(KIND=JPRB),POINTER :: SD_XA (:,:,:,:) => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSD_XAD
  TYPE(TYPE_SFL_VEXTRA)   :: YSD_XA
  REAL(KIND=JPRB),POINTER :: SD_X2 (:,:,:)   => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSD_X2D
  TYPE(TYPE_SFL_VEXTR2)   :: YSD_X2
  REAL(KIND=JPRB),POINTER :: SD_SFL (:,:,:)  => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSD_SFLD
  TYPE(TYPE_SFL_SFLUX)    :: YSD_SFL
  REAL(KIND=JPRB),POINTER :: SD_SFO (:,:,:)  => NULL()
  TYPE(TYPE_SURF_GEN)     :: YSD_SFOD
  TYPE(TYPE_SFL_SFORC)    :: YSD_SFO
END TYPE TYPE_SURF

CONTAINS

!=========================================================================

SUBROUTINE INI_SFLP3(YDSC,YD,KFLDS,KLEVS,LDMTL,CDGRPNAME)
! Initialize 3-D surface field group
TYPE(TYPE_SURF_GEN),INTENT(INOUT)    :: YDSC
TYPE(TYPE_SURF_MTL_3D),INTENT(INOUT) :: YD(:)
INTEGER(KIND=JPIM),INTENT(IN)        :: KFLDS
INTEGER(KIND=JPIM),INTENT(IN)        :: KLEVS
LOGICAL,INTENT(IN)                   :: LDMTL
CHARACTER(LEN=*),INTENT(IN)          :: CDGRPNAME

INTEGER(KIND=JPIM) :: JFLD, IMAXF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:INI_SFLP3',0,ZHOOK_HANDLE)

IMAXF = SIZE(YD)
YDSC%NUMFLDS = KFLDS
YDSC%NLEVS = KLEVS
YDSC%IPTR  = 1
YDSC%LMTL  = LDMTL
YDSC%CGRPNAME = CDGRPNAME
YDSC%NDIM5 = 0
YDSC%NOFFTRAJ = NOFFTRAJ
YDSC%NOFFTRAJ_CST = NOFFTRAJ_CST

NSURF = NSURF+YDSC%NUMFLDS
NSURFL = NSURFL+YDSC%NUMFLDS*YDSC%NLEVS
IF(LDMTL) THEN
  NPROGSURF = NPROGSURF+YDSC%NUMFLDS
  NPROGSURFL = NPROGSURFL+YDSC%NUMFLDS*YDSC%NLEVS
ENDIF

IF(LDMTL) THEN
  IF (LTWOTL) THEN
    YDSC%NDIM = 2*YDSC%NUMFLDS
  ELSE
    YDSC%NDIM = 3*YDSC%NUMFLDS
  ENDIF
ELSE
  YDSC%NDIM = YDSC%NUMFLDS
ENDIF  
NDIMSURF = NDIMSURF + YDSC%NDIM    
NDIMSURFL = NDIMSURFL + YDSC%NDIM*YDSC%NLEVS
    
DO JFLD=1,KFLDS
  ALLOCATE(YD(JFLD)%IGRBCODE(KLEVS))
  ALLOCATE(YD(JFLD)%CNAME(KLEVS))
  ALLOCATE(YD(JFLD)%REFVALI(KLEVS))
  ALLOCATE(YD(JFLD)%NREQIN(KLEVS))
  YD(JFLD)%IGRBCODE(:) = -999
  YD(JFLD)%CNAME(:) = ''
  YD(JFLD)%REFVALI(:) = 0.0_JPRB
  YD(JFLD)%NREQIN(:) = -1
  YD(JFLD)%MP = JFLD
  IF (YDSC%LMTL) THEN
    YD(JFLD)%MP0 = YD(JFLD)%MP
    IF(LTWOTL) THEN
      YD(JFLD)%MP9 = YD(JFLD)%MP0
      YD(JFLD)%MP1 = YD(JFLD)%MP0+YDSC%NUMFLDS
    ELSE
      YD(JFLD)%MP9 = YD(JFLD)%MP0+YDSC%NUMFLDS
      YD(JFLD)%MP1 = YD(JFLD)%MP0+2*YDSC%NUMFLDS
    ENDIF
  ELSE
    YD(JFLD)%MP0 = NUNDEFLD
    YD(JFLD)%MP9 = NUNDEFLD
    YD(JFLD)%MP1 = NUNDEFLD
  ENDIF
  YD(JFLD)%MP5 = NUNDEFLD
  YD(JFLD)%ITRAJ = 0
ENDDO

DO JFLD=KFLDS+1,IMAXF
  YD(JFLD)%MP  = NUNDEFLD
  YD(JFLD)%MP0 = NUNDEFLD
  YD(JFLD)%MP9 = NUNDEFLD
  YD(JFLD)%MP1 = NUNDEFLD
  YD(JFLD)%MP5 = NUNDEFLD
  YD(JFLD)%ITRAJ = 0
ENDDO

WRITE(NULOUT,*) 'INITIALIZING 3-D SURFACE FIELD GROUP ', YDSC%CGRPNAME
WRITE(NULOUT,*) 'NUMFLDS=',YDSC%NUMFLDS,' NLEVS=',YDSC%NLEVS,' LMTL=',YDSC%LMTL 

IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:INI_SFLP3',1,ZHOOK_HANDLE)
END SUBROUTINE INI_SFLP3

!=========================================================================

SUBROUTINE SETUP_SFLP3(YDSC,YD,KGRIB,CDNAME,PDEFAULT,KTRAJ,KREQIN)
! Setup 3-D surface field 
TYPE(TYPE_SURF_GEN),INTENT(INOUT)      :: YDSC
TYPE(TYPE_SURF_MTL_3D),INTENT(INOUT)   :: YD
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN) :: KGRIB(:)
CHARACTER(LEN=16) ,OPTIONAL,INTENT(IN) :: CDNAME(:)
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN) :: PDEFAULT(:)
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN) :: KTRAJ
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN) :: KREQIN(:)

INTEGER(KIND=JPIM) :: IPTR,JLEV,J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:SETUP_SFLP3',0,ZHOOK_HANDLE)
IPTR = YDSC%IPTR
IF(IPTR > YDSC%NUMFLDS) THEN
  WRITE(NULERR,*) 'SURFACE FIELDS UNDER-DIMENSIONED - GROUP ',&
   & YDSC%CGRPNAME,YDSC%NUMFLDS,KGRIB(1),CDNAME(1)
  CALL ABOR1('IPTR > YDSC%NUMFLDS')
ENDIF
IF(PRESENT(KGRIB)) THEN
  DO J=1,SIZE(YD%IGRBCODE)
    YD%IGRBCODE(J) = KGRIB(J)
  ENDDO
ENDIF
IF(PRESENT(KREQIN)) THEN
  DO J=1,SIZE(YD%NREQIN)
    YD%NREQIN(J) = KREQIN(J)
  ENDDO
ENDIF
IF(PRESENT(CDNAME)) THEN
  DO J=1,SIZE(YD%CNAME)
    YD%CNAME(J)    = CDNAME(J)
  ENDDO
ENDIF
IF(PRESENT(PDEFAULT)) THEN
  DO J=1,SIZE(YD%REFVALI)
    YD%REFVALI(j) = PDEFAULT(J)
  ENDDO
ENDIF
IF(PRESENT(KTRAJ)) THEN
  IF(KTRAJ == 1) THEN
    DO JLEV=1,YDSC%NLEVS
      NSTRAJGRIB(NOFFTRAJ+JLEV) = YD%IGRBCODE(JLEV)
    ENDDO
    NOFFTRAJ = NOFFTRAJ+YDSC%NLEVS
  ELSEIF(KTRAJ == 2) THEN
    NOFFTRAJ_CST = NOFFTRAJ_CST+YDSC%NLEVS
  ELSEIF(KTRAJ /= 0) THEN
    CALL ABOR1('SURFACE_FIELDS_MIX:SETUP_SFLP3 - UNKNOWN KTRAJ')
  ENDIF
  YD%ITRAJ = KTRAJ
  YDSC%NDIM5 = YDSC%NDIM5+1
  YD%MP5 = YDSC%NDIM5
ENDIF
DO JLEV=1,YDSC%NLEVS
  IF(YDSC%LMTL) THEN
    WRITE(NULOUT,'(1X,A,2I4,1X,A,6I6)') &
     & YDSC%CGRPNAME(1:6),YDSC%IPTR,JLEV,YD%CNAME(JLEV),YD%IGRBCODE(JLEV),&
     & YD%MP0,YD%MP9,YD%MP1,YD%ITRAJ,YD%NREQIN(JLEV)
  ELSE
    WRITE(NULOUT,'(1X,A,2I4,1X,A,4I6)') &
     & YDSC%CGRPNAME(1:6),YDSC%IPTR,JLEV,YD%CNAME(JLEV),YD%IGRBCODE(JLEV),&
     & YD%MP,YD%ITRAJ,YD%NREQIN(JLEV)
  ENDIF
ENDDO
YDSC%IPTR = YDSC%IPTR+1
  
IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:SETUP_SFLP3',1,ZHOOK_HANDLE)
END SUBROUTINE SETUP_SFLP3

!=========================================================================

SUBROUTINE INI_SFLP2(YDSC,YD,KFLDS,LDMTL,CDGRPNAME)
! Initialize 2-D surface field group
TYPE(TYPE_SURF_GEN),INTENT(INOUT)    :: YDSC
TYPE(TYPE_SURF_MTL_2D),INTENT(INOUT) :: YD(:)
INTEGER(KIND=JPIM),INTENT(IN)        :: KFLDS
LOGICAL,INTENT(IN)                   :: LDMTL
CHARACTER(LEN=*),INTENT(IN)          :: CDGRPNAME

INTEGER(KIND=JPIM) :: JFLD, IMAXF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:INI_SFLP2',0,ZHOOK_HANDLE)

IMAXF = SIZE(YD)
YDSC%NUMFLDS = KFLDS
YDSC%NLEVS = -1
YDSC%IPTR  = 1
YDSC%LMTL  = LDMTL
YDSC%CGRPNAME = CDGRPNAME
YDSC%NDIM5 = 0
YDSC%NOFFTRAJ = NOFFTRAJ 
YDSC%NOFFTRAJ_CST = NOFFTRAJ_CST 

NSURF = NSURF+YDSC%NUMFLDS
NSURFL = NSURFL+YDSC%NUMFLDS
IF(LDMTL) THEN
  NPROGSURF = NPROGSURF+YDSC%NUMFLDS
  NPROGSURFL = NPROGSURFL+YDSC%NUMFLDS
ENDIF

IF(LDMTL) THEN
  IF (LTWOTL) THEN
    YDSC%NDIM = 2*YDSC%NUMFLDS
  ELSE
    YDSC%NDIM = 3*YDSC%NUMFLDS
  ENDIF
ELSE
  YDSC%NDIM = YDSC%NUMFLDS
ENDIF  
NDIMSURF = NDIMSURF + YDSC%NDIM    
NDIMSURFL = NDIMSURFL + YDSC%NDIM    
DO JFLD=1,KFLDS
  YD(JFLD)%IGRBCODE = -999
  YD(JFLD)%CNAME = ''
  YD(JFLD)%REFVALI = 0.0_JPRB
  YD(JFLD)%NREQIN = -1
  YD(JFLD)%MP = JFLD
  IF (YDSC%LMTL) THEN
    YD(JFLD)%MP0 = YD(JFLD)%MP
    IF(LTWOTL) THEN
      YD(JFLD)%MP9 = YD(JFLD)%MP0
      YD(JFLD)%MP1 = YD(JFLD)%MP0+YDSC%NUMFLDS
    ELSE
      YD(JFLD)%MP9 = YD(JFLD)%MP0+YDSC%NUMFLDS
      YD(JFLD)%MP1 = YD(JFLD)%MP0+2*YDSC%NUMFLDS
    ENDIF
  ELSE
    YD(JFLD)%MP0 = NUNDEFLD
    YD(JFLD)%MP9 = NUNDEFLD
    YD(JFLD)%MP1 = NUNDEFLD
  ENDIF
  YD(JFLD)%MP5 = NUNDEFLD
  YD(JFLD)%ITRAJ = 0
ENDDO
  
DO JFLD=KFLDS+1,IMAXF
  YD(JFLD)%MP  = NUNDEFLD
  YD(JFLD)%MP0 = NUNDEFLD
  YD(JFLD)%MP9 = NUNDEFLD
  YD(JFLD)%MP1 = NUNDEFLD
  YD(JFLD)%MP5 = NUNDEFLD
  YD(JFLD)%ITRAJ = 0
ENDDO

WRITE(NULOUT,*) 'INITIALIZING 2-D SURFACE FIELD GROUP ', YDSC%CGRPNAME
WRITE(NULOUT,*) 'NUMFLDS=',YDSC%NUMFLDS,' LMTL=',YDSC%LMTL 

IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:INI_SFLP2',1,ZHOOK_HANDLE)
END SUBROUTINE INI_SFLP2

!=========================================================================

SUBROUTINE SETUP_SFLP2(YDSC,YD,KGRIB,CDNAME,PDEFAULT,KTRAJ,KREQIN)
! Setup 2-D surface field
TYPE(TYPE_SURF_GEN),INTENT(INOUT)      :: YDSC
TYPE(TYPE_SURF_MTL_2D),INTENT(INOUT)   :: YD
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN) :: KGRIB
CHARACTER(LEN=16) ,OPTIONAL,INTENT(IN) :: CDNAME
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN) :: PDEFAULT
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN) :: KTRAJ
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN) :: KREQIN

INTEGER(KIND=JPIM) :: IPTR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:SETUP_SFLP2',0,ZHOOK_HANDLE)
IPTR = YDSC%IPTR
IF(IPTR > YDSC%NUMFLDS) THEN
  WRITE(NULERR,*) 'SURFACE FIELDS UNDER-DIMENSINED - GROUP ',YDSC%CGRPNAME,YDSC%NUMFLDS,KGRIB,CDNAME
  CALL ABOR1('IPTR > YDSC%NUMFLDS')
ENDIF
IF(PRESENT(KGRIB)) THEN
  YD%IGRBCODE = KGRIB
ENDIF
IF(PRESENT(KREQIN)) THEN
  YD%NREQIN = KREQIN
ENDIF
IF(PRESENT(CDNAME)) THEN
  YD%CNAME    = CDNAME
ENDIF
IF(PRESENT(PDEFAULT)) THEN
  YD%REFVALI = PDEFAULT
ENDIF
IF(PRESENT(KTRAJ)) THEN
  IF(KTRAJ == 1) THEN
    NSTRAJGRIB(NOFFTRAJ+1) = YD%IGRBCODE
    NOFFTRAJ = NOFFTRAJ+1
  ELSEIF(KTRAJ == 2) THEN
    NOFFTRAJ_CST = NOFFTRAJ_CST+1
  ELSEIF(KTRAJ /= 0) THEN
    CALL ABOR1('SURFACE_FIELDS_MIX:SETUP_SFLP2 - UNKNOWN KTRAJ')
  ENDIF
  YD%ITRAJ = KTRAJ
  YDSC%NDIM5 = YDSC%NDIM5+1
  YD%MP5 = YDSC%NDIM5
ENDIF
IF(YDSC%LMTL) THEN
  WRITE(NULOUT,'(1X,A,I4,1X,A,1x,I6,x,5I6)') &
   & YDSC%CGRPNAME(1:6),YDSC%IPTR,YD%CNAME,YD%IGRBCODE,&
   & YD%MP0,YD%MP9,YD%MP1,YD%ITRAJ,YD%NREQIN
ELSE
  WRITE(NULOUT,'(1X,A,I4,1X,A,1x,I6,x,3I6)') &
   & YDSC%CGRPNAME(1:6),YDSC%IPTR,YD%CNAME,YD%IGRBCODE,YD%MP,YD%ITRAJ,YD%NREQIN
ENDIF
  
YDSC%IPTR = YDSC%IPTR+1
IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:SETUP_SFLP2',1,ZHOOK_HANDLE)
END SUBROUTINE SETUP_SFLP2

!=========================================================================

SUBROUTINE GPPOPER(CDACT,KBL,PSP_SB,PSP_SG,PSP_RR,PSP_CL,PSP_OM,PSP_EP,PSP_X2,YDCOM) !KPP
! Operations on prognostic surface fields
CHARACTER(LEN=*),INTENT(IN)            :: CDACT
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN) :: KBL
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PSP_SB(:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PSP_SG(:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PSP_RR(:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PSP_CL(:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PSP_OM(:,:,:)                          !KPP
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PSP_EP(:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PSP_X2(:,:)
TYPE(TYPE_SFL_COMM),OPTIONAL,INTENT(INOUT)   :: YDCOM


REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:GPPOPER',0,ZHOOK_HANDLE)
IF(PRESENT(KBL)) THEN
  CALL GPOPER_3(CDACT,SP_SB(:,:,:,KBL),YSP_SBD,YSP_SB%YSB,YDCOM)
  CALL GPOPER_2(CDACT,SP_SG(:,:,KBL)  ,YSP_SGD,YSP_SG%YSG,YDCOM)
  CALL GPOPER_2(CDACT,SP_RR(:,:,KBL)  ,YSP_RRD,YSP_RR%YRR,YDCOM)
  CALL GPOPER_2(CDACT,SP_CL(:,:,KBL)  ,YSP_CLD,YSP_CL%YCL,YDCOM)
  CALL GPOPER_3(CDACT,SP_OM(:,:,:,KBL),YSP_OMD,YSP_OM%YOM,YDCOM)                  !KPP
  CALL GPOPER_3(CDACT,SP_EP(:,:,:,KBL),YSP_EPD,YSP_EP%YEP,YDCOM)
  CALL GPOPER_2(CDACT,SP_X2(:,:,KBL)  ,YSP_X2D,YSP_X2%YX2,YDCOM)
ELSE
  IF(PRESENT(PSP_SB)) CALL GPOPER_3(CDACT,PSP_SB(:,:,:),YSP_SBD,YSP_SB%YSB,YDCOM)
  IF(PRESENT(PSP_SG)) CALL GPOPER_2(CDACT,PSP_SG(:,:)  ,YSP_SGD,YSP_SG%YSG,YDCOM)
  IF(PRESENT(PSP_RR)) CALL GPOPER_2(CDACT,PSP_RR(:,:)  ,YSP_RRD,YSP_RR%YRR,YDCOM)
  IF(PRESENT(PSP_CL)) CALL GPOPER_2(CDACT,PSP_CL(:,:)  ,YSP_CLD,YSP_CL%YCL,YDCOM)
  IF(PRESENT(PSP_OM)) CALL GPOPER_3(CDACT,PSP_OM(:,:,:),YSP_OMD,YSP_OM%YOM,YDCOM) !KPP
  IF(PRESENT(PSP_EP)) CALL GPOPER_3(CDACT,PSP_EP(:,:,:),YSP_EPD,YSP_EP%YEP,YDCOM)
  IF(PRESENT(PSP_X2)) CALL GPOPER_2(CDACT,PSP_X2(:,:)  ,YSP_X2D,YSP_X2%YX2,YDCOM)
ENDIF
IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:GPPOPER',1,ZHOOK_HANDLE)
END SUBROUTINE GPPOPER

!=========================================================================

SUBROUTINE GPOPER(CDACT,KBL,PSP_SB,PSP_SG,PSP_RR,PSP_CL,PSP_OM,PSD_VF,PSD_VD,PSD_VV,PSD_WS,PSD_V2,PSD_V3,YDCOM,PFIELD,PFIELD2)

!Operations on ALL surface groups
CHARACTER(LEN=*),INTENT(IN)            :: CDACT
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN) :: KBL
! pronostic groups:
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PSP_SB(:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PSP_SG(:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PSP_RR(:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PSP_CL(:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PSP_OM(:,:,:)
! diagnostic groups:
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PSD_VF(:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PSD_VD(:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PSD_VV(:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PSD_WS(:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PSD_V2(:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PSD_V3(:,:,:)
TYPE(TYPE_SFL_COMM),OPTIONAL,INTENT(INOUT)   :: YDCOM
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PFIELD(:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PFIELD2(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:GPOPER',0,ZHOOK_HANDLE)
IF(CDACT == 'PUTALLFLDS' .OR. CDACT == 'GETALLFLDS'   .OR.&
 & CDACT == 'TRAJSTORE'  .OR. CDACT == 'TRAJSTORECST' .OR. &
 & CDACT == 'SET0TOTRAJ' .OR. CDACT == 'GETTRAJ'          ) THEN
  IF(.NOT.PRESENT(PFIELD)) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER - PFIELD MISSING')
  IF(SIZE(PFIELD,1) < NPROMA)  CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER - SIZE(PFIELD,1) < NPROMA)')
ENDIF
IF(CDACT == 'PUTALLFLDS' .OR. CDACT == 'GETALLFLDS') THEN
  IF(SIZE(PFIELD,2) < NPROGSURFL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER - SIZE(PFIELD,2) < NPROGSURFL)')
ENDIF
IF(CDACT == 'GETTRAJ') THEN
  IF(.NOT.PRESENT(PFIELD2)) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER - PFIELD2 MISSING')
  IF(SIZE(PFIELD2,1) < NPROMA)  CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER - SIZE(PFIELD2,1) < NPROMA)')
ENDIF
IF(PRESENT(YDCOM)) THEN
  YDCOM%L_OK = .FALSE.
  YDCOM%IPTRSURF = 0
  YDCOM%ICOUNT = 0
ENDIF

NPTRSURF = 0
IF(PRESENT(KBL)) THEN
  ! pronostic groups:
  IF(YSP_SBD%NDIM > 0) THEN
    CALL GPOPER_3(CDACT,SP_SB(:,:,:,KBL),YSP_SBD,YSP_SB%YSB,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSP_SGD%NDIM > 0) THEN
    CALL GPOPER_2(CDACT,SP_SG(:,:,KBL)  ,YSP_SGD,YSP_SG%YSG,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSP_RRD%NDIM > 0) THEN
    CALL GPOPER_2(CDACT,SP_RR(:,:,KBL)  ,YSP_RRD,YSP_RR%YRR,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSP_CLD%NDIM > 0) THEN
    CALL GPOPER_2(CDACT,SP_CL(:,:,KBL)  ,YSP_CLD,YSP_CL%YCL,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSP_OMD%NDIM > 0) THEN                                                            !KPP
    CALL GPOPER_3(CDACT,SP_OM(:,:,:,KBL),YSP_OMD,YSP_OM%YOM,YDCOM,PFIELD,PFIELD2) 
  ENDIF 
  IF(YSP_EPD%NDIM > 0) THEN
    CALL GPOPER_3(CDACT,SP_EP(:,:,:,KBL),YSP_EPD,YSP_EP%YEP,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSP_X2D%NDIM > 0) THEN
    CALL GPOPER_2(CDACT,SP_X2(:,:,KBL)  ,YSP_X2D,YSP_X2%YX2,YDCOM,PFIELD,PFIELD2)
  ENDIF
  ! diagnostic groups:
  IF(YSD_VFD%NDIM > 0) THEN
    CALL GPOPER_2(CDACT,SD_VF(:,:,KBL)  ,YSD_VFD,YSD_VF%YVF,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_VPD%NDIM > 0) THEN
    CALL GPOPER_2(CDACT,SD_VP(:,:,KBL)  ,YSD_VPD,YSD_VP%YVP,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_VVD%NDIM > 0) THEN
    CALL GPOPER_2(CDACT,SD_VV(:,:,KBL)  ,YSD_VVD,YSD_VV%YVV,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_VND%NDIM > 0) THEN
    CALL GPOPER_2(CDACT,SD_VN(:,:,KBL)  ,YSD_VND,YSD_VN%YVN,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_VHD%NDIM > 0) THEN
    CALL GPOPER_2(CDACT,SD_VH(:,:,KBL)  ,YSD_VHD,YSD_VH%YVH,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_VAD%NDIM > 0) THEN
    CALL GPOPER_2(CDACT,SD_VA(:,:,KBL)  ,YSD_VAD,YSD_VA%YVA,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_VCD%NDIM > 0) THEN
    CALL GPOPER_2(CDACT,SD_VC(:,:,KBL)  ,YSD_VCD,YSD_VC%YVC,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_V2D%NDIM > 0) THEN                                                            !KPP
    CALL GPOPER_2(CDACT,SD_V2(:,:,KBL)  ,YSD_V2D,YSD_V2%YV2,YDCOM,PFIELD,PFIELD2)
  ENDIF  
  IF(YSD_V3D%NDIM > 0) THEN                                                            !KPP
    CALL GPOPER_3(CDACT,SD_V3(:,:,:,KBL),YSD_V3D,YSD_V3%YV3,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_VDD%NDIM > 0) THEN
    CALL GPOPER_2(CDACT,SD_VD(:,:,KBL)  ,YSD_VDD,YSD_VD%YVD,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_WSD%NDIM > 0) THEN
    CALL GPOPER_2(CDACT,SD_WS(:,:,KBL)  ,YSD_WSD,YSD_WS%YWS,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_WWD%NDIM > 0) THEN
    CALL GPOPER_2(CDACT,SD_WW(:,:,KBL)  ,YSD_WWD,YSD_WW%YWW,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_VXD%NDIM > 0) THEN
    CALL GPOPER_2(CDACT,SD_VX(:,:,KBL)  ,YSD_VXD,YSD_VX%YVX,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_XAD%NDIM > 0) THEN
    CALL GPOPER_3(CDACT,SD_XA(:,:,:,KBL),YSD_XAD,YSD_XA%YXA,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_XRD%NDIM > 0) THEN
    CALL GPOPER_3(CDACT,SD_XR(:,:,:,KBL),YSD_XRD,YSD_XR%YXA,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_X2D%NDIM > 0) THEN
    CALL GPOPER_2(CDACT,SD_X2(:,:,KBL)  ,YSD_X2D,YSD_X2%YX2,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_SFLD%NDIM > 0) THEN
    CALL GPOPER_2(CDACT,SD_SFL(:,:,KBL)  ,YSD_SFLD,YSD_SFL%YSFL,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_SFOD%NDIM > 0) THEN
    CALL GPOPER_2(CDACT,SD_SFO(:,:,KBL)  ,YSD_SFOD,YSD_SFO%YSFO,YDCOM,PFIELD,PFIELD2)
  ENDIF
ELSE
  ! pronostic groups:
  IF(YSP_SBD%NDIM > 0) THEN
    IF(PRESENT(PSP_SB)) &
     & CALL GPOPER_3(CDACT,PSP_SB,YSP_SBD,YSP_SB%YSB,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSP_SGD%NDIM > 0) THEN
    IF(PRESENT(PSP_SG)) &
     & CALL GPOPER_2(CDACT,PSP_SG,YSP_SGD,YSP_SG%YSG,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSP_RRD%NDIM > 0) THEN
    IF(PRESENT(PSP_RR)) &
     & CALL GPOPER_2(CDACT,PSP_RR,YSP_RRD,YSP_RR%YRR,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSP_CLD%NDIM > 0) THEN
    IF(PRESENT(PSP_CL)) &
     & CALL GPOPER_2(CDACT,PSP_CL,YSP_CLD,YSP_CL%YCL,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSP_OMD%NDIM > 0) THEN
    IF(PRESENT(PSP_OM)) &
    & CALL GPOPER_3(CDACT,SP_OM(:,:,:,KBL),YSP_OMD,YSP_OM%YOM,YDCOM,PFIELD,PFIELD2)
  ENDIF
  ! diagnostic groups:
  IF(YSD_VFD%NDIM > 0) THEN
    IF(PRESENT(PSD_VF)) &
     & CALL GPOPER_2(CDACT,PSD_VF,YSD_VFD,YSD_VF%YVF,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_VVD%NDIM > 0) THEN
    IF(PRESENT(PSD_VV)) &
     & CALL GPOPER_2(CDACT,PSD_VV,YSD_VVD,YSD_VV%YVV,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_VDD%NDIM > 0) THEN
    IF(PRESENT(PSD_VD)) &
     & CALL GPOPER_2(CDACT,PSD_VD,YSD_VDD,YSD_VD%YVD,YDCOM,PFIELD,PFIELD2)
  ENDIF
  IF(YSD_WSD%NDIM > 0) THEN
    IF(PRESENT(PSD_WS)) &
     & CALL GPOPER_2(CDACT,PSD_WS,YSD_WSD,YSD_WS%YWS,YDCOM,PFIELD,PFIELD2)
  ENDIF
ENDIF
IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:GPOPER',1,ZHOOK_HANDLE)
END SUBROUTINE GPOPER

!=========================================================================

SUBROUTINE GPOPER_2(CDACT,PFLD,YDSC,YD,YDCOM,PFIELD,PFIELD2)
! Operations on 2-D surface groups
CHARACTER(LEN=*),INTENT(IN)                :: CDACT
REAL(KIND=JPRB),INTENT(INOUT)              :: PFLD(:,:)
TYPE(TYPE_SURF_GEN),INTENT(IN)             :: YDSC
TYPE(TYPE_SURF_MTL_2D),INTENT(IN)          :: YD(:)
TYPE(TYPE_SFL_COMM),OPTIONAL,INTENT(INOUT) :: YDCOM
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT)     :: PFIELD(:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT)     :: PFIELD2(:,:)

INTEGER(KIND=JPIM) :: J,IPTR,IPTR2
REAL(KIND=JPRB) :: ZZPHY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:GPOPER_2',0,ZHOOK_HANDLE)
IF(CDACT == 'SET9TO0') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_2 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,YD(J)%MP9) = PFLD(:,YD(J)%MP0)
  ENDDO
ELSEIF(CDACT == 'SET1TO0') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_2 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,YD(J)%MP1) = PFLD(:,YD(J)%MP0)
  ENDDO
ELSEIF(CDACT == 'SET1TO9') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_2 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,YD(J)%MP1) = PFLD(:,YD(J)%MP9)
  ENDDO
ELSEIF(CDACT == 'SET1TO9AD') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_2 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,YD(J)%MP0) = PFLD(:,YD(J)%MP9)+PFLD(:,YD(J)%MP1)
    PFLD(:,YD(J)%MP1) = 0.0_JPRB
  ENDDO
ELSEIF(CDACT == 'SET0TO1') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_2 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,YD(J)%MP0) = PFLD(:,YD(J)%MP1)
  ENDDO
ELSEIF(CDACT == 'SET0TO1AD') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_2 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,YD(J)%MP1) = PFLD(:,YD(J)%MP1)+PFLD(:,YD(J)%MP0)
    PFLD(:,YD(J)%MP0) = 0.0_JPRB
  ENDDO
ELSEIF(CDACT == 'SET9TO1') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_2 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,YD(J)%MP9) = PFLD(:,YD(J)%MP1)
  ENDDO
ELSEIF(CDACT == 'PHTFILT') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_2 : FIELD NOT MULTI-TIME LEVEL')
  ZZPHY=1.0_JPRB-REPSP1
  DO J=1,YDSC%NUMFLDS
    PFLD(:,YD(J)%MP9) = REPSP1*PFLD(:,YD(J)%MP1)+ZZPHY*PFLD(:,YD(J)%MP0)
    PFLD(:,YD(J)%MP0) = PFLD(:,YD(J)%MP1)
  ENDDO
ELSEIF(CDACT == 'PHTFILTAD') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_2 : FIELD NOT MULTI-TIME LEVEL')
  ZZPHY=1.0_JPRB-REPSP1
  DO J=1,YDSC%NUMFLDS
    PFLD(:,YD(J)%MP1) = PFLD(:,YD(J)%MP1)+PFLD(:,YD(J)%MP0)
    PFLD(:,YD(J)%MP0) = 0.0_JPRB
    PFLD(:,YD(J)%MP1) = PFLD(:,YD(J)%MP1)+REPSP1*PFLD(:,YD(J)%MP9)
    PFLD(:,YD(J)%MP0) = PFLD(:,YD(J)%MP0)+ZZPHY *PFLD(:,YD(J)%MP9)
    PFLD(:,YD(J)%MP9) = 0.0_JPRB
  ENDDO
ELSEIF(CDACT == 'SET0TOVAL') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_2 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,YD(J)%MP0) = YDCOM%VALUE
  ENDDO
ELSEIF(CDACT == 'SET9TOVAL') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_2 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,YD(J)%MP9) = YDCOM%VALUE
  ENDDO
ELSEIF(CDACT == 'SET1TOVAL') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_2 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,YD(J)%MP1) = YDCOM%VALUE
  ENDDO
ELSEIF(CDACT == 'SETALLTOVAL') THEN
  DO J=1,YDSC%NDIM
    PFLD(:,J) = YDCOM%VALUE
  ENDDO
ELSEIF(CDACT == 'SETPERTOVAL') THEN
  DO J=1,YDSC%NUMFLDS
    PFLD(:,YD(J)%MP) = YDCOM%VALUE
  ENDDO
ELSEIF(CDACT == 'SETDEFAULT') THEN
  DO J=1,YDSC%NUMFLDS
    IF(YD(J)%NREQIN == -1) THEN
      PFLD(:,YD(J)%MP) = YD(J)%REFVALI
    ENDIF
  ENDDO
ELSEIF(CDACT == 'TRAJSTORE') THEN
  IF(YDSC%NDIM5 > 0 ) THEN
    IPTR = YDSC%NOFFTRAJ
    DO J=1,YDSC%NUMFLDS
      IF(YD(J)%ITRAJ == 1) THEN
        IPTR = IPTR+1
        PFIELD(:,IPTR) = PFLD(:,YD(J)%MP)
      ENDIF
    ENDDO
  ENDIF
ELSEIF(CDACT == 'TRAJSTORECST') THEN
  IF(YDSC%NDIM5 > 0 ) THEN
    IPTR2 = YDSC%NOFFTRAJ_CST
    DO J=1,YDSC%NUMFLDS
      IF(YD(J)%ITRAJ == 2) THEN
        IPTR2 = IPTR2+1
        PFIELD(:,IPTR2) = PFLD(:,YD(J)%MP)
      ENDIF
    ENDDO
  ENDIF
ELSEIF(CDACT == 'SET0TOTRAJ') THEN
  IF(YDSC%NDIM5 > 0 ) THEN
    IPTR = YDSC%NOFFTRAJ
    DO J=1,YDSC%NUMFLDS
      IF(YD(J)%ITRAJ == 1) THEN
        IPTR = IPTR+1
        PFLD(:,YD(J)%MP) = PFIELD(:,IPTR)
      ENDIF
    ENDDO
  ENDIF
ELSEIF(CDACT == 'GETTRAJ') THEN
  IF(YDSC%NDIM5 > 0 ) THEN
    IPTR = YDSC%NOFFTRAJ
    IPTR2 = YDSC%NOFFTRAJ_CST
    DO J=1,YDSC%NUMFLDS
      IF(YD(J)%ITRAJ == 1) THEN
        IPTR = IPTR+1
        PFLD(:,YD(J)%MP5) = PFIELD(:,IPTR)
      ELSEIF(YD(J)%ITRAJ == 2) THEN
        IPTR2 = IPTR2+1
        PFLD(:,YD(J)%MP5) = PFIELD2(:,IPTR2)
      ENDIF
    ENDDO
  ENDIF
ELSEIF(CDACT == 'GETALLFLDS') THEN
  DO J=1,YDSC%NDIM
    NPTRSURF = NPTRSURF+1
    PFIELD(:,NPTRSURF) = PFLD(:,J)
  ENDDO
ELSEIF(CDACT == 'PUTALLFLDS') THEN
  DO J=1,YDSC%NDIM
    NPTRSURF = NPTRSURF+1
    PFLD(:,J) = PFIELD(:,NPTRSURF)
  ENDDO
ELSEIF(CDACT == 'GETGRIBPOS') THEN
  DO J=1,YDSC%NUMFLDS  
    YDCOM%IPTRSURF = YDCOM%IPTRSURF+1
    IF(YD(J)%IGRBCODE == YDCOM%IGRBCODE) THEN
      YDCOM%IFLDNUM  = YDCOM%IPTRSURF
      YDCOM%L_OK = .TRUE.
    ENDIF
  ENDDO
ELSEIF(CDACT == 'GETFIELD') THEN
  DO J=1,YDSC%NUMFLDS  
    YDCOM%IPTRSURF = YDCOM%IPTRSURF+1
    IF(YDCOM%IPTRSURF == YDCOM%IFLDNUM) THEN
      PFIELD(:,1) = PFLD(:,J)
      YDCOM%L_OK = .TRUE.
    ENDIF
  ENDDO
ELSEIF(CDACT == 'GRIBIN') THEN
  DO J=1,YDSC%NUMFLDS  
    YDCOM%IPTRSURF = YDCOM%IPTRSURF+1
    IF(YD(J)%NREQIN == 1) THEN
      YDCOM%ICOUNT = YDCOM%ICOUNT+1
      YDCOM%ICODES(YDCOM%ICOUNT) = YD(J)%IGRBCODE
    ENDIF
  ENDDO
ELSE
  WRITE(NULOUT,*) 'SURFACE_FIELD:GPPOPER UNKNOWN ACTION - ',CDACT
  CALL ABOR1('SURFACE_FIELD:GPPOPER - UNKNOWN ACTION')
ENDIF
IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:GPOPER_2',1,ZHOOK_HANDLE)
END SUBROUTINE GPOPER_2

!=========================================================================

SUBROUTINE GPOPER_3(CDACT,PFLD,YDSC,YD,YDCOM,PFIELD,PFIELD2)
! Operations on 3-D surface groups
CHARACTER(LEN=*),INTENT(IN)                :: CDACT
REAL(KIND=JPRB),INTENT(INOUT)              :: PFLD(:,:,:)
TYPE(TYPE_SURF_GEN),INTENT(IN)             :: YDSC
TYPE(TYPE_SURF_MTL_3D),INTENT(IN)          :: YD(:)
TYPE(TYPE_SFL_COMM),OPTIONAL,INTENT(INOUT) :: YDCOM
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT)     :: PFIELD(:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT)     :: PFIELD2(:,:)

INTEGER(KIND=JPIM) :: J,JLEV,IPTR,IPTR2
REAL(KIND=JPRB) :: ZZPHY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:GPOPER_3',0,ZHOOK_HANDLE)
IF(CDACT == 'SET9TO0') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_3 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,:,YD(J)%MP9) = PFLD(:,:,YD(J)%MP0)
  ENDDO
ELSEIF(CDACT == 'SET1TO0') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_3 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,:,YD(J)%MP1) = PFLD(:,:,YD(J)%MP0)
  ENDDO
ELSEIF(CDACT == 'SET1TO9') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_3 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,:,YD(J)%MP1) = PFLD(:,:,YD(J)%MP9)
  ENDDO
ELSEIF(CDACT == 'SET1TO9AD') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_3 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,:,YD(J)%MP9) = PFLD(:,:,YD(J)%MP9)+PFLD(:,:,YD(J)%MP1)
    PFLD(:,:,YD(J)%MP1) = 0.0_JPRB
  ENDDO
ELSEIF(CDACT == 'SET0TO1') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_3 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,:,YD(J)%MP0) = PFLD(:,:,YD(J)%MP1)
  ENDDO
ELSEIF(CDACT == 'SET0TO1AD') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_3 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,:,YD(J)%MP1) = PFLD(:,:,YD(J)%MP1)+PFLD(:,:,YD(J)%MP0)
    PFLD(:,:,YD(J)%MP0) = 0.0_JPRB
  ENDDO
ELSEIF(CDACT == 'SET9TO1') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_3 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,:,YD(J)%MP9) = PFLD(:,:,YD(J)%MP1)
  ENDDO
ELSEIF(CDACT == 'PHTFILT') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_3 : FIELD NOT MULTI-TIME LEVEL')
  ZZPHY=1.0_JPRB-REPSP1
  DO J=1,YDSC%NUMFLDS
    PFLD(:,:,YD(J)%MP9) = REPSP1*PFLD(:,:,YD(J)%MP1)+ZZPHY*PFLD(:,:,YD(J)%MP0)
    PFLD(:,:,YD(J)%MP0) = PFLD(:,:,YD(J)%MP1)
  ENDDO
ELSEIF(CDACT == 'PHTFILTAD') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_3 : FIELD NOT MULTI-TIME LEVEL')
  ZZPHY=1.0_JPRB-REPSP1
  DO J=1,YDSC%NUMFLDS
    PFLD(:,:,YD(J)%MP1) = PFLD(:,:,YD(J)%MP1)+PFLD(:,:,YD(J)%MP0)
    PFLD(:,:,YD(J)%MP0) = 0.0_JPRB
    PFLD(:,:,YD(J)%MP1) = PFLD(:,:,YD(J)%MP1)+REPSP1*PFLD(:,:,YD(J)%MP9)
    PFLD(:,:,YD(J)%MP0) = PFLD(:,:,YD(J)%MP0)+ZZPHY *PFLD(:,:,YD(J)%MP9)
    PFLD(:,:,YD(J)%MP9) = 0.0_JPRB
  ENDDO
ELSEIF(CDACT == 'SET0TOVAL') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_3 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,:,YD(J)%MP0) = YDCOM%VALUE
  ENDDO
ELSEIF(CDACT == 'SET9TOVAL') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_3 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,:,YD(J)%MP9) = YDCOM%VALUE
  ENDDO
ELSEIF(CDACT == 'SET1TOVAL') THEN
  IF( .NOT. YDSC%LMTL) CALL ABOR1('SURFACE_FIELDS_MIX:GPOPER_3 : FIELD NOT MULTI-TIME LEVEL')
  DO J=1,YDSC%NUMFLDS
    PFLD(:,:,YD(J)%MP1) = YDCOM%VALUE
  ENDDO
ELSEIF(CDACT == 'SETALLTOVAL') THEN
  DO J=1,YDSC%NDIM
    PFLD(:,:,J) = YDCOM%VALUE
  ENDDO
ELSEIF(CDACT == 'SETPERTOVAL') THEN
  DO J=1,YDSC%NUMFLDS
    PFLD(:,:,YD(J)%MP) = YDCOM%VALUE
  ENDDO
ELSEIF(CDACT == 'SETDEFAULT') THEN
  DO J=1,YDSC%NUMFLDS
    DO JLEV=1,YDSC%NLEVS
      IF(YD(J)%NREQIN(JLEV) == -1) THEN
        PFLD(:,JLEV,YD(J)%MP) = YD(J)%REFVALI(JLEV)
      ENDIF
    ENDDO
  ENDDO
ELSEIF(CDACT == 'TRAJSTORE') THEN
  IF(YDSC%NDIM5 > 0 ) THEN
    IPTR = YDSC%NOFFTRAJ
    DO J=1,YDSC%NUMFLDS
      IF(YD(J)%ITRAJ == 1) THEN
        DO JLEV=1,YDSC%NLEVS
          IPTR = IPTR+1
          PFIELD(:,IPTR) = PFLD(:,JLEV,YD(J)%MP)
        ENDDO
      ENDIF
    ENDDO
  ENDIF
ELSEIF(CDACT == 'TRAJSTORECST') THEN
  IF(YDSC%NDIM5 > 0 ) THEN
    IPTR2 = YDSC%NOFFTRAJ_CST
    DO J=1,YDSC%NUMFLDS
      IF(YD(J)%ITRAJ == 2) THEN
        DO JLEV=1,YDSC%NLEVS
          IPTR2 = IPTR2+1
          PFIELD(:,IPTR2) = PFLD(:,JLEV,YD(J)%MP)
        ENDDO
      ENDIF
    ENDDO
  ENDIF
ELSEIF(CDACT == 'SET0TOTRAJ') THEN
  IF(YDSC%NDIM5 > 0 ) THEN
    IPTR = YDSC%NOFFTRAJ
    DO J=1,YDSC%NUMFLDS
      IF(YD(J)%ITRAJ == 1) THEN
        DO JLEV=1,YDSC%NLEVS
          IPTR = IPTR+1
          PFLD(:,JLEV,YD(J)%MP) = PFIELD(:,IPTR)
        ENDDO
      ENDIF
    ENDDO
  ENDIF
ELSEIF(CDACT == 'GETTRAJ') THEN
  IF(YDSC%NDIM5 > 0 ) THEN
    IPTR = YDSC%NOFFTRAJ
    IPTR2 = YDSC%NOFFTRAJ_CST
    DO J=1,YDSC%NUMFLDS
      IF(YD(J)%ITRAJ == 1) THEN
        DO JLEV=1,YDSC%NLEVS
          IPTR = IPTR+1
          PFLD(:,JLEV,YD(J)%MP5) = PFIELD(:,IPTR)
        ENDDO
      ELSEIF(YD(J)%ITRAJ == 2) THEN
        DO JLEV=1,YDSC%NLEVS
          IPTR2 = IPTR2+1
          PFLD(:,JLEV,YD(J)%MP5) = PFIELD2(:,IPTR2)
        ENDDO
      ENDIF
    ENDDO
  ENDIF
ELSEIF(CDACT == 'GETALLFLDS') THEN
  DO J=1,YDSC%NDIM
    DO JLEV=1,YDSC%NLEVS
      NPTRSURF = NPTRSURF+1
      PFIELD(:,NPTRSURF) = PFLD(:,JLEV,J)
    ENDDO
  ENDDO
ELSEIF(CDACT == 'PUTALLFLDS') THEN
  DO J=1,YDSC%NDIM
    DO JLEV=1,YDSC%NLEVS
      NPTRSURF = NPTRSURF+1
      PFLD(:,JLEV,J) = PFIELD(:,NPTRSURF)
    ENDDO
  ENDDO
ELSEIF(CDACT == 'GETGRIBPOS') THEN
  DO J=1,YDSC%NUMFLDS  
    DO JLEV=1,YDSC%NLEVS
      YDCOM%IPTRSURF = YDCOM%IPTRSURF+1
      IF(YD(J)%IGRBCODE(JLEV) == YDCOM%IGRBCODE) THEN
        YDCOM%IFLDNUM  = YDCOM%IPTRSURF
        YDCOM%L_OK = .TRUE.
      ENDIF
    ENDDO
  ENDDO
ELSEIF(CDACT == 'GETFIELD') THEN
  DO J=1,YDSC%NUMFLDS  
    DO JLEV=1,YDSC%NLEVS
      YDCOM%IPTRSURF = YDCOM%IPTRSURF+1
      IF(YDCOM%IPTRSURF == YDCOM%IFLDNUM) THEN
        PFIELD(:,1) = PFLD(:,JLEV,J)
        YDCOM%L_OK = .TRUE.
      ENDIF
    ENDDO
  ENDDO
ELSEIF(CDACT == 'GRIBIN') THEN
  DO J=1,YDSC%NUMFLDS  
    DO JLEV=1,YDSC%NLEVS
      YDCOM%IPTRSURF = YDCOM%IPTRSURF+1
      IF(YD(J)%NREQIN(JLEV) == 1) THEN
        YDCOM%ICOUNT = YDCOM%ICOUNT+1
        YDCOM%ICODES(YDCOM%ICOUNT) = YD(J)%IGRBCODE(JLEV)
      ENDIF
    ENDDO
  ENDDO
ELSE
  WRITE(NULOUT,*) 'SURFACE_FIELD:GPPOPER UNKNOWN ACTION - ',CDACT
  CALL ABOR1('SURFACE_FIELD:GPPOPER - UNKNOWN ACTION')
ENDIF
IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:GPOPER_3',1,ZHOOK_HANDLE)
END SUBROUTINE GPOPER_3

!=========================================================================

SUBROUTINE SURF_STORE
! Store all surface fields
INTEGER(KIND=JPIM) :: JBL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:SURF_STORE',0,ZHOOK_HANDLE)
ALLOCATE(SURF_STORE_ARRAY(NPROMA,NDIMSURFL,NGPBLKS))
DO JBL=1,NGPBLKS
  CALL GPOPER('GETALLFLDS',KBL=JBL,PFIELD=SURF_STORE_ARRAY(:,:,JBL))
ENDDO
IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:SURF_STORE',1,ZHOOK_HANDLE)
END SUBROUTINE SURF_STORE

!=========================================================================

SUBROUTINE SURF_RESTORE
! Restore all surface fields
INTEGER(KIND=JPIM) :: JBL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:SURF_RESTORE',0,ZHOOK_HANDLE)
IF(.NOT. ALLOCATED(SURF_STORE_ARRAY)) &
 & CALL ABOR1('SURFACE_FIELDS_MIX:SURF_RESTORE - SURF_STORE NOT ALLOCATED')
DO JBL=1,NGPBLKS
  CALL GPOPER('PUTALLFLDS',KBL=JBL,PFIELD=SURF_STORE_ARRAY(:,:,JBL))
ENDDO
DEALLOCATE(SURF_STORE_ARRAY)
IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:SURF_RESTORE',1,ZHOOK_HANDLE)

END SUBROUTINE SURF_RESTORE

!=========================================================================

SUBROUTINE ALLO_SURF
! Allocate surface field arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:ALLO_SURF',0,ZHOOK_HANDLE)

! pronostic groups:
ALLOCATE(SP_SB(NPROMA,YSP_SBD%NLEVS,YSP_SBD%NDIM,NGPBLKS))
ALLOCATE(SP_SG(NPROMA,YSP_SGD%NDIM,NGPBLKS))
ALLOCATE(SP_RR(NPROMA,YSP_RRD%NDIM,NGPBLKS))
ALLOCATE(SP_CL(NPROMA,YSP_CLD%NDIM,NGPBLKS))
ALLOCATE(SP_OM(NPROMA,YSP_OMD%NLEVS,YSP_OMD%NDIM,NGPBLKS))                            !KPP 
ALLOCATE(SP_EP(NPROMA,YSP_EPD%NLEVS,YSP_EPD%NDIM,NGPBLKS))
ALLOCATE(SP_X2(NPROMA,YSP_X2D%NDIM,NGPBLKS))
ALLOCATE(SP_CI(NPROMA,YSP_CID%NDIM,NGPBLKS))
! diagnostic groups:
ALLOCATE(SD_VF(NPROMA,YSD_VFD%NDIM,NGPBLKS))
ALLOCATE(SD_VP(NPROMA,YSD_VPD%NDIM,NGPBLKS))
ALLOCATE(SD_VV(NPROMA,YSD_VVD%NDIM,NGPBLKS))
ALLOCATE(SD_VN(NPROMA,YSD_VND%NDIM,NGPBLKS))
ALLOCATE(SD_VH(NPROMA,YSD_VHD%NDIM,NGPBLKS))
ALLOCATE(SD_VA(NPROMA,YSD_VAD%NDIM,NGPBLKS))
ALLOCATE(SD_VC(NPROMA,YSD_VCD%NDIM,NGPBLKS))
ALLOCATE(SD_V2(NPROMA,YSD_V2D%NDIM,NGPBLKS))                                          !KPP
ALLOCATE(SD_V3(NPROMA,YSD_V3D%NLEVS,YSD_V3D%NDIM,NGPBLKS))                            !KPP 
ALLOCATE(SD_VD(NPROMA,YSD_VDD%NDIM,NGPBLKS))
ALLOCATE(SD_WS(NPROMA,YSD_WSD%NDIM,NGPBLKS))
ALLOCATE(SD_WW(NPROMA,YSD_WWD%NDIM,NGPBLKS))
ALLOCATE(SD_VX(NPROMA,YSD_VXD%NDIM,NGPBLKS))
ALLOCATE(SD_XA(NPROMA,YSD_XAD%NLEVS,YSD_XAD%NDIM,NGPBLKS))
ALLOCATE(SD_XR(NPROMA,YSD_XRD%NLEVS,YSD_XRD%NDIM,NGPBLKS))
ALLOCATE(SD_X2(NPROMA,YSD_X2D%NDIM,NGPBLKS))
ALLOCATE(SD_SFL(NPROMA,YSD_SFLD%NDIM,NGPBLKS))
ALLOCATE(SD_SFO(NPROMA,YSD_SFOD%NDIM,NGPBLKS))

IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:ALLO_SURF',1,ZHOOK_HANDLE)
END SUBROUTINE ALLO_SURF

!=========================================================================

SUBROUTINE DEALLO_SURF
! Deallocate surface field arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:DEALLO_SURF',0,ZHOOK_HANDLE)

! pronostic groups:
IF(ASSOCIATED(SP_SB)) DEALLOCATE(SP_SB)
IF(ASSOCIATED(SP_SG)) DEALLOCATE(SP_SG)
IF(ASSOCIATED(SP_RR)) DEALLOCATE(SP_RR)
IF(ASSOCIATED(SP_CL)) DEALLOCATE(SP_CL)
IF(ASSOCIATED(SP_OM)) DEALLOCATE(SP_OM)                                               !KPP
IF(ASSOCIATED(SP_EP)) DEALLOCATE(SP_EP)
IF(ASSOCIATED(SP_X2)) DEALLOCATE(SP_X2)
IF(ASSOCIATED(SP_CI)) DEALLOCATE(SP_CI)
! diagnostic groups:
IF(ASSOCIATED(SD_VF)) DEALLOCATE(SD_VF)
IF(ASSOCIATED(SD_VP)) DEALLOCATE(SD_VP)
IF(ASSOCIATED(SD_VV)) DEALLOCATE(SD_VV)
IF(ASSOCIATED(SD_VN)) DEALLOCATE(SD_VN)
IF(ASSOCIATED(SD_VH)) DEALLOCATE(SD_VH)
IF(ASSOCIATED(SD_VA)) DEALLOCATE(SD_VA)
IF(ASSOCIATED(SD_VC)) DEALLOCATE(SD_VC)
IF(ASSOCIATED(SD_V2)) DEALLOCATE(SD_V2)                                               !KPP
IF(ASSOCIATED(SD_V3)) DEALLOCATE(SD_V3)                                               !KPP
IF(ASSOCIATED(SD_VD)) DEALLOCATE(SD_VD)
IF(ASSOCIATED(SD_WS)) DEALLOCATE(SD_WS)
IF(ASSOCIATED(SD_WW)) DEALLOCATE(SD_WW)
IF(ASSOCIATED(SD_VX)) DEALLOCATE(SD_VX)
IF(ASSOCIATED(SD_XA)) DEALLOCATE(SD_XA)
IF(ASSOCIATED(SD_XR)) DEALLOCATE(SD_XR)
IF(ASSOCIATED(SD_X2)) DEALLOCATE(SD_X2)
IF(ASSOCIATED(SD_SFL)) DEALLOCATE(SD_SFL)
IF(ASSOCIATED(SD_SFO)) DEALLOCATE(SD_SFO)

IF (LHOOK) CALL DR_HOOK('SURFACE_FIELDS_MIX:DEALLO_SURF',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLO_SURF

!=========================================================================

SUBROUTINE SET_SURF(T)

  IMPLICIT NONE
  TYPE(TYPE_SURF), INTENT(IN) :: T

  NSURF        = T%NSURF
  NSURFL       = T%NSURFL
  NDIMSURF     = T%NDIMSURF
  NDIMSURFL    = T%NDIMSURFL
  NPROGSURF    = T%NPROGSURF
  NPROGSURFL   = T%NPROGSURFL
  NOFFTRAJ     = T%NOFFTRAJ
  NOFFTRAJ_CST = T%NOFFTRAJ_CST
  NPTRSURF     = T%NPTRSURF
  NSTRAJGRIB   = T%NSTRAJGRIB

  YDUPD = T%YDUPD

  ! pronostic groups:
  SP_SB        => T%SP_SB
  YSP_SBD      =  T%YSP_SBD
  YSP_SB       =  T%YSP_SB
  YSP_ACT_SB   =  T%YSP_ACT_SB
  SP_SG        => T%SP_SG 
  YSP_SGD      =  T%YSP_SGD
  YSP_SG       =  T%YSP_SG
  YSP_ACT_SG   =  T%YSP_ACT_SG
  SP_RR        => T%SP_RR
  YSP_RRD      =  T%YSP_RRD
  YSP_RR       =  T%YSP_RR
  YSP_ACT_RR   =  T%YSP_ACT_RR
  SP_CL        => T%SP_CL
  YSP_CLD      =  T%YSP_CLD
  YSP_CL       =  T%YSP_CL
  YSP_ACT_CL   =  T%YSP_ACT_CL
  SP_OM        => T%SP_OM
  YSP_OMD      =  T%YSP_OMD 
  YSP_OM       =  T%YSP_OM
  YSP_ACT_OM   =  T%YSP_ACT_OM
  SP_EP        => T%SP_EP
  YSP_EPD      =  T%YSP_EPD
  YSP_EP       =  T%YSP_EP 
  YSP_ACT_EP   =  T%YSP_ACT_EP 
  SP_X2        => T%SP_X2
  YSP_X2D      =  T%YSP_X2D
  YSP_X2       =  T%YSP_X2
  YSP_ACT_X2   =  T%YSP_ACT_X2
  SP_CI        => T%SP_CI
  YSP_CID      =  T%YSP_CID
  YSP_CI       =  T%YSP_CI
  YSP_ACT_CI   =  T%YSP_ACT_CI

  ! diagnostic groups:
  SD_VF        => T%SD_VF
  YSD_VFD      =  T%YSD_VFD
  YSD_VF       =  T%YSD_VF
  YSD_ACT_VF   =  T%YSD_ACT_VF
  SD_VP        => T%SD_VP
  YSD_VPD      =  T%YSD_VPD
  YSD_VP       =  T%YSD_VP
  YSD_ACT_VP   =  T%YSD_ACT_VP
  SD_VV        => T%SD_VV
  YSD_VVD      =  T%YSD_VVD
  YSD_VV       =  T%YSD_VV
  YSD_ACT_VV   =  T%YSD_ACT_VV
  SD_VN        => T%SD_VN
  YSD_VND      =  T%YSD_VND
  YSD_VN       =  T%YSD_VN
  YSD_ACT_VN   =  T%YSD_ACT_VN
  SD_VH        => T%SD_VH
  YSD_VHD      =  T%YSD_VHD
  YSD_VH       =  T%YSD_VH
  YSD_ACT_VH   =  T%YSD_ACT_VH
  SD_VA        => T%SD_VA
  YSD_VAD      =  T%YSD_VAD
  YSD_VA       =  T%YSD_VA
  YSD_ACT_VA   =  T%YSD_ACT_VA
  SD_VC        => T%SD_VC
  YSD_VCD      =  T%YSD_VCD
  YSD_VC       =  T%YSD_VC
  YSD_ACT_VC   =  T%YSD_ACT_VC
  SD_V2        => T%SD_V2
  YSD_V2D      =  T%YSD_V2D 
  YSD_V2       =  T%YSD_V2 
  YSD_ACT_V2   =  T%YSD_ACT_V2
  SD_V3        => T%SD_V3
  YSD_V3D      =  T%YSD_V3D 
  YSD_V3       =  T%YSD_V3 
  YSD_ACT_V3   =  T%YSD_ACT_V3
  SD_VD        => T%SD_VD
  YSD_VDD      =  T%YSD_VDD
  YSD_VD       =  T%YSD_VD
  YSD_ACT_VD   =  T%YSD_ACT_VD
  SD_WS        => T%SD_WS
  YSD_WSD      =  T%YSD_WSD
  YSD_WS       =  T%YSD_WS
  YSD_ACT_WS   =  T%YSD_ACT_WS
  SD_WW        => T%SD_WW
  YSD_WWD      =  T%YSD_WWD
  YSD_WW       =  T%YSD_WW
  YSD_ACT_WW   =  T%YSD_ACT_WW
  SD_VX        => T%SD_VX
  YSD_VXD      =  T%YSD_VXD
  YSD_VX       =  T%YSD_VX
  YSD_ACT_VX   =  T%YSD_ACT_VX
  SD_XA        => T%SD_XA
  YSD_XAD      =  T%YSD_XAD
  YSD_XA       =  T%YSD_XA
  SD_X2        => T%SD_X2
  YSD_X2D      =  T%YSD_X2D
  YSD_X2       =  T%YSD_X2
  SD_SFL       => T%SD_SFL
  YSD_SFLD     =  T%YSD_SFLD
  YSD_SFL      =  T%YSD_SFL
  SD_SFO       => T%SD_SFO
  YSD_SFOD     =  T%YSD_SFOD
  YSD_SFO      =  T%YSD_SFO

END SUBROUTINE SET_SURF

!=========================================================================

SUBROUTINE SAVE_SURF(T)

  IMPLICIT NONE
  TYPE(TYPE_SURF), INTENT(OUT) :: T

  T%NSURF        = NSURF
  T%NSURFL       = NSURFL
  T%NDIMSURF     = NDIMSURF
  T%NDIMSURFL    = NDIMSURFL
  T%NPROGSURF    = NPROGSURF
  T%NPROGSURFL   = NPROGSURFL
  T%NOFFTRAJ     = NOFFTRAJ
  T%NOFFTRAJ_CST = NOFFTRAJ_CST
  T%NPTRSURF     = NPTRSURF
  T%NSTRAJGRIB   = NSTRAJGRIB

  T%YDUPD = YDUPD

  ! pronostic groups:
  T%SP_SB        => SP_SB
  T%YSP_SBD      =  YSP_SBD
  T%YSP_SB       =  YSP_SB
  T%YSP_ACT_SB   =  YSP_ACT_SB
  T%SP_SG        => SP_SG
  T%YSP_SGD      =  YSP_SGD
  T%YSP_SG       =  YSP_SG
  T%YSP_ACT_SG   =  YSP_ACT_SG
  T%SP_RR        => SP_RR
  T%YSP_RRD      =  YSP_RRD
  T%YSP_RR       =  YSP_RR
  T%YSP_ACT_RR   =  YSP_ACT_RR
  T%SP_CL        => SP_CL
  T%YSP_CLD      =  YSP_CLD
  T%YSP_CL       =  YSP_CL
  T%YSP_ACT_CL   =  YSP_ACT_CL
  T%SP_OM        => SP_OM
  T%YSP_OMD      =  YSP_OMD 
  T%YSP_OM       =  YSP_OM
  T%YSP_ACT_OM   =  YSP_ACT_OM
  T%SP_EP        => SP_EP
  T%YSP_EPD      =  YSP_EPD
  T%YSP_EP       =  YSP_EP 
  T%YSP_ACT_EP   =  YSP_ACT_EP
  T%SP_X2        => SP_X2
  T%YSP_X2D      =  YSP_X2D
  T%YSP_X2       =  YSP_X2
  T%YSP_ACT_X2   =  YSP_ACT_X2
  T%SP_CI        => SP_CI
  T%YSP_CID      =  YSP_CID
  T%YSP_CI       =  YSP_CI
  T%YSP_ACT_CI   =  YSP_ACT_CI

  ! diagnostic groups:
  T%SD_VF        => SD_VF
  T%YSD_VFD      =  YSD_VFD
  T%YSD_VF       =  YSD_VF
  T%YSD_ACT_VF   =  YSD_ACT_VF
  T%SD_VP        => SD_VP
  T%YSD_VPD      =  YSD_VPD
  T%YSD_VP       =  YSD_VP
  T%YSD_ACT_VP   =  YSD_ACT_VP
  T%SD_VV        => SD_VV
  T%YSD_VVD      =  YSD_VVD
  T%YSD_VV       =  YSD_VV
  T%YSD_ACT_VV   =  YSD_ACT_VV
  T%SD_VN        => SD_VN
  T%YSD_VND      =  YSD_VND
  T%YSD_VN       =  YSD_VN
  T%YSD_ACT_VN   =  YSD_ACT_VN
  T%SD_VH        => SD_VH
  T%YSD_VHD      =  YSD_VHD
  T%YSD_VH       =  YSD_VH
  T%YSD_ACT_VH   =  YSD_ACT_VH
  T%SD_VA        => SD_VA
  T%YSD_VAD      =  YSD_VAD
  T%YSD_VA       =  YSD_VA
  T%YSD_ACT_VA   =  YSD_ACT_VA
  T%SD_VC        => SD_VC
  T%YSD_VCD      =  YSD_VCD
  T%YSD_VC       =  YSD_VC
  T%YSD_ACT_VC   =  YSD_ACT_VC
  T%SD_V2        => SD_V2
  T%YSD_V2D      =  YSD_V2D 
  T%YSD_V2       =  YSD_V2 
  T%YSD_ACT_V2   =  YSD_ACT_V2
  T%SD_V3        => SD_V3
  T%YSD_V3D      =  YSD_V3D 
  T%YSD_V3       =  YSD_V3 
  T%YSD_ACT_V3   =  YSD_ACT_V3
  T%SD_VD        => SD_VD
  T%YSD_VDD      =  YSD_VDD
  T%YSD_VD       =  YSD_VD
  T%YSD_ACT_VD   =  YSD_ACT_VD
  T%SD_WS        => SD_WS
  T%YSD_WSD      =  YSD_WSD
  T%YSD_WS       =  YSD_WS
  T%YSD_ACT_WS   =  YSD_ACT_WS
  T%SD_WW        => SD_WW
  T%YSD_WWD      =  YSD_WWD
  T%YSD_WW       =  YSD_WW
  T%YSD_ACT_WW   =  YSD_ACT_WW
  T%SD_VX        => SD_VX
  T%YSD_VXD      =  YSD_VXD
  T%YSD_VX       =  YSD_VX
  T%YSD_ACT_VX   =  YSD_ACT_VX
  T%SD_XA        => SD_XA
  T%YSD_XAD      =  YSD_XAD
  T%YSD_XA       =  YSD_XA
  T%SD_X2        => SD_X2
  T%YSD_X2D      =  YSD_X2D
  T%YSD_X2       =  YSD_X2
  T%SD_SFL       => SD_SFL
  T%YSD_SFLD     =  YSD_SFLD
  T%YSD_SFL      =  YSD_SFL
  T%SD_SFO       => SD_SFO
  T%YSD_SFOD     =  YSD_SFOD
  T%YSD_SFO      =  YSD_SFO

END SUBROUTINE SAVE_SURF

END MODULE SURFACE_FIELDS_MIX
