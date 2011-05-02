!######################
MODULE MODD_PACK_ISBA
!######################
!
!!****  *MODD_PACK_ISBA - declaration of packed surface parameters for ISBA scheme
!!
!!    PURPOSE
!!    -------
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!	A. Boone   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       20/09/02
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_TYPE_DATE_SURF      
!
IMPLICIT NONE
!-------------------------------------------------------------------------------
!
! Mask and number of grid elements containing patches/tiles:
!
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_VEGTYPE_PATCH ! fraction of each vegetation type for
!                                                      ! each vegetation unit/patch              (-)
!
! General surface parameters:
!
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_SSO_SLOPE     ! orography slope within the grid mesh    (-)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_LAT           ! latitude    (-)
!
! Subgrid orography parameters
!
REAL, DIMENSION(:), ALLOCATABLE :: XP_AOSIP,XP_AOSIM,XP_AOSJP,XP_AOSJM
! directional A/S quantities in 4 coordinate directions
! (IP: i index up;  IM: i index down;  JP: j index up;  JM: j index down)
! They are used in soil routines to compute effective roughness length
!
REAL, DIMENSION(:), ALLOCATABLE :: XP_HO2IP,XP_HO2IM,XP_HO2JP,XP_HO2JM
! directional h/2 quantities in 4 coordinate directions
! (IP: i index up;  IM: i index down;  JP: j index up;  JM: j index down)
! They are used in soil routines to compute effective roughness length
!
REAL, DIMENSION(:), ALLOCATABLE :: XP_Z0EFFIP,XP_Z0EFFIM,XP_Z0EFFJP,XP_Z0EFFJM
! directional total roughness lenghts in 4 coordinate directions
! (IP: i index up;  IM: i index down;  JP: j index up;  JM: j index down)
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_Z0REL         ! relief roughness length                 (m)

!
! Input Parameters:
!
! - bare soil:
!
REAL, ALLOCATABLE, DIMENSION(:,:) :: XP_CLAY         ! clay fraction profile                   (-)
REAL, ALLOCATABLE, DIMENSION(:,:) :: XP_SAND         ! sand fraction profile                   (-)

REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBNIR_DRY     ! near-infra-red albedo of dry soil       (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBVIS_DRY     ! visible albedo of dry soil              (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBUV_DRY      ! UV albedo of dry soil                   (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBNIR_WET     ! near-infra-red albedo of wet soil       (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBVIS_WET     ! visible albedo of wet soil              (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBUV_WET      ! UV albedo of wet soil                   (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBNIR_SOIL    ! near-infra-red albedo of wet soil       (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBVIS_SOIL    ! visible albedo of soil                  (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBUV_SOIL     ! UV albedo of soil                       (-)
!
! - vegetation + bare soil:
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_Z0_O_Z0H       ! ratio of surface roughness lengths
!                                                    ! (momentum to heat)                      (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBNIR         ! near-infra-red albedo                   (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBVIS         ! visible albedo                          (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBUV          ! UV albedo                               (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_EMIS           ! snow-free surface emissivity                      (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_Z0             ! snow-free surface roughness length                (m)
!
! - vegetation :
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBNIR_VEG     ! near-infra-red albedo of vegetation     (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBVIS_VEG     ! visible albedo of vegetation            (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBUV_VEG      ! UV albedo of vegetation                 (-)
!
!
! - vegetation: default option (Jarvis) and general parameters:
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_VEG            ! vegetation cover fraction               (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_WRMAX_CF       ! coefficient for maximum water 
!                                                    ! interception 
!                                                    ! storage capacity on the vegetation      (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RSMIN          ! minimum stomatal resistance             (s/m)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_GAMMA          ! coefficient for the calculation
!                                                    ! of the surface stomatal
!                                                    ! resistance
REAL, ALLOCATABLE, DIMENSION(:) :: XP_CV             ! vegetation thermal inertia coefficient  (K m2/J)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RGL            ! maximum solar radiation
!                                                    ! usable in photosynthesis                (W/m2)
REAL, ALLOCATABLE, DIMENSION(:,:) :: XP_ROOTFRAC     ! root fraction profile ('DIF' option)
!
! - vegetation: Ags parameters ('AGS', 'LAI', 'AST', 'LST', 'NIT' options)
!
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_BSLAI      ! ratio d(biomass)/d(lai)                 (kg/m2)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_LAIMIN     ! minimum LAI (Leaf Area Index)           (m2/m2)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_SEFOLD     ! e-folding time for senescence           (s)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_H_TREE     ! height of trees                         (m)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_ANF        ! total assimilation over canopy          (
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_PSTF       ! total photosynthesis over canopy        (
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_ANMAX      ! maximum photosynthesis rate             (
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_FZERO      ! ideal value of F, no photo- 
!                                                   ! respiration or saturation deficit       (
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_EPSO       ! maximum initial quantum use             
!                                                   ! efficiency                              (mg J-1 PAR)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_GAMM       ! CO2 conpensation concentration          (ppm)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_QDGAMM     ! Q10 function for CO2 conpensation 
!                                                   ! concentration                           (-)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_GMES       ! mesophyll conductance                   (m s-1)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_RE25       ! Ecosystem respiration parameter         (kg/kg.m.s-1)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_QDGMES     ! Q10 function for mesophyll conductance  (-)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_T1GMES     ! reference temperature for computing 
!                                                   ! compensation concentration function for 
!                                                   ! mesophyll conductance: minimum
!                                                   ! temperature                             (K)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_T2GMES     ! reference temperature for computing 
!                                                   ! compensation concentration function for 
!                                                   ! mesophyll conductance: maximum
!                                                   ! temperature                             (K)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_AMAX       ! leaf photosynthetic capacity            (mg m-2 s-1)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_QDAMAX     ! Q10 function for leaf photosynthetic 
!                                                   ! capacity                                (-)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_T1AMAX     ! reference temperature for computing 
!                                                   ! compensation concentration function for 
!                                                   ! leaf photosynthetic capacity: minimum
!                                                   ! temperature                             (K)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_T2AMAX     ! reference temperature for computing 
!                                                   ! compensation concentration function for 
!                                                   ! leaf photosynthetic capacity: maximum
!                                                   ! temperature                             (K)
!
! - vegetation: Ags Stress parameters ('AST', 'LST', 'NIT' options)
!
LOGICAL, ALLOCATABLE, DIMENSION(:) :: LP_STRESS      ! vegetation response type to water
!                                                    ! stress (true:defensive false:offensive) (-)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_F2I         ! critical normilized soil water 
!                                                    ! content for stress parameterisation
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_GC          ! cuticular conductance                   (m s-1)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_AH          ! coefficients for herbaceous water stress 
!                                                    ! response (offensive or defensive)       (log(mm/s))
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_BH          ! coefficients for herbaceous water stress 
!                                                    ! response (offensive or defensive)       (-)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_DMAX        ! maximum air saturation deficit
!                                                    ! tolerate by vegetation                  (kg/kg)
!
! - vegetation: Ags Nitrogen-model parameters ('NIT' option)
!
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_CE_NITRO      ! leaf aera ratio sensitivity to 
!                                                      ! nitrogen concentration                (m2/kg)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_CF_NITRO      ! lethal minimum value of leaf area
!                                                      ! ratio                                 (m2/kg)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_CNA_NITRO     ! nitrogen concentration of active 
!                                                      ! biomass                               (kg/kg)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_BSL_INIT_NITRO! biomass/LAI ratio from nitrogen 
!                                                      ! decline theory                        (kg/m2)
!
! - soil: primary parameters
!
REAL, ALLOCATABLE, DIMENSION(:)      :: XP_RUNOFFB     ! sub-grid surface runoff slope parameter (-)
REAL, ALLOCATABLE, DIMENSION(:)      :: XP_WDRAIN      ! continuous drainage parameter           (-)
REAL, ALLOCATABLE, DIMENSION(:)      :: XP_TAUICE      ! soil freezing characteristic timescale  (s)
REAL, ALLOCATABLE, DIMENSION(:)      :: XP_GAMMAT      ! 'Force-Restore' timescale when using a
!                                                      ! prescribed lower boundary temperature   (1/days)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_DG            ! soil layer thicknesses                  (m)
!                                                      ! NOTE: in Force-Restore mode, the 
!                                                      ! uppermost layer thickness is superficial
!                                                      ! and is only explicitly used for soil 
!                                                      ! water phase changes                     (m)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_RUNOFFD       ! depth over which sub-grid runoff is
!                                                      ! computed: in Force-Restore this is the
!                                                      ! total soil column ('2-L'), or root zone
!                                                      ! ('3-L'). For the 'DIF' option, it can
!                                                      ! be any depth within soil column         (m)
!
! - soil: Secondary parameters: hydrology
!
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_C1SAT       ! 'Force-Restore' C1 coefficient at 
!                                                    ! saturation                              (-)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_C2REF       ! 'Force-Restore' reference value of C2   (-)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_C3          ! 'Force-Restore' C3 drainage coefficient (m)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_C4B         ! 'Force-Restore' sub-surface vertical 
!                                                    ! diffusion coefficient (slope parameter) (-)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_C4REF       ! 'Force-Restore' sub-surface vertical 
!                                                    ! diffusion coefficient                   (-)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_ACOEF       ! 'Force-Restore' surface vertical 
!                                                    ! diffusion coefficient                   (-)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_PCOEF       ! 'Force-Restore' surface vertical 
!                                                    ! diffusion coefficient                   (-)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_WFC         ! field capacity volumetric water content
!                                                    ! profile                                 (m3/m3)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_WWILT       ! wilting point volumetric water content 
!                                                    ! profile                                 (m3/m3)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_WSAT        ! porosity profile                        (m3/m3) 
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_BCOEF       ! soil water CH78 b-parameter             (-)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_CONDSAT     ! hydraulic conductivity at saturation    (m/s)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_MPOTSAT     ! matric potential at saturation          (m)
!
! - soil: Secondary parameters: thermal 
!
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_CGSAT       ! soil thermal inertia coefficient at 
!                                                    ! saturation                              (K m2/J)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_HCAPSOIL    ! soil heat capacity                      (J/K/m3)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_CONDDRY     ! soil dry thermal conductivity           (W/m/K)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_CONDSLD     ! soil solids thermal conductivity        (W/m/K)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_TDEEP       ! prescribed deep soil temperature 
!                                                    ! (optional)                              (K)
! Prognostic variables:
!
! - Snow Cover:
!
REAL,  ALLOCATABLE, DIMENSION(:,:) :: XP_SNOWSWE     ! snow (& liq. water) content             (kg/m2)
REAL,  ALLOCATABLE, DIMENSION(:,:) :: XP_SNOWHEAT    ! heat content                            (J/m2)
REAL,  ALLOCATABLE, DIMENSION(:,:) :: XP_SNOWRHO     ! density                                 (kg m-3)
REAL,  ALLOCATABLE, DIMENSION(:)   :: XP_SNOWALB     ! albedo                                  (-)
REAL,  ALLOCATABLE, DIMENSION(:)   :: XP_SNOWEMIS    ! snow emissivity (ISBA-ES:3-L)           (-)
!
! - Soil and vegetation heat and water:
!
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_WR         ! liquid water retained on the
!                                                    ! foliage of the vegetation
!                                                    ! canopy                                  (kg/m2)
REAL, ALLOCATABLE, DIMENSION(:,:)   :: XP_TG         ! surface and sub-surface soil 
!                                                    ! temperature profile                     (K)
REAL, ALLOCATABLE, DIMENSION(:,:)   :: XP_WG         ! soil volumetric water content profile   (m3/m3)
REAL, ALLOCATABLE, DIMENSION(:,:)   :: XP_WGI        ! soil liquid water equivalent volumetric 
!                                                    ! ice content profile                     (m3/m3)
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_RESA       ! aerodynamic resistance                  (s/m)
!
! - Vegetation: Ags Prognostic (YPHOTO = ('LAI', 'LST', or 'NIT') or prescribed (YPHOTO='NON', 'AGS' or 'LST')
!
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_LAI        ! Leaf Area Index                         (m2/m2)
!
! - Vegetation: Ags Prognostic (YPHOTO = 'LAI', 'LST', 'AGS' or 'LST')
!
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_AN         ! net CO2 assimilation                    (mg/m2/s)
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_PST        ! photosynthesis                          (mg/m2/s)
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_ANDAY      ! daily net CO2 assimilation              (mg/m2)
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_ANFM       ! maximum leaf assimilation               (mg/m2/s)
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_LE         ! evapotranspiration                      (W/m2)
!
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_GPP        ! Gross primary production
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_RDK        ! Dark Respiration
!
! - Vegetation (Ags 'NIT' option):
!
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_RESPBSTR        ! respiration of above-ground 
!                                                         ! structural biomass                   (kg/m2/s)
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_RESPBSTR2       ! respiration of deep structural 
!                                                         ! biomass                              (kg/m2/s)
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_BIOMASSTR2_LAST ! dry below-ground structural biomass 
!                                                         ! of previous day                      (kg/m2) 
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_BIOMASSTR2      ! dry below-ground structural biomass  (kg/m2)
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_BIOMASS_LAST    ! dry above-ground active biomass of 
!                                                         ! previous day                         (kg/m2)
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_BIOMASSTR_LAST  ! total dry above-ground active biomass of 
!                                                         ! previous day                         (kg/m2)
! - Irrigation
!
LOGICAL, ALLOCATABLE, DIMENSION(:)     :: XP_LIRRIGATE    ! high level switch for irrigation
LOGICAL, ALLOCATABLE, DIMENSION(:)     :: XP_LIRRIDAY     ! flag used for daily irrigation stage
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_THRESHOLD    ! threshold for stages
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_WATSUP       ! water supply
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_IRRIG        ! fraction of irrigated vegetation
TYPE(DATE_TIME), DIMENSION(:), POINTER :: TP_SEED         ! seeding date
TYPE(DATE_TIME), DIMENSION(:), POINTER :: TP_REAP         ! reaping date
!                                                         ! previous day                         (kg/m2)
! - SGH scheme
!
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_D_ICE     !depth of the soil column for the calculation
!                                                       of the frozen soil fraction (m)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_KSAT_ICE  !hydraulic conductivity at saturation
!                                                       over frozen area (m s-1)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_FSAT      !Topmodel saturated fraction
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_MUF       !Rainfall surface fraction 
!                                                         ! previous day                         (kg/m2)
! - Flood scheme
!
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_FFLOOD  ! Grdi-cell flood fraction           (-)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_HFLOOD  ! Floodplains height                 (m)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_Z0FLOOD ! Floodplains roughness length
!
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_CPS, XP_LVTT, XP_LSTT
!
END MODULE MODD_PACK_ISBA

