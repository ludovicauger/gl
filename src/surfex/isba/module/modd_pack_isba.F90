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
!!      A.L. Gibelin    04/2009 : BIOMASS and RESP_BIOMASS arrays 
!!      A.L. Gibelin    04/2009 : TAU_WOOD for NCB option 
!!      A.L. Gibelin    05/2009 : Add carbon spinup
!!      A.L. Gibelin    06/2009 : Soil carbon variables for CNT option
!!      A.L. Gibelin    07/2009 : Suppress RDK and transform GPP as a diagnostic
!!      A.L. Gibelin    07/2009 : Suppress PPST and PPSTF as outputs
!!
!-------------------------------------------------------------------------------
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
!$OMP THREADPRIVATE(XP_VEGTYPE_PATCH)
!                                                      ! each vegetation unit/patch              (-)
!
! General surface parameters:
!
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_SSO_SLOPE     ! orography slope within the grid mesh    (-)
!$OMP THREADPRIVATE(XP_SSO_SLOPE)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_LAT           ! latitude    (-)
!$OMP THREADPRIVATE(XP_LAT)
!
! Subgrid orography parameters
!
REAL, DIMENSION(:), ALLOCATABLE :: XP_AOSIP,XP_AOSIM,XP_AOSJP,XP_AOSJM
!$OMP THREADPRIVATE(XP_AOSIP, XP_AOSIM, XP_AOSJP, XP_AOSJM)
! directional A/S quantities in 4 coordinate directions
! (IP: i index up;  IM: i index down;  JP: j index up;  JM: j index down)
! They are used in soil routines to compute effective roughness length
!
REAL, DIMENSION(:), ALLOCATABLE :: XP_HO2IP,XP_HO2IM,XP_HO2JP,XP_HO2JM
!$OMP THREADPRIVATE(XP_HO2IP, XP_HO2IM, XP_HO2JP, XP_HO2JM)
! directional h/2 quantities in 4 coordinate directions
! (IP: i index up;  IM: i index down;  JP: j index up;  JM: j index down)
! They are used in soil routines to compute effective roughness length
!
REAL, DIMENSION(:), ALLOCATABLE :: XP_Z0EFFIP,XP_Z0EFFIM,XP_Z0EFFJP,XP_Z0EFFJM
!$OMP THREADPRIVATE(XP_Z0EFFIP, XP_Z0EFFIM, XP_Z0EFFJP, XP_Z0EFFJM)
! directional total roughness lenghts in 4 coordinate directions
! (IP: i index up;  IM: i index down;  JP: j index up;  JM: j index down)
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_Z0REL         ! relief roughness length                 (m)
!$OMP THREADPRIVATE(XP_Z0REL)

!
! Input Parameters:
!
! - bare soil:
!
REAL, ALLOCATABLE, DIMENSION(:,:) :: XP_CLAY         ! clay fraction profile                   (-)
!$OMP THREADPRIVATE(XP_CLAY)
REAL, ALLOCATABLE, DIMENSION(:,:) :: XP_SAND         ! sand fraction profile                   (-)
!$OMP THREADPRIVATE(XP_SAND)

REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBNIR_DRY     ! near-infra-red albedo of dry soil       (-)
!$OMP THREADPRIVATE(XP_ALBNIR_DRY)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBVIS_DRY     ! visible albedo of dry soil              (-)
!$OMP THREADPRIVATE(XP_ALBVIS_DRY)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBUV_DRY      ! UV albedo of dry soil                   (-)
!$OMP THREADPRIVATE(XP_ALBUV_DRY)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBNIR_WET     ! near-infra-red albedo of wet soil       (-)
!$OMP THREADPRIVATE(XP_ALBNIR_WET)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBVIS_WET     ! visible albedo of wet soil              (-)
!$OMP THREADPRIVATE(XP_ALBVIS_WET)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBUV_WET      ! UV albedo of wet soil                   (-)
!$OMP THREADPRIVATE(XP_ALBUV_WET)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBNIR_SOIL    ! near-infra-red albedo of wet soil       (-)
!$OMP THREADPRIVATE(XP_ALBNIR_SOIL)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBVIS_SOIL    ! visible albedo of soil                  (-)
!$OMP THREADPRIVATE(XP_ALBVIS_SOIL)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBUV_SOIL     ! UV albedo of soil                       (-)
!$OMP THREADPRIVATE(XP_ALBUV_SOIL)
!
! - vegetation + bare soil:
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_Z0_O_Z0H       ! ratio of surface roughness lengths
!$OMP THREADPRIVATE(XP_Z0_O_Z0H)
!                                                    ! (momentum to heat)                      (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBNIR         ! near-infra-red albedo                   (-)
!$OMP THREADPRIVATE(XP_ALBNIR)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBVIS         ! visible albedo                          (-)
!$OMP THREADPRIVATE(XP_ALBVIS)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBUV          ! UV albedo                               (-)
!$OMP THREADPRIVATE(XP_ALBUV)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_EMIS           ! snow-free surface emissivity                      (-)
!$OMP THREADPRIVATE(XP_EMIS)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_Z0             ! snow-free surface roughness length                (m)
!$OMP THREADPRIVATE(XP_Z0)
!
! - vegetation :
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBNIR_VEG     ! near-infra-red albedo of vegetation     (-)
!$OMP THREADPRIVATE(XP_ALBNIR_VEG)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBVIS_VEG     ! visible albedo of vegetation            (-)
!$OMP THREADPRIVATE(XP_ALBVIS_VEG)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBUV_VEG      ! UV albedo of vegetation                 (-)
!$OMP THREADPRIVATE(XP_ALBUV_VEG)
!
!
! - vegetation: default option (Jarvis) and general parameters:
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_VEG            ! vegetation cover fraction               (-)
!$OMP THREADPRIVATE(XP_VEG)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_WRMAX_CF       ! coefficient for maximum water 
!$OMP THREADPRIVATE(XP_WRMAX_CF)
!                                                    ! interception 
!                                                    ! storage capacity on the vegetation      (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RSMIN          ! minimum stomatal resistance             (s/m)
!$OMP THREADPRIVATE(XP_RSMIN)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_GAMMA          ! coefficient for the calculation
!$OMP THREADPRIVATE(XP_GAMMA)
!                                                    ! of the surface stomatal
!                                                    ! resistance
REAL, ALLOCATABLE, DIMENSION(:) :: XP_CV             ! vegetation thermal inertia coefficient  (K m2/J)
!$OMP THREADPRIVATE(XP_CV)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RGL            ! maximum solar radiation
!$OMP THREADPRIVATE(XP_RGL)
!                                                    ! usable in photosynthesis                (W/m2)
REAL, ALLOCATABLE, DIMENSION(:,:) :: XP_ROOTFRAC     ! root fraction profile ('DIF' option)
!$OMP THREADPRIVATE(XP_ROOTFRAC)
!
! - vegetation: Ags parameters ('AGS', 'LAI', 'AST', 'LST', 'NIT', 'NCB' options)
!
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_BSLAI      ! ratio d(biomass)/d(lai)                 (kg/m2)
!$OMP THREADPRIVATE(XP_BSLAI)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_LAIMIN     ! minimum LAI (Leaf Area Index)           (m2/m2)
!$OMP THREADPRIVATE(XP_LAIMIN)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_SEFOLD     ! e-folding time for senescence           (s)
!$OMP THREADPRIVATE(XP_SEFOLD)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_H_TREE     ! height of trees                         (m)
!$OMP THREADPRIVATE(XP_H_TREE)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_ANF        ! total assimilation over canopy          (
!$OMP THREADPRIVATE(XP_ANF)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_ANMAX      ! maximum photosynthesis rate             (
!$OMP THREADPRIVATE(XP_ANMAX)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_FZERO      ! ideal value of F, no photo- 
!$OMP THREADPRIVATE(XP_FZERO)
!                                                   ! respiration or saturation deficit       (
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_EPSO       ! maximum initial quantum use             
!$OMP THREADPRIVATE(XP_EPSO)
!                                                   ! efficiency                              (mg J-1 PAR)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_GAMM       ! CO2 conpensation concentration          (ppmv)
!$OMP THREADPRIVATE(XP_GAMM)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_QDGAMM     ! Q10 function for CO2 conpensation 
!$OMP THREADPRIVATE(XP_QDGAMM)
!                                                   ! concentration                           (-)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_GMES       ! mesophyll conductance                   (m s-1)
!$OMP THREADPRIVATE(XP_GMES)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_RE25       ! Ecosystem respiration parameter         (kg m-2 s-1)
!$OMP THREADPRIVATE(XP_RE25)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_QDGMES     ! Q10 function for mesophyll conductance  (-)
!$OMP THREADPRIVATE(XP_QDGMES)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_T1GMES     ! reference temperature for computing 
!$OMP THREADPRIVATE(XP_T1GMES)
!                                                   ! compensation concentration function for 
!                                                   ! mesophyll conductance: minimum
!                                                   ! temperature                             (K)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_T2GMES     ! reference temperature for computing 
!$OMP THREADPRIVATE(XP_T2GMES)
!                                                   ! compensation concentration function for 
!                                                   ! mesophyll conductance: maximum
!                                                   ! temperature                             (K)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_AMAX       ! leaf photosynthetic capacity            (kg m-2 s-1)
!$OMP THREADPRIVATE(XP_AMAX)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_QDAMAX     ! Q10 function for leaf photosynthetic 
!$OMP THREADPRIVATE(XP_QDAMAX)
!                                                   ! capacity                                (-)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_T1AMAX     ! reference temperature for computing 
!$OMP THREADPRIVATE(XP_T1AMAX)
!                                                   ! compensation concentration function for 
!                                                   ! leaf photosynthetic capacity: minimum
!                                                   ! temperature                             (K)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_T2AMAX     ! reference temperature for computing 
!$OMP THREADPRIVATE(XP_T2AMAX)
!                                                   ! compensation concentration function for 
!                                                   ! leaf photosynthetic capacity: maximum
!                                                   ! temperature                             (K)
!
! - vegetation: Ags Stress parameters ('AST', 'LST', 'NIT', 'NCB' options)
!
LOGICAL, ALLOCATABLE, DIMENSION(:) :: LP_STRESS      ! vegetation response type to water
!$OMP THREADPRIVATE(LP_STRESS)
!                                                    ! stress (true:defensive false:offensive) (-)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_F2I         ! critical normilized soil water 
!$OMP THREADPRIVATE(XP_F2I)
!                                                    ! content for stress parameterisation
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_GC          ! cuticular conductance                   (m s-1)
!$OMP THREADPRIVATE(XP_GC)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_AH          ! coefficients for herbaceous water stress 
!$OMP THREADPRIVATE(XP_AH)
!                                                    ! response (offensive or defensive)       (log(mm/s))
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_BH          ! coefficients for herbaceous water stress 
!$OMP THREADPRIVATE(XP_BH)
!                                                    ! response (offensive or defensive)       (-)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_TAU_WOOD    ! residence time in woody biomass         (s)
!$OMP THREADPRIVATE(XP_TAU_WOOD)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_DMAX        ! maximum air saturation deficit
!$OMP THREADPRIVATE(XP_DMAX)
!                                                    ! tolerate by vegetation                  (kg/kg)
!
! - vegetation: Ags Nitrogen-model parameters ('NIT', 'NCB' option)
!
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_CE_NITRO      ! leaf aera ratio sensitivity to 
!$OMP THREADPRIVATE(XP_CE_NITRO)
!                                                      ! nitrogen concentration                (m2/kg)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_CF_NITRO      ! lethal minimum value of leaf area
!$OMP THREADPRIVATE(XP_CF_NITRO)
!                                                      ! ratio                                 (m2/kg)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_CNA_NITRO     ! nitrogen concentration of active 
!$OMP THREADPRIVATE(XP_CNA_NITRO)
!                                                      ! biomass                               (kg/kg)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_BSLAI_NITRO! biomass/LAI ratio from nitrogen 
!$OMP THREADPRIVATE(XP_BSLAI_NITRO)
!                                                      ! decline theory                        (kg/m2)
!
! - soil: primary parameters
!
REAL, ALLOCATABLE, DIMENSION(:)      :: XP_RUNOFFB     ! sub-grid surface runoff slope parameter (-)
!$OMP THREADPRIVATE(XP_RUNOFFB)
REAL, ALLOCATABLE, DIMENSION(:)      :: XP_WDRAIN      ! continuous drainage parameter           (-)
!$OMP THREADPRIVATE(XP_WDRAIN)
REAL, ALLOCATABLE, DIMENSION(:)      :: XP_TAUICE      ! soil freezing characteristic timescale  (s)
!$OMP THREADPRIVATE(XP_TAUICE)
REAL, ALLOCATABLE, DIMENSION(:)      :: XP_GAMMAT      ! 'Force-Restore' timescale when using a
!$OMP THREADPRIVATE(XP_GAMMAT)
!                                                      ! prescribed lower boundary temperature   (1/days)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_DG            ! soil layer thicknesses                  (m)
!$OMP THREADPRIVATE(XP_DG)
!                                                      ! NOTE: in Force-Restore mode, the 
!                                                      ! uppermost layer thickness is superficial
!                                                      ! and is only explicitly used for soil 
!                                                      ! water phase changes                     (m)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_RUNOFFD       ! depth over which sub-grid runoff is
!$OMP THREADPRIVATE(XP_RUNOFFD)
!                                                      ! computed: in Force-Restore this is the
!                                                      ! total soil column ('2-L'), or root zone
!                                                      ! ('3-L'). For the 'DIF' option, it can
!                                                      ! be any depth within soil column         (m)
!
! - soil: Secondary parameters: hydrology
!
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_C1SAT       ! 'Force-Restore' C1 coefficient at 
!$OMP THREADPRIVATE(XP_C1SAT)
!                                                    ! saturation                              (-)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_C2REF       ! 'Force-Restore' reference value of C2   (-)
!$OMP THREADPRIVATE(XP_C2REF)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_C3          ! 'Force-Restore' C3 drainage coefficient (m)
!$OMP THREADPRIVATE(XP_C3)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_C4B         ! 'Force-Restore' sub-surface vertical 
!$OMP THREADPRIVATE(XP_C4B)
!                                                    ! diffusion coefficient (slope parameter) (-)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_C4REF       ! 'Force-Restore' sub-surface vertical 
!$OMP THREADPRIVATE(XP_C4REF)
!                                                    ! diffusion coefficient                   (-)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_ACOEF       ! 'Force-Restore' surface vertical 
!$OMP THREADPRIVATE(XP_ACOEF)
!                                                    ! diffusion coefficient                   (-)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_PCOEF       ! 'Force-Restore' surface vertical 
!$OMP THREADPRIVATE(XP_PCOEF)
!                                                    ! diffusion coefficient                   (-)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_WFC         ! field capacity volumetric water content
!$OMP THREADPRIVATE(XP_WFC)
!                                                    ! profile                                 (m3/m3)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_WWILT       ! wilting point volumetric water content 
!$OMP THREADPRIVATE(XP_WWILT)
!                                                    ! profile                                 (m3/m3)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_WSAT        ! porosity profile                        (m3/m3) 
!$OMP THREADPRIVATE(XP_WSAT)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_BCOEF       ! soil water CH78 b-parameter             (-)
!$OMP THREADPRIVATE(XP_BCOEF)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_CONDSAT     ! hydraulic conductivity at saturation    (m/s)
!$OMP THREADPRIVATE(XP_CONDSAT)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_MPOTSAT     ! matric potential at saturation          (m)
!$OMP THREADPRIVATE(XP_MPOTSAT)
!
! - soil: Secondary parameters: thermal 
!
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_CGSAT       ! soil thermal inertia coefficient at 
!$OMP THREADPRIVATE(XP_CGSAT)
!                                                    ! saturation                              (K m2/J)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_HCAPSOIL    ! soil heat capacity                      (J/K/m3)
!$OMP THREADPRIVATE(XP_HCAPSOIL)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_CONDDRY     ! soil dry thermal conductivity           (W/m/K)
!$OMP THREADPRIVATE(XP_CONDDRY)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_CONDSLD     ! soil solids thermal conductivity        (W/m/K)
!$OMP THREADPRIVATE(XP_CONDSLD)
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_TDEEP       ! prescribed deep soil temperature 
!$OMP THREADPRIVATE(XP_TDEEP)
!                                                    ! (optional)                              (K)
! Prognostic variables:
!
! - Snow Cover:
!
REAL,  ALLOCATABLE, DIMENSION(:,:) :: XP_SNOWSWE     ! snow (& liq. water) content             (kg/m2)
!$OMP THREADPRIVATE(XP_SNOWSWE)
REAL,  ALLOCATABLE, DIMENSION(:,:) :: XP_SNOWHEAT    ! heat content                            (J/m2)
!$OMP THREADPRIVATE(XP_SNOWHEAT)
REAL,  ALLOCATABLE, DIMENSION(:,:) :: XP_SNOWRHO     ! density                                 (kg m-3)
!$OMP THREADPRIVATE(XP_SNOWRHO)
REAL,  ALLOCATABLE, DIMENSION(:,:) :: XP_SNOWGRAN1   ! grain parameter 1                       (-)
!$OMP THREADPRIVATE(XP_SNOWGRAN1)
REAL,  ALLOCATABLE, DIMENSION(:,:) :: XP_SNOWGRAN2   ! grain parameter 2                       (-)
!$OMP THREADPRIVATE(XP_SNOWGRAN2)
REAL,  ALLOCATABLE, DIMENSION(:,:) :: XP_SNOWHIST    ! historical parameter                    (-)
!$OMP THREADPRIVATE(XP_SNOWHIST)
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_SNOWAGE     ! Snow grain age                          (days)
!$OMP THREADPRIVATE(XP_SNOWAGE)
REAL,  ALLOCATABLE, DIMENSION(:)   :: XP_SNOWALB     ! albedo                                  (-)
!$OMP THREADPRIVATE(XP_SNOWALB)
REAL,  ALLOCATABLE, DIMENSION(:)   :: XP_SNOWEMIS    ! snow emissivity (ISBA-ES:3-L)           (-)
!$OMP THREADPRIVATE(XP_SNOWEMIS)
!
REAL,  ALLOCATABLE, DIMENSION(:)   :: XP_ICE_STO
!$OMP THREADPRIVATE(XP_ICE_STO)
!
! - Soil and vegetation heat and water:
!
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_WR         ! liquid water retained on the
!$OMP THREADPRIVATE(XP_WR)
!                                                    ! foliage of the vegetation
!                                                    ! canopy                                  (kg/m2)
REAL, ALLOCATABLE, DIMENSION(:,:)   :: XP_TG         ! surface and sub-surface soil 
!$OMP THREADPRIVATE(XP_TG)
!                                                    ! temperature profile                     (K)
REAL, ALLOCATABLE, DIMENSION(:,:)   :: XP_WG         ! soil volumetric water content profile   (m3/m3)
!$OMP THREADPRIVATE(XP_WG)
REAL, ALLOCATABLE, DIMENSION(:,:)   :: XP_WGI        ! soil liquid water equivalent volumetric 
!$OMP THREADPRIVATE(XP_WGI)
!                                                    ! ice content profile                     (m3/m3)
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_RESA       ! aerodynamic resistance                  (s/m)
!$OMP THREADPRIVATE(XP_RESA)
!
! - Vegetation: Ags Prognostic (YPHOTO = 'LAI', 'LST', 'NIT', 'NCB') or prescribed (YPHOTO = 'NON', 'AGS', 'AST')
!
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_LAI        ! Leaf Area Index                         (m2/m2)
!$OMP THREADPRIVATE(XP_LAI)
!
! - Vegetation: Ags Prognostic (YPHOTO = 'AGS', 'LAI', 'AST', 'LST', 'NIT', 'NCB')
!
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_AN         ! net CO2 assimilation                    (mg/m2/s)
!$OMP THREADPRIVATE(XP_AN)
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_ANDAY      ! daily net CO2 assimilation              (mg/m2)
!$OMP THREADPRIVATE(XP_ANDAY)
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_ANFM       ! maximum leaf assimilation               (mg/m2/s)
!$OMP THREADPRIVATE(XP_ANFM)
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_LE         ! evapotranspiration                      (W/m2)
!$OMP THREADPRIVATE(XP_LE)
REAL, ALLOCATABLE, DIMENSION(:)     :: XP_LEI        ! sublimation                             (W/m2)
!$OMP THREADPRIVATE(XP_LEI)
!
! - Vegetation: Ags Prognostic (YPHOTO = 'NIT', 'NCB')
!
REAL, ALLOCATABLE, DIMENSION(:,:)   :: XP_RESP_BIOMASS    ! daily cumulated respiration of 
!$OMP THREADPRIVATE(XP_RESP_BIOMASS)
!                                                         ! biomass                            (kg/m2/s)
REAL, ALLOCATABLE, DIMENSION(:,:)   :: XP_BIOMASS         ! biomass of previous day            (kg/m2) 
!$OMP THREADPRIVATE(XP_BIOMASS)
REAL, ALLOCATABLE, DIMENSION(:,:)   :: XP_INCREASE        ! biomass increase                   (kg/m2/day)
!$OMP THREADPRIVATE(XP_INCREASE)
!
! - Soil carbon (ISBA-CC, YRESPSL = 'CNT')
!
REAL, POINTER, DIMENSION(:,:,:)   :: XP_LITTER            ! litter pools                       (gC/m2)
!$OMP THREADPRIVATE(XP_LITTER)
REAL, POINTER, DIMENSION(:,:)     :: XP_SOILCARB          ! soil carbon pools                  (gC/m2) 
!$OMP THREADPRIVATE(XP_SOILCARB)
REAL, POINTER, DIMENSION(:,:)     :: XP_LIGNIN_STRUC      ! ratio Lignin/Carbon in structural
!$OMP THREADPRIVATE(XP_LIGNIN_STRUC)
!                                                         litter                               (gC/m2)
!
REAL, ALLOCATABLE, DIMENSION(:,:)   :: XP_TURNOVER        ! turnover rates from biomass to litter (gC/m2/s)
!$OMP THREADPRIVATE(XP_TURNOVER)
!
! - Irrigation
!
LOGICAL, ALLOCATABLE, DIMENSION(:)     :: XP_LIRRIGATE    ! high level switch for irrigation
!$OMP THREADPRIVATE(XP_LIRRIGATE)
LOGICAL, ALLOCATABLE, DIMENSION(:)     :: XP_LIRRIDAY     ! flag used for daily irrigation stage
!$OMP THREADPRIVATE(XP_LIRRIDAY)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_THRESHOLD    ! threshold for stages
!$OMP THREADPRIVATE(XP_THRESHOLD)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_WATSUP       ! water supply
!$OMP THREADPRIVATE(XP_WATSUP)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_IRRIG        ! fraction of irrigated vegetation
!$OMP THREADPRIVATE(XP_IRRIG)
TYPE(DATE_TIME), DIMENSION(:), POINTER :: TP_SEED         ! seeding date
!$OMP THREADPRIVATE(TP_SEED)
TYPE(DATE_TIME), DIMENSION(:), POINTER :: TP_REAP         ! reaping date
!$OMP THREADPRIVATE(TP_REAP)
!                                                         ! previous day                         (kg/m2)
! - SGH scheme
!
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_D_ICE     !depth of the soil column for the calculation
!$OMP THREADPRIVATE(XP_D_ICE)
!                                                       of the frozen soil fraction (m)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_KSAT_ICE  !hydraulic conductivity at saturation
!$OMP THREADPRIVATE(XP_KSAT_ICE)
!                                                       over frozen area (m s-1)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_FSAT      !Topmodel saturated fraction
!$OMP THREADPRIVATE(XP_FSAT)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_MUF       !Rainfall surface fraction 
!$OMP THREADPRIVATE(XP_MUF)
!                                                         ! previous day                         (kg/m2)
! - Courant time step properties
!
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_PSN       ! fraction of the grid covered by snow          (-)
!$OMP THREADPRIVATE(XP_PSN)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_PSNG      ! fraction of the the bare ground covered by snow (-)
!$OMP THREADPRIVATE(XP_PSNG)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_PSNV      ! fraction of the the vegetation covered by snow(-)
!$OMP THREADPRIVATE(XP_PSNV)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_PSNV_A    ! fraction of the the vegetation covered by snow for EBA scheme(-)
!$OMP THREADPRIVATE(XP_PSNV_A)
REAL, ALLOCATABLE, DIMENSION(:,:)      :: XP_DIR_ALB_WITH_SNOW ! Total direct albedo
!$OMP THREADPRIVATE(XP_DIR_ALB_WITH_SNOW)
REAL, ALLOCATABLE, DIMENSION(:,:)      :: XP_SCA_ALB_WITH_SNOW ! Total diffuse albedo
!$OMP THREADPRIVATE(XP_SCA_ALB_WITH_SNOW)
!
! - Flood scheme
!
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_ALBF
!$OMP THREADPRIVATE(XP_ALBF)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_EMISF
!$OMP THREADPRIVATE(XP_EMISF)
!
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_FF        ! flood fraction over the surface
!$OMP THREADPRIVATE(XP_FF)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_FFG       ! flood fraction over the ground
!$OMP THREADPRIVATE(XP_FFG)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_FFV       ! flood fraction over the vegetation
!$OMP THREADPRIVATE(XP_FFV)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_FFROZEN   ! fraction of frozen flood
!$OMP THREADPRIVATE(XP_FFROZEN)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_FFLOOD  ! Grdi-cell flood fraction           (-)
!$OMP THREADPRIVATE(XP_FFLOOD)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_PIFLOOD ! Floodplains potential infiltration (kg/m2/s)
!$OMP THREADPRIVATE(XP_PIFLOOD)
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_Z0FLOOD ! Floodplains roughness length
!$OMP THREADPRIVATE(XP_Z0FLOOD)
!
REAL, ALLOCATABLE, DIMENSION(:)        :: XP_CPS, XP_LVTT, XP_LSTT
!$OMP THREADPRIVATE(XP_CPS, XP_LVTT, XP_LSTT)
!
END MODULE MODD_PACK_ISBA
