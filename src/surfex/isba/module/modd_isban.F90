!##################
MODULE MODD_ISBA_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!##################
!
!!****  *MODD_ISBA - declaration of packed surface parameters for ISBA scheme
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
USE MODD_TYPE_SNOW
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
IMPLICIT NONE

TYPE ISBA_t
!-------------------------------------------------------------------------------
!
! ISBA Scheme Options:
!
  CHARACTER(LEN=4)               :: CROUGH   ! type of roughness length
                                           ! 'Z01D'
                                           ! 'Z04D'
  CHARACTER(LEN=3)               :: CISBA    ! type of ISBA version:
!                                          ! '2-L' (default)
!                                          ! '3-L'
!                                          ! 'DIF'
  CHARACTER(LEN=3)               :: CPHOTO   ! type of photosynthesis
!                                          ! 'NON'
!                                          ! 'AGS'
!                                          ! 'LAI'
!                                          ! 'LST'
!                                          ! 'AST'
!                                          ! 'NIT'
  CHARACTER(LEN=4)               :: CALBEDO  ! albedo type
!                                          ! 'DRY ' 
!                                          ! 'EVOL' 
!                                          ! 'WET ' 
!                                          ! 'USER' 
  CHARACTER(LEN=4)               :: CSCOND   ! Thermal conductivity
!                                          ! 'DEF ' = DEFault: NP89 implicit method
!                                          ! 'PL98' = Peters-Lidard et al. 1998 used
!                                          ! for explicit computation of CG
  CHARACTER(LEN=4)               :: CC1DRY   ! C1 formulation for dry soils
!                                          ! 'DEF ' = DEFault: Giard-Bazile formulation
!                                          ! 'GB93' = Giordani 1993, Braud 1993 
!                                          !discontinuous at WILT
  CHARACTER(LEN=3)               :: CSOILFRZ ! soil freezing-physics option
!                                          ! 'DEF' = Default (Boone et al. 2000; 
!                                          !        Giard and Bazile 2000)
!                                          ! 'LWT' = Phase changes as above,
!                                          !         but relation between unfrozen 
!                                          !         water and temperature considered
!                            NOTE that when using the YISBA='DIF' multi-layer soil option,
!                            the 'LWT' method is used. It is only an option
!                            when using the force-restore soil method ('2-L' or '3-L')
!
  CHARACTER(LEN=4)               :: CDIFSFCOND ! Mulch effects
!                                          ! 'MLCH' = include the insulating effect of
!                                          ! leaf litter/mulch on the surf. thermal cond.
!                                          ! 'DEF ' = no mulch effect
!                           NOTE: Only used when YISBA = DIF
!
  CHARACTER(LEN=3)               :: CSNOWRES ! Turbulent exchanges over snow
!	                                   ! 'DEF' = Default: Louis (ISBA)
!       	                           ! 'RIL' = Maximum Richardson number limit
!                                          !         for stable conditions ISBA-SNOW3L
!                                          !         turbulent exchange option
!                                           
  CHARACTER(LEN=3)               :: CRESPSL  ! Soil respiration
!                                          ! 'DEF' = Default: Norman (1992)
!                                          ! 'PRM' = New Parameterization
!                                           
  CHARACTER(LEN=3)               :: CCPSURF! specific heat at surface
!                                          ! 'DRY' = default value (dry Cp)
!                                          ! 'HUM' = Cp as a fct of specific humidity
!
  LOGICAL                        :: LTEMP_ARP ! True  = time-varying force-restore soil temperature (as in ARPEGE)
                                              ! False = No time-varying force-restore soil temperature (Default)
!
  LOGICAL                        :: LGLACIER ! True = Over permanent snow and ice, 
!                                                     initialise WGI=WSAT,
!                                                     Hsnow>=10m and allow 0.8<SNOALB<0.85
                                             ! False = No specific treatment

!-------------------------------------------------------------------------------
!
  LOGICAL                        :: LCANOPY ! T: SBL scheme within the canopy
!                                           ! F: no atmospheric layers below forcing level
  LOGICAL                        :: LCANOPY_DRAG ! T: drag activated in SBL scheme within the canopy
!                                                ! F: no drag activated in SBL atmospheric layers
!-------------------------------------------------------------------------------
!
! type of initialization of vegetation: from cover types (ecoclimap) or parameters prescribed
!
  LOGICAL                        :: LECOCLIMAP ! T: parameters computed from ecoclimap
!                                              ! F: they are read in the file
!
!-------------------------------------------------------------------------------
!
! Mask and number of grid elements containing patches/tiles:
!
  INTEGER, POINTER, DIMENSION(:)   :: NSIZE_NATURE_P ! number of sub-patchs/tiles              (-)
  INTEGER, POINTER, DIMENSION(:,:) :: NR_NATURE_P    ! patch/tile mask                         (-)
  REAL, POINTER, DIMENSION(:,:)    :: XPATCH         ! fraction of each tile/patch             (-)
  REAL, POINTER, DIMENSION(:,:)    :: XVEGTYPE       ! fraction of each vegetation type for
!                                                      ! each grid mesh                          (-)
  REAL, POINTER, DIMENSION(:,:,:)  :: XVEGTYPE_PATCH ! fraction of each vegetation type for
!                                                      ! each vegetation unit/patch              (-)
  INTEGER                          :: NPATCH         ! maximum number of sub-tiles (patches)
!                                                      ! used at any grid point within a 
!                                                      ! natural surface fraction
  INTEGER                          :: NGROUND_LAYER  ! number of ground layers
!
  INTEGER                          :: NTEMPLAYER_ARP ! Number of force-restore soil temperature layer, including Ts (Default = 4)
                                                     ! Only used if LTEMP_ARP=True
!
  REAL, POINTER, DIMENSION(:)      ::  XSODELX       ! Pulsation for each layer (Only used if LTEMP_ARP=True)
!
!-------------------------------------------------------------------------------
!
! General surface parameters:
!
  REAL, POINTER, DIMENSION(:)   :: XZS               ! relief                                  (m)
  REAL, POINTER, DIMENSION(:,:) :: XCOVER            ! fraction of each ecosystem              (-)
  LOGICAL, POINTER, DIMENSION(:):: LCOVER            ! GCOVER(i)=T --> ith cover field is not 0.
!
! Averaged Surface radiative parameters:
!
  REAL, POINTER, DIMENSION(:)   :: XALBNIR_DRY       ! dry soil near-infra-red albedo          (-)
  REAL, POINTER, DIMENSION(:)   :: XALBVIS_DRY       ! dry soil visible albedo                 (-)
  REAL, POINTER, DIMENSION(:)   :: XALBUV_DRY        ! dry soil UV albedo                      (-)
  REAL, POINTER, DIMENSION(:)   :: XALBNIR_WET       ! wet soil near-infra-red albedo          (-)
  REAL, POINTER, DIMENSION(:)   :: XALBVIS_WET       ! wet soil visible albedo                 (-)
  REAL, POINTER, DIMENSION(:)   :: XALBUV_WET        ! wet soil UV albedo                      (-)
  REAL, POINTER, DIMENSION(:,:) :: XALBNIR_SOIL      ! soil near-infra-red albedo              (-)
  REAL, POINTER, DIMENSION(:,:) :: XALBVIS_SOIL      ! soil visible albedo                     (-)
  REAL, POINTER, DIMENSION(:,:) :: XALBUV_SOIL       ! soil UV albedo                          (-)
  REAL, POINTER, DIMENSION(:)   :: XEMIS_NAT         ! patch averaged emissivity               (-)
  REAL, POINTER, DIMENSION(:)   :: XTSRAD_NAT        ! patch averaged radiative temperature    (K)
!
! Subgrid orography parameters
!
  REAL, DIMENSION(:), POINTER :: XAOSIP,XAOSIM,XAOSJP,XAOSJM
! directional A/S quantities in 4 coordinate directions
! (IP: i index up;  IM: i index down;  JP: j index up;  JM: j index down)
! They are used in soil routines to compute effective roughness length
!
  REAL, DIMENSION(:), POINTER :: XHO2IP,XHO2IM,XHO2JP,XHO2JM
! directional h/2 quantities in 4 coordinate directions
! (IP: i index up;  IM: i index down;  JP: j index up;  JM: j index down)
! They are used in soil routines to compute effective roughness length
!
  REAL, DIMENSION(:,:), POINTER :: XZ0EFFIP,XZ0EFFIM,XZ0EFFJP,XZ0EFFJM
! directional total roughness lenghts in 4 coordinate directions
! (IP: i index up;  IM: i index down;  JP: j index up;  JM: j index down)
!
  REAL, DIMENSION(:), POINTER   :: XZ0EFFJPDIR    ! heading of J direction (deg from N clockwise)
!
  REAL, DIMENSION(:), POINTER   :: XZ0REL         ! relief roughness length                 (m)
!
  REAL, DIMENSION(:), POINTER   :: XSSO_SLOPE     ! slope of S.S.O.                         (-)
  REAL, DIMENSION(:), POINTER   :: XSSO_STDEV     ! relief  standard deviation              (m)
!-------------------------------------------------------------------------------
!
! Input Parameters, per patch:
!
! - vegetation + bare soil:
!
  REAL, POINTER, DIMENSION(:,:) :: XZ0_O_Z0H         ! ratio of surface roughness lengths
!                                                      ! (momentum to heat)                      (-)
  REAL, POINTER, DIMENSION(:,:) :: XALBNIR           ! near-infra-red albedo                   (-)
  REAL, POINTER, DIMENSION(:,:) :: XALBVIS           ! visible albedo                          (-)
  REAL, POINTER, DIMENSION(:,:) :: XALBUV            ! UV albedo                               (-)
  REAL, POINTER, DIMENSION(:,:) :: XEMIS             ! surface emissivity                      (-)
  REAL, POINTER, DIMENSION(:,:) :: XZ0               ! surface roughness length                (m)
!
! - vegetation:
!
  REAL, POINTER, DIMENSION(:,:) :: XALBNIR_VEG       ! vegetation near-infra-red albedo        (-)
  REAL, POINTER, DIMENSION(:,:) :: XALBVIS_VEG       ! vegetation visible albedo               (-)
  REAL, POINTER, DIMENSION(:,:) :: XALBUV_VEG        ! vegetation UV albedo                    (-)
!
! - vegetation: default option (Jarvis) and general parameters:
!
  REAL, POINTER, DIMENSION(:,:) :: XVEG              ! vegetation cover fraction               (-)
  REAL, POINTER, DIMENSION(:,:) :: XWRMAX_CF         ! coefficient for maximum water 
!                                                      ! interception 
!                                                      ! storage capacity on the vegetation      (-)
  REAL, POINTER, DIMENSION(:,:) :: XRSMIN            ! minimum stomatal resistance             (s/m)
  REAL, POINTER, DIMENSION(:,:) :: XGAMMA            ! coefficient for the calculation
!                                                      ! of the surface stomatal
!                                                      ! resistance
  REAL, POINTER, DIMENSION(:,:) :: XCV               ! vegetation thermal inertia coefficient  (K m2/J)
  REAL, POINTER, DIMENSION(:,:) :: XRGL              ! maximum solar radiation
!                                                      ! usable in photosynthesis                (W/m2)
  REAL, POINTER, DIMENSION(:,:,:) :: XROOTFRAC       ! root fraction profile ('DIF' option)
!
!-------------------------------------------------------------------------------
!
! - vegetation: Ags parameters ('AGS', 'LAI', 'AST', 'LST', 'NIT' options)
!
  REAL,              DIMENSION(3)   :: XABC             ! abscissa needed for integration
!                                                     ! of net assimilation and stomatal
!                                                     ! conductance over canopy depth           (-)
  REAL,              DIMENSION(3)   :: XPOI             ! Gaussian weights for integration
!                                                     ! of net assimilation and stomatal
!                                                     ! conductance over canopy depth           (-)
  REAL, POINTER, DIMENSION(:,:)    :: XBSLAI        ! ratio d(biomass)/d(lai)                 (kg/m2)
  REAL, POINTER, DIMENSION(:,:)    :: XLAIMIN       ! minimum LAI (Leaf Area Index)           (m2/m2)
  REAL, POINTER, DIMENSION(:,:)    :: XSEFOLD       ! e-folding time for senescence           (s)
  REAL, POINTER, DIMENSION(:,:)    :: XH_TREE       ! height of trees                         (m)
  REAL, POINTER, DIMENSION(:,:)    :: XANF          ! total assimilation over canopy          (
  REAL, POINTER, DIMENSION(:,:)    :: XPSTF         ! photosynthesis over canopy
  REAL, POINTER, DIMENSION(:,:)    :: XANMAX        ! maximum photosynthesis rate             (
  REAL, POINTER, DIMENSION(:,:)    :: XFZERO        ! ideal value of F, no photo- 
!                                                     ! respiration or saturation deficit       (
  REAL, POINTER, DIMENSION(:,:)    :: XEPSO         ! maximum initial quantum use             
!                                                     ! efficiency                              (mg J-1 PAR)
  REAL, POINTER, DIMENSION(:,:)    :: XGAMM         ! CO2 conpensation concentration          (ppm)
  REAL, POINTER, DIMENSION(:,:)    :: XQDGAMM       ! Q10 function for CO2 conpensation 
!                                                     ! concentration                           (-)
  REAL, POINTER, DIMENSION(:,:)    :: XGMES         ! mesophyll conductance                   (m s-1)
  REAL, POINTER, DIMENSION(:,:)    :: XRE25         ! Ecosystem respiration parameter         (kg/kg.m.s-1)
  REAL, POINTER, DIMENSION(:,:)    :: XQDGMES       ! Q10 function for mesophyll conductance  (-)
  REAL, POINTER, DIMENSION(:,:)    :: XT1GMES       ! reference temperature for computing 
!                                                     ! compensation concentration function for 
!                                                     ! mesophyll conductance: minimum
!                                                     ! temperature                             (K)
  REAL, POINTER, DIMENSION(:,:)    :: XT2GMES       ! reference temperature for computing 
!                                                     ! compensation concentration function for 
!                                                     ! mesophyll conductance: maximum
!                                                     ! temperature                             (K)
  REAL, POINTER, DIMENSION(:,:)    :: XAMAX         ! leaf photosynthetic capacity            (mg m-2 s-1)
  REAL, POINTER, DIMENSION(:,:)    :: XQDAMAX       ! Q10 function for leaf photosynthetic 
!                                                     ! capacity                                (-)
  REAL, POINTER, DIMENSION(:,:)    :: XT1AMAX       ! reference temperature for computing 
!                                                     ! compensation concentration function for 
!                                                     ! leaf photosynthetic capacity: minimum
!                                                     ! temperature                             (K)
  REAL, POINTER, DIMENSION(:,:)    :: XT2AMAX       ! reference temperature for computing 
!                                                     ! compensation concentration function for 
!                                                     ! leaf photosynthetic capacity: maximum
!                                                     ! temperature                             (K)
!
  REAL, POINTER, DIMENSION(:,:)    :: XGPP          ! gross primary production
  REAL, POINTER, DIMENSION(:,:)    :: XRDK          ! dark respiration                                           
!-------------------------------------------------------------------------------
!
! - vegetation: Ags Stress parameters ('AST', 'LST', 'NIT' options)
!
  LOGICAL, POINTER, DIMENSION(:,:) :: LSTRESS       ! vegetation response type to water
!                                                     ! stress (true:defensive false:offensive) (-)
  REAL, POINTER, DIMENSION(:,:)    :: XF2I          ! critical normilized soil water 
!                                                     ! content for stress parameterisation
  REAL, POINTER, DIMENSION(:,:)    :: XGC           ! cuticular conductance                   (m s-1)
  REAL, POINTER, DIMENSION(:,:)    :: XAH           ! coefficients for herbaceous water stress 
!                                                     ! response (offensive or defensive)       (log(mm/s))
  REAL, POINTER, DIMENSION(:,:)    :: XBH           ! coefficients for herbaceous water stress 
!                                                     ! response (offensive or defensive)       (-)
  REAL, POINTER, DIMENSION(:,:)    :: XDMAX         ! maximum air saturation deficit
!                                                     ! tolerate by vegetation                  (kg/kg)
!
!-------------------------------------------------------------------------------
!
! - vegetation: Ags Nitrogen-model parameters ('NIT' option)
!
  REAL, POINTER, DIMENSION(:,:)    :: XCE_NITRO       ! leaf aera ratio sensitivity to 
!                                                       ! nitrogen concentration                (m2/kg)
  REAL, POINTER, DIMENSION(:,:)    :: XCF_NITRO       ! lethal minimum value of leaf area
!                                                       ! ratio                                 (m2/kg)
  REAL, POINTER, DIMENSION(:,:)    :: XCNA_NITRO      ! nitrogen concentration of active 
!                                                       ! biomass                               (kg/kg)
  REAL, POINTER, DIMENSION(:,:)    :: XBSL_INIT_NITRO ! biomass/LAI ratio from nitrogen 
!                                                       ! decline theory                        (kg/m2)
!
!-------------------------------------------------------------------------------
!
! - soil: primary parameters
!
  REAL, POINTER, DIMENSION(:,:)    :: XSAND          ! sand fraction                           (-)
  REAL, POINTER, DIMENSION(:,:)    :: XCLAY          ! clay fraction                           (-)
  REAL, POINTER, DIMENSION(:)      :: XRUNOFFB       ! sub-grid surface runoff slope parameter (-)
  REAL, POINTER, DIMENSION(:)      :: XWDRAIN        ! continuous drainage parameter           (-)
  REAL, POINTER, DIMENSION(:)      :: XTAUICE        ! soil freezing characteristic timescale  (s)
  REAL, POINTER, DIMENSION(:)      :: XGAMMAT        ! 'Force-Restore' timescale when using a
!                                                      ! prescribed lower boundary temperature   (1/days)
  REAL, POINTER, DIMENSION(:,:,:)  :: XDG            ! soil layer thicknesses                  (m)
!                                                      ! NOTE: in Force-Restore mode, the 
!                                                      ! uppermost layer thickness is superficial
!                                                      ! and is only explicitly used for soil 
!                                                      ! water phase changes                     (m)
  REAL, POINTER, DIMENSION(:,:)    :: XRUNOFFD       ! depth over which sub-grid runoff is
!                                                      ! computed: in Force-Restore this is the
!                                                      ! total soil column ('2-L'), or root zone
!                                                      ! ('3-L'). For the 'DIF' option, it can
!                                                      ! be any depth within soil column         (m)
!
!-------------------------------------------------------------------------------
!
! - soil: Secondary parameters: hydrology
!
  REAL, POINTER, DIMENSION(:,:)    :: XC1SAT         ! 'Force-Restore' C1 coefficient at 
!                                                    ! saturation                              (-)
  REAL, POINTER, DIMENSION(:,:)    :: XC2REF         ! 'Force-Restore' reference value of C2   (-)
  REAL, POINTER, DIMENSION(:,:,:)  :: XC3            ! 'Force-Restore' C3 drainage coefficient (m)
  REAL, POINTER, DIMENSION(:)      :: XC4B           ! 'Force-Restore' sub-surface vertical 
!                                                    ! diffusion coefficient (slope parameter) (-)
  REAL, POINTER, DIMENSION(:,:)    :: XC4REF         ! 'Force-Restore' sub-surface vertical 
!                                                    ! diffusion coefficient                   (-)
  REAL, POINTER, DIMENSION(:)      :: XACOEF         ! 'Force-Restore' surface vertical 
!                                                    ! diffusion coefficient                   (-)
  REAL, POINTER, DIMENSION(:)      :: XPCOEF         ! 'Force-Restore' surface vertical 
!                                                    ! diffusion coefficient                   (-)
  REAL, POINTER, DIMENSION(:,:)    :: XWFC           ! field capacity volumetric water content
!                                                      ! profile                                 (m3/m3)
  REAL, POINTER, DIMENSION(:,:)    :: XWWILT         ! wilting point volumetric water content 
!                                                      ! profile                                 (m3/m3)
  REAL, POINTER, DIMENSION(:,:)    :: XWSAT          ! porosity profile                        (m3/m3) 
  REAL, POINTER, DIMENSION(:,:)    :: XBCOEF         ! soil water CH78 b-parameter             (-)
  REAL, POINTER, DIMENSION(:,:,:)  :: XCONDSAT       ! hydraulic conductivity at saturation    (m/s)
  REAL, POINTER, DIMENSION(:,:)    :: XMPOTSAT       ! matric potential at saturation          (m)
!
!-------------------------------------------------------------------------------
!
! - soil: Secondary parameters: thermal 
!
  REAL, POINTER, DIMENSION(:)      :: XCGSAT         ! soil thermal inertia coefficient at 
!                                                      ! saturation                              (K m2/J)
  REAL, POINTER, DIMENSION(:,:)    :: XHCAPSOIL      ! soil heat capacity                      (J/K/m3)
  REAL, POINTER, DIMENSION(:,:)    :: XCONDDRY       ! soil dry thermal conductivity           (W/m/K)
  REAL, POINTER, DIMENSION(:,:)    :: XCONDSLD       ! soil solids thermal conductivity        (W/m/K)
  REAL, POINTER, DIMENSION(:)      :: XTDEEP         ! prescribed deep soil temperature 
!                                                      ! (optional)                              (K)
!-------------------------------------------------------------------------------
!
! Prognostic variables:
!
! - Snow Cover:
!
  TYPE(SURF_SNOW)                       :: TSNOW         ! snow state: 
!                                                      ! scheme type/option                      (-)
!                                                      ! number of layers                        (-)
!                                                      ! snow (& liq. water) content             (kg/m2)
!                                                      ! heat content                            (J/m2)
!                                                      ! temperature                             (K)
!                                                      ! density                                 (kg m-3)
!
!-------------------------------------------------------------------------------
!
! - Soil and vegetation heat and water:
!
  REAL, POINTER, DIMENSION(:,:)     :: XWR           ! liquid water retained on the
!                                                      ! foliage of the vegetation
!                                                      ! canopy                                  (kg/m2)
  REAL, POINTER, DIMENSION(:,:,:)   :: XTG           ! surface and sub-surface soil 
!                                                      ! temperature profile                     (K)
  REAL, POINTER, DIMENSION(:,:,:)   :: XWG           ! soil volumetric water content profile   (m3/m3)
  REAL, POINTER, DIMENSION(:,:,:)   :: XWGI          ! soil liquid water equivalent volumetric 
!                                                      ! ice content profile                     (m3/m3)
  REAL, POINTER, DIMENSION(:,:)     :: XRESA         ! aerodynamic resistance                  (s/m)

  REAL, POINTER, DIMENSION(:,:)     :: XPCPS
  REAL, POINTER, DIMENSION(:,:)     :: XPLVTT
  REAL, POINTER, DIMENSION(:,:)     :: XPLSTT 
!
!-------------------------------------------------------------------------------
!
! - Vegetation: Ags Prognostic (YPHOTO = ('LAI', 'LST', or 'NIT') or prescribed (YPHOTO='NON', 'AGS' or 'LST')
!
  REAL, POINTER, DIMENSION(:,:)     :: XLAI          ! Leaf Area Index                         (m2/m2)
!
!-------------------------------------------------------------------------------
!
! - Vegetation: Ags Prognostic (YPHOTO = 'LAI', 'LST', 'AGS' or 'LST')
!
  REAL, POINTER, DIMENSION(:,:)     :: XAN           ! net CO2 assimilation                    (mg/m2/s)
  REAL, POINTER, DIMENSION(:,:)     :: XPST          ! photosynthesis                          (mg/m2/s)
  REAL, POINTER, DIMENSION(:,:)     :: XANDAY        ! daily net CO2 assimilation              (mg/m2)
  REAL, POINTER, DIMENSION(:,:)     :: XANFM         ! maximum leaf assimilation               (mg/m2/s)
  REAL, POINTER, DIMENSION(:,:)     :: XLE           ! evapotranspiration                      (W/m2)
!
!-------------------------------------------------------------------------------
!
! - Vegetation (Ags 'NIT' option):
!
  REAL, POINTER, DIMENSION(:,:)     :: XRESPBSTR        ! respiration of above-ground 
!                                                         ! structural biomass                   (kg/m2/s)
  REAL, POINTER, DIMENSION(:,:)     :: XRESPBSTR2       ! respiration of deep structural 
!                                                         ! biomass                              (kg/m2/s)
  REAL, POINTER, DIMENSION(:,:)     :: XBIOMASSTR2_LAST ! dry below-ground structural biomass 
!                                                         ! of previous day                      (kg/m2) 
  REAL, POINTER, DIMENSION(:,:)     :: XBIOMASSTR2      ! dry below-ground structural biomass  (kg/m2)
  REAL, POINTER, DIMENSION(:,:)     :: XBIOMASS_LAST    ! dry above-ground active biomass of 
!                                                         ! previous day                         (kg/m2)
  REAL, POINTER, DIMENSION(:,:)     :: XBIOMASSTR_LAST  ! total dry above-ground active biomass of 
!                                                         ! previous day                         (kg/m2)
!
!-------------------------------------------------------------------------------
!
  TYPE (DATE_TIME)                      :: TTIME            ! current date and time
!
  REAL                                  :: XTSTEP           ! ISBA time step
!
  REAL                                  :: XOUT_TSTEP       ! ISBA output writing time step
!-------------------------------------------------------------------------------
!
! - Irrigation, seeding and reaping
!
  TYPE (DATE_TIME), POINTER, DIMENSION(:,:)  :: TSEED          ! date of seeding
  TYPE (DATE_TIME), POINTER, DIMENSION(:,:)  :: TREAP          ! date of reaping
  REAL, POINTER, DIMENSION(:,:)         :: XWATSUP        ! water supply during irrigation process (mm)
  REAL, POINTER, DIMENSION(:,:)         :: XIRRIG         ! flag for irrigation (irrigation if >0.)
!-------------------------------------------------------------------------------
!
! - Adjustable physical parameters
!
  REAL                                  :: XCGMAX           ! maximum soil heat capacity
!-------------------------------------------------------------------------------
!
! - SGH scheme
!                                                     
  CHARACTER(LEN=4)               :: CRUNOFF! surface runoff formulation
!                                          ! 'WSAT'
!                                          ! 'DT92'
!                                          ! 'SGH ' Topmodel
!                                                     
  CHARACTER(LEN=3)               :: CTOPREG! Wolock and McCabe (2000) linear regression for Topmodel
                                           ! 'DEF' = Reg
                                           ! 'NON' = no Reg  
!                                           
  CHARACTER(LEN=3)               :: CKSAT  ! ksat
!                                          ! 'DEF' = default value 
!                                          ! 'SGH' = profil exponentiel
!
  CHARACTER(LEN=3)               :: CRAIN  ! Rainfall spatial distribution
                                           ! 'DEF' = No rainfall spatial distribution
                                           ! 'SGH' = Rainfall exponential spatial distribution
                                           ! 
!
  CHARACTER(LEN=3)               :: CHORT  ! Horton runoff
                                           ! 'DEF' = no Horton runoff
                                           ! 'SGH' = Horton runoff
!
  REAL, POINTER, DIMENSION(:,:)  :: XTAB_FSAT !Satured fraction array
  REAL, POINTER, DIMENSION(:,:)  :: XTAB_FWET !~Wetland fraction array
  REAL, POINTER, DIMENSION(:,:)  :: XTAB_WTOP !Active TOPMODEL-layer array
!                                        
  REAL, POINTER, DIMENSION(:,:)  :: XD_ICE    !depth of the soil column for the calculation
!                                              of the frozen soil fraction (m)
  REAL, POINTER, DIMENSION(:,:)  :: XKSAT_ICE !hydraulic conductivity at saturation
!                                              over frozen area (m s-1)
!
  REAL, POINTER, DIMENSION(:)    :: XTI_MIN,XTI_MAX,XTI_MOY,XTI_STD,XTI_SKEW
!                                   Topmodel statistics                                    
!                                            
  REAL, POINTER, DIMENSION(:)    :: XMUF  ! fraction of the grid cell reached by the rainfall
  REAL, POINTER, DIMENSION(:)    :: XFSAT ! Topmodel saturated fraction
  REAL, POINTER, DIMENSION(:)    :: XFWET ! Diagnostic wetland fraction
  REAL, POINTER, DIMENSION(:)    :: XWATERTABLED  ! Water table depth      
!  
!-------------------------------------------------------------------------------
!
! - TRIP and Flood scheme
!
  LOGICAL                      :: LTRIP        ! Activation of the TRIP RRM
  LOGICAL                      :: LFLOOD       ! Activation of the flooding scheme
! 
  REAL, POINTER, DIMENSION(:)  :: XHFLOOD      ! Floodplains heignt
  REAL, POINTER, DIMENSION(:)  :: XFFLOOD      ! Grdi-cell flood fraction
  REAL, POINTER, DIMENSION(:)  :: XCPL_LE_FLOOD
  REAL, POINTER, DIMENSION(:)  :: XCPL_PFLOOD
  REAL, POINTER, DIMENSION(:)  :: XCPL_IFLOOD
  REAL, POINTER, DIMENSION(:)  :: XCPL_DRAIN
  REAL, POINTER, DIMENSION(:)  :: XCPL_RUNOFF  
  REAL, POINTER, DIMENSION(:,:):: XZ0_FLOOD    ! roughness length of Flood water
!
!-------------------------------------------------------------------------------
!

END TYPE ISBA_t

TYPE(ISBA_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: ISBA_MODEL

CHARACTER(LEN=4), POINTER :: CROUGH=>NULL()
CHARACTER(LEN=3), POINTER :: CISBA=>NULL()
CHARACTER(LEN=3), POINTER :: CPHOTO=>NULL()
CHARACTER(LEN=4), POINTER :: CALBEDO=>NULL()
CHARACTER(LEN=4), POINTER :: CRUNOFF=>NULL()
CHARACTER(LEN=4), POINTER :: CSCOND=>NULL()
CHARACTER(LEN=4), POINTER :: CC1DRY=>NULL()
CHARACTER(LEN=3), POINTER :: CSOILFRZ=>NULL()
CHARACTER(LEN=4), POINTER :: CDIFSFCOND=>NULL()
CHARACTER(LEN=3), POINTER :: CSNOWRES=>NULL()
CHARACTER(LEN=3), POINTER :: CRESPSL=>NULL()
CHARACTER(LEN=3), POINTER :: CCPSURF=>NULL()
LOGICAL, POINTER :: LTEMP_ARP=>NULL()
LOGICAL, POINTER :: LGLACIER=>NULL()
LOGICAL, POINTER :: LCANOPY=>NULL()
LOGICAL, POINTER :: LCANOPY_DRAG=>NULL()
LOGICAL, POINTER :: LECOCLIMAP=>NULL()
INTEGER, POINTER, DIMENSION(:)   :: NSIZE_NATURE_P=>NULL()
INTEGER, POINTER, DIMENSION(:,:) :: NR_NATURE_P=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XPATCH=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XVEGTYPE=>NULL()
REAL, POINTER, DIMENSION(:,:,:)  :: XVEGTYPE_PATCH=>NULL()
INTEGER, POINTER :: NPATCH=>NULL()
INTEGER, POINTER :: NGROUND_LAYER=>NULL()
INTEGER, POINTER :: NTEMPLAYER_ARP=>NULL()
REAL, POINTER, DIMENSION(:)   :: XSODELX=>NULL()
REAL, POINTER, DIMENSION(:)   :: XZS=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XCOVER=>NULL()
LOGICAL, POINTER, DIMENSION(:):: LCOVER=>NULL()
REAL, POINTER, DIMENSION(:)   :: XALBNIR_DRY=>NULL()
REAL, POINTER, DIMENSION(:)   :: XALBVIS_DRY=>NULL()
REAL, POINTER, DIMENSION(:)   :: XALBUV_DRY=>NULL()
REAL, POINTER, DIMENSION(:)   :: XALBNIR_WET=>NULL()
REAL, POINTER, DIMENSION(:)   :: XALBVIS_WET=>NULL()
REAL, POINTER, DIMENSION(:)   :: XALBUV_WET=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XALBNIR_SOIL=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XALBVIS_SOIL=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XALBUV_SOIL=>NULL()
REAL, POINTER, DIMENSION(:)   :: XEMIS_NAT=>NULL()
REAL, POINTER, DIMENSION(:)   :: XTSRAD_NAT=>NULL()
REAL, DIMENSION(:), POINTER :: XAOSIP=>NULL(),XAOSIM=>NULL(),XAOSJP=>NULL(),XAOSJM=>NULL()
REAL, DIMENSION(:), POINTER :: XHO2IP=>NULL(),XHO2IM=>NULL(),XHO2JP=>NULL(),XHO2JM=>NULL()
REAL, DIMENSION(:,:), POINTER :: XZ0EFFIP=>NULL(),XZ0EFFIM=>NULL(),XZ0EFFJP=>NULL(),XZ0EFFJM=>NULL()
REAL, DIMENSION(:), POINTER   :: XZ0EFFJPDIR=>NULL()
REAL, DIMENSION(:), POINTER   :: XZ0REL=>NULL()
REAL, DIMENSION(:), POINTER   :: XSSO_SLOPE=>NULL()
REAL, DIMENSION(:), POINTER   :: XSSO_STDEV=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XZ0_O_Z0H=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XALBNIR=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XALBVIS=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XALBUV=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XEMIS=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XZ0=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XALBNIR_VEG=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XALBVIS_VEG=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XALBUV_VEG=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XVEG=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XWRMAX_CF=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XRSMIN=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XGAMMA=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XCV=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XRGL=>NULL()
REAL, POINTER, DIMENSION(:,:,:) :: XROOTFRAC=>NULL()
REAL, DIMENSION(:), POINTER :: XABC=>NULL()
REAL, DIMENSION(:), POINTER :: XPOI=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XBSLAI=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XLAIMIN=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XSEFOLD=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XH_TREE=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XANF=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XPSTF=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XANMAX=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XFZERO=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XEPSO=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XGAMM=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XQDGAMM=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XGMES=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XRE25=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XQDGMES=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XT1GMES=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XT2GMES=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XAMAX=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XQDAMAX=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XT1AMAX=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XT2AMAX=>NULL()
LOGICAL, POINTER, DIMENSION(:,:) :: LSTRESS=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XF2I=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XGC=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XAH=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XBH=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDMAX=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XCE_NITRO=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XCF_NITRO=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XCNA_NITRO=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XBSL_INIT_NITRO=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XSAND=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XCLAY=>NULL()
REAL, POINTER, DIMENSION(:)      :: XRUNOFFB=>NULL()
REAL, POINTER, DIMENSION(:)      :: XWDRAIN=>NULL()
REAL, POINTER, DIMENSION(:)      :: XTAUICE=>NULL()
REAL, POINTER, DIMENSION(:)      :: XGAMMAT=>NULL()
REAL, POINTER, DIMENSION(:,:,:)  :: XDG=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XRUNOFFD=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XC1SAT=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XC2REF=>NULL()
REAL, POINTER, DIMENSION(:,:,:)  :: XC3=>NULL()
REAL, POINTER, DIMENSION(:)      :: XC4B=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XC4REF=>NULL()
REAL, POINTER, DIMENSION(:)      :: XACOEF=>NULL()
REAL, POINTER, DIMENSION(:)      :: XPCOEF=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XWFC=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XWWILT=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XWSAT=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XBCOEF=>NULL()
REAL, POINTER, DIMENSION(:,:,:)  :: XCONDSAT=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XMPOTSAT=>NULL()
REAL, POINTER, DIMENSION(:)      :: XCGSAT=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XHCAPSOIL=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XCONDDRY=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XCONDSLD=>NULL()
REAL, POINTER, DIMENSION(:)      :: XTDEEP=>NULL()
TYPE(SURF_SNOW), POINTER :: TSNOW=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XWR=>NULL()
REAL, POINTER, DIMENSION(:,:,:)   :: XTG=>NULL()
REAL, POINTER, DIMENSION(:,:,:)   :: XWG=>NULL()
REAL, POINTER, DIMENSION(:,:,:)   :: XWGI=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XRESA=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XPCPS=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XPLVTT=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XPLSTT=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XLAI=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XAN=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XPST=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XGPP=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XRDK=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XANDAY=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XANFM=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XLE=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XRESPBSTR=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XRESPBSTR2=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XBIOMASSTR2_LAST=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XBIOMASSTR2=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XBIOMASS_LAST=>NULL()
REAL, POINTER, DIMENSION(:,:)     :: XBIOMASSTR_LAST=>NULL()
TYPE (DATE_TIME), POINTER :: TTIME=>NULL()
REAL, POINTER :: XTSTEP=>NULL()
REAL, POINTER :: XOUT_TSTEP=>NULL()
TYPE (DATE_TIME), POINTER, DIMENSION(:,:) :: TSEED=>NULL()
TYPE (DATE_TIME), POINTER, DIMENSION(:,:) :: TREAP=>NULL()
REAL, POINTER, DIMENSION(:,:)        :: XWATSUP=>NULL()
REAL, POINTER, DIMENSION(:,:)        :: XIRRIG=>NULL()
REAL, POINTER :: XCGMAX=>NULL()
!
!SGH scheme
!
CHARACTER(LEN=3), POINTER      :: CTOPREG=>NULL()
CHARACTER(LEN=3), POINTER      :: CKSAT=>NULL()
CHARACTER(LEN=3), POINTER      :: CRAIN=>NULL()
CHARACTER(LEN=3), POINTER      :: CHORT=>NULL()
!
REAL, POINTER, DIMENSION(:)    :: XTI_MIN=>NULL()
REAL, POINTER, DIMENSION(:)    :: XTI_MAX=>NULL()
REAL, POINTER, DIMENSION(:)    :: XTI_MOY=>NULL()
REAL, POINTER, DIMENSION(:)    :: XTI_STD=>NULL()
REAL, POINTER, DIMENSION(:)    :: XTI_SKEW=>NULL()
REAL, POINTER, DIMENSION(:)    :: XMUF=>NULL()
REAL, POINTER, DIMENSION(:)    :: XFSAT=>NULL()
REAL, POINTER, DIMENSION(:)    :: XFWET=>NULL()
REAL, POINTER, DIMENSION(:)    :: XWATERTABLED=>NULL()
!
REAL, POINTER, DIMENSION(:,:)  :: XTAB_FSAT=>NULL()
REAL, POINTER, DIMENSION(:,:)  :: XTAB_WTOP=>NULL()
REAL, POINTER, DIMENSION(:,:)  :: XTAB_FWET=>NULL()
!
REAL, POINTER, DIMENSION(:,:)  :: XD_ICE=>NULL()
REAL, POINTER, DIMENSION(:,:)  :: XKSAT_ICE=>NULL()
!
!TRIP and Flood scheme
!
LOGICAL, POINTER               :: LTRIP=>NULL()
LOGICAL, POINTER               :: LFLOOD=>NULL()
REAL, POINTER, DIMENSION(:)    :: XHFLOOD=>NULL()      
REAL, POINTER, DIMENSION(:)    :: XFFLOOD=>NULL()      
REAL, POINTER, DIMENSION(:)    :: XCPL_LE_FLOOD=>NULL()
REAL, POINTER, DIMENSION(:)    :: XCPL_PFLOOD=>NULL()
REAL, POINTER, DIMENSION(:)    :: XCPL_IFLOOD=>NULL()
REAL, POINTER, DIMENSION(:)    :: XCPL_DRAIN=>NULL()
REAL, POINTER, DIMENSION(:)    :: XCPL_RUNOFF=>NULL()
REAL, POINTER, DIMENSION(:,:)  :: XZ0_FLOOD=>NULL()
!
CONTAINS

SUBROUTINE ISBA_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_ISBA_N:ISBA_GOTO_MODEL',0,ZHOOK_HANDLE)
ISBA_MODEL(KFROM)%NSIZE_NATURE_P=>NSIZE_NATURE_P
ISBA_MODEL(KFROM)%NR_NATURE_P=>NR_NATURE_P
ISBA_MODEL(KFROM)%XPATCH=>XPATCH
ISBA_MODEL(KFROM)%XVEGTYPE=>XVEGTYPE
ISBA_MODEL(KFROM)%XVEGTYPE_PATCH=>XVEGTYPE_PATCH
ISBA_MODEL(KFROM)%XSODELX=>XSODELX
ISBA_MODEL(KFROM)%XZS=>XZS
ISBA_MODEL(KFROM)%XCOVER=>XCOVER
ISBA_MODEL(KFROM)%LCOVER=>LCOVER
ISBA_MODEL(KFROM)%XALBNIR_DRY=>XALBNIR_DRY
ISBA_MODEL(KFROM)%XALBVIS_DRY=>XALBVIS_DRY
ISBA_MODEL(KFROM)%XALBUV_DRY=>XALBUV_DRY
ISBA_MODEL(KFROM)%XALBNIR_WET=>XALBNIR_WET
ISBA_MODEL(KFROM)%XALBVIS_WET=>XALBVIS_WET
ISBA_MODEL(KFROM)%XALBUV_WET=>XALBUV_WET
ISBA_MODEL(KFROM)%XALBNIR_SOIL=>XALBNIR_SOIL
ISBA_MODEL(KFROM)%XALBVIS_SOIL=>XALBVIS_SOIL
ISBA_MODEL(KFROM)%XALBUV_SOIL=>XALBUV_SOIL
ISBA_MODEL(KFROM)%XEMIS_NAT=>XEMIS_NAT
ISBA_MODEL(KFROM)%XTSRAD_NAT=>XTSRAD_NAT
ISBA_MODEL(KFROM)%XAOSIP=>XAOSIP
ISBA_MODEL(KFROM)%XAOSIM=>XAOSIM
ISBA_MODEL(KFROM)%XAOSJP=>XAOSJP
ISBA_MODEL(KFROM)%XAOSJM=>XAOSJM
ISBA_MODEL(KFROM)%XHO2IP=>XHO2IP
ISBA_MODEL(KFROM)%XHO2IM=>XHO2IM
ISBA_MODEL(KFROM)%XHO2JP=>XHO2JP
ISBA_MODEL(KFROM)%XHO2JM=>XHO2JM
ISBA_MODEL(KFROM)%XZ0EFFIP=>XZ0EFFIP
ISBA_MODEL(KFROM)%XZ0EFFIM=>XZ0EFFIM
ISBA_MODEL(KFROM)%XZ0EFFJP=>XZ0EFFJP
ISBA_MODEL(KFROM)%XZ0EFFJM=>XZ0EFFJM
ISBA_MODEL(KFROM)%XZ0EFFJPDIR=>XZ0EFFJPDIR
ISBA_MODEL(KFROM)%XZ0REL=>XZ0REL
ISBA_MODEL(KFROM)%XSSO_SLOPE=>XSSO_SLOPE
ISBA_MODEL(KFROM)%XSSO_STDEV=>XSSO_STDEV
ISBA_MODEL(KFROM)%XZ0_O_Z0H=>XZ0_O_Z0H
ISBA_MODEL(KFROM)%XALBNIR=>XALBNIR
ISBA_MODEL(KFROM)%XALBVIS=>XALBVIS
ISBA_MODEL(KFROM)%XALBUV=>XALBUV
ISBA_MODEL(KFROM)%XEMIS=>XEMIS
ISBA_MODEL(KFROM)%XZ0=>XZ0
ISBA_MODEL(KFROM)%XALBNIR_VEG=>XALBNIR_VEG
ISBA_MODEL(KFROM)%XALBVIS_VEG=>XALBVIS_VEG
ISBA_MODEL(KFROM)%XALBUV_VEG=>XALBUV_VEG
ISBA_MODEL(KFROM)%XVEG=>XVEG
ISBA_MODEL(KFROM)%XWRMAX_CF=>XWRMAX_CF
ISBA_MODEL(KFROM)%XRSMIN=>XRSMIN
ISBA_MODEL(KFROM)%XGAMMA=>XGAMMA
ISBA_MODEL(KFROM)%XCV=>XCV
ISBA_MODEL(KFROM)%XRGL=>XRGL
ISBA_MODEL(KFROM)%XROOTFRAC=>XROOTFRAC
ISBA_MODEL(KFROM)%XBSLAI=>XBSLAI
ISBA_MODEL(KFROM)%XLAIMIN=>XLAIMIN
ISBA_MODEL(KFROM)%XSEFOLD=>XSEFOLD
ISBA_MODEL(KFROM)%XH_TREE=>XH_TREE
ISBA_MODEL(KFROM)%XANF=>XANF
ISBA_MODEL(KFROM)%XPSTF=>XPSTF
ISBA_MODEL(KFROM)%XGPP=>XGPP
ISBA_MODEL(KFROM)%XRDK=>XRDK
ISBA_MODEL(KFROM)%XANMAX=>XANMAX
ISBA_MODEL(KFROM)%XFZERO=>XFZERO
ISBA_MODEL(KFROM)%XEPSO=>XEPSO
ISBA_MODEL(KFROM)%XGAMM=>XGAMM
ISBA_MODEL(KFROM)%XQDGAMM=>XQDGAMM
ISBA_MODEL(KFROM)%XGMES=>XGMES
ISBA_MODEL(KFROM)%XRE25=>XRE25
ISBA_MODEL(KFROM)%XQDGMES=>XQDGMES
ISBA_MODEL(KFROM)%XT1GMES=>XT1GMES
ISBA_MODEL(KFROM)%XT2GMES=>XT2GMES
ISBA_MODEL(KFROM)%XAMAX=>XAMAX
ISBA_MODEL(KFROM)%XQDAMAX=>XQDAMAX
ISBA_MODEL(KFROM)%XT1AMAX=>XT1AMAX
ISBA_MODEL(KFROM)%XT2AMAX=>XT2AMAX
ISBA_MODEL(KFROM)%LSTRESS=>LSTRESS
ISBA_MODEL(KFROM)%XF2I=>XF2I
ISBA_MODEL(KFROM)%XGC=>XGC
ISBA_MODEL(KFROM)%XAH=>XAH
ISBA_MODEL(KFROM)%XBH=>XBH
ISBA_MODEL(KFROM)%XDMAX=>XDMAX
ISBA_MODEL(KFROM)%XCE_NITRO=>XCE_NITRO
ISBA_MODEL(KFROM)%XCF_NITRO=>XCF_NITRO
ISBA_MODEL(KFROM)%XCNA_NITRO=>XCNA_NITRO
ISBA_MODEL(KFROM)%XBSL_INIT_NITRO=>XBSL_INIT_NITRO
ISBA_MODEL(KFROM)%XSAND=>XSAND
ISBA_MODEL(KFROM)%XCLAY=>XCLAY
ISBA_MODEL(KFROM)%XRUNOFFB=>XRUNOFFB
ISBA_MODEL(KFROM)%XWDRAIN=>XWDRAIN
ISBA_MODEL(KFROM)%XTAUICE=>XTAUICE
ISBA_MODEL(KFROM)%XGAMMAT=>XGAMMAT
ISBA_MODEL(KFROM)%XDG=>XDG
ISBA_MODEL(KFROM)%XRUNOFFD=>XRUNOFFD
ISBA_MODEL(KFROM)%XC1SAT=>XC1SAT
ISBA_MODEL(KFROM)%XC2REF=>XC2REF
ISBA_MODEL(KFROM)%XC3=>XC3
ISBA_MODEL(KFROM)%XC4B=>XC4B
ISBA_MODEL(KFROM)%XC4REF=>XC4REF
ISBA_MODEL(KFROM)%XACOEF=>XACOEF
ISBA_MODEL(KFROM)%XPCOEF=>XPCOEF
ISBA_MODEL(KFROM)%XWFC=>XWFC
ISBA_MODEL(KFROM)%XWWILT=>XWWILT
ISBA_MODEL(KFROM)%XWSAT=>XWSAT
ISBA_MODEL(KFROM)%XBCOEF=>XBCOEF
ISBA_MODEL(KFROM)%XCONDSAT=>XCONDSAT
ISBA_MODEL(KFROM)%XMPOTSAT=>XMPOTSAT
ISBA_MODEL(KFROM)%XCGSAT=>XCGSAT
ISBA_MODEL(KFROM)%XHCAPSOIL=>XHCAPSOIL
ISBA_MODEL(KFROM)%XCONDDRY=>XCONDDRY
ISBA_MODEL(KFROM)%XCONDSLD=>XCONDSLD
ISBA_MODEL(KFROM)%XTDEEP=>XTDEEP
ISBA_MODEL(KFROM)%XWR=>XWR
ISBA_MODEL(KFROM)%XTG=>XTG
ISBA_MODEL(KFROM)%XWG=>XWG
ISBA_MODEL(KFROM)%XWGI=>XWGI
ISBA_MODEL(KFROM)%XRESA=>XRESA
ISBA_MODEL(KFROM)%XPCPS=>XPCPS
ISBA_MODEL(KFROM)%XPLVTT=>XPLVTT
ISBA_MODEL(KFROM)%XPLSTT=>XPLSTT
ISBA_MODEL(KFROM)%XLAI=>XLAI
ISBA_MODEL(KFROM)%XAN=>XAN
ISBA_MODEL(KFROM)%XPST=>XPST
ISBA_MODEL(KFROM)%XANDAY=>XANDAY
ISBA_MODEL(KFROM)%XANFM=>XANFM
ISBA_MODEL(KFROM)%XLE=>XLE
ISBA_MODEL(KFROM)%XRESPBSTR=>XRESPBSTR
ISBA_MODEL(KFROM)%XRESPBSTR2=>XRESPBSTR2
ISBA_MODEL(KFROM)%XBIOMASSTR2_LAST=>XBIOMASSTR2_LAST
ISBA_MODEL(KFROM)%XBIOMASSTR2=>XBIOMASSTR2
ISBA_MODEL(KFROM)%XBIOMASS_LAST=>XBIOMASS_LAST
ISBA_MODEL(KFROM)%XBIOMASSTR_LAST=>XBIOMASSTR_LAST
ISBA_MODEL(KFROM)%TSEED=>TSEED
ISBA_MODEL(KFROM)%TREAP=>TREAP
ISBA_MODEL(KFROM)%XWATSUP=>XWATSUP
ISBA_MODEL(KFROM)%XIRRIG=>XIRRIG
!SGH scheme
!
ISBA_MODEL(KFROM)%XTI_MIN=>XTI_MIN
ISBA_MODEL(KFROM)%XTI_MAX=>XTI_MAX
ISBA_MODEL(KFROM)%XTI_MOY=>XTI_MOY
ISBA_MODEL(KFROM)%XTI_STD=>XTI_STD
ISBA_MODEL(KFROM)%XTI_SKEW=>XTI_SKEW
ISBA_MODEL(KFROM)%XMUF=>XMUF
ISBA_MODEL(KFROM)%XFSAT=>XFSAT
ISBA_MODEL(KFROM)%XFWET=>XFWET
ISBA_MODEL(KFROM)%XWATERTABLED=>XWATERTABLED
!
ISBA_MODEL(KFROM)%XTAB_FSAT=>XTAB_FSAT
ISBA_MODEL(KFROM)%XTAB_WTOP=>XTAB_WTOP
ISBA_MODEL(KFROM)%XTAB_FWET=>XTAB_FWET
!                          
ISBA_MODEL(KFROM)%XD_ICE=>XD_ICE
ISBA_MODEL(KFROM)%XKSAT_ICE=>XKSAT_ICE
!
!Flood scheme
!
ISBA_MODEL(KFROM)%XZ0_FLOOD=>XZ0_FLOOD
ISBA_MODEL(KFROM)%XHFLOOD=>XHFLOOD    
ISBA_MODEL(KFROM)%XFFLOOD=>XFFLOOD     
ISBA_MODEL(KFROM)%XCPL_LE_FLOOD=>XCPL_LE_FLOOD
ISBA_MODEL(KFROM)%XCPL_PFLOOD=>XCPL_PFLOOD
ISBA_MODEL(KFROM)%XCPL_IFLOOD=>XCPL_IFLOOD
ISBA_MODEL(KFROM)%XCPL_DRAIN=>XCPL_DRAIN
ISBA_MODEL(KFROM)%XCPL_RUNOFF=>XCPL_RUNOFF
!
! Current model is set to model KTO
CROUGH=>ISBA_MODEL(KTO)%CROUGH
CISBA=>ISBA_MODEL(KTO)%CISBA
CPHOTO=>ISBA_MODEL(KTO)%CPHOTO
CALBEDO=>ISBA_MODEL(KTO)%CALBEDO
CRUNOFF=>ISBA_MODEL(KTO)%CRUNOFF
CSCOND=>ISBA_MODEL(KTO)%CSCOND
CC1DRY=>ISBA_MODEL(KTO)%CC1DRY
CSOILFRZ=>ISBA_MODEL(KTO)%CSOILFRZ
CDIFSFCOND=>ISBA_MODEL(KTO)%CDIFSFCOND
CSNOWRES=>ISBA_MODEL(KTO)%CSNOWRES
CRESPSL=>ISBA_MODEL(KTO)%CRESPSL
CCPSURF=>ISBA_MODEL(KTO)%CCPSURF
LTEMP_ARP=>ISBA_MODEL(KTO)%LTEMP_ARP
LGLACIER=>ISBA_MODEL(KTO)%LGLACIER
LCANOPY=>ISBA_MODEL(KTO)%LCANOPY
LCANOPY_DRAG=>ISBA_MODEL(KTO)%LCANOPY_DRAG
LECOCLIMAP=>ISBA_MODEL(KTO)%LECOCLIMAP
NSIZE_NATURE_P=>ISBA_MODEL(KTO)%NSIZE_NATURE_P
NR_NATURE_P=>ISBA_MODEL(KTO)%NR_NATURE_P
XPATCH=>ISBA_MODEL(KTO)%XPATCH
XVEGTYPE=>ISBA_MODEL(KTO)%XVEGTYPE
XVEGTYPE_PATCH=>ISBA_MODEL(KTO)%XVEGTYPE_PATCH
NPATCH=>ISBA_MODEL(KTO)%NPATCH
NGROUND_LAYER=>ISBA_MODEL(KTO)%NGROUND_LAYER
NTEMPLAYER_ARP=>ISBA_MODEL(KTO)%NTEMPLAYER_ARP
XSODELX=>ISBA_MODEL(KTO)%XSODELX
XZS=>ISBA_MODEL(KTO)%XZS
XCOVER=>ISBA_MODEL(KTO)%XCOVER
LCOVER=>ISBA_MODEL(KTO)%LCOVER
XALBNIR_DRY=>ISBA_MODEL(KTO)%XALBNIR_DRY
XALBVIS_DRY=>ISBA_MODEL(KTO)%XALBVIS_DRY
XALBUV_DRY=>ISBA_MODEL(KTO)%XALBUV_DRY
XALBNIR_WET=>ISBA_MODEL(KTO)%XALBNIR_WET
XALBVIS_WET=>ISBA_MODEL(KTO)%XALBVIS_WET
XALBUV_WET=>ISBA_MODEL(KTO)%XALBUV_WET
XALBNIR_SOIL=>ISBA_MODEL(KTO)%XALBNIR_SOIL
XALBVIS_SOIL=>ISBA_MODEL(KTO)%XALBVIS_SOIL
XALBUV_SOIL=>ISBA_MODEL(KTO)%XALBUV_SOIL
XEMIS_NAT=>ISBA_MODEL(KTO)%XEMIS_NAT
XTSRAD_NAT=>ISBA_MODEL(KTO)%XTSRAD_NAT
XAOSIP=>ISBA_MODEL(KTO)%XAOSIP
XAOSIM=>ISBA_MODEL(KTO)%XAOSIM
XAOSJP=>ISBA_MODEL(KTO)%XAOSJP
XAOSJM=>ISBA_MODEL(KTO)%XAOSJM
XHO2IP=>ISBA_MODEL(KTO)%XHO2IP
XHO2IM=>ISBA_MODEL(KTO)%XHO2IM
XHO2JP=>ISBA_MODEL(KTO)%XHO2JP
XHO2JM=>ISBA_MODEL(KTO)%XHO2JM
XZ0EFFIP=>ISBA_MODEL(KTO)%XZ0EFFIP
XZ0EFFIM=>ISBA_MODEL(KTO)%XZ0EFFIM
XZ0EFFJP=>ISBA_MODEL(KTO)%XZ0EFFJP
XZ0EFFJM=>ISBA_MODEL(KTO)%XZ0EFFJM
XZ0EFFJPDIR=>ISBA_MODEL(KTO)%XZ0EFFJPDIR
XZ0REL=>ISBA_MODEL(KTO)%XZ0REL
XSSO_SLOPE=>ISBA_MODEL(KTO)%XSSO_SLOPE
XSSO_STDEV=>ISBA_MODEL(KTO)%XSSO_STDEV
XZ0_O_Z0H=>ISBA_MODEL(KTO)%XZ0_O_Z0H
XALBNIR=>ISBA_MODEL(KTO)%XALBNIR
XALBVIS=>ISBA_MODEL(KTO)%XALBVIS
XALBUV=>ISBA_MODEL(KTO)%XALBUV
XEMIS=>ISBA_MODEL(KTO)%XEMIS
XZ0=>ISBA_MODEL(KTO)%XZ0
XALBNIR_VEG=>ISBA_MODEL(KTO)%XALBNIR_VEG
XALBVIS_VEG=>ISBA_MODEL(KTO)%XALBVIS_VEG
XALBUV_VEG=>ISBA_MODEL(KTO)%XALBUV_VEG
XVEG=>ISBA_MODEL(KTO)%XVEG
XWRMAX_CF=>ISBA_MODEL(KTO)%XWRMAX_CF
XRSMIN=>ISBA_MODEL(KTO)%XRSMIN
XGAMMA=>ISBA_MODEL(KTO)%XGAMMA
XCV=>ISBA_MODEL(KTO)%XCV
XRGL=>ISBA_MODEL(KTO)%XRGL
XROOTFRAC=>ISBA_MODEL(KTO)%XROOTFRAC
XABC=>ISBA_MODEL(KTO)%XABC
XPOI=>ISBA_MODEL(KTO)%XPOI
XBSLAI=>ISBA_MODEL(KTO)%XBSLAI
XLAIMIN=>ISBA_MODEL(KTO)%XLAIMIN
XSEFOLD=>ISBA_MODEL(KTO)%XSEFOLD
XH_TREE=>ISBA_MODEL(KTO)%XH_TREE
XANF=>ISBA_MODEL(KTO)%XANF
XPSTF=>ISBA_MODEL(KTO)%XPSTF
XANMAX=>ISBA_MODEL(KTO)%XANMAX
XFZERO=>ISBA_MODEL(KTO)%XFZERO
XEPSO=>ISBA_MODEL(KTO)%XEPSO
XGAMM=>ISBA_MODEL(KTO)%XGAMM
XQDGAMM=>ISBA_MODEL(KTO)%XQDGAMM
XGMES=>ISBA_MODEL(KTO)%XGMES
XRE25=>ISBA_MODEL(KTO)%XRE25
XQDGMES=>ISBA_MODEL(KTO)%XQDGMES
XT1GMES=>ISBA_MODEL(KTO)%XT1GMES
XT2GMES=>ISBA_MODEL(KTO)%XT2GMES
XAMAX=>ISBA_MODEL(KTO)%XAMAX
XQDAMAX=>ISBA_MODEL(KTO)%XQDAMAX
XT1AMAX=>ISBA_MODEL(KTO)%XT1AMAX
XT2AMAX=>ISBA_MODEL(KTO)%XT2AMAX
LSTRESS=>ISBA_MODEL(KTO)%LSTRESS
XF2I=>ISBA_MODEL(KTO)%XF2I
XGC=>ISBA_MODEL(KTO)%XGC
XAH=>ISBA_MODEL(KTO)%XAH
XBH=>ISBA_MODEL(KTO)%XBH
XDMAX=>ISBA_MODEL(KTO)%XDMAX
XCE_NITRO=>ISBA_MODEL(KTO)%XCE_NITRO
XCF_NITRO=>ISBA_MODEL(KTO)%XCF_NITRO
XCNA_NITRO=>ISBA_MODEL(KTO)%XCNA_NITRO
XBSL_INIT_NITRO=>ISBA_MODEL(KTO)%XBSL_INIT_NITRO
XSAND=>ISBA_MODEL(KTO)%XSAND
XCLAY=>ISBA_MODEL(KTO)%XCLAY
XRUNOFFB=>ISBA_MODEL(KTO)%XRUNOFFB
XWDRAIN=>ISBA_MODEL(KTO)%XWDRAIN
XTAUICE=>ISBA_MODEL(KTO)%XTAUICE
XGAMMAT=>ISBA_MODEL(KTO)%XGAMMAT
XDG=>ISBA_MODEL(KTO)%XDG
XRUNOFFD=>ISBA_MODEL(KTO)%XRUNOFFD
XC1SAT=>ISBA_MODEL(KTO)%XC1SAT
XC2REF=>ISBA_MODEL(KTO)%XC2REF
XC3=>ISBA_MODEL(KTO)%XC3
XC4B=>ISBA_MODEL(KTO)%XC4B
XC4REF=>ISBA_MODEL(KTO)%XC4REF
XACOEF=>ISBA_MODEL(KTO)%XACOEF
XPCOEF=>ISBA_MODEL(KTO)%XPCOEF
XWFC=>ISBA_MODEL(KTO)%XWFC
XWWILT=>ISBA_MODEL(KTO)%XWWILT
XWSAT=>ISBA_MODEL(KTO)%XWSAT
XBCOEF=>ISBA_MODEL(KTO)%XBCOEF
XCONDSAT=>ISBA_MODEL(KTO)%XCONDSAT
XMPOTSAT=>ISBA_MODEL(KTO)%XMPOTSAT
XCGSAT=>ISBA_MODEL(KTO)%XCGSAT
XHCAPSOIL=>ISBA_MODEL(KTO)%XHCAPSOIL
XCONDDRY=>ISBA_MODEL(KTO)%XCONDDRY
XCONDSLD=>ISBA_MODEL(KTO)%XCONDSLD
XTDEEP=>ISBA_MODEL(KTO)%XTDEEP
TSNOW=>ISBA_MODEL(KTO)%TSNOW
XWR=>ISBA_MODEL(KTO)%XWR
XTG=>ISBA_MODEL(KTO)%XTG
XWG=>ISBA_MODEL(KTO)%XWG
XWGI=>ISBA_MODEL(KTO)%XWGI
XRESA=>ISBA_MODEL(KTO)%XRESA
XPCPS=>ISBA_MODEL(KTO)%XPCPS
XPLVTT=>ISBA_MODEL(KTO)%XPLVTT
XPLSTT=>ISBA_MODEL(KTO)%XPLSTT
XLAI=>ISBA_MODEL(KTO)%XLAI
XAN=>ISBA_MODEL(KTO)%XAN
XPST=>ISBA_MODEL(KTO)%XPST
XGPP=>ISBA_MODEL(KTO)%XGPP
XRDK=>ISBA_MODEL(KTO)%XRDK
XANDAY=>ISBA_MODEL(KTO)%XANDAY
XANFM=>ISBA_MODEL(KTO)%XANFM
XLE=>ISBA_MODEL(KTO)%XLE
XRESPBSTR=>ISBA_MODEL(KTO)%XRESPBSTR
XRESPBSTR2=>ISBA_MODEL(KTO)%XRESPBSTR2
XBIOMASSTR2_LAST=>ISBA_MODEL(KTO)%XBIOMASSTR2_LAST
XBIOMASSTR2=>ISBA_MODEL(KTO)%XBIOMASSTR2
XBIOMASS_LAST=>ISBA_MODEL(KTO)%XBIOMASS_LAST
XBIOMASSTR_LAST=>ISBA_MODEL(KTO)%XBIOMASSTR_LAST
TTIME=>ISBA_MODEL(KTO)%TTIME
XTSTEP=>ISBA_MODEL(KTO)%XTSTEP
XOUT_TSTEP=>ISBA_MODEL(KTO)%XOUT_TSTEP
TSEED=>ISBA_MODEL(KTO)%TSEED
TREAP=>ISBA_MODEL(KTO)%TREAP
XWATSUP=>ISBA_MODEL(KTO)%XWATSUP
XIRRIG=>ISBA_MODEL(KTO)%XIRRIG
XCGMAX=>ISBA_MODEL(KTO)%XCGMAX
!SGH scheme
!
CTOPREG=>ISBA_MODEL(KTO)%CTOPREG
CKSAT=>ISBA_MODEL(KTO)%CKSAT
CRAIN=>ISBA_MODEL(KTO)%CRAIN
CHORT=>ISBA_MODEL(KTO)%CHORT
!
XTI_MIN=>ISBA_MODEL(KTO)%XTI_MIN
XTI_MAX=>ISBA_MODEL(KTO)%XTI_MAX
XTI_MOY=>ISBA_MODEL(KTO)%XTI_MOY
XTI_STD=>ISBA_MODEL(KTO)%XTI_STD
XTI_SKEW=>ISBA_MODEL(KTO)%XTI_SKEW
XMUF=>ISBA_MODEL(KTO)%XMUF
XFSAT=>ISBA_MODEL(KTO)%XFSAT
XFWET=>ISBA_MODEL(KTO)%XFWET
XWATERTABLED=>ISBA_MODEL(KTO)%XWATERTABLED
!
XTAB_FSAT=>ISBA_MODEL(KTO)%XTAB_FSAT
XTAB_WTOP=>ISBA_MODEL(KTO)%XTAB_WTOP
XTAB_FWET=>ISBA_MODEL(KTO)%XTAB_FWET
!
XD_ICE=>ISBA_MODEL(KTO)%XD_ICE
XKSAT_ICE=>ISBA_MODEL(KTO)%XKSAT_ICE
!
!TRIP and Flood scheme
!
LTRIP=>ISBA_MODEL(KTO)%LTRIP
LFLOOD=>ISBA_MODEL(KTO)%LFLOOD
XZ0_FLOOD=>ISBA_MODEL(KTO)%XZ0_FLOOD
XHFLOOD=>ISBA_MODEL(KTO)%XHFLOOD    
XFFLOOD=>ISBA_MODEL(KTO)%XFFLOOD     
XCPL_LE_FLOOD=>ISBA_MODEL(KTO)%XCPL_LE_FLOOD
XCPL_PFLOOD=>ISBA_MODEL(KTO)%XCPL_PFLOOD
XCPL_IFLOOD=>ISBA_MODEL(KTO)%XCPL_IFLOOD
XCPL_DRAIN=>ISBA_MODEL(KTO)%XCPL_DRAIN
XCPL_RUNOFF=>ISBA_MODEL(KTO)%XCPL_RUNOFF
!
IF (LHOOK) CALL DR_HOOK('MODD_ISBA_N:ISBA_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE ISBA_GOTO_MODEL

END MODULE MODD_ISBA_n
