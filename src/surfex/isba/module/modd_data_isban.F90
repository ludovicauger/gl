!     ##################
      MODULE MODD_DATA_ISBA_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##################
!
!!****  *MODD_DATA_ISBA - declaration of DATA surface parameters for ISBA scheme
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
!!	V. Masson  *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       05/2005
!
!*       0.   DECLARATIONS
!             ------------
!
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
IMPLICIT NONE

TYPE DATA_ISBA_t
!-------------------------------------------------------------------------------
!
! Mask and number of grid elements containing patches/tiles:
!
  REAL, POINTER, DIMENSION(:,:)  :: XDATA_VEGTYPE       ! fraction of each vegetation type for
!                                                  ! each grid mesh                          (-)
!
!-------------------------------------------------------------------------------
!
  INTEGER                       :: NTIME               ! number of time data
!                                                      ! for VEG, LAI, EMIS, Z0
!
! Input Parameters, per patch:
!
! - vegetation + bare soil:
!
  REAL, POINTER, DIMENSION(:,:) :: XDATA_Z0_O_Z0H         ! ratio of surface roughness lengths
!                                                      ! (momentum to heat)                      (-)
  REAL, POINTER, DIMENSION(:,:,:) :: XDATA_EMIS             ! surface emissivity                      (-)
  REAL, POINTER, DIMENSION(:,:,:) :: XDATA_Z0               ! surface roughness length                (m)
!
! - vegetation:
!
  REAL, POINTER, DIMENSION(:,:) :: XDATA_ALBNIR_VEG       ! vegetation near-infra-red albedo        (-)
  REAL, POINTER, DIMENSION(:,:) :: XDATA_ALBVIS_VEG       ! vegetation visible albedo               (-)
  REAL, POINTER, DIMENSION(:,:) :: XDATA_ALBUV_VEG        ! vegetation UV albedo                    (-)
!
! - vegetation: default option (Jarvis) and general parameters:
!
  REAL, POINTER, DIMENSION(:,:,:) :: XDATA_VEG            ! vegetation cover fraction               (-)
  REAL, POINTER, DIMENSION(:,:) :: XDATA_WRMAX_CF         ! coefficient for maximum water 
!                                                      ! interception 
!                                                      ! storage capacity on the vegetation      (-)
  REAL, POINTER, DIMENSION(:,:) :: XDATA_RSMIN            ! minimum stomatal resistance             (s/m)
  REAL, POINTER, DIMENSION(:,:) :: XDATA_GAMMA            ! coefficient for the calculation
!                                                      ! of the surface stomatal
!                                                      ! resistance
  REAL, POINTER, DIMENSION(:,:) :: XDATA_CV               ! vegetation thermal inertia coefficient  (K m2/J)
  REAL, POINTER, DIMENSION(:,:) :: XDATA_RGL              ! maximum solar radiation
!                                                      ! usable in photosynthesis                (W/m2)
  REAL, POINTER, DIMENSION(:,:,:) :: XDATA_ROOTFRAC       ! root fraction profile ('DIF' option)
!
!-------------------------------------------------------------------------------
!
! - vegetation: Ags parameters ('AGS', 'LAI', 'AST', 'LST', 'NIT' options)
!
  REAL, POINTER, DIMENSION(:,:)    :: XDATA_BSLAI        ! ratio d(biomass)/d(lai)                 (kg/m2)
  REAL, POINTER, DIMENSION(:,:)    :: XDATA_LAIMIN       ! minimum LAI (Leaf Area Index)           (m2/m2)
  REAL, POINTER, DIMENSION(:,:)    :: XDATA_SEFOLD       ! e-folding time for senescence           (s)
  REAL, POINTER, DIMENSION(:,:)    :: XDATA_H_TREE       ! height of trees                         (m)
  REAL, POINTER, DIMENSION(:,:)    :: XDATA_GMES         ! mesophyll conductance                   (m s-1)
  REAL, POINTER, DIMENSION(:,:)    :: XDATA_RE25         ! Ecosystem respiration parameter         (kg/kg.m.s-1)
!
!-------------------------------------------------------------------------------
!
! - vegetation: Ags Stress parameters ('AST', 'LST', 'NIT' options)
!
  LOGICAL, POINTER, DIMENSION(:,:) :: LDATA_STRESS       ! vegetation response type to water
!                                                     ! stress (true:defensive false:offensive) (-)
  REAL, POINTER, DIMENSION(:,:)    :: XDATA_F2I          ! critical normilized soil water 
!                                                     ! content for stress parameterisation
  REAL, POINTER, DIMENSION(:,:)    :: XDATA_GC           ! cuticular conductance                   (m s-1)
  REAL, POINTER, DIMENSION(:,:)    :: XDATA_DMAX         ! maximum air saturation deficit
!                                                     ! tolerate by vegetation                  (kg/kg)
!
  REAL, POINTER, DIMENSION(:,:)    :: XDATA_BSLAI_ST     ! ratio d(biomass)/d(lai)                 (kg/m2)
  REAL, POINTER, DIMENSION(:,:)    :: XDATA_SEFOLD_ST    ! e-folding time for senescence           (s)
  REAL, POINTER, DIMENSION(:,:)    :: XDATA_GMES_ST      ! mesophyll conductance                   (m s-1)
  REAL, POINTER, DIMENSION(:,:)    :: XDATA_GC_ST        ! cuticular conductance                   (m s-1)
  REAL, POINTER, DIMENSION(:,:)    :: XDATA_DMAX_ST      ! maximum air saturation deficit
!-------------------------------------------------------------------------------
!
! - vegetation: Ags Nitrogen-model parameters ('NIT' option)
!
  REAL, POINTER, DIMENSION(:,:)    :: XDATA_CE_NITRO       ! leaf aera ratio sensitivity to 
!                                                       ! nitrogen concentration                (m2/kg)
  REAL, POINTER, DIMENSION(:,:)    :: XDATA_CF_NITRO       ! lethal minimum value of leaf area
!                                                       ! ratio                                 (m2/kg)
  REAL, POINTER, DIMENSION(:,:)    :: XDATA_CNA_NITRO      ! nitrogen concentration of active 
!                                                       ! biomass                               (kg/kg)
!
!-------------------------------------------------------------------------------
!
! - soil: primary parameters
!
  REAL, POINTER, DIMENSION(:,:,:)  :: XDATA_DG            ! soil layer thicknesses                  (m)
!                                                      ! NOTE: in Force-Restore mode, the 
!                                                      ! uppermost layer thickness is superficial
!                                                      ! and is only explicitly used for soil 
!                                                      ! water phase changes                     (m)
!
! - bare soil albedo
!
  REAL, POINTER, DIMENSION(:,:) :: XDATA_ALBNIR_SOIL      ! soil near-infra-red albedo        (-)
  REAL, POINTER, DIMENSION(:,:) :: XDATA_ALBVIS_SOIL      ! soil visible albedo               (-)
  REAL, POINTER, DIMENSION(:,:) :: XDATA_ALBUV_SOIL       ! soil UV albedo                    (-)
!
!-------------------------------------------------------------------------------
!
! - Vegetation: Ags Prognostic (YPHOTO = ('LAI', 'LST', or 'NIT') or prescribed (YPHOTO='NON', 'AGS' or 'LST')
!
  REAL, POINTER, DIMENSION(:,:,:)     :: XDATA_LAI          ! Leaf Area Index                         (m2/m2)
!
!-------------------------------------------------------------------------------
!

END TYPE DATA_ISBA_t

TYPE(DATA_ISBA_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: DATA_ISBA_MODEL

INTEGER, POINTER :: NTIME=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_VEGTYPE=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XDATA_Z0_O_Z0H=>NULL()
REAL, POINTER, DIMENSION(:,:,:) :: XDATA_EMIS=>NULL()
REAL, POINTER, DIMENSION(:,:,:) :: XDATA_Z0=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XDATA_ALBNIR_VEG=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XDATA_ALBVIS_VEG=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XDATA_ALBUV_VEG=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XDATA_ALBNIR_SOIL=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XDATA_ALBVIS_SOIL=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XDATA_ALBUV_SOIL=>NULL()
REAL, POINTER, DIMENSION(:,:,:) :: XDATA_VEG=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XDATA_WRMAX_CF=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XDATA_RSMIN=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XDATA_GAMMA=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XDATA_CV=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XDATA_RGL=>NULL()
REAL, POINTER, DIMENSION(:,:,:) :: XDATA_ROOTFRAC=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_BSLAI=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_LAIMIN=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_SEFOLD=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_H_TREE=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_GMES=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_RE25=>NULL()
LOGICAL, POINTER, DIMENSION(:,:) :: LDATA_STRESS=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_F2I=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_GC=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_DMAX=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_BSLAI_ST=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_SEFOLD_ST=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_GMES_ST=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_GC_ST=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_DMAX_ST=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_CE_NITRO=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_CF_NITRO=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_CNA_NITRO=>NULL()
REAL, POINTER, DIMENSION(:,:,:)  :: XDATA_DG=>NULL()
REAL, POINTER, DIMENSION(:,:,:)     :: XDATA_LAI=>NULL()

CONTAINS

SUBROUTINE DATA_ISBA_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_DATA_ISBA_N:DATA_ISBA_GOTO_MODEL',0,ZHOOK_HANDLE)
DATA_ISBA_MODEL(KFROM)%XDATA_VEGTYPE=>XDATA_VEGTYPE
DATA_ISBA_MODEL(KFROM)%XDATA_Z0_O_Z0H=>XDATA_Z0_O_Z0H
DATA_ISBA_MODEL(KFROM)%XDATA_EMIS=>XDATA_EMIS
DATA_ISBA_MODEL(KFROM)%XDATA_Z0=>XDATA_Z0
DATA_ISBA_MODEL(KFROM)%XDATA_ALBNIR_VEG=>XDATA_ALBNIR_VEG
DATA_ISBA_MODEL(KFROM)%XDATA_ALBVIS_VEG=>XDATA_ALBVIS_VEG
DATA_ISBA_MODEL(KFROM)%XDATA_ALBUV_VEG=>XDATA_ALBUV_VEG
DATA_ISBA_MODEL(KFROM)%XDATA_ALBNIR_SOIL=>XDATA_ALBNIR_SOIL
DATA_ISBA_MODEL(KFROM)%XDATA_ALBVIS_SOIL=>XDATA_ALBVIS_SOIL
DATA_ISBA_MODEL(KFROM)%XDATA_ALBUV_SOIL=>XDATA_ALBUV_SOIL
DATA_ISBA_MODEL(KFROM)%XDATA_VEG=>XDATA_VEG
DATA_ISBA_MODEL(KFROM)%XDATA_WRMAX_CF=>XDATA_WRMAX_CF
DATA_ISBA_MODEL(KFROM)%XDATA_RSMIN=>XDATA_RSMIN
DATA_ISBA_MODEL(KFROM)%XDATA_GAMMA=>XDATA_GAMMA
DATA_ISBA_MODEL(KFROM)%XDATA_CV=>XDATA_CV
DATA_ISBA_MODEL(KFROM)%XDATA_RGL=>XDATA_RGL
DATA_ISBA_MODEL(KFROM)%XDATA_ROOTFRAC=>XDATA_ROOTFRAC
DATA_ISBA_MODEL(KFROM)%XDATA_BSLAI=>XDATA_BSLAI
DATA_ISBA_MODEL(KFROM)%XDATA_LAIMIN=>XDATA_LAIMIN
DATA_ISBA_MODEL(KFROM)%XDATA_SEFOLD=>XDATA_SEFOLD
DATA_ISBA_MODEL(KFROM)%XDATA_H_TREE=>XDATA_H_TREE
DATA_ISBA_MODEL(KFROM)%XDATA_GMES=>XDATA_GMES
DATA_ISBA_MODEL(KFROM)%XDATA_RE25=>XDATA_RE25
DATA_ISBA_MODEL(KFROM)%LDATA_STRESS=>LDATA_STRESS
DATA_ISBA_MODEL(KFROM)%XDATA_F2I=>XDATA_F2I
DATA_ISBA_MODEL(KFROM)%XDATA_GC=>XDATA_GC
DATA_ISBA_MODEL(KFROM)%XDATA_DMAX=>XDATA_DMAX
DATA_ISBA_MODEL(KFROM)%XDATA_BSLAI_ST=>XDATA_BSLAI_ST
DATA_ISBA_MODEL(KFROM)%XDATA_SEFOLD_ST=>XDATA_SEFOLD_ST
DATA_ISBA_MODEL(KFROM)%XDATA_GMES_ST=>XDATA_GMES_ST
DATA_ISBA_MODEL(KFROM)%XDATA_GC_ST=>XDATA_GC_ST
DATA_ISBA_MODEL(KFROM)%XDATA_DMAX_ST=>XDATA_DMAX_ST
DATA_ISBA_MODEL(KFROM)%XDATA_CE_NITRO=>XDATA_CE_NITRO
DATA_ISBA_MODEL(KFROM)%XDATA_CF_NITRO=>XDATA_CF_NITRO
DATA_ISBA_MODEL(KFROM)%XDATA_CNA_NITRO=>XDATA_CNA_NITRO
DATA_ISBA_MODEL(KFROM)%XDATA_DG=>XDATA_DG
DATA_ISBA_MODEL(KFROM)%XDATA_LAI=>XDATA_LAI
!
! Current model is set to model KTO
NTIME=>DATA_ISBA_MODEL(KTO)%NTIME
XDATA_VEGTYPE=>DATA_ISBA_MODEL(KTO)%XDATA_VEGTYPE
XDATA_Z0_O_Z0H=>DATA_ISBA_MODEL(KTO)%XDATA_Z0_O_Z0H
XDATA_EMIS=>DATA_ISBA_MODEL(KTO)%XDATA_EMIS
XDATA_Z0=>DATA_ISBA_MODEL(KTO)%XDATA_Z0
XDATA_ALBNIR_VEG=>DATA_ISBA_MODEL(KTO)%XDATA_ALBNIR_VEG
XDATA_ALBVIS_VEG=>DATA_ISBA_MODEL(KTO)%XDATA_ALBVIS_VEG
XDATA_ALBUV_VEG=>DATA_ISBA_MODEL(KTO)%XDATA_ALBUV_VEG
XDATA_ALBNIR_SOIL=>DATA_ISBA_MODEL(KTO)%XDATA_ALBNIR_SOIL
XDATA_ALBVIS_SOIL=>DATA_ISBA_MODEL(KTO)%XDATA_ALBVIS_SOIL
XDATA_ALBUV_SOIL=>DATA_ISBA_MODEL(KTO)%XDATA_ALBUV_SOIL
XDATA_VEG=>DATA_ISBA_MODEL(KTO)%XDATA_VEG
XDATA_WRMAX_CF=>DATA_ISBA_MODEL(KTO)%XDATA_WRMAX_CF
XDATA_RSMIN=>DATA_ISBA_MODEL(KTO)%XDATA_RSMIN
XDATA_GAMMA=>DATA_ISBA_MODEL(KTO)%XDATA_GAMMA
XDATA_CV=>DATA_ISBA_MODEL(KTO)%XDATA_CV
XDATA_RGL=>DATA_ISBA_MODEL(KTO)%XDATA_RGL
XDATA_ROOTFRAC=>DATA_ISBA_MODEL(KTO)%XDATA_ROOTFRAC
XDATA_BSLAI=>DATA_ISBA_MODEL(KTO)%XDATA_BSLAI
XDATA_LAIMIN=>DATA_ISBA_MODEL(KTO)%XDATA_LAIMIN
XDATA_SEFOLD=>DATA_ISBA_MODEL(KTO)%XDATA_SEFOLD
XDATA_H_TREE=>DATA_ISBA_MODEL(KTO)%XDATA_H_TREE
XDATA_GMES=>DATA_ISBA_MODEL(KTO)%XDATA_GMES
XDATA_RE25=>DATA_ISBA_MODEL(KTO)%XDATA_RE25
LDATA_STRESS=>DATA_ISBA_MODEL(KTO)%LDATA_STRESS
XDATA_F2I=>DATA_ISBA_MODEL(KTO)%XDATA_F2I
XDATA_GC=>DATA_ISBA_MODEL(KTO)%XDATA_GC
XDATA_DMAX=>DATA_ISBA_MODEL(KTO)%XDATA_DMAX
XDATA_BSLAI_ST=>DATA_ISBA_MODEL(KTO)%XDATA_BSLAI_ST
XDATA_SEFOLD_ST=>DATA_ISBA_MODEL(KTO)%XDATA_SEFOLD_ST
XDATA_GMES_ST=>DATA_ISBA_MODEL(KTO)%XDATA_GMES_ST
XDATA_GC_ST=>DATA_ISBA_MODEL(KTO)%XDATA_GC_ST
XDATA_DMAX_ST=>DATA_ISBA_MODEL(KTO)%XDATA_DMAX_ST
XDATA_CE_NITRO=>DATA_ISBA_MODEL(KTO)%XDATA_CE_NITRO
XDATA_CF_NITRO=>DATA_ISBA_MODEL(KTO)%XDATA_CF_NITRO
XDATA_CNA_NITRO=>DATA_ISBA_MODEL(KTO)%XDATA_CNA_NITRO
XDATA_DG=>DATA_ISBA_MODEL(KTO)%XDATA_DG
XDATA_LAI=>DATA_ISBA_MODEL(KTO)%XDATA_LAI

IF (LHOOK) CALL DR_HOOK('MODD_DATA_ISBA_N:DATA_ISBA_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE DATA_ISBA_GOTO_MODEL

END MODULE MODD_DATA_ISBA_n
