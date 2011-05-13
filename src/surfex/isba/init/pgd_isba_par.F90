!     ########################
      MODULE MODI_PGD_ISBA_PAR
!     ########################
INTERFACE
      SUBROUTINE PGD_ISBA_PAR(HPROGRAM)
      
!
CHARACTER(LEN=6),    INTENT(IN)    :: HPROGRAM     ! Type of program
END SUBROUTINE PGD_ISBA_PAR
END INTERFACE
END MODULE MODI_PGD_ISBA_PAR
!
!
!     ##############################################################
      SUBROUTINE PGD_ISBA_PAR(HPROGRAM)
!     ##############################################################
!
!!**** *PGD_ISBA_PAR* monitor for averaging and interpolations of cover fractions
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!   
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson        Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    10/12/97
!!
!!       Modified 08/12/05, P. Le Moigne: user defined fields
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_DATA_COVER_PAR, ONLY : NVEGTYPE
USE MODD_SURF_PAR,       ONLY : XUNDEF
USE MODD_ISBA_GRID_n,    ONLY : NDIM
USE MODD_ISBA_n,         ONLY : LECOCLIMAP,                         &
                                 CISBA, CPHOTO,                      &
                                 NPATCH, NGROUND_LAYER 
USE MODD_DATA_ISBA_n,    ONLY : XDATA_VEG, XDATA_LAI,XDATA_RSMIN,XDATA_GAMMA,XDATA_WRMAX_CF, &
                                 XDATA_RGL,XDATA_CV,XDATA_DG,XDATA_Z0,XDATA_Z0_O_Z0H,         &
                                 XDATA_ALBNIR_VEG,XDATA_ALBVIS_VEG, XDATA_ALBUV_VEG,          &
                                 XDATA_ALBNIR_SOIL,XDATA_ALBVIS_SOIL, XDATA_ALBUV_SOIL,       &
                                 XDATA_EMIS,                                                  &
                                 XDATA_VEGTYPE,XDATA_ROOTFRAC,                                &
                                 XDATA_GMES,XDATA_BSLAI,XDATA_LAIMIN,XDATA_SEFOLD,XDATA_GC,   &
                                 XDATA_DMAX, XDATA_F2I, LDATA_STRESS, XDATA_H_TREE,XDATA_RE25,&
                                 XDATA_CE_NITRO,XDATA_CF_NITRO,XDATA_CNA_NITRO 
!
USE MODD_PGDWORK,       ONLY : CATYPE
!
USE MODI_GET_LUOUT
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
USE MODI_PGD_FIELD
!
USE MODE_POS_SURF
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
CHARACTER(LEN=6),    INTENT(IN)    :: HPROGRAM     ! Type of program
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER               :: ILUOUT    ! output listing logical unit
INTEGER               :: ILUNAM    ! namelist file  logical unit
LOGICAL               :: GFOUND    ! true if namelist is found
!
INTEGER               :: JLAYER    ! loop counter on layers
INTEGER               :: JTIME     ! loop counter on time
INTEGER               :: JPATCH    ! loop counter on patch
INTEGER               :: JVEGTYPE  ! loop counter on vegtypes
!
REAL, DIMENSION(12)   :: XSTRESS   ! 1. if defensive /0. if offensive
!
!*    0.3    Declaration of namelists
!            ------------------------
!
INTEGER            :: NTIME
INTEGER, PARAMETER :: NTIME_MAX    = 36
INTEGER, PARAMETER :: NGROUND_MAX  = 20
INTEGER, PARAMETER :: NVEGTYPE_MAX = 12
INTEGER, PARAMETER :: NPATCH_MAX   = NVEGTYPE_MAX
!
REAL, DIMENSION(NVEGTYPE_MAX)             :: XUNIF_VEGTYPE    ! fractions of each vegtypes
!
REAL, DIMENSION(NPATCH_MAX,NTIME_MAX)     :: XUNIF_VEG        ! vegetation fraction
REAL, DIMENSION(NPATCH_MAX,NTIME_MAX)     :: XUNIF_LAI        ! LAI
REAL, DIMENSION(NPATCH_MAX,NTIME_MAX)     :: XUNIF_Z0         ! roughness length of vegetation
REAL, DIMENSION(NPATCH_MAX,NTIME_MAX)     :: XUNIF_EMIS       ! emissivity
!
REAL, DIMENSION(NPATCH_MAX,NGROUND_MAX)   :: XUNIF_DG         ! soil depths
REAL, DIMENSION(NPATCH_MAX,NGROUND_MAX)   :: XUNIF_ROOTFRAC   ! root fraction profiles
!
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_RSMIN      ! minimal stomatal resistance
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_GAMMA      ! gamma parameter
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_WRMAX_CF   ! coefficient for interception
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_RGL        !Rgl
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_CV         ! Cv
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_Z0_O_Z0H   ! ratio of roughness lengths
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_ALBNIR_VEG ! albedo of vegetation (near-infra-red)
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_ALBVIS_VEG ! albedo of vegetation (visible)
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_ALBUV_VEG  ! albedo of vegetation (UV)
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_ALBNIR_SOIL! albedo of soil (near-infra-red)
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_ALBVIS_SOIL! albedo of soil (visible)
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_ALBUV_SOIL ! albedo of soil (UV)
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_GMES       ! Gmes
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_BSLAI      ! Biomass over LAI
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_LAIMIN     ! minimum LAI
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_SEFOLD     ! Sefold
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_GC         ! Gc
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_DMAX       ! Dmax
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_F2I        ! F2I
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_H_TREE     ! height of trees
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_RE25       ! soil respiration parameter
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_CE_NITRO   ! CE for nitrogen
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_CF_NITRO   ! CF for nitrogen
REAL, DIMENSION(NPATCH_MAX)               :: XUNIF_CNA_NITRO  ! CNA for nitrogen
!
LOGICAL, DIMENSION(NPATCH_MAX)            :: LUNIF_STRESS     ! stress type
!
! name of files containing data
!
CHARACTER(LEN=28), DIMENSION(NVEGTYPE_MAX)           :: CFNAM_VEGTYPE    ! fractions of each vegtypes
!
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX,NTIME_MAX)   :: CFNAM_VEG        ! vegetation fraction
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX,NTIME_MAX)   :: CFNAM_LAI        ! LAI
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX,NTIME_MAX)   :: CFNAM_Z0         ! roughness length
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX,NTIME_MAX)   :: CFNAM_EMIS       ! emissivity
!
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX,NGROUND_MAX) :: CFNAM_DG         ! soil depth
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX,NGROUND_MAX) :: CFNAM_ROOTFRAC   ! root fraction profiles
!
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_RSMIN      ! minimal stomatal resistance
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_GAMMA      ! gamma parameter
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_WRMAX_CF   ! coefficient for interception
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_RGL        ! Rgl
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_CV         ! Cv
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_Z0_O_Z0H   ! ratio of roughness lengths
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_ALBNIR_VEG ! albedo of vegetation (near-infra-red)
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_ALBVIS_VEG ! albedo of vegetation (visible)
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_ALBUV_VEG  ! albedo of vegetation (UV)
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_ALBNIR_SOIL! albedo of soil (near-infra-red)
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_ALBVIS_SOIL! albedo of soil (visible)
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_ALBUV_SOIL ! albedo of soil (UV)
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_GMES       ! Gmes
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_BSLAI      ! Biomass over LAI
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_LAIMIN     ! minimum LAI
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_SEFOLD     ! e-folding time for senesence
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_GC         ! cuticular conductance
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_DMAX       ! Dmax
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_F2I        ! F2I
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_H_TREE     ! height of trees
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_RE25       ! soil respiration parameter
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_CE_NITRO   ! CE for nitrogen
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_CF_NITRO   ! CF for nitrogen
CHARACTER(LEN=28), DIMENSION(NPATCH_MAX)             :: CFNAM_CNA_NITRO  ! CNA for nitrogen
!
! types of file containing data
!
CHARACTER(LEN=6), DIMENSION(NVEGTYPE_MAX)           :: CFTYP_VEGTYPE    ! fractions of each vegtypes
!
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX,NTIME_MAX)   :: CFTYP_VEG        ! vegetation fraction
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX,NTIME_MAX)   :: CFTYP_LAI        ! LAI
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX,NTIME_MAX)   :: CFTYP_Z0         ! roughness length
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX,NTIME_MAX)   :: CFTYP_EMIS       ! emissivity
!
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX,NGROUND_MAX) :: CFTYP_DG         ! soil depth
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX,NGROUND_MAX) :: CFTYP_ROOTFRAC   ! root fraction profiles
!
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_RSMIN      ! minimal stomatal resistance
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_GAMMA      ! gamma parameter
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_WRMAX_CF   ! coefficient for interception
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_RGL        ! Rgl
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_CV         ! Cv
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_Z0_O_Z0H   ! ratio of roughness lengths
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_ALBNIR_VEG ! albedo of vegetation (near-infra-red)
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_ALBVIS_VEG ! albedo of vegetation (visible)
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_ALBUV_VEG  ! albedo of vegetation (UV)
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_ALBNIR_SOIL! albedo of soil (near-infra-red)
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_ALBVIS_SOIL! albedo of soil (visible)
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_ALBUV_SOIL ! albedo of soil (UV)
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_GMES       ! Gmes
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_BSLAI      ! Biomass over LAI
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_LAIMIN     ! minimum LAI
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_SEFOLD     ! e-folding time for senesence
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_GC         ! cuticular conductance
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_DMAX       ! Dmax
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_F2I        ! F2I
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_H_TREE     ! height of trees
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_RE25       ! soil respiration parameter
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_CE_NITRO   ! CE for nitrogen
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_CF_NITRO   ! CF for nitrogen
CHARACTER(LEN=6), DIMENSION(NPATCH_MAX)             :: CFTYP_CNA_NITRO  ! CNA for nitrogen
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
NAMELIST/NAM_DATA_ISBA/NTIME, XUNIF_VEGTYPE, XUNIF_DG, XUNIF_ROOTFRAC,                            &
                        XUNIF_LAI, XUNIF_VEG, XUNIF_Z0, XUNIF_EMIS,                                &
                        XUNIF_RSMIN, XUNIF_GAMMA, XUNIF_WRMAX_CF, XUNIF_RGL,                       &
                        XUNIF_CV, XUNIF_Z0_O_Z0H,                                                  &
                        XUNIF_ALBNIR_VEG, XUNIF_ALBVIS_VEG, XUNIF_ALBUV_VEG,                       &
                        XUNIF_ALBNIR_SOIL, XUNIF_ALBVIS_SOIL, XUNIF_ALBUV_SOIL,                    &
                        XUNIF_GMES, XUNIF_BSLAI, XUNIF_LAIMIN, XUNIF_SEFOLD,                       &
                        XUNIF_GC, XUNIF_DMAX, XUNIF_F2I, LUNIF_STRESS, XUNIF_H_TREE, XUNIF_RE25,   &
                        XUNIF_CE_NITRO, XUNIF_CF_NITRO, XUNIF_CNA_NITRO,                           &
                        CFNAM_VEG,CFNAM_LAI,CFNAM_RSMIN,CFNAM_GAMMA,CFNAM_WRMAX_CF,                &
                        CFNAM_RGL,CFNAM_CV,CFNAM_DG,CFNAM_Z0,CFNAM_Z0_O_Z0H,                       &
                        CFNAM_ALBNIR_VEG,CFNAM_ALBVIS_VEG,CFNAM_ALBUV_VEG,                         &
                        CFNAM_ALBNIR_SOIL,CFNAM_ALBVIS_SOIL,CFNAM_ALBUV_SOIL,                      &
                        CFNAM_EMIS,                                                                &
                        CFNAM_VEGTYPE,CFNAM_ROOTFRAC,                                              &
                        CFNAM_GMES,CFNAM_BSLAI,CFNAM_LAIMIN,CFNAM_SEFOLD,CFNAM_GC,                 &
                        CFNAM_DMAX,CFNAM_F2I, CFNAM_H_TREE,CFNAM_RE25,                             &
                        CFNAM_CE_NITRO,CFNAM_CF_NITRO,CFNAM_CNA_NITRO,                             &
                        CFTYP_VEG,CFTYP_LAI,CFTYP_RSMIN,CFTYP_GAMMA,CFTYP_WRMAX_CF,                &
                        CFTYP_RGL,CFTYP_CV,CFTYP_DG,CFTYP_Z0,CFTYP_Z0_O_Z0H,                       &
                        CFTYP_ALBNIR_VEG,CFTYP_ALBVIS_VEG,CFTYP_ALBUV_VEG,                         &
                        CFTYP_ALBNIR_SOIL,CFTYP_ALBVIS_SOIL,CFTYP_ALBUV_SOIL,                      &
                        CFTYP_EMIS,                                                                &
                        CFTYP_VEGTYPE,CFTYP_ROOTFRAC,                                              &
                        CFTYP_GMES,CFTYP_BSLAI,CFTYP_LAIMIN,CFTYP_SEFOLD,CFTYP_GC,                 &
                        CFTYP_DMAX,CFTYP_F2I, CFTYP_H_TREE,CFTYP_RE25,                             &
                        CFTYP_CE_NITRO,CFTYP_CF_NITRO,CFTYP_CNA_NITRO 

DATA XSTRESS /1.,1.,1.,0.,1.,0.,1.,0.,1.,0.,0.,0./
!-------------------------------------------------------------------------------
!
!*    1.      Initializations
!             ---------------
!
IF (LHOOK) CALL DR_HOOK('MODI_PGD_ISBA_PAR:PGD_ISBA_PAR',0,ZHOOK_HANDLE)
NTIME                 = 36
XUNIF_VEG             = XUNDEF ! vegetation fraction
XUNIF_LAI             = XUNDEF ! LAI
XUNIF_RSMIN           = XUNDEF ! minimal stomatal resistance
XUNIF_GAMMA           = XUNDEF ! gamma parameter
XUNIF_WRMAX_CF        = XUNDEF ! coefficient for interception
XUNIF_RGL             = XUNDEF ! Rgl
XUNIF_CV              = XUNDEF ! Cv
XUNIF_DG              = XUNDEF ! soil depths
XUNIF_Z0              = XUNDEF ! roughness length of vegetation
XUNIF_Z0_O_Z0H        = XUNDEF ! ratio of roughness lengths
XUNIF_ALBNIR_VEG      = XUNDEF ! albedo of vegetation (near-infra-red)
XUNIF_ALBVIS_VEG      = XUNDEF ! albedo of vegetation (visible)
XUNIF_ALBUV_VEG       = XUNDEF ! albedo of vegetation (UV)
XUNIF_ALBNIR_SOIL     = XUNDEF ! albedo of soil (near-infra-red)
XUNIF_ALBVIS_SOIL     = XUNDEF ! albedo of soil (visible)
XUNIF_ALBUV_SOIL      = XUNDEF ! albedo of soil (UV)
XUNIF_EMIS            = XUNDEF ! emissivity of vegetation
XUNIF_VEGTYPE         = XUNDEF ! fractions of each vegtypes
XUNIF_ROOTFRAC        = XUNDEF ! root fraction profiles
XUNIF_GMES            = XUNDEF ! Gmes
XUNIF_BSLAI           = XUNDEF ! Biomass over LAI
XUNIF_LAIMIN          = XUNDEF ! minimum LAI
XUNIF_SEFOLD          = XUNDEF ! Sefold
XUNIF_GC              = XUNDEF ! Gc
XUNIF_DMAX            = XUNDEF ! Dmax
XUNIF_F2I             = XUNDEF ! F2I
LUNIF_STRESS          = .TRUE.! stress type
XUNIF_H_TREE          = XUNDEF ! height of trees
XUNIF_RE25            = XUNDEF ! soil respiration parameter
XUNIF_CE_NITRO        = XUNDEF ! CE for nitrogen
XUNIF_CF_NITRO        = XUNDEF ! CF for nitrogen
XUNIF_CNA_NITRO       = XUNDEF ! CNA for nitrogen
!
CFNAM_VEGTYPE (:)     = '                            '

CFNAM_VEG  (:,:)      = '                            '
CFNAM_LAI  (:,:)      = '                            '
CFNAM_Z0   (:,:)      = '                            '
CFNAM_EMIS (:,:)      = '                            '

CFNAM_DG       (:,:)  = '                            '
CFNAM_ROOTFRAC (:,:)  = '                            '

CFNAM_RSMIN       (:) = '                            '
CFNAM_GAMMA       (:) = '                            '
CFNAM_WRMAX_CF    (:) = '                            '
CFNAM_RGL         (:) = '                            '
CFNAM_CV          (:) = '                            '
CFNAM_Z0_O_Z0H    (:) = '                            '
CFNAM_ALBNIR_VEG  (:) = '                            '
CFNAM_ALBVIS_VEG  (:) = '                            '
CFNAM_ALBUV_VEG   (:) = '                            '
CFNAM_ALBNIR_SOIL (:) = '                            '
CFNAM_ALBVIS_SOIL (:) = '                            '
CFNAM_ALBUV_SOIL  (:) = '                            '
CFNAM_GMES        (:) = '                            '
CFNAM_BSLAI       (:) = '                            '
CFNAM_LAIMIN      (:) = '                            '
CFNAM_SEFOLD      (:) = '                            '
CFNAM_GC          (:) = '                            '
CFNAM_DMAX        (:) = '                            '
CFNAM_F2I         (:) = '                            '
CFNAM_H_TREE      (:) = '                            '
CFNAM_RE25        (:) = '                            '
CFNAM_CE_NITRO    (:) = '                            '
CFNAM_CF_NITRO    (:) = '                            '
CFNAM_CNA_NITRO   (:) = '                            '

CFTYP_VEGTYPE (:)     = '      '

CFTYP_VEG  (:,:)      = '      '
CFTYP_LAI  (:,:)      = '      '
CFTYP_Z0   (:,:)      = '      '
CFTYP_EMIS (:,:)      = '      '

CFTYP_DG       (:,:)  = '      '
CFTYP_ROOTFRAC (:,:)  = '      '

CFTYP_RSMIN       (:) = '      '
CFTYP_GAMMA       (:) = '      '
CFTYP_WRMAX_CF    (:) = '      '
CFTYP_RGL         (:) = '      '
CFTYP_CV          (:) = '      '
CFTYP_Z0_O_Z0H    (:) = '      '
CFTYP_ALBNIR_VEG  (:) = '      '
CFTYP_ALBVIS_VEG  (:) = '      '
CFTYP_ALBUV_VEG   (:) = '      '
CFTYP_ALBNIR_SOIL (:) = '      '
CFTYP_ALBVIS_SOIL (:) = '      '
CFTYP_ALBUV_SOIL  (:) = '      '
CFTYP_GMES        (:) = '      '
CFTYP_BSLAI       (:) = '      '
CFTYP_LAIMIN      (:) = '      '
CFTYP_SEFOLD      (:) = '      '
CFTYP_GC          (:) = '      '
CFTYP_DMAX        (:) = '      '
CFTYP_F2I         (:) = '      '
CFTYP_H_TREE      (:) = '      '
CFTYP_RE25        (:) = '      '
CFTYP_CE_NITRO    (:) = '      '
CFTYP_CF_NITRO    (:) = '      '
CFTYP_CNA_NITRO   (:) = '      '
!
!-------------------------------------------------------------------------------
!
!*    2.      Input file for cover types
!             --------------------------
!
CALL GET_LUOUT(HPROGRAM,ILUOUT)
CALL OPEN_NAMELIST(HPROGRAM,ILUNAM)
!
CALL POSNAM(ILUNAM,'NAM_DATA_ISBA',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUNAM,NML=NAM_DATA_ISBA)
!
CALL CLOSE_NAMELIST(HPROGRAM,ILUNAM)
!
ALLOCATE(XDATA_VEGTYPE     (NDIM,NVEGTYPE))

ALLOCATE(XDATA_LAI         (NDIM,NPATCH,NTIME))
ALLOCATE(XDATA_VEG         (NDIM,NPATCH,NTIME))
ALLOCATE(XDATA_Z0          (NDIM,NPATCH,NTIME))
ALLOCATE(XDATA_EMIS        (NDIM,NPATCH,NTIME))

ALLOCATE(XDATA_DG          (NDIM,NGROUND_LAYER,NPATCH))
ALLOCATE(XDATA_ROOTFRAC    (NDIM,NGROUND_LAYER,NPATCH))

ALLOCATE(XDATA_RSMIN       (NDIM,NPATCH))
ALLOCATE(XDATA_GAMMA       (NDIM,NPATCH))
ALLOCATE(XDATA_WRMAX_CF    (NDIM,NPATCH))
ALLOCATE(XDATA_RGL         (NDIM,NPATCH))
ALLOCATE(XDATA_CV          (NDIM,NPATCH))
ALLOCATE(XDATA_Z0_O_Z0H    (NDIM,NPATCH))
ALLOCATE(XDATA_ALBNIR_VEG  (NDIM,NPATCH))
ALLOCATE(XDATA_ALBVIS_VEG  (NDIM,NPATCH))
ALLOCATE(XDATA_ALBUV_VEG   (NDIM,NPATCH))
ALLOCATE(XDATA_ALBNIR_SOIL (NDIM,NPATCH))
ALLOCATE(XDATA_ALBVIS_SOIL (NDIM,NPATCH))
ALLOCATE(XDATA_ALBUV_SOIL  (NDIM,NPATCH))
ALLOCATE(XDATA_GMES        (NDIM,NPATCH))
ALLOCATE(XDATA_RE25        (NDIM,NPATCH))
ALLOCATE(XDATA_BSLAI       (NDIM,NPATCH))
ALLOCATE(XDATA_LAIMIN      (NDIM,NPATCH))
ALLOCATE(XDATA_SEFOLD      (NDIM,NPATCH))
ALLOCATE(XDATA_GC          (NDIM,NPATCH))
ALLOCATE(XDATA_DMAX        (NDIM,NPATCH))
ALLOCATE(XDATA_F2I         (NDIM,NPATCH))
ALLOCATE(LDATA_STRESS      (NDIM,NPATCH))
ALLOCATE(XDATA_H_TREE      (NDIM,NPATCH))
ALLOCATE(XDATA_CE_NITRO    (NDIM,NPATCH))
ALLOCATE(XDATA_CF_NITRO    (NDIM,NPATCH))
ALLOCATE(XDATA_CNA_NITRO   (NDIM,NPATCH))

!-------------------------------------------------------------------------------
IF (NVEGTYPE_MAX < NVEGTYPE) THEN
  WRITE(ILUOUT,*) '------------------------------------'
  WRITE(ILUOUT,*) 'Please update pgd_isba_par.f90 routine : '
  WRITE(ILUOUT,*) 'The maximum number of VEGTYPE and PATCH  '
  WRITE(ILUOUT,*) 'in the declaration of the namelist variables '
  WRITE(ILUOUT,*) 'must be increased to : ', NVEGTYPE
  WRITE(ILUOUT,*) '------------------------------------'
  CALL ABOR1_SFX('PGD_ISBA_PAR: MAXIMUM NUMBER OF VEGTYPE AND PATCH MUST BE INCREASED IN NAMELIST DECLARATION')
END IF
!-------------------------------------------------------------------------------
IF (NGROUND_MAX < NGROUND_LAYER) THEN
  WRITE(ILUOUT,*) '------------------------------------'
  WRITE(ILUOUT,*) 'Please update pgd_isba_par.f90 routine : '
  WRITE(ILUOUT,*) 'The maximum number of soil layers  '
  WRITE(ILUOUT,*) 'in the declaration of the namelist variables '
  WRITE(ILUOUT,*) 'must be increased to : ', NGROUND_LAYER
  WRITE(ILUOUT,*) '------------------------------------'
  CALL ABOR1_SFX('PGD_ISBA_PAR: MAXIMUM NUMBER OF SOIL LAYERS MUST BE INCREASED IN NAMELIST DECLARATION')
END IF
!-------------------------------------------------------------------------------
!
!*    3.      Uniform fields are prescribed
!             -----------------------------
!
CATYPE = 'ARI'
!
DO JVEGTYPE=1,NVEGTYPE
  CALL PGD_FIELD(HPROGRAM,'VEGTYPE: vegetation type','NAT',CFNAM_VEGTYPE(JVEGTYPE),   &
                  CFTYP_VEGTYPE(JVEGTYPE),XUNIF_VEGTYPE(JVEGTYPE),XDATA_VEGTYPE(:,JVEGTYPE)) 
END DO
!
IF ( ABS(MAXVAL(SUM(XDATA_VEGTYPE,2))-1.)>1.E-6) THEN
  WRITE(ILUOUT,*) ' '
  WRITE(ILUOUT,*) '******************************************************************************'
  WRITE(ILUOUT,*) '* Error in ISBA data field preparation                                       *'
  WRITE(ILUOUT,*) '* Sum of XDATA_VEGTYPE on all vegtypes is not equal to 1. for all grid point *'
  WRITE(ILUOUT,*) '* MAXVAL of SUM(XDATA_VEGTYPE,2) =', MAXVAL(SUM(XDATA_VEGTYPE,2))
  WRITE(ILUOUT,*) '* MAXLOC of SUM(XDATA_VEGTYPE,2) =', MAXLOC(SUM(XDATA_VEGTYPE,2))
  WRITE(ILUOUT,*) '******************************************************************************'
  WRITE(ILUOUT,*) ' '
  CALL ABOR1_SFX('PGD_ISBA_PAR: SUM OF ALL XDATA_VEGTYPE MUST BE 1.')
ENDIF
!
DO JPATCH=1,NPATCH
  DO JTIME=1,NTIME
    CALL PGD_FIELD(HPROGRAM,'VEG: vegetation fraction','NAT',CFNAM_VEG(JPATCH,JTIME),   &
                    CFTYP_VEG(JPATCH,JTIME),XUNIF_VEG(JPATCH,JTIME),XDATA_VEG(:,JPATCH,JTIME)) 
    CALL PGD_FIELD(HPROGRAM,'LAI: leaf area index','NAT',CFNAM_LAI(JPATCH,JTIME),   &
                    CFTYP_LAI(JPATCH,JTIME),XUNIF_LAI(JPATCH,JTIME),XDATA_LAI(:,JPATCH,JTIME)) 
    CATYPE = 'CDN'
    CALL PGD_FIELD(HPROGRAM,'Z0: roughness length','NAT',CFNAM_Z0(JPATCH,JTIME),   &
                    CFTYP_Z0(JPATCH,JTIME),XUNIF_Z0(JPATCH,JTIME),XDATA_Z0(:,JPATCH,JTIME)) 
    CATYPE = 'ARI'
    CALL PGD_FIELD(HPROGRAM,'EMIS: emissivity','NAT',CFNAM_EMIS(JPATCH,JTIME),   &
                    CFTYP_EMIS(JPATCH,JTIME),XUNIF_EMIS(JPATCH,JTIME),XDATA_EMIS(:,JPATCH,JTIME)) 
  END DO
  DO JLAYER=1,NGROUND_LAYER
    CALL PGD_FIELD(HPROGRAM,'DG: ground depth','NAT',CFNAM_DG(JPATCH,JLAYER),   &
                    CFTYP_DG(JPATCH,JLAYER),XUNIF_DG(JPATCH,JLAYER),XDATA_DG(:,JLAYER,JPATCH)) 
    CALL PGD_FIELD(HPROGRAM,'ROOTFRAC: root fraction','NAT',CFNAM_ROOTFRAC(JPATCH,JLAYER),   &
                    CFTYP_ROOTFRAC(JPATCH,JLAYER),XUNIF_ROOTFRAC(JPATCH,JLAYER),XDATA_ROOTFRAC(:,JLAYER,JPATCH)) 
  END DO
  CATYPE = 'INV'
  CALL PGD_FIELD(HPROGRAM,'RSMIN: minimal stomatal resistance','NAT',CFNAM_RSMIN(JPATCH),   &
                  CFTYP_RSMIN(JPATCH),XUNIF_RSMIN(JPATCH),XDATA_RSMIN(:,JPATCH)) 
  CATYPE = 'ARI'
  CALL PGD_FIELD(HPROGRAM,'GAMMA: gamma coefficient','NAT',CFNAM_GAMMA(JPATCH),   &
                  CFTYP_GAMMA(JPATCH),XUNIF_GAMMA(JPATCH),XDATA_GAMMA(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'WRMAX_CF: coeff. for max WR','NAT',CFNAM_WRMAX_CF(JPATCH),   &
                  CFTYP_WRMAX_CF(JPATCH),XUNIF_WRMAX_CF(JPATCH),XDATA_WRMAX_CF(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'RGL: max SW rad. for photosynthesis','NAT',CFNAM_RGL(JPATCH),   &
                  CFTYP_RGL(JPATCH),XUNIF_RGL(JPATCH),XDATA_RGL(:,JPATCH)) 
  CATYPE = 'INV'
  CALL PGD_FIELD(HPROGRAM,'CV: thermal inertia for vegetation','NAT',CFNAM_CV(JPATCH),   &
                  CFTYP_CV(JPATCH),XUNIF_CV(JPATCH),XDATA_CV(:,JPATCH)) 
  CATYPE = 'ARI'
  CALL PGD_FIELD(HPROGRAM,'Z0_O_Z0H: ratio of roughness lengths','NAT',CFNAM_Z0_O_Z0H(JPATCH),   &
                  CFTYP_Z0_O_Z0H(JPATCH),XUNIF_Z0_O_Z0H(JPATCH),XDATA_Z0_O_Z0H(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'ALBNIR_VEG: NIR albedo of vegetation','NAT',CFNAM_ALBNIR_VEG(JPATCH),   &
                  CFTYP_ALBNIR_VEG(JPATCH),XUNIF_ALBNIR_VEG(JPATCH),XDATA_ALBNIR_VEG(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'ALBVIS_VEG: VIS albedo of vegetation','NAT',CFNAM_ALBVIS_VEG(JPATCH),   &
                  CFTYP_ALBVIS_VEG(JPATCH),XUNIF_ALBVIS_VEG(JPATCH),XDATA_ALBVIS_VEG(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'ALBUV_VEG: UV albedo of vegetation','NAT',CFNAM_ALBUV_VEG(JPATCH),   &
                  CFTYP_ALBUV_VEG(JPATCH),XUNIF_ALBUV_VEG(JPATCH),XDATA_ALBUV_VEG(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'ALBNIR_SOIL: NIR albedo of SOIL','NAT',CFNAM_ALBNIR_SOIL(JPATCH),   &
                  CFTYP_ALBNIR_SOIL(JPATCH),XUNIF_ALBNIR_SOIL(JPATCH),XDATA_ALBNIR_SOIL(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'ALBVIS_SOIL: VIS albedo of SOIL','NAT',CFNAM_ALBVIS_SOIL(JPATCH),   &
                  CFTYP_ALBVIS_SOIL(JPATCH),XUNIF_ALBVIS_SOIL(JPATCH),XDATA_ALBVIS_SOIL(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'ALBUV_SOIL: UV albedo of SOIL','NAT',CFNAM_ALBUV_SOIL(JPATCH),   &
                  CFTYP_ALBUV_SOIL(JPATCH),XUNIF_ALBUV_SOIL(JPATCH),XDATA_ALBUV_SOIL(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'GMES: mesophyl conductance','NAT',CFNAM_GMES(JPATCH),   &
                  CFTYP_GMES(JPATCH),XUNIF_GMES(JPATCH),XDATA_GMES(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'RE25: ecosystem respiration','NAT',CFNAM_RE25(JPATCH),   &
                  CFTYP_RE25(JPATCH),XUNIF_RE25(JPATCH),XDATA_RE25(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'BSLAI: biomass over LAI','NAT',CFNAM_BSLAI(JPATCH),   &
                  CFTYP_BSLAI(JPATCH),XUNIF_BSLAI(JPATCH),XDATA_BSLAI(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'LAIMIN: minimum LAI','NAT',CFNAM_LAIMIN(JPATCH),   &
                  CFTYP_LAIMIN(JPATCH),XUNIF_LAIMIN(JPATCH),XDATA_LAIMIN(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'SEFOLD: e-folding time for senescence','NAT',CFNAM_SEFOLD(JPATCH),   &
                  CFTYP_SEFOLD(JPATCH),XUNIF_SEFOLD(JPATCH),XDATA_SEFOLD(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'GC: cuticular conductance','NAT',CFNAM_GC(JPATCH),   &
                  CFTYP_GC(JPATCH),XUNIF_GC(JPATCH),XDATA_GC(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'DMAX: maximum air saturation deficit','NAT',CFNAM_DMAX(JPATCH),   &
                  CFTYP_DMAX(JPATCH),XUNIF_DMAX(JPATCH),XDATA_DMAX(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'F2I: critical normalized soil water content (stress)','NAT',CFNAM_F2I(JPATCH),   &
                  CFTYP_F2I(JPATCH),XUNIF_F2I(JPATCH),XDATA_F2I(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'H_TREE: height of trees','NAT',CFNAM_H_TREE(JPATCH),   &
                  CFTYP_H_TREE(JPATCH),XUNIF_H_TREE(JPATCH),XDATA_H_TREE(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'CE_NITRO: leaf area ratio sensitivity to nitrogen ccion','NAT',CFNAM_CE_NITRO(JPATCH),   &
                  CFTYP_CE_NITRO(JPATCH),XUNIF_CE_NITRO(JPATCH),XDATA_CE_NITRO(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'CF_NITRO: lethal minimum value of leaf area ratio','NAT',CFNAM_CF_NITRO(JPATCH),   &
                  CFTYP_CF_NITRO(JPATCH),XUNIF_CF_NITRO(JPATCH),XDATA_CF_NITRO(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'CNA_NITRO: nitrogen ccion of active biomass','NAT',CFNAM_CNA_NITRO(JPATCH),   &
                  CFTYP_CNA_NITRO(JPATCH),XUNIF_CNA_NITRO(JPATCH),XDATA_CNA_NITRO(:,JPATCH)) 
  CALL PGD_FIELD(HPROGRAM,'CNA_NITRO: nitrogen ccion of active biomass','NAT',CFNAM_CNA_NITRO(JPATCH),   &
                  CFTYP_CNA_NITRO(JPATCH),XUNIF_CNA_NITRO(JPATCH),XDATA_CNA_NITRO(:,JPATCH)) 
  LDATA_STRESS(:,JPATCH) = LUNIF_STRESS(JPATCH)
END DO
!
DO JPATCH=1,NPATCH
   IF (XSTRESS(JPATCH)<1.) THEN
      LDATA_STRESS(:,JPATCH) = .FALSE.
   ENDIF
ENDDO
IF (LHOOK) CALL DR_HOOK('MODI_PGD_ISBA_PAR:PGD_ISBA_PAR',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE PGD_ISBA_PAR
