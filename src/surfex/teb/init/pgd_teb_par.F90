!     ########################
      MODULE MODI_PGD_TEB_PAR
!     ########################
INTERFACE
      SUBROUTINE PGD_TEB_PAR(HPROGRAM,KROOF_LAYER,KROAD_LAYER,KWALL_LAYER,OGARDEN)
      
!
CHARACTER(LEN=6),    INTENT(IN)    :: HPROGRAM     ! Type of program
INTEGER,             INTENT(INOUT) :: KROOF_LAYER  ! number of roof layers
INTEGER,             INTENT(INOUT) :: KROAD_LAYER  ! number of road layers
INTEGER,             INTENT(INOUT) :: KWALL_LAYER  ! number of wall layers
LOGICAL,             INTENT(IN)    :: OGARDEN      ! T if urban green areas

!
END SUBROUTINE PGD_TEB_PAR
END INTERFACE
END MODULE MODI_PGD_TEB_PAR
!
!
!     ##############################################################
      SUBROUTINE PGD_TEB_PAR(HPROGRAM,KROOF_LAYER,KROAD_LAYER,KWALL_LAYER,OGARDEN)
!     ##############################################################
!
!!**** *PGD_TEB_PAR* monitor for averaging and interpolations of cover fractions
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
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_TEB_GRID_n, ONLY : NDIM
USE MODD_TEB_n,      ONLY : LECOCLIMAP
USE MODD_DATA_TEB_n, ONLY : XDATA_Z0_TOWN, XDATA_BLD, XDATA_ALB_ROOF,       &
                             XDATA_EMIS_ROOF, XDATA_HC_ROOF, XDATA_TC_ROOF,  &
                             XDATA_D_ROOF, XDATA_ALB_ROAD, XDATA_EMIS_ROAD,  &
                             XDATA_HC_ROAD, XDATA_TC_ROAD, XDATA_D_ROAD,     &
                             XDATA_ALB_WALL, XDATA_EMIS_WALL, XDATA_HC_WALL, &
                             XDATA_TC_WALL, XDATA_D_WALL, XDATA_BLD_HEIGHT,  &
                             XDATA_WALL_O_HOR,                               &
                             XDATA_H_TRAFFIC, XDATA_LE_TRAFFIC,              &
                             XDATA_H_INDUSTRY, XDATA_LE_INDUSTRY ,           &
                             XDATA_VEG_ROOF, XDATA_GARDEN 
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
INTEGER,             INTENT(INOUT) :: KROOF_LAYER  ! number of roof layers
INTEGER,             INTENT(INOUT) :: KROAD_LAYER  ! number of road layers
INTEGER,             INTENT(INOUT) :: KWALL_LAYER  ! number of wall layers
LOGICAL,             INTENT(IN)    :: OGARDEN      ! T if urban green areas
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
!
!*    0.3    Declaration of namelists
!            ------------------------
!
INTEGER            :: NROOF_LAYER
INTEGER            :: NROAD_LAYER
INTEGER            :: NWALL_LAYER
INTEGER, PARAMETER :: NROOF_MAX  = 9
INTEGER, PARAMETER :: NROAD_MAX  = 9
INTEGER, PARAMETER :: NWALL_MAX  = 9
!

!
! Geometric Parameters:
!
REAL                                    :: XUNIF_BLD          ! fraction of buildings            (-)
REAL                                    :: XUNIF_BLD_HEIGHT   ! buildings height 'h'             (m)
REAL                                    :: XUNIF_WALL_O_HOR   ! wall surf. / hor. surf.          (-)
REAL                                    :: XUNIF_Z0_TOWN      ! roughness length for momentum    (m)
REAL                                    :: XUNIF_GARDEN       ! fraction of veg in the streets   (-)
REAL                                    :: XUNIF_VEG_ROOF     ! fraction of veg on roofs         (-)
CHARACTER(LEN=28)                       :: CFNAM_BLD          ! file name for BLD 
CHARACTER(LEN=28)                       :: CFNAM_BLD_HEIGHT   ! file name for BLD_HEIGHT
CHARACTER(LEN=28)                       :: CFNAM_WALL_O_HOR   ! file name for WALL_O_HOR
CHARACTER(LEN=28)                       :: CFNAM_Z0_TOWN      ! file name for Z0_TOWN
CHARACTER(LEN=28)                       :: CFNAM_GARDEN       ! file name for GARDEN  
CHARACTER(LEN=28)                       :: CFNAM_VEG_ROOF     ! file name for VEG_ROOF
CHARACTER(LEN=6)                        :: CFTYP_BLD          ! file type for BLD 
CHARACTER(LEN=6)                        :: CFTYP_BLD_HEIGHT   ! file type for BLD_HEIGHT
CHARACTER(LEN=6)                        :: CFTYP_WALL_O_HOR   ! file type for WALL_O_HOR
CHARACTER(LEN=6)                        :: CFTYP_Z0_TOWN      ! file type for Z0_TOWN
CHARACTER(LEN=6)                        :: CFTYP_GARDEN       ! file type for GARDEN  
CHARACTER(LEN=6)                        :: CFTYP_VEG_ROOF     ! file type for VEG_ROOF
!
! Roof parameters
!
REAL                                    :: XUNIF_ALB_ROOF     ! roof albedo                      (-)
REAL                                    :: XUNIF_EMIS_ROOF    ! roof emissivity                  (-)
CHARACTER(LEN=28)                       :: CFNAM_ALB_ROOF     ! file name for ALB_ROOF
CHARACTER(LEN=28)                       :: CFNAM_EMIS_ROOF    ! file name for EMIS_ROOF
CHARACTER(LEN=6)                        :: CFTYP_ALB_ROOF     ! file name for ALB_ROOF   
CHARACTER(LEN=6)                        :: CFTYP_EMIS_ROOF    ! file name for EMIS_ROOF  
REAL, DIMENSION(NROOF_MAX)              :: XUNIF_HC_ROOF      ! roof layers heat capacity        (J/K/m3)
REAL, DIMENSION(NROOF_MAX)              :: XUNIF_TC_ROOF      ! roof layers thermal conductivity (W/K/m)
REAL, DIMENSION(NROOF_MAX)              :: XUNIF_D_ROOF       ! depth of roof layers             (m)
CHARACTER(LEN=28), DIMENSION(NROOF_MAX) :: CFNAM_HC_ROOF      ! file name for HC_ROOF   
CHARACTER(LEN=28), DIMENSION(NROOF_MAX) :: CFNAM_TC_ROOF      ! file name for TC_ROOF
CHARACTER(LEN=28), DIMENSION(NROOF_MAX) :: CFNAM_D_ROOF       ! file name for D_ROOF
CHARACTER(LEN=28), DIMENSION(NROOF_MAX) :: CFTYP_HC_ROOF      ! file type for HC_ROOF   
CHARACTER(LEN=28), DIMENSION(NROOF_MAX) :: CFTYP_TC_ROOF      ! file type for TC_ROOF
CHARACTER(LEN=28), DIMENSION(NROOF_MAX) :: CFTYP_D_ROOF       ! file type for D_ROOF
!
!
! Road parameters
!
REAL                                    :: XUNIF_ALB_ROAD     ! road albedo                      (-)
REAL                                    :: XUNIF_EMIS_ROAD    ! road emissivity                  (-)
CHARACTER(LEN=28)                       :: CFNAM_ALB_ROAD     ! file name for ALB_ROAD
CHARACTER(LEN=28)                       :: CFNAM_EMIS_ROAD    ! file name for EMIS_ROAD
CHARACTER(LEN=6)                        :: CFTYP_ALB_ROAD     ! file type for ALB_ROAD
CHARACTER(LEN=6)                        :: CFTYP_EMIS_ROAD    ! file type for EMIS_ROAD
REAL, DIMENSION(NROAD_MAX)              :: XUNIF_HC_ROAD      ! road layers heat capacity        (J/K/m3)
REAL, DIMENSION(NROAD_MAX)              :: XUNIF_TC_ROAD      ! road layers thermal conductivity (W/K/m)
REAL, DIMENSION(NROAD_MAX)              :: XUNIF_D_ROAD       ! depth of road layers             (m)
CHARACTER(LEN=28), DIMENSION(NROAD_MAX) :: CFNAM_HC_ROAD      ! file name for HC_ROAD   
CHARACTER(LEN=28), DIMENSION(NROAD_MAX) :: CFNAM_TC_ROAD      ! file name for TC_ROAD
CHARACTER(LEN=28), DIMENSION(NROAD_MAX) :: CFNAM_D_ROAD       ! file name for D_ROAD
CHARACTER(LEN=28), DIMENSION(NROAD_MAX) :: CFTYP_HC_ROAD      ! file type for HC_ROAD   
CHARACTER(LEN=28), DIMENSION(NROAD_MAX) :: CFTYP_TC_ROAD      ! file type for TC_ROAD
CHARACTER(LEN=28), DIMENSION(NROAD_MAX) :: CFTYP_D_ROAD       ! file type for D_ROAD
!
! Wall parameters
!
REAL                                    :: XUNIF_ALB_WALL     ! wall albedo                      (-)
REAL                                    :: XUNIF_EMIS_WALL    ! wall emissivity                  (-)
CHARACTER(LEN=28)                       :: CFNAM_ALB_WALL     ! file name for ALB_WALL
CHARACTER(LEN=28)                       :: CFNAM_EMIS_WALL    ! file name for EMIS_WALL
CHARACTER(LEN=6)                        :: CFTYP_ALB_WALL     ! file type for ALB_WALL
CHARACTER(LEN=6)                        :: CFTYP_EMIS_WALL    ! file type for EMIS_WALL
REAL, DIMENSION(NWALL_MAX)              :: XUNIF_HC_WALL      ! wall layers heat capacity        (J/K/m3)
REAL, DIMENSION(NWALL_MAX)              :: XUNIF_TC_WALL      ! wall layers thermal conductivity (W/K/m)
REAL, DIMENSION(NWALL_MAX)              :: XUNIF_D_WALL       ! depth of wall layers             (m)
CHARACTER(LEN=28), DIMENSION(NWALL_MAX) :: CFNAM_HC_WALL      ! file name for HC_WALL   
CHARACTER(LEN=28), DIMENSION(NWALL_MAX) :: CFNAM_TC_WALL      ! file name for TC_WALL
CHARACTER(LEN=28), DIMENSION(NWALL_MAX) :: CFNAM_D_WALL       ! file name for D_WALL
CHARACTER(LEN=28), DIMENSION(NWALL_MAX) :: CFTYP_HC_WALL      ! file type for HC_WALL   
CHARACTER(LEN=28), DIMENSION(NWALL_MAX) :: CFTYP_TC_WALL      ! file type for TC_WALL
CHARACTER(LEN=28), DIMENSION(NWALL_MAX) :: CFTYP_D_WALL       ! file type for D_WALL
!
! anthropogenic fluxes
!
REAL                                    :: XUNIF_H_TRAFFIC    ! anthropogenic sensible
!                                                             ! heat fluxes due to traffic       (W/m2)
REAL                                    :: XUNIF_LE_TRAFFIC   ! anthropogenic latent
!                                                             ! heat fluxes due to traffic       (W/m2)
REAL                                    :: XUNIF_H_INDUSTRY   ! anthropogenic sensible                   
!                                                             ! heat fluxes due to factories     (W/m2)
REAL                                    :: XUNIF_LE_INDUSTRY  ! anthropogenic latent
!                                                             ! heat fluxes due to factories     (W/m2)
CHARACTER(LEN=28)                       :: CFNAM_H_TRAFFIC    ! file name for H_TRAFFIC
CHARACTER(LEN=28)                       :: CFNAM_LE_TRAFFIC   ! file name for LE_TRAFFIC
CHARACTER(LEN=28)                       :: CFNAM_H_INDUSTRY   ! file name for H_INDUSTRY
CHARACTER(LEN=28)                       :: CFNAM_LE_INDUSTRY  ! file name for LE_INDUSTRY
CHARACTER(LEN=6)                        :: CFTYP_H_TRAFFIC    ! file type for H_TRAFFIC
CHARACTER(LEN=6)                        :: CFTYP_LE_TRAFFIC   ! file type for LE_TRAFFIC
CHARACTER(LEN=6)                        :: CFTYP_H_INDUSTRY   ! file type for H_INDUSTRY
CHARACTER(LEN=6)                        :: CFTYP_LE_INDUSTRY  ! file type for LE_INDUSTRY
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!

NAMELIST/NAM_DATA_TEB/      NROOF_LAYER, NROAD_LAYER, NWALL_LAYER,          &
                             XUNIF_ALB_ROOF,                                 &
                             XUNIF_EMIS_ROOF, XUNIF_HC_ROOF, XUNIF_TC_ROOF,  &
                             XUNIF_D_ROOF, XUNIF_ALB_ROAD, XUNIF_EMIS_ROAD,  &
                             XUNIF_HC_ROAD, XUNIF_TC_ROAD, XUNIF_D_ROAD,     &
                             XUNIF_ALB_WALL, XUNIF_EMIS_WALL, XUNIF_HC_WALL, &
                             XUNIF_TC_WALL, XUNIF_D_WALL,                    &
                             XUNIF_Z0_TOWN, XUNIF_BLD, XUNIF_BLD_HEIGHT,     &
                             XUNIF_WALL_O_HOR,                               &
                             XUNIF_H_TRAFFIC, XUNIF_LE_TRAFFIC,              &
                             XUNIF_H_INDUSTRY, XUNIF_LE_INDUSTRY,            &
                             XUNIF_GARDEN, XUNIF_VEG_ROOF,                   &
                             CFNAM_ALB_ROOF,                                 &
                             CFNAM_EMIS_ROOF, CFNAM_HC_ROOF, CFNAM_TC_ROOF,  &
                             CFNAM_D_ROOF, CFNAM_ALB_ROAD, CFNAM_EMIS_ROAD,  &
                             CFNAM_HC_ROAD, CFNAM_TC_ROAD, CFNAM_D_ROAD,     &
                             CFNAM_ALB_WALL, CFNAM_EMIS_WALL, CFNAM_HC_WALL, &
                             CFNAM_TC_WALL, CFNAM_D_WALL,                    &
                             CFNAM_Z0_TOWN, CFNAM_BLD, CFNAM_BLD_HEIGHT,     &
                             CFNAM_WALL_O_HOR,                               &
                             CFNAM_H_TRAFFIC, CFNAM_LE_TRAFFIC,              &
                             CFNAM_H_INDUSTRY, CFNAM_LE_INDUSTRY,            &
                             CFNAM_GARDEN, CFNAM_VEG_ROOF,                   &
                             CFTYP_ALB_ROOF,                                 &
                             CFTYP_EMIS_ROOF, CFTYP_HC_ROOF, CFTYP_TC_ROOF,  &
                             CFTYP_D_ROOF, CFTYP_ALB_ROAD, CFTYP_EMIS_ROAD,  &
                             CFTYP_HC_ROAD, CFTYP_TC_ROAD, CFTYP_D_ROAD,     &
                             CFTYP_ALB_WALL, CFTYP_EMIS_WALL, CFTYP_HC_WALL, &
                             CFTYP_TC_WALL, CFTYP_D_WALL,                    &
                             CFTYP_Z0_TOWN, CFTYP_BLD, CFTYP_BLD_HEIGHT,     &
                             CFTYP_WALL_O_HOR,                               &
                             CFTYP_H_TRAFFIC, CFTYP_LE_TRAFFIC,              &
                             CFTYP_H_INDUSTRY, CFTYP_LE_INDUSTRY,            &
                             CFTYP_GARDEN, CFTYP_VEG_ROOF 
!
!-------------------------------------------------------------------------------
!
!*    1.      Initializations
!             ---------------
!
IF (LHOOK) CALL DR_HOOK('MODI_PGD_TEB_PAR:PGD_TEB_PAR',0,ZHOOK_HANDLE)
XUNIF_BLD          = XUNDEF
XUNIF_BLD_HEIGHT   = XUNDEF
XUNIF_WALL_O_HOR   = XUNDEF
XUNIF_Z0_TOWN      = XUNDEF
XUNIF_ALB_ROOF     = XUNDEF
XUNIF_EMIS_ROOF    = XUNDEF
XUNIF_HC_ROOF      = XUNDEF
XUNIF_TC_ROOF      = XUNDEF
XUNIF_D_ROOF       = XUNDEF
XUNIF_ALB_ROAD     = XUNDEF
XUNIF_EMIS_ROAD    = XUNDEF
XUNIF_HC_ROAD      = XUNDEF
XUNIF_TC_ROAD      = XUNDEF
XUNIF_D_ROAD       = XUNDEF
XUNIF_ALB_WALL     = XUNDEF
XUNIF_EMIS_WALL    = XUNDEF
XUNIF_HC_WALL      = XUNDEF
XUNIF_TC_WALL      = XUNDEF
XUNIF_D_WALL       = XUNDEF
XUNIF_H_TRAFFIC    = XUNDEF
XUNIF_LE_TRAFFIC   = XUNDEF
XUNIF_H_INDUSTRY   = XUNDEF
XUNIF_LE_INDUSTRY  = XUNDEF
XUNIF_VEG_ROOF     = XUNDEF
XUNIF_GARDEN       = XUNDEF

CFNAM_BLD          = '                            '
CFNAM_BLD_HEIGHT   = '                            '
CFNAM_WALL_O_HOR   = '                            '
CFNAM_Z0_TOWN      = '                            '

CFNAM_ALB_ROOF (:) = '                            '
CFNAM_EMIS_ROOF(:) = '                            '
CFNAM_HC_ROOF  (:) = '                            '
CFNAM_TC_ROOF  (:) = '                            '
CFNAM_D_ROOF   (:) = '                            '
CFNAM_ALB_ROAD (:) = '                            '
CFNAM_EMIS_ROAD(:) = '                            '
CFNAM_HC_ROAD  (:) = '                            '
CFNAM_TC_ROAD  (:) = '                            '
CFNAM_D_ROAD   (:) = '                            '
CFNAM_ALB_WALL (:) = '                            '
CFNAM_EMIS_WALL(:) = '                            '
CFNAM_HC_WALL  (:) = '                            '
CFNAM_TC_WALL  (:) = '                            '
CFNAM_D_WALL   (:) = '                            '

CFNAM_H_TRAFFIC    = '                            '
CFNAM_LE_TRAFFIC   = '                            '
CFNAM_H_INDUSTRY   = '                            '
CFNAM_LE_INDUSTRY  = '                            '

CFNAM_GARDEN       = '                            '
CFNAM_VEG_ROOF     = '                            '

CFTYP_BLD          = '      '
CFTYP_BLD_HEIGHT   = '      '
CFTYP_WALL_O_HOR   = '      '
CFTYP_Z0_TOWN      = '      '
CFTYP_ALB_ROOF(:)  = '      '
CFTYP_EMIS_ROOF(:) = '      '
CFTYP_HC_ROOF(:)   = '      '
CFTYP_TC_ROOF(:)   = '      '
CFTYP_D_ROOF(:)    = '      '
CFTYP_ALB_ROAD(:)  = '      '
CFTYP_EMIS_ROAD(:) = '      '
CFTYP_HC_ROAD(:)   = '      '
CFTYP_TC_ROAD(:)   = '      '
CFTYP_D_ROAD(:)    = '      '
CFTYP_ALB_WALL(:)  = '      '
CFTYP_EMIS_WALL(:) = '      '
CFTYP_HC_WALL(:)   = '      '
CFTYP_TC_WALL(:)   = '      '
CFTYP_D_WALL(:)    = '      '
CFTYP_H_TRAFFIC    = '      '
CFTYP_LE_TRAFFIC   = '      '
CFTYP_H_INDUSTRY   = '      '
CFTYP_LE_INDUSTRY  = '      '
CFTYP_GARDEN       = '      '
CFTYP_VEG_ROOF     = '      '
!
!-------------------------------------------------------------------------------
!
!*    2.      Input file for cover types
!             --------------------------
!
CALL GET_LUOUT(HPROGRAM,ILUOUT)
CALL OPEN_NAMELIST(HPROGRAM,ILUNAM)
!
CALL POSNAM(ILUNAM,'NAM_DATA_TEB',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUNAM,NML=NAM_DATA_TEB)
!
CALL CLOSE_NAMELIST(HPROGRAM,ILUNAM)
!
!-------------------------------------------------------------------------------
KROOF_LAYER = NROOF_LAYER
KROAD_LAYER = NROAD_LAYER
KWALL_LAYER = NWALL_LAYER
!-------------------------------------------------------------------------------
ALLOCATE(XDATA_Z0_TOWN     (NDIM))
ALLOCATE(XDATA_ALB_ROOF    (NDIM))
ALLOCATE(XDATA_EMIS_ROOF   (NDIM))
ALLOCATE(XDATA_ALB_ROAD    (NDIM))
ALLOCATE(XDATA_EMIS_ROAD   (NDIM))
ALLOCATE(XDATA_ALB_WALL    (NDIM))
ALLOCATE(XDATA_EMIS_WALL   (NDIM))
ALLOCATE(XDATA_BLD         (NDIM))
ALLOCATE(XDATA_BLD_HEIGHT  (NDIM))
ALLOCATE(XDATA_WALL_O_HOR  (NDIM))
ALLOCATE(XDATA_H_TRAFFIC   (NDIM))
ALLOCATE(XDATA_LE_TRAFFIC  (NDIM))
ALLOCATE(XDATA_H_INDUSTRY  (NDIM))
ALLOCATE(XDATA_LE_INDUSTRY (NDIM))
ALLOCATE(XDATA_GARDEN      (NDIM))
ALLOCATE(XDATA_VEG_ROOF    (NDIM))
!
ALLOCATE(XDATA_HC_ROOF     (NDIM,NROOF_LAYER))
ALLOCATE(XDATA_TC_ROOF     (NDIM,NROOF_LAYER))
ALLOCATE(XDATA_D_ROOF      (NDIM,NROOF_LAYER))
ALLOCATE(XDATA_HC_ROAD     (NDIM,NROAD_LAYER))
ALLOCATE(XDATA_TC_ROAD     (NDIM,NROAD_LAYER))
ALLOCATE(XDATA_D_ROAD      (NDIM,NROAD_LAYER))
ALLOCATE(XDATA_HC_WALL     (NDIM,NWALL_LAYER))
ALLOCATE(XDATA_TC_WALL     (NDIM,NWALL_LAYER))
ALLOCATE(XDATA_D_WALL      (NDIM,NWALL_LAYER))

!-------------------------------------------------------------------------------
IF (NROOF_MAX < NROOF_LAYER) THEN
  WRITE(ILUOUT,*) '---------------------------------------------'
  WRITE(ILUOUT,*) 'Please update pgd_teb_par.f90 routine :      '
  WRITE(ILUOUT,*) 'The maximum number of ROOF LAYER             '
  WRITE(ILUOUT,*) 'in the declaration of the namelist variables '
  WRITE(ILUOUT,*) 'must be increased to : ', NROOF_LAYER
  WRITE(ILUOUT,*) '---------------------------------------------'
  CALL ABOR1_SFX('PGD_TEB_PAR: MAXIMUM NUMBER OF NROOF_LAYER MUST BE INCREASED')
END IF
!-------------------------------------------------------------------------------
IF (NROAD_MAX < NROAD_LAYER) THEN
  WRITE(ILUOUT,*) '---------------------------------------------'
  WRITE(ILUOUT,*) 'Please update pgd_teb_par.f90 routine :      '
  WRITE(ILUOUT,*) 'The maximum number of ROAD LAYER             '
  WRITE(ILUOUT,*) 'in the declaration of the namelist variables '
  WRITE(ILUOUT,*) 'must be increased to : ', NROAD_LAYER
  WRITE(ILUOUT,*) '---------------------------------------------'
  CALL ABOR1_SFX('PGD_TEB_PAR: MAXIMUM NUMBER OF NROAD_LAYER MUST BE INCREASED')
END IF
!-------------------------------------------------------------------------------
IF (NWALL_MAX < NWALL_LAYER) THEN
  WRITE(ILUOUT,*) '---------------------------------------------'
  WRITE(ILUOUT,*) 'Please update pgd_teb_par.f90 routine :      '
  WRITE(ILUOUT,*) 'The maximum number of WALL LAYER             '
  WRITE(ILUOUT,*) 'in the declaration of the namelist variables '
  WRITE(ILUOUT,*) 'must be increased to : ', NWALL_LAYER
  WRITE(ILUOUT,*) '---------------------------------------------'
  CALL ABOR1_SFX('PGD_TEB_PAR: MAXIMUM NUMBER OF NWALL_LAYER MUST BE INCREASED')
END IF

!-------------------------------------------------------------------------------
!
!*    3.      user defined fields are prescribed
!             ----------------------------------
!
CATYPE = 'ARI'
!

CALL PGD_FIELD(HPROGRAM,'BLD        ','TWN',CFNAM_BLD       ,CFTYP_BLD       ,XUNIF_BLD       ,XDATA_BLD       )
CALL PGD_FIELD(HPROGRAM,'BLD_HEIGHT ','TWN',CFNAM_BLD_HEIGHT,CFTYP_BLD_HEIGHT,XUNIF_BLD_HEIGHT,XDATA_BLD_HEIGHT)
CALL PGD_FIELD(HPROGRAM,'WALL_O_HOR ','TWN',CFNAM_WALL_O_HOR,CFTYP_WALL_O_HOR,XUNIF_WALL_O_HOR,XDATA_WALL_O_HOR)
CATYPE = 'CDN'
CALL PGD_FIELD(HPROGRAM,'Z0_TOWN    ','TWN',CFNAM_Z0_TOWN   ,CFTYP_Z0_TOWN   ,XUNIF_Z0_TOWN   ,XDATA_Z0_TOWN   )

CATYPE = 'ARI'
CALL PGD_FIELD(HPROGRAM,'ALB_ROOF   ','TWN',CFNAM_ALB_ROOF  ,CFTYP_ALB_ROOF  ,XUNIF_ALB_ROOF  ,XDATA_ALB_ROOF  )
CALL PGD_FIELD(HPROGRAM,'EMIS_ROOF  ','TWN',CFNAM_EMIS_ROOF ,CFTYP_EMIS_ROOF ,XUNIF_EMIS_ROOF ,XDATA_EMIS_ROOF )

DO JLAYER=1,NROOF_LAYER
  CATYPE = 'INV'
  CALL PGD_FIELD(HPROGRAM,'HC_ROOF  ','TWN',CFNAM_HC_ROOF(JLAYER) ,CFTYP_HC_ROOF(JLAYER) , &
                  XUNIF_HC_ROOF(JLAYER) ,XDATA_HC_ROOF(:,JLAYER) ) 
  CATYPE = 'ARI'
  CALL PGD_FIELD(HPROGRAM,'TC_ROOF  ','TWN',CFNAM_TC_ROOF(JLAYER) ,CFTYP_TC_ROOF(JLAYER) , &
                  XUNIF_TC_ROOF(JLAYER) ,XDATA_TC_ROOF(:,JLAYER) ) 
  CALL PGD_FIELD(HPROGRAM,'D_ROOF   ','TWN',CFNAM_D_ROOF (JLAYER) ,CFTYP_D_ROOF (JLAYER) , &
                  XUNIF_D_ROOF (JLAYER) ,XDATA_D_ROOF (:,JLAYER) ) 
END DO

CALL PGD_FIELD(HPROGRAM,'ALB_ROAD   ','TWN',CFNAM_ALB_ROAD  ,CFTYP_ALB_ROAD  ,XUNIF_ALB_ROAD  ,XDATA_ALB_ROAD  )
CALL PGD_FIELD(HPROGRAM,'EMIS_ROAD  ','TWN',CFNAM_EMIS_ROAD ,CFTYP_EMIS_ROAD ,XUNIF_EMIS_ROAD ,XDATA_EMIS_ROAD )

DO JLAYER=1,NROAD_LAYER
  CATYPE = 'INV'
  CALL PGD_FIELD(HPROGRAM,'HC_ROAD  ','TWN',CFNAM_HC_ROAD(JLAYER) ,CFTYP_HC_ROAD(JLAYER) , &
                  XUNIF_HC_ROAD(JLAYER) ,XDATA_HC_ROAD(:,JLAYER) ) 
  CATYPE = 'ARI'
  CALL PGD_FIELD(HPROGRAM,'TC_ROAD  ','TWN',CFNAM_TC_ROAD(JLAYER) ,CFTYP_TC_ROAD(JLAYER) , &
                  XUNIF_TC_ROAD(JLAYER) ,XDATA_TC_ROAD(:,JLAYER) ) 
  CALL PGD_FIELD(HPROGRAM,'D_ROAD   ','TWN',CFNAM_D_ROAD (JLAYER) ,CFTYP_D_ROAD (JLAYER) , &
                  XUNIF_D_ROAD (JLAYER) ,XDATA_D_ROAD (:,JLAYER) ) 
END DO

CALL PGD_FIELD(HPROGRAM,'ALB_WALL   ','TWN',CFNAM_ALB_WALL  ,CFTYP_ALB_WALL  ,XUNIF_ALB_WALL  ,XDATA_ALB_WALL  )
CALL PGD_FIELD(HPROGRAM,'EMIS_WALL  ','TWN',CFNAM_EMIS_WALL ,CFTYP_EMIS_WALL ,XUNIF_EMIS_WALL ,XDATA_EMIS_WALL )

DO JLAYER=1,NWALL_LAYER
  CATYPE = 'INV'
  CALL PGD_FIELD(HPROGRAM,'HC_WALL  ','TWN',CFNAM_HC_WALL(JLAYER) ,CFTYP_HC_WALL(JLAYER) , &
                  XUNIF_HC_WALL(JLAYER) ,XDATA_HC_WALL(:,JLAYER) ) 
  CATYPE = 'ARI'
  CALL PGD_FIELD(HPROGRAM,'TC_WALL  ','TWN',CFNAM_TC_WALL(JLAYER) ,CFTYP_TC_WALL(JLAYER) , &
                  XUNIF_TC_WALL(JLAYER) ,XDATA_TC_WALL(:,JLAYER) ) 
  CALL PGD_FIELD(HPROGRAM,'D_WALL   ','TWN',CFNAM_D_WALL (JLAYER) ,CFTYP_D_WALL (JLAYER) , &
                  XUNIF_D_WALL (JLAYER) ,XDATA_D_WALL (:,JLAYER) ) 
END DO

CALL PGD_FIELD(HPROGRAM,'H_TRAFFIC  ','TWN',CFNAM_H_TRAFFIC  ,CFTYP_H_TRAFFIC  ,XUNIF_H_TRAFFIC  ,XDATA_H_TRAFFIC  )
CALL PGD_FIELD(HPROGRAM,'LE_TRAFFIC ','TWN',CFNAM_LE_TRAFFIC ,CFTYP_LE_TRAFFIC ,XUNIF_LE_TRAFFIC ,XDATA_LE_TRAFFIC )
CALL PGD_FIELD(HPROGRAM,'H_INDUSTRY ','TWN',CFNAM_H_INDUSTRY ,CFTYP_H_INDUSTRY ,XUNIF_H_INDUSTRY ,XDATA_H_INDUSTRY )
CALL PGD_FIELD(HPROGRAM,'LE_INDUSTRY','TWN',CFNAM_LE_INDUSTRY,CFTYP_LE_INDUSTRY,XUNIF_LE_INDUSTRY,XDATA_LE_INDUSTRY)
!
!-------------------------------------------------------------------------------
!
!* gardens
!
IF (OGARDEN) THEN
  CALL PGD_FIELD(HPROGRAM,'GARDEN     ','TWN',CFNAM_GARDEN    ,CFTYP_GARDEN    ,XUNIF_GARDEN    ,XDATA_GARDEN    )
ELSE IF ( (XUNIF_GARDEN/=0. .AND. XUNIF_GARDEN/=XUNDEF) .OR. LEN_TRIM(CFNAM_GARDEN)/=0) THEN
  WRITE(ILUOUT,*) '---------------------------------------------'
  WRITE(ILUOUT,*) ' You chose not to include gardens in urban areas : LGARDEN=.FALSE.     '
  WRITE(ILUOUT,*) ' But            '
  IF (XUNIF_GARDEN/=0. .AND. XUNIF_GARDEN/=XUNDEF) THEN
    WRITE(ILUOUT,*) ' You also chose a garden fraction that is not zero : XUNIF_GARDEN=',XUNIF_GARDEN
  ELSE
    WRITE(ILUOUT,*) ' You also chose a garden fraction that is not zero : CFNAM_GARDEN=',CFNAM_GARDEN
  END IF
  WRITE(ILUOUT,*) '- - - - - - - - - - - - - - - - - - - - - - -'
  WRITE(ILUOUT,*) ' Please choose either:'
  WRITE(ILUOUT,*) ' LGARDEN=.TRUE. or set GARDEN fraction to zero (XUNIF_GARDEN=0.) in namelist PGD_TEB_PAR'
  WRITE(ILUOUT,*) '- - - - - - - - - - - - - - - - - - - - - - -'
  WRITE(ILUOUT,*) ' Beware that in this case, it may be necessary to change the'
  WRITE(ILUOUT,*) ' road fraction if you want to keep the same canyon aspect ratio'
  WRITE(ILUOUT,*) '---------------------------------------------'
  CALL ABOR1_SFX('PGD_TEB_PAR: GARDEN flag and GARDEN fraction not coherent')
ELSE
  XDATA_GARDEN = 0.
END IF
!
!* vegetalized roofs (not yet implemented)
!
IF (.FALSE.) THEN
  CALL PGD_FIELD(HPROGRAM,'VEG_ROOF   ','TWN',CFNAM_VEG_ROOF  ,CFTYP_VEG_ROOF  ,XUNIF_VEG_ROOF  ,XDATA_VEG_ROOF  )
ELSE
  XDATA_VEG_ROOF = 0.
ENDIF
IF (LHOOK) CALL DR_HOOK('MODI_PGD_TEB_PAR:PGD_TEB_PAR',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
!
END SUBROUTINE PGD_TEB_PAR
