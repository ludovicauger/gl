#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
!################
MODULE MODE_COVER
!################
!
USE MODD_TYPE_DATE_SURF
!
USE MODD_DATA_COVER,     ONLY : XDATA_TOWN, XDATA_NATURE, XDATA_SEA, XDATA_WATER, &
                                 XDATA_LAI, XDATA_VEGTYPE, XDATA_H_TREE,           &
                                 XDATA_GROUND_DEPTH, XDATA_ROOT_DEPTH,             &
                                 XDATA_Z0_TOWN, XDATA_Z0H_TOWN, XDATA_ALB_ROOF,    &
                                 XDATA_EMIS_ROOF, XDATA_HC_ROOF, XDATA_TC_ROOF,    &
                                 XDATA_D_ROOF, XDATA_ALB_ROAD, XDATA_EMIS_ROAD,    &
                                 XDATA_HC_ROAD, XDATA_TC_ROAD, XDATA_D_ROAD,       &
                                 XDATA_ALB_WALL, XDATA_EMIS_WALL, XDATA_HC_WALL,   &
                                 XDATA_TC_WALL, XDATA_D_WALL, XDATA_BLD_HEIGHT,    &
                                 XDATA_WALL_O_HOR, XDATA_BLD, XDATA_CAN_HW_RATIO,  &
                                 XDATA_GARDEN,                                     &
                                 XDATA_H_TRAFFIC, XDATA_LE_TRAFFIC,                &
                                 XDATA_H_INDUSTRY, XDATA_LE_INDUSTRY,              &
                                 TDATA_SEED, TDATA_REAP, XDATA_WATSUP, XDATA_IRRIG 

USE MODD_DATA_COVER_PAR, ONLY : NVT_NO, NVT_ROCK, NVT_SNOW, NVT_PARK, &
                                 NVT_TREE, NVT_CONI, NVT_EVER, NVT_C3, &
                                 NVT_C4, NVT_IRR, NVT_GRAS, NVT_TROG,  &
                                 NBARE_SOIL, NROCK, NSEA, NWATER,      &
                                 NPERMSNOW 
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
CONTAINS
!
!
!     ######spl
      SUBROUTINE COVER001_SEA
!     #######################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!    (B. Decharme) Add free water bodies indexes
!!    (B. Decharme) Add permanent snow indexes and 2 dim for sea
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 1                 ! class index
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('MODE_COVER:COVER001_SEA',0,ZHOOK_HANDLE)
  NSEA(1) = ICOVER
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  1.
  IF (LHOOK) CALL DR_HOOK('MODE_COVER:COVER001_SEA',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER001_SEA
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER002_INLAND_WATERS
!     #################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 2                 ! class index
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('MODE_COVER:COVER002_INLAND_WATERS',0,ZHOOK_HANDLE)
  NWATER(1) = ICOVER
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 1.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
  IF (LHOOK) CALL DR_HOOK('MODE_COVER:COVER002_INLAND_WATERS',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER002_INLAND_WATERS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER003_RIVERS
!     #################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 3                 ! class index
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('MODE_COVER:COVER003_RIVERS',0,ZHOOK_HANDLE)
  NWATER(2) = ICOVER
!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 1.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
  IF (LHOOK) CALL DR_HOOK('MODE_COVER:COVER003_RIVERS',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER003_RIVERS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER004_BARE_LAND
!     #############################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 4                 ! class index
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('MODE_COVER:COVER004_BARE_LAND',0,ZHOOK_HANDLE)
  NBARE_SOIL = ICOVER
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
  IF (LHOOK) CALL DR_HOOK('MODE_COVER:COVER004_BARE_LAND',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER004_BARE_LAND
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER005_ROCKS
!     #########################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 5                 ! class index
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!
!-------------------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('MODE_COVER:COVER005_ROCKS',0,ZHOOK_HANDLE)
  NROCK = ICOVER
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
  XDATA_LAI (ICOVER,:,NVT_ROCK) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_ROCK) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
!
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_ROCK) = 0.2
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_ROCK) = 0.2
  IF (LHOOK) CALL DR_HOOK('MODE_COVER:COVER005_ROCKS',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER005_ROCKS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER006_PERMANENT_SNOW
!     ##################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 6                 ! class index
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('MODE_COVER:COVER006_PERMANENT_SNOW',0,ZHOOK_HANDLE)
  NPERMSNOW=ICOVER
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
  XDATA_LAI (ICOVER,:,NVT_SNOW) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_SNOW) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
!
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_SNOW) = 0.2
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_SNOW) = 0.2
  IF (LHOOK) CALL DR_HOOK('MODE_COVER:COVER006_PERMANENT_SNOW',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER006_PERMANENT_SNOW
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER007_URBAN
!     #########################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 7                 ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
  XDATA_LAI (ICOVER,:,NVT_PARK) = (/ 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, &
                                      1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, &
                                      1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, &
                                      1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5  /) 
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_PARK) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 5.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_PARK) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_PARK) = 1.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    3.1    z0 for artificial surfaces
!            --------------------------
!
  XDATA_Z0_TOWN(ICOVER) =  1.
!
!-------------------------------------------------------------------------------
!
!*    3.2    albedo for artificial surfaces
!            ------------------------------
!
!Oke 81
!
  XDATA_ALB_ROOF(ICOVER) = 0.15
!
  XDATA_ALB_ROAD(ICOVER) = 0.08
!
  XDATA_ALB_WALL(ICOVER) = 0.25
!
!-------------------------------------------------------------------------------
!
!*    3.4    emissivity for artificial surfaces
!            ----------------------------------
!
  XDATA_EMIS_ROOF(ICOVER) = 0.90
!
  XDATA_EMIS_ROAD(ICOVER) = 0.94
!
  XDATA_EMIS_WALL(ICOVER) = 0.85
!
!-------------------------------------------------------------------------------
!
!*    3.5    heat capacity for artificial surfaces
!            -------------------------------------
!
!* roof
!
!* layer 1
  XDATA_HC_ROOF(ICOVER,1) = 1.E6 * 2.11 ! Oke 87   Dense Concrete
!* layer 2
  XDATA_HC_ROOF(ICOVER,2) = 1.E6 * 0.28 ! Oke 87   Aerated Concrete
!* layer 3
  XDATA_HC_ROOF(ICOVER,3) = 1.E6 * 0.29 ! Oke 87   Insulation
!
!
!* road
!
!* layer 1
  XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.94 ! Mills 93  Asphalt
! XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_ROAD(ICOVER,2) = 1.E6 * 1.28 ! Mills 93  Dry soil
!* layer 3
  XDATA_HC_ROAD(ICOVER,3) = 1.E6 * 1.28 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_HC_WALL(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_WALL(ICOVER,2) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 3
  XDATA_HC_WALL(ICOVER,3) = 1.E6 * 0.29 ! 0ke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.6    thermal conductivity for artificial surfaces
!            --------------------------------------------
!
!* roof
!
!* layer 1
  XDATA_TC_ROOF(ICOVER,1) = 1.51   ! Oke 87    Dense Concrete
!* layer 2
  XDATA_TC_ROOF(ICOVER,2) = 0.08   ! Oke 87    Aerated Concrete
!* layer 3
  XDATA_TC_ROOF(ICOVER,3) = 0.05  ! Oke 87    Insulation
!
!
!* road
!
!* layer 1
  XDATA_TC_ROAD(ICOVER,1) = 0.7454 ! Mills 93  Asphalt
! XDATA_TC_ROAD(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_ROAD(ICOVER,2) = 0.2513 ! Mills 93  Dry soil
!* layer 3
  XDATA_TC_ROAD(ICOVER,3) = 0.2513 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_TC_WALL(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_WALL(ICOVER,2) = 0.9338 ! Mills 93  Concrete
!* layer 3
  XDATA_TC_WALL(ICOVER,3) = 0.05   ! Oke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!
!*    3.7    depth for artificial surfaces layers
!            ------------------------------------
!
!* roof
!
!* layer 1
  XDATA_D_ROOF(ICOVER,1) = 0.05  !           Dense Concrete
!* layer 2
  XDATA_D_ROOF(ICOVER,2) = 0.4   !           Aerated Concrete
!* layer 3
  XDATA_D_ROOF(ICOVER,3) = 0.1   !           Insulation
!
!
!* road
!
!* layer 1
  XDATA_D_ROAD(ICOVER,1) = 0.05  ! Mills 93  Asphalt
! XDATA_D_ROAD(ICOVER,1) = 0.025 ! Mills 93  Concrete
!* layer 2
  XDATA_D_ROAD(ICOVER,2) = 0.1   ! Mills 93  Dry soil
!* layer 3
  XDATA_D_ROAD(ICOVER,3) = 1.    !           Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_D_WALL(ICOVER,1) = 0.02  !           Concrete
!* layer 2
  XDATA_D_WALL(ICOVER,2) = 0.125 ! Mills 93  Concrete
!* layer 3
  XDATA_D_WALL(ICOVER,3) = 0.05  !           Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.8    building height
!            ---------------
!
  XDATA_BLD_HEIGHT(ICOVER) =  10.
!
!-------------------------------------------------------------------------------
!
!*    3.9    building shape
!            --------------
!
  XDATA_WALL_O_HOR(ICOVER) = 0.3
!
!-------------------------------------------------------------------------------
!
!*    3.1   building fraction
!            -----------------
!
  XDATA_BLD(ICOVER) =  0.3
!
!-------------------------------------------------------------------------------
!
!*    3.1   canyon shape
!            ------------
!
  XDATA_CAN_HW_RATIO(ICOVER) = 0.5 * XDATA_WALL_O_HOR(ICOVER) / (1.-XDATA_BLD (ICOVER))
!
!-------------------------------------------------------------------------------
!
!*    3.12  garden fraction
!            --------------
!
  XDATA_GARDEN(ICOVER) = 0.4
!
!-------------------------------------------------------------------------------
!
!*    3.1   anthropogenic fluxes
!            --------------------
!
  XDATA_H_TRAFFIC  (ICOVER) = 10.
!
  XDATA_LE_TRAFFIC (ICOVER) = 0.
!
  XDATA_H_INDUSTRY (ICOVER) = 5.
!
  XDATA_LE_INDUSTRY(ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER007_URBAN
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER008_TROPICAL_UNDEFINED
!     ######################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 8                 ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, &
                                      1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, &
                                      1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, &
                                      1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER008_TROPICAL_UNDEFINED
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER009_SUBPOLAR_UNDEFINED
!     ######################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 9                 ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0  /) 
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 0.1
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 0.9
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
!
!
!-------------------------------------------------------------------------------
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER009_SUBPOLAR_UNDEFINED
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER010_PATAGONIA_CF
!     ###############################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 10                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 4.9, 5.0, 4.9, 4.9, 4.8, 4.6, 4.5, 4.3, 3.7, &
                                      3.0, 2.4, 2.3, 2.1, 2.0, 2.0, 2.1, 2.1, 2.2, &
                                      2.3, 2.4, 2.5, 2.7, 2.8, 2.9, 3.1, 3.2, 3.3, &
                                      3.4, 3.5, 3.8, 4.0, 4.3, 4.4, 4.5, 4.6, 4.7  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER010_PATAGONIA_CF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER011_TAIGA
!     ###############################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 11                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 2.0, 2.0, 2.1, 2.2, 2.3, 2.3, 2.4, 2.4, 2.4, &
                                      2.4, 2.4, 2.9, 3.3, 3.8, 4.1, 4.3, 4.6, 4.7, &
                                      4.9, 5.0, 4.8, 4.7, 4.5, 4.4, 4.2, 4.1, 3.8, &
                                      3.5, 3.2, 2.9, 2.5, 2.2, 2.2, 2.1, 2.1, 2.1  /) 
!
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER011_TAIGA
!     ######spl
      SUBROUTINE  COVER012_CHINESE_CF
!     ###############################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 12                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 4.2, 4.1, 4.1, 4.0, 4.0, 4.0, 4.1, 4.1, 4.1, &
                                      4.0, 4.0, 4.1, 4.1, 4.2, 4.3, 4.4, 4.5, 4.5, &
                                      4.6, 4.6, 4.7, 4.8, 4.9, 4.9, 5.0, 5.0, 5.0, &
                                      4.9, 4.9, 4.8, 4.8, 4.7, 4.6, 4.5, 4.4, 4.3  /) 
!
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER012_CHINESE_CF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER013_AM_CONT_CF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 13                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.2, &
                                      2.5, 2.7, 3.0, 3.3, 3.6, 3.7, 3.9, 4.0, 4.0, &
                                      4.0, 4.0, 4.0, 3.9, 3.9, 3.9, 3.9, 3.9, 3.7, &
                                      3.5, 3.3, 2.9, 2.6, 2.2, 2.1, 2.1, 2.0, 2.0  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER013_AM_CONT_CF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER014_SUBTROP_CF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 14                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 3.1, 3.0, 3.0, 3.0, 3.0, 3.0, 3.1, 3.1, 3.2, &
                                      3.3, 3.4, 3.6, 3.8, 4.0, 4.0, 4.0, 4.0, 4.0, &
                                      4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, &
                                      4.0, 4.0, 3.8, 3.7, 3.5, 3.5, 3.4, 3.4, 3.3  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER014_SUBTROP_CF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER015_RAIN_FOREST
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 15                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 5.0, 5.0, 5.1, 5.1, 5.2, 5.2, 5.3, 5.3, 5.3, &
                                      5.4, 5.4, 5.5, 5.5, 5.6, 5.7, 5.7, 5.8, 5.8, &
                                      5.9, 5.9, 5.9, 6.0, 6.0, 5.9, 5.8, 5.7, 5.6, &
                                      5.6, 5.5, 5.4, 5.3, 5.2, 5.2, 5.1, 5.1, 5.1  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 20.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 4.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER015_RAIN_FOREST
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER016_EQ_AFRICAN_FOREST
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 16                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 5.2, 5.2, 5.2, 5.2, 5.2, 5.3, 5.4, 5.5, 5.5, &
                                      5.6, 5.6, 5.6, 5.6, 5.6, 5.5, 5.3, 5.2, 5.1, &
                                      5.1, 5.0, 5.0, 5.1, 5.1, 5.3, 5.6, 5.8, 5.9, &
                                      5.9, 6.0, 5.9, 5.8, 5.7, 5.6, 5.4, 5.3, 5.3  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 30.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 8.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 8.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER016_EQ_AFRICAN_FOREST
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER017_MADAGASCAR_FOREST
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 17                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, &
                                      5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, &
                                      5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, &
                                      5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 20.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 5.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 5.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER017_MADAGASCAR_FOREST
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER018_EQ_OCEANIAN_FOREST
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 18                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 5.4, 5.6, 5.7, 5.9, 6.0, 6.0, 6.0, 6.0, 6.0, &
                                      6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, &
                                      6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 5.8, &
                                      5.5, 5.3, 5.3, 5.2, 5.2, 5.1, 5.1, 5.0, 5.2  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 30.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 8.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 8.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER018_EQ_OCEANIAN_FOREST
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER019_MONSOON_FOREST
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 19                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 5.7, 5.5, 5.4, 5.4, 5.3, 5.2, 5.1, 5.0, 5.0, &
                                      5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, &
                                      5.1, 5.1, 5.2, 5.2, 5.3, 5.3, 5.4, 5.4, 5.5, &
                                      5.5, 5.6, 5.7, 5.7, 5.8, 5.9, 5.9, 6.0, 5.8  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 20.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 5.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 5.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER019_MONSOON_FOREST
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER020_TROP_OCEANIAN_FOREST
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 20                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 5.4, 5.4, 5.5, 5.6, 5.7, 5.8, 5.9, 6.0, 6.0, &
                                      6.0, 6.0, 5.9, 5.8, 5.7, 5.5, 5.3, 5.1, 5.1, &
                                      5.0, 5.0, 5.1, 5.3, 5.4, 5.6, 5.7, 5.9, 5.8, &
                                      5.8, 5.7, 5.7, 5.6, 5.6, 5.5, 5.5, 5.4, 5.4  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 20.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 5.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 5.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER020_TROP_OCEANIAN_FOREST
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER021_AMAZONIAN_FOREST
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 21                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, &
                                      6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, &
                                      6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, &
                                      6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 30.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 8.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 8.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER021_AMAZONIAN_FOREST
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER022_NEW_ZEALAND_FOREST
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 22                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 5.8, 5.9, 5.9, 6.0, 6.0, 5.8, 5.6, 5.4, 5.3, &
                                      5.1, 5.0, 5.1, 5.2, 5.3, 5.3, 5.3, 5.3, 5.4, &
                                      5.5, 5.6, 5.6, 5.6, 5.6, 5.6, 5.5, 5.5, 5.5, &
                                      5.6, 5.6, 5.6, 5.6, 5.6, 5.6, 5.7, 5.7, 5.8  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 30.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 5.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 5.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER022_NEW_ZEALAND_FOREST
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER023_PANAMERICAN_FOREST
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 23                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 6.0, 6.0, 5.9, 5.9, 5.8, 5.7, 5.7, 5.6, 5.5, &
                                      5.4, 5.3, 5.2, 5.1, 5.0, 5.0, 5.1, 5.1, 5.1, &
                                      5.2, 5.2, 5.3, 5.3, 5.4, 5.5, 5.6, 5.7, 5.8, &
                                      5.8, 5.9, 5.9, 5.9, 5.9, 5.9, 5.9, 5.9, 5.9  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 20.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 5.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 5.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER023_PANAMERICAN_FOREST
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER024_DECIDUOUS_TAIGA
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 24                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 0.6, 0.7, 0.7, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, &
                                      0.8, 0.8, 1.4, 2.1, 2.7, 3.3, 3.8, 4.4, 4.6, &
                                      4.8, 5.0, 4.9, 4.9, 4.8, 4.4, 4.0, 3.6, 3.0, &
                                      2.3, 1.7, 1.4, 1.1, 0.8, 0.7, 0.6, 0.5, 0.6  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER024_DECIDUOUS_TAIGA
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER025_SUBAMAZONIAN_FOREST
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 25                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, &
                                      4.9, 4.9, 4.9, 4.9, 4.9, 4.9, 4.9, 4.9, 4.9, &
                                      4.9, 4.9, 4.6, 4.4, 4.1, 4.1, 4.0, 4.0, 4.1, &
                                      4.2, 4.3, 4.5, 4.6, 4.8, 4.8, 4.9, 4.9, 4.9  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 20.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 5.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER025_SUBAMAZONIAN_FOREST
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER026_AM_DECIDUOUS_FOREST
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 26                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 0.6, 0.6, 0.6, 0.5, 0.5, 0.5, 0.5, 0.5, 0.8, &
                                      1.2, 1.5, 2.3, 3.2, 4.0, 4.1, 4.3, 4.4, 4.4, &
                                      4.4, 4.4, 4.4, 4.4, 4.4, 4.4, 4.5, 4.5, 4.2, &
                                      3.8, 3.5, 2.8, 2.0, 1.3, 1.1, 0.9, 0.7, 0.7  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER026_AM_DECIDUOUS_FOREST
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER027_YUCATAN_FOREST
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 27                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, &
                                      5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, &
                                      5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, &
                                      5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 20.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 5.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER027_YUCATAN_FOREST
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER028_BRAZIL_TROP_FOREST
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 28                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 4.9, 4.9, 4.9, 4.9, 4.9, 4.9, 4.9, 4.9, 4.9, &
                                      5.0, 5.0, 5.0, 4.9, 4.9, 4.7, 4.6, 4.4, 4.3, &
                                      4.2, 4.1, 4.1, 4.0, 4.0, 4.0, 4.1, 4.1, 4.3, &
                                      4.5, 4.7, 4.7, 4.8, 4.8, 4.8, 4.8, 4.8, 4.8  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 20.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 5.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER028_BRAZIL_TROP_FOREST
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER029_AF_DRY_MF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 29                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 4.7, 4.8, 4.9, 4.9, 5.0, 5.0, 5.0, 5.0, 4.9, &
                                      4.9, 4.8, 4.8, 4.7, 4.7, 4.6, 4.6, 4.5, 4.3, &
                                      4.1, 3.9, 3.6, 3.4, 3.1, 3.1, 3.0, 3.0, 3.0, &
                                      3.1, 3.1, 3.4, 3.6, 3.9, 4.1, 4.2, 4.4, 4.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 4.7, 4.8, 4.9, 4.9, 5.0, 5.0, 5.0, 5.0, 4.9, &
                                      4.9, 4.8, 4.8, 4.7, 4.7, 4.6, 4.6, 4.5, 4.3, &
                                      4.1, 3.9, 3.6, 3.4, 3.1, 3.1, 3.0, 3.0, 3.0, &
                                      3.1, 3.1, 3.4, 3.6, 3.9, 4.1, 4.2, 4.4, 4.5  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 15.
  XDATA_H_TREE (ICOVER,NVT_CONI) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER029_AF_DRY_MF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER030_PATAGONIA_MF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 30                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 4.8, 5.0, 4.9, 4.9, 4.8, 4.7, 4.5, 4.4, 3.5, &
                                      2.7, 1.8, 1.6, 1.5, 1.3, 1.2, 1.1, 1.0, 1.1, &
                                      1.3, 1.4, 1.6, 1.7, 1.9, 2.1, 2.2, 2.4, 2.6, &
                                      2.8, 3.0, 3.2, 3.3, 3.5, 3.8, 4.1, 4.4, 4.6  /) 
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 4.8, 5.0, 4.9, 4.9, 4.8, 4.7, 4.5, 4.4, 3.5, &
                                      2.7, 1.8, 1.6, 1.5, 1.3, 1.2, 1.1, 1.0, 1.1, &
                                      1.3, 1.4, 1.6, 1.7, 1.9, 2.1, 2.2, 2.4, 2.6, &
                                      2.8, 3.0, 3.2, 3.3, 3.5, 3.8, 4.1, 4.4, 4.6  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 15.
  XDATA_H_TREE (ICOVER,NVT_CONI) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER030_PATAGONIA_MF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER031_SUBPOLAR_MF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 31                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.0, 1.0, 1.1, 1.3, 1.4, 1.4, 1.5, 1.5, 1.6, &
                                      1.7, 1.8, 2.4, 2.9, 3.5, 3.8, 4.2, 4.5, 4.7, &
                                      4.8, 5.0, 4.8, 4.7, 4.5, 4.3, 4.1, 3.9, 3.4, &
                                      3.0, 2.5, 2.1, 1.8, 1.4, 1.3, 1.2, 1.1, 1.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 1.0, 1.0, 1.1, 1.3, 1.4, 1.4, 1.5, 1.5, 1.6, &
                                      1.7, 1.8, 2.4, 2.9, 3.5, 3.8, 4.2, 4.5, 4.7, &
                                      4.8, 5.0, 4.8, 4.7, 4.5, 4.3, 4.1, 3.9, 3.4, &
                                      3.0, 2.5, 2.1, 1.8, 1.4, 1.3, 1.2, 1.1, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 15.
  XDATA_H_TREE (ICOVER,NVT_CONI) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER031_SUBPOLAR_MF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER032_SUBTROP_MF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 32                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 2.1, 2.0, 2.0, 2.0, 2.0, 2.1, 2.3, 2.4, 2.9, &
                                      3.5, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, &
                                      4.0, 4.0, 3.9, 3.9, 3.8, 3.8, 3.8, 3.8, 3.8, &
                                      3.8, 3.8, 3.5, 3.3, 3.0, 2.7, 2.5, 2.2, 2.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 2.1, 2.0, 2.0, 2.0, 2.0, 2.1, 2.3, 2.4, 2.9, &
                                      3.5, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, &
                                      4.0, 4.0, 3.9, 3.9, 3.8, 3.8, 3.8, 3.8, 3.8, &
                                      3.8, 3.8, 3.5, 3.3, 3.0, 2.7, 2.5, 2.2, 2.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 15.
  XDATA_H_TREE (ICOVER,NVT_CONI) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER032_SUBTROP_MF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER033_CONT_MF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 33                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.1, 1.1, 1.4, &
                                      1.6, 1.9, 2.4, 2.9, 3.4, 3.6, 3.8, 4.0, 4.0, &
                                      4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 3.8, &
                                      3.6, 3.4, 2.8, 2.1, 1.5, 1.3, 1.2, 1.0, 1.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.1, 1.1, 1.4, &
                                      1.6, 1.9, 2.4, 2.9, 3.4, 3.6, 3.8, 4.0, 4.0, &
                                      4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 3.8, &
                                      3.6, 3.4, 2.8, 2.1, 1.5, 1.3, 1.2, 1.0, 1.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 15.
  XDATA_H_TREE (ICOVER,NVT_CONI) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER033_CONT_MF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER034_SAHELIAN_WOODLAND
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 34                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 2.1, 2.0, 2.0, 2.0, 2.0, 2.1, 2.2, 2.3, 2.4, &
                                      2.4, 2.5, 2.8, 3.1, 3.4, 3.5, 3.5, 3.6, 3.6, &
                                      3.6, 3.6, 3.7, 3.7, 3.8, 3.9, 3.9, 4.0, 4.0, &
                                      3.9, 3.9, 3.7, 3.6, 3.4, 3.0, 2.7, 2.3, 2.2  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 2.1, 2.0, 2.0, 2.0, 2.0, 2.1, 2.2, 2.3, 2.4, &
                                      2.4, 2.5, 2.8, 3.1, 3.4, 3.5, 3.5, 3.6, 3.6, &
                                      3.6, 3.6, 3.7, 3.7, 3.8, 3.9, 3.9, 4.0, 4.0, &
                                      3.9, 3.9, 3.7, 3.6, 3.4, 3.0, 2.7, 2.3, 2.2  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = .5
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 4.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 2.
!
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER034_SAHELIAN_WOODLAND
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER035_MER_AF_WOODLAND
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 35                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 3.9, 4.0, 3.9, 3.9, 3.8, 3.8, 3.8, 3.8, 3.7, &
                                      3.7, 3.6, 3.6, 3.5, 3.5, 3.3, 3.2, 3.0, 2.8, &
                                      2.6, 2.4, 2.3, 2.2, 2.1, 2.1, 2.0, 2.0, 2.1, &
                                      2.2, 2.3, 2.6, 3.0, 3.3, 3.4, 3.5, 3.6, 3.7  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 3.9, 4.0, 3.9, 3.9, 3.8, 3.8, 3.8, 3.8, 3.7, &
                                      3.7, 3.6, 3.6, 3.5, 3.5, 3.3, 3.2, 3.0, 2.8, &
                                      2.6, 2.4, 2.3, 2.2, 2.1, 2.1, 2.0, 2.0, 2.1, &
                                      2.2, 2.3, 2.6, 3.0, 3.3, 3.4, 3.5, 3.6, 3.7  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = .5
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 4.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 2.
!
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER035_MER_AF_WOODLAND
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER036_EVERGREEN_WOODLAND
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 36                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = .5
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 4.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER036_EVERGREEN_WOODLAND
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER037_EQ_OCEANIAN_WOODLAND
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 37                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 2.6, 2.7, 2.8, 2.8, 2.9, 3.0, 3.0, 3.1, 3.2, &
                                      3.2, 3.3, 3.4, 3.4, 3.5, 3.5, 3.5, 3.5, 3.4, &
                                      3.4, 3.3, 3.2, 3.0, 2.9, 2.9, 2.9, 2.9, 2.9, &
                                      2.8, 2.8, 2.7, 2.6, 2.5, 2.5, 2.5, 2.5, 2.6  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 2.6, 2.7, 2.8, 2.8, 2.9, 3.0, 3.0, 3.1, 3.2, &
                                      3.2, 3.3, 3.4, 3.4, 3.5, 3.5, 3.5, 3.5, 3.4, &
                                      3.4, 3.3, 3.2, 3.0, 2.9, 2.9, 2.9, 2.9, 2.9, &
                                      2.8, 2.8, 2.7, 2.6, 2.5, 2.5, 2.5, 2.5, 2.6  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = .5
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 4.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER037_EQ_OCEANIAN_WOODLAND
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER038_MONSOON_WOODLAND
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 38                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 5.7, 5.5, 5.4, 5.4, 5.3, 5.2, 5.1, 5.0, 5.0, &
                                      5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, &
                                      5.1, 5.1, 5.2, 5.2, 5.3, 5.3, 5.4, 5.4, 5.5, &
                                      5.5, 5.6, 5.7, 5.7, 5.8, 5.9, 5.9, 6.0, 5.8  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 1.2, 1.0, 1.0, 0.9, 0.9, 0.9, 0.9, 0.9, 0.8, &
                                      0.6, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, &
                                      0.5, 0.5, 0.7, 0.8, 1.0, 1.3, 1.7, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 1.9, 1.8, 1.7, 1.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 1.2, 1.0, 1.0, 0.9, 0.9, 0.9, 0.9, 0.9, 0.8, &
                                      0.6, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, &
                                      0.5, 0.5, 0.7, 0.8, 1.0, 1.3, 1.7, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 1.9, 1.8, 1.7, 1.5  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = .5
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = .2
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = .3
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 20.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 5.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 5.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER038_MONSOON_WOODLAND
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER039_CERRADAO
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 39                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 3.0, 3.0, 3.0, 2.9, 2.9, 2.9, 2.9, 2.9, 2.8, &
                                      2.8, 2.7, 2.7, 2.7, 2.7, 2.7, 2.6, 2.6, 2.6, &
                                      2.5, 2.5, 2.4, 2.2, 2.1, 2.1, 2.0, 2.0, 2.1, &
                                      2.2, 2.3, 2.4, 2.5, 2.6, 2.7, 2.8, 2.9, 2.9  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 3.0, 3.0, 3.0, 2.9, 2.9, 2.9, 2.9, 2.9, 2.8, &
                                      2.8, 2.7, 2.7, 2.7, 2.7, 2.7, 2.6, 2.6, 2.6, &
                                      2.5, 2.5, 2.4, 2.2, 2.1, 2.1, 2.0, 2.0, 2.1, &
                                      2.2, 2.3, 2.4, 2.5, 2.6, 2.7, 2.8, 2.9, 2.9  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = .5
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 4.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 2.
!
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER039_CERRADAO
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER040_ARGENTINIAN_CERRADAO
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 40                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 3.3, 3.5, 3.5, 3.6, 3.6, 3.6, 3.5, 3.5, 3.5, &
                                      3.4, 3.4, 3.2, 3.1, 2.9, 2.6, 2.3, 2.0, 2.0, &
                                      1.9, 1.9, 1.9, 1.8, 1.8, 1.9, 1.9, 2.0, 2.3, &
                                      2.6, 2.9, 2.9, 2.9, 2.9, 2.9, 3.0, 3.0, 3.2  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 2.8, 2.9, 2.9, 3.0, 3.0, 3.0, 2.9, 2.9, 2.9, &
                                      2.8, 2.8, 2.7, 2.5, 2.4, 2.2, 1.9, 1.7, 1.7, &
                                      1.6, 1.6, 1.6, 1.5, 1.5, 1.6, 1.6, 1.7, 1.9, &
                                      2.2, 2.4, 2.4, 2.4, 2.4, 2.4, 2.5, 2.5, 2.6  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .4
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .5
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .1
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER040_ARGENTINIAN_CERRADAO
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER041_POLAR_WOODLAND
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 41                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 0.6, 0.5, 0.6, 0.6, 0.7, 0.7, 0.7, 0.7, 0.7, &
                                      0.8, 0.8, 1.2, 1.7, 2.1, 2.4, 2.8, 3.1, 3.2, &
                                      3.4, 3.5, 3.4, 3.4, 3.3, 3.0, 2.6, 2.3, 2.1, &
                                      1.8, 1.6, 1.3, 1.1, 0.8, 0.8, 0.7, 0.7, 0.6  /) 
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.6, 0.5, 0.6, 0.6, 0.7, 0.7, 0.7, 0.7, 0.7, &
                                      0.8, 0.8, 1.2, 1.7, 2.1, 2.4, 2.8, 3.1, 3.2, &
                                      3.4, 3.5, 3.4, 3.4, 3.3, 3.0, 2.6, 2.3, 2.1, &
                                      1.8, 1.6, 1.3, 1.1, 0.8, 0.8, 0.7, 0.7, 0.6  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = .5
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = .5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER041_POLAR_WOODLAND
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER042_CONTINENTAL_WOODLAND
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 42                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.1, 1.1, 1.4, &
                                      1.6, 1.9, 2.4, 2.9, 3.4, 3.6, 3.8, 4.0, 4.0, &
                                      4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 3.8, &
                                      3.6, 3.4, 2.8, 2.1, 1.5, 1.3, 1.2, 1.0, 1.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.2, 0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.4, 0.8, &
                                      1.1, 1.5, 1.8, 2.2, 2.5, 2.7, 3.0, 3.2, 3.5, &
                                      3.7, 4.0, 3.9, 3.9, 3.8, 3.7, 3.6, 3.5, 3.1, &
                                      2.8, 2.4, 1.9, 1.3, 0.8, 0.7, 0.5, 0.4, 0.3  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = .5
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = .5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER042_CONTINENTAL_WOODLAND
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER043_CHINESE_WOODLAND
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 43                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 4.2, 4.1, 4.1, 4.0, 4.0, 4.0, 4.1, 4.1, 4.1, &
                                      4.0, 4.0, 4.1, 4.1, 4.2, 4.3, 4.4, 4.5, 4.5, &
                                      4.6, 4.6, 4.7, 4.8, 4.9, 4.9, 5.0, 5.0, 5.0, &
                                      4.9, 4.9, 4.8, 4.8, 4.7, 4.6, 4.5, 4.4, 4.3  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.1, 0.1, 0.1, 0.1, 0.1, 0.3, 0.6, 0.8, 0.9, &
                                      1.1, 1.2, 1.6, 2.1, 2.5, 2.7, 2.8, 3.0, 3.0, &
                                      3.0, 3.0, 2.9, 2.7, 2.6, 2.5, 2.4, 2.3, 2.1, &
                                      1.8, 1.6, 1.3, 1.0, 0.7, 0.5, 0.3, 0.1, 0.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = .5
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = .5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER043_CHINESE_WOODLAND
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER044_SEMI_ARID_WOODLAND
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 44                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.4, 1.4, 1.4, 1.5, 1.5, 1.6, 1.8, 1.9, 2.0, &
                                      2.1, 2.2, 2.3, 2.3, 2.4, 2.5, 2.7, 2.8, 2.9, &
                                      3.0, 3.1, 3.1, 3.2, 3.2, 3.2, 3.2, 3.2, 3.1, &
                                      2.9, 2.8, 2.5, 2.3, 2.0, 1.8, 1.7, 1.5, 1.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 0.9, 0.9, 0.9, 1.0, 1.0, 1.1, 1.2, 1.3, 1.4, &
                                      1.5, 1.6, 1.6, 1.7, 1.7, 1.8, 2.0, 2.1, 2.2, &
                                      2.2, 2.3, 2.3, 2.4, 2.4, 2.4, 2.4, 2.4, 2.3, &
                                      2.2, 2.1, 1.9, 1.6, 1.4, 1.3, 1.1, 1.0, 1.0  /) 
!
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .4
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .5
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .1
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 4.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER044_SEMI_ARID_WOODLAND
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER045_ROCKIES_WOODLAND
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 45                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 0.6, 0.5, 0.6, 0.6, 0.7, 0.8, 0.8, 0.9, 1.0, &
                                      1.1, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.4, &
                                      2.5, 2.5, 2.5, 2.4, 2.4, 2.4, 2.3, 2.3, 2.1, &
                                      2.0, 1.8, 1.6, 1.3, 1.1, 1.0, 0.8, 0.7, 0.6  /) 
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.6, 0.5, 0.6, 0.6, 0.7, 0.8, 0.8, 0.9, 1.0, &
                                      1.1, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.4, &
                                      2.5, 2.5, 2.5, 2.4, 2.4, 2.4, 2.3, 2.3, 2.1, &
                                      2.0, 1.8, 1.6, 1.3, 1.1, 1.0, 0.8, 0.7, 0.6  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = .5
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = .5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER045_ROCKIES_WOODLAND
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER046_PATAGONIAN_WOODLAND
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 46                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 1.7, 1.7, 1.8, 1.9, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      1.9, 1.9, 1.8, 1.6, 1.5, 1.4, 1.2, 1.1, 1.1, &
                                      1.0, 1.0, 1.0, 1.1, 1.1, 1.3, 1.5, 1.7, 1.7, &
                                      1.7, 1.7, 1.7, 1.7, 1.7, 1.7, 1.7, 1.7, 1.7  /) 
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.7, 1.7, 1.8, 1.9, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      1.9, 1.9, 1.8, 1.6, 1.5, 1.4, 1.2, 1.1, 1.1, &
                                      1.0, 1.0, 1.0, 1.1, 1.1, 1.3, 1.5, 1.7, 1.7, &
                                      1.7, 1.7, 1.7, 1.7, 1.7, 1.7, 1.7, 1.7, 1.7  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = .5
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = .5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER046_PATAGONIAN_WOODLAND
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER047_SOUTH_US_WOODLAND
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 47                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 3.1, 3.0, 3.0, 3.0, 3.0, 3.0, 3.1, 3.1, 3.2, &
                                      3.3, 3.4, 3.6, 3.8, 4.0, 4.0, 4.0, 4.0, 4.0, &
                                      4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, &
                                      4.0, 4.0, 3.8, 3.7, 3.5, 3.5, 3.4, 3.4, 3.3  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.6, 0.5, 0.6, 0.6, 0.7, 0.9, 1.0, 1.2, 1.3, &
                                      1.3, 1.4, 2.1, 2.7, 3.4, 3.5, 3.5, 3.6, 3.7, &
                                      3.9, 4.0, 3.8, 3.5, 3.3, 3.1, 3.0, 2.8, 2.6, &
                                      2.3, 2.1, 1.9, 1.6, 1.4, 1.2, 1.1, 0.9, 0.8  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 0.6, 0.5, 0.6, 0.6, 0.7, 0.9, 1.0, 1.2, 1.3, &
                                      1.3, 1.4, 2.1, 2.7, 3.4, 3.5, 3.5, 3.6, 3.7, &
                                      3.9, 4.0, 3.8, 3.5, 3.3, 3.1, 3.0, 2.8, 2.6, &
                                      2.3, 2.1, 1.9, 1.6, 1.4, 1.2, 1.1, 0.9, 0.8  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = .5
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = .4
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = .1
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER047_SOUTH_US_WOODLAND
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER048_SUB_SAHARA_WG
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 48                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.7, 1.6, 1.5, 1.5, 1.4, 1.3, 1.1, 1.0, 0.9, &
                                      0.7, 0.6, 0.7, 0.7, 0.8, 0.9, 0.9, 1.0, 1.4, &
                                      1.8, 2.2, 2.6, 3.0, 3.4, 3.6, 3.8, 4.0, 3.8, &
                                      3.6, 3.4, 3.1, 2.7, 2.4, 2.3, 2.1, 2.0, 1.9  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 1.1, 1.0, 0.9, 0.9, 0.8, 0.7, 0.7, 0.6, 0.5, &
                                      0.5, 0.4, 0.4, 0.5, 0.5, 0.5, 0.6, 0.6, 0.8, &
                                      1.1, 1.3, 1.5, 1.8, 2.0, 2.1, 2.3, 2.4, 2.3, &
                                      2.1, 2.0, 1.8, 1.6, 1.4, 1.3, 1.3, 1.2, 1.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .2
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .5
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .3
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 5.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER048_SUB_SAHARA_WG
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER049_SAHELIAN_WG
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 49                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.7, 1.6, 1.5, 1.5, 1.4, 1.4, 1.4, 1.4, 1.5, &
                                      1.5, 1.6, 1.9, 2.1, 2.4, 2.5, 2.7, 2.8, 2.9, &
                                      3.1, 3.2, 3.3, 3.5, 3.6, 3.7, 3.9, 4.0, 4.0, &
                                      4.0, 4.0, 3.7, 3.3, 3.0, 2.7, 2.3, 2.0, 1.9  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 0.9, 0.8, 0.8, 0.7, 0.7, 0.7, 0.7, 0.7, 0.7, &
                                      0.8, 0.8, 0.9, 1.1, 1.2, 1.3, 1.3, 1.4, 1.5, &
                                      1.5, 1.6, 1.7, 1.7, 1.8, 1.9, 1.9, 2.0, 2.0, &
                                      2.0, 2.0, 1.8, 1.7, 1.5, 1.3, 1.2, 1.0, 0.9  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .2
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .6
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .2
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER049_SAHELIAN_WG
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER050_EQ_AFRICAN_WG
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 50                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 2.1, 2.0, 2.0, 2.0, 2.0, 2.1, 2.1, 2.2, 2.2, &
                                      2.3, 2.3, 2.5, 2.8, 3.0, 2.9, 2.7, 2.6, 2.6, &
                                      2.5, 2.5, 2.5, 2.4, 2.4, 2.6, 2.7, 2.9, 2.9, &
                                      2.9, 2.9, 2.8, 2.7, 2.6, 2.5, 2.5, 2.4, 2.3  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 2.1, 2.0, 2.0, 2.0, 2.0, 2.1, 2.1, 2.2, 2.2, &
                                      2.3, 2.3, 2.5, 2.8, 3.0, 2.9, 2.7, 2.6, 2.6, &
                                      2.5, 2.5, 2.5, 2.4, 2.4, 2.6, 2.7, 2.9, 2.9, &
                                      2.9, 2.9, 2.8, 2.7, 2.6, 2.5, 2.5, 2.4, 2.3  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = .3
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .7
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 2.
!
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER050_EQ_AFRICAN_WG
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER051_SUBTROP_AF_WG
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 51                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 3.7, 4.0, 3.9, 3.9, 3.8, 3.7, 3.7, 3.6, 3.5, &
                                      3.5, 3.4, 3.3, 3.1, 3.0, 2.8, 2.6, 2.4, 2.2, &
                                      2.0, 1.8, 1.7, 1.5, 1.4, 1.3, 1.1, 1.0, 1.1, &
                                      1.1, 1.2, 1.6, 2.0, 2.4, 2.7, 2.9, 3.2, 3.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 1.9, 2.0, 2.0, 1.9, 1.9, 1.9, 1.8, 1.8, 1.8, &
                                      1.7, 1.7, 1.6, 1.6, 1.5, 1.4, 1.3, 1.2, 1.1, &
                                      1.0, 0.9, 0.8, 0.8, 0.7, 0.6, 0.6, 0.5, 0.5, &
                                      0.6, 0.6, 0.8, 1.0, 1.2, 1.3, 1.5, 1.6, 1.7  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .2
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .6
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .2
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER051_SUBTROP_AF_WG
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER052_AUSTRALIA_WG
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 52                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.1, 1.1, 1.2, 1.2, 1.3, 1.4, 1.4, 1.5, 1.5, &
                                      1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.4, 1.4, 1.4, &
                                      1.4, 1.4, 1.4, 1.3, 1.3, 1.2, 1.2, 1.1, 1.1, &
                                      1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.1, 1.1, 1.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 1.1, 1.1, 1.2, 1.2, 1.3, 1.4, 1.4, 1.5, 1.5, &
                                      1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.4, 1.4, 1.4, &
                                      1.4, 1.4, 1.4, 1.3, 1.3, 1.2, 1.2, 1.1, 1.1, &
                                      1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.1, 1.1, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .3
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .7
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER052_AUSTRALIA_WG
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER053_ARID_AUSTRALIAN_WG
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 53                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, &
                                      1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, &
                                      1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, &
                                      1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .2
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .6
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .2
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 5.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER053_ARID_AUSTRALIAN_WG
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER054_NEW_ZEALAND_WG
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 54                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 2.7, 2.7, 2.7, 2.7, 2.7, 2.7, 2.6, 2.6, 2.6, &
                                      2.5, 2.5, 2.5, 2.5, 2.5, 2.4, 2.3, 2.2, 2.1, &
                                      2.1, 2.0, 2.2, 2.3, 2.5, 2.5, 2.6, 2.6, 2.7, &
                                      2.7, 2.8, 2.9, 2.9, 3.0, 2.9, 2.8, 2.7, 2.7  /) 
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 2.7, 2.7, 2.7, 2.7, 2.7, 2.7, 2.6, 2.6, 2.6, &
                                      2.5, 2.5, 2.5, 2.5, 2.5, 2.4, 2.3, 2.2, 2.1, &
                                      2.1, 2.0, 2.2, 2.3, 2.5, 2.5, 2.6, 2.6, 2.7, &
                                      2.7, 2.8, 2.9, 2.9, 3.0, 2.9, 2.8, 2.7, 2.7  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .3
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = .7
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 4.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER054_NEW_ZEALAND_WG
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER055_FAR_EAST_WG
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 55                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 4.3, 4.1, 4.1, 4.0, 4.0, 4.0, 4.1, 4.1, 4.1, &
                                      4.2, 4.2, 4.3, 4.4, 4.5, 4.5, 4.6, 4.6, 4.7, &
                                      4.8, 4.9, 4.9, 5.0, 5.0, 5.0, 4.9, 4.9, 4.9, &
                                      5.0, 5.0, 5.0, 4.9, 4.9, 4.8, 4.8, 4.7, 4.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.1, 0.1, 0.1, 0.1, 0.1, 0.3, 0.6, 0.8, 0.9, &
                                      1.1, 1.2, 1.6, 2.1, 2.5, 2.7, 2.8, 3.0, 3.0, &
                                      3.0, 3.0, 2.9, 2.7, 2.6, 2.5, 2.4, 2.3, 2.1, &
                                      1.8, 1.6, 1.3, 1.0, 0.7, 0.5, 0.3, 0.1, 0.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = .3
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = .7
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER055_FAR_EAST_WG
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER056_CERRADO
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 56                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 2.6, 2.6, 2.6, 2.6, 2.6, 2.7, 2.7, 2.8, 2.8, &
                                      2.8, 2.8, 2.9, 2.9, 3.0, 2.9, 2.7, 2.6, 2.5, &
                                      2.5, 2.4, 2.2, 2.0, 1.8, 1.7, 1.5, 1.4, 1.6, &
                                      1.8, 2.0, 2.1, 2.3, 2.4, 2.5, 2.5, 2.6, 2.6  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 1.3, 1.3, 1.3, 1.3, 1.3, 1.3, 1.4, 1.4, 1.4, &
                                      1.4, 1.4, 1.4, 1.5, 1.5, 1.4, 1.4, 1.3, 1.3, &
                                      1.2, 1.2, 1.1, 1.0, 0.9, 0.8, 0.8, 0.7, 0.8, &
                                      0.9, 1.0, 1.1, 1.1, 1.2, 1.2, 1.3, 1.3, 1.3  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .2
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .6
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .2
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER056_CERRADO
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER057_COASTAL_CERRADO
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 57                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 5.8, 5.9, 5.9, 6.0, 6.0, 5.8, 5.6, 5.4, 5.3, &
                                      5.1, 5.0, 5.1, 5.2, 5.3, 5.3, 5.3, 5.3, 5.4, &
                                      5.5, 5.6, 5.6, 5.6, 5.6, 5.6, 5.5, 5.5, 5.5, &
                                      5.6, 5.6, 5.6, 5.6, 5.6, 5.6, 5.7, 5.7, 5.8  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = .3
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = .7
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) =30.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 5.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 5.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER057_COASTAL_CERRADO
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER058_SERTAO
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 58                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.5, 1.6, 1.6, 1.6, 1.6, 1.7, 1.9, 2.0, 2.3, &
                                      2.7, 3.0, 2.8, 2.6, 2.4, 2.0, 1.6, 1.2, 1.0, &
                                      0.8, 0.6, 0.6, 0.6, 0.6, 0.7, 0.7, 0.8, 0.8, &
                                      0.8, 0.8, 0.9, 1.1, 1.2, 1.2, 1.2, 1.2, 1.3  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 0.9, 1.0, 1.0, 1.0, 1.0, 1.1, 1.1, 1.2, 1.4, &
                                      1.6, 1.8, 1.7, 1.5, 1.4, 1.2, 0.9, 0.7, 0.6, &
                                      0.5, 0.4, 0.4, 0.4, 0.4, 0.4, 0.5, 0.5, 0.5, &
                                      0.5, 0.5, 0.6, 0.6, 0.7, 0.7, 0.7, 0.7, 0.8  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .2
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .5
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .3
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 5.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER058_SERTAO
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER059_POLAR_WG
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 59                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.4, &
                                      0.5, 0.6, 0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 2.6, &
                                      2.8, 3.0, 2.9, 2.9, 2.8, 2.5, 2.1, 1.8, 1.5, &
                                      1.3, 1.0, 0.8, 0.7, 0.5, 0.4, 0.4, 0.3, 0.3  /) 
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.4, &
                                      0.5, 0.6, 0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 2.6, &
                                      2.8, 3.0, 2.9, 2.9, 2.8, 2.5, 2.1, 1.8, 1.5, &
                                      1.3, 1.0, 0.8, 0.7, 0.5, 0.4, 0.4, 0.3, 0.3  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = .3
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = .7
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER059_POLAR_WG
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER060_CONTINENTAL_WG
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 60                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.1, 1.1, 1.4, &
                                      1.6, 1.9, 2.4, 2.9, 3.4, 3.6, 3.8, 4.0, 4.0, &
                                      4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 3.8, &
                                      3.6, 3.4, 2.8, 2.1, 1.5, 1.3, 1.2, 1.0, 1.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.2, 0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.4, 0.8, &
                                      1.1, 1.5, 1.8, 2.2, 2.5, 2.7, 3.0, 3.2, 3.5, &
                                      3.7, 4.0, 3.9, 3.9, 3.8, 3.7, 3.6, 3.5, 3.1, &
                                      2.8, 2.4, 1.9, 1.3, 0.8, 0.7, 0.5, 0.4, 0.3  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 0.2, 0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.4, 0.8, &
                                      1.1, 1.5, 1.8, 2.2, 2.5, 2.7, 3.0, 3.2, 3.5, &
                                      3.7, 4.0, 3.9, 3.9, 3.8, 3.7, 3.6, 3.5, 3.1, &
                                      2.8, 2.4, 1.9, 1.3, 0.8, 0.7, 0.5, 0.4, 0.3  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = .3
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = .5
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = .2
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER060_CONTINENTAL_WG
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER061_MONSOON_WG
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 61                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 2.1, 2.0, 1.9, 1.8, 1.7, 1.6, 1.4, 1.3, 1.2, &
                                      1.1, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, &
                                      1.1, 1.1, 1.2, 1.3, 1.4, 1.8, 2.1, 2.5, 2.5, &
                                      2.5, 2.5, 2.5, 2.5, 2.5, 2.4, 2.4, 2.3, 2.2  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 2.1, 2.0, 1.9, 1.8, 1.7, 1.6, 1.4, 1.3, 1.2, &
                                      1.1, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, &
                                      1.1, 1.1, 1.2, 1.3, 1.4, 1.8, 2.1, 2.5, 2.5, &
                                      2.5, 2.5, 2.5, 2.5, 2.5, 2.4, 2.4, 2.3, 2.2  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 2.1, 2.0, 1.9, 1.8, 1.7, 1.6, 1.4, 1.3, 1.2, &
                                      1.1, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, &
                                      1.1, 1.1, 1.2, 1.3, 1.4, 1.8, 2.1, 2.5, 2.5, &
                                      2.5, 2.5, 2.5, 2.5, 2.5, 2.4, 2.4, 2.3, 2.2  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = .3
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = .5
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = .2
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER061_MONSOON_WG
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER062_PANAMERICAN_WG
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 62                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 1.1, 1.1, 1.1, 1.1, 1.1, 1.2, 1.2, 1.3, 1.4, &
                                      1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 1.9, 2.0, 2.0, &
                                      1.9, 1.9, 1.9, 1.8, 1.8, 1.8, 1.7, 1.7, 1.7, &
                                      1.6, 1.6, 1.5, 1.5, 1.4, 1.3, 1.1, 1.0, 1.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 1.1, 1.1, 1.1, 1.1, 1.1, 1.2, 1.2, 1.3, 1.4, &
                                      1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 1.9, 2.0, 2.0, &
                                      1.9, 1.9, 1.9, 1.8, 1.8, 1.8, 1.7, 1.7, 1.7, &
                                      1.6, 1.6, 1.5, 1.5, 1.4, 1.3, 1.1, 1.0, 1.0  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = .3
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .7
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 4.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER062_PANAMERICAN_WG
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER063_SOUTH_US_WG
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 63                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 3.1, 3.0, 3.0, 3.0, 3.0, 3.0, 3.1, 3.1, 3.2, &
                                      3.3, 3.4, 3.6, 3.8, 4.0, 4.0, 4.0, 4.0, 4.0, &
                                      4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, &
                                      4.0, 4.0, 3.8, 3.7, 3.5, 3.5, 3.4, 3.4, 3.3  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.6, 0.5, 0.6, 0.6, 0.7, 0.9, 1.0, 1.2, 1.3, &
                                      1.3, 1.4, 2.1, 2.7, 3.4, 3.5, 3.5, 3.6, 3.7, &
                                      3.9, 4.0, 3.8, 3.5, 3.3, 3.1, 3.0, 2.8, 2.6, &
                                      2.3, 2.1, 1.9, 1.6, 1.4, 1.2, 1.1, 0.9, 0.8  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 0.6, 0.5, 0.6, 0.6, 0.7, 0.9, 1.0, 1.2, 1.3, &
                                      1.3, 1.4, 2.1, 2.7, 3.4, 3.5, 3.5, 3.6, 3.7, &
                                      3.9, 4.0, 3.8, 3.5, 3.3, 3.1, 3.0, 2.8, 2.6, &
                                      2.3, 2.1, 1.9, 1.6, 1.4, 1.2, 1.1, 0.9, 0.8  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = .3
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = .4
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = .3
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 3.
!
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER063_SOUTH_US_WG
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER064_CORDILLERA_WG
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 64                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 1.9, 1.9, 1.9, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 1.8, 1.7, 1.5, 1.3, 1.0, 0.8, 0.8, &
                                      0.7, 0.7, 0.7, 0.8, 0.8, 1.0, 1.3, 1.5, 1.5, &
                                      1.6, 1.6, 1.6, 1.7, 1.7, 1.8, 1.8, 1.9, 1.9  /) 
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.4, 1.4, 1.4, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, &
                                      1.5, 1.5, 1.4, 1.2, 1.1, 0.9, 0.8, 0.6, 0.6, &
                                      0.5, 0.5, 0.5, 0.6, 0.6, 0.8, 0.9, 1.1, 1.1, &
                                      1.2, 1.2, 1.2, 1.3, 1.3, 1.3, 1.4, 1.4, 1.4  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = .3
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = .6
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .1
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER064_CORDILLERA_WG
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER065_AMAZONIAN_WG
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 65                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = .3
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .7
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 15.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 4.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER065_AMAZONIAN_WG
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER066_MAGHREBIAN_WG
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 66                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 3.1, 3.2, 3.3, 3.4, 3.5, 3.7, 3.9, 4.1, 4.1, &
                                      4.1, 4.1, 4.0, 3.9, 3.8, 3.6, 3.4, 3.2, 2.9, &
                                      2.5, 2.2, 2.1, 2.1, 2.0, 1.9, 1.8, 1.7, 1.7, &
                                      1.8, 1.8, 2.0, 2.3, 2.5, 2.6, 2.7, 2.8, 2.9  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 2.4, 2.5, 2.6, 2.7, 2.8, 3.0, 3.1, 3.3, 3.3, &
                                      3.3, 3.3, 3.2, 3.2, 3.1, 2.9, 2.7, 2.5, 2.2, &
                                      2.0, 1.7, 1.7, 1.6, 1.6, 1.5, 1.4, 1.3, 1.4, &
                                      1.4, 1.5, 1.7, 1.8, 2.0, 2.1, 2.2, 2.3, 2.4  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .3
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .6
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .1
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 5.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER066_MAGHREBIAN_WG
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER067_ETHIOPIAN_CS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 67                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.3, 1.2, 1.2, 1.2, 1.2, 1.2, 1.2, 1.2, 1.1, &
                                      1.1, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, &
                                      1.0, 1.0, 1.2, 1.4, 1.6, 1.7, 1.9, 2.0, 2.0, &
                                      2.0, 2.0, 1.9, 1.7, 1.6, 1.6, 1.6, 1.6, 1.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 0.7, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, &
                                      0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, &
                                      0.5, 0.5, 0.6, 0.7, 0.8, 0.9, 0.9, 1.0, 1.0, &
                                      1.0, 1.0, 0.9, 0.9, 0.8, 0.8, 0.8, 0.8, 0.7  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .2
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .5
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .3
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 2.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 4.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 4.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER067_ETHIOPIAN_CS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER068_SAHELIAN_CS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 68                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.5, 1.4, 1.4, 1.4, 1.4, 1.4, 1.4, 1.4, 1.3, &
                                      1.1, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.3, &
                                      1.5, 1.8, 2.1, 2.5, 2.8, 2.9, 2.9, 3.0, 2.8, &
                                      2.6, 2.4, 2.2, 2.0, 1.8, 1.8, 1.8, 1.8, 1.7  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 0.8, 0.7, 0.7, 0.7, 0.7, 0.7, 0.7, 0.7, 0.6, &
                                      0.6, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.6, &
                                      0.8, 0.9, 1.1, 1.2, 1.4, 1.4, 1.5, 1.5, 1.4, &
                                      1.3, 1.2, 1.1, 1.0, 0.9, 0.9, 0.9, 0.9, 0.8  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .2
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .6
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .2
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 2.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 4.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 4.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER068_SAHELIAN_CS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER069_AFRICAN_CS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 69                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.8, 1.8, 1.8, 1.8, 1.8, 1.9, 1.9, 2.0, 2.0, &
                                      2.0, 2.0, 1.9, 1.7, 1.6, 1.6, 1.6, 1.6, 1.6, &
                                      1.6, 1.6, 1.5, 1.5, 1.4, 1.4, 1.4, 1.4, 1.4, &
                                      1.4, 1.4, 1.5, 1.5, 1.6, 1.7, 1.7, 1.8, 1.8  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 1.0, 1.0, 1.0, &
                                      1.0, 1.0, 0.9, 0.9, 0.8, 0.8, 0.8, 0.8, 0.8, &
                                      0.8, 0.8, 0.8, 0.7, 0.7, 0.7, 0.7, 0.7, 0.7, &
                                      0.7, 0.7, 0.7, 0.8, 0.8, 0.8, 0.9, 0.9, 0.9  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .2
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .6
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .2
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 2.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 4.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 4.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER069_AFRICAN_CS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER070_AUSTRALIAN_CS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 70                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.4, 1.4, 1.4, 1.4, 1.4, 1.4, 1.4, 1.4, 1.4, &
                                      1.4, 1.4, 1.5, 1.7, 1.8, 1.8, 1.8, 1.8, 1.9, &
                                      1.9, 2.0, 2.0, 2.0, 2.0, 1.9, 1.9, 1.8, 1.8, &
                                      1.8, 1.8, 1.7, 1.7, 1.6, 1.5, 1.5, 1.4, 1.4  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 0.7, 0.7, 0.7, 0.7, 0.7, 0.7, 0.7, 0.7, 0.7, &
                                      0.7, 0.7, 0.8, 0.8, 0.9, 0.9, 0.9, 0.9, 0.9, &
                                      1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.9, 0.9, 0.9, &
                                      0.9, 0.9, 0.9, 0.8, 0.8, 0.8, 0.7, 0.7, 0.7  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .2
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .5
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .3
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 2.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 4.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 4.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER070_AUSTRALIAN_CS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER071_SEMI_DESERTIC_CS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 71                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.2, 1.2, 1.2, 1.2, 1.2, 1.2, 1.2, 1.2, 1.2, &
                                      1.2, 1.2, 1.2, 1.2, 1.2, 1.2, 1.2, 1.2, 1.2, &
                                      1.2, 1.2, 1.2, 1.2, 1.2, 1.2, 1.2, 1.2, 1.2, &
                                      1.2, 1.2, 1.2, 1.2, 1.2, 1.2, 1.2, 1.2, 1.2  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, &
                                      0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, &
                                      0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, &
                                      0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .2
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .5
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .3
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 2.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 4.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 4.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER071_SEMI_DESERTIC_CS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER072_OCEANIAN_CS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 72                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 2.1, 2.0, 2.1, 2.1, 2.2, 2.4, 2.6, 2.8, 2.9, &
                                      2.9, 3.0, 3.3, 3.5, 3.8, 3.8, 3.8, 3.8, 3.9, &
                                      3.9, 4.0, 3.9, 3.7, 3.6, 3.6, 3.6, 3.6, 3.4, &
                                      3.2, 3.0, 2.8, 2.6, 2.4, 2.3, 2.3, 2.2, 2.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 1.0, 1.0, 1.0, 1.1, 1.1, 1.2, 1.3, 1.4, 1.4, &
                                      1.5, 1.5, 1.6, 1.8, 1.9, 1.9, 1.9, 1.9, 1.9, &
                                      2.0, 2.0, 1.9, 1.9, 1.8, 1.8, 1.8, 1.8, 1.7, &
                                      1.6, 1.5, 1.4, 1.3, 1.2, 1.2, 1.1, 1.1, 1.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .2
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .6
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .2
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 2.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 4.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 4.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER072_OCEANIAN_CS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER073_SOUTH_AUSTRALIA_CS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 73                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 2.2, 2.2, 2.1, 2.1, 2.0, 2.0, 2.0, 2.0, 2.1, &
                                      2.1, 2.2, 2.3, 2.5, 2.6, 2.7, 2.7, 2.8, 2.9, &
                                      3.1, 3.2, 3.3, 3.5, 3.6, 3.7, 3.7, 3.8, 3.9, &
                                      3.9, 4.0, 3.6, 3.2, 2.8, 2.6, 2.4, 2.2, 2.2  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 1.1, 1.1, 1.1, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, &
                                      1.1, 1.1, 1.2, 1.2, 1.3, 1.3, 1.4, 1.4, 1.5, &
                                      1.5, 1.6, 1.7, 1.7, 1.8, 1.8, 1.9, 1.9, 1.9, &
                                      2.0, 2.0, 1.8, 1.6, 1.4, 1.3, 1.2, 1.1, 1.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .2
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .6
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .2
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 2.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 4.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 4.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER073_SOUTH_AUSTRALIA_CS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER074_ASIAN_POLAR_CS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 74                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 0.9, 0.8, 0.7, 0.7, 0.6, 0.6, 0.6, 0.6, 0.7, &
                                      0.7, 0.8, 0.9, 1.1, 1.2, 1.7, 2.3, 2.8, 3.2, &
                                      3.6, 4.0, 4.0, 4.0, 4.0, 3.5, 3.1, 2.6, 2.1, &
                                      1.7, 1.2, 1.1, 1.1, 1.0, 1.0, 1.0, 1.0, 0.9  /) 
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.4, 0.4, 0.4, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, &
                                      0.4, 0.4, 0.5, 0.5, 0.6, 0.9, 1.1, 1.4, 1.6, &
                                      1.8, 2.0, 2.0, 2.0, 2.0, 1.8, 1.5, 1.3, 1.1, &
                                      0.8, 0.6, 0.6, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = .2
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = .6
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .2
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 2.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER074_ASIAN_POLAR_CS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER075_ASIAN_CONT_CS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 75                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 1.0, 1.0, 1.1, 1.1, 1.2, 1.4, 1.6, 1.8, 1.9, &
                                      1.9, 2.0, 2.0, 2.0, 2.0, 1.9, 1.9, 1.8, 1.7, &
                                      1.7, 1.6, 1.6, 1.6, 1.6, 1.6, 1.6, 1.6, 1.5, &
                                      1.5, 1.4, 1.3, 1.3, 1.2, 1.1, 1.1, 1.0, 1.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.5, 0.5, 0.5, 0.6, 0.6, 0.7, 0.8, 0.9, 0.9, &
                                      1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.9, 0.9, 0.9, &
                                      0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, &
                                      0.7, 0.7, 0.7, 0.6, 0.6, 0.6, 0.5, 0.5, 0.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = .2
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = .6
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .2
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 2.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 2.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER075_ASIAN_CONT_CS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER076_MONSOON_CS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 76                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 2.5, 2.6, 2.5, 2.5, 2.4, 2.3, 2.3, 2.2, 2.0, &
                                      1.8, 1.6, 1.5, 1.5, 1.4, 1.3, 1.1, 1.0, 1.0, &
                                      1.0, 1.0, 1.3, 1.5, 1.8, 2.2, 2.6, 3.0, 2.9, &
                                      2.9, 2.8, 2.7, 2.5, 2.4, 2.3, 2.3, 2.2, 2.3  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 1.2, 1.3, 1.3, 1.2, 1.2, 1.2, 1.1, 1.1, 1.0, &
                                      0.9, 0.8, 0.8, 0.7, 0.7, 0.6, 0.6, 0.5, 0.5, &
                                      0.5, 0.5, 0.6, 0.8, 0.9, 1.1, 1.3, 1.5, 1.5, &
                                      1.4, 1.4, 1.3, 1.3, 1.2, 1.2, 1.1, 1.1, 1.2  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .2
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .6
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .2
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 2.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER076_MONSOON_CS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER077_AM_POLAR_CS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 77                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, &
                                      0.6, 0.6, 0.7, 0.7, 0.8, 1.5, 2.1, 2.8, 3.2, &
                                      3.6, 4.0, 4.0, 4.0, 4.0, 3.6, 3.2, 2.8, 2.3, &
                                      1.7, 1.2, 1.0, 0.8, 0.6, 0.6, 0.6, 0.6, 0.6  /) 
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, &
                                      0.3, 0.3, 0.3, 0.4, 0.4, 0.7, 1.1, 1.4, 1.6, &
                                      1.8, 2.0, 2.0, 2.0, 2.0, 1.8, 1.6, 1.4, 1.1, &
                                      0.9, 0.6, 0.5, 0.4, 0.3, 0.3, 0.3, 0.3, 0.3  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = .2
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = .6
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .2
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 2.
!
!-------------------------------------------------------------------------------
!
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER077_AM_POLAR_CS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER078_ROCKIES_CS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 78                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 1.5, 1.4, 1.4, 1.4, 1.4, 1.5, 1.7, 1.8, 1.9, &
                                      2.1, 2.2, 2.3, 2.3, 2.4, 2.5, 2.5, 2.6, 2.6, &
                                      2.6, 2.6, 2.5, 2.5, 2.4, 2.3, 2.3, 2.2, 2.1, &
                                      2.1, 2.0, 2.0, 2.0, 2.0, 1.9, 1.7, 1.6, 1.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.7, 0.7, 0.7, 0.7, 0.7, 0.8, 0.8, 0.9, 1.0, &
                                      1.0, 1.1, 1.1, 1.2, 1.2, 1.2, 1.3, 1.3, 1.3, &
                                      1.3, 1.3, 1.3, 1.2, 1.2, 1.2, 1.1, 1.1, 1.1, &
                                      1.0, 1.0, 1.0, 1.0, 1.0, 0.9, 0.9, 0.8, 0.8  /) 
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 0.7, 0.7, 0.7, 0.7, 0.7, 0.8, 0.8, 0.9, 1.0, &
                                      1.0, 1.1, 1.1, 1.2, 1.2, 1.2, 1.3, 1.3, 1.3, &
                                      1.3, 1.3, 1.3, 1.2, 1.2, 1.2, 1.1, 1.1, 1.1, &
                                      1.0, 1.0, 1.0, 1.0, 1.0, 0.9, 0.9, 0.8, 0.8  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = .2
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = .3
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .3
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .2
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 2.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER078_ROCKIES_CS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER079_MAGHREBIAN_CS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 79                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.5, 1.6, 1.6, 1.6, 1.6, 1.7, 1.7, 1.8, 1.9, &
                                      1.9, 2.0, 1.9, 1.9, 1.8, 1.7, 1.5, 1.4, 1.3, &
                                      1.1, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, &
                                      1.0, 1.0, 1.1, 1.3, 1.4, 1.4, 1.4, 1.4, 1.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.9, 0.9, 0.9, &
                                      1.0, 1.0, 1.0, 0.9, 0.9, 0.8, 0.8, 0.7, 0.6, &
                                      0.6, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, &
                                      0.5, 0.5, 0.6, 0.6, 0.7, 0.7, 0.7, 0.7, 0.7  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = .2
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = .6
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .2
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 2.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER079_MAGHREBIAN_CS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER080_DESERTIC_OS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 80                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, &
                                      0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, &
                                      0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, &
                                      0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = .4
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .6
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER080_DESERTIC_OS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER081_SAHELIAN_SAVANNA
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 81                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 1.1, 1.0, 0.9, 0.9, 0.8, 0.8, 0.8, 0.8, 0.8, &
                                      0.8, 0.8, 0.8, 0.8, 0.8, 0.7, 0.7, 0.6, 0.7, &
                                      0.7, 0.8, 1.0, 1.2, 1.4, 1.5, 1.5, 1.6, 1.5, &
                                      1.4, 1.3, 1.3, 1.2, 1.2, 1.2, 1.2, 1.2, 1.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .5
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .5
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER081_SAHELIAN_SAVANNA
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER082_BUSHLAND
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 82                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, &
                                      1.0, 1.1, 1.2, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, &
                                      1.7, 1.6, 1.5, 1.4, 1.3, 1.3, 1.3, 1.3, 1.3, &
                                      1.3, 1.3, 1.3, 1.3, 1.3, 1.2, 1.2, 1.1, 1.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .3
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .7
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER082_BUSHLAND
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER083_BUSH_AND_PAMPA
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 83                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, &
                                      0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, &
                                      0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, &
                                      0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = .8
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .2
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER083_BUSH_AND_PAMPA
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER084_MONSOON_OS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 84                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.0, 1.0, 1.0, 1.0, 1.0, 0.9, 0.9, 0.8, 0.8, &
                                      0.7, 0.7, 0.7, 0.7, 0.7, 0.7, 0.7, 0.7, 0.7, &
                                      0.7, 0.7, 0.7, 0.7, 0.7, 0.8, 1.0, 1.1, 1.1, &
                                      1.1, 1.1, 1.1, 1.1, 1.1, 1.1, 1.0, 1.0, 1.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = .7
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .3
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER084_MONSOON_OS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER085_POLAR_OS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 85                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, &
                                      0.2, 0.2, 0.2, 0.2, 0.2, 0.3, 0.4, 0.5, 0.7, &
                                      1.0, 1.2, 1.2, 1.3, 1.3, 1.2, 1.1, 1.0, 0.8, &
                                      0.7, 0.5, 0.4, 0.4, 0.3, 0.3, 0.3, 0.3, 0.3  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = .6
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .4
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER085_POLAR_OS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER086_SUBPOLAR_OS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 86                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, &
                                      0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.6, &
                                      0.9, 1.3, 1.3, 1.4, 1.4, 1.2, 1.1, 0.9, 0.7, &
                                      0.5, 0.3, 0.3, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = .7
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .3
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER086_SUBPOLAR_OS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER087_ROCKIES_OS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 87                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 0.8, 0.7, 0.7, 0.7, 0.7, 0.8, 0.9, 1.0, 1.1, &
                                      1.2, 1.3, 1.3, 1.3, 1.4, 1.5, 1.5, 1.6, 1.7, &
                                      1.7, 1.6, 1.5, 1.5, 1.4, 1.3, 1.3, 1.3, 1.3, &
                                      1.3, 1.3, 1.3, 1.3, 1.3, 1.2, 1.1, 1.0, 0.9  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = .3
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = .7
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER087_ROCKIES_OS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER088_TROP_AF_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 88                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 2.1, 2.0, 2.0, 2.0, 2.0, 2.0, 2.1, 2.1, 2.1, &
                                      2.2, 2.2, 2.3, 2.4, 2.5, 2.5, 2.4, 2.4, 2.4, &
                                      2.3, 2.3, 2.4, 2.4, 2.5, 2.6, 2.7, 2.8, 2.9, &
                                      2.9, 3.0, 2.9, 2.7, 2.6, 2.5, 2.4, 2.3, 2.2  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER088_TROP_AF_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER089_ARID_AF_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 89                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 1.3, 1.2, 1.2, 1.1, 1.1, 1.0, 1.0, 0.9, 0.9, &
                                      0.9, 0.9, 0.9, 1.0, 1.0, 0.8, 0.7, 0.5, 0.5, &
                                      0.5, 0.5, 0.5, 0.5, 0.5, 0.6, 0.8, 0.9, 0.9, &
                                      1.0, 1.0, 1.1, 1.2, 1.3, 1.4, 1.4, 1.5, 1.4  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER089_ARID_AF_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER090_MER_AF_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 90                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 1.9, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 1.9, &
                                      1.7, 1.6, 1.5, 1.5, 1.4, 1.4, 1.3, 1.3, 1.3, &
                                      1.2, 1.2, 1.2, 1.1, 1.1, 1.1, 1.0, 1.0, 1.0, &
                                      1.0, 1.0, 1.2, 1.3, 1.5, 1.6, 1.6, 1.7, 1.8  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER090_MER_AF_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER091_COAST_EQ_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 91                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 1.0, 1.0, 1.1, 1.1, 1.2, 1.3, 1.3, 1.4, 1.5, &
                                      1.6, 1.7, 1.8, 1.9, 2.0, 2.0, 1.9, 1.9, 1.8, &
                                      1.8, 1.7, 1.6, 1.6, 1.5, 1.4, 1.4, 1.3, 1.2, &
                                      1.2, 1.1, 1.1, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER091_COAST_EQ_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER092_DESERTIC_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 92                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, &
                                      1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, &
                                      1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, &
                                      1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER092_DESERTIC_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER093_NEW_ZEALAND_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 93                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 2.8, 2.8, 2.8, 2.7, 2.7, 2.7, 2.7, 2.7, 2.6, &
                                      2.6, 2.5, 2.4, 2.4, 2.3, 2.1, 2.0, 1.8, 1.7, &
                                      1.6, 1.5, 1.7, 1.9, 2.1, 2.2, 2.4, 2.5, 2.6, &
                                      2.7, 2.8, 2.9, 2.9, 3.0, 3.0, 2.9, 2.9, 2.9  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER093_NEW_ZEALAND_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER094_MONSOON_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 94                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 2.2, 2.0, 1.9, 1.9, 1.8, 1.8, 1.7, 1.7, 1.6, &
                                      1.6, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, &
                                      1.6, 1.6, 1.6, 1.7, 1.7, 2.0, 2.3, 2.6, 2.7, &
                                      2.8, 2.9, 2.9, 3.0, 3.0, 2.9, 2.7, 2.6, 2.4  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER094_MONSOON_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER095_VENEZUELIAN_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 95                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 2.6, 2.4, 2.3, 2.1, 2.0, 2.0, 2.1, 2.1, 2.1, &
                                      2.1, 2.1, 2.2, 2.3, 2.4, 2.4, 2.5, 2.5, 2.6, &
                                      2.6, 2.7, 2.8, 2.9, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 2.8  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER095_VENEZUELIAN_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER096_SUB_AMAZONIAN_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 96                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TROG) = (/ 2.8, 2.9, 2.9, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      2.9, 2.9, 2.9, 2.9, 2.9, 2.8, 2.8, 2.7, 2.6, &
                                      2.6, 2.5, 2.3, 2.1, 1.9, 1.8, 1.6, 1.5, 1.7, &
                                      1.8, 2.0, 2.1, 2.2, 2.3, 2.4, 2.5, 2.6, 2.7  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TROG) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TROG) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TROG) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER096_SUB_AMAZONIAN_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER097_PAMPA
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 97                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.2, 1.2, 1.3, 1.3, 1.4, 1.4, 1.4, 1.4, 1.4, &
                                      1.3, 1.3, 1.2, 1.1, 1.0, 0.9, 0.8, 0.7, 0.7, &
                                      0.7, 0.7, 0.8, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, &
                                      1.3, 1.4, 1.4, 1.5, 1.5, 1.4, 1.4, 1.3, 1.3  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER097_PAMPA
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER098_PATAGONIAN_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 98                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.4, &
                                      1.2, 1.1, 0.9, 0.8, 0.6, 0.5, 0.4, 0.3, 0.3, &
                                      0.3, 0.3, 0.4, 0.5, 0.6, 0.7, 0.7, 0.8, 0.9, &
                                      1.0, 1.1, 1.2, 1.4, 1.5, 1.5, 1.5, 1.5, 1.5  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER098_PATAGONIAN_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER099_CONTINENTAL_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 99                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.3, 0.3, 0.3, 0.4, 0.4, 0.5, 0.6, 0.7, 0.8, &
                                      1.0, 1.1, 1.3, 1.5, 1.7, 1.8, 1.9, 2.0, 1.9, &
                                      1.9, 1.8, 1.8, 1.7, 1.7, 1.7, 1.6, 1.6, 1.5, &
                                      1.5, 1.4, 1.3, 1.1, 1.0, 0.8, 0.6, 0.4, 0.4  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER099_CONTINENTAL_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER100_GRASS_TUNDRA
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 100                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.3, 0.3, 0.3, 0.3, 0.3, 0.4, 0.4, 0.5, 0.5, &
                                      0.6, 0.6, 0.8, 0.9, 1.1, 1.3, 1.5, 1.7, 1.8, &
                                      1.9, 2.0, 2.0, 2.0, 2.0, 1.9, 1.8, 1.7, 1.5, &
                                      1.2, 1.0, 0.9, 0.7, 0.6, 0.5, 0.5, 0.4, 0.4  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER100_GRASS_TUNDRA
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER101_EAST_ASIAN_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 101                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.3, 0.3, 0.3, 0.4, 0.4, 0.5, 0.5, 0.6, 0.7, &
                                      0.9, 1.0, 1.1, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, &
                                      1.9, 2.0, 2.0, 1.9, 1.9, 1.9, 1.8, 1.8, 1.6, &
                                      1.4, 1.2, 1.0, 0.8, 0.6, 0.5, 0.4, 0.3, 0.3  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER101_EAST_ASIAN_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER102_INDIAN_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 102                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.3, 1.3, 1.3, 1.3, 1.3, 1.3, 1.3, 1.3, 1.2, &
                                      1.0, 0.9, 0.9, 0.8, 0.8, 0.8, 0.7, 0.7, 0.7, &
                                      0.8, 0.8, 0.9, 1.0, 1.1, 1.2, 1.4, 1.5, 1.5, &
                                      1.5, 1.5, 1.4, 1.4, 1.3, 1.3, 1.3, 1.3, 1.3  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER102_INDIAN_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER103_ROCKIES_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 103                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.5, 0.5, 0.6, 0.7, 0.8, 0.9, 1.1, 1.2, 1.4, &
                                      1.7, 1.9, 2.0, 2.0, 2.1, 2.2, 2.3, 2.4, 2.4, &
                                      2.5, 2.5, 2.4, 2.4, 2.3, 2.2, 2.2, 2.1, 2.0, &
                                      1.9, 1.8, 1.6, 1.5, 1.3, 1.1, 0.8, 0.6, 0.6  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER103_ROCKIES_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER104_CHINESE_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 104                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.6, 1.5, 1.5, 1.6, 1.6, 1.7, 1.7, 1.8, 1.9, &
                                      1.9, 2.0, 2.1, 2.2, 2.3, 2.5, 2.7, 2.9, 2.9, &
                                      3.0, 3.0, 3.0, 2.9, 2.9, 2.9, 2.8, 2.8, 2.7, &
                                      2.6, 2.5, 2.4, 2.2, 2.1, 2.0, 1.8, 1.7, 1.6  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER104_CHINESE_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER105_NIL_VALLEY_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 105                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 1.5, 1.5, 1.4, 1.2, 1.1, 1.0, 1.0, 0.9, 0.8, &
                                      0.6, 0.5, 0.6, 0.6, 0.7, 0.8, 0.8, 0.9, 1.0, &
                                      1.2, 1.3, 1.4, 1.6, 1.7, 1.8, 1.9, 2.0, 1.9, &
                                      1.8, 1.7, 1.6, 1.5, 1.4, 1.4, 1.5, 1.5, 1.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 1.5, 1.5, 1.4, 1.2, 1.1, 1.0, 1.0, 0.9, 0.8, &
                                      0.6, 0.5, 0.6, 0.6, 0.7, 0.8, 0.8, 0.9, 1.0, &
                                      1.2, 1.3, 1.4, 1.6, 1.7, 1.8, 1.9, 2.0, 1.9, &
                                      1.8, 1.7, 1.6, 1.5, 1.4, 1.4, 1.5, 1.5, 1.5  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER105_NIL_VALLEY_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER106_TROP_SAHELIAN_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 106                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 1.2, 1.0, 1.0, 0.9, 0.9, 0.9, 0.9, 0.9, 0.8, &
                                      0.6, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, &
                                      0.5, 0.5, 0.7, 0.8, 1.0, 1.3, 1.7, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 1.9, 1.8, 1.7, 1.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 1.2, 1.0, 1.0, 0.9, 0.9, 0.9, 0.9, 0.9, 0.8, &
                                      0.6, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, &
                                      0.5, 0.5, 0.7, 0.8, 1.0, 1.3, 1.7, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 1.9, 1.8, 1.7, 1.5  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.9
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER106_TROP_SAHELIAN_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER107_TROP_AF_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 107                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 2.6, 2.8, 2.8, 2.9, 2.9, 2.9, 3.0, 3.0, 2.9, &
                                      2.7, 2.6, 2.5, 2.4, 2.3, 2.2, 2.1, 2.0, 1.8, &
                                      1.6, 1.4, 1.3, 1.3, 1.2, 1.1, 1.1, 1.0, 1.1, &
                                      1.1, 1.2, 1.4, 1.7, 1.9, 2.0, 2.2, 2.3, 2.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 2.6, 2.8, 2.8, 2.9, 2.9, 2.9, 3.0, 3.0, 2.9, &
                                      2.7, 2.6, 2.5, 2.4, 2.3, 2.2, 2.1, 2.0, 1.8, &
                                      1.6, 1.4, 1.3, 1.3, 1.2, 1.1, 1.1, 1.0, 1.1, &
                                      1.1, 1.2, 1.4, 1.7, 1.9, 2.0, 2.2, 2.3, 2.5  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER107_TROP_AF_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER108_COAST_AF_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 108                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 2.7, 2.9, 2.9, 3.0, 3.0, 3.0, 2.9, 2.9, 2.6, &
                                      2.3, 2.0, 1.9, 1.8, 1.7, 1.6, 1.6, 1.5, 1.4, &
                                      1.4, 1.3, 1.3, 1.2, 1.2, 1.1, 1.1, 1.0, 1.0, &
                                      1.0, 1.0, 1.2, 1.5, 1.7, 1.9, 2.0, 2.2, 2.4  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 2.7, 2.9, 2.9, 3.0, 3.0, 3.0, 2.9, 2.9, 2.6, &
                                      2.3, 2.0, 1.9, 1.8, 1.7, 1.6, 1.6, 1.5, 1.4, &
                                      1.4, 1.3, 1.3, 1.2, 1.2, 1.1, 1.1, 1.0, 1.0, &
                                      1.0, 1.0, 1.2, 1.5, 1.7, 1.9, 2.0, 2.2, 2.4  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.9
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER108_COAST_AF_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER109_SOUTH_AUSTRALIA_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 109                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, &
                                      1.0, 1.0, 1.2, 1.4, 1.6, 1.7, 1.8, 1.9, 2.1, &
                                      2.3, 2.5, 2.7, 2.9, 3.1, 3.2, 3.4, 3.5, 3.7, &
                                      3.8, 4.0, 3.6, 3.2, 2.8, 2.2, 1.6, 1.0, 1.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER109_SOUTH_AUSTRALIA_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER110_PANAMERICAN_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 110                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER110_PANAMERICAN_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER111_PARANA_PLAIN_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 111                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 3.9, 3.9, 3.9, 4.0, 4.0, 3.9, 3.8, 3.7, 3.6, &
                                      3.5, 3.4, 3.3, 3.1, 3.0, 2.7, 2.5, 2.2, 2.1, &
                                      2.1, 2.0, 2.0, 2.1, 2.1, 2.3, 2.6, 2.8, 3.1, &
                                      3.3, 3.6, 3.6, 3.7, 3.7, 3.7, 3.8, 3.8, 3.8  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 3.9, 3.9, 3.9, 4.0, 4.0, 3.9, 3.8, 3.7, 3.6, &
                                      3.5, 3.4, 3.3, 3.1, 3.0, 2.7, 2.5, 2.2, 2.1, &
                                      2.1, 2.0, 2.0, 2.1, 2.1, 2.3, 2.6, 2.8, 3.1, &
                                      3.3, 3.6, 3.6, 3.7, 3.7, 3.7, 3.8, 3.8, 3.8  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER111_PARANA_PLAIN_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER112_SUB_AMAZONIAN_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 112                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 3.5, 3.8, 3.8, 3.9, 3.9, 3.9, 4.0, 4.0, 3.9, &
                                      3.9, 3.8, 3.7, 3.6, 3.5, 3.4, 3.2, 3.1, 2.9, &
                                      2.8, 2.6, 2.3, 1.9, 1.6, 1.4, 1.2, 1.0, 1.4, &
                                      1.7, 2.1, 2.3, 2.4, 2.6, 2.7, 2.9, 3.0, 3.3  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER112_SUB_AMAZONIAN_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER113_TRANS_SIBERIAN_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 113                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.1, 0.1, 0.1, 0.2, 0.2, 0.4, 0.5, 0.7, 1.0, &
                                      1.2, 1.5, 2.0, 2.4, 2.9, 3.1, 3.3, 3.5, 3.7, &
                                      3.8, 4.0, 3.9, 3.9, 3.8, 3.7, 3.6, 3.5, 2.8, &
                                      2.2, 1.5, 1.2, 0.9, 0.6, 0.5, 0.3, 0.2, 0.2  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER113_TRANS_SIBERIAN_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER114_MANDCHOURIAN_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 114                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.1, 0.1, 0.1, 0.2, 0.2, 0.4, 0.5, 0.7, 1.0, &
                                      1.2, 1.5, 2.0, 2.4, 2.9, 3.1, 3.3, 3.5, 3.7, &
                                      3.8, 4.0, 3.9, 3.9, 3.8, 3.7, 3.6, 3.5, 2.8, &
                                      2.2, 1.5, 1.2, 0.9, 0.6, 0.5, 0.3, 0.2, 0.2  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 0.1, 0.1, 0.1, 0.2, 0.2, 0.4, 0.5, 0.7, 1.0, &
                                      1.2, 1.5, 2.0, 2.4, 2.9, 3.1, 3.3, 3.5, 3.7, &
                                      3.8, 4.0, 3.9, 3.9, 3.8, 3.7, 3.6, 3.5, 2.8, &
                                      2.2, 1.5, 1.2, 0.9, 0.6, 0.5, 0.3, 0.2, 0.2  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.9
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER114_MANDCHOURIAN_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER115_CHINESE_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 115                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.1, 0.1, 0.1, 0.1, 0.1, 0.3, 0.6, 0.8, 0.9, &
                                      1.1, 1.2, 1.6, 2.1, 2.5, 2.7, 2.8, 3.0, 3.0, &
                                      3.0, 3.0, 2.9, 2.7, 2.6, 2.5, 2.4, 2.3, 2.1, &
                                      1.8, 1.6, 1.3, 1.0, 0.7, 0.5, 0.3, 0.1, 0.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 0.1, 0.1, 0.1, 0.1, 0.1, 0.3, 0.6, 0.8, 0.9, &
                                      1.1, 1.2, 1.6, 2.1, 2.5, 2.7, 2.8, 3.0, 3.0, &
                                      3.0, 3.0, 2.9, 2.7, 2.6, 2.5, 2.4, 2.3, 2.1, &
                                      1.8, 1.6, 1.3, 1.0, 0.7, 0.5, 0.3, 0.1, 0.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.7
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.3
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER115_CHINESE_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER116_COLD_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 116                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.1, 0.1, 0.1, 0.2, 0.2, 0.3, 0.5, 0.6, 0.8, &
                                      0.9, 1.1, 1.5, 2.0, 2.4, 2.8, 3.1, 3.5, 3.7, &
                                      3.8, 4.0, 3.9, 3.8, 3.7, 3.4, 3.2, 2.9, 2.6, &
                                      2.3, 2.0, 1.5, 1.1, 0.6, 0.5, 0.3, 0.2, 0.2  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 0.1, 0.1, 0.1, 0.2, 0.2, 0.3, 0.5, 0.6, 0.8, &
                                      0.9, 1.1, 1.5, 2.0, 2.4, 2.8, 3.1, 3.5, 3.7, &
                                      3.8, 4.0, 3.9, 3.8, 3.7, 3.4, 3.2, 2.9, 2.6, &
                                      2.3, 2.0, 1.5, 1.1, 0.6, 0.5, 0.3, 0.2, 0.2  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.9
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER116_COLD_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER117_SUB_HIMALAYAN_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 117                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 2.4, 2.5, 2.5, 2.4, 2.4, 2.4, 2.3, 2.3, 2.1, &
                                      1.9, 1.7, 1.5, 1.2, 1.0, 1.0, 1.0, 1.0, 1.2, &
                                      1.3, 1.5, 1.7, 1.9, 2.1, 2.4, 2.7, 3.0, 2.8, &
                                      2.5, 2.3, 2.2, 2.1, 2.0, 2.1, 2.1, 2.2, 2.3  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 2.4, 2.5, 2.5, 2.4, 2.4, 2.4, 2.3, 2.3, 2.1, &
                                      1.9, 1.7, 1.5, 1.2, 1.0, 1.0, 1.0, 1.0, 1.2, &
                                      1.3, 1.5, 1.7, 1.9, 2.1, 2.4, 2.7, 3.0, 2.8, &
                                      2.5, 2.3, 2.2, 2.1, 2.0, 2.1, 2.1, 2.2, 2.3  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.8
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.2
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER117_SUB_HIMALAYAN_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER118_GREAT_PLAINS_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 118                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.2, 0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.4, 0.8, &
                                      1.1, 1.5, 1.8, 2.2, 2.5, 2.7, 3.0, 3.2, 3.5, &
                                      3.7, 4.0, 3.9, 3.9, 3.8, 3.7, 3.6, 3.5, 3.1, &
                                      2.8, 2.4, 1.9, 1.3, 0.8, 0.7, 0.5, 0.4, 0.3  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 0.2, 0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.4, 0.8, &
                                      1.1, 1.5, 1.8, 2.2, 2.5, 2.7, 3.0, 3.2, 3.5, &
                                      3.7, 4.0, 3.9, 3.9, 3.8, 3.7, 3.6, 3.5, 3.1, &
                                      2.8, 2.4, 1.9, 1.3, 0.8, 0.7, 0.5, 0.4, 0.3  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.3
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.7
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER118_GREAT_PLAINS_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER119_SOUTH_US_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 119                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.6, 0.5, 0.6, 0.6, 0.7, 0.9, 1.0, 1.2, 1.3, &
                                      1.3, 1.4, 2.1, 2.7, 3.4, 3.5, 3.5, 3.6, 3.7, &
                                      3.9, 4.0, 3.8, 3.5, 3.3, 3.1, 3.0, 2.8, 2.6, &
                                      2.3, 2.1, 1.9, 1.6, 1.4, 1.2, 1.1, 0.9, 0.8  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 0.6, 0.5, 0.6, 0.6, 0.7, 0.9, 1.0, 1.2, 1.3, &
                                      1.3, 1.4, 2.1, 2.7, 3.4, 3.5, 3.5, 3.6, 3.7, &
                                      3.9, 4.0, 3.8, 3.5, 3.3, 3.1, 3.0, 2.8, 2.6, &
                                      2.3, 2.1, 1.9, 1.6, 1.4, 1.2, 1.1, 0.9, 0.8  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.8
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.2
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER119_SOUTH_US_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER120_CALIFORNIAN_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 120                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, &
                                      0.2, 0.2, 0.3, 0.4, 0.5, 1.2, 1.8, 2.5, 3.0, &
                                      3.5, 4.0, 4.0, 4.0, 4.0, 2.8, 1.7, 0.5, 0.4, &
                                      0.3, 0.2, 0.2, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER120_CALIFORNIAN_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER121_MAGHREBIAN_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 121                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 1.7, 1.9, 2.0, 2.1, 2.2, 2.4, 2.5, 2.7, 2.8, &
                                      2.9, 3.0, 2.9, 2.7, 2.6, 2.2, 1.9, 1.5, 1.2, &
                                      0.9, 0.6, 0.6, 0.5, 0.5, 0.4, 0.4, 0.3, 0.3, &
                                      0.3, 0.3, 0.5, 0.8, 1.0, 1.1, 1.2, 1.3, 1.5  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER121_MAGHREBIAN_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER122_SOUTH_AFRICA_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 122                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.1, 0.1, 0.1, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, &
                                      0.3, 0.3, 0.6, 0.9, 1.2, 1.5, 1.9, 2.2, 2.6, &
                                      3.1, 3.5, 3.6, 3.7, 3.8, 3.9, 3.9, 4.0, 3.5, &
                                      2.9, 2.4, 2.0, 1.6, 1.2, 0.9, 0.5, 0.2, 0.2  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER122_SOUTH_AFRICA_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER123_SPARSE_TUNDRA
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 123                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.0, 1.0, 0.8, 0.7, 0.5, 0.5, 0.5, 0.5, 0.5, &
                                      0.5, 0.5, 0.7, 0.8, 1.0, 1.0, 1.0, 1.0, 1.2, &
                                      1.3, 1.5, 1.7, 1.8, 2.0, 1.8, 1.7, 1.5, 1.3, &
                                      1.2, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 0.1
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 0.9
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER123_SPARSE_TUNDRA
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER124_WARM_WETLANDS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 124                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   .8
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) =  .2
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_EVER) = (/ 2.2, 2.2, 2.2, 2.2, 2.2, 2.1, 2.1, 2.0, 2.0, &
                                      2.0, 2.0, 2.1, 2.3, 2.4, 2.3, 2.3, 2.2, 2.1, &
                                      2.1, 2.0, 2.1, 2.2, 2.3, 2.4, 2.6, 2.7, 2.8, &
                                      2.9, 3.0, 2.9, 2.9, 2.8, 2.6, 2.5, 2.3, 2.3  /) 
!
  XDATA_LAI (ICOVER,:,NVT_PARK) = (/ 2.2, 2.2, 2.2, 2.2, 2.2, 2.1, 2.1, 2.0, 2.0, &
                                      2.0, 2.0, 2.1, 2.3, 2.4, 2.3, 2.3, 2.2, 2.1, &
                                      2.1, 2.0, 2.1, 2.2, 2.3, 2.4, 2.6, 2.7, 2.8, &
                                      2.9, 3.0, 2.9, 2.9, 2.8, 2.6, 2.5, 2.3, 2.3  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_EVER) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_PARK) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_EVER) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_EVER) = 5.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_EVER) = 5.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_PARK) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_PARK) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER124_WARM_WETLANDS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER125_POLAR_WETLANDS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 125                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   .8
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) =   .2
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, &
                                      0.1, 0.1, 0.3, 0.6, 0.8, 1.2, 1.7, 2.1, 2.4, &
                                      2.7, 3.0, 2.9, 2.9, 2.8, 2.5, 2.2, 1.9, 1.6, &
                                      1.3, 1.0, 0.8, 0.5, 0.3, 0.3, 0.2, 0.2, 0.2  /) 
!
  XDATA_LAI (ICOVER,:,NVT_PARK) = (/ 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, &
                                      0.1, 0.1, 0.3, 0.6, 0.8, 1.2, 1.7, 2.1, 2.4, &
                                      2.7, 3.0, 2.9, 2.9, 2.8, 2.5, 2.2, 1.9, 1.6, &
                                      1.3, 1.0, 0.8, 0.5, 0.3, 0.3, 0.2, 0.2, 0.2  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 0.2
  XDATA_VEGTYPE(ICOVER,NVT_PARK) = 0.8
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_PARK) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_PARK) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER125_POLAR_WETLANDS
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER151_URBAN
!     #########################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 151                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.0, 1.0, 1.1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, &
                                      1.7, 1.8, 1.9, 1.9, 2.0, 2.0, 1.9, 1.9, 1.9, &
                                      1.8, 1.8, 1.8, 1.8, 1.8, 1.8, 1.8, 1.8, 1.8, &
                                      1.7, 1.7, 1.6, 1.4, 1.3, 1.2, 1.2, 1.1, 1.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_PARK) = (/ 1.0, 1.0, 1.1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, &
                                      1.7, 1.8, 1.9, 1.9, 2.0, 2.0, 1.9, 1.9, 1.9, &
                                      1.8, 1.8, 1.8, 1.8, 1.8, 1.8, 1.8, 1.8, 1.8, &
                                      1.7, 1.7, 1.6, 1.4, 1.3, 1.2, 1.2, 1.1, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_PARK) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 5.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_PARK) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_PARK) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    3.1    z0 for artificial surfaces
!            --------------------------
!
  XDATA_Z0_TOWN(ICOVER) =  3.
!
!-------------------------------------------------------------------------------
!
!*    3.2    albedo for artificial surfaces
!            ------------------------------
!
!Oke 81
!
  XDATA_ALB_ROOF(ICOVER) = 0.15
!
  XDATA_ALB_ROAD(ICOVER) = 0.08
!
  XDATA_ALB_WALL(ICOVER) = 0.25
!
!-------------------------------------------------------------------------------
!
!*    3.4    emissivity for artificial surfaces
!            ----------------------------------
!
  XDATA_EMIS_ROOF(ICOVER) = 0.90
!
  XDATA_EMIS_ROAD(ICOVER) = 0.94
!
  XDATA_EMIS_WALL(ICOVER) = 0.85
!
!-------------------------------------------------------------------------------
!
!*    3.5    heat capacity for artificial surfaces
!            -------------------------------------
!
!* roof
!
!* layer 1
  XDATA_HC_ROOF(ICOVER,1) = 1.E6 * 2.11 ! Oke 87   Dense Concrete
!* layer 2
  XDATA_HC_ROOF(ICOVER,2) = 1.E6 * 0.28 ! Oke 87   Aerated Concrete
!* layer 3
  XDATA_HC_ROOF(ICOVER,3) = 1.E6 * 0.29 ! Oke 87   Insulation
!
!
!* road
!
!* layer 1
  XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.94 ! Mills 93  Asphalt
! XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_ROAD(ICOVER,2) = 1.E6 * 1.28 ! Mills 93  Dry soil
!* layer 3
  XDATA_HC_ROAD(ICOVER,3) = 1.E6 * 1.28 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_HC_WALL(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_WALL(ICOVER,2) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 3
  XDATA_HC_WALL(ICOVER,3) = 1.E6 * 0.29 ! 0ke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.6    thermal conductivity for artificial surfaces
!            --------------------------------------------
!
!* roof
!
!* layer 1
  XDATA_TC_ROOF(ICOVER,1) = 1.51   ! Oke 87    Dense Concrete
!* layer 2
  XDATA_TC_ROOF(ICOVER,2) = 0.08   ! Oke 87    Aerated Concrete
!* layer 3
  XDATA_TC_ROOF(ICOVER,3) = 0.05  ! Oke 87    Insulation
!
!
!* road
!
!* layer 1
  XDATA_TC_ROAD(ICOVER,1) = 0.7454 ! Mills 93  Asphalt
! XDATA_TC_ROAD(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_ROAD(ICOVER,2) = 0.2513 ! Mills 93  Dry soil
!* layer 3
  XDATA_TC_ROAD(ICOVER,3) = 0.2513 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_TC_WALL(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_WALL(ICOVER,2) = 0.9338 ! Mills 93  Concrete
!* layer 3
  XDATA_TC_WALL(ICOVER,3) = 0.05   ! Oke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!
!*    3.7    depth for artificial surfaces layers
!            ------------------------------------
!
!* roof
!
!* layer 1
  XDATA_D_ROOF(ICOVER,1) = 0.05  !           Dense Concrete
!* layer 2
  XDATA_D_ROOF(ICOVER,2) = 0.4   !           Aerated Concrete
!* layer 3
  XDATA_D_ROOF(ICOVER,3) = 0.1   !           Insulation
!
!
!* road
!
!* layer 1
  XDATA_D_ROAD(ICOVER,1) = 0.05  ! Mills 93  Asphalt
! XDATA_D_ROAD(ICOVER,1) = 0.025 ! Mills 93  Concrete
!* layer 2
  XDATA_D_ROAD(ICOVER,2) = 0.1   ! Mills 93  Dry soil
!* layer 3
  XDATA_D_ROAD(ICOVER,3) = 1.    !           Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_D_WALL(ICOVER,1) = 0.02  !           Concrete
!* layer 2
  XDATA_D_WALL(ICOVER,2) = 0.125 ! Mills 93  Concrete
!* layer 3
  XDATA_D_WALL(ICOVER,3) = 0.05  !           Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.8    building height
!            ---------------
!
  XDATA_BLD_HEIGHT(ICOVER) =  30.
!
!-------------------------------------------------------------------------------
!
!*    3.9    building shape
!            --------------
!
  XDATA_WALL_O_HOR(ICOVER) = 0.9
!
!-------------------------------------------------------------------------------
!
!*    3.1   building fraction
!            -----------------
!
  XDATA_BLD(ICOVER) =  0.45
!
!-------------------------------------------------------------------------------
!
!*    3.1   canyon shape
!            ------------
!
  XDATA_CAN_HW_RATIO(ICOVER) = 0.5 * XDATA_WALL_O_HOR(ICOVER) / (1.-XDATA_BLD (ICOVER))
!
!-------------------------------------------------------------------------------
!
!*    3.12  garden fraction
!           ---------------
!
  XDATA_GARDEN(ICOVER) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    3.1   anthropogenic fluxes
!            --------------------
!
  XDATA_H_TRAFFIC  (ICOVER) = 20.
!
  XDATA_LE_TRAFFIC (ICOVER) = 0.
!
  XDATA_H_INDUSTRY (ICOVER) = 10.
!
  XDATA_LE_INDUSTRY(ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER151_URBAN
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER152_WARM_SUBURBAN
!     #########################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 152                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.5, 1.5, 1.6, 1.6, 1.7, 1.7, 1.8, 1.8, 1.8, &
                                      1.9, 1.9, 1.9, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 1.9, 1.9, 1.9, 1.8, 1.8, 1.8, &
                                      1.7, 1.7, 1.6, 1.6, 1.5, 1.5, 1.5, 1.5, 1.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_PARK) = (/ 1.5, 1.5, 1.6, 1.6, 1.7, 1.7, 1.8, 1.8, 1.8, &
                                      1.9, 1.9, 1.9, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 1.9, 1.9, 1.9, 1.8, 1.8, 1.8, &
                                      1.7, 1.7, 1.6, 1.6, 1.5, 1.5, 1.5, 1.5, 1.5  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_PARK) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 5.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_PARK) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_PARK) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    3.1    z0 for artificial surfaces
!            --------------------------
!
  XDATA_Z0_TOWN(ICOVER) =  1.
!
!-------------------------------------------------------------------------------
!
!*    3.2    albedo for artificial surfaces
!            ------------------------------
!
!Oke 81
!
  XDATA_ALB_ROOF(ICOVER) = 0.15
!
  XDATA_ALB_ROAD(ICOVER) = 0.08
!
  XDATA_ALB_WALL(ICOVER) = 0.25
!
!-------------------------------------------------------------------------------
!
!*    3.4    emissivity for artificial surfaces
!            ----------------------------------
!
  XDATA_EMIS_ROOF(ICOVER) = 0.90
!
  XDATA_EMIS_ROAD(ICOVER) = 0.94
!
  XDATA_EMIS_WALL(ICOVER) = 0.85
!
!-------------------------------------------------------------------------------
!
!*    3.5    heat capacity for artificial surfaces
!            -------------------------------------
!
!* roof
!
!* layer 1
  XDATA_HC_ROOF(ICOVER,1) = 1.E6 * 2.11 ! Oke 87   Dense Concrete
!* layer 2
  XDATA_HC_ROOF(ICOVER,2) = 1.E6 * 0.28 ! Oke 87   Aerated Concrete
!* layer 3
  XDATA_HC_ROOF(ICOVER,3) = 1.E6 * 0.29 ! Oke 87   Insulation
!
!
!* road
!
!* layer 1
  XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.94 ! Mills 93  Asphalt
! XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_ROAD(ICOVER,2) = 1.E6 * 1.28 ! Mills 93  Dry soil
!* layer 3
  XDATA_HC_ROAD(ICOVER,3) = 1.E6 * 1.28 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_HC_WALL(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_WALL(ICOVER,2) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 3
  XDATA_HC_WALL(ICOVER,3) = 1.E6 * 0.29 ! 0ke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.6    thermal conductivity for artificial surfaces
!            --------------------------------------------
!
!* roof
!
!* layer 1
  XDATA_TC_ROOF(ICOVER,1) = 1.51   ! Oke 87    Dense Concrete
!* layer 2
  XDATA_TC_ROOF(ICOVER,2) = 0.08   ! Oke 87    Aerated Concrete
!* layer 3
  XDATA_TC_ROOF(ICOVER,3) = 0.05  ! Oke 87    Insulation
!
!
!* road
!
!* layer 1
  XDATA_TC_ROAD(ICOVER,1) = 0.7454 ! Mills 93  Asphalt
! XDATA_TC_ROAD(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_ROAD(ICOVER,2) = 0.2513 ! Mills 93  Dry soil
!* layer 3
  XDATA_TC_ROAD(ICOVER,3) = 0.2513 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_TC_WALL(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_WALL(ICOVER,2) = 0.9338 ! Mills 93  Concrete
!* layer 3
  XDATA_TC_WALL(ICOVER,3) = 0.05   ! Oke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!
!*    3.7    depth for artificial surfaces layers
!            ------------------------------------
!
!* roof
!
!* layer 1
  XDATA_D_ROOF(ICOVER,1) = 0.05  !           Dense Concrete
!* layer 2
  XDATA_D_ROOF(ICOVER,2) = 0.4   !           Aerated Concrete
!* layer 3
  XDATA_D_ROOF(ICOVER,3) = 0.1   !           Insulation
!
!
!* road
!
!* layer 1
  XDATA_D_ROAD(ICOVER,1) = 0.05  ! Mills 93  Asphalt
! XDATA_D_ROAD(ICOVER,1) = 0.025 ! Mills 93  Concrete
!* layer 2
  XDATA_D_ROAD(ICOVER,2) = 0.1   ! Mills 93  Dry soil
!* layer 3
  XDATA_D_ROAD(ICOVER,3) = 1.    !           Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_D_WALL(ICOVER,1) = 0.02  !           Concrete
!* layer 2
  XDATA_D_WALL(ICOVER,2) = 0.125 ! Mills 93  Concrete
!* layer 3
  XDATA_D_WALL(ICOVER,3) = 0.05  !           Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.8    building height
!            ---------------
!
  XDATA_BLD_HEIGHT(ICOVER) =  10.
!
!-------------------------------------------------------------------------------
!
!*    3.9    building shape
!            --------------
!
  XDATA_WALL_O_HOR(ICOVER) = 0.3
!
!-------------------------------------------------------------------------------
!
!*    3.1   building fraction
!            -----------------
!
  XDATA_BLD(ICOVER) =  0.3
!
!-------------------------------------------------------------------------------
!
!*    3.1   canyon shape
!            ------------
!
  XDATA_CAN_HW_RATIO(ICOVER) = 0.5 * XDATA_WALL_O_HOR(ICOVER) / (1.-XDATA_BLD (ICOVER))
!
!-------------------------------------------------------------------------------

!*    3.12  garden fraction
!           ---------------
!
  XDATA_GARDEN(ICOVER) = 0.4
!
!-------------------------------------------------------------------------------
!
!*    3.1   anthropogenic fluxes
!            --------------------
!
  XDATA_H_TRAFFIC  (ICOVER) = 10.
!
  XDATA_LE_TRAFFIC (ICOVER) = 0.
!
  XDATA_H_INDUSTRY (ICOVER) = 5.
!
  XDATA_LE_INDUSTRY(ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER152_WARM_SUBURBAN
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER153_TEMPERATE_SUBURBAN
!     #########################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 153                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.0, 1.0, 1.1, 1.1, 1.2, 1.3, 1.3, 1.4, 1.5, &
                                      1.5, 1.6, 1.7, 1.9, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      1.9, 1.9, 1.9, 1.9, 1.9, 1.9, 1.8, 1.8, 1.7, &
                                      1.7, 1.6, 1.5, 1.4, 1.3, 1.2, 1.2, 1.1, 1.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_PARK) = (/ 1.1, 1.0, 1.1, 1.3, 1.4, 1.5, 1.7, 1.8, 1.9, &
                                      1.9, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 1.9, 1.9, 1.8, 1.6, 1.4, 1.2, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_PARK) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 5.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_PARK) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_PARK) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    3.1    z0 for artificial surfaces
!            --------------------------
!
  XDATA_Z0_TOWN(ICOVER) =  1.
!
!-------------------------------------------------------------------------------
!
!*    3.2    albedo for artificial surfaces
!            ------------------------------
!
!Oke 81
!
  XDATA_ALB_ROOF(ICOVER) = 0.15
!
  XDATA_ALB_ROAD(ICOVER) = 0.08
!
  XDATA_ALB_WALL(ICOVER) = 0.25
!
!-------------------------------------------------------------------------------
!
!*    3.4    emissivity for artificial surfaces
!            ----------------------------------
!
  XDATA_EMIS_ROOF(ICOVER) = 0.90
!
  XDATA_EMIS_ROAD(ICOVER) = 0.94
!
  XDATA_EMIS_WALL(ICOVER) = 0.85
!
!-------------------------------------------------------------------------------
!
!*    3.5    heat capacity for artificial surfaces
!            -------------------------------------
!
!* roof
!
!* layer 1
  XDATA_HC_ROOF(ICOVER,1) = 1.E6 * 2.11 ! Oke 87   Dense Concrete
!* layer 2
  XDATA_HC_ROOF(ICOVER,2) = 1.E6 * 0.28 ! Oke 87   Aerated Concrete
!* layer 3
  XDATA_HC_ROOF(ICOVER,3) = 1.E6 * 0.29 ! Oke 87   Insulation
!
!
!* road
!
!* layer 1
  XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.94 ! Mills 93  Asphalt
! XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_ROAD(ICOVER,2) = 1.E6 * 1.28 ! Mills 93  Dry soil
!* layer 3
  XDATA_HC_ROAD(ICOVER,3) = 1.E6 * 1.28 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_HC_WALL(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_WALL(ICOVER,2) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 3
  XDATA_HC_WALL(ICOVER,3) = 1.E6 * 0.29 ! 0ke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.6    thermal conductivity for artificial surfaces
!            --------------------------------------------
!
!* roof
!
!* layer 1
  XDATA_TC_ROOF(ICOVER,1) = 1.51   ! Oke 87    Dense Concrete
!* layer 2
  XDATA_TC_ROOF(ICOVER,2) = 0.08   ! Oke 87    Aerated Concrete
!* layer 3
  XDATA_TC_ROOF(ICOVER,3) = 0.05  ! Oke 87    Insulation
!
!
!* road
!
!* layer 1
  XDATA_TC_ROAD(ICOVER,1) = 0.7454 ! Mills 93  Asphalt
! XDATA_TC_ROAD(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_ROAD(ICOVER,2) = 0.2513 ! Mills 93  Dry soil
!* layer 3
  XDATA_TC_ROAD(ICOVER,3) = 0.2513 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_TC_WALL(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_WALL(ICOVER,2) = 0.9338 ! Mills 93  Concrete
!* layer 3
  XDATA_TC_WALL(ICOVER,3) = 0.05   ! Oke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!
!*    3.7    depth for artificial surfaces layers
!            ------------------------------------
!
!* roof
!
!* layer 1
  XDATA_D_ROOF(ICOVER,1) = 0.05  !           Dense Concrete
!* layer 2
  XDATA_D_ROOF(ICOVER,2) = 0.4   !           Aerated Concrete
!* layer 3
  XDATA_D_ROOF(ICOVER,3) = 0.1   !           Insulation
!
!
!* road
!
!* layer 1
  XDATA_D_ROAD(ICOVER,1) = 0.05  ! Mills 93  Asphalt
! XDATA_D_ROAD(ICOVER,1) = 0.025 ! Mills 93  Concrete
!* layer 2
  XDATA_D_ROAD(ICOVER,2) = 0.1   ! Mills 93  Dry soil
!* layer 3
  XDATA_D_ROAD(ICOVER,3) = 1.    !           Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_D_WALL(ICOVER,1) = 0.02  !           Concrete
!* layer 2
  XDATA_D_WALL(ICOVER,2) = 0.125 ! Mills 93  Concrete
!* layer 3
  XDATA_D_WALL(ICOVER,3) = 0.05  !           Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.8    building height
!            ---------------
!
  XDATA_BLD_HEIGHT(ICOVER) =  10.
!
!-------------------------------------------------------------------------------
!
!*    3.9    building shape
!            --------------
!
  XDATA_WALL_O_HOR(ICOVER) = 0.3
!
!-------------------------------------------------------------------------------
!
!*    3.1   building fraction
!            -----------------
!
  XDATA_BLD(ICOVER) =  0.3
!
!-------------------------------------------------------------------------------
!
!*    3.1   canyon shape
!            ------------
!
  XDATA_CAN_HW_RATIO(ICOVER) = 0.5 * XDATA_WALL_O_HOR(ICOVER) / (1.-XDATA_BLD (ICOVER))
!
!-------------------------------------------------------------------------------
!
!*    3.12  garden fraction
!           ---------------
!
  XDATA_GARDEN(ICOVER) = 0.4
!
!-------------------------------------------------------------------------------
!
!*    3.1   anthropogenic fluxes
!            --------------------
!
  XDATA_H_TRAFFIC  (ICOVER) = 10.
!
  XDATA_LE_TRAFFIC (ICOVER) = 0.
!
  XDATA_H_INDUSTRY (ICOVER) = 5.
!
  XDATA_LE_INDUSTRY(ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER153_TEMPERATE_SUBURBAN
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER154_COLD_SUBURBAN
!     #########################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 154                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 0.5, 0.5, 0.5, 0.6, 0.6, 0.7, 0.7, 0.8, 0.9, &
                                      0.9, 1.0, 1.2, 1.5, 1.7, 1.8, 1.9, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 1.9, 1.9, 1.8, 1.7, 1.6, 1.5, &
                                      1.4, 1.3, 1.1, 1.0, 0.8, 0.7, 0.6, 0.5, 0.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_PARK) = (/ 0.5, 0.5, 0.5, 0.6, 0.6, 0.7, 0.7, 0.8, 0.9, &
                                      0.9, 1.0, 1.2, 1.5, 1.7, 1.8, 1.9, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 1.9, 1.9, 1.8, 1.7, 1.6, 1.5, &
                                      1.4, 1.3, 1.1, 1.0, 0.8, 0.7, 0.6, 0.5, 0.5  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_PARK) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 5.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_PARK) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_PARK) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    3.1    z0 for artificial surfaces
!            --------------------------
!
  XDATA_Z0_TOWN(ICOVER) =  1.
!
!-------------------------------------------------------------------------------
!
!*    3.2    albedo for artificial surfaces
!            ------------------------------
!
!Oke 81
!
  XDATA_ALB_ROOF(ICOVER) = 0.15
!
  XDATA_ALB_ROAD(ICOVER) = 0.08
!
  XDATA_ALB_WALL(ICOVER) = 0.25
!
!-------------------------------------------------------------------------------
!
!*    3.4    emissivity for artificial surfaces
!            ----------------------------------
!
  XDATA_EMIS_ROOF(ICOVER) = 0.90
!
  XDATA_EMIS_ROAD(ICOVER) = 0.94
!
  XDATA_EMIS_WALL(ICOVER) = 0.85
!
!-------------------------------------------------------------------------------
!
!*    3.5    heat capacity for artificial surfaces
!            -------------------------------------
!
!* roof
!
!* layer 1
  XDATA_HC_ROOF(ICOVER,1) = 1.E6 * 2.11 ! Oke 87   Dense Concrete
!* layer 2
  XDATA_HC_ROOF(ICOVER,2) = 1.E6 * 0.28 ! Oke 87   Aerated Concrete
!* layer 3
  XDATA_HC_ROOF(ICOVER,3) = 1.E6 * 0.29 ! Oke 87   Insulation
!
!
!* road
!
!* layer 1
  XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.94 ! Mills 93  Asphalt
! XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_ROAD(ICOVER,2) = 1.E6 * 1.28 ! Mills 93  Dry soil
!* layer 3
  XDATA_HC_ROAD(ICOVER,3) = 1.E6 * 1.28 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_HC_WALL(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_WALL(ICOVER,2) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 3
  XDATA_HC_WALL(ICOVER,3) = 1.E6 * 0.29 ! 0ke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.6    thermal conductivity for artificial surfaces
!            --------------------------------------------
!
!* roof
!
!* layer 1
  XDATA_TC_ROOF(ICOVER,1) = 1.51   ! Oke 87    Dense Concrete
!* layer 2
  XDATA_TC_ROOF(ICOVER,2) = 0.08   ! Oke 87    Aerated Concrete
!* layer 3
  XDATA_TC_ROOF(ICOVER,3) = 0.05  ! Oke 87    Insulation
!
!
!* road
!
!* layer 1
  XDATA_TC_ROAD(ICOVER,1) = 0.7454 ! Mills 93  Asphalt
! XDATA_TC_ROAD(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_ROAD(ICOVER,2) = 0.2513 ! Mills 93  Dry soil
!* layer 3
  XDATA_TC_ROAD(ICOVER,3) = 0.2513 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_TC_WALL(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_WALL(ICOVER,2) = 0.9338 ! Mills 93  Concrete
!* layer 3
  XDATA_TC_WALL(ICOVER,3) = 0.05   ! Oke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!
!*    3.7    depth for artificial surfaces layers
!            ------------------------------------
!
!* roof
!
!* layer 1
  XDATA_D_ROOF(ICOVER,1) = 0.05  !           Dense Concrete
!* layer 2
  XDATA_D_ROOF(ICOVER,2) = 0.4   !           Aerated Concrete
!* layer 3
  XDATA_D_ROOF(ICOVER,3) = 0.10  !           Insulation
!
!
!* road
!
!* layer 1
  XDATA_D_ROAD(ICOVER,1) = 0.05  ! Mills 93  Asphalt
! XDATA_D_ROAD(ICOVER,1) = 0.025 ! Mills 93  Concrete
!* layer 2
  XDATA_D_ROAD(ICOVER,2) = 0.1   ! Mills 93  Dry soil
!* layer 3
  XDATA_D_ROAD(ICOVER,3) = 1.    !           Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_D_WALL(ICOVER,1) = 0.02  !           Concrete
!* layer 2
  XDATA_D_WALL(ICOVER,2) = 0.125 ! Mills 93  Concrete
!* layer 3
  XDATA_D_WALL(ICOVER,3) = 0.05  !           Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.8    building height
!            ---------------
!
  XDATA_BLD_HEIGHT(ICOVER) =  10.
!
!-------------------------------------------------------------------------------
!
!*    3.9    building shape
!            --------------
!
  XDATA_WALL_O_HOR(ICOVER) = 0.3
!
!-------------------------------------------------------------------------------
!
!*    3.1   building fraction
!            -----------------
!
  XDATA_BLD(ICOVER) =  0.3
!
!-------------------------------------------------------------------------------
!
!*    3.1   canyon shape
!            ------------
!
  XDATA_CAN_HW_RATIO(ICOVER) = 0.5 * XDATA_WALL_O_HOR(ICOVER) / (1.-XDATA_BLD (ICOVER))
!
!-------------------------------------------------------------------------------
!
!*    3.12  garden fraction
!           ---------------
!
  XDATA_GARDEN(ICOVER) = 0.4
!
!-------------------------------------------------------------------------------
!
!*    3.1   anthropogenic fluxes
!            --------------------
!
  XDATA_H_TRAFFIC  (ICOVER) = 10.
!
  XDATA_LE_TRAFFIC (ICOVER) = 0.
!
  XDATA_H_INDUSTRY (ICOVER) = 5.
!
  XDATA_LE_INDUSTRY(ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER154_COLD_SUBURBAN
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER155_INDUSTRIES
!     #########################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 155                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    3.1    z0 for artificial surfaces
!            --------------------------
!
  XDATA_Z0_TOWN(ICOVER) =  2.
!
!-------------------------------------------------------------------------------
!
!*    3.2    albedo for artificial surfaces
!            ------------------------------
!
!Oke 81
!
  XDATA_ALB_ROOF(ICOVER) = 0.15
!
  XDATA_ALB_ROAD(ICOVER) = 0.08
!
  XDATA_ALB_WALL(ICOVER) = 0.25
!
!-------------------------------------------------------------------------------
!
!*    3.4    emissivity for artificial surfaces
!            ----------------------------------
!
  XDATA_EMIS_ROOF(ICOVER) = 0.90
!
  XDATA_EMIS_ROAD(ICOVER) = 0.94
!
  XDATA_EMIS_WALL(ICOVER) = 0.85
!
!-------------------------------------------------------------------------------
!
!*    3.5    heat capacity for artificial surfaces
!            -------------------------------------
!
!* roof
!
!* layer 1
  XDATA_HC_ROOF(ICOVER,1) = 1.E6 * 2.11 ! Oke 87   Dense Concrete
!* layer 2
  XDATA_HC_ROOF(ICOVER,2) = 1.E6 * 0.28 ! Oke 87   Aerated Concrete
!* layer 3
  XDATA_HC_ROOF(ICOVER,3) = 1.E6 * 0.29 ! Oke 87   Insulation
!
!
!* road
!
!* layer 1
  XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.94 ! Mills 93  Asphalt
! XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_ROAD(ICOVER,2) = 1.E6 * 1.28 ! Mills 93  Dry soil
!* layer 3
  XDATA_HC_ROAD(ICOVER,3) = 1.E6 * 1.28 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_HC_WALL(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_WALL(ICOVER,2) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 3
  XDATA_HC_WALL(ICOVER,3) = 1.E6 * 0.29 ! 0ke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.6    thermal conductivity for artificial surfaces
!            --------------------------------------------
!
!* roof
!
!* layer 1
  XDATA_TC_ROOF(ICOVER,1) = 1.51   ! Oke 87    Dense Concrete
!* layer 2
  XDATA_TC_ROOF(ICOVER,2) = 0.08   ! Oke 87    Aerated Concrete
!* layer 3
  XDATA_TC_ROOF(ICOVER,3) = 0.05  ! Oke 87    Insulation
!
!
!* road
!
!* layer 1
  XDATA_TC_ROAD(ICOVER,1) = 0.7454 ! Mills 93  Asphalt
! XDATA_TC_ROAD(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_ROAD(ICOVER,2) = 0.2513 ! Mills 93  Dry soil
!* layer 3
  XDATA_TC_ROAD(ICOVER,3) = 0.2513 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_TC_WALL(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_WALL(ICOVER,2) = 0.9338 ! Mills 93  Concrete
!* layer 3
  XDATA_TC_WALL(ICOVER,3) = 0.05   ! Oke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!
!*    3.7    depth for artificial surfaces layers
!            ------------------------------------
!
!* roof
!
!* layer 1
  XDATA_D_ROOF(ICOVER,1) = 0.05  !           Dense Concrete
!* layer 2
  XDATA_D_ROOF(ICOVER,2) = 0.4   !           Aerated Concrete
!* layer 3
  XDATA_D_ROOF(ICOVER,3) = 0.10  !           Insulation
!
!
!* road
!
!* layer 1
  XDATA_D_ROAD(ICOVER,1) = 0.05  ! Mills 93  Asphalt
! XDATA_D_ROAD(ICOVER,1) = 0.025 ! Mills 93  Concrete
!* layer 2
  XDATA_D_ROAD(ICOVER,2) = 0.1   ! Mills 93  Dry soil
!* layer 3
  XDATA_D_ROAD(ICOVER,3) = 1.    !           Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_D_WALL(ICOVER,1) = 0.02  !           Concrete
!* layer 2
  XDATA_D_WALL(ICOVER,2) = 0.125 ! Mills 93  Concrete
!* layer 3
  XDATA_D_WALL(ICOVER,3) = 0.05  !           Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.8    building height
!            ---------------
!
  XDATA_BLD_HEIGHT(ICOVER) =  20.
!
!-------------------------------------------------------------------------------
!
!*    3.9    building shape
!            --------------
!
  XDATA_WALL_O_HOR(ICOVER) = 0.45
!
!-------------------------------------------------------------------------------
!
!*    3.1   building fraction
!            -----------------
!
  XDATA_BLD(ICOVER) =  0.45
!
!-------------------------------------------------------------------------------
!
!*    3.1   canyon shape
!            ------------
!
  XDATA_CAN_HW_RATIO(ICOVER) = 0.5 * XDATA_WALL_O_HOR(ICOVER) / (1.-XDATA_BLD (ICOVER))
!
!-------------------------------------------------------------------------------
!
!*    3.12  garden fraction
!           ---------------
!
  XDATA_GARDEN(ICOVER) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    3.1   anthropogenic fluxes
!            --------------------
!
  XDATA_H_TRAFFIC  (ICOVER) = 10.
!
  XDATA_LE_TRAFFIC (ICOVER) = 0.
!
  XDATA_H_INDUSTRY (ICOVER) = 20.
!
  XDATA_LE_INDUSTRY(ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER155_INDUSTRIES
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER156_ROAD_AND_RAIL
!     #########################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 156                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.0, 1.0, 1.1, 1.1, 1.2, 1.3, 1.3, 1.4, 1.5, &
                                      1.6, 1.7, 1.8, 1.9, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      1.9, 1.9, 1.9, 1.9, 1.9, 1.9, 1.8, 1.8, 1.8, &
                                      1.7, 1.7, 1.6, 1.4, 1.3, 1.2, 1.2, 1.1, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    3.1    z0 for artificial surfaces
!            --------------------------
!
  XDATA_Z0_TOWN(ICOVER) =  0.5
!
!-------------------------------------------------------------------------------
!
!*    3.2    albedo for artificial surfaces
!            ------------------------------
!
!Oke 81
!
  XDATA_ALB_ROOF(ICOVER) = 0.15
!
  XDATA_ALB_ROAD(ICOVER) = 0.08
!
  XDATA_ALB_WALL(ICOVER) = 0.25
!
!-------------------------------------------------------------------------------
!
!*    3.4    emissivity for artificial surfaces
!            ----------------------------------
!
  XDATA_EMIS_ROOF(ICOVER) = 0.90
!
  XDATA_EMIS_ROAD(ICOVER) = 0.94
!
  XDATA_EMIS_WALL(ICOVER) = 0.85
!
!-------------------------------------------------------------------------------
!
!*    3.5    heat capacity for artificial surfaces
!            -------------------------------------
!
!* roof
!
!* layer 1
  XDATA_HC_ROOF(ICOVER,1) = 1.E6 * 2.11 ! Oke 87   Dense Concrete
!* layer 2
  XDATA_HC_ROOF(ICOVER,2) = 1.E6 * 0.28 ! Oke 87   Aerated Concrete
!* layer 3
  XDATA_HC_ROOF(ICOVER,3) = 1.E6 * 0.29 ! Oke 87   Insulation
!
!
!* road
!
!* layer 1
  XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.94 ! Mills 93  Asphalt
! XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_ROAD(ICOVER,2) = 1.E6 * 1.28 ! Mills 93  Dry soil
!* layer 3
  XDATA_HC_ROAD(ICOVER,3) = 1.E6 * 1.28 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_HC_WALL(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_WALL(ICOVER,2) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 3
  XDATA_HC_WALL(ICOVER,3) = 1.E6 * 0.29 ! 0ke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.6    thermal conductivity for artificial surfaces
!            --------------------------------------------
!
!* roof
!
!* layer 1
  XDATA_TC_ROOF(ICOVER,1) = 1.51   ! Oke 87    Dense Concrete
!* layer 2
  XDATA_TC_ROOF(ICOVER,2) = 0.08   ! Oke 87    Aerated Concrete
!* layer 3
  XDATA_TC_ROOF(ICOVER,3) = 0.05  ! Oke 87    Insulation
!
!
!* road
!
!* layer 1
  XDATA_TC_ROAD(ICOVER,1) = 0.7454 ! Mills 93  Asphalt
! XDATA_TC_ROAD(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_ROAD(ICOVER,2) = 0.2513 ! Mills 93  Dry soil
!* layer 3
  XDATA_TC_ROAD(ICOVER,3) = 0.2513 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_TC_WALL(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_WALL(ICOVER,2) = 0.9338 ! Mills 93  Concrete
!* layer 3
  XDATA_TC_WALL(ICOVER,3) = 0.05   ! Oke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!
!*    3.7    depth for artificial surfaces layers
!            ------------------------------------
!
!* roof
!
!* layer 1
  XDATA_D_ROOF(ICOVER,1) = 0.05  !           Dense Concrete
!* layer 2
  XDATA_D_ROOF(ICOVER,2) = 0.4   !           Aerated Concrete
!* layer 3
  XDATA_D_ROOF(ICOVER,3) = 0.10  !           Insulation
!
!
!* road
!
!* layer 1
  XDATA_D_ROAD(ICOVER,1) = 0.05  ! Mills 93  Asphalt
! XDATA_D_ROAD(ICOVER,1) = 0.025 ! Mills 93  Concrete
!* layer 2
  XDATA_D_ROAD(ICOVER,2) = 0.1   ! Mills 93  Dry soil
!* layer 3
  XDATA_D_ROAD(ICOVER,3) = 1.    !           Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_D_WALL(ICOVER,1) = 0.02  !           Concrete
!* layer 2
  XDATA_D_WALL(ICOVER,2) = 0.125 ! Mills 93  Concrete
!* layer 3
  XDATA_D_WALL(ICOVER,3) = 0.05  !           Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.8    building height
!            ---------------
!
  XDATA_BLD_HEIGHT(ICOVER) =  5.
!
!-------------------------------------------------------------------------------
!
!*    3.9    building shape
!            --------------
!
  XDATA_WALL_O_HOR(ICOVER) = 0.09
!
!-------------------------------------------------------------------------------
!
!*    3.1   building fraction
!            -----------------
!
  XDATA_BLD(ICOVER) =  0.09
!
!-------------------------------------------------------------------------------
!
!*    3.1   canyon shape
!            ------------
!
  XDATA_CAN_HW_RATIO(ICOVER) = 0.5 * XDATA_WALL_O_HOR(ICOVER) / (1.-XDATA_BLD (ICOVER))
!
!-------------------------------------------------------------------------------
!
!*    3.12  garden fraction
!           ---------------
!
  XDATA_GARDEN(ICOVER) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    3.1   anthropogenic fluxes
!            --------------------
!
  XDATA_H_TRAFFIC  (ICOVER) = 30.
!
  XDATA_LE_TRAFFIC (ICOVER) = 0.
!
  XDATA_H_INDUSTRY (ICOVER) = 0.
!
  XDATA_LE_INDUSTRY(ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER156_ROAD_AND_RAIL
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER157_PORT_FACILITIES
!     #########################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 157                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    3.1    z0 for artificial surfaces
!            --------------------------
!
  XDATA_Z0_TOWN(ICOVER) =  2.
!
!-------------------------------------------------------------------------------
!
!*    3.2    albedo for artificial surfaces
!            ------------------------------
!
!Oke 81
!
  XDATA_ALB_ROOF(ICOVER) = 0.15
!
  XDATA_ALB_ROAD(ICOVER) = 0.08
!
  XDATA_ALB_WALL(ICOVER) = 0.25
!
!-------------------------------------------------------------------------------
!
!*    3.4    emissivity for artificial surfaces
!            ----------------------------------
!
  XDATA_EMIS_ROOF(ICOVER) = 0.90
!
  XDATA_EMIS_ROAD(ICOVER) = 0.94
!
  XDATA_EMIS_WALL(ICOVER) = 0.85
!
!-------------------------------------------------------------------------------
!
!*    3.5    heat capacity for artificial surfaces
!            -------------------------------------
!
!* roof
!
!* layer 1
  XDATA_HC_ROOF(ICOVER,1) = 1.E6 * 2.11 ! Oke 87   Dense Concrete
!* layer 2
  XDATA_HC_ROOF(ICOVER,2) = 1.E6 * 0.28 ! Oke 87   Aerated Concrete
!* layer 3
  XDATA_HC_ROOF(ICOVER,3) = 1.E6 * 0.29 ! Oke 87   Insulation
!
!
!* road
!
!* layer 1
  XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.94 ! Mills 93  Asphalt
! XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_ROAD(ICOVER,2) = 1.E6 * 1.28 ! Mills 93  Dry soil
!* layer 3
  XDATA_HC_ROAD(ICOVER,3) = 1.E6 * 1.28 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_HC_WALL(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_WALL(ICOVER,2) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 3
  XDATA_HC_WALL(ICOVER,3) = 1.E6 * 0.29 ! 0ke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.6    thermal conductivity for artificial surfaces
!            --------------------------------------------
!
!* roof
!
!* layer 1
  XDATA_TC_ROOF(ICOVER,1) = 1.51   ! Oke 87    Dense Concrete
!* layer 2
  XDATA_TC_ROOF(ICOVER,2) = 0.08   ! Oke 87    Aerated Concrete
!* layer 3
  XDATA_TC_ROOF(ICOVER,3) = 0.05  ! Oke 87    Insulation
!
!
!* road
!
!* layer 1
  XDATA_TC_ROAD(ICOVER,1) = 0.7454 ! Mills 93  Asphalt
! XDATA_TC_ROAD(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_ROAD(ICOVER,2) = 0.2513 ! Mills 93  Dry soil
!* layer 3
  XDATA_TC_ROAD(ICOVER,3) = 0.2513 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_TC_WALL(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_WALL(ICOVER,2) = 0.9338 ! Mills 93  Concrete
!* layer 3
  XDATA_TC_WALL(ICOVER,3) = 0.05   ! Oke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!
!*    3.7    depth for artificial surfaces layers
!            ------------------------------------
!
!* roof
!
!* layer 1
  XDATA_D_ROOF(ICOVER,1) = 0.05  !           Dense Concrete
!* layer 2
  XDATA_D_ROOF(ICOVER,2) = 0.4   !           Aerated Concrete
!* layer 3
  XDATA_D_ROOF(ICOVER,3) = 0.10  !           Insulation
!
!
!* road
!
!* layer 1
  XDATA_D_ROAD(ICOVER,1) = 0.05  ! Mills 93  Asphalt
! XDATA_D_ROAD(ICOVER,1) = 0.025 ! Mills 93  Concrete
!* layer 2
  XDATA_D_ROAD(ICOVER,2) = 0.1   ! Mills 93  Dry soil
!* layer 3
  XDATA_D_ROAD(ICOVER,3) = 1.    !           Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_D_WALL(ICOVER,1) = 0.02  !           Concrete
!* layer 2
  XDATA_D_WALL(ICOVER,2) = 0.125 ! Mills 93  Concrete
!* layer 3
  XDATA_D_WALL(ICOVER,3) = 0.05  !           Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.8    building height
!            ---------------
!
  XDATA_BLD_HEIGHT(ICOVER) =  20.
!
!-------------------------------------------------------------------------------
!
!*    3.9    building shape
!            --------------
!
  XDATA_WALL_O_HOR(ICOVER) = 0.9
!
!-------------------------------------------------------------------------------
!
!*    3.1   building fraction
!            -----------------
!
  XDATA_BLD(ICOVER) =  0.45
!
!-------------------------------------------------------------------------------
!
!*    3.1   canyon shape
!            ------------
!
  XDATA_CAN_HW_RATIO(ICOVER) = 0.5 * XDATA_WALL_O_HOR(ICOVER) / (1.-XDATA_BLD (ICOVER))
!
!-------------------------------------------------------------------------------
!
!*    3.12  garden fraction
!           ---------------
!
  XDATA_GARDEN(ICOVER) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    3.1   anthropogenic fluxes
!            --------------------
!
  XDATA_H_TRAFFIC  (ICOVER) = 10.
!
  XDATA_LE_TRAFFIC (ICOVER) = 0.
!
  XDATA_H_INDUSTRY (ICOVER) = 20.
!
  XDATA_LE_INDUSTRY(ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER157_PORT_FACILITIES
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER158_AIRPORTS
!     #########################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 158                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.3
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.7
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.0, 1.0, 1.1, 1.1, 1.2, 1.3, 1.3, 1.4, 1.5, &
                                      1.5, 1.6, 1.7, 1.9, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      1.9, 1.9, 1.9, 1.8, 1.8, 1.8, 1.7, 1.7, 1.7, &
                                      1.6, 1.6, 1.5, 1.4, 1.3, 1.2, 1.2, 1.1, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    3.1    z0 for artificial surfaces
!            --------------------------
!
  XDATA_Z0_TOWN(ICOVER) =  0.01
!
!-------------------------------------------------------------------------------
!
!*    3.2    albedo for artificial surfaces
!            ------------------------------
!
!Oke 81
!
  XDATA_ALB_ROOF(ICOVER) = 0.15
!
  XDATA_ALB_ROAD(ICOVER) = 0.08
!
  XDATA_ALB_WALL(ICOVER) = 0.25
!
!-------------------------------------------------------------------------------
!
!*    3.4    emissivity for artificial surfaces
!            ----------------------------------
!
  XDATA_EMIS_ROOF(ICOVER) = 0.90
!
  XDATA_EMIS_ROAD(ICOVER) = 0.94
!
  XDATA_EMIS_WALL(ICOVER) = 0.85
!
!-------------------------------------------------------------------------------
!
!*    3.5    heat capacity for artificial surfaces
!            -------------------------------------
!
!* roof
!
!* layer 1
  XDATA_HC_ROOF(ICOVER,1) = 1.E6 * 2.11 ! Oke 87   Dense Concrete
!* layer 2
  XDATA_HC_ROOF(ICOVER,2) = 1.E6 * 0.28 ! Oke 87   Aerated Concrete
!* layer 3
  XDATA_HC_ROOF(ICOVER,3) = 1.E6 * 0.29 ! Oke 87   Insulation
!
!
!* road
!
!* layer 1
  XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.94 ! Mills 93  Asphalt
! XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_ROAD(ICOVER,2) = 1.E6 * 1.28 ! Mills 93  Dry soil
!* layer 3
  XDATA_HC_ROAD(ICOVER,3) = 1.E6 * 1.28 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_HC_WALL(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_WALL(ICOVER,2) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 3
  XDATA_HC_WALL(ICOVER,3) = 1.E6 * 0.29 ! 0ke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.6    thermal conductivity for artificial surfaces
!            --------------------------------------------
!
!* roof
!
!* layer 1
  XDATA_TC_ROOF(ICOVER,1) = 1.51   ! Oke 87    Dense Concrete
!* layer 2
  XDATA_TC_ROOF(ICOVER,2) = 0.08   ! Oke 87    Aerated Concrete
!* layer 3
  XDATA_TC_ROOF(ICOVER,3) = 0.05  ! Oke 87    Insulation
!
!
!* road
!
!* layer 1
  XDATA_TC_ROAD(ICOVER,1) = 0.7454 ! Mills 93  Asphalt
! XDATA_TC_ROAD(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_ROAD(ICOVER,2) = 0.2513 ! Mills 93  Dry soil
!* layer 3
  XDATA_TC_ROAD(ICOVER,3) = 0.2513 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_TC_WALL(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_WALL(ICOVER,2) = 0.9338 ! Mills 93  Concrete
!* layer 3
  XDATA_TC_WALL(ICOVER,3) = 0.05   ! Oke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!
!*    3.7    depth for artificial surfaces layers
!            ------------------------------------
!
!* roof
!
!* layer 1
  XDATA_D_ROOF(ICOVER,1) = 0.05  !           Dense Concrete
!* layer 2
  XDATA_D_ROOF(ICOVER,2) = 0.4   !           Aerated Concrete
!* layer 3
  XDATA_D_ROOF(ICOVER,3) = 0.10  !           Insulation
!
!
!* road
!
!* layer 1
  XDATA_D_ROAD(ICOVER,1) = 0.05  ! Mills 93  Asphalt
! XDATA_D_ROAD(ICOVER,1) = 0.025 ! Mills 93  Concrete
!* layer 2
  XDATA_D_ROAD(ICOVER,2) = 0.1   ! Mills 93  Dry soil
!* layer 3
  XDATA_D_ROAD(ICOVER,3) = 1.    !           Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_D_WALL(ICOVER,1) = 0.02  !           Concrete
!* layer 2
  XDATA_D_WALL(ICOVER,2) = 0.125 ! Mills 93  Concrete
!* layer 3
  XDATA_D_WALL(ICOVER,3) = 0.05  !           Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.8    building height
!            ---------------
!
  XDATA_BLD_HEIGHT(ICOVER) =  10.
!
!-------------------------------------------------------------------------------
!
!*    3.9    building shape
!            --------------
!
  XDATA_WALL_O_HOR(ICOVER) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    3.1   building fraction
!            -----------------
!
  XDATA_BLD(ICOVER) =  0.1
!
!-------------------------------------------------------------------------------
!
!*    3.1   canyon shape
!            ------------
!
  XDATA_CAN_HW_RATIO(ICOVER) = 0.5 * XDATA_WALL_O_HOR(ICOVER) / (1.-XDATA_BLD (ICOVER))
!
!-------------------------------------------------------------------------------
!
!*    3.1   anthropogenic fluxes
!            --------------------
!
  XDATA_H_TRAFFIC  (ICOVER) = 10.
!
  XDATA_LE_TRAFFIC (ICOVER) = 0.
!
  XDATA_H_INDUSTRY (ICOVER) = 0.
!
  XDATA_LE_INDUSTRY(ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER158_AIRPORTS
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER159_MINES
!     #########################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 159                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.1
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.9
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    3.1    z0 for artificial surfaces
!            --------------------------
!
  XDATA_Z0_TOWN(ICOVER) =  0.1
!
!-------------------------------------------------------------------------------
!
!*    3.2    albedo for artificial surfaces
!            ------------------------------
!
!Oke 81
!
  XDATA_ALB_ROOF(ICOVER) = 0.15
!
  XDATA_ALB_ROAD(ICOVER) = 0.08
!
  XDATA_ALB_WALL(ICOVER) = 0.25
!
!-------------------------------------------------------------------------------
!
!*    3.4    emissivity for artificial surfaces
!            ----------------------------------
!
  XDATA_EMIS_ROOF(ICOVER) = 0.90
!
  XDATA_EMIS_ROAD(ICOVER) = 0.94
!
  XDATA_EMIS_WALL(ICOVER) = 0.85
!
!-------------------------------------------------------------------------------
!
!*    3.5    heat capacity for artificial surfaces
!            -------------------------------------
!
!* roof
!
!* layer 1
  XDATA_HC_ROOF(ICOVER,1) = 1.E6 * 2.11 ! Oke 87   Dense Concrete
!* layer 2
  XDATA_HC_ROOF(ICOVER,2) = 1.E6 * 0.28 ! Oke 87   Aerated Concrete
!* layer 3
  XDATA_HC_ROOF(ICOVER,3) = 1.E6 * 0.29 ! Oke 87   Insulation
!
!
!* road
!
!* layer 1
  XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.94 ! Mills 93  Asphalt
! XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_ROAD(ICOVER,2) = 1.E6 * 1.28 ! Mills 93  Dry soil
!* layer 3
  XDATA_HC_ROAD(ICOVER,3) = 1.E6 * 1.28 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_HC_WALL(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_WALL(ICOVER,2) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 3
  XDATA_HC_WALL(ICOVER,3) = 1.E6 * 0.29 ! 0ke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.6    thermal conductivity for artificial surfaces
!            --------------------------------------------
!
!* roof
!
!* layer 1
  XDATA_TC_ROOF(ICOVER,1) = 1.51   ! Oke 87    Dense Concrete
!* layer 2
  XDATA_TC_ROOF(ICOVER,2) = 0.08   ! Oke 87    Aerated Concrete
!* layer 3
  XDATA_TC_ROOF(ICOVER,3) = 0.05  ! Oke 87    Insulation
!
!
!* road
!
!* layer 1
  XDATA_TC_ROAD(ICOVER,1) = 0.7454 ! Mills 93  Asphalt
! XDATA_TC_ROAD(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_ROAD(ICOVER,2) = 0.2513 ! Mills 93  Dry soil
!* layer 3
  XDATA_TC_ROAD(ICOVER,3) = 0.2513 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_TC_WALL(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_WALL(ICOVER,2) = 0.9338 ! Mills 93  Concrete
!* layer 3
  XDATA_TC_WALL(ICOVER,3) = 0.05   ! Oke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!
!*    3.7    depth for artificial surfaces layers
!            ------------------------------------
!
!* roof
!
!* layer 1
  XDATA_D_ROOF(ICOVER,1) = 0.05  !           Dense Concrete
!* layer 2
  XDATA_D_ROOF(ICOVER,2) = 0.4   !           Aerated Concrete
!* layer 3
  XDATA_D_ROOF(ICOVER,3) = 0.10  !           Insulation
!
!
!* road
!
!* layer 1
  XDATA_D_ROAD(ICOVER,1) = 0.05  ! Mills 93  Asphalt
! XDATA_D_ROAD(ICOVER,1) = 0.025 ! Mills 93  Concrete
!* layer 2
  XDATA_D_ROAD(ICOVER,2) = 0.1   ! Mills 93  Dry soil
!* layer 3
  XDATA_D_ROAD(ICOVER,3) = 1.    !           Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_D_WALL(ICOVER,1) = 0.02  !           Concrete
!* layer 2
  XDATA_D_WALL(ICOVER,2) = 0.125 ! Mills 93  Concrete
!* layer 3
  XDATA_D_WALL(ICOVER,3) = 0.05  !           Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.8    building height
!            ---------------
!
  XDATA_BLD_HEIGHT(ICOVER) =  5.
!
!-------------------------------------------------------------------------------
!
!*    3.9    building shape
!            --------------
!
  XDATA_WALL_O_HOR(ICOVER) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    3.1   building fraction
!            -----------------
!
  XDATA_BLD(ICOVER) =  0.1
!
!-------------------------------------------------------------------------------
!
!*    3.1   canyon shape
!            ------------
!
  XDATA_CAN_HW_RATIO(ICOVER) = 0.5 * XDATA_WALL_O_HOR(ICOVER) / (1.-XDATA_BLD (ICOVER))
!
!-------------------------------------------------------------------------------
!
!*    3.1   anthropogenic fluxes
!            --------------------
!
  XDATA_H_TRAFFIC  (ICOVER) = 0.
!
  XDATA_LE_TRAFFIC (ICOVER) = 0.
!
  XDATA_H_INDUSTRY (ICOVER) = 0.
!
  XDATA_LE_INDUSTRY(ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER159_MINES
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER160_PARKS
!     #########################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 160                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.1
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.9
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.0, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.8, &
                                      1.9, 2.1, 2.4, 2.6, 2.9, 2.9, 3.0, 3.0, 2.9, &
                                      2.9, 2.8, 2.8, 2.8, 2.8, 2.7, 2.7, 2.6, 2.5, &
                                      2.3, 2.2, 2.0, 1.8, 1.6, 1.4, 1.3, 1.1, 1.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_PARK) = (/ 1.0, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.8, &
                                      1.9, 2.1, 2.4, 2.6, 2.9, 2.9, 3.0, 3.0, 2.9, &
                                      2.9, 2.8, 2.8, 2.8, 2.8, 2.7, 2.7, 2.6, 2.5, &
                                      2.3, 2.2, 2.0, 1.8, 1.6, 1.4, 1.3, 1.1, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_PARK) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 5.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_PARK) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_PARK) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    3.1    z0 for artificial surfaces
!            --------------------------
!
  XDATA_Z0_TOWN(ICOVER) =  0.5
!
!-------------------------------------------------------------------------------
!
!*    3.2    albedo for artificial surfaces
!            ------------------------------
!
!Oke 81
!
  XDATA_ALB_ROOF(ICOVER) = 0.15
!
  XDATA_ALB_ROAD(ICOVER) = 0.08
!
  XDATA_ALB_WALL(ICOVER) = 0.25
!
!-------------------------------------------------------------------------------
!
!*    3.4    emissivity for artificial surfaces
!            ----------------------------------
!
  XDATA_EMIS_ROOF(ICOVER) = 0.90
!
  XDATA_EMIS_ROAD(ICOVER) = 0.94
!
  XDATA_EMIS_WALL(ICOVER) = 0.85
!
!-------------------------------------------------------------------------------
!
!*    3.5    heat capacity for artificial surfaces
!            -------------------------------------
!
!* roof
!
!* layer 1
  XDATA_HC_ROOF(ICOVER,1) = 1.E6 * 2.11 ! Oke 87   Dense Concrete
!* layer 2
  XDATA_HC_ROOF(ICOVER,2) = 1.E6 * 0.28 ! Oke 87   Aerated Concrete
!* layer 3
  XDATA_HC_ROOF(ICOVER,3) = 1.E6 * 0.29 ! Oke 87   Insulation
!
!
!* road
!
!* layer 1
  XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.94 ! Mills 93  Asphalt
! XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_ROAD(ICOVER,2) = 1.E6 * 1.28 ! Mills 93  Dry soil
!* layer 3
  XDATA_HC_ROAD(ICOVER,3) = 1.E6 * 1.28 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_HC_WALL(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_WALL(ICOVER,2) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 3
  XDATA_HC_WALL(ICOVER,3) = 1.E6 * 0.29 ! 0ke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.6    thermal conductivity for artificial surfaces
!            --------------------------------------------
!
!* roof
!
!* layer 1
  XDATA_TC_ROOF(ICOVER,1) = 1.51   ! Oke 87    Dense Concrete
!* layer 2
  XDATA_TC_ROOF(ICOVER,2) = 0.08   ! Oke 87    Aerated Concrete
!* layer 3
  XDATA_TC_ROOF(ICOVER,3) = 0.05  ! Oke 87    Insulation
!
!
!* road
!
!* layer 1
  XDATA_TC_ROAD(ICOVER,1) = 0.7454 ! Mills 93  Asphalt
! XDATA_TC_ROAD(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_ROAD(ICOVER,2) = 0.2513 ! Mills 93  Dry soil
!* layer 3
  XDATA_TC_ROAD(ICOVER,3) = 0.2513 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_TC_WALL(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_WALL(ICOVER,2) = 0.9338 ! Mills 93  Concrete
!* layer 3
  XDATA_TC_WALL(ICOVER,3) = 0.05   ! Oke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!
!*    3.7    depth for artificial surfaces layers
!            ------------------------------------
!
!* roof
!
!* layer 1
  XDATA_D_ROOF(ICOVER,1) = 0.05  !           Dense Concrete
!* layer 2
  XDATA_D_ROOF(ICOVER,2) = 0.4   !           Aerated Concrete
!* layer 3
  XDATA_D_ROOF(ICOVER,3) = 0.10  !           Insulation
!
!
!* road
!
!* layer 1
  XDATA_D_ROAD(ICOVER,1) = 0.05  ! Mills 93  Asphalt
! XDATA_D_ROAD(ICOVER,1) = 0.025 ! Mills 93  Concrete
!* layer 2
  XDATA_D_ROAD(ICOVER,2) = 0.1   ! Mills 93  Dry soil
!* layer 3
  XDATA_D_ROAD(ICOVER,3) = 1.    !           Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_D_WALL(ICOVER,1) = 0.02  !           Concrete
!* layer 2
  XDATA_D_WALL(ICOVER,2) = 0.125 ! Mills 93  Concrete
!* layer 3
  XDATA_D_WALL(ICOVER,3) = 0.05  !           Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.8    building height
!            ---------------
!
  XDATA_BLD_HEIGHT(ICOVER) =  5.
!
!-------------------------------------------------------------------------------
!
!*    3.9    building shape
!            --------------
!
  XDATA_WALL_O_HOR(ICOVER) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    3.1   building fraction
!            -----------------
!
  XDATA_BLD(ICOVER) =  0.1
!
!-------------------------------------------------------------------------------
!
!*    3.1   canyon shape
!            ------------
!
  XDATA_CAN_HW_RATIO(ICOVER) = 0.5 * XDATA_WALL_O_HOR(ICOVER) / (1.-XDATA_BLD (ICOVER))
!
!-------------------------------------------------------------------------------
!
!*    3.1   anthropogenic fluxes
!            --------------------
!
  XDATA_H_TRAFFIC  (ICOVER) = 0.
!
  XDATA_LE_TRAFFIC (ICOVER) = 0.
!
  XDATA_H_INDUSTRY (ICOVER) = 0.
!
  XDATA_LE_INDUSTRY(ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER160_PARKS
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER161_LEISURE
!     #########################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 161                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.2
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.8
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.0, 1.0, 1.1, 1.1, 1.2, 1.3, 1.3, 1.4, 1.5, &
                                      1.6, 1.7, 1.8, 1.9, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      1.9, 1.9, 1.9, 1.9, 1.9, 1.9, 1.8, 1.8, 1.8, &
                                      1.7, 1.7, 1.6, 1.4, 1.3, 1.2, 1.2, 1.1, 1.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_PARK) = (/ 1.0, 1.0, 1.1, 1.1, 1.2, 1.3, 1.3, 1.4, 1.5, &
                                      1.6, 1.7, 1.8, 1.9, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      1.9, 1.9, 1.9, 1.9, 1.9, 1.9, 1.8, 1.8, 1.8, &
                                      1.7, 1.7, 1.6, 1.4, 1.3, 1.2, 1.2, 1.1, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.2
  XDATA_VEGTYPE(ICOVER,NVT_PARK) = 0.8
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 5.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_PARK) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_PARK) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    3.1    z0 for artificial surfaces
!            --------------------------
!
  XDATA_Z0_TOWN(ICOVER) =  1.
!
!-------------------------------------------------------------------------------
!
!*    3.2    albedo for artificial surfaces
!            ------------------------------
!
!Oke 81
!
  XDATA_ALB_ROOF(ICOVER) = 0.15
!
  XDATA_ALB_ROAD(ICOVER) = 0.08
!
  XDATA_ALB_WALL(ICOVER) = 0.25
!
!-------------------------------------------------------------------------------
!
!*    3.4    emissivity for artificial surfaces
!            ----------------------------------
!
  XDATA_EMIS_ROOF(ICOVER) = 0.90
!
  XDATA_EMIS_ROAD(ICOVER) = 0.94
!
  XDATA_EMIS_WALL(ICOVER) = 0.85
!
!-------------------------------------------------------------------------------
!
!*    3.5    heat capacity for artificial surfaces
!            -------------------------------------
!
!* roof
!
!* layer 1
  XDATA_HC_ROOF(ICOVER,1) = 1.E6 * 2.11 ! Oke 87   Dense Concrete
!* layer 2
  XDATA_HC_ROOF(ICOVER,2) = 1.E6 * 0.28 ! Oke 87   Aerated Concrete
!* layer 3
  XDATA_HC_ROOF(ICOVER,3) = 1.E6 * 0.29 ! Oke 87   Insulation
!
!
!* road
!
!* layer 1
  XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.94 ! Mills 93  Asphalt
! XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_ROAD(ICOVER,2) = 1.E6 * 1.28 ! Mills 93  Dry soil
!* layer 3
  XDATA_HC_ROAD(ICOVER,3) = 1.E6 * 1.28 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_HC_WALL(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_WALL(ICOVER,2) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 3
  XDATA_HC_WALL(ICOVER,3) = 1.E6 * 0.29 ! 0ke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.6    thermal conductivity for artificial surfaces
!            --------------------------------------------
!
!* roof
!
!* layer 1
  XDATA_TC_ROOF(ICOVER,1) = 1.51   ! Oke 87    Dense Concrete
!* layer 2
  XDATA_TC_ROOF(ICOVER,2) = 0.08   ! Oke 87    Aerated Concrete
!* layer 3
  XDATA_TC_ROOF(ICOVER,3) = 0.05  ! Oke 87    Insulation
!
!
!* road
!
!* layer 1
  XDATA_TC_ROAD(ICOVER,1) = 0.7454 ! Mills 93  Asphalt
! XDATA_TC_ROAD(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_ROAD(ICOVER,2) = 0.2513 ! Mills 93  Dry soil
!* layer 3
  XDATA_TC_ROAD(ICOVER,3) = 0.2513 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_TC_WALL(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_WALL(ICOVER,2) = 0.9338 ! Mills 93  Concrete
!* layer 3
  XDATA_TC_WALL(ICOVER,3) = 0.05   ! Oke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!
!*    3.7    depth for artificial surfaces layers
!            ------------------------------------
!
!* roof
!
!* layer 1
  XDATA_D_ROOF(ICOVER,1) = 0.05  !           Dense Concrete
!* layer 2
  XDATA_D_ROOF(ICOVER,2) = 0.4   !           Aerated Concrete
!* layer 3
  XDATA_D_ROOF(ICOVER,3) = 0.10  !           Insulation
!
!
!* road
!
!* layer 1
  XDATA_D_ROAD(ICOVER,1) = 0.05  ! Mills 93  Asphalt
! XDATA_D_ROAD(ICOVER,1) = 0.025 ! Mills 93  Concrete
!* layer 2
  XDATA_D_ROAD(ICOVER,2) = 0.1   ! Mills 93  Dry soil
!* layer 3
  XDATA_D_ROAD(ICOVER,3) = 1.    !           Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_D_WALL(ICOVER,1) = 0.02  !           Concrete
!* layer 2
  XDATA_D_WALL(ICOVER,2) = 0.125 ! Mills 93  Concrete
!* layer 3
  XDATA_D_WALL(ICOVER,3) = 0.05  !           Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.8    building height
!            ---------------
!
  XDATA_BLD_HEIGHT(ICOVER) =  10.
!
!-------------------------------------------------------------------------------
!
!*    3.9    building shape
!            --------------
!
  XDATA_WALL_O_HOR(ICOVER) = 1.
!
!-------------------------------------------------------------------------------
!
!*    3.1   building fraction
!            -----------------
!
  XDATA_BLD(ICOVER) =  0.5
!
!-------------------------------------------------------------------------------
!
!*    3.1   canyon shape
!            ------------
!
  XDATA_CAN_HW_RATIO(ICOVER) = 0.5 * XDATA_WALL_O_HOR(ICOVER) / (1.-XDATA_BLD (ICOVER))
!
!-------------------------------------------------------------------------------
!
!*    3.1   anthropogenic fluxes
!            --------------------
!
  XDATA_H_TRAFFIC  (ICOVER) = 0.
!
  XDATA_LE_TRAFFIC (ICOVER) = 0.
!
  XDATA_H_INDUSTRY (ICOVER) = 0.
!
  XDATA_LE_INDUSTRY(ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER161_LEISURE
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER162_SPANISH_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 162               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.5, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.7, 1.8, &
                                      1.9, 2.0, 1.9, 1.9, 1.8, 1.7, 1.5, 1.4, 1.3, &
                                      1.1, 1.0, 0.9, 0.9, 0.8, 0.8, 0.8, 0.8, 0.8, &
                                      0.7, 0.7, 0.6, 0.6, 0.5, 0.5, 0.5, 0.5, 0.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 0.5, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.7, 1.8, &
                                      1.9, 2.0, 1.9, 1.9, 1.8, 1.7, 1.5, 1.4, 1.3, &
                                      1.1, 1.0, 0.9, 0.9, 0.8, 0.8, 0.8, 0.8, 0.8, &
                                      0.7, 0.7, 0.6, 0.6, 0.5, 0.5, 0.5, 0.5, 0.5  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.9
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER162_SPANISH_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER163_ESTREMADURA_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 163               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.6, 0.7, 0.8, 0.9, 1.0, 1.3, 1.7, 2.0, 1.8, &
                                      1.7, 1.5, 1.4, 1.2, 1.1, 1.0, 0.9, 0.8, 0.7, &
                                      0.7, 0.6, 0.6, 0.6, 0.6, 0.6, 0.5, 0.5, 0.5, &
                                      0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.6  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 0.6, 0.7, 0.8, 0.9, 1.0, 1.3, 1.7, 2.0, 1.8, &
                                      1.7, 1.5, 1.4, 1.2, 1.1, 1.0, 0.9, 0.8, 0.7, &
                                      0.7, 0.6, 0.6, 0.6, 0.6, 0.6, 0.5, 0.5, 0.5, &
                                      0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.6  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.9
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER163_ESTREMADURA_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER164_MEDITER_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 164               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.7, 0.8, 1.0, 1.1, 1.3, 1.5, 1.6, 1.8, 1.9, &
                                      2.0, 2.1, 2.2, 2.4, 2.5, 2.1, 1.8, 1.4, 1.3, &
                                      1.1, 1.0, 0.9, 0.9, 0.8, 0.8, 0.7, 0.7, 0.7, &
                                      0.7, 0.7, 0.7, 0.6, 0.6, 0.6, 0.5, 0.5, 0.6  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 0.7, 0.8, 1.0, 1.1, 1.3, 1.5, 1.6, 1.8, 1.9, &
                                      2.0, 2.1, 2.2, 2.4, 2.5, 2.1, 1.8, 1.4, 1.3, &
                                      1.1, 1.0, 0.9, 0.9, 0.8, 0.8, 0.7, 0.7, 0.7, &
                                      0.7, 0.7, 0.7, 0.6, 0.6, 0.6, 0.5, 0.5, 0.6  /) 
!
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.9
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER164_MEDITER_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER165_ATLANTIC_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 165               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.6, 0.5, 0.8, 1.1, 1.4, 1.7, 2.1, 2.4, 2.6, &
                                      2.7, 2.9, 2.9, 3.0, 3.0, 3.0, 3.0, 3.0, 2.9, &
                                      2.9, 2.8, 2.8, 2.7, 2.7, 2.7, 2.7, 2.7, 2.4, &
                                      2.2, 1.9, 1.6, 1.2, 0.9, 0.8, 0.8, 0.7, 0.6  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 0.6, 0.5, 0.8, 1.1, 1.4, 1.7, 2.1, 2.4, 2.6, &
                                      2.7, 2.9, 2.9, 3.0, 3.0, 3.0, 3.0, 3.0, 2.9, &
                                      2.9, 2.8, 2.8, 2.7, 2.7, 2.7, 2.7, 2.7, 2.4, &
                                      2.2, 1.9, 1.6, 1.2, 0.9, 0.8, 0.8, 0.7, 0.6  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.9
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!
!*    2.5    agricultural practices
!            ----------------------
!
  TDATA_SEED   (ICOVER,NVT_C4  )%TDATE%MONTH = 5
  TDATA_SEED   (ICOVER,NVT_C4  )%TDATE%DAY   = 10
!
  TDATA_REAP   (ICOVER,NVT_C4  )%TDATE%MONTH = 8
  TDATA_REAP   (ICOVER,NVT_C4  )%TDATE%DAY   = 1
!
  XDATA_WATSUP (ICOVER,NVT_C4  )       = 30.
  XDATA_IRRIG  (ICOVER,NVT_C4  )       = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER165_ATLANTIC_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER166_TEMPERATE_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 166               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.5, 0.5, 0.7, 0.9, 1.1, 1.3, 1.4, 1.6, 1.9, &
                                      2.1, 2.4, 2.9, 3.3, 3.8, 3.9, 3.9, 4.0, 3.8, &
                                      3.7, 3.5, 3.3, 3.1, 2.9, 2.8, 2.8, 2.7, 2.6, &
                                      2.4, 2.3, 2.0, 1.8, 1.5, 1.2, 0.9, 0.6, 0.6  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER166_TEMPERATE_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER167_PO_PLAIN_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 167               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.5, 0.5, 0.7, 0.8, 1.0, 1.4, 1.7, 2.1, 2.2, &
                                      2.2, 2.3, 2.3, 2.4, 2.4, 2.7, 3.1, 3.4, 3.6, &
                                      3.8, 4.0, 3.9, 3.7, 3.6, 3.3, 2.9, 2.6, 2.2, &
                                      1.9, 1.5, 1.2, 0.8, 0.5, 0.5, 0.5, 0.5, 0.5  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER167_PO_PLAIN_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER168_FRENCH_BALKAN_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 168               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.5, 0.5, 0.7, 1.0, 1.2, 1.5, 1.7, 2.0, 2.3, &
                                      2.7, 3.0, 3.3, 3.7, 4.0, 3.9, 3.7, 3.6, 3.5, &
                                      3.3, 3.2, 3.1, 2.9, 2.8, 2.8, 2.8, 2.8, 2.6, &
                                      2.5, 2.3, 1.9, 1.4, 1.0, 0.9, 0.7, 0.6, 0.6  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 0.5, 0.5, 0.7, 1.0, 1.2, 1.5, 1.7, 2.0, 2.3, &
                                      2.7, 3.0, 3.3, 3.7, 4.0, 3.9, 3.7, 3.6, 3.5, &
                                      3.3, 3.2, 3.1, 2.9, 2.8, 2.8, 2.8, 2.8, 2.6, &
                                      2.5, 2.3, 1.9, 1.4, 1.0, 0.9, 0.7, 0.6, 0.6  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.9
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!
!*    2.5    agricultural practices
!            ----------------------
!
  TDATA_SEED   (ICOVER,NVT_C4  )%TDATE%MONTH = 5
  TDATA_SEED   (ICOVER,NVT_C4  )%TDATE%DAY   = 10
!
  TDATA_REAP   (ICOVER,NVT_C4  )%TDATE%MONTH = 8
  TDATA_REAP   (ICOVER,NVT_C4  )%TDATE%DAY   = 1
!
  XDATA_WATSUP (ICOVER,NVT_C4  )       = 30.
  XDATA_IRRIG  (ICOVER,NVT_C4  )       = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER168_FRENCH_BALKAN_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER169_UKRAINIAN_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 169               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.3, 0.3, 0.4, 0.4, 0.5, 0.7, 0.9, 1.1, 1.5, &
                                      1.8, 2.2, 2.8, 3.3, 3.9, 3.9, 4.0, 4.0, 3.9, &
                                      3.8, 3.7, 3.6, 3.5, 3.4, 3.2, 2.9, 2.7, 2.5, &
                                      2.2, 2.0, 1.8, 1.6, 1.4, 1.1, 0.7, 0.4, 0.4  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 0.3, 0.3, 0.4, 0.4, 0.5, 0.7, 0.9, 1.1, 1.5, &
                                      1.8, 2.2, 2.8, 3.3, 3.9, 3.9, 4.0, 4.0, 3.9, &
                                      3.8, 3.7, 3.6, 3.5, 3.4, 3.2, 2.9, 2.7, 2.5, &
                                      2.2, 2.0, 1.8, 1.6, 1.4, 1.1, 0.7, 0.4, 0.4  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.9
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER169_UKRAINIAN_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER170_SUBPOLAR_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 170               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.2, 0.3, 0.4, 0.4, 0.5, 0.7, 0.8, 1.0, 1.2, &
                                      1.3, 1.5, 2.0, 2.5, 3.0, 3.3, 3.7, 4.0, 3.8, &
                                      3.7, 3.5, 3.3, 3.2, 3.0, 2.8, 2.7, 2.5, 2.0, &
                                      1.5, 1.0, 0.8, 0.7, 0.5, 0.4, 0.2, 0.1, 0.2  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 0.2, 0.3, 0.4, 0.4, 0.5, 0.7, 0.8, 1.0, 1.2, &
                                      1.3, 1.5, 2.0, 2.5, 3.0, 3.3, 3.7, 4.0, 3.8, &
                                      3.7, 3.5, 3.3, 3.2, 3.0, 2.8, 2.7, 2.5, 2.0, &
                                      1.5, 1.0, 0.8, 0.7, 0.5, 0.4, 0.2, 0.1, 0.2  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.9
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER170_SUBPOLAR_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER171_MOUNTAIN_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 171               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.6, 0.5, 0.7, 0.9, 1.1, 1.2, 1.2, 1.3, 1.4, &
                                      1.6, 1.7, 2.1, 2.4, 2.8, 2.9, 2.9, 3.0, 2.9, &
                                      2.9, 2.8, 2.7, 2.7, 2.6, 2.6, 2.5, 2.5, 2.4, &
                                      2.2, 2.1, 1.9, 1.6, 1.4, 1.2, 1.0, 0.8, 0.7  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER171_MOUNTAIN_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER172_CENTRAL_EUROPE_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 172               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.4, 0.3, 0.5, 0.6, 0.8, 1.0, 1.3, 1.5, 1.7, &
                                      1.9, 2.1, 2.5, 2.8, 3.2, 3.3, 3.4, 3.5, 3.5, &
                                      3.4, 3.4, 3.3, 3.3, 3.2, 3.1, 3.1, 3.0, 2.7, &
                                      2.4, 2.1, 1.8, 1.6, 1.3, 1.0, 0.8, 0.5, 0.4  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 0.4, 0.3, 0.5, 0.6, 0.8, 1.0, 1.3, 1.5, 1.7, &
                                      1.9, 2.1, 2.5, 2.8, 3.2, 3.3, 3.4, 3.5, 3.5, &
                                      3.4, 3.4, 3.3, 3.3, 3.2, 3.1, 3.1, 3.0, 2.7, &
                                      2.4, 2.1, 1.8, 1.6, 1.3, 1.0, 0.8, 0.5, 0.4  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.8
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.2
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER172_CENTRAL_EUROPE_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER173_TURKISH_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 173               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 1.0, 1.0, 0.8, 0.7, 0.5, 0.6, 0.7, 0.8, 0.9, &
                                      1.0, 1.1, 1.7, 2.2, 2.8, 2.9, 2.9, 3.0, 3.0, &
                                      2.9, 2.9, 2.8, 2.8, 2.7, 2.6, 2.5, 2.4, 2.3, &
                                      2.1, 2.0, 1.9, 1.9, 1.8, 1.5, 1.3, 1.0, 1.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C4  ) = (/ 1.0, 1.0, 0.8, 0.7, 0.5, 0.6, 0.7, 0.8, 0.9, &
                                      1.0, 1.1, 1.7, 2.2, 2.8, 2.9, 2.9, 3.0, 3.0, &
                                      2.9, 2.9, 2.8, 2.8, 2.7, 2.6, 2.5, 2.4, 2.3, &
                                      2.1, 2.0, 1.9, 1.9, 1.8, 1.5, 1.3, 1.0, 1.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.9
  XDATA_VEGTYPE(ICOVER,NVT_C4  ) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C4  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C4  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER173_TURKISH_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER174_MEDITER_IRR_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 174               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_IRR ) = (/ 1.0, 1.0, 1.3, 1.6, 1.9, 2.1, 2.2, 2.4, 2.5, &
                                      2.5, 2.6, 2.6, 2.7, 2.7, 2.7, 2.7, 2.7, 2.8, &
                                      2.9, 3.0, 3.0, 2.9, 2.9, 2.8, 2.7, 2.6, 2.3, &
                                      2.0, 1.7, 1.5, 1.2, 1.0, 1.0, 1.0, 1.0, 1.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_IRR ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_IRR ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_IRR ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER174_MEDITER_IRR_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER175_IRRIGATED_CROPS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 175               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_IRR ) = (/ 1.0, 1.0, 1.2, 1.3, 1.5, 1.8, 2.1, 2.4, 2.5, &
                                      2.6, 2.7, 2.7, 2.8, 2.8, 2.5, 2.2, 1.9, 2.2, &
                                      2.4, 2.7, 2.8, 2.9, 3.0, 3.0, 3.0, 3.0, 2.6, &
                                      2.3, 1.9, 1.6, 1.4, 1.1, 1.1, 1.0, 1.0, 1.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_IRR ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_IRR ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_IRR ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER175_IRRIGATED_CROPS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER176_RICE_FIELDS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 176               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.8
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.2
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_IRR ) = (/ 0.1, 0.1, 0.3, 0.4, 0.6, 0.7, 0.8, 0.9, 0.9, &
                                      1.0, 1.0, 1.2, 1.3, 1.5, 2.1, 2.7, 3.3, 3.5, &
                                      3.8, 4.0, 3.9, 3.9, 3.8, 3.5, 3.2, 2.9, 2.4, &
                                      1.8, 1.3, 1.0, 0.6, 0.3, 0.3, 0.2, 0.2, 0.2  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_IRR ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_IRR ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_IRR ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER176_RICE_FIELDS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER177_MEDITER_VINEYARDS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 177               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.0, 1.0, 1.2, 1.4, 1.6, 1.7, 1.7, 1.8, 1.8, &
                                      1.8, 1.8, 1.9, 1.9, 2.0, 1.9, 1.9, 1.8, 1.7, &
                                      1.7, 1.6, 1.6, 1.6, 1.6, 1.6, 1.6, 1.6, 1.6, &
                                      1.6, 1.6, 1.4, 1.2, 1.0, 1.0, 1.0, 1.0, 1.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER177_MEDITER_VINEYARDS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER178_TEMPERATE_VINEYARDS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 178               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.1, 1.0, 1.3, 1.7, 2.0, 2.1, 2.3, 2.4, 2.6, &
                                      2.8, 3.0, 3.3, 3.7, 4.0, 4.0, 4.0, 4.0, 4.0, &
                                      4.0, 4.0, 3.9, 3.9, 3.8, 3.8, 3.8, 3.8, 3.5, &
                                      3.3, 3.0, 2.6, 2.2, 1.8, 1.6, 1.4, 1.2, 1.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 3.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER178_TEMPERATE_VINEYARDS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER179_MEDITER_FRUIT_TREES
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 179               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 2.0, 2.0, 2.3, 2.7, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 2.7, 2.5, 2.2, 2.1, &
                                      2.1, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 5.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER179_MEDITER_FRUIT_TREES
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER180_TEMPERATE_FRUIT_TREES
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 180               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.1, 1.0, 1.1, 1.3, 1.4, 1.5, 1.7, 1.8, 1.9, &
                                      1.9, 2.0, 2.3, 2.7, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 2.9, 2.9, 2.8, 2.8, 2.8, 2.8, 2.6, &
                                      2.4, 2.2, 2.1, 1.9, 1.8, 1.6, 1.4, 1.2, 1.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.0, 1.0, 1.1, 1.1, 1.2, 1.3, 1.3, 1.4, 1.4, &
                                      1.5, 1.5, 1.7, 1.8, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 1.9, 1.9, 1.9, 1.9, 1.9, 1.8, &
                                      1.7, 1.6, 1.5, 1.5, 1.4, 1.3, 1.2, 1.1, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 5.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER180_TEMPERATE_FRUIT_TREES
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER181_OLIVE_GROVES
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 181               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 2.5, 2.6, 2.7, 2.7, 2.8, 2.9, 2.9, 3.0, 3.0, &
                                      3.0, 3.0, 2.9, 2.9, 2.8, 2.7, 2.5, 2.4, 2.3, &
                                      2.3, 2.2, 2.1, 2.1, 2.0, 2.0, 2.0, 2.0, 2.1, &
                                      2.1, 2.2, 2.2, 2.2, 2.2, 2.3, 2.3, 2.4, 2.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 5.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER181_OLIVE_GROVES
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER182_NORTH_EUROPE_PASTURES
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 182               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.1, 1.0, 1.1, 1.3, 1.4, 1.5, 1.7, 1.8, 2.0, &
                                      2.1, 2.3, 2.5, 2.8, 3.0, 3.0, 3.0, 3.0, 3.0, &
                                      2.9, 2.9, 2.9, 2.8, 2.8, 2.8, 2.7, 2.7, 2.6, &
                                      2.5, 2.4, 2.2, 2.0, 1.8, 1.6, 1.4, 1.2, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER182_NORTH_EUROPE_PASTURES
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER183_ATLANTIC_PASTURES
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 183               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.6, 1.5, 1.6, 1.8, 1.9, 2.0, 2.2, 2.3, 2.5, &
                                      2.6, 2.8, 2.9, 2.9, 3.0, 3.0, 2.9, 2.9, 2.9, &
                                      2.8, 2.8, 2.8, 2.7, 2.7, 2.7, 2.7, 2.7, 2.6, &
                                      2.6, 2.5, 2.3, 2.1, 1.9, 1.8, 1.8, 1.7, 1.6  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER183_ATLANTIC_PASTURES
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER184_EAST_EUROPE_PASTURES
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 184               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.6, 0.6, 0.7, 0.8, 0.9, 1.0, 1.0, 1.1, 1.2, &
                                      1.2, 1.3, 1.6, 1.9, 2.2, 2.3, 2.4, 2.5, 2.5, &
                                      2.4, 2.4, 2.4, 2.3, 2.3, 2.2, 2.2, 2.1, 1.9, &
                                      1.8, 1.6, 1.4, 1.3, 1.1, 0.9, 0.7, 0.5, 0.5  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER184_EAST_EUROPE_PASTURES
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER185_UKRAINIAN_PASTURES
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 185               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.6, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.3, &
                                      1.4, 1.6, 1.9, 2.1, 2.4, 2.4, 2.5, 2.5, 2.5, &
                                      2.4, 2.4, 2.4, 2.3, 2.3, 2.2, 2.2, 2.1, 1.9, &
                                      1.8, 1.6, 1.5, 1.3, 1.2, 1.0, 0.9, 0.7, 0.6  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER185_UKRAINIAN_PASTURES
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER186_SUBPOLAR_PASTURES
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 186               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.5, 0.5, 0.5, 0.6, 0.6, 0.7, 0.9, 1.0, 1.1, &
                                      1.2, 1.3, 1.7, 2.0, 2.4, 2.6, 2.8, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 2.9, 2.9, 2.7, 2.6, 2.4, 2.1, &
                                      1.9, 1.6, 1.4, 1.3, 1.1, 0.9, 0.7, 0.5, 0.5  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER186_SUBPOLAR_PASTURES
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER187_SPANISH_COMPLEX
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 187               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.0, 1.0, 1.1, 1.3, 1.4, 1.4, 1.5, 1.5, 1.5, &
                                      1.5, 1.5, 1.5, 1.4, 1.4, 1.4, 1.3, 1.3, 1.2, &
                                      1.2, 1.1, 1.1, 1.1, 1.1, 1.1, 1.0, 1.0, 1.0, &
                                      1.1, 1.1, 1.1, 1.1, 1.1, 1.1, 1.1, 1.1, 1.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 1.0, 1.0, 1.1, 1.3, 1.4, 1.4, 1.5, 1.5, 1.5, &
                                      1.5, 1.5, 1.5, 1.4, 1.4, 1.4, 1.3, 1.3, 1.2, &
                                      1.2, 1.1, 1.1, 1.1, 1.1, 1.1, 1.0, 1.0, 1.0, &
                                      1.1, 1.1, 1.1, 1.1, 1.1, 1.1, 1.1, 1.1, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.1
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.9
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER187_SPANISH_COMPLEX
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER188_MEDITER_COMPLEX
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 188               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.5, 1.5, 1.7, 1.8, 2.0, 2.2, 2.3, 2.5, 2.6, &
                                      2.7, 2.8, 2.9, 2.9, 3.0, 2.7, 2.4, 2.1, 2.1, &
                                      2.0, 2.0, 2.0, 1.9, 1.9, 1.9, 1.9, 1.9, 1.8, &
                                      1.8, 1.7, 1.6, 1.6, 1.5, 1.5, 1.5, 1.5, 1.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 1.5, 1.5, 1.7, 1.8, 2.0, 2.2, 2.3, 2.5, 2.6, &
                                      2.7, 2.8, 2.9, 2.9, 3.0, 2.7, 2.4, 2.1, 2.1, &
                                      2.0, 2.0, 2.0, 1.9, 1.9, 1.9, 1.9, 1.9, 1.8, &
                                      1.8, 1.7, 1.6, 1.6, 1.5, 1.5, 1.5, 1.5, 1.5  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.1
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.9
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER188_MEDITER_COMPLEX
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER189_TEMPERATE_COMPLEX
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 189               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 0.6, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.7, 1.9, &
                                      2.1, 2.3, 2.7, 3.0, 3.4, 3.4, 3.5, 3.5, 3.5, &
                                      3.4, 3.4, 3.3, 3.3, 3.2, 3.1, 3.1, 3.0, 2.8, &
                                      2.7, 2.5, 2.2, 1.9, 1.6, 1.3, 1.0, 0.7, 0.6  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.6, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.7, 1.9, &
                                      2.1, 2.3, 2.7, 3.0, 3.4, 3.4, 3.5, 3.5, 3.5, &
                                      3.4, 3.4, 3.3, 3.3, 3.2, 3.1, 3.1, 3.0, 2.8, &
                                      2.7, 2.5, 2.2, 1.9, 1.6, 1.3, 1.0, 0.7, 0.6  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.1
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.9
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER189_TEMPERATE_COMPLEX
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER190_FRENCH_COMPLEX
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 190               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.5, 1.5, 1.7, 1.8, 2.0, 2.3, 2.6, 2.9, 3.1, &
                                      3.4, 3.6, 3.7, 3.9, 4.0, 3.9, 3.9, 3.8, 3.7, &
                                      3.7, 3.6, 3.6, 3.5, 3.5, 3.4, 3.4, 3.3, 3.2, &
                                      3.0, 2.9, 2.5, 2.2, 1.8, 1.7, 1.6, 1.5, 1.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 1.5, 1.5, 1.7, 1.8, 2.0, 2.3, 2.6, 2.9, 3.1, &
                                      3.4, 3.6, 3.7, 3.9, 4.0, 3.9, 3.9, 3.8, 3.7, &
                                      3.7, 3.6, 3.6, 3.5, 3.5, 3.4, 3.4, 3.3, 3.2, &
                                      3.0, 2.9, 2.5, 2.2, 1.8, 1.7, 1.6, 1.5, 1.5  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.1
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.9
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER190_FRENCH_COMPLEX
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER191_BALKAN_COMPLEX
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 191               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 0.6, 0.5, 0.7, 1.0, 1.2, 1.3, 1.3, 1.4, 1.5, &
                                      1.7, 1.8, 2.2, 2.5, 2.9, 2.9, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 2.9, 2.9, 2.9, 2.8, 2.8, 2.6, &
                                      2.3, 2.1, 1.8, 1.6, 1.3, 1.1, 0.9, 0.7, 0.6  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.6, 0.5, 0.7, 1.0, 1.2, 1.3, 1.3, 1.4, 1.5, &
                                      1.7, 1.8, 2.2, 2.5, 2.9, 2.9, 3.0, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 2.9, 2.9, 2.9, 2.8, 2.8, 2.6, &
                                      2.3, 2.1, 1.8, 1.6, 1.3, 1.1, 0.9, 0.7, 0.6  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.1
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.9
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER191_BALKAN_COMPLEX
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER192_MEDITER_CW
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 192               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 2.1, 2.1, 2.2, 2.2, 2.3, 2.4, 2.4, 2.5, 2.6, &
                                      2.6, 2.7, 3.1, 3.6, 4.0, 4.0, 3.9, 3.9, 3.8, &
                                      3.8, 3.7, 3.7, 3.6, 3.6, 3.6, 3.5, 3.5, 3.4, &
                                      3.3, 3.2, 2.9, 2.6, 2.3, 2.2, 2.1, 2.0, 2.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.7, 0.8, 1.0, 1.1, 1.3, 1.5, 1.6, 1.8, 1.9, &
                                      2.0, 2.1, 2.2, 2.4, 2.5, 2.1, 1.8, 1.4, 1.3, &
                                      1.1, 1.0, 0.9, 0.9, 0.8, 0.8, 0.7, 0.7, 0.7, &
                                      0.7, 0.7, 0.7, 0.6, 0.6, 0.6, 0.5, 0.5, 0.6  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.4
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.6
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER192_MEDITER_CW
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER193_TEMPERATE_CW
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 193               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.1, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, &
                                      2.5, 2.7, 3.3, 3.8, 4.4, 4.4, 4.5, 4.5, 4.5, &
                                      4.4, 4.4, 4.3, 4.2, 4.1, 4.1, 4.0, 4.0, 3.8, &
                                      3.5, 3.3, 3.0, 2.6, 2.3, 1.9, 1.6, 1.2, 1.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.5, 0.5, 0.7, 0.9, 1.1, 1.3, 1.4, 1.6, 1.9, &
                                      2.1, 2.4, 2.9, 3.3, 3.8, 3.9, 3.9, 4.0, 3.8, &
                                      3.7, 3.5, 3.3, 3.1, 2.9, 2.8, 2.8, 2.7, 2.6, &
                                      2.4, 2.3, 2.0, 1.8, 1.5, 1.2, 0.9, 0.6, 0.6  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.4
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.6
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER193_TEMPERATE_CW
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER194_FRENCH_CW
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 194               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.6, 1.5, 1.7, 1.8, 2.0, 2.2, 2.5, 2.7, 3.0, &
                                      3.2, 3.5, 3.7, 3.8, 4.0, 4.0, 3.9, 3.9, 3.9, &
                                      3.8, 3.8, 3.7, 3.7, 3.6, 3.5, 3.5, 3.4, 3.4, &
                                      3.3, 3.3, 2.9, 2.5, 2.1, 2.0, 1.9, 1.8, 1.7  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.5, 0.5, 0.7, 1.0, 1.2, 1.5, 1.7, 2.0, 2.3, &
                                      2.7, 3.0, 3.3, 3.7, 4.0, 3.9, 3.7, 3.6, 3.5, &
                                      3.3, 3.2, 3.1, 2.9, 2.8, 2.8, 2.8, 2.8, 2.6, &
                                      2.5, 2.3, 1.9, 1.4, 1.0, 0.9, 0.7, 0.6, 0.6  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.4
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.6
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER194_FRENCH_CW
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER195_BALKAN_CW
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 195               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.0, 1.0, 1.1, 1.2, 1.3, 1.4, 1.6, 1.7, 1.8, &
                                      1.8, 1.9, 2.6, 3.2, 3.9, 3.9, 4.0, 4.0, 4.0, &
                                      3.9, 3.9, 3.9, 3.8, 3.8, 3.8, 3.7, 3.7, 3.4, &
                                      3.2, 2.9, 2.5, 2.2, 1.8, 1.6, 1.3, 1.1, 1.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.4, 0.3, 0.5, 0.6, 0.8, 1.0, 1.3, 1.5, 1.7, &
                                      1.9, 2.1, 2.5, 2.8, 3.2, 3.3, 3.4, 3.5, 3.5, &
                                      3.4, 3.4, 3.3, 3.3, 3.2, 3.1, 3.1, 3.0, 2.7, &
                                      2.4, 2.1, 1.8, 1.6, 1.3, 1.0, 0.8, 0.5, 0.4  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.4
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.6
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER195_BALKAN_CW
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER196_SPANISH_CW
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 196               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.5, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.7, 1.8, &
                                      1.9, 2.0, 1.9, 1.9, 1.8, 1.7, 1.5, 1.4, 1.3, &
                                      1.1, 1.0, 0.9, 0.9, 0.8, 0.8, 0.8, 0.8, 0.8, &
                                      0.7, 0.7, 0.6, 0.6, 0.5, 0.5, 0.5, 0.5, 0.5  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 0.4
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.6
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER196_SPANISH_CW
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER197_BALTIC_CW
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 197               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 2.0, 2.0, 2.1, 2.3, 2.4, 2.5, 2.7, 2.8, 2.9, &
                                      3.0, 3.1, 3.4, 3.8, 4.1, 4.3, 4.5, 4.7, 4.8, &
                                      4.9, 5.0, 5.0, 4.9, 4.9, 4.8, 4.6, 4.5, 4.2, &
                                      3.8, 3.5, 3.3, 3.0, 2.8, 2.5, 2.3, 2.0, 2.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.2, 0.3, 0.4, 0.4, 0.5, 0.7, 0.8, 1.0, 1.2, &
                                      1.3, 1.5, 2.0, 2.5, 3.0, 3.3, 3.7, 4.0, 3.8, &
                                      3.7, 3.5, 3.3, 3.2, 3.0, 2.8, 2.7, 2.5, 2.0, &
                                      1.5, 1.0, 0.8, 0.7, 0.5, 0.4, 0.2, 0.1, 0.2  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 0.4
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.6
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER197_BALTIC_CW
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER198_AGRO_FORESTRY_AREAS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 198               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 2.2, 2.3, 2.3, 2.4, 2.4, 2.4, 2.5, 2.5, 2.3, &
                                      2.2, 2.0, 1.9, 1.9, 1.8, 1.7, 1.7, 1.6, 1.5, &
                                      1.4, 1.3, 1.2, 1.2, 1.1, 1.1, 1.0, 1.0, 1.2, &
                                      1.4, 1.6, 1.7, 1.7, 1.8, 1.9, 2.0, 2.1, 2.2  /) 
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 2.2, 2.3, 2.3, 2.4, 2.4, 2.4, 2.5, 2.5, 2.3, &
                                      2.2, 2.0, 1.9, 1.9, 1.8, 1.7, 1.7, 1.6, 1.5, &
                                      1.4, 1.3, 1.2, 1.2, 1.1, 1.1, 1.0, 1.0, 1.2, &
                                      1.4, 1.6, 1.7, 1.7, 1.8, 1.9, 2.0, 2.1, 2.2  /) 
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 2.2, 2.3, 2.3, 2.4, 2.4, 2.4, 2.5, 2.5, 2.3, &
                                      2.2, 2.0, 1.9, 1.9, 1.8, 1.7, 1.7, 1.6, 1.5, &
                                      1.4, 1.3, 1.2, 1.2, 1.1, 1.1, 1.0, 1.0, 1.2, &
                                      1.4, 1.6, 1.7, 1.7, 1.8, 1.9, 2.0, 2.1, 2.2  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.3
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.4
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 0.3
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER198_AGRO_FORESTRY_AREAS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER199_SPANISH_BF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 199               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.6, 1.5, 1.6, 1.8, 1.9, 2.0, 2.1, 2.2, 2.3, &
                                      2.4, 2.5, 2.5, 2.5, 2.5, 2.5, 2.5, 2.5, 2.4, &
                                      2.4, 2.3, 2.2, 2.2, 2.1, 2.1, 2.1, 2.1, 2.1, &
                                      2.0, 2.0, 1.9, 1.8, 1.7, 1.7, 1.7, 1.7, 1.6  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER199_SPANISH_BF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER200_ESTREMADURA_BF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 200               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 2.2, 2.2, 2.2, 2.3, 2.3, 2.4, 2.4, 2.5, 2.4, &
                                      2.2, 2.1, 2.0, 1.9, 1.8, 1.8, 1.8, 1.8, 1.8, &
                                      1.7, 1.7, 1.7, 1.6, 1.6, 1.6, 1.5, 1.5, 1.6, &
                                      1.7, 1.8, 1.8, 1.9, 1.9, 2.0, 2.0, 2.1, 2.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER200_ESTREMADURA_BF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER201_MEDITER_BF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 201               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 2.1, 2.1, 2.2, 2.2, 2.3, 2.4, 2.4, 2.5, 2.6, &
                                      2.6, 2.7, 3.1, 3.6, 4.0, 4.0, 3.9, 3.9, 3.8, &
                                      3.8, 3.7, 3.7, 3.6, 3.6, 3.6, 3.5, 3.5, 3.4, &
                                      3.3, 3.2, 2.9, 2.6, 2.3, 2.2, 2.1, 2.0, 2.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER201_MEDITER_BF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER202_ATLANTIC_COAST_BF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 202               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.6, 1.5, 1.7, 1.8, 2.0, 2.2, 2.5, 2.7, 3.0, &
                                      3.2, 3.5, 3.7, 3.8, 4.0, 4.0, 3.9, 3.9, 3.9, &
                                      3.8, 3.8, 3.7, 3.7, 3.6, 3.5, 3.5, 3.4, 3.4, &
                                      3.3, 3.3, 2.9, 2.5, 2.1, 2.0, 1.9, 1.8, 1.7  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER202_ATLANTIC_COAST_BF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER203_TEMPERATE_BF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 203               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.1, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, &
                                      2.5, 2.7, 3.3, 3.8, 4.4, 4.4, 4.5, 4.5, 4.5, &
                                      4.4, 4.4, 4.3, 4.2, 4.1, 4.1, 4.0, 4.0, 3.8, &
                                      3.5, 3.3, 3.0, 2.6, 2.3, 1.9, 1.6, 1.2, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER203_TEMPERATE_BF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER204_MOUNTAIN_BF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 204               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.1, 1.0, 1.1, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, &
                                      1.9, 2.0, 2.6, 3.1, 3.7, 3.8, 3.8, 3.9, 3.9, &
                                      4.0, 4.0, 4.0, 3.9, 3.9, 3.8, 3.8, 3.7, 3.5, &
                                      3.2, 3.0, 2.6, 2.3, 1.9, 1.7, 1.4, 1.2, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER204_MOUNTAIN_BF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER205_BALKAN_BF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 205               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.0, 1.0, 1.1, 1.2, 1.3, 1.4, 1.6, 1.7, 1.8, &
                                      1.8, 1.9, 2.6, 3.2, 3.9, 3.9, 4.0, 4.0, 4.0, &
                                      3.9, 3.9, 3.9, 3.8, 3.8, 3.8, 3.7, 3.7, 3.4, &
                                      3.2, 2.9, 2.5, 2.2, 1.8, 1.6, 1.3, 1.1, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER205_BALKAN_BF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER206_SUBPOLAR_BF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 206               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 0.6, 0.7, 0.7, 0.8, 0.8, 0.9, 0.9, 1.0, 1.1, &
                                      1.3, 1.4, 1.8, 2.3, 2.7, 3.1, 3.4, 3.8, 3.9, &
                                      3.9, 4.0, 4.0, 3.9, 3.9, 3.6, 3.4, 3.1, 2.8, &
                                      2.4, 2.1, 1.8, 1.5, 1.2, 1.0, 0.7, 0.5, 0.6  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER206_SUBPOLAR_BF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER207_BLACK_SEA_BF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 207               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.4, 1.3, 1.2, 1.1, 1.0, 1.1, 1.2, 1.3, 1.4, &
                                      1.5, 1.6, 2.3, 3.0, 3.7, 3.8, 3.9, 4.0, 4.0, &
                                      3.9, 3.9, 3.9, 3.9, 3.9, 3.8, 3.8, 3.7, 3.4, &
                                      3.2, 2.9, 2.8, 2.6, 2.5, 2.2, 1.8, 1.5, 1.4  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER207_BLACK_SEA_BF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER208_MEDITER_PINES
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 208               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER208_MEDITER_PINES
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER209_LANDES_FOREST
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 209               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 2.0, 2.0, 2.1, 2.2, 2.3, 2.4, 2.6, 2.7, 2.9, &
                                      3.0, 3.2, 3.3, 3.4, 3.5, 3.6, 3.7, 3.8, 3.9, &
                                      3.9, 4.0, 4.0, 4.0, 4.0, 4.0, 3.9, 3.9, 3.7, &
                                      3.4, 3.2, 2.9, 2.5, 2.2, 2.2, 2.1, 2.1, 2.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER209_LANDES_FOREST
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER210_MOUNTAIN_CF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 210               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 2.0, 2.0, 2.1, 2.2, 2.3, 2.4, 2.5, 2.6, 2.6, &
                                      2.7, 2.7, 2.9, 3.1, 3.3, 3.4, 3.4, 3.5, 3.5, &
                                      3.5, 3.5, 3.5, 3.5, 3.5, 3.5, 3.5, 3.5, 3.4, &
                                      3.3, 3.2, 3.0, 2.8, 2.6, 2.4, 2.3, 2.1, 2.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER210_MOUNTAIN_CF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER211_TEMPERATE_CF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 211               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 2.0, 2.0, 2.2, 2.4, 2.6, 2.7, 2.8, 2.9, 3.0, &
                                      3.1, 3.2, 3.5, 3.9, 4.2, 4.3, 4.4, 4.5, 4.5, &
                                      4.4, 4.4, 4.3, 4.3, 4.2, 4.0, 3.8, 3.6, 3.7, &
                                      3.9, 4.0, 3.6, 3.3, 2.9, 2.6, 2.3, 2.0, 2.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER211_TEMPERATE_CF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER212_SUBPOLAR_TAIGA
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 212               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 2.1, 2.2, 2.2, 2.2, 2.2, 2.3, 2.4, 2.5, 2.6, &
                                      2.7, 2.8, 3.1, 3.3, 3.6, 3.9, 4.3, 4.6, 4.7, &
                                      4.9, 5.0, 5.0, 4.9, 4.9, 4.7, 4.4, 4.2, 4.0, &
                                      3.7, 3.5, 3.3, 3.0, 2.8, 2.5, 2.3, 2.0, 2.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER212_SUBPOLAR_TAIGA
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER213_RUSSIAN_TAIGA
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 213               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 2.0, 2.0, 2.1, 2.3, 2.4, 2.5, 2.7, 2.8, 2.9, &
                                      3.0, 3.1, 3.4, 3.8, 4.1, 4.3, 4.5, 4.7, 4.8, &
                                      4.9, 5.0, 5.0, 4.9, 4.9, 4.8, 4.6, 4.5, 4.2, &
                                      3.8, 3.5, 3.3, 3.0, 2.8, 2.5, 2.3, 2.0, 2.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER213_RUSSIAN_TAIGA
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER214_TURKISH_CF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 214               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.3, 2.6, 2.9, 2.9, 3.0, 3.0, 3.0, &
                                      2.9, 2.9, 2.9, 2.8, 2.8, 2.8, 2.7, 2.7, 2.6, &
                                      2.5, 2.4, 2.4, 2.3, 2.3, 2.2, 2.1, 2.0, 2.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER214_TURKISH_CF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER215_MEDITER_MF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 215               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 2.1, 2.1, 2.2, 2.2, 2.3, 2.3, 2.4, 2.4, 2.4, &
                                      2.5, 2.5, 2.7, 2.8, 3.0, 3.0, 2.9, 2.9, 2.9, &
                                      2.9, 2.9, 2.9, 2.8, 2.8, 2.8, 2.8, 2.8, 2.7, &
                                      2.7, 2.6, 2.4, 2.3, 2.1, 2.1, 2.0, 2.0, 2.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 2.1, 2.1, 2.2, 2.2, 2.3, 2.3, 2.4, 2.4, 2.4, &
                                      2.5, 2.5, 2.7, 2.8, 3.0, 3.0, 2.9, 2.9, 2.9, &
                                      2.9, 2.9, 2.9, 2.8, 2.8, 2.8, 2.8, 2.8, 2.7, &
                                      2.7, 2.6, 2.4, 2.3, 2.1, 2.1, 2.0, 2.0, 2.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER215_MEDITER_MF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER216_ATLANTIC_MF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 216               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 2.0, 2.0, 2.1, 2.3, 2.4, 2.6, 2.7, 2.9, 3.1, &
                                      3.2, 3.4, 3.6, 3.8, 4.0, 4.0, 4.0, 4.0, 4.0, &
                                      4.0, 4.0, 4.0, 3.9, 3.9, 3.9, 3.9, 3.9, 3.7, &
                                      3.6, 3.4, 3.1, 2.7, 2.4, 2.3, 2.1, 2.0, 2.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 2.0, 2.0, 2.1, 2.3, 2.4, 2.6, 2.7, 2.9, 3.1, &
                                      3.2, 3.4, 3.6, 3.8, 4.0, 4.0, 4.0, 4.0, 4.0, &
                                      4.0, 4.0, 4.0, 3.9, 3.9, 3.9, 3.9, 3.9, 3.7, &
                                      3.6, 3.4, 3.1, 2.7, 2.4, 2.3, 2.1, 2.0, 2.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER216_ATLANTIC_MF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER217_SUBPOLAR_MF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 217               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.0, 1.0, 1.1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, &
                                      1.8, 1.9, 2.3, 2.6, 3.0, 3.3, 3.5, 3.8, 3.9, &
                                      3.9, 4.0, 4.0, 3.9, 3.9, 3.7, 3.5, 3.3, 3.0, &
                                      2.7, 2.4, 2.2, 1.9, 1.7, 1.5, 1.2, 1.0, 1.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 1.0, 1.0, 1.1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, &
                                      1.8, 1.9, 2.3, 2.6, 3.0, 3.3, 3.5, 3.8, 3.9, &
                                      3.9, 4.0, 4.0, 3.9, 3.9, 3.7, 3.5, 3.3, 3.0, &
                                      2.7, 2.4, 2.2, 1.9, 1.7, 1.5, 1.2, 1.0, 1.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER217_SUBPOLAR_MF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER218_MOUNTAIN_MF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 218               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 2.0, 2.0, 2.1, 2.2, 2.3, 2.4, 2.5, 2.6, 2.7, &
                                      2.7, 2.8, 3.1, 3.5, 3.8, 3.9, 3.9, 4.0, 4.0, &
                                      3.9, 3.9, 3.9, 3.8, 3.8, 3.8, 3.7, 3.7, 3.6, &
                                      3.4, 3.3, 3.1, 2.9, 2.7, 2.5, 2.2, 2.0, 2.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 2.0, 2.0, 2.1, 2.2, 2.3, 2.4, 2.5, 2.6, 2.7, &
                                      2.7, 2.8, 3.1, 3.5, 3.8, 3.9, 3.9, 4.0, 4.0, &
                                      3.9, 3.9, 3.9, 3.8, 3.8, 3.8, 3.7, 3.7, 3.6, &
                                      3.4, 3.3, 3.1, 2.9, 2.7, 2.5, 2.2, 2.0, 2.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER218_MOUNTAIN_MF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER219_EAST_EUROPE_MF
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 219               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.0, 1.0, 1.2, 1.3, 1.5, 1.6, 1.7, 1.8, 1.9, &
                                      2.0, 2.1, 2.6, 3.0, 3.5, 3.7, 3.8, 4.0, 4.0, &
                                      4.0, 4.0, 4.0, 3.9, 3.9, 3.8, 3.6, 3.5, 3.2, &
                                      2.9, 2.6, 2.3, 2.0, 1.7, 1.5, 1.2, 1.0, 1.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 1.0, 1.0, 1.2, 1.3, 1.5, 1.6, 1.7, 1.8, 1.9, &
                                      2.0, 2.1, 2.6, 3.0, 3.5, 3.7, 3.8, 4.0, 4.0, &
                                      4.0, 4.0, 4.0, 3.9, 3.9, 3.8, 3.6, 3.5, 3.2, &
                                      2.9, 2.6, 2.3, 2.0, 1.7, 1.5, 1.2, 1.0, 1.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER219_EAST_EUROPE_MF
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER220_MEDITER_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 220               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.4, 1.4, 1.5, 1.5, 1.6, 1.7, 1.7, 1.8, 1.8, &
                                      1.9, 1.9, 1.9, 1.9, 1.9, 1.8, 1.7, 1.6, 1.6, &
                                      1.5, 1.5, 1.5, 1.4, 1.4, 1.4, 1.4, 1.4, 1.4, &
                                      1.3, 1.3, 1.3, 1.3, 1.3, 1.3, 1.3, 1.3, 1.3  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 0.8
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 0.2
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER220_MEDITER_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER221_ATLANTIC_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 221               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.0, 1.0, 1.1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, &
                                      1.7, 1.8, 2.1, 2.3, 2.6, 2.7, 2.8, 2.9, 2.9, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 2.9, 2.9, 2.8, &
                                      2.6, 2.5, 2.2, 2.0, 1.7, 1.5, 1.3, 1.1, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER221_ATLANTIC_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER222_BALKAN_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 222               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.0, 1.0, 1.1, 1.2, 1.3, 1.3, 1.4, 1.4, 1.5, &
                                      1.7, 1.8, 2.2, 2.5, 2.9, 2.9, 3.0, 3.0, 3.0, &
                                      2.9, 2.9, 2.9, 2.8, 2.8, 2.8, 2.7, 2.7, 2.5, &
                                      2.3, 2.1, 1.9, 1.7, 1.5, 1.3, 1.2, 1.0, 1.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER222_BALKAN_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER223_ESTREMADURA_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 223               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 2.8, 2.8, 2.9, 2.9, 3.0, 3.0, 3.0, 3.0, 2.9, &
                                      2.7, 2.6, 2.5, 2.5, 2.4, 2.4, 2.4, 2.4, 2.3, &
                                      2.3, 2.2, 2.1, 2.1, 2.0, 2.0, 2.0, 2.0, 2.1, &
                                      2.3, 2.4, 2.5, 2.7, 2.8, 2.8, 2.8, 2.8, 2.8  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER223_ESTREMADURA_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER224_SUBPOLAR_GR
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 224               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.1, 1.1, 1.2, &
                                      1.3, 1.4, 1.5, 1.7, 1.8, 2.1, 2.3, 2.6, 2.7, &
                                      2.9, 3.0, 3.0, 3.0, 3.0, 2.9, 2.7, 2.6, 2.4, &
                                      2.2, 2.0, 1.8, 1.7, 1.5, 1.3, 1.2, 1.0, 1.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER224_SUBPOLAR_GR
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER225_TUNDRA
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 225               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4, &
                                      0.5, 0.5, 0.5, 0.6, 0.6, 0.8, 0.9, 1.1, 1.2, &
                                      1.2, 1.3, 1.3, 1.4, 1.4, 1.4, 1.3, 1.3, 1.1, &
                                      1.0, 0.8, 0.8, 0.7, 0.7, 0.6, 0.5, 0.4, 0.4  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 0.7
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 0.3
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER225_TUNDRA
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER226_TURKISH_MOORS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 226               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.0
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_C3  ) = (/ 0.4, 0.4, 0.5, 0.5, 0.6, 0.7, 0.9, 1.0, 1.1, &
                                      1.2, 1.3, 1.7, 2.1, 2.5, 2.3, 2.0, 1.8, 1.5, &
                                      1.2, 0.9, 0.7, 0.6, 0.4, 0.4, 0.4, 0.4, 0.4, &
                                      0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4  /) 
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.3, 0.3, 0.4, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, &
                                      0.9, 1.0, 1.3, 1.7, 2.0, 1.8, 1.6, 1.4, 1.2, &
                                      0.9, 0.7, 0.6, 0.4, 0.3, 0.3, 0.3, 0.3, 0.3, &
                                      0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_C3  ) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 0.4
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_C3  ) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_C3  ) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER226_TURKISH_MOORS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER227_MEDITER_MOORS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 227               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.2, 1.2, 1.2, 1.2, 1.2, 1.2, 1.3, 1.3, 1.4, &
                                      1.5, 1.6, 1.6, 1.7, 1.7, 1.7, 1.7, 1.7, 1.7, &
                                      1.7, 1.7, 1.7, 1.6, 1.6, 1.6, 1.6, 1.6, 1.5, &
                                      1.5, 1.4, 1.3, 1.3, 1.2, 1.2, 1.1, 1.1, 1.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 0.9
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER227_MEDITER_MOORS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER228_MOUNTAIN_MOORS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 228               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.9, 0.8, 0.8, 0.8, 0.8, 1.1, 1.3, 1.6, 1.6, &
                                      1.7, 1.7, 2.0, 2.2, 2.5, 2.6, 2.8, 2.9, 2.9, &
                                      3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 2.9, 2.9, 2.7, &
                                      2.5, 2.3, 2.0, 1.6, 1.3, 1.2, 1.1, 1.0, 0.9  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.0
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER228_MOUNTAIN_MOORS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER229_ATLANTIC_MOORS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 229               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 2.0, 2.0, 2.1, 2.1, 2.2, 2.3, 2.3, 2.4, 2.5, &
                                      2.6, 2.7, 2.8, 2.9, 3.0, 3.1, 3.1, 3.2, 3.2, &
                                      3.2, 3.2, 3.1, 3.1, 3.0, 2.9, 2.9, 2.8, 2.5, &
                                      2.3, 2.0, 2.1, 2.1, 2.2, 2.1, 2.1, 2.0, 2.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.0
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER229_ATLANTIC_MOORS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER230_TURKISH_SHRUBLAND
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 230               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.6, &
                                      1.7, 1.8, 2.2, 2.6, 3.0, 2.9, 2.8, 2.7, 2.6, &
                                      2.5, 2.4, 2.2, 2.0, 1.8, 1.9, 2.0, 2.1, 1.9, &
                                      1.7, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, &
                                      0.6, 0.6, 0.7, 0.9, 1.0, 1.0, 0.9, 0.9, 0.9, &
                                      0.8, 0.8, 0.7, 0.7, 0.6, 0.6, 0.7, 0.7, 0.6, &
                                      0.6, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.2
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 0.4
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 0.4
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 2.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.5
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER230_TURKISH_SHRUBLAND
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER231_MEDITER_MAQUIS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 231               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, &
                                      2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 2.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER231_MEDITER_MAQUIS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER232_MOUNTAIN_MAQUIS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 232               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 2.1, 2.0, 2.1, 2.3, 2.4, 2.5, 2.5, 2.6, 2.7, &
                                      2.7, 2.8, 2.8, 2.8, 2.8, 2.9, 2.9, 3.0, 2.9, &
                                      2.9, 2.8, 2.7, 2.7, 2.6, 2.6, 2.6, 2.6, 2.6, &
                                      2.6, 2.6, 2.6, 2.6, 2.6, 2.5, 2.5, 2.4, 2.3  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 2.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER232_MOUNTAIN_MAQUIS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER233_SPANISH_WOODLAND
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 233               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.3, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 1.9, &
                                      1.9, 1.9, 1.9, 1.9, 1.9, 1.9, 1.8, 1.8, 1.7, &
                                      1.6, 1.5, 1.4, 1.4, 1.3, 1.3, 1.3, 1.3, 1.3, &
                                      1.3, 1.3, 1.3, 1.3, 1.3, 1.3, 1.3, 1.3, 1.3  /) 
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.0, 1.0, 1.1, 1.2, 1.3, 1.4, 1.4, 1.5, 1.5, &
                                      1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.4, 1.4, 1.3, &
                                      1.3, 1.2, 1.1, 1.1, 1.0, 1.0, 1.0, 1.0, 1.0, &
                                      1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.6
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 0.2
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 0.2
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER233_SPANISH_WOODLAND
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER234_MEDITER_WOODLAND
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 234               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.9, 1.9, 2.0, 2.0, 2.1, 2.2, 2.2, 2.3, 2.4, &
                                      2.4, 2.5, 2.6, 2.8, 2.9, 2.8, 2.8, 2.7, 2.7, &
                                      2.6, 2.6, 2.6, 2.5, 2.5, 2.5, 2.5, 2.5, 2.4, &
                                      2.4, 2.3, 2.2, 2.0, 1.9, 1.9, 1.8, 1.8, 1.8  /) 
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.6, 1.6, 1.7, 1.7, 1.8, 1.9, 1.9, 2.0, 2.0, &
                                      2.1, 2.1, 2.2, 2.4, 2.5, 2.4, 2.4, 2.3, 2.3, &
                                      2.2, 2.2, 2.2, 2.1, 2.1, 2.1, 2.1, 2.1, 2.1, &
                                      2.0, 2.0, 1.9, 1.7, 1.6, 1.6, 1.5, 1.5, 1.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.6
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 0.3
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 0.1
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER234_MEDITER_WOODLAND
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER235_TEMPERATE_WOODLAND
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 235               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.1, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, &
                                      1.8, 1.9, 2.2, 2.4, 2.7, 2.8, 2.9, 3.0, 3.0, &
                                      3.0, 3.0, 2.9, 2.9, 2.8, 2.8, 2.8, 2.8, 2.6, &
                                      2.5, 2.3, 2.1, 1.8, 1.6, 1.5, 1.3, 1.2, 1.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.1, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, &
                                      1.8, 1.9, 2.2, 2.4, 2.7, 2.8, 2.9, 3.0, 3.0, &
                                      3.0, 3.0, 2.9, 2.9, 2.8, 2.8, 2.8, 2.8, 2.6, &
                                      2.5, 2.3, 2.1, 1.8, 1.6, 1.5, 1.3, 1.2, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.6
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 0.4
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER235_TEMPERATE_WOODLAND
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER236_SPARSE_VEGETATION
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 236               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 0.5, 0.5, 0.7, 0.8, 1.0, 1.2, 1.3, 1.5, 1.5, &
                                      1.5, 1.5, 1.7, 1.8, 2.0, 2.2, 2.3, 2.5, 2.5, &
                                      2.5, 2.5, 2.5, 2.5, 2.5, 2.5, 2.5, 2.5, 2.3, &
                                      2.2, 2.0, 1.7, 1.3, 1.0, 0.8, 0.7, 0.5, 0.5  /) 
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 0.2
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 0.8
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 1.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.0
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER236_SPARSE_VEGETATION
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER237_BURNT_AREAS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 237               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   1.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER237_BURNT_AREAS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER238_TEMPERATE_WETLANDS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 238               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.8
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.2
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.0, 1.0, 1.1, 1.2, 1.3, 1.4, 1.4, 1.5, 1.5, &
                                      1.6, 1.6, 2.0, 2.3, 2.7, 2.8, 2.9, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 2.9, 2.9, 2.8, 2.7, 2.6, 2.4, &
                                      2.2, 2.0, 1.8, 1.6, 1.4, 1.3, 1.1, 1.0, 1.0  /) 
!
  XDATA_LAI (ICOVER,:,NVT_PARK) = (/ 1.0, 1.0, 1.1, 1.2, 1.3, 1.4, 1.4, 1.5, 1.5, &
                                      1.6, 1.6, 2.0, 2.3, 2.7, 2.8, 2.9, 3.0, 3.0, &
                                      3.0, 3.0, 3.0, 2.9, 2.9, 2.8, 2.7, 2.6, 2.4, &
                                      2.2, 2.0, 1.8, 1.6, 1.4, 1.3, 1.1, 1.0, 1.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_PARK) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_PARK) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_PARK) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER238_TEMPERATE_WETLANDS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER239_SUBPOLAR_WETLANDS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 239               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.8
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.2
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_CONI) = (/ 0.2, 0.2, 0.3, 0.3, 0.4, 0.5, 0.5, 0.6, 0.8, &
                                      0.9, 1.1, 1.4, 1.6, 1.9, 2.2, 2.5, 2.8, 2.9, &
                                      2.9, 3.0, 3.0, 2.9, 2.9, 2.8, 2.6, 2.5, 2.2, &
                                      1.9, 1.6, 1.3, 1.1, 0.8, 0.6, 0.3, 0.1, 0.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_PARK) = (/ 0.2, 0.2, 0.3, 0.3, 0.4, 0.5, 0.5, 0.6, 0.8, &
                                      0.9, 1.1, 1.4, 1.6, 1.9, 2.2, 2.5, 2.8, 2.9, &
                                      2.9, 3.0, 3.0, 2.9, 2.9, 2.8, 2.6, 2.5, 2.2, &
                                      1.9, 1.6, 1.3, 1.1, 0.8, 0.6, 0.3, 0.1, 0.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_CONI) = 0.2
  XDATA_VEGTYPE(ICOVER,NVT_PARK) = 0.8
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_CONI) = 10.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_CONI) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_CONI) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_PARK) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_PARK) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER239_SUBPOLAR_WETLANDS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER240_PEAT_BOGS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 240               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.8
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.2
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_PARK) = (/ 1.0, 1.0, 1.1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, &
                                      1.8, 1.9, 2.1, 2.2, 2.4, 2.4, 2.5, 2.5, 2.5, &
                                      2.5, 2.5, 2.5, 2.5, 2.5, 2.5, 2.4, 2.4, 2.2, &
                                      2.0, 1.8, 1.6, 1.5, 1.3, 1.2, 1.2, 1.1, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_PARK) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_PARK) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_PARK) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER240_PEAT_BOGS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER241_SALT_MARSHES
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 241               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.5
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_GRAS) = (/ 1.0, 1.0, 1.1, 1.1, 1.2, 1.3, 1.3, 1.4, 1.5, &
                                      1.5, 1.6, 1.7, 1.7, 1.8, 1.8, 1.9, 1.9, 1.9, &
                                      2.0, 2.0, 2.0, 1.9, 1.9, 1.8, 1.8, 1.7, 1.6, &
                                      1.6, 1.5, 1.4, 1.3, 1.2, 1.2, 1.1, 1.1, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_GRAS) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_GRAS) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_GRAS) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER241_SALT_MARSHES
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER242_INTERTIDAL_FLATS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 242               ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.5
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.5
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
  XDATA_LAI (ICOVER,:,NVT_NO  ) = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &
                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_NO  ) = 0.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_NO  ) = 1.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER242_INTERTIDAL_FLATS
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER243_COASTAL_LAGOONS
!     ###########################################################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 243               ! class index
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('MODE_COVER:COVER243_COASTAL_LAGOONS',0,ZHOOK_HANDLE)
  NSEA(2) = ICOVER
!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   0.0
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  1.
  IF (LHOOK) CALL DR_HOOK('MODE_COVER:COVER243_COASTAL_LAGOONS',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER243_COASTAL_LAGOONS
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER254_TOWN_COVER
!     #########################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 254                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   1. 
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    3.1    z0 for artificial surfaces
!            --------------------------
!
  XDATA_Z0_TOWN(ICOVER) =  2.
!
!-------------------------------------------------------------------------------
!
!*    3.2    albedo for artificial surfaces
!            ------------------------------
!
!Oke 81
!
  XDATA_ALB_ROOF(ICOVER) = 0.15
!
  XDATA_ALB_ROAD(ICOVER) = 0.08
!
  XDATA_ALB_WALL(ICOVER) = 0.25
!
!-------------------------------------------------------------------------------
!
!*    3.4    emissivity for artificial surfaces
!            ----------------------------------
!
  XDATA_EMIS_ROOF(ICOVER) = 0.90
!
  XDATA_EMIS_ROAD(ICOVER) = 0.94
!
  XDATA_EMIS_WALL(ICOVER) = 0.85
!
!-------------------------------------------------------------------------------
!
!*    3.5    heat capacity for artificial surfaces
!            -------------------------------------
!
!* roof
!
!* layer 1
  XDATA_HC_ROOF(ICOVER,1) = 1.E6 * 2.11 ! Oke 87   Dense Concrete
!* layer 2
  XDATA_HC_ROOF(ICOVER,2) = 1.E6 * 0.28 ! Oke 87   Aerated Concrete
!* layer 3
  XDATA_HC_ROOF(ICOVER,3) = 1.E6 * 0.29 ! Oke 87   Insulation
!
!
!* road
!
!* layer 1
  XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.94 ! Mills 93  Asphalt
! XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_ROAD(ICOVER,2) = 1.E6 * 1.28 ! Mills 93  Dry soil
!* layer 3
  XDATA_HC_ROAD(ICOVER,3) = 1.E6 * 1.28 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_HC_WALL(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_WALL(ICOVER,2) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 3
  XDATA_HC_WALL(ICOVER,3) = 1.E6 * 0.29 ! 0ke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.6    thermal conductivity for artificial surfaces
!            --------------------------------------------
!
!* roof
!
!* layer 1
  XDATA_TC_ROOF(ICOVER,1) = 1.51   ! Oke 87    Dense Concrete
!* layer 2
  XDATA_TC_ROOF(ICOVER,2) = 0.08   ! Oke 87    Aerated Concrete
!* layer 3
  XDATA_TC_ROOF(ICOVER,3) = 0.05  ! Oke 87    Insulation
!
!
!* road
!
!* layer 1
  XDATA_TC_ROAD(ICOVER,1) = 0.7454 ! Mills 93  Asphalt
! XDATA_TC_ROAD(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_ROAD(ICOVER,2) = 0.2513 ! Mills 93  Dry soil
!* layer 3
  XDATA_TC_ROAD(ICOVER,3) = 0.2513 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_TC_WALL(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_WALL(ICOVER,2) = 0.9338 ! Mills 93  Concrete
!* layer 3
  XDATA_TC_WALL(ICOVER,3) = 0.05   ! Oke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!
!*    3.7    depth for artificial surfaces layers
!            ------------------------------------
!
!* roof
!
!* layer 1
  XDATA_D_ROOF(ICOVER,1) = 0.05  !           Dense Concrete
!* layer 2
  XDATA_D_ROOF(ICOVER,2) = 0.4   !           Aerated Concrete
!* layer 3
  XDATA_D_ROOF(ICOVER,3) = 0.1   !           Insulation
!
!
!* road
!
!* layer 1
  XDATA_D_ROAD(ICOVER,1) = 0.05  ! Mills 93  Asphalt
! XDATA_D_ROAD(ICOVER,1) = 0.025 ! Mills 93  Concrete
!* layer 2
  XDATA_D_ROAD(ICOVER,2) = 0.1   ! Mills 93  Dry soil
!* layer 3
  XDATA_D_ROAD(ICOVER,3) = 1.    !           Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_D_WALL(ICOVER,1) = 0.02  !           Concrete
!* layer 2
  XDATA_D_WALL(ICOVER,2) = 0.125 ! Mills 93  Concrete
!* layer 3
  XDATA_D_WALL(ICOVER,3) = 0.05  !           Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.8    building height
!            ---------------
!
  XDATA_BLD_HEIGHT(ICOVER) =  20.
!
!-------------------------------------------------------------------------------
!
!*    3.9    building shape
!            --------------
!
  XDATA_WALL_O_HOR(ICOVER) = 1.5
!
!-------------------------------------------------------------------------------
!
!*    3.1   building fraction
!            -----------------
!
  XDATA_BLD(ICOVER) =  0.6
!
!-------------------------------------------------------------------------------
!
!*    3.1   canyon shape
!            ------------
!
  XDATA_CAN_HW_RATIO(ICOVER) = 0.5 * XDATA_WALL_O_HOR(ICOVER) / (1.-XDATA_BLD (ICOVER))
!
!-------------------------------------------------------------------------------
!
!*    3.1   anthropogenic fluxes
!            --------------------
!
  XDATA_H_TRAFFIC  (ICOVER) = 0.
!
  XDATA_LE_TRAFFIC (ICOVER) = 0.
!
  XDATA_H_INDUSTRY (ICOVER) = 0.
!
  XDATA_LE_INDUSTRY(ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER254_TOWN_COVER
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!     ######spl
#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!option! -Nv -NO
      SUBROUTINE COVER255_MY_COVER
!     #########################
!
!!**** *COVERnnn_xxxxxxx* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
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
!!    Original    05/01/2000
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
!
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER, PARAMETER :: ICOVER = 255                ! class index
!
!
!-------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
  XDATA_TOWN   (ICOVER) =   1. 
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
  XDATA_NATURE (ICOVER) =   0.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
  XDATA_WATER  (ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
  XDATA_SEA  (ICOVER) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
  XDATA_LAI (ICOVER,:,NVT_TREE) = (/ 1.0, 1.0, 1.1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, &
                                      1.7, 1.8, 1.9, 1.9, 2.0, 2.0, 1.9, 1.9, 1.9, &
                                      1.8, 1.8, 1.8, 1.8, 1.8, 1.8, 1.8, 1.8, 1.8, &
                                      1.7, 1.7, 1.6, 1.4, 1.3, 1.2, 1.2, 1.1, 1.1  /) 
!
  XDATA_LAI (ICOVER,:,NVT_PARK) = (/ 1.0, 1.0, 1.1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, &
                                      1.7, 1.8, 1.9, 1.9, 2.0, 2.0, 1.9, 1.9, 1.9, &
                                      1.8, 1.8, 1.8, 1.8, 1.8, 1.8, 1.8, 1.8, 1.8, &
                                      1.7, 1.7, 1.6, 1.4, 1.3, 1.2, 1.2, 1.1, 1.1  /) 
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
  XDATA_VEGTYPE(ICOVER,NVT_TREE) = 0.5
  XDATA_VEGTYPE(ICOVER,NVT_PARK) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
  XDATA_H_TREE (ICOVER,NVT_TREE) = 5.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_TREE) = 2.
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_TREE) = 3.
!
!
  XDATA_ROOT_DEPTH  (ICOVER,NVT_PARK) = 1.5
!
  XDATA_GROUND_DEPTH(ICOVER,NVT_PARK) = 2.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    3.1    z0 for artificial surfaces
!            --------------------------
!
  XDATA_Z0_TOWN(ICOVER) =  2.
!
!-------------------------------------------------------------------------------
!
!*    3.2    albedo for artificial surfaces
!            ------------------------------
!
!Oke 81
!
  XDATA_ALB_ROOF(ICOVER) = 0.15
!
  XDATA_ALB_ROAD(ICOVER) = 0.08
!
  XDATA_ALB_WALL(ICOVER) = 0.25
!
!-------------------------------------------------------------------------------
!
!*    3.4    emissivity for artificial surfaces
!            ----------------------------------
!
  XDATA_EMIS_ROOF(ICOVER) = 0.90
!
  XDATA_EMIS_ROAD(ICOVER) = 0.94
!
  XDATA_EMIS_WALL(ICOVER) = 0.85
!
!-------------------------------------------------------------------------------
!
!*    3.5    heat capacity for artificial surfaces
!            -------------------------------------
!
!* roof
!
!* layer 1
  XDATA_HC_ROOF(ICOVER,1) = 1.E6 * 2.11 ! Oke 87   Dense Concrete
!* layer 2
  XDATA_HC_ROOF(ICOVER,2) = 1.E6 * 0.28 ! Oke 87   Aerated Concrete
!* layer 3
  XDATA_HC_ROOF(ICOVER,3) = 1.E6 * 0.29 ! Oke 87   Insulation
!
!
!* road
!
!* layer 1
  XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.94 ! Mills 93  Asphalt
! XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_ROAD(ICOVER,2) = 1.E6 * 1.28 ! Mills 93  Dry soil
!* layer 3
  XDATA_HC_ROAD(ICOVER,3) = 1.E6 * 1.28 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_HC_WALL(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_WALL(ICOVER,2) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 3
  XDATA_HC_WALL(ICOVER,3) = 1.E6 * 0.29 ! 0ke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.6    thermal conductivity for artificial surfaces
!            --------------------------------------------
!
!* roof
!
!* layer 1
  XDATA_TC_ROOF(ICOVER,1) = 1.51   ! Oke 87    Dense Concrete
!* layer 2
  XDATA_TC_ROOF(ICOVER,2) = 0.08   ! Oke 87    Aerated Concrete
!* layer 3
  XDATA_TC_ROOF(ICOVER,3) = 0.05  ! Oke 87    Insulation
!
!
!* road
!
!* layer 1
  XDATA_TC_ROAD(ICOVER,1) = 0.7454 ! Mills 93  Asphalt
! XDATA_TC_ROAD(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_ROAD(ICOVER,2) = 0.2513 ! Mills 93  Dry soil
!* layer 3
  XDATA_TC_ROAD(ICOVER,3) = 0.2513 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_TC_WALL(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_WALL(ICOVER,2) = 0.9338 ! Mills 93  Concrete
!* layer 3
  XDATA_TC_WALL(ICOVER,3) = 0.05   ! Oke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!
!*    3.7    depth for artificial surfaces layers
!            ------------------------------------
!
!* roof
!
!* layer 1
  XDATA_D_ROOF(ICOVER,1) = 0.05  !           Dense Concrete
!* layer 2
  XDATA_D_ROOF(ICOVER,2) = 0.4   !           Aerated Concrete
!* layer 3
  XDATA_D_ROOF(ICOVER,3) = 0.1   !           Insulation
!
!
!* road
!
!* layer 1
  XDATA_D_ROAD(ICOVER,1) = 0.05  ! Mills 93  Asphalt
! XDATA_D_ROAD(ICOVER,1) = 0.025 ! Mills 93  Concrete
!* layer 2
  XDATA_D_ROAD(ICOVER,2) = 0.1   ! Mills 93  Dry soil
!* layer 3
  XDATA_D_ROAD(ICOVER,3) = 1.    !           Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_D_WALL(ICOVER,1) = 0.02  !           Concrete
!* layer 2
  XDATA_D_WALL(ICOVER,2) = 0.125 ! Mills 93  Concrete
!* layer 3
  XDATA_D_WALL(ICOVER,3) = 0.05  !           Insulation
!
!-------------------------------------------------------------------------------
!
!*    3.8    building height
!            ---------------
!
  XDATA_BLD_HEIGHT(ICOVER) =  20.
!
!-------------------------------------------------------------------------------
!
!*    3.9    building shape
!            --------------
!
  XDATA_WALL_O_HOR(ICOVER) = 1.5
!
!-------------------------------------------------------------------------------
!
!*    3.1   building fraction
!            -----------------
!
  XDATA_BLD(ICOVER) =  0.6
!
!-------------------------------------------------------------------------------
!
!*    3.1   canyon shape
!            ------------
!
  XDATA_CAN_HW_RATIO(ICOVER) = 0.5 * XDATA_WALL_O_HOR(ICOVER) / (1.-XDATA_BLD (ICOVER))
!
!-------------------------------------------------------------------------------
!
!*    3.1   anthropogenic fluxes
!            --------------------
!
  XDATA_H_TRAFFIC  (ICOVER) = 0.
!
  XDATA_LE_TRAFFIC (ICOVER) = 0.
!
  XDATA_H_INDUSTRY (ICOVER) = 0.
!
  XDATA_LE_INDUSTRY(ICOVER) = 0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END SUBROUTINE COVER255_MY_COVER
!
!-------------------------------------------------------------------------------
!
!####################
END MODULE MODE_COVER
!####################
