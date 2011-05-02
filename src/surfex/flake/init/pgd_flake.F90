!     ########################
      MODULE MODI_PGD_FLAKE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ########################
INTERFACE
      SUBROUTINE PGD_FLAKE(HPROGRAM)
      
!
CHARACTER(LEN=6),    INTENT(IN)    :: HPROGRAM     ! Type of program
!
END SUBROUTINE PGD_FLAKE
END INTERFACE
END MODULE MODI_PGD_FLAKE
!
!
!     ##############################################################
      SUBROUTINE PGD_FLAKE(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##############################################################
!
!!**** *PGD_FLAKE* monitor for averaging and interpolations of FLAKE physiographic fields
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
!!    Original    03/2004
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_DATA_COVER_PAR, ONLY : JPCOVER
USE MODD_SURF_PAR,       ONLY : XUNDEF
USE MODD_FLAKE_n,        ONLY : XCOVER, LCOVER, XZS, &
                                XWATER_DEPTH  , &
                                XWATER_FETCH  , &
                                XT_BS         , &
                                XDEPTH_BS     , &
                                XEXTCOEF_WATER  
 
USE MODD_FLAKE_GRID_n,  ONLY : CGRID, XGRID_PAR, XLAT, XLON, XMESH_SIZE, NDIM
!
USE MODI_GET_LUOUT
USE MODI_PGD_FIELD

USE MODI_GET_SURF_SIZE_n
USE MODI_PACK_PGD
!
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST

USE MODE_POS_SURF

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
INTEGER                           :: ILUOUT    ! output listing logical unit
INTEGER                           :: ILUNAM    ! namelist file logical unit
LOGICAL                           :: GFOUND    ! flag when namelist is present

!*    0.3    Declaration of namelists
!            ------------------------
!
CHARACTER(LEN=28)        :: YWATER_DEPTH  ! file name for water depth
CHARACTER(LEN=28)        :: YWATER_FETCH
CHARACTER(LEN=28)        :: YT_BS
CHARACTER(LEN=28)        :: YDEPTH_BS
CHARACTER(LEN=28)        :: YEXTCOEF_WATER

CHARACTER(LEN=6)         :: YWATER_DEPTHFILETYPE ! water depth file type
CHARACTER(LEN=6)         :: YWATER_FETCHFILETYPE
CHARACTER(LEN=6)         :: YT_BSFILETYPE
CHARACTER(LEN=6)         :: YDEPTH_BSFILETYPE
CHARACTER(LEN=6)         :: YEXTCOEF_WATERFILETYPE

REAL                     :: XUNIF_WATER_DEPTH   ! uniform value of water depth
REAL                     :: XUNIF_WATER_FETCH
REAL                     :: XUNIF_T_BS
REAL                     :: XUNIF_DEPTH_BS
REAL                     :: XUNIF_EXTCOEF_WATER
!
NAMELIST/NAM_DATA_FLAKE/ YWATER_DEPTH, YWATER_DEPTHFILETYPE, XUNIF_WATER_DEPTH,     &
                    YWATER_FETCH, YWATER_FETCHFILETYPE, XUNIF_WATER_FETCH,          &
                    YT_BS, YT_BSFILETYPE, XUNIF_T_BS,                               &
                    YDEPTH_BS, YDEPTH_BSFILETYPE, XUNIF_DEPTH_BS,                   &
                    YEXTCOEF_WATER, YEXTCOEF_WATERFILETYPE, XUNIF_EXTCOEF_WATER
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PGD_FLAKE',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
!-------------------------------------------------------------------------------
!
!*    1.      Initializations of defaults
!             ---------------------------
!
XUNIF_WATER_DEPTH  = 20.
XUNIF_WATER_FETCH  = 1000.
XUNIF_T_BS         = 286.
XUNIF_DEPTH_BS     = 1.
XUNIF_EXTCOEF_WATER= 3.
!
YWATER_DEPTH   = '                          '
YWATER_FETCH   = '                          '
YT_BS          = '                          '
YDEPTH_BS      = '                          '
YEXTCOEF_WATER = '                          '
!
YWATER_DEPTHFILETYPE   = '      '
YWATER_FETCHFILETYPE   = '      '
YT_BSFILETYPE          = '      '
YDEPTH_BSFILETYPE      = '      '
YEXTCOEF_WATERFILETYPE = '      '

!
!-------------------------------------------------------------------------------
!
!*    2.      Reading of namelist
!             -------------------
!
CALL OPEN_NAMELIST(HPROGRAM,'SURF  ',ILUNAM)
!
CALL POSNAM(ILUNAM,'NAM_DATA_FLAKE',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUNAM,NML=NAM_DATA_FLAKE)
!
CALL CLOSE_NAMELIST(HPROGRAM,ILUNAM)
!
!-------------------------------------------------------------------------------
!
!*    3.      Coherence of options
!             --------------------
!
!-------------------------------------------------------------------------------
!
!*    4.      Number of points and packing
!             ----------------------------
!
CALL GET_SURF_SIZE_n('WATER ',NDIM)
!
ALLOCATE(LCOVER     (JPCOVER))
ALLOCATE(XCOVER     (NDIM,JPCOVER))
ALLOCATE(XZS        (NDIM))
ALLOCATE(XLAT       (NDIM))
ALLOCATE(XLON       (NDIM))
ALLOCATE(XMESH_SIZE (NDIM))
!
CALL PACK_PGD(HPROGRAM, 'WATER ',                    &
              CGRID,  XGRID_PAR,                     &
              LCOVER, XCOVER, XZS,                   &
              XLAT, XLON, XMESH_SIZE                 )
!
!-------------------------------------------------------------------------------
!
!*    5.      Water depth
!             -----------
!
ALLOCATE(XWATER_DEPTH  (NDIM)) 
!
CALL PGD_FIELD(HPROGRAM,'water depth','WAT',YWATER_DEPTH,YWATER_DEPTHFILETYPE,XUNIF_WATER_DEPTH,XWATER_DEPTH(:))
!
!-------------------------------------------------------------------------------
!
!*    6.      Wind fetch
!             ----------
!
ALLOCATE(XWATER_FETCH  (NDIM)) 
!
CALL PGD_FIELD(HPROGRAM,'wind fetch','WAT',YWATER_FETCH,YWATER_FETCHFILETYPE,XUNIF_WATER_FETCH,XWATER_FETCH(:))
!
!-------------------------------------------------------------------------------
!
!*    7.      Sediments bottom temperature
!             ----------------------------
!
ALLOCATE(XT_BS         (NDIM)) 
!
CALL PGD_FIELD(HPROGRAM,'sediments bottom temperature ','WAT',YT_BS,YT_BSFILETYPE,XUNIF_T_BS,XT_BS(:))
!
!-------------------------------------------------------------------------------
!
!*    8.      Depth of sediments layer
!             ------------------------
!
ALLOCATE(XDEPTH_BS     (NDIM)) 
!
CALL PGD_FIELD(HPROGRAM,'depth of sediments layer','WAT',YDEPTH_BS,YDEPTH_BSFILETYPE,XUNIF_DEPTH_BS,XDEPTH_BS(:))
!
!-------------------------------------------------------------------------------
!
!*    9.      Water extinction coefficient
!             ----------------------------

ALLOCATE(XEXTCOEF_WATER(NDIM)) 
!
CALL PGD_FIELD(HPROGRAM,'water extinction coefficient','WAT', &
               YEXTCOEF_WATER,YEXTCOEF_WATERFILETYPE,XUNIF_EXTCOEF_WATER, &
               XEXTCOEF_WATER(:))
!
!-------------------------------------------------------------------------------
!
!*   10.     Prints of flake parameters in a tex file
!            ----------------------------------------
!
CALL WRITE_COVER_TEX_WATER
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PGD_FLAKE',1,ZHOOK_HANDLE)
END SUBROUTINE PGD_FLAKE
