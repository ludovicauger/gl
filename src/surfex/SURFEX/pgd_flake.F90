!     #########
      SUBROUTINE PGD_FLAKE (DTCO, FG, F, UG, U, USS, &
                            HPROGRAM,OECOCLIMAP,ORM_RIVER)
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
!!    04/2013, P. Le Moigne : allow limitation of lake depth
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
!
USE MODD_DATA_COVER_n, ONLY : DATA_COVER_t
USE MODD_FLAKE_GRID_n, ONLY : FLAKE_GRID_t
USE MODD_FLAKE_n, ONLY : FLAKE_t
USE MODD_SURF_ATM_GRID_n, ONLY : SURF_ATM_GRID_t
USE MODD_SURF_ATM_n, ONLY : SURF_ATM_t
USE MODD_SURF_ATM_SSO_n, ONLY : SURF_ATM_SSO_t
!
USE MODD_DATA_LAKE,      ONLY : CLAKELDB, CSTATUSLDB
USE MODD_DATA_COVER_PAR, ONLY : JPCOVER
USE MODD_SURF_PAR,       ONLY : XUNDEF
USE MODD_FLAKE_n,        ONLY : XCOVER, LCOVER, XZS, &
                                  XWATER_DEPTH  , &
                                  XWATER_FETCH  , &
                                  XT_BS         , &
                                  XDEPTH_BS     , &
                                  XEXTCOEF_WATER, &
                                  LKEEP_BAYS_A
USE MODD_PGD_GRID,       ONLY : NL
USE MODD_SURF_ATM_n,      ONLY : XSEA, XWATER,           & 
                                 NSIZE_SEA, NSIZE_WATER, &
                                 NDIM_SEA, NDIM_WATER  
 
USE MODD_FLAKE_GRID_n,  ONLY : CGRID, XGRID_PAR, XLAT, XLON, XMESH_SIZE, NDIM
!
USE MODI_ABOR1_SFX
USE MODI_GET_LUOUT
USE MODI_PGD_FIELD

USE MODI_GET_SURF_SIZE_n
USE MODI_PACK_PGD
USE MODI_PACK_SAME_RANK
USE MODI_SUM_ON_ALL_PROCS
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
!
USE MODI_TREAT_GLOBAL_LAKE_DEPTH
!
USE MODE_POS_SURF
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
USE MODI_WRITE_COVER_TEX_WATER
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!
TYPE(DATA_COVER_t), INTENT(INOUT) :: DTCO
TYPE(FLAKE_GRID_t), INTENT(INOUT) :: FG
TYPE(FLAKE_t), INTENT(INOUT) :: F
TYPE(SURF_ATM_GRID_t), INTENT(INOUT) :: UG
TYPE(SURF_ATM_t), INTENT(INOUT) :: U
TYPE(SURF_ATM_SSO_t), INTENT(INOUT) :: USS
!
CHARACTER(LEN=6),    INTENT(IN)    :: HPROGRAM     ! Type of program
LOGICAL,             INTENT(IN)    :: OECOCLIMAP
LOGICAL,             INTENT(IN)    :: ORM_RIVER    ! delete river coverage (default = false)
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER                           :: ILUOUT    ! output listing logical unit
INTEGER                           :: ILUNAM    ! namelist file logical unit
LOGICAL                           :: GFOUND    ! flag when namelist is present
INTEGER,DIMENSION(:),ALLOCATABLE  :: IWATER_STATUS
REAL, DIMENSION(NL)                :: ZDEPTH    ! physiographic field on full grid
INTEGER, DIMENSION(NL)             :: ISTATUS
INTEGER, DIMENSION(:), ALLOCATABLE :: IMASK  ! mask for packing from complete field to nature field
INTEGER                            :: ILU    ! expected physical size of full surface array
CHARACTER(LEN=6)                   :: YMASK
LOGICAL                            :: LKEEP_BAYS ! If we would like to keep bays 
                                                 ! (otherwise they are turned into lakes in ECOCLIMAP)
!
!*    0.3    Declaration of namelists
!            ------------------------
!
 CHARACTER(LEN=28)        :: YWATER_DEPTH  ! file name for water depth
 CHARACTER(LEN=28)        :: YWATER_DEPTH_STATUS  ! file name for water depth status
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
REAL                     :: XMAX_DEPTH
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
NAMELIST/NAM_DATA_FLAKE/ YWATER_DEPTH, YWATER_DEPTH_STATUS, YWATER_DEPTHFILETYPE,     &
                         XUNIF_WATER_DEPTH, YWATER_FETCH, YWATER_FETCHFILETYPE,       &
                         XUNIF_WATER_FETCH, YT_BS, YT_BSFILETYPE, XUNIF_T_BS,         &
                         YDEPTH_BS, YDEPTH_BSFILETYPE, XUNIF_DEPTH_BS,                &
                         YEXTCOEF_WATER, YEXTCOEF_WATERFILETYPE, XUNIF_EXTCOEF_WATER, &
                         LKEEP_BAYS
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PGD_FLAKE',0,ZHOOK_HANDLE)
 CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
!-------------------------------------------------------------------------------
!
!*    1.      Initializations of defaults
!             ---------------------------
!
XUNIF_WATER_DEPTH  = 10.
XUNIF_WATER_FETCH  = 1000.
XUNIF_T_BS         = 286.
XUNIF_DEPTH_BS     = 1.
XUNIF_EXTCOEF_WATER= 3.
!
YWATER_DEPTH        = '                          '
YWATER_DEPTH_STATUS = '                          '
YWATER_FETCH        = '                          '
YT_BS               = '                          '
YDEPTH_BS           = '                          '
YEXTCOEF_WATER      = '                          '
!
YWATER_DEPTHFILETYPE   = '      '
YWATER_FETCHFILETYPE   = '      '
YT_BSFILETYPE          = '      '
YDEPTH_BSFILETYPE      = '      '
YEXTCOEF_WATERFILETYPE = '      '
LKEEP_BAYS = .TRUE.
!
!-------------------------------------------------------------------------------
!
!*    2.      Reading of namelist
!             -------------------
!
 CALL OPEN_NAMELIST(HPROGRAM,ILUNAM)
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

YMASK        = 'WATER '
LKEEP_BAYS_A = LKEEP_BAYS
!-------------------------------------------------------------------------------
!
!*    5.      Water depth
!             -----------
!
!
IF (TRIM(YWATER_DEPTH)==TRIM(CLAKELDB) .AND. TRIM(YWATER_DEPTHFILETYPE)=='DIRECT') THEN
  !      
  IF (TRIM(YWATER_DEPTH_STATUS)=='') THEN
     WRITE(ILUOUT,*)'Depth Status file name not initialized'
     WRITE(ILUOUT,*)'add YWATER_DEPTH_STATUS="GlobalLakeStatus" in NAM_DATA_FLAKE'
     CALL ABOR1_SFX('PGD_FLAKE: STATUS INPUT FILE NAME NOT SET')
  ELSEIF (TRIM(YWATER_DEPTH_STATUS)==TRIM(CSTATUSLDB)) THEN
     CALL TREAT_GLOBAL_LAKE_DEPTH(HPROGRAM,ZDEPTH(:),ISTATUS(:))  
     CALL GET_SURF_SIZE_n(YMASK,NDIM)
     ALLOCATE(XWATER_DEPTH  (NDIM)) 
     ALLOCATE(IWATER_STATUS  (NDIM))       
     ALLOCATE(IMASK(NDIM))
     ILU=0
     CALL GET_SURF_MASK_n(YMASK,NDIM,IMASK,ILU,ILUOUT)
     CALL PACK_SAME_RANK(IMASK,ZDEPTH(:),XWATER_DEPTH(:))
     CALL PACK_SAME_RANK(IMASK,ISTATUS(:),IWATER_STATUS(:))
     DEALLOCATE(IMASK)
!ek_end
  ELSE
     WRITE(ILUOUT,*)'Wrong name for Depth Status file :',' expected: ',TRIM(CSTATUSLDB),' input: ',TRIM(YWATER_DEPTH_STATUS)
     CALL ABOR1_SFX('PGD_FLAKE: WRONG STATUS INPUT FILE NAME')
  ENDIF
  !
ELSE
  !
  CALL GET_SURF_SIZE_n(YMASK,NDIM)
  CALL PGD_FIELD(HPROGRAM,'water depth','WAT',YWATER_DEPTH,YWATER_DEPTHFILETYPE,XUNIF_WATER_DEPTH,XWATER_DEPTH(:))
  !
ENDIF
!
F%XWATER_DEPTH(:) = MIN (F%XWATER_DEPTH(:),XMAX_DEPTH)
WRITE(ILUOUT,*)'MAXIMUM LAKE DEPTH = ',XMAX_DEPTH
!
!-------------------------------------------------------------------------------
!
!*    6.      Wind fetch
!             ----------
!
ALLOCATE(F%XWATER_FETCH  (FG%NDIM)) 
!
CATYPE='ARI'
CALL PGD_FIELD(DTCO, UG, U, USS, &
                 HPROGRAM,'wind fetch','WAT',YWATER_FETCH,YWATER_FETCHFILETYPE,XUNIF_WATER_FETCH,F%XWATER_FETCH(:))
!
!-------------------------------------------------------------------------------
!
!*    7.      Sediments bottom temperature
!             ----------------------------
!
ALLOCATE(F%XT_BS         (FG%NDIM)) 
!
CATYPE='ARI'
CALL PGD_FIELD(DTCO, UG, U, USS, &
                 HPROGRAM,'sediments bottom temperature ','WAT',YT_BS,YT_BSFILETYPE,XUNIF_T_BS,F%XT_BS(:))
!
!-------------------------------------------------------------------------------
!
!*    8.      Depth of sediments layer
!             ------------------------
!
ALLOCATE(F%XDEPTH_BS     (FG%NDIM)) 
!
CATYPE='INV'
CALL PGD_FIELD(DTCO, UG, U, USS, &
                 HPROGRAM,'depth of sediments layer','WAT',YDEPTH_BS,YDEPTH_BSFILETYPE,XUNIF_DEPTH_BS,F%XDEPTH_BS(:))
!
!-------------------------------------------------------------------------------
!
!*    9.      Water extinction coefficient
!             ----------------------------

ALLOCATE(F%XEXTCOEF_WATER(FG%NDIM)) 
!
CATYPE='ARI'
CALL PGD_FIELD(DTCO, UG, U, USS, &
                 HPROGRAM,'water extinction coefficient','WAT', &
                 YEXTCOEF_WATER,YEXTCOEF_WATERFILETYPE,XUNIF_EXTCOEF_WATER, &
                 XEXTCOEF_WATER(:))  

!           Packing 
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
NSIZE_WATER     = COUNT(XWATER (:) > 0.0)
NSIZE_SEA       = COUNT(XSEA   (:) > 0.0)
!
NDIM_WATER     = SUM_ON_ALL_PROCS(HPROGRAM,CGRID,XWATER (:) > 0., 'DIM')
NDIM_SEA       = SUM_ON_ALL_PROCS(HPROGRAM,CGRID,XSEA   (:) > 0., 'DIM')
!
!ek_end
!
!-------------------------------------------------------------------------------
!
!*   10.     Prints of flake parameters in a tex file
!            ----------------------------------------
!
CALL WRITE_COVER_TEX_WATER
!
IF (LHOOK) CALL DR_HOOK('PGD_FLAKE',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
!
END SUBROUTINE PGD_FLAKE
