!   #########################
    MODULE MODI_PREP_SNOW_EXTERN
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   #########################
!
INTERFACE
!
SUBROUTINE PREP_SNOW_EXTERN(HPROGRAM,HSURF,HFILE,HFILETYPE,KLUOUT,PFIELD)
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=8),   INTENT(IN)  :: HSURF     ! type of field
CHARACTER(LEN=28),  INTENT(IN)  :: HFILE     ! name of file
CHARACTER(LEN=6),   INTENT(IN)  :: HFILETYPE ! type of file
INTEGER,            INTENT(IN)  :: KLUOUT    ! logical unit of output listing
REAL, POINTER, DIMENSION(:,:,:) :: PFIELD    ! field to interpolate horizontally
!
END SUBROUTINE PREP_SNOW_EXTERN
!
!
END INTERFACE
!
!
END MODULE MODI_PREP_SNOW_EXTERN
!     #################################################################################
SUBROUTINE PREP_SNOW_EXTERN(HPROGRAM,HSURF,HFILE,HFILETYPE,KLUOUT,PFIELD)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################################################################################
!
!
USE MODD_TYPE_SNOW
!
USE MODI_PREP_GRID_EXTERN
USE MODI_OPEN_AUX_IO_SURF
USE MODI_CLOSE_AUX_IO_SURF
USE MODE_SNOW3L
USE MODI_INTERP_GRID
USE MODI_READ_GR_SNOW
USE MODI_READ_SURF
USE MODI_SNOW_T_WLIQ_TO_HEAT
!
USE MODD_PREP,           ONLY : CINGRID_TYPE, CINTERP_TYPE
USE MODD_PREP_SNOW,      ONLY : XGRID_SNOW, NGRID_LEVEL
USE MODD_DATA_COVER_PAR, ONLY : NVEGTYPE
USE MODD_SURF_PAR,       ONLY : XUNDEF
USE MODD_CSTS,           ONLY : XTT
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=8),   INTENT(IN)  :: HSURF     ! type of field
CHARACTER(LEN=28),  INTENT(IN)  :: HFILE     ! name of file
CHARACTER(LEN=6),   INTENT(IN)  :: HFILETYPE ! type of file
INTEGER,            INTENT(IN)  :: KLUOUT    ! logical unit of output listing
REAL,DIMENSION(:,:,:), POINTER    :: PFIELD    ! field to interpolate horizontally
!
!*      0.2    declarations of local variables
!
TYPE(SURF_SNOW)                    :: TZSNOW ! snow characteristics

REAL, DIMENSION(:,:,:), ALLOCATABLE :: ZFIELD       ! work field on input snow grid
REAL, DIMENSION(:,:,:), ALLOCATABLE :: ZFIELD_FINE  ! work field on fine snow grid
REAL, DIMENSION(:,:,:), ALLOCATABLE :: ZTEMP        ! snow temperature
REAL, DIMENSION(:,:,:), ALLOCATABLE :: ZWLIQ        ! liquid water snow pack content
REAL, DIMENSION(:,:),   ALLOCATABLE :: ZD           ! total snow depth
REAL, DIMENSION(:,:,:), ALLOCATABLE :: ZDEPTH       ! thickness of each layer (m)
REAL, DIMENSION(:,:,:), ALLOCATABLE :: ZGRID        ! normalized input grid

CHARACTER(LEN=16)                 :: YRECFM         ! record name
INTEGER                           :: IRESP          ! error return code
INTEGER                           :: IVEGTYPE       ! actual number of vegtypes
INTEGER                           :: JLAYER         ! loop on snow vertical grids
INTEGER                           :: INI
CHARACTER(LEN=4)                  :: YAREA          ! area treated ('ROOF','ROAD','VEG ')
INTEGER                           :: IPATCH         ! number of input patch
INTEGER                           :: JPATCH         ! loop on patch
!
!-------------------------------------------------------------------------------------
!
!*      1.     Preparation of IO for reading in the file
!              -----------------------------------------
!
!* Note that all points are read, even those without physical meaning.
!  These points will not be used during the horizontal interpolation step.
!  Their value must be defined as XUNDEF.
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PREP_SNOW_EXTERN',0,ZHOOK_HANDLE)
CALL OPEN_AUX_IO_SURF(HFILE,HFILETYPE,'FULL  ')
!
!-------------------------------------------------------------------------------------
!
!*      2.     Reading of grid
!              ---------------
!
CALL PREP_GRID_EXTERN(HFILETYPE,KLUOUT,CINGRID_TYPE,CINTERP_TYPE,INI)
!
!-------------------------------------------------------------------------------------
!
!*      3.     Area being treated
!              ------------------
!
YAREA = HSURF(5:8)
!
IF (YAREA=='VEG ') THEN
  IVEGTYPE = NVEGTYPE
  YRECFM = 'PATCH_NUMBER'
  CALL READ_SURF(HPROGRAM,YRECFM,IPATCH,IRESP)
ELSE
  IVEGTYPE = 1
  IPATCH   = 1
END IF
!
!-------------------------------------------------------------------------------------
!
!*      4.     Reading of snow data
!              ---------------------
!
CALL READ_GR_SNOW(HFILETYPE,TRIM(YAREA),INI,IPATCH,TZSNOW,HDIR='A')
!
!-------------------------------------------------------------------------------------
!
!*      5.     Total snow content
!              ------------------
!
SELECT CASE (HSURF(1:1))
  CASE ('W')
    ALLOCATE(ZFIELD(INI,1,IPATCH))
    ZFIELD = 0.
    DO JLAYER=1,TZSNOW%NLAYER
      ZFIELD(:,1,:) = ZFIELD(:,1,:) + TZSNOW%WSNOW(:,JLAYER,:)
    END DO
    !
    ALLOCATE(PFIELD(INI,1,IVEGTYPE))
    CALL PUT_ON_ALL_VEGTYPES(INI,1,IPATCH,IVEGTYPE,ZFIELD,PFIELD)
    DEALLOCATE(ZFIELD)
!
!-------------------------------------------------------------------------------------
!
!*      6.     Albedo
!              ------
!
  CASE ('A')
    ALLOCATE(ZFIELD(INI,1,IPATCH))
    ZFIELD(:,1,:) = TZSNOW%ALB(:,:)
    !
    ALLOCATE(PFIELD(INI,1,IVEGTYPE))
    CALL PUT_ON_ALL_VEGTYPES(INI,1,IPATCH,IVEGTYPE,ZFIELD,PFIELD)
    DEALLOCATE(ZFIELD)
!
!-------------------------------------------------------------------------------------
!
!*      7.     Total depth
!              -----------
!
  CASE ('D')
    ALLOCATE(ZDEPTH(INI,1,IPATCH))
    ZDEPTH = 0.
    DO JPATCH=1,IPATCH
      DO JLAYER=1,TZSNOW%NLAYER
        ZDEPTH(:,1,JPATCH) = ZDEPTH(:,1,JPATCH) + &
                             TZSNOW%WSNOW(:,JLAYER,JPATCH)/TZSNOW%RHO(:,JLAYER,JPATCH)
      END DO
      WHERE(TZSNOW%WSNOW(:,1,JPATCH)==XUNDEF) ZDEPTH(:,1,JPATCH)=XUNDEF
    END DO
    !
    ALLOCATE(PFIELD(INI,1,IVEGTYPE))
    CALL PUT_ON_ALL_VEGTYPES(INI,1,IPATCH,IVEGTYPE,ZDEPTH,PFIELD)
    DEALLOCATE(ZDEPTH)
!
!-------------------------------------------------------------------------------------
!
!*      8.     Density or heat profile
!              -----------------------
!
  CASE ('R','H')
    ALLOCATE(ZFIELD     (INI,TZSNOW%NLAYER,IPATCH))
    ALLOCATE(ZFIELD_FINE(INI,NGRID_LEVEL,IPATCH))

    SELECT CASE (TZSNOW%SCHEME)
      CASE ('D95','1-L','EBA')
        !* computes output physical variable
        IF (HSURF(1:1)=='R') ZFIELD(:,1,:) = TZSNOW%RHO(:,1,:)
        IF (HSURF(1:1)=='H') THEN
          ALLOCATE(ZTEMP(INI,TZSNOW%NLAYER,IPATCH))
          ALLOCATE(ZWLIQ(INI,TZSNOW%NLAYER,IPATCH))
          IF (TZSNOW%SCHEME=='D95'.OR.TZSNOW%SCHEME=='EBA') ZTEMP(:,1,:) = XTT
          IF (TZSNOW%SCHEME=='1-L') ZTEMP(:,1,:) = TZSNOW%T(:,1,:)
          ZWLIQ(:,:,:) = 0.
          CALL SNOW_T_WLIQ_TO_HEAT(ZFIELD,TZSNOW%RHO,ZTEMP,ZWLIQ)
          DEALLOCATE(ZTEMP)
          DEALLOCATE(ZWLIQ)
        END IF
        !* put profile on fine snow grid
        DO JLAYER=1,NGRID_LEVEL
          ZFIELD_FINE(:,JLAYER,:) = ZFIELD(:,1,:)
        END DO


      CASE ('3-L')
        !* input physical variable
        IF (HSURF(1:1)=='R') ZFIELD(:,:,:) = TZSNOW%RHO (:,:,:)
        IF (HSURF(1:1)=='H') ZFIELD(:,:,:) = TZSNOW%HEAT(:,:,:)
        !
        !* total depth
        ALLOCATE(ZD(INI,IPATCH))
        ZD = 0.
        DO JLAYER=1,TZSNOW%NLAYER
          ZD(:,:) = ZD(:,:) + TZSNOW%WSNOW(:,JLAYER,:)/TZSNOW%RHO(:,JLAYER,:)
        END DO
        !* input snow layer thickness
        ALLOCATE(ZDEPTH(INI,TZSNOW%NLAYER,IPATCH))
        DO JPATCH=1,IPATCH
          CALL SNOW3LGRID(ZDEPTH(:,:,JPATCH),ZD(:,JPATCH))
        END DO
        !* input normalized grid
        ALLOCATE(ZGRID(INI,TZSNOW%NLAYER,IPATCH))
        WHERE(ZD(:,:)>0.)
          ZGRID(:,1,:) = 0.5 * ZDEPTH(:,1,:) / ZD(:,:)
        ELSEWHERE
          ZGRID(:,1,:) = 0.5 / FLOAT(TZSNOW%NLAYER)
        END WHERE
        DO JLAYER = 2,TZSNOW%NLAYER
          WHERE (ZD(:,:)>0.)
            ZGRID(:,JLAYER,:) = ZGRID(:,JLAYER-1,:)                     &
                               + 0.5 * ZDEPTH(:,JLAYER-1,:) / ZD(:,:)   &
                               + 0.5 * ZDEPTH(:,JLAYER  ,:) / ZD(:,:)
          ELSEWHERE
            ZGRID(:,JLAYER,:) = (FLOAT(JLAYER)-0.5) / FLOAT(TZSNOW%NLAYER)
          END WHERE
        END DO
        DEALLOCATE(ZD)
        DEALLOCATE(ZDEPTH)
        !* interpolation of profile onto fine normalized snow grid
        DO JPATCH=1,IPATCH
          CALL INTERP_GRID(ZGRID(:,:,JPATCH),ZFIELD(:,:,JPATCH),    &
                           XGRID_SNOW(:),    ZFIELD_FINE(:,:,JPATCH))
        END DO
        DEALLOCATE(ZGRID)
    END SELECT
    !
    !* put field form patch to all vegtypes
    ALLOCATE(PFIELD(INI,NGRID_LEVEL,IVEGTYPE))
    CALL PUT_ON_ALL_VEGTYPES(INI,NGRID_LEVEL,IPATCH,IVEGTYPE,ZFIELD_FINE,PFIELD)
    DEALLOCATE(ZFIELD)
    DEALLOCATE(ZFIELD_FINE)
!
!-------------------------------------------------------------------------------------
END SELECT
!-------------------------------------------------------------------------------------
!
!*      9.     End of IO
!              ---------
!
CALL CLOSE_AUX_IO_SURF(HFILE,HFILETYPE)
!
CINTERP_TYPE='BILIN '
!
!-------------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREP_SNOW_EXTERN',1,ZHOOK_HANDLE)
END SUBROUTINE PREP_SNOW_EXTERN
