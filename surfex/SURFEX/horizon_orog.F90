!     #########
      SUBROUTINE HORIZON_OROG
!     #########################
!
!!*HORIZON_OROG  computes the horizon and SVF from orography
!!
!!
!!    METHOD
!!    ------
!!    See Senkova et al, 2007
!!   
!!    AUTHOR
!!    ------
!!
!!    A.Mary        Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    24/03/2015
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODI_GET_MESH_DIM
USE MODI_GET_GRID_DIM
!
USE MODD_CSTS,           ONLY : XPI
USE MODD_SURF_PAR,       ONLY : XUNDEF
USE MODD_PGDWORK,        ONLY : XHALORADIUS
USE MODD_PGD_GRID,       ONLY : NL, CGRID, XGRID_PAR, NGRID_PAR
USE MODD_SURF_ATM_GRID_n, ONLY : XMESH_SIZE, XLAT, XLON
USE MODD_SURF_ATM_SSO_n,  ONLY : XSVF, XHMINS_DIR, XHMAXS_DIR, NSECTORS, XAVG_ZS
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*    0.1    Declaration of dummy arguments
!            ------------------------------
!
!
!*    0.2    Declaration of indexes
!            ----------------------
!
INTEGER :: JL                             ! loop index on grid meshs
INTEGER, DIMENSION(NSECTORS) :: IC           ! counting index
INTEGER                      :: JI,JJ,JK,II,IJ,IIND  ! indexes
!
!*    0.3    Declaration of working arrays
!            -----------------------------
!
INTEGER                           :: IIMAX   ! X-size of grid
INTEGER                           :: IJMAX   ! Y-size of grid
LOGICAL                           :: LLRECT  ! rectangular grid
INTEGER                           :: IRADIUS ! radius of halo in number of gridpoints
INTEGER, DIMENSION(:),ALLOCATABLE :: IHALO   ! index of points in halo
REAL, DIMENSION(:),ALLOCATABLE    :: ZHALO   ! distance of points in halo
REAL, DIMENSION(NL)          :: ZDX          ! grid mesh size in x direction
REAL, DIMENSION(NL)          :: ZDY          ! grid mesh size in y direction
REAL, DIMENSION(NL)          :: ZLON     ! longitude of the gridpoints (rad)
REAL, DIMENSION(NL)          :: ZLAT     ! latitude of the gridpoints (rad)
REAL                         :: ZCOSLAT      ! local variable
REAL                         :: ZSINLAT      ! local variable
REAL                         :: ZDIR         ! local variable (direction in halo)
REAL                         :: ZDIST        ! local variable (distance in halo)
INTEGER                      :: ICOUNT       ! number of gridpoints actually in halo
REAL, DIMENSION(0:359)       :: ZLH          ! subgrid local horizon 
LOGICAL, DIMENSION(0:359)    :: LLH          ! indicator for ZLH having been filled or not
INTEGER                      :: IDIR_TOUCHED ! number of angles "touched" by one gridpoint in halo
REAL, DIMENSION(NSECTORS)    :: ZLHAVG       ! avg local horizon by sector
INTEGER, DIMENSION(NSECTORS) :: ILHAVG       ! counter for averaging
REAL, DIMENSION(NSECTORS)    :: ZLHMIN       ! min local horizon by sector
REAL, DIMENSION(NSECTORS)    :: ZLHMAX       ! max local horizon by sector

REAL                         :: ZM           ! local subscale M derivatives
REAL                         :: ZK           ! local subscale K derivatives
REAL                         :: ZL           ! local subscale L derivatives
REAL                         :: ZD           ! local subscale D derivatives
                                             ! cf. Senkova & Rontu 2013
REAL                         :: ZASPECT      ! local direction 
REAL, DIMENSION(NSECTORS,2)  :: ZSECTORS     ! aspect sectors delimitation :
                                             ! sector 1 being centered on North,
                                             ! with clockwise sense
REAL                         :: ZSECTOR_ANGLE! angle of one sector

!
!*    0.4    Declaration of other local variables
!            ------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!----------------------------------------------------------------------------
!
!*    1.     Initializations
!            ---------------
!
IF (LHOOK) CALL DR_HOOK('FSSO',0,ZHOOK_HANDLE)

CALL GET_MESH_DIM(CGRID,NGRID_PAR,NL,XGRID_PAR,ZDX,ZDY,XMESH_SIZE)
CALL GET_GRID_DIM(CGRID,NGRID_PAR,XGRID_PAR,LLRECT,IIMAX,IJMAX)

! deg2radians conversions
ZLAT(:) = XLAT(:) * XPI/180.
ZLON(:) = XLON(:) * XPI/180.

! definition of sectors
ZSECTOR_ANGLE = 2.*XPI/NSECTORS
ZSECTORS(1,1) = -ZSECTOR_ANGLE/2. ! first sector is centered on 0.0 rad
ZSECTORS(1,2) = ZSECTORS(1,1) + ZSECTOR_ANGLE ! then rotate by sector
DO JI=2,NSECTORS
  ZSECTORS(JI,1) = ZSECTORS(JI-1,2)
  ZSECTORS(JI,2) = ZSECTORS(JI,1) + ZSECTOR_ANGLE
ENDDO

IRADIUS = NINT(XHALORADIUS/((MINVAL(ZDX(:))+MINVAL(ZDY(:)))/2.))
ALLOCATE(IHALO((2*IRADIUS+1)**2))
ALLOCATE(ZHALO((2*IRADIUS+1)**2))

XSVF(:) = 1.

!
!----------------------------------------------------------------------------
!
!*    2.     Loop on grid points
!            -------------------
!
DO JL=1,NL
  ! 2.1 - halo definition inspired from GET_NEAR_MESHES (CONF_PROJ),
  ! but locally only
  IRADIUS = NINT(XHALORADIUS/((ZDX(JL)+ZDY(JL))/2))
  II = MOD(JL-1,IIMAX)+1
  IJ = 1 + (JL-II)/IIMAX
  ICOUNT = 0
  DO JI=-IRADIUS,IRADIUS
    IF (II + JI > 0 .AND. II + JI <= IIMAX) THEN
      DO JJ=-IRADIUS, IRADIUS
        IF (IJ + JJ > 0 .AND. IJ + JJ <= IJMAX) THEN
          IF (JI**2 + JJ**2 < IRADIUS**2) THEN
            ICOUNT = ICOUNT + 1
            IHALO(ICOUNT) = (II+JI) + IIMAX * (IJ+JJ-1)
            ZHALO(ICOUNT) = SQRT(JI*JI*ZDX(JL)*ZDX(JL) + JJ*JJ*ZDY(JL)*ZDY(JL))
          ENDIF
        ENDIF
      ENDDO
    ENDIF
  ENDDO
  IF (.FALSE.) THEN ! we can compute subscale (NSSO)
    ! pb: how to get lon/lat of SSO subboxes ???
  ELSE ! we compute at mesh scale
    ZCOSLAT = COS(ZLAT(JL))
    ZSINLAT = SIN(ZLAT(JL))
    ZLH(:) = 0.
    LLH(:) = .FALSE.
    ! scan halo, computing horizon angle and direction
    DO JK=1,ICOUNT
      IF (XAVG_ZS(IHALO(JK)) < XUNDEF) THEN
        ZDIST = ZHALO(JK)
        IF (ZDIST > 0.1) THEN ! distance > 0.1m, not to take self point into account
          ZDIR = ATAN2(SIN(ZLON(JL)-ZLON(IHALO(JK)))*COS(ZLAT(IHALO(JK))), &
                       ZCOSLAT*SIN(ZLAT(IHALO(JK))) - ZSINLAT*COS(ZLAT(IHALO(JK)))*COS(ZLON(JL)-ZLON(IHALO(JK))))
          ! - shift to clockwise sense
          ZDIR = 2.*XPI - ZDIR
          ZDIR = MOD(ZDIR, 2*XPI)
          IIND = NINT(ZDIR*180./XPI)
          ! am: comparison between meshsize and r.dTheta, with dTheta = 1°
          ! for the point to be diffused on adjacent angles 
          IDIR_TOUCHED = NINT((ZDX(JL)+ZDY(JL))/2./(ZDIST*XPI/180))
          DO JI=IIND-IDIR_TOUCHED/2,IIND+IDIR_TOUCHED/2
            IF (JI < 0) THEN
              JJ = JI + 360
            ELSEIF (JI >= 360) THEN
              JJ = JI - 360
            ELSE
              JJ = JI
            ENDIF
            LLH(JJ) = .TRUE.
            IF (XAVG_ZS(IHALO(JK)) > XAVG_ZS(JL)) THEN
              ZLH(JJ) = MAX(ZLH(JJ), SIN(ATAN((XAVG_ZS(IHALO(JK)) - XAVG_ZS(JL))/ZDIST)))
            ENDIF
          ENDDO
        ENDIF
      ENDIF
    ENDDO
    ZLHMIN(:) = 1.1
    ZLHMAX(:) = 0.
    ZLHAVG(:) = 0.
    ILHAVG(:) = 0
    DO JI=0,359
      ! min/max local horizon by sector
      ZASPECT = JI*XPI/180.
      IF (ZASPECT >= ZSECTORS(NSECTORS,2)) THEN
        ZASPECT = ZASPECT - 2*XPI
      ENDIF
      IF (LLH(JI)) THEN
        DO JK=1,NSECTORS
          IF (ZASPECT >= ZSECTORS(JK,1) .AND. ZASPECT < ZSECTORS(JK,2)) THEN
            ZLHAVG(JK) = ZLHAVG(JK) + ZLH(JI)
            ILHAVG(JK) = ILHAVG(JK) + 1
            ZLHMIN(JK) = MIN(ZLHMIN(JK), ZLH(JI))
            ZLHMAX(JK) = MAX(ZLHMAX(JK), ZLH(JI))
            EXIT
          ENDIF
        ENDDO
      ENDIF
      !XSVF(JL) = XSVF(JL) - ZLH(JI)/360. ! SVF using angles
    ENDDO
    WHERE (ILHAVG(:)/=0)
      ZLHAVG(:) = ZLHAVG(:)/ILHAVG(:)
    END WHERE
    WHERE (ZLHMIN(:) > 1.) ZLHMIN(:) = 0.
    ! compute final SVF and A/B factors
    DO JK=1,NSECTORS
      XSVF(JL) = XSVF(JL) - ZLHAVG(JK)/NSECTORS ! SVF using sectors
      XHMINS_DIR(JL,JK) = ZLHMIN(JK)
      XHMAXS_DIR(JL,JK) = ZLHMAX(JK)
    ENDDO
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('FSSO',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE HORIZON_OROG
