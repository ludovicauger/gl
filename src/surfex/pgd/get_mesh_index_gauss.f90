!     ###############################################################
      SUBROUTINE GET_MESH_INDEX_GAUSS(KGRID_PAR,KL,PGRID_PAR,PLAT,PLON,KINDEX,KSSO,KISSOX,KISSOY)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###############################################################
!
!!**** *GET_MESH_INDEX_GAUSS* get the grid mesh where point (lat,lon) is located
!!
!!    PURPOSE
!!    -------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson         Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    12/09/95
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_GET_MESH_INDEX_GAUSS, ONLY : XXCEN, XYCEN, XYINF, XYSUP, XXINF, XXSUP,&
                                      NNLATI, NNLOPA, XLAPO, XLOPO, XCODIL
!
USE MODE_GRIDTYPE_GAUSS
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
INTEGER,                       INTENT(IN)    :: KGRID_PAR ! size of PGRID_PAR
INTEGER,                       INTENT(IN)    :: KL        ! number of points
REAL,    DIMENSION(KGRID_PAR), INTENT(IN)    :: PGRID_PAR ! grid parameters
REAL,    DIMENSION(KL),        INTENT(IN)    :: PLAT      ! latitude of the point  (degrees)
REAL,    DIMENSION(KL),        INTENT(IN)    :: PLON      ! longitude of the point (degrees)
INTEGER, DIMENSION(KL),        INTENT(OUT)   :: KINDEX    ! index of the grid mesh where the point is
INTEGER,                       INTENT(IN)    :: KSSO      ! number of subgrid mesh in each direction
INTEGER, DIMENSION(KL),        INTENT(OUT)   :: KISSOX    ! X index of the subgrid mesh
INTEGER, DIMENSION(KL),        INTENT(OUT)   :: KISSOY    ! Y index of the subgrid mesh
!
!*    0.2    Declaration of other local variables
!            ------------------------------------
!
!
!
REAL, DIMENSION(KL)               :: ZX       ! pseudo longitude of input point
REAL, DIMENSION(KL)               :: ZY       ! pseudo latitude  of input point
INTEGER                           :: ILGRID   ! number of grid points
!
INTEGER                           :: JI       ! loop counter in x
INTEGER                           :: JJ       ! loop counter in y
INTEGER                           :: JL       ! loop counter on input points
INTEGER                           :: JGRID    ! loop counter on grid  points
!----------------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GET_MESH_INDEX_GAUSS',0,ZHOOK_HANDLE)
KINDEX = -999
KISSOX = -999
KISSOY = -999
!
IF (.NOT. ALLOCATED(NNLOPA)) THEN
!
!*    1.     Gets parameters of the projection
!            ---------------------------------
!
  CALL GET_GRIDTYPE_GAUSS(PGRID_PAR,NNLATI,KL=ILGRID)
!
  ALLOCATE(NNLOPA(NNLATI))
  ALLOCATE(XXCEN(ILGRID))
  ALLOCATE(XYCEN(ILGRID))
  CALL GET_GRIDTYPE_GAUSS(PGRID_PAR,NNLATI,XLAPO,XLOPO,XCODIL,NNLOPA(:), &
                          ILGRID,PLAT_XY=XYCEN,PLON_XY=XXCEN             )
!
!*    2.     Limits of grid meshes in x and y
!            --------------------------------
!
  ALLOCATE(XXINF(ILGRID))
  ALLOCATE(XYINF(ILGRID))
  ALLOCATE(XXSUP(ILGRID))
  ALLOCATE(XYSUP(ILGRID))
!
  CALL GAUSS_GRID_LIMITS(NNLATI,NNLOPA,XXINF,XXSUP,XYINF,XYSUP)
END IF
!
!
!*    3.     Projection of input points into pseudo coordinates
!            --------------------------------------------------
!
CALL XY_GAUSS(XLAPO,XLOPO,XCODIL,PLAT,PLON,ZY,ZX)
!
!-------------------------------------------------------------------------------
!* loop on input points
DO JL=1,KL
!-------------------------------------------------------------------------------
!
!*    5.     Localisation of the data points on (x,y) grid
!            ---------------------------------------------
!
  JGRID = 0
!* loop on grid points: latitude
  DO JJ=1,NNLATI
    !
    !* input data point is not on this circle of latitude : go to the next one
    IF (ZY(JL)<XYINF(JGRID+1) .OR. ZY(JL)>=XYSUP(JGRID+1)) THEN
      JGRID = JGRID + NNLOPA(JJ)
    ELSE
    !* input data point is not on this circle of latitude
    !* loop on longitudes
      DO JI=1,NNLOPA(JJ)
        JGRID = JGRID + 1
        !*Reshifts the longitudes with respect to center of grid mesh
        ZX(JL) = ZX(JL)+NINT((XXCEN(JGRID)-ZX(JL))/360.)*360.
        !* imput point is in this grid mesh
        IF (ZX(JL)>=XXINF(JGRID) .AND. ZX(JL)<XXSUP(JGRID)) THEN
          KINDEX(JL) = JGRID
!
!
!*    6.     Localisation of the data points on in the subgrid of this mesh
!            --------------------------------------------------------------
!
          IF (KSSO/=0) THEN
            KISSOX(JL) = 1 + INT( FLOAT(KSSO) * (ZX(JL)-XXINF(JGRID))/(XXSUP(JGRID)-XXINF(JGRID)) )
            KISSOY(JL) = 1 + INT( FLOAT(KSSO) * (ZY(JL)-XYINF(JGRID))/(XYSUP(JGRID)-XYINF(JGRID)) )
          END IF
        END IF
      END DO
    END IF
  END DO
!-------------------------------------------------------------------------------
END DO
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('GET_MESH_INDEX_GAUSS',1,ZHOOK_HANDLE)
END SUBROUTINE GET_MESH_INDEX_GAUSS
