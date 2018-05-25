!     #########
      SUBROUTINE INTERPOL_NPTS (UG, U, &
                                HPROGRAM,KLUOUT,KNPTS,KCODE,PX,PY,PFIELD,KNEAR_NBR)
!     #########################################################
!
!!**** *INTERPOL_NPTS* interpolates with ###ine f77 programs a 2D field
!!                           from all grid points valid values
!!
!!    PURPOSE
!!    -------
!!
!!    The points are all on only one grid (defined with the coordinates
!!    of all the points). The code to apply for each point is:
!!
!!    KCODE>0 : data point (with field valid for interpolation)
!!    KCODE=-1: point to ignore
!!    KCODE=0 : point to interpolate
!!
!!
!!
!!    METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson          Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    03/2004
!!    Modification
!!    B. Decharme  2014  scan all point case if gaussien grid or NHALO = 0
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
USE MODD_SURF_ATM_GRID_n, ONLY : SURF_ATM_GRID_t
USE MODD_SURF_ATM_n, ONLY : SURF_ATM_t
!
USE MODD_SURF_PAR,       ONLY : XUNDEF
!
USE MODI_GET_INTERP_HALO
USE MODI_GET_NEAR_MESHES
USE MODI_SUM_ON_ALL_PROCS
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
CHARACTER(LEN=6),      INTENT(IN)     :: HPROGRAM ! host program
INTEGER,               INTENT(IN)     :: KLUOUT   ! output listing
INTEGER,               INTENT(IN)     :: KNPTS    ! number of points to interpolate with
INTEGER,DIMENSION(:),  INTENT(INOUT)  :: KCODE    ! code for each point
                                                  ! >0 point used for interpolation
                                                  !  0 point to interpolate
                                                  ! -1 point not used
                                                  ! -2 point not used
!                                                 ! -3 if spline is no computed
!                                                 ! for this point
REAL,   DIMENSION(:),  INTENT(IN)     :: PX       ! x of each grid mesh.
REAL,   DIMENSION(:),  INTENT(IN)     :: PY       ! y of each grid mesh.
REAL,   DIMENSION(:,:),INTENT(INOUT)  :: PFIELD   ! pgd field on grid mesh.
INTEGER, INTENT(IN) :: KNEAR_NBR
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER                                     :: IL ! number of points
INTEGER                                     :: JD ! data point index
INTEGER                                     :: JS ! loop counter on data points
INTEGER                                     :: JL ! loop counter on points to initialize
INTEGER                                     :: JP, JPP ! loops counter on KNPTS
REAL :: ZDIST ! square distance between two interpolating and interpolated points
REAL, DIMENSION(0:KNPTS)                :: ZNDIST ! 3 nearest square distances
REAL, DIMENSION(0:KNPTS,SIZE(PFIELD,2)) :: ZNVAL  ! 3 corresponding field values
REAL, DIMENSION(SIZE(PFIELD,2))         :: ZSUM
!
INTEGER                          :: INEAR_NBR      ! number of points to scan
INTEGER                          :: JLIST          ! loop counter on points to interpolate
INTEGER                          :: ICOUNT         ! counter
INTEGER                          :: INPTS
INTEGER                          :: ISCAN          ! number of points to scan
INTEGER, DIMENSION(:), ALLOCATABLE :: IINDEX       ! list of index to scan
INTEGER                            :: IHALO        ! halo available
!ek_beg
INTEGER, PARAMETER :: NBOX=10 ! Number of boxes to divide the whole area
INTEGER :: JBOX, JJBOX ! Loop indexes for boxes
REAL :: ZXMIN, ZXMAX, ZYMIN, ZYMAX ! Boundaries of the area
REAL :: ZDX, ZDY ! size of boxes
REAL, DIMENSION(:), ALLOCATABLE :: ZXBOX, ZYBOX ! Boundaries of boxes
REAL :: ZXBOXPLUS, ZXBOXMINUS, ZYBOXPLUS, ZYBOXMINUS ! Additional boundaries
!ek_end
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('INTERPOL_NPTS',0,ZHOOK_HANDLE)

IL = SIZE(PFIELD,1)
!
CALL GET_INTERP_HALO(HPROGRAM,CGRID,IHALO)
!
IF(UG%CGRID=='GAUSS'.OR.IHALO==0)THEN
!
  ISIZE(:) = 1.
  ISIZE0 = SUM_ON_ALL_PROCS(HPROGRAM,UG%CGRID,ISIZE(:)==1)
!
  IINDEX_ALL(:) = 0
!        
  ISCAN_ALL = COUNT(KCODE(:)>0)
!
  JS = 0
  DO JD=1,IL
    IF (KCODE(JD)>0) THEN
      JS = JS+1
      IINDEX_ALL(JS) = JD
    END IF
  END DO 
!
ELSEIF (.NOT.ASSOCIATED(UG%NNEAR)) THEN
  ALLOCATE(UG%NNEAR(IL,KNEAR_NBR))
  UG%NNEAR(:,:) = 0
  CALL GET_NEAR_MESHES(UG%CGRID,UG%NGRID_PAR,U%NSIZE_FULL,UG%XGRID_PAR,KNEAR_NBR,UG%NNEAR)
ENDIF
!
DO JL=1,IL
  IF (KCODE(JL)/=0) CYCLE

  ZNDIST (1:KNPTS) = 1.E20
  ZNDIST (0) = 0.
  ZNVAL(0:KNPTS,:) = 0.
  !
  IF(UG%CGRID=='GAUSS'.OR.IHALO==0)THEN
    !
    IF (U%NDIM_FULL/=ISIZE0) THEN
      ! point can not be interpolated further than halo in multiprocessor run
      KCODE(JL) = -4
      CYCLE
    END IF
    INPTS     = KNPTS
    ISCAN     = ISCAN_ALL
    IINDEX(:) = IINDEX_ALL(:)
    !
  ELSE
    !
    ICOUNT = 0
    DO JD=1,KNEAR_NBR
      IF (UG%NNEAR(JL,JD)>0) THEN
        IF (KCODE(UG%NNEAR(JL,JD))>0) THEN  
          ICOUNT = ICOUNT+1
          IINDEX(ICOUNT) = UG%NNEAR(JL,JD)
        END IF
      END IF
    END DO
    !
    !IF (ICOUNT>=1) THEN
    IF (ICOUNT>=KNPTS) THEN
      ISCAN = ICOUNT
      !INPTS = MIN(ICOUNT,KNPTS)
      INPTS = KNPTS
    ELSEIF (KNEAR_NBR>=U%NDIM_FULL .AND. ICOUNT>=1) THEN
      ISCAN = ICOUNT
      INPTS = ICOUNT      
    ELSE
      KCODE(JL) = -4
      CYCLE
    END IF
    !
  END IF
  !
  DO JS=1,ISCAN
    !
    JD = IINDEX(JS)
    !
    ZDIST=  ( ( PX(JD)-PX(JL) ) ** 2 ) + ( ( PY(JD)-PY(JL) ) ** 2 )
    !
    IF ( ZDIST>ZNDIST(INPTS) ) CYCLE
    !
    DO JP = INPTS,1,-1
      !
      IF ( ZDIST>ZNDIST(JP-1) ) THEN
        !
        IF ( JP<INPTS ) THEN
          DO JPP = INPTS,JP+1,-1
            ZNDIST(JPP)  = ZNDIST(JPP-1)
            ZNVAL(JPP,:) = ZNVAL(JPP-1,:)
          ENDDO
        ENDIF
        !
        ZNDIST(JP)  = ZDIST
        ZNVAL(JP,:) = PFIELD(JD,:)
        !
        EXIT
        !
      ENDIF
      !
    ENDDO
    !
  ENDDO
  !
  ZNDIST(:) = SQRT(ZNDIST(:))
  !
  PFIELD(JL,:) = 0.
  ZSUM(:) = 0.
  DO JP = 1, INPTS 
    PFIELD(JL,:) = PFIELD(JL,:) + ZNVAL(JP,:)/ZNDIST(JP)
    ZSUM(:) = ZSUM(:) + 1./ZNDIST(JP)
  ENDDO
  PFIELD(JL,:) = PFIELD(JL,:) / ZSUM(:)
END DO

DEALLOCATE(IINDEX    )

!ek_beg: If there is any data in the domain, use the nearest neighbour method 
IF(MINVAL(KCODE).EQ.-4.AND.MAXVAL(KCODE).GT.0) THEN
  
  ALLOCATE(ZXBOX(NBOX+1))
  ALLOCATE(ZYBOX(NBOX+1))

  ZXMIN=MINVAL(PX)
  ZXMAX=MAXVAL(PX)
  ZDX=(ZXMAX-ZXMIN)/NBOX
  ZYMIN=MINVAL(PY)
  ZYMAX=MAXVAL(PY)
  ZDY=(ZYMAX-ZYMIN)/NBOX

  DO JJBOX=1,NBOX+1
   ZXBOX(JJBOX)=ZXMIN+(JJBOX-1)*ZDX
  END DO
  DO JBOX=1,NBOX+1
   ZYBOX(JBOX)=ZYMIN+(JBOX-1)*ZDY
  END DO

  DO JJBOX=1,NBOX
    SELECT CASE(JJBOX)
      CASE(1)
        ZYBOXMINUS=ZYBOX(1)
        ZYBOXPLUS=ZYBOX(2)+ZDY
      CASE(NBOX)
        ZYBOXMINUS=ZYBOX(NBOX)-ZDY
        ZYBOXPLUS=ZYBOX(NBOX+1)
      CASE DEFAULT
        ZYBOXMINUS=ZYBOX(JJBOX)-ZDY
        ZYBOXPLUS=ZYBOX(JJBOX+1)+ZDY
    END SELECT
    DO JBOX=1,NBOX
      SELECT CASE(JBOX)
        CASE(1)
          ZXBOXMINUS=ZXBOX(1)
          ZXBOXPLUS=ZXBOX(2)+ZDX
        CASE(NBOX)
          ZXBOXMINUS=ZXBOX(NBOX)-ZDX
          ZXBOXPLUS=ZXBOX(NBOX+1)
        CASE DEFAULT
          ZXBOXMINUS=ZXBOX(JBOX)-ZDX
          ZXBOXPLUS=ZXBOX(JBOX+1)+ZDX
      END SELECT
      CALL NEAREST_NEIGHBOUR(ZXBOX(JBOX),ZXBOX(JBOX+1),ZYBOX(JJBOX),ZYBOX(JJBOX+1), &
                             ZXBOXPLUS,ZXBOXMINUS,ZYBOXPLUS,ZYBOXMINUS)
    END DO
  END DO
  DEALLOCATE(ZXBOX)
  DEALLOCATE(ZYBOX)

! If some points were still missed because of being very far from others
  CALL NEAREST_NEIGHBOUR(ZXMIN,ZXMAX,ZYMIN,ZYMAX,ZXMIN,ZXMAX,ZYMIN,ZYMAX)

END IF
!ek_end
!
IF (LHOOK) CALL DR_HOOK('INTERPOL_NPTS',1,ZHOOK_HANDLE)

!ek_beg
CONTAINS
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------

SUBROUTINE NEAREST_NEIGHBOUR(PXBOXRIGHT,PXBOXLEFT,PYBOXRIGHT,PYBOXLEFT, &
                             PXBOXPLUS, PXBOXMINUS, PYBOXPLUS,PYBOXMINUS)

!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE

REAL, INTENT(IN) :: PXBOXRIGHT,PXBOXLEFT,PYBOXRIGHT,PYBOXLEFT ! Boundaries of the inner box
REAL, INTENT(IN) :: PXBOXPLUS, PXBOXMINUS, PYBOXPLUS, PYBOXMINUS ! Boundaries of the outer box

!------------------------------------------------------------------------------

INTEGER :: NDATA ! Number of points with data
INTEGER :: NNODATA ! Number of points with no data
INTEGER, DIMENSION(:,:), ALLOCATABLE :: DINDEX, NINDEX ! Matrixes of indexes
INTEGER, DIMENSION(1) :: JDISTMIN           ! Point number with a minimum distance
INTEGER :: JJL, JJP ! Additional loop indexes
REAL, DIMENSION(:,:), ALLOCATABLE   :: ZDDISTMATRIX ! Matrix of distances between points with data
                                                    ! and without data
INTEGER :: IXD(IL), IXN(IL)                         ! Indices to points with data(D), no data(N)
REAL(KIND=JPRB) :: ZHOOK_HANDLE 

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('NEAREST_NEIGHBOUR',0,ZHOOK_HANDLE)

NNODATA=0
DO JL=1,IL
  IF(PX(JL).GE.PXBOXRIGHT.AND. &
     PX(JL).LE.PXBOXLEFT.AND.  &
     PY(JL).GE.PYBOXRIGHT.AND. &
     PY(JL).LE.PYBOXLEFT) THEN
     IF(KCODE(JL).EQ.-4) THEN
       NNODATA=NNODATA+1
       IXN(NNODATA) = JL
     END IF
  END IF
END DO
IF(NNODATA.EQ.0) THEN
  IF (LHOOK) CALL DR_HOOK('NEAREST_NEIGHBOUR',1,ZHOOK_HANDLE)
  RETURN
END IF
NDATA=0
DO JL=1,IL
  IF(PX(JL).GE.PXBOXMINUS.AND. &
     PX(JL).LE.PXBOXPLUS.AND. &
     PY(JL).GE.PYBOXMINUS.AND. &
     PY(JL).LE.PYBOXPLUS) THEN
     IF(KCODE(JL).GE.0) THEN
       NDATA=NDATA+1
       IXD(NDATA) = JL
     END IF
  END IF 
END DO
IF(NDATA.EQ.0) THEN
  IF (LHOOK) CALL DR_HOOK('NEAREST_NEIGHBOUR',1,ZHOOK_HANDLE)
  RETURN
END IF
ALLOCATE (ZDDISTMATRIX(NNODATA,NDATA))
ALLOCATE (DINDEX(NNODATA,NDATA))
ALLOCATE (NINDEX(NNODATA,NDATA))
!$OMP PARALLEL PRIVATE(JJP,JJL,JP,JL,JDISTMIN)
!$OMP DO
DO JJP=1,NDATA
  JJL = IXD(JJP)
  DO JP=1,NNODATA
    JL = IXN(JP)
    ZDDISTMATRIX(JP,JJP) = ( ( PX(JJL)-PX(JL) ) ** 2 ) + &
                           ( ( PY(JJL)-PY(JL) ) ** 2 ) 
    DINDEX(JP,JJP) = JJL
    NINDEX(JP,JJP) = JL   
  END DO
END DO
!$OMP END DO
!$OMP DO
DO JP=1,NNODATA
  JDISTMIN=MINLOC(ZDDISTMATRIX(JP,:))
  JJP=JDISTMIN(1)
  PFIELD(NINDEX(JP,JJP),:) = PFIELD(DINDEX(JP,JJP),:)
  KCODE(NINDEX(JP,JJP)) = 0
END DO
!$OMP END DO
!$OMP END PARALLEL
DEALLOCATE (ZDDISTMATRIX)
DEALLOCATE (NINDEX)
DEALLOCATE (DINDEX)

IF (LHOOK) CALL DR_HOOK('NEAREST_NEIGHBOUR',1,ZHOOK_HANDLE)

END SUBROUTINE NEAREST_NEIGHBOUR
!ek_end
!------------------------------------------------------------------------------
!
END SUBROUTINE INTERPOL_NPTS
