MODULE YEM_PHYS_GRID

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC TYPE_EPHYS_POINT ,EPHYS_GRID,EDYN_GRID,EDYN_SL,EPHYS_SL, YEPHYPOI, YEDYNPOI, &
        & JPMXENEI, EPHYS_GRID_STRUCT, ESL_STRUCT, TYPE_EDYN_POINT

!-------------------------------------------------------------------------
! Derived types for describing the coarse physics grid structure.
!  The descriptors themselves
! (YGFL and YGFLC) can be found in module yom_ygfl.F90.
!-------------------------------------------------------------------------
! Modifications:

INTEGER(KIND=JPIM), PARAMETER :: JPMXENEI=36 ! maximum number of neighbouring
                                            ! points for averaging or
                                            ! interpolation

TYPE EPHYS_GRID_STRUCT
  INTEGER(KIND=JPIM) :: NGPTOT_CAP          ! number of physics points in C+I in one task
  INTEGER(KIND=JPIM) :: NGPTOTG             ! number of physics points in C+I in the whole domain
  INTEGER(KIND=JPIM) :: NDGUNL, NDGUXL
  INTEGER(KIND=JPIM) :: NDGUNG, NDGUXG
  INTEGER(KIND=JPIM) :: NDLUXG, NDLUNG
  INTEGER(KIND=JPIM) :: NDLSUR, NDGSUR, NDSUR1
  REAL(KIND=JPRB), POINTER   :: GEY(:)
  REAL(KIND=JPRB), POINTER   :: GEX(:)
  REAL(KIND=JPRB), POINTER   :: Y(:)
  REAL(KIND=JPRB), POINTER   :: X(:)
  REAL(KIND=JPRB) :: EDELX, EDELY

  INTEGER(KIND=JPIM)   :: NRESOL_ID
  INTEGER(KIND=JPIM)   :: NGPTOTMX, NSPEC2, NSMAX, NMSMAX
  INTEGER(KIND=JPIM)   :: NPTRFLOFF, NUMP
  INTEGER(KIND=JPIM)   ::  NFRSTLOFF
  INTEGER(KIND=JPIM)   ::  MYFRSTACTLAT, MYLSTACTLAT
  INTEGER(KIND=JPIM)   :: NGPBLKS
  INTEGER(KIND=JPIM)   :: NPROMA

  INTEGER(KIND=JPIM), POINTER, DIMENSION(:)     :: NPTRFRSTLAT, NFRSTLAT
  INTEGER(KIND=JPIM), POINTER, DIMENSION(:)     :: NLSTLAT, MYMS, NASM0
  INTEGER(KIND=JPIM), POINTER, DIMENSION(:,:)   :: NSTA, NONL
  INTEGER(KIND=JPIM), POINTER, DIMENSION(:)     :: NPTRLSTLAT, NLOENG
  REAL(KIND=JPRB), POINTER :: GELAM(:)
  REAL(KIND=JPRB), POINTER :: GELAT(:)
  REAL(KIND=JPRB), POINTER :: GESLO(:)
  REAL(KIND=JPRB), POINTER :: GECLO(:)
  REAL(KIND=JPRB), POINTER :: GEMU(:),GSQM2(:)
  REAL(KIND=JPRB), POINTER :: GM(:)
  REAL(KIND=JPRB), POINTER :: GAW(:)
  REAL(KIND=JPRB), POINTER :: RMU(:), RSQM2(:)
  REAL(KIND=JPRB), POINTER :: RCOLON(:), RSILON(:)
END TYPE EPHYS_GRID_STRUCT

TYPE(EPHYS_GRID_STRUCT) :: EPHYS_GRID, EDYN_GRID

TYPE ESL_STRUCT
  INTEGER(KIND=JPIM),POINTER :: NSLSTA(:)
  INTEGER(KIND=JPIM),POINTER :: NSLONL(:)
  INTEGER(KIND=JPIM),POINTER :: NSLOFF(:)
  INTEGER(KIND=JPIM),POINTER :: NSLEXT(:,:)
  INTEGER(KIND=JPIM),POINTER :: NSLSENDPOS(:)
  INTEGER(KIND=JPIM),POINTER :: NSLRECVPOS(:)
  INTEGER(KIND=JPIM),POINTER :: NSLSENDPTR(:)
  INTEGER(KIND=JPIM),POINTER :: NSLRECVPTR(:)
  INTEGER(KIND=JPIM),POINTER :: NSLCORE(:)
  INTEGER(KIND=JPIM),POINTER :: NSLCOMM(:)

  INTEGER(KIND=JPIM) :: NASLB1
  INTEGER(KIND=JPIM) :: NSLPROCS
  INTEGER(KIND=JPIM) :: NSLMPBUFSZ
  INTEGER(KIND=JPIM) :: NSLRPT
  INTEGER(KIND=JPIM) :: NSLSPT
  INTEGER(KIND=JPIM) :: NSLWIDEN
  INTEGER(KIND=JPIM) :: NSLWIDES
  INTEGER(KIND=JPIM) :: NSLWIDEE
  INTEGER(KIND=JPIM) :: NSLWIDEW
END TYPE ESL_STRUCT

TYPE(ESL_STRUCT) :: EDYN_SL
TYPE(ESL_STRUCT) :: EPHYS_SL


TYPE TYPE_EPHYS_POINT    ! Individual physics point characteristics

  INTEGER(KIND=JPIM) :: NEIGH       ! number of neighbours in the dynamics grid
                                    ! for going from the dynamics to the physics grid
  INTEGER(KIND=JPIM), POINTER :: NL0(:)    ! indexes in the interpolation buffer of
                                           ! the dynamics neighbours
  REAL(KIND=JPRB), POINTER   :: WGT(:)     ! weights for every neighbouring
                                           ! dynamics point
END TYPE TYPE_EPHYS_POINT

TYPE(TYPE_EPHYS_POINT),ALLOCATABLE :: YEPHYPOI(:)

TYPE TYPE_EDYN_POINT     ! Individual dynamics point characteristics
  INTEGER(KIND=JPIM) :: NEIGH       ! number of neighbours in the physics grid
                                    ! for going from the physics to the dynamics grid
  INTEGER(KIND=JPIM), POINTER :: NL0(:)    ! indexes in the interpolation buffer of
                                           ! the physics neighbours
  REAL(KIND=JPRB), POINTER   :: WGT(:)     ! weights for every neighbouring
                                           ! physics point
END TYPE TYPE_EDYN_POINT

TYPE(TYPE_EDYN_POINT),ALLOCATABLE :: YEDYNPOI(:)

END MODULE YEM_PHYS_GRID
