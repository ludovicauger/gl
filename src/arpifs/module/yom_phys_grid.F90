MODULE YOM_PHYS_GRID

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC TYPE_PHYS_POINT ,PHYS_GRID,DYN_GRID,DYN_SL,PHYS_SL, YPHYPOI, YDYNPOI, &
        & JPMXNEI, PHYS_GRID_STRUCT, SL_STRUCT, TYPE_DYN_POINT

!-------------------------------------------------------------------------
! Derived types for describing the coarse physics grid structure. 
!  The descriptors themselves
! (YGFL and YGFLC) can be found in module yom_ygfl.F90.
!-------------------------------------------------------------------------
! Modifications:
!  K. Yessad (Aug 2009): add missing comments.
!-------------------------------------------------------------------------

INTEGER(KIND=JPIM), PARAMETER :: JPMXNEI=36 ! maximum number of neighbouring
                                            ! points for averaging or
                                            ! interpolation

! ky: attributes RIPI0 to RIPI2 must be later replaced by RIPI(:,:) in this
!     structure to match with what I did in the SL and the observation interpolators.
TYPE PHYS_GRID_STRUCT
  INTEGER(KIND=JPIM) :: NGPTOT         ! number of physics points in the task
  INTEGER(KIND=JPIM) :: NGPTOTG        ! total number of points (global)
  INTEGER(KIND=JPIM) :: NDGSAL, NDGENL ! bounds for latitudes (local)
  INTEGER(KIND=JPIM) :: NDGSAG, NDGENG ! bounds for latitudes (global)
  INTEGER(KIND=JPIM), POINTER :: NLOENG(:) ! number of grid points on a latitude row
  REAL(KIND=JPRB), POINTER   :: RMU(:) ! mu=sin(Theta)
  REAL(KIND=JPRB), POINTER   :: RW(:)  ! Gaussian weight on computational sphere

  INTEGER(KIND=JPIM) :: NRESOL_ID     ! transformation package resolution identifier
  INTEGER(KIND=JPIM) :: NGPTOTMX      ! max(NGPTOT) on all processors
  INTEGER(KIND=JPIM) :: NSPEC2        ! 2 * number of complex spectral coefficient (local)
  INTEGER(KIND=JPIM) :: NSMAX         ! spectral truncation
  INTEGER(KIND=JPIM) :: NPTRFLOFF     ! offset for pointer to the first latitude of own a-set
                                      ! NSTA and NONL arrays, i.e. nptrfrstlatf(my_region_ns)-1
  INTEGER(KIND=JPIM) :: NUMP          ! number of spectral waves handled by this processor
  INTEGER(KIND=JPIM) :: NDLON         ! length of a row of latitude near equator
  INTEGER(KIND=JPIM) :: NDGSAH        ! 1-NSLWIDEN
  INTEGER(KIND=JPIM) :: NDGENH        ! NDGENL+NSLWIDES
  INTEGER(KIND=JPIM) :: NDGLG, NDLSUR ! number of latitude rows and its overdimensioning
  INTEGER(KIND=JPIM) :: NFRSTLOFF     ! offset for first lat of own a-set in grid-point space,
                                      ! i.e. nfrstloff=nfrstlat(my_region_ns)-1
  INTEGER(KIND=JPIM) :: NDSUR1        ! over dimensioning of NDLON for technical reasons (at least 2)
  INTEGER(KIND=JPIM) :: NDGSUR        ! number of additional rows at each pole for interpolation
  INTEGER(KIND=JPIM) :: MYFRSTACTLAT  ! first actual lat on this PE in grid-point space,
                                      ! it is nfrstlat(my_region_ns)
  INTEGER(KIND=JPIM) :: MYLSTACTLAT   ! last actual lat on this PE in grid-point space,
                                      ! it is nlstlat(my_region_ns)
  INTEGER(KIND=JPIM) :: NGPBLKS       ! number of grid point NPROMA-blocks
  INTEGER(KIND=JPIM) :: NPROMA        ! working dimension for grid-point computations

  INTEGER(KIND=JPIM), POINTER, DIMENSION(:)   :: NRGRI ! number of grid points on a latitude row
  INTEGER(KIND=JPIM), POINTER, DIMENSION(:)   :: NPTRFRSTLAT ! pointer to the first latitude of
                                                             ! each a-set in NSTA and NONL arrays
  INTEGER(KIND=JPIM), POINTER, DIMENSION(:)   :: NFRSTLAT ! first lat of each a-set in grid-point space
  INTEGER(KIND=JPIM), POINTER, DIMENSION(:)   :: NLSTLAT  ! last lat of each a-set in grid-point space
  INTEGER(KIND=JPIM), POINTER, DIMENSION(:)   :: MYMS  ! actual wave numbers handled by this processor
  INTEGER(KIND=JPIM), POINTER, DIMENSION(:)   :: NASM0 ! address in a spectral array of (m, n=m)
  INTEGER(KIND=JPIM), POINTER, DIMENSION(:,:) :: NSTA ! position of first  grid column for the latitudes on a processor
  INTEGER(KIND=JPIM), POINTER, DIMENSION(:,:) :: NONL ! number of grid columns for the latitudes on a processor
  INTEGER(KIND=JPIM), POINTER, DIMENSION(:)   :: NSTAGP ! start position of latitude data for boundary fields
  REAL(KIND=JPRB), POINTER   :: RSQM2(:)  ! SQRT(1-mu**2), i.e. cos(Theta)
  REAL(KIND=JPRB), POINTER   :: RLATIG(:) ! Theta=arcsin(mu)
  REAL(KIND=JPRB), POINTER   :: RLATI(:)  ! local version of RLATIG
  REAL(KIND=JPRB), POINTER   :: RIPI0(:), RIPI1(:), RIPI2(:) ! bi-cubic interpolation coefficients
  INTEGER(KIND=JPIM), POINTER, DIMENSION(:)   :: NPTRLSTLAT ! pointer to the last latitude of each a-set in NSTA and NONL arrays

  REAL(KIND=JPRB), POINTER :: GEMU(:)    ! sine of geographic latitude "sin(theta)"
  REAL(KIND=JPRB), POINTER :: GELAM(:)   ! geographic longitude "lambda"
  REAL(KIND=JPRB), POINTER :: GELAT(:)   ! geographic latitude "theta"
  REAL(KIND=JPRB), POINTER :: GESLO(:)   ! sine of geographic longitude "sin(lambda)"
  REAL(KIND=JPRB), POINTER :: GECLO(:)   ! cosine of geographic longitude "cos(lambda)"
  REAL(KIND=JPRB), POINTER :: GM(:)      ! mapping factor
  REAL(KIND=JPRB), POINTER :: GNORDL(:)  ! zonal comp. of unit vector directed towards geog N pole
  REAL(KIND=JPRB), POINTER :: GNORDM(:)  ! merid comp. of unit vector directed towards geog N pole
  REAL(KIND=JPRB), POINTER :: GSQM2(:)   ! cosine of geographic latitude "cos(theta)"
  REAL(KIND=JPRB), POINTER :: RCOLON(:)  ! cosine of computational longitude "cos(Lambda)"
  REAL(KIND=JPRB), POINTER :: RSILON(:)  ! sine of computational longitude "sin(Lambda)"
  REAL(KIND=JPRB), POINTER :: RINDX(:)   ! x-coordinate on plane projection
  REAL(KIND=JPRB), POINTER :: RINDY(:)   ! y-coordinate on plane projection
  REAL(KIND=JPRB), POINTER :: GAW(:)     ! Gaussian weight on geographical sphere
  INTEGER(KIND=JPIM), POINTER :: NGPLAT(:) ! (global) number of the Gaussian grid latitude
END TYPE PHYS_GRID_STRUCT

! (PHYS_GRID, DYN_GRID): contain information about the (physics, dynamics) grid.
TYPE(PHYS_GRID_STRUCT) :: PHYS_GRID, DYN_GRID 

TYPE SL_STRUCT
  ! NSLSTA: interpolation buffer start position of grid columns.
  INTEGER(KIND=JPIM),POINTER :: NSLSTA(:)
  ! NSLONL: interpolation buffer number of grid column on latitudes.
  INTEGER(KIND=JPIM),POINTER :: NSLONL(:)
  ! NSLOFF: interpolation buffer offset to start of each row in.
  INTEGER(KIND=JPIM),POINTER :: NSLOFF(:)
  ! NSLEXT: pointer that makes sure addressing of points in the east-west
  ! extension zone is correct. It also handles the half latitude shift of
  ! extension latitudes at the poles.
  INTEGER(KIND=JPIM),POINTER :: NSLEXT(:,:)
  ! NSLSENDPOS: the addresses within the interpolation buffer of point
  ! sent from this PE (computed only if NPROC>1).
  INTEGER(KIND=JPIM),POINTER :: NSLSENDPOS(:)
  ! NSLRECVPOS: the addresses within the interpolation buffer of point
  ! received on this PE (computed only if NPROC>1).
  INTEGER(KIND=JPIM),POINTER :: NSLRECVPOS(:)
  ! NSLSENDPTR: pointer to the first point for each of the PE's that has
  ! to receive interpolation halo-data from this.
  ! Used for addressing NSLSENDPOS(). Computed only if NPROC > 1.
  INTEGER(KIND=JPIM),POINTER :: NSLSENDPTR(:)
  ! NSLRECVPTR: pointer to the first point for each of the PE's that are
  ! sending interpolation halo-data to this PE.
  ! Used for addressing NSLRECVPOS(). Computed only if NPROC > 1.
  INTEGER(KIND=JPIM),POINTER :: NSLRECVPTR(:)
  ! NSLCORE: pointer to this processors core region points within the
  ! interpolation buffer.
  INTEGER(KIND=JPIM),POINTER :: NSLCORE(:)
  ! NSLCOMM: list of the processors this processor has to communicate
  ! with (computed only if NPROC>1).
  INTEGER(KIND=JPIM),POINTER :: NSLCOMM(:)

  ! NASLB1: local inner dimension of interpolation buffer.
  INTEGER(KIND=JPIM) :: NASLB1
  ! NSLPROCS: number of processors to communicate with.
  INTEGER(KIND=JPIM) :: NSLPROCS
  ! NSLRPT: dimension for NSLRECVPOS (the number of columns received
  ! from other PE's when computing the halo for interpolations).
  INTEGER(KIND=JPIM) :: NSLRPT
  ! NSLSPT: dimension for NSLSENDPOS (the number of columns sent
  ! to other PE's when computing the halo for interpolations).
  INTEGER(KIND=JPIM) :: NSLSPT
  ! NSLWIDEN,NSLWIDES,NSLWIDEE,NSLWIDEW: number of grid points required for halo
  ! (resp. north, south, east, west).
  INTEGER(KIND=JPIM) :: NSLWIDEN
  INTEGER(KIND=JPIM) :: NSLWIDES
  INTEGER(KIND=JPIM) :: NSLWIDEE
  INTEGER(KIND=JPIM) :: NSLWIDEW
END TYPE SL_STRUCT

! DYN_SL: interpolation structures used to compute and fill the halo,
! for interpolations from dynamics grid to physics grid.
TYPE(SL_STRUCT) :: DYN_SL
! PHYS_SL: interpolation structures used to compute and fill the halo,
! for interpolations from physics grid to dynamics grid.
TYPE(SL_STRUCT) :: PHYS_SL

 
TYPE TYPE_PHYS_POINT    ! Individual physics point characteristics

  INTEGER(KIND=JPIM) :: NEIGH       ! number of neighbours in the dynamics grid 
                                    ! for going from the dynamics to the physics grid
  INTEGER(KIND=JPIM), POINTER :: NL0(:)    ! indexes in the interpolation buffer of 
                                           ! the dynamics neighbours
  REAL(KIND=JPRB), POINTER   :: WGT(:)     ! weights for every neighbouring 
                                           ! dynamics point 
END TYPE TYPE_PHYS_POINT

TYPE(TYPE_PHYS_POINT),ALLOCATABLE :: YPHYPOI(:)

TYPE TYPE_DYN_POINT     ! Individual dynamics point characteristics
  INTEGER(KIND=JPIM) :: NEIGH       ! number of neighbours in the physics grid 
                                    ! for going from the physics to the dynamics grid
  INTEGER(KIND=JPIM), POINTER :: NL0(:)    ! indexes in the interpolation buffer of 
                                           ! the physics neighbours
  REAL(KIND=JPRB), POINTER   :: WGT(:)     ! weights for every neighbouring 
                                           ! physics point 
END TYPE TYPE_DYN_POINT

TYPE(TYPE_DYN_POINT),ALLOCATABLE :: YDYNPOI(:)
 
END MODULE YOM_PHYS_GRID
