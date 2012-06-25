MODULE YOMMP

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

! ----------------------------------------------------------------------
!*    variables describing distributed memory parallelization

! ---------------------------------------

!  mp_type     :  1=blocked   (MPI_SEND/RECV)
!              :  2=buffered  (MPI_BSEND/MPI_BRECV)
!              :  3=immediate (MPI_ISEND/MPI_IRECV)
!  mbx_size    :  user-provided mailbox size

!  myproc      :  logical processor id (is in the range 1 to nproc)
!  myseta      :  own processor set a (is in the range 1 to nprgpns)
!  mysetb      :  own processor set b (is in the range 1 to nprgpew)
!  my_region_ns:  own processor set a (is in the range 1 to n_regions_ns)
!  my_region_ew:  own processor set b (is in the range 1 to n_regions_ew)
!  mysetw      :  own processor set a in wave space (1..nprtrw)   
!  mysetv      :  own processor set b in wave space (1..nprtrv)    
!  mysetm      :  own processor set a in spectral space (1..nprtrm)    
!  mysetn      :  own processor set b in spectral space (1..nprtrn)    
!  mysetaf     :  own processor set a in Fourier space (is in the range
!                   1 to nprocc)
!  ngpset2pe   :  grid point space processor mapping array (n_regions_ns,n_regions_ew)
!  nslpad      :  number of pad words initialised to a huge number at either
!                 of side of the sl halo, used to trap halo problems.
!                 The default is 0. 
!  nouttype    :  type of output (post) processing to be performed
!              :  1=pbio
!              :  2=output to FDB
!              :  3=shared blocking MPI-I/O
!              :  4=shared blocking collective MPI-I/O
!              :  5=shared non-blocking MPI_I/O
!              :  6=shared non-blocking collective MPI_I/O
!  nstrin      :  number of processors required to perform input processing
!  nstrout     :  number of processors required to perform output processing
!  nwrtout     :  to be described
!  nfldin      :  number of input  fields to be buffered during distribution
!  nprcids(nproc) : array containing the process ids. It is the mapping
!                 between the process numbering in the application
!                 (from 1 to NPROC) and the numbering used by the
!                 underlying communication library.
!  ndistio(1)   : if set to 1, then fields with be written in separate files
!                (1 file per nstrout proc and per forecast term). 
!                 if set to 2, then fields with be written in separate files
!                (1 file per nstrout proc; all forecast terms in)
!  ndistio(2)   : disable write by proc #1
!  ndistio(3)   : disable field gathering on proc #1
!  ndistio(4)   : disable field compression
!  lusewrgridall     : re-create all grid point fields in one shot
!  lwrgridalltoall   : use mpi_alltoall instead of diwgrid_mod
!  lwrgridunscramble : re-order field elements after wrgridalltoall
!  lwrgridopenmp  : activation dans wrgp2fa d'openmp F par defaut 
!  ndistio     : if set to 1, then fields with be written in separate files
!                (1 file/nstrout proc).
!  lsplit      :  true - latitudes are shared between a-sets
!                 false - a latitude belongs to only one a-set
!  leq_regions :  true - use new eq_regions partitioning
!                 false - use old NPRGPNS x NPRGPEW partitioning
!  lsplitout   :  output data provided in sequential files (.true.) or
!                 in directories (.false.)
!  lsync_slcom : true: activate a barrier in SL communications
!  lsync_trans : true: activate a barrier in spectral transforms

INTEGER(KIND=JPIM),ALLOCATABLE:: NPRCIDS(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NGPSET2PE(:,:)
LOGICAL :: LSPLIT
LOGICAL :: LEQ_REGIONS
LOGICAL :: LSPLITOUT
LOGICAL :: LSYNC_SLCOM
LOGICAL :: LSYNC_TRANS

INTEGER(KIND=JPIM) :: MP_TYPE
INTEGER(KIND=JPIM) :: MBX_SIZE
INTEGER(KIND=JPIM) :: MYPROC
INTEGER(KIND=JPIM) :: MYSETA
INTEGER(KIND=JPIM) :: MYSETB
INTEGER(KIND=JPIM) :: MYSETW
INTEGER(KIND=JPIM) :: MYSETV
INTEGER(KIND=JPIM) :: MYSETM
INTEGER(KIND=JPIM) :: MYSETN
INTEGER(KIND=JPIM) :: MY_REGION_NS
INTEGER(KIND=JPIM) :: MY_REGION_EW
INTEGER(KIND=JPIM) :: NSTRIN
INTEGER(KIND=JPIM) :: NSTROUT
INTEGER(KIND=JPIM) :: NFLDIN
INTEGER(KIND=JPIM) :: NSLPAD
INTEGER(KIND=JPIM) :: NOUTTYPE
INTEGER(KIND=JPIM) :: NWRTOUT
INTEGER(KIND=JPIM) :: NDISTIO(10)
LOGICAL            :: LUSEWRGRIDALL
LOGICAL            :: LWRGRIDALLTOALL
LOGICAL            :: LWRGRIDUNSCRAMBLE
LOGICAL            :: LWRGRIDOPENMP

! ----------------------------------------------------------------------

!*    common block describing the partitioning of data

!     Abbreviation DM-ARR stands for "DM distribution for arrival geometry"
!     Abbreviation DM-DEP stands for "DM distribution for departure geometry"

! ----------------------------------------------------

!  nprocm(0:ncmax) :  gives process which is responsible for Legendre
!             transforms, nmi, and spectral space calculations for a
!             certain wave number m
!  numprocfp(nfprgpg) : gives process which is responsible for FULL-POS
!             horizontal interpolation point. This is only used in
!             FULL-POS (DM-ARR).
!  numprocfp_dep(nfprgpg) : gives process which is responsible for FULL-POS
!             horizontal interpolation point. This is only used in
!             FULL-POS (DM-DEP).
!  numpp(n_regions_ns) : the number of wave numbers each a-set is responsible
!             for. As aspecial case NUMP = NUMPP(MYSETA).
!  numxpp(n_regions_ns) : Similar to NUMPP() but for NXMAX.
!  nallms(0:max(nsmax,nmsmax)) :  wave numbers for all a-set concate-
!             nated together to give all wave numbers in a-set order.
!             Used when global spectral norms have to be gathered.
!  nptrms(n_regions_ns)  :  pointer to the first wave number of a given a-set
!             in nallms array.
!  mylats(1:ndgenl) if LMESSP else mylats(ndgsag:ndgeng) : mapping
!             between physical latitude number and local latitude number
!             in grid point space on this process. This is identical
!             for all processes within an a-set
!  nptrls(n_regions_ns) : pointer to first global latitude of each a-set
!             for which it performs the Fourier calculations
!  nptrlsf(n_regions_ns) : pointer to first global latitude of each a-set
!             for which it performs the Fourier calculations
!  nfrstlat(n_regions_ns) : first lat of each a-set in grid-point space
!  nfrstloff: offset for first lat of own a-set in grid-point space,
!             i.e. nfrstloff=nfrstlat(my_region_ns)-1
!  nlstlat(n_regions_ns) : last lat of each a-set in grid-point space
!  nptrfrstlat(n_regions_ns) : pointer to the first latitude of each a-set in
!             NSTA and NONL arrays
!  nptrlstlat(n_regions_ns) : pointer to the last latitude of each a-set in
!             NSTA and NONL arrays
!  nptrfloff    : offset for pointer to the first latitude of own a-set
!               NSTA and NONL arrays, i.e. nptrfrstlatf(my_region_ns)-1
!  nptrlat      : pointer to start of latitude in grid-point space
!  lsplitlat(ndglg) : true if latitude is split in grid point space
!              over two a-sets
!  myfrstactlat : first actual lat on this PE in grid-point space,
!                 it is nfrstlat(my_region_ns)
!  mylstactlat  : last actual lat on this PE in grid-point space,
!                 it is nlstlat(my_region_ns)
! ------------------------------------------------------------------
!  nptrsv(nprtrw+1) :  pointer to first spectral wave column to be
!             handled by each b-set. Used for semi-implicit calculations
!             and Jb vertical transforms, and only really if nprtrv>1.
!  nptrcv(nprtrv+1) :  As nptrsv but for ncmax arrays
!  nptrtv(nprtrv+1) :  As nptrsv but for ntmax arrays
!  nptrsvf(nprtrv+1) :  As nptrsv but for the case where full m-columns
!             have to be treated by one processor for the vertical
!             spectral calculations. This is the case if implicit
!             treatment of Coriolis terms is used and in other cases.
!  nptrmf(nprtrv+1)  :  Distribution of m-columns among b-sets used for
!             the full m-column cases where nptrsvf() is used.
!  nspstaf(0:nsmax) : pointer to where each m-column starts (used for
!             the full m-column cases where nptrsvf() is used.
!  numll(nprtrv+1) :  distribution of levels among b-sets for Legendre
!             transforms, FFT and horizontal diffusion.
!             To simplify coding numll(nprtrv+1) is defined to zero.
!  numvmo(nprtrv) :  number of vertical normal modes on each b-set
!  numvmojb(nprtrv) : number of vertical normal modes on each b-set for
!             Jb computations
!  nptrll(nprtrv+1) :  defines the first level treated on each b-set
!             To simplify coding nptrll(nprtrv+1)=nptrll(nprtrv)
!  npsp    :  =1 if surface pressure is handled by this processor for
!             the Legendre Trasforms and FFT calculations. npsp is
!             the same for all processors within a b-set.
!  npsurf(nprtrv)  :  contains the npsp-values for each b-set
!  nbsetlev(nflevg) :  the b-set on which a level belongs. Please use
!              global indexing.
!  nbsetsp :  the b-set on which the surface pressure belongs.
!  mylevs(nflevl) :  mapping between local and global numbering for the
!             levels handled by this process.
!  nvmodist(nvmodmxpp,nprtrv) : normal modes mapped to the different
!             b-sets. The same distribution strategy is used for NMI and
!             Jb calculations. The number of modes is usually larger
!             for Jb caluclations.
!  nspec2v :  number of spectral columns treated by this process for
!             semi-implicit calculations and other vertical transforms
!  ncpec2v :  like nspec2v for NCMAX arrays
!  ntpec2v :  like nspec2v for NTMAX arrays
!  nspec2vf:  number of spectral columns treated by this process for
!             semi-implicit calculations for the full m-column cases.
!             See nptrsvf().
!  nspec2vddh: cf. nspec2v but for arrays only used in the DDH package
!  nspec2v_nh: cf. nspec2v but for arrays only used in the NH model
!  nspec2v_nhx: cf. nspec2v but for arrays only used in the NH model, linked with NHX.
!  nsta(ndgsag:ndgeng+n_regions_ns-1,n_regions_ew) :  Position of first grid column
!             for the latitudes on a processor. The information is
!             available for all processors. The b-sets are distinguished
!             by the last dimension of nsta(). The latitude band for
!             each a-set is addressed by nptrfrstlat(jaset),
!             nptrlstlat(jaset), and nptrfloff=nptrfrstlat(my_region_ns) on
!             this processors a-set. Each split latitude has two entries
!             in nsta(,:) which necessitates the rather complex
!             addressing of nsta(,:) and the overdimensioning of nsta by
!             n_regions_ns.
!  nonl(ndgsag:ndgeng+n_regions_ns-1,n_regions_ew)  :  number of grid columns for
!             the latitudes on a processor. Similar to nsta() in data
!             structure.
!             belong to it in fourier space. Available for all n_regions_ew
!             processors within this processors a-set.
!  napsets :  number of apple sets at the poles. Default is zero.
!  nglobalindex : mapping of local grid points to global grid points
!               : used for debugging
!  nglobalproc  : global data structure containing proc distribution
!                 an ngptotg array that maps owning proc
!  nlocalindex  : global data structure containing local index
!                 an ngptotg array that maps the local index into a
!                 ngptot array for the owning proc
! ------------------------------------------------------------------

!  ncombflen : Size of communication buffer. This is the maximum per
!              processor buffer space (in words) that the IFS should use
!              for one or more sends before receives are issued from
!              destination processors.

INTEGER(KIND=JPIM),ALLOCATABLE:: NUMPP(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NUMXPP(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NPROCM(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NUMPROCFP(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NUMPROCFP_DEP(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NPTRMS(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NALLMS(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NPTRLS(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NPTRSV(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NPTRCV(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NPTRTV(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NPTRSVF(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NPTRMF(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NSPSTAF(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NUMLL(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NPTRLL(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NUMVMO(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NUMVMOJB(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: MYLEVS(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NPSURF(:)
INTEGER(KIND=JPIM),ALLOCATABLE,TARGET :: NSTA(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE,TARGET :: NONL(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE,TARGET :: NPTRFRSTLAT(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NPTRLSTLAT(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NPTRLAT(:)
INTEGER(KIND=JPIM),ALLOCATABLE,TARGET :: NFRSTLAT(:)
INTEGER(KIND=JPIM),ALLOCATABLE,TARGET :: NLSTLAT(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NBSETLEV(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NGLOBALINDEX(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NGLOBALPROC(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NLOCALINDEX(:)

LOGICAL,ALLOCATABLE:: LSPLITLAT(:)

INTEGER(KIND=JPIM),ALLOCATABLE:: MYLATS(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NVMODIST(:,:)

INTEGER(KIND=JPIM) :: NUMXP
INTEGER(KIND=JPIM) :: NPSP
INTEGER(KIND=JPIM) :: NSPEC2V
INTEGER(KIND=JPIM) :: NCPEC2V
INTEGER(KIND=JPIM) :: NTPEC2V
INTEGER(KIND=JPIM) :: NSPEC2VF
INTEGER(KIND=JPIM) :: NSPEC2VDDH
INTEGER(KIND=JPIM) :: NSPEC2V_NH
INTEGER(KIND=JPIM) :: NSPEC2V_NHX
INTEGER(KIND=JPIM) :: NBSETSP
INTEGER(KIND=JPIM) :: NFRSTLOFF
INTEGER(KIND=JPIM) :: MYFRSTACTLAT
INTEGER(KIND=JPIM) :: MYLSTACTLAT
INTEGER(KIND=JPIM) :: NPTRFLOFF
INTEGER(KIND=JPIM) :: NCOMBFLEN

! ----------------------------------------------------------------------

!     -- for use by diwrgrid*.F90 routine(s) : Override this via nampar1.h

INTEGER(KIND=JPIM) :: M_BARRINC_DIWRGRID = 3 

#ifdef RS6K
LOGICAL :: L_GATHERV_WRGP = .FALSE.
#else
LOGICAL :: L_GATHERV_WRGP = .TRUE.
#endif

END MODULE YOMMP
