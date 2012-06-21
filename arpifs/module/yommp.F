      MODULE YOMMP

      IMPLICIT NONE
      SAVE

! ----------------------------------------------------------------------
!*    variables describing distributed memory parallelization

! ---------------------------------------

!  myproc      :  logical processor id (is in the range 1 to nproc)
!  myseta      :  own processor set a (is in the range 1 to nprgpns)
!  mysetb      :  own processor set b (is in the range 1 to nprgpew)
!  mysetw      :  own processor set a in wave space (1..nprtrw)   
!  mysetv      :  own processor set b in wave space (1..nprtrv)    
!  mysetm      :  own processor set a in spectral space (1..nprtrm)    
!  mysetn      :  own processor set b in spectral space (1..nprtrn)    
!  mysetaf     :  own processor set a in Fourier space (is in the range
!                   1 to nprocc)
!  nphase      :  number of phases in the recursive transposition
!                 default is 1 which implies no recursive transposition
!  nlaga       :  lagging factor for transpositions in a-direction, it
!                 is the number of messages sent before synchronized
!                 receives are initiated. The default is 0.
!  nlagb       :  lagging factor for transpositions in b-direction
!                 Like nlaga, the default is 0.
!  nvalag      :  lagging factor for cain.F spectral array gathering
!                 Like nlaga, the default is 0. 
!  ncostlag    :  lagging factor for evcost.F cost function gathering
!                 Like nlaga, the default is 0.
!  nlagbdy     :  lagging factor for gatherbdy.F forecast err. gathering
!                 Like nlaga, the default is 0.  
!  nslpad      :  number of pad words initialised to a huge number at either
!                 of side of the sl halo, used to trap halo problems.
!                 The default is 0. 
!  nintype     :  type in input processing to be performed
!              :  1=pbio
!              :  2=mpi-io (future)
!  nouttype    :  type of output (post) processing to be performed
!              :  1=pbio
!              :  2=output to FDB
!              :  3=shared blocking MPI-I/O
!              :  4=shared blocking collective MPI-I/O
!              :  5=shared non-blocking MPI_I/O
!              :  6=shared non-blocking collective MPI_I/O
!  nstrin      :  number of processors required to perform input processing
!  nstrout     :  number of processors required to perform output processing
!  nfldin      :  number of input  fields to be buffered during distribution
!  nfldout     :  number of output fields to be buffered during gathering
!  nprcids(nproc) : array containing the process ids. It is the mapping
!                 between the process numbering in the application
!                 (from 1 to NPROC) and the numbering used by the
!                 underlying communication library.

!  lockio      :  io to be done in locked regions (.true.)

!  lapple      :  defines apple or orange grid point decomposition
!                 Default is .false., so a 2D like decomposition is
!                 used. This only matters if nprgpew > 1.
!  lsplit      :  true - latitudes are shared between a-sets
!                 false - a latitude belongs to only one a-set
!  lslsync     :  true - sl communication reads/writes in sync.
!  lsplitin    :  input data provided in sequential files (.true.) or
!                 in directories (.false.)
!  lsplitout   :  output data provided in sequential files (.true.) or
!                 in directories (.false.)
!  lparallel   :  true when MPE has been initialised

      INTEGER,ALLOCATABLE:: NPRCIDS(:) 
      LOGICAL LAPPLE 
      LOGICAL LSPLIT 
      LOGICAL LSLSYNC 
      LOGICAL LSPLITIN 
      LOGICAL LSPLITOUT 
      LOGICAL LOCKIO 
      LOGICAL LPARALLEL 

      INTEGER MYPROC 
      INTEGER MYSETA 
      INTEGER MYSETB 
      INTEGER MYSETW 
      INTEGER MYSETV 
      INTEGER MYSETM 
      INTEGER MYSETN 
      INTEGER NPHASE 
      INTEGER NLAGA 
      INTEGER NVALAG 
      INTEGER NCOSTLAG 
      INTEGER NLAGB 
      INTEGER NSTRIN 
      INTEGER NSTROUT 
      INTEGER NFLDIN 
      INTEGER NFLDOUT 
      INTEGER NSLPAD 
      INTEGER NLAGBDY 
      INTEGER NINTYPE 
      INTEGER NOUTTYPE 


! ----------------------------------------------------------------------

!*    common block describing the partitioning of data

! ----------------------------------------------------


!  nprocm(0:ncmax) :  gives process which is responsible for Legendre
!             transforms, nmi, and spectral space calculations for a
!             certain wave number m
!  numprocfp(nfprgpg) : gives process which is responsible for FULL-POS
!             horizontal interpolation point. This is only used in
!             FULL-POS.
!  numpp(nprgpns) : the number of wave numbers each a-set is responsible
!             for. As aspecial case NUMP = NUMPP(MYSETA).
!  numxpp(nprgpns) : Similar to NUMPP() but for NXMAX.
!  nallms(0:max(nsmax,nmsmax)) :  wave numbers for all a-set concate-
!             nated together to give all wave numbers in a-set order.
!             Used when global spectral norms have to be gathered.
!  nptrms(nprgpns)  :  pointer to the first wave number of a given a-set
!             in nallms array.
!  nlatls(nprgpns) :  first latitude for which each a-set calculates
!             Legendre polynomials
!  nlatle(nprgpns) :  last latitude for which each a-set calculates
!             Legendre polynomials
!  nprocl(ndgsa:ndgen) :  gives process which is responsible for
!             FFT calculations for each latitude
!  nproclf(ndgsa:ndgen) :  gives process which is responsible for
!             FFT calculations for each latitude
!  nultpp(nprgpns) :  number of latitudes for which each a-set is
!             calculating the FFT's.
!             (will become obsolete : nultppf should be used instead)
!  nultppf(nprgpns) :  number of latitudes for which each a-set is
!             calculating the FFT's.
!  mylats(1:ndgenl) if LMESSP else mylats(ndgsag:ndgeng) : mapping
!             between physical latitude number and local latitude number
!             in grid point space on this process. This is identical
!             for all processes within an a-set
!  nptrls(nprgpns) : pointer to first global latitude of each a-set
!             for which it performs the Fourier calculations
!  nptrlsf(nprgpns) : pointer to first global latitude of each a-set
!             for which it performs the Fourier calculations
!  nfrstlat(nprgpns) : first lat of each a-set in grid-point space
!  nfrstlatf(nprgpns) : first lat of each a-set in Fourier space
!  nfrstloff: offset for first lat of own a-set in grid-point space,
!             i.e. nfrstloff=nfrstlat(myseta)-1
!  nfrstlofff: offset for first lat of own set in Fourier space,
!             i.e. nfrstlofff=nfrstlatf(myseta)-1
!  nlstlat(nprgpns) : last lat of each a-set in grid-point space
!  nlstlatf(nprgpns) : last lat of each a-set in Fourier space
!  nptrfrstlat(nprgpns) : pointer to the first latitude of each a-set in
!             NSTA and NONL arrays
!  nptrfrstlatf(nprgpns) : as nptrfrstlat(nprgpns) -- Is not needed.
!  nptrlstlat(nprgpns) : pointer to the last latitude of each a-set in
!             NSTA and NONL arrays
!  nptrlstlatf(nprgpns) : as nptrlstlat(nprgpns) --  Is not needed.
!  nptrfloff    : offset for pointer to the first latitude of own a-set
!               NSTA and NONL arrays, i.e. nptrfrstlatf(myseta)-1
!  nptrflofff   : as nptrfloff   --  Is not needed.
!  nptrlat      : pointer to start of latitude in grid-point space
!  lsplitlat(ndgl) : true if latitude is split in grid point space
!              over two a-sets
!  myfrstactlat : first actual lat on this PE in grid-point space,
!                 it is nfrstlat(myseta)
!  mylstactlat  : last actual lat on this PE in grid-point space,
!                 it is nlstlat(myseta)
! ------------------------------------------------------------------
!  mysenda(nprgpns-1) : processors to which current processor will send
!              messages during the (recursive) a-transposition. The
!              ordering is dependent on the communication strategy.
!  myrecva(nprgpns-1) :  processors from which current processor will
!             receive messages during the (recursive) a-transposition.
!             The ordering is dependent on the communication strategy.
!  mysendv(nprtrv-1) :  processors to which current processor will send
!             messages during the b-transposition in wave space.
!  myrecvv(nprtrv-1) :  processors from which current processor will
!             receive messages during the b-transposition in wave space.
!  mysendn(nprtrn-1) :  processors to which current processor will send
!             messages during the b-transposition in spectral space.
!  myrecvn(nprtrn-1) :  processors from which current processor will
!             receive messages during the b-transposition in spectral space.
!  mysendseta(nprgpns-1) : a-set number for the each of the mysenda
!               processors involved in (recursive) a-transposition
!  myrecvseta(nprgpns-1) : a-set number for the each of the myrecva
!               processors involved in (recursive) a-transposition
!  mysendsetv(nprtrv-1) : b-set number for the each of the mysendv
!               processors involved in b-transposition
!  myrecvsetv(nprtrv-1) : b-set number for the each of the myrecvb
!               processors involved in b-transposition
!  mysendsetn(nprtrn-1) : b-set number for the each of the mysendv
!               processors involved in b-transposition in spectral space.
!  myrecvsetn(nprtrn-1) : b-set number for the each of the myrecvb
!               processors involved in b-transposition in spectral space.
!  mysendg(nproc-1) : processors to which current processor will send
!             messages during global communication. This will be all
!             other processors ordered according to the communication
!             strategy.
!  myrecvg(nproc-1) :  processors from which current processor will
!             receive messages during global communication. Ordered
!             to match mysendg definition.
!  mymsgs(nprtrns-1) :  identification of the origin of the messages
!             during recursive transposition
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
!  nsta(ndgsag:ndgeng+nprgpns-1,nprgpew) :  Position of first grid column
!             for the latitudes on a processor. The information is
!             available for all processors. The b-sets are distinguished
!             by the last dimension of nsta(). The latitude band for
!             each a-set is addressed by nptrfrstlat(jaset),
!             nptrlstlat(jaset), and nptrfloff=nptrfrstlat(myseta) on
!             this processors a-set. Each split latitude has two entries
!             in nsta(,:) which necessitates the rather complex
!             addressing of nsta(,:) and the overdimensioning of nsta by
!             nprgpns.
!  nonl(ndgsag:ndgeng+nprgpns-1,nprgpew)  :  number of grid columns for
!             the latitudes on a processor. Similar to nsta() in data
!             structure.
!  ngpset(nprgpew)  :  number of grid points on a processor which also
!             belong to it in fourier space. Available for all nprgpew
!             processors within this processors a-set.
!  naplat  :  number of apple latitudes at the poles. Default is zero.
!  ngptrsend(2,ngpblks,nprtrns) : defines grid columns to be sent to
!             each b-set during trgtol
!  ngptrrecv(nprtrns) : defines b-sets to receive grid columns from
!             during trgtol

!  -- SLCSET and SLRSET variables (based on NSLWIDE).
!  naslb1  :  local inner dimension of semi-Lagrangian buffer. It is
!             the number of columns in the core+halo region on this
!             processor.
!  nslprocs   : semi-Lagrangian communication :  number of processors
!             this processor needs to communicate with.
!  nslrpt     : the number of columns received from other PE's when
!             computing the halo for interpolations.
!  nslspt     : the number of columns sent to other PE's when
!             computing the halo for interpolations.
!  nslmpbufsz : size of semi-Lagrangian communication buffer in
!             slcomm.F. It is sized so the total requirement is kept
!             below ncombflen.
!  nslsta(ndgsal-nslwide:ndgenl+nslwide)  :  Start position in semi-
!             Lagrangian buffer ZSLBUF1 of grid columns for each local
!             and halo latitude.
!  nslonl(ndgsal-nslwide:ndgenl+nslwide)  :  number of grid columns on
!             each local and halo latitude in the semi-Lagrangian
!             buffer ZSLBUF1. Only used in dm version.
!  nsloff(ndgsal-nslwide:ndgenl+nslwide)  :  offset to the start of each
!             local and halo latitude in the semi-Lagrangian buffer
!             ZSLBUF1. Only used in dm version.
!  nslext(1-ndlon:ndlon+ndlon,1-nslwide:ndgenl+nslwide) in dm version
!  and nslext(nslext(0:ndlon+2,ndgsag:ndgeng) in sm version : pointer
!             that makes sure addressing of points in the east-west
!             extension zone is correct. It also handles the half
!             latitude shift of extension latitudes at the poles.
!             In the sm version this array is just the identity, but
!             used in order to keep sm and dm code in common.
!  nslsendpos: the addresses within the semi-Lagrangian buffer of point sent 
!            from this PE.
!  nslrecvpos: the addresses within the semi-Lagrangian buffer of point 
!            received on this PE.
!  nsendptr  : pointer to the first point for each of the PE's that has to 
!            receive semi-Lagrangian halo-data from this. 
!            Used for addressing nslsendpos().
!  nrecvptr  : pointer to the first point for each of the PE's that are sending
!            semi-Lagrangian halo-data to this PE. 
!            Used for addressing nslrecvpos().
!  nsendnum(nprgpns*nprgpew+1) : Pointing at the first semi-Lagrangian
!            halo data entry this processor is sending to each of the
!            other processors. The number of columns sent is equal to
!            nsendnum(irecver+1)-nsendnum(irecver), and might be zero.
!  nrecvnum(nprgpns*nprgpew+1) : Pointing at the first semi-Lagrangian
!            halo data entry this processor is receiving from each of
!            the other processors. The number of columns received is
!            equal to nrecvnum(isender+1)-nrecvnum(isender), it might
!            be zero.
!  nslcore(ngptot) :  Pointer to this processors core region points
!            within the semi-Lagrangian buffer
!  nslcomm(nslprocs)  : semi-Lagrangian communication : list of the
!             processors this proceesor has to communicate with.

!  -- SUFPCSET and SUFPRSET variables (based on NFPWIDE).
!  nafpb1      : FULL-POS version of naslb1
!  nfpprocs    : FULL-POS version of nslprocs
!  nfpmpbufsz  : FULL-POS version of nslmpbufsz
!  nfprpt      : FULL-POS version of nslrpt
!  nfpspt      : FULL-POS version of nslspt
!  nfpsta      : FULL-POS version of nslsta
!  nfponl      : FULL-POS version of nslonl
!  nfpoff      : FULL-POS version of nsloff
!  nfpext      : FULL-POS version of nslext
!  nfpsendpos  : FULL-POS version of nslsendpos
!  nfprecvpos  : FULL-POS version of nslrecvpos
!  nfpsendptr  : FULL-POS version of nsendptr
!  nfprecvptr  : FULL-POS version of nrecvptr
!  nfpcore     : FULL-POS version of nslcore
!  nfpcomm     : FULL-POS version of nslcomm
! ------------------------------------------------------------------

!  ncombflen : Size of communication buffer. This is the maximum per
!              processor buffer space (in words) that the IFS should use
!              for one or more sends before receives are issued from
!              destination processors.

!  lbidir  :  .true. if bi-directional transpositions are preferred.
!             Only implemented in the a-direction and require an even
!             number of PE's.

!  lsnds : logical indicating wheter to send (recv) data to southern set
!          in trltog (trgtol)
!  lsndn : logical indicating wheter to send (recv) data to northern set
!          in trltog (trgtol)
!  lrcvs : logical indicating wheter to recv (send) data from southern
!          set in trltog (trgtol)
!  lrcvn : logical indicating wheter to recv (send) data from northern
!          set in trltog (trgtol)
!  nsnds : number of messages to send (recv) to northern set in trltog
!          (trgtol)
!  nsndn : number of messages to send (recv) to southern set in trltog
!          (trgtol)


      INTEGER,ALLOCATABLE:: NUMPP(:) 
      INTEGER,ALLOCATABLE:: NUMXPP(:) 
      INTEGER,ALLOCATABLE:: NPROCM(:) 
      INTEGER,ALLOCATABLE:: NUMPROCFP(:) 
      INTEGER,ALLOCATABLE:: NPTRMS(:) 
      INTEGER,ALLOCATABLE:: NALLMS(:) 
      INTEGER,ALLOCATABLE:: NLATLS(:) 
      INTEGER,ALLOCATABLE:: NLATLE(:) 
      INTEGER,ALLOCATABLE:: NULTPP(:) 
      INTEGER,ALLOCATABLE:: NPTRLS(:) 
      INTEGER,ALLOCATABLE:: NPTRSV(:) 
      INTEGER,ALLOCATABLE:: NPTRCV(:) 
      INTEGER,ALLOCATABLE:: NPTRTV(:) 
      INTEGER,ALLOCATABLE:: NPTRSVF(:) 
      INTEGER,ALLOCATABLE:: NPTRMF(:) 
      INTEGER,ALLOCATABLE:: NSPSTAF(:) 
      INTEGER,ALLOCATABLE:: NUMLL(:) 
      INTEGER,ALLOCATABLE:: NPTRLL(:) 
      INTEGER,ALLOCATABLE:: NUMVMO(:) 
      INTEGER,ALLOCATABLE:: NUMVMOJB(:) 
      INTEGER,ALLOCATABLE:: MYLEVS(:) 
      INTEGER,ALLOCATABLE:: NPROCL(:) 
      INTEGER,ALLOCATABLE:: NPROCG(:) 
      INTEGER,ALLOCATABLE:: MYSENDA(:) 
      INTEGER,ALLOCATABLE:: MYRECVA(:) 
      INTEGER,ALLOCATABLE:: MYSENDG(:) 
      INTEGER,ALLOCATABLE:: MYRECVG(:) 
      INTEGER,ALLOCATABLE:: MYMSGS(:) 
      INTEGER,ALLOCATABLE:: MYSENDV(:) 
      INTEGER,ALLOCATABLE:: MYRECVV(:) 
      INTEGER,ALLOCATABLE:: MYSENDN(:) 
      INTEGER,ALLOCATABLE:: MYRECVN(:) 
      INTEGER,ALLOCATABLE:: MYSENDSETA(:) 
      INTEGER,ALLOCATABLE:: MYRECVSETA(:) 
      INTEGER,ALLOCATABLE:: MYSENDSETV(:) 
      INTEGER,ALLOCATABLE:: MYRECVSETV(:) 
      INTEGER,ALLOCATABLE:: MYSENDSETN(:) 
      INTEGER,ALLOCATABLE:: MYRECVSETN(:) 
      INTEGER,ALLOCATABLE:: NPSURF(:) 
      INTEGER,ALLOCATABLE:: NSTA(:,:) 
      INTEGER,ALLOCATABLE:: NONL(:,:) 
      INTEGER,ALLOCATABLE:: NPTRFRSTLAT(:) 
      INTEGER,ALLOCATABLE:: NPTRLSTLAT(:) 
      INTEGER,ALLOCATABLE:: NPTRLAT(:) 
      INTEGER,ALLOCATABLE:: NFRSTLAT(:) 
      INTEGER,ALLOCATABLE:: NLSTLAT(:) 
      INTEGER,ALLOCATABLE:: NFRSTLATF(:) 
      INTEGER,ALLOCATABLE:: NLSTLATF(:) 
      INTEGER,ALLOCATABLE:: NPTRFRSTLATF(:) 
      INTEGER,ALLOCATABLE:: NPTRLSTLATF(:) 
      INTEGER,ALLOCATABLE:: NGPSET(:,:)
      INTEGER,ALLOCATABLE:: NBSETLEV(:) 
      LOGICAL,ALLOCATABLE:: LSPLITLAT(:) 

      INTEGER,ALLOCATABLE:: MYLATS(:) 
      INTEGER,ALLOCATABLE:: NVMODIST(:,:) 


      INTEGER,ALLOCATABLE:: NGPTRSEND(:,:,:) 
      INTEGER,ALLOCATABLE:: NGPTRRECV(:) 

!     -- SLCSET and SLRSET variables (based on NSLWIDE).

      INTEGER,ALLOCATABLE:: NSLSTA(:) 
      INTEGER,ALLOCATABLE:: NSLONL(:) 
      INTEGER,ALLOCATABLE:: NSLOFF(:) 
      INTEGER,ALLOCATABLE:: NSLEXT(:,:) 
      INTEGER,ALLOCATABLE:: NSLSENDPOS(:) 
      INTEGER,ALLOCATABLE:: NSLRECVPOS(:) 
      INTEGER,ALLOCATABLE:: NSENDPTR(:) 
      INTEGER,ALLOCATABLE:: NRECVPTR(:) 
      INTEGER,ALLOCATABLE:: NSLCORE(:) 
      INTEGER,ALLOCATABLE:: NSLCOMM(:) 

!     -- SUFPCSET and SUFPRSET variables (based on NFPWIDE).

      INTEGER,ALLOCATABLE:: NFPSTA(:) 
      INTEGER,ALLOCATABLE:: NFPONL(:) 
      INTEGER,ALLOCATABLE:: NFPOFF(:) 
      INTEGER,ALLOCATABLE:: NFPEXT(:,:) 
      INTEGER,ALLOCATABLE:: NFPSENDPOS(:)
      INTEGER,ALLOCATABLE:: NFPRECVPOS(:)
      INTEGER,ALLOCATABLE:: NFPSENDPTR(:)
      INTEGER,ALLOCATABLE:: NFPRECVPTR(:)
      INTEGER,ALLOCATABLE:: NFPCORE(:) 
      INTEGER,ALLOCATABLE:: NFPCOMM(:)

      LOGICAL LBIDIR 
      LOGICAL LSNDS 
      LOGICAL LRCVS 
      LOGICAL LSNDN 
      LOGICAL LRCVN 

      INTEGER NUMXP 
      INTEGER NPSP 
      INTEGER NSPEC2V 
      INTEGER NCPEC2V 
      INTEGER NTPEC2V 
      INTEGER NSPEC2VF 
      INTEGER NBSETSP 
      INTEGER NFRSTLOFF 
      INTEGER NSNDS 
      INTEGER NSNDN 
      INTEGER MYFRSTACTLAT 
      INTEGER MYLSTACTLAT 
      INTEGER NAPLAT 
      INTEGER NPTRFLOFF 
      INTEGER NCOMBFLEN 

!     -- scalar integers depending on NSLWIDE.

      INTEGER NASLB1
      INTEGER NSLPROCS 
      INTEGER NSLMPBUFSZ 
      INTEGER NSLRPT
      INTEGER NSLSPT

!     -- scalar integers depending on NFPWIDE.

      INTEGER NAFPB1
      INTEGER NFPPROCS
      INTEGER NFPMPBUFSZ
      INTEGER NFPRPT
      INTEGER NFPSPT

! ----------------------------------------------------------------------


      END MODULE YOMMP
