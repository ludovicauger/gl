      MODULE YOMMP

      IMPLICIT NONE

! ----------------------------------------------------------------------
!*    variables describing distributed memory parallelization

! ---------------------------------------

!  mypos(1)    :  own position in x-direction
!  mypos(2)    :  own position in y-direction
!  myproc      :  quasi 1D position in torus
!  myseta      :  own processor set a
!  mysetb      :  own processor set b
!  mysetaf     :  own processor set a in Fourier space
!  mypid       :  own process id
!  myfather    :  father process
!  nsons       :  number of son processes
!  nphase      :  number of phases in the recursive transposition
!  nlaga       :  lagging factor for tranpositions in a-direction
!  nlagb       :  lagging factor for tranpositions in b-direction
!  nvalag      :  lagging factor for cain.F spectral array gathering
!  ncostlag    :  lagging factor for evcost.F cost function gathering
!  nlagbdy     :  lagging factor for sumdfce.F forecast error gathering
!  nslpad      :  number of pad words initialised to a huge number at either
!                 of side of the sl halo, used to trap halo problem
!  lsplitin    :  input data provided in sequential files (.true.) or
!                 in directories (.false.)
!  lsplitout   :  output data provided in sequential files (.true.) or
!                 in directories (.false.)
!  nstrin      :  number of processors required to perform input processing
!  nstrout     :  number of processors required to perform output processing
!  nfldin      :  number of input  fields to be buffered during distribution
!  nfldout     :  number of output fields to be buffered during gathering
!  nprcids     :  array containing the process ids

!  lapple      :  defines apple or orange grid point decomposition
!  lsplit      :  true- latitudes are shared between sets (not if false)
!  lslsync     :  true- sl communication reads/writes in sync.


      INTEGER MYPOS(3) 
      INTEGER,ALLOCATABLE:: NPRCIDS(:) 
      LOGICAL LAPPLE 
      LOGICAL LSPLIT 
      LOGICAL LSLSYNC 
      LOGICAL LSPLITIN 
      LOGICAL LSPLITOUT 

      INTEGER MYPROC 
      INTEGER MYSETA 
      INTEGER MYSETB 
      INTEGER MYPID 
      INTEGER MYFATHER 
      INTEGER NSONS 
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
      INTEGER MYSETAF 


! ----------------------------------------------------------------------

!*    common block describing the partitioning of data

! ----------------------------------------------------


!  ndwide  : width of semi-Lagrangian halo region
!  nprocm  :  gives process which is responsible for wave number m
!  numprocgp: gives processor which is responsible for model grid point.
!  numprocfp: gives processor which is responsible for FULL-POS horizontal
!             interpolation point 'jfp', where jfp=1 to nfprgpg. 
!  numpp   :  tells for how many wave numbers the processes
!             are responsible
!  numxpp  :  similar to numpp but for nxmax
!  numcpp  :  similar to numpp but for ncmax
!  numtpp  :  similar to numpp but for ntmax
!  numxp   :  similar to nump but for nxmax
!  nallms  :  global wave numbers for all processes
!  nptrms  :  pointer to first wave number of given process in nallms
!  nlatls  :  first latitude for which current process calculates
!             Legendre polynomials
!  nlatle  :  last latitude for which current process calculates
!             Legendre polynomials
!  nprocl  :  gives process which is responsible for latitude (fourier space input)
!  nproclf :  gives process which is responsible for latitude (fourier space computation)
!  nultpp  :  number of latitudes in given process (grid-point space
!  nultppf :  number of latitudes in given process (fourier space distribution)
!  mylats  :  latitude numbers mapped to current process (grid-point space)
!  nptrls  :  pointer to first global latitude of given process (fourier space input)
!  nptrlsf :  pointer to first global latitude of given process (fourier space
!omputation)
!  ndgsal  :  first local latitude number in current set (grid-point space)
!  nfrstlat : first lat of each set in grid-point space
!  nfrstlatf: first lat of each set in Fourier    space
!  nfrstloff: offset for first lat of own set in grid-point space
!  nfrstlofff: offset for first lat of own set in Fourier   space
!  nlstlat  : last lat of each set in grid-point space
!  nlstlatf : last lat of each set in Fourier    space
!  nptrfrstlat  : pointer to first latitude in grid-point space
!  nptrfrstlatf : pointer to first latitude in Fourier    space
!  nptrlstlat   : pointer to last  latitude in grid-point space
!  nptrlstlatf  : pointer to last  latitude in Fourier    space
!  nptrfloff    : offset for pointer to first latitude of own set
!  nptrflofff   : offset for pointer to first latitude of own set in Fourier
!  nptrlat      : pointer to start of latitude in grid-point space
!  nptrlatf     : pointer to start of latitude in Fourier    space
!  lsplitlat    : true if latitude is split over two A sets
!  myfrstactlat : first actual lat of this processor in grid-point space
!  mylstactlat  : last actual lat of this processor in grid-point space
!  mysenda :  processors to which current processor will send messages
!             during the (recursive) A-transposition
!  myrecva :  processors from which current processor will receive
!             messages during the (recursive) A-transposition
!  mysendb :  processors to which current processor will send messages
!             during the B-transposition
!  myrecvb :  processors from which current processor will receive
!             messages during the B-transposition
!  mysendseta : process-set to which current processor will send
!               messages during the (recursive) A-transposition
!  myrecvseta : process-set to which current processor will receive
!               messages during the (recursive) A-transposition
!  mysendsetb : process-set to which current processor will send
!               messages during the B-transposition
!  myrecvsetb : process-set to which current processor will receive
!               messages during the B-transposition
!  mysendg :  processors to which current processor will send messages
!             during global communication
!  myrecvg :  processors from which current processor will receive
!             messages during global communication
!  mymsgs  :  identification of the origin of the messages during
!             recursive transposition
!  nptrsv  :  pointer to first spectral wave column on given process
!  nptrcv  :  As nptrsv but for ncmax arrays
!  nptrtv  :  As nptrsv but for ntmax arrays
!  nptrsvf :  As nptrsv but for full m-columns 
!  nptrmf  :  Distribution of m-columns among B sets used for 
!             semi-impl. calculations on this PE (full m-columns case)
!  nspstaf :  pointer to where each m-column starts (used for semi-impl.
!             full m-columns case)
!  numll   :  distribution of levels on B-processor set
!  numvmo  :  distribution of normal modes on B-processor set
!  numvmojb:  distribution of normal modes for Jb on B-processor set
!  nptrll  :  pointer to first level on this B-processor set
!  npsp    :  =1 if pressure is handled by this B-processor set
!  npsurf  :  indicates if surface pressure is handled by this B-set
!  nbsetlev:  on which B-set do the level belong
!  nbsetsp :
!  mylevs  :  level numbers mapped to current process
!  nvmodist:  normal modes mapped to the different B-sets
!  nspec2v :  number of spectral columns computes by this process
!  ncpec2v :  like nspec2v for NCMAX arrays
!  ntpec2v :  like nspec2v for NTMAX arrays
!  nspec2vf:  number of spectral columns computes by this process if
!             complete columns are required
!  nsta    :  start position of grid columns on latitudes
!  nonl    :  number of grid columns on latitudes
!  ngpset  :  number of grid points of this processor in grid point space
!             which also belong to it in fourier space
!  naplat  :  number of apple latitudes at the Poles
!  ngptrsend : defines grid columns to be sent to each BSET during TRGTOL
!  ngptrrecv : defines BSETS to receive grid columns from   during TRGTOL
!  nslonl  :  sl buffer number of grid column on latitudes

!  -- SLCSET and SLRSET variables (based on NSLWIDE).
!  naslb1  : local inner dimension of semi-Lagrangian buffer
!  nslsta  :  sl buffer start position of grid columns on latitudes
!  nslonl  :  sl buffer number of grid column on latitudes
!  nsloff  :  sl buffer offset to start of each row in slbuf1
!  nslext  :  sl buffer extend lats over poles support
!  nslstlat:
!  nslstlon:
!  nrlstlat:
!  nrlstlon:
!  nsendnum:
!  nrecvnum:
!  nslcore :  offsets to core region points in semi-Lagrangian buffer

!  -- SUFPCSET and SUFPRSET variables (based on NFPWIDE).
!  nafpb1    : local inner dimension of FULL-POS interpolation buffer.
!  nfpsta    :  FULL-POS interpolation buffer start position of grid 
!               columns on latitudes
!  nfponl    :  FULL-POS interpolation buffer number of grid column on 
!               latitudes
!  nfpoff    :  FULL-POS interpolation buffer offset to start of each 
!               row in FPBUF1 and FPBUF2
!  nfpext    :  FULL-POS interpolation buffer extend lats over poles 
!               support
!  nfpstlat  :
!  nfpstlon  :
!  nfprstlat :
!  nfprstlon :
!  nfpsendnum:
!  nfprecvnum:
!  nfpcore   :  offsets to core region points in FULL-POS interpolation 
!               buffer

!  ncombflen : Size of communication buffer. This is the maximum per
!              processor buffer space (in words) that the IFS should use 
!              for one or more sends before receives are issued from 
!              destination processors.
!  nslcomm    : sl comms - list of processor to communicate with
!  nslprocs   : sl comms - number of processors to communicate with (local)
!  nslprocsmx : sl comms - max number of processors to communicate with
!  nslmpbufsz : sl comms - communications buffer size in slcomm
!  lbidir  :  .true. if bi-directional transpositions are preferred.
!             Only implemented in the a-direction and require even number of PEs

!  lsnds : logical indicating wheter to send (recv) data to southern set
!          in trltog (trgtol)
!  lsndn : logical indicating wheter to send (recv) data to northern set
!          in trltog (trgtol)
!  lrcvs : logical indicating wheter to recv (send) data from southern set
!          in trltog (trgtol)
!  lrcvn : logical indicating wheter to recv (send) data from northern set
!          in trltog (trgtol)
!  nsnds : number of messages to send (recv) to northern set in trltog (trgtol)
!  nsndn : number of messages to send (recv) to southern set in trltog (trgtol)


      INTEGER,ALLOCATABLE:: NUMPP(:) 
      INTEGER,ALLOCATABLE:: NUMXPP(:) 
      INTEGER,ALLOCATABLE:: NUMCPP(:) 
      INTEGER,ALLOCATABLE:: NUMTPP(:) 
      INTEGER,ALLOCATABLE:: NPROCM(:) 
      INTEGER,ALLOCATABLE:: NUMPROCGP(:) 
      INTEGER,ALLOCATABLE:: NUMPROCFP(:) 
      INTEGER,ALLOCATABLE:: NPTRMS(:) 
      INTEGER,ALLOCATABLE:: NALLMS(:) 
      INTEGER,ALLOCATABLE:: NLATLS(:) 
      INTEGER,ALLOCATABLE:: NLATLE(:) 
      INTEGER,ALLOCATABLE:: NULTPP(:) 
      INTEGER,ALLOCATABLE:: NULTPPF(:) 
      INTEGER,ALLOCATABLE:: NPTRLS(:) 
      INTEGER,ALLOCATABLE:: NPTRLSF(:) 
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
      INTEGER,ALLOCATABLE:: NPROCLF(:) 
      INTEGER,ALLOCATABLE:: MYSENDA(:) 
      INTEGER,ALLOCATABLE:: MYRECVA(:) 
      INTEGER,ALLOCATABLE:: MYSENDG(:) 
      INTEGER,ALLOCATABLE:: MYRECVG(:) 
      INTEGER,ALLOCATABLE:: MYMSGS(:) 
      INTEGER,ALLOCATABLE:: MYSENDB(:) 
      INTEGER,ALLOCATABLE:: MYRECVB(:) 
      INTEGER,ALLOCATABLE:: MYSENDSETA(:) 
      INTEGER,ALLOCATABLE:: MYRECVSETA(:) 
      INTEGER,ALLOCATABLE:: MYSENDSETB(:) 
      INTEGER,ALLOCATABLE:: MYRECVSETB(:) 
      INTEGER,ALLOCATABLE:: NPSURF(:) 
      INTEGER,ALLOCATABLE:: NSTA(:,:) 
      INTEGER,ALLOCATABLE:: NONL(:,:) 
      INTEGER,ALLOCATABLE:: NPTRFRSTLAT(:) 
      INTEGER,ALLOCATABLE:: NPTRFRSTLATF(:) 
      INTEGER,ALLOCATABLE:: NPTRLSTLAT(:) 
      INTEGER,ALLOCATABLE:: NPTRLSTLATF(:) 
      INTEGER,ALLOCATABLE:: NPTRLAT(:) 
      INTEGER,ALLOCATABLE:: NPTRLATF(:) 
      INTEGER,ALLOCATABLE:: NGPSET(:) 
      INTEGER,ALLOCATABLE:: NFRSTLAT(:) 
      INTEGER,ALLOCATABLE:: NFRSTLATF(:) 
      INTEGER,ALLOCATABLE:: NLSTLAT(:) 
      INTEGER,ALLOCATABLE:: NLSTLATF(:) 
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
      INTEGER,ALLOCATABLE:: NSLSTLAT(:) 
      INTEGER,ALLOCATABLE:: NSLSTLON(:) 
      INTEGER,ALLOCATABLE:: NRLSTLAT(:) 
      INTEGER,ALLOCATABLE:: NRLSTLON(:) 
      INTEGER,ALLOCATABLE:: NSENDNUM(:) 
      INTEGER,ALLOCATABLE:: NRECVNUM(:) 
      INTEGER,ALLOCATABLE:: NSLCORE(:) 
      INTEGER,ALLOCATABLE:: NSLCOMM(:) 

!     -- SUFPCSET and SUFPRSET variables (based on NFPWIDE).

      INTEGER,ALLOCATABLE:: NFPSTA(:) 
      INTEGER,ALLOCATABLE:: NFPONL(:) 
      INTEGER,ALLOCATABLE:: NFPOFF(:) 
      INTEGER,ALLOCATABLE:: NFPEXT(:,:) 
      INTEGER,ALLOCATABLE:: NFPSTLAT(:) 
      INTEGER,ALLOCATABLE:: NFPSTLON(:) 
      INTEGER,ALLOCATABLE:: NFPRSTLAT(:) 
      INTEGER,ALLOCATABLE:: NFPRSTLON(:) 
      INTEGER,ALLOCATABLE:: NFPSENDNUM(:) 
      INTEGER,ALLOCATABLE:: NFPRECVNUM(:) 
      INTEGER,ALLOCATABLE:: NFPCORE(:) 

      LOGICAL LBIDIR 
      LOGICAL LSNDS 
      LOGICAL LRCVS 
      LOGICAL LSNDN 
      LOGICAL LRCVN 

      INTEGER NDWIDE 
      INTEGER NASLB1 
      INTEGER NAFPB1 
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
      INTEGER NFRSTLOFFF 
      INTEGER NPTRFLOFFF 
      INTEGER NSLPROCS 
      INTEGER NSLPROCSMX 
      INTEGER NSLMPBUFSZ 

! ----------------------------------------------------------------------

! -    containing pointers

      END MODULE YOMMP
