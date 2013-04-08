MODULE YOMIO_SERV

!**** *YOMIO_SERV*  - Defines io_serv main & ancillary derived types

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 01-01-2011

!      Modifications :
!      P.Marguinaud : 11-09-2012 : Cleaning

USE PARKIND1, ONLY : JPIM, JPIA, JPRB


! Import and rename fifo handling functions

USE YOMIO_SERV_FFIELD_FIFO, ONLY : IO_SERV_FFIELD_FIFO         => FIFO_HEAD,   &
                                 & IO_SERV_FFIELD_FIFO_ELT     => FIFO_ELT,    &
                                 & IO_SERV_FFIELD_FIFO_PUSH    => FIFO_PUSH,   &
                                 & IO_SERV_FFIELD_FIFO_SHIFT   => FIFO_SHIFT,  &
                                 & IO_SERV_FFIELD_FIFO_INIT    => FIFO_INIT,   &
                                 & IO_SERV_FFIELD_FIFO_COUNT   => FIFO_COUNT,  &
                                 & IO_SERV_FFIELD_FIFO_FLUSH   => FIFO_FLUSH,  &
                                 & IO_SERV_FFIELD_FIFO_DESTROY => FIFO_DESTROY

USE YOMIO_SERV_CFIELD_FIFO, ONLY : IO_SERV_CFIELD_FIFO         => FIFO_HEAD,   &
                                 & IO_SERV_CFIELD_FIFO_ELT     => FIFO_ELT,    &
                                 & IO_SERV_CFIELD_FIFO_PUSH    => FIFO_PUSH,   &
                                 & IO_SERV_CFIELD_FIFO_SHIFT   => FIFO_SHIFT,  &
                                 & IO_SERV_CFIELD_FIFO_INIT    => FIFO_INIT,   &
                                 & IO_SERV_CFIELD_FIFO_COUNT   => FIFO_COUNT,  &
                                 & IO_SERV_CFIELD_FIFO_FLUSH   => FIFO_FLUSH,  &
                                 & IO_SERV_CFIELD_FIFO_DESTROY => FIFO_DESTROY

USE YOMIO_SERV_REQ, ONLY : IO_SERV_REQ

USE PARFPOS, ONLY : JPOSLEN

IMPLICIT NONE

INTEGER(KIND=JPIM), PARAMETER :: NIO_SERV_SEND_BLOCKING_STD     = 1, &
                               & NIO_SERV_SEND_NON_BLOCKING_STD = 2

! processing levels
INTEGER(KIND=JPIM), PARAMETER :: NIO_SERV_PROCESS_FRST = 0, &
                               & NIO_SERV_PROCESS_NONE = 0, & ! IO server starts, but does nothing
                               & NIO_SERV_PROCESS_RECV = 1, & ! IO server receives
                               & NIO_SERV_PROCESS_RECO = 2, & ! IO server calls compress
                               & NIO_SERV_PROCESS_COMP = 3, & ! IO server compresses data
                               & NIO_SERV_PROCESS_COWR = 4, & ! IO server calls write
                               & NIO_SERV_PROCESS_WRIT = 5, & ! IO server writes data
                               & NIO_SERV_PROCESS_LAST = 5

! processing levels ids
CHARACTER(LEN=10), PARAMETER :: CIO_SERV_PROCESS_LABL(NIO_SERV_PROCESS_FRST:NIO_SERV_PROCESS_LAST) &
                             & = (/ 'NONE      ', 'RECV      ', 'RECV--COMP', &
                             &      'COMP      ', 'COMP--WRIT', 'WRIT      ' /)

! Fortran unit used 
INTEGER (KIND=JPIM), PARAMETER :: NUNIT = 9_JPIM

! Base MPI tag
INTEGER(KIND=JPIM), PARAMETER :: NIO_SERV_TAG_ZERO = 0_JPIM

! Buffer allocated & managed by io_serv
TYPE IO_SERV_MEM_BLOCK
  REAL(KIND=JPRB), POINTER :: R(:,:) => NULL ()
! MPI request id
  INTEGER(KIND=JPIM)       :: NREQID = -1
END TYPE

! FA defaults (see arguments of FAVORI & FAGIOT)
TYPE IO_SERV_FAGIOT_ARGS
  INTEGER(KIND=JPIM) :: INGRIB = -99_JPIM             !   4
  INTEGER(KIND=JPIM) :: INBPDG = -99_JPIM             !   8
  INTEGER(KIND=JPIM) :: INBCSP = -99_JPIM             !  12
  INTEGER(KIND=JPIM) :: ISTRON = -99_JPIM             !  16
  INTEGER(KIND=JPIM) :: IPUILA = -99_JPIM             !  20
  INTEGER(KIND=JPIM) :: IDMOPL = -99_JPIM             !  24
END TYPE IO_SERV_FAGIOT_ARGS

TYPE IO_SERV_FAFRAME
! All parameters necessary for defining a FA frame
  INTEGER (KIND=JPIM)          :: NTYPTR = -99_JPIM
  INTEGER (KIND=JPIM)          :: NTRONC = -99_JPIM
  INTEGER (KIND=JPIM)          :: NNLATI = -99_JPIM
  INTEGER (KIND=JPIM)          :: NNXLON = -99_JPIM
  INTEGER (KIND=JPIM)          :: NNIVER = -99_JPIM
  INTEGER (KIND=JPIM), POINTER :: NNLOPA (:) => NULL ()
  INTEGER (KIND=JPIM), POINTER :: NNOZPA (:) => NULL ()
  REAL (KIND=JPRB)             :: RSLAPO = -99._JPRB
  REAL (KIND=JPRB)             :: RCLOPO = -99._JPRB
  REAL (KIND=JPRB)             :: RSLOPO = -99._JPRB
  REAL (KIND=JPRB)             :: RCODIL = -99._JPRB
  REAL (KIND=JPRB)             :: RREFER = -99._JPRB
  REAL (KIND=JPRB),    POINTER :: RSINLA (:) => NULL ()
  REAL (KIND=JPRB),    POINTER :: RAHYBR (:) => NULL ()
  REAL (KIND=JPRB),    POINTER :: RBHYBR (:) => NULL ()
  CHARACTER(LEN=32)            :: CNC = ""   ! frame name
END TYPE

TYPE IO_SERV_FPPARAM
  INTEGER (KIND=JPIM) :: ISIZEG 
  INTEGER (KIND=JPIM) :: ISIZPK
  CHARACTER (LEN=JPOSLEN) :: CFPDOM ! YOMFPC
END TYPE

! Model parameters passed to io_serv (FA frames + a few module variables)
TYPE IO_SERV_MODELPAR
  INTEGER(KIND=JPIM)          :: NSMAX                 ! YOMDIM
  INTEGER(KIND=JPIM)          :: NMSMAX                ! YOMDIM
  INTEGER(KIND=JPIM)          :: NSEFRE                ! YOMDIM
  INTEGER(KIND=JPIM)          :: NSPEC2G               ! YOMDIM
  INTEGER(KIND=JPIM)          :: NSPEC2MX              ! YOMDIM
  INTEGER(KIND=JPIM)          :: NGPTOTG               ! YOMGEM
  INTEGER(KIND=JPIM)          :: NGPTOTMX              ! YOMGEM
  INTEGER(KIND=JPIM), POINTER :: NISMAX (:) => NULL () ! YEMDIM
  INTEGER(KIND=JPIM), POINTER :: NCPL4M (:) => NULL () ! YEMLAP
  LOGICAL                     :: LELAM                 ! YOMCT0
  CHARACTER(LEN=16)           :: CNMEXP                ! YOMCT0
  INTEGER(KIND=JPIM)          :: NPRTRW                ! YOMCT0
  LOGICAL                     :: LINC                  ! YOMOP
  INTEGER(KIND=JPIM)          :: NFPDOM                ! YOMFPC
  INTEGER(KIND=JPIM)          :: NFPRGPLX              ! YOMFPG
! FA compression defaults
  TYPE (IO_SERV_FAGIOT_ARGS) :: YFAGIOT_ARGS
! FA parameters; model
  TYPE (IO_SERV_FAFRAME) :: YFRAME
! FA parameters; fullpos
  TYPE (IO_SERV_FAFRAME), POINTER :: YFRAMEFP (:) => NULL ()
  TYPE (IO_SERV_FPPARAM), POINTER :: YPARAMFP (:) => NULL ()
! Model distribution
  INTEGER(KIND=JPIM), POINTER :: ISPSORTL2G (:,:) => NULL ()
  INTEGER(KIND=JPIM), POINTER :: IGPSORTL2G (:,:) => NULL ()
  INTEGER(KIND=JPIM), POINTER :: IFPSORTL2G (:,:) => NULL ()
END TYPE

TYPE IO_SERV

! common

! log levels
  LOGICAL :: LWARN = .FALSE.
  LOGICAL :: LINFO = .FALSE.
  LOGICAL :: LDBUG = .FALSE.

! log open ?
  LOGICAL :: LLOG_OPEN = .FALSE.

! log base time
  REAL(KIND=JPRB) :: ZBTIME

  INTEGER(KIND=JPIM) :: NMSG_LEVEL        = 1
  LOGICAL            :: LMSG_FLUSH        = .TRUE.

  INTEGER(KIND=JPIM) :: NMSG_LEVEL_SERVER = 0
  INTEGER(KIND=JPIM) :: NMSG_LEVEL_CLIENT = 0
  LOGICAL            :: LMSG_FLUSH_SERVER = .TRUE.
  LOGICAL            :: LMSG_FLUSH_CLIENT = .FALSE.

! FA compression

  LOGICAL :: LCOMPRESS_FA = .FALSE.

! Misc

  LOGICAL :: LDUMPNORMS = .TRUE.

! processing level (see enumeration above NIO_SERV_PROCESS_NONE ...)
  INTEGER(KIND=JPIM) :: NPROCESS_LEVEL = 0

! Model MPI #1 + IO tasks communicator
  INTEGER(KIND=JPIM) :: NCOMM_W1IO  = -1
! Model communicator
  INTEGER(KIND=JPIM) :: NCOMM_WR    = -1
! IO server communicator
  INTEGER(KIND=JPIM) :: NCOMM_IO    = -1
! MPI_COMM_WORLD communicator
  INTEGER(KIND=JPIM) :: NCOMM_WRIO  = -1
! Rank of current task in MPI_COMM_WORLD
  INTEGER(KIND=JPIM) :: MYPROC_WRIO = -1
! Rank of current task in the IO group
  INTEGER(KIND=JPIM) :: MYPROC_IO   = -1
! Rank of current task in the working group (==YOMMP%MYPROC)
  INTEGER(KIND=JPIM) :: MYPROC_WR   = -1
! Number of tasks in COMM WORLD
  INTEGER(KIND=JPIM) :: NPROC_WRIO  = -1
! TRUE if the current task is running an IO server
  LOGICAL            :: LIO_SERV    = .FALSE.
  
  INTEGER(KIND=JPIM) :: NPROC_IO = 0
! Ranks of all tasks running an IO server in MPI_COMM_WORLD
  INTEGER(KIND=JPIM), POINTER :: MYPROCS_IO(:) => NULL ()
  
  INTEGER(KIND=JPIM) :: NPROC_WR = 0
! Ranks of all working tasks (running the forecast) in MPI_COMM_WORLD
  INTEGER(KIND=JPIM), POINTER :: MYPROCS_WR(:) => NULL ()

! Send specific

! Tag number (incremented automatically)
  INTEGER(KIND=JPIM) :: NIO_SERV_TAG         = NIO_SERV_TAG_ZERO
! NIO_SERV_METHOD : Blocking standard     = 1
!                   Non-blocking standard = 2
  INTEGER(KIND=JPIM) :: NIO_SERV_METHOD      = 1

! Max number of blocks that can be simultaneously allocated
  INTEGER(KIND=JPIM) :: NIO_SERV_BUF_MAXSIZE = 10 ! blocks
! Current number of allocated blocks
  INTEGER(KIND=JPIM) :: NIO_SERV_BUF_CURSIZE = 0

! List of currently allocated blocks (1:NIO_SERV_BUF_CURSIZE)
! size of IO_SERV_BUF is NIO_SERV_BUF_MAXSIZE
  TYPE(IO_SERV_MEM_BLOCK), POINTER :: IO_SERV_BUF (:) => NULL ()

  INTEGER(KIND=JPIM) :: NPROC_IO_CURRENT = 0

! Recv specific

! Compress with several threads
  LOGICAL :: LUSE_MT_COMPRESS = .TRUE.
! Write with several threads
  LOGICAL :: LUSE_MT_WRITE    = .TRUE.
! Record binary data
  LOGICAL :: LRECORD_RECV     = .FALSE.

! Use direct mapping model -> IO server
  LOGICAL :: LUSE_MAP = .FALSE.
! Send single field descriptors
  LOGICAL :: LFLDDESC_UNIQ    = .TRUE.
! Check consistency of multiple field descriptors
  LOGICAL :: LFLDDESC_CHECK   = .TRUE.
! Pending request list
  TYPE (IO_SERV_REQ), POINTER :: YREQ_LIST (:) => NULL ()

! Field fifo
  TYPE(IO_SERV_FFIELD_FIFO) :: IO_SERV_FFIFO 

! Compress threads
  INTEGER(KIND=JPIM) :: NTHREADS_COMPRESS = 1
  INTEGER(KIND=JPIA), POINTER :: NCOMPRETID (:) => NULL ()

! Compress field fifo
  TYPE(IO_SERV_CFIELD_FIFO) :: IO_SERV_CFIFO 

! Writer threads
  INTEGER(KIND=JPIM) :: NTHREADS_WRITE = 1
  INTEGER(KIND=JPIA), POINTER :: NWRITERTID (:) => NULL ()
  INTEGER(KIND=JPIA) :: NWRITE_MUTEX = 0
  INTEGER(KIND=JPIM) :: NOUTPUT_FMT  = 0 ! 0 = bin, 1 = fa

! Model parameters
  TYPE (IO_SERV_MODELPAR) :: MODELPAR

! Filename+date being processed

  INTEGER(KIND=JPIM) :: IDATEF (11)
  INTEGER(KIND=JPIM) :: ISTEP

END TYPE IO_SERV


! IO server used for forecast
TYPE(IO_SERV) :: IO_SERV_C001

SAVE

END MODULE YOMIO_SERV


