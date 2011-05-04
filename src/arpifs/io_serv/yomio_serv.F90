MODULE YOMIO_SERV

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
IMPLICIT NONE

! MYPROC_WRIO     : Rank of current task in MPI_COMM_WORLD
! MYPROC_IO       : Rank of current task in the IO group
! MYPROC_WR       : Rank of current task in the working group (==YOMMP%MYPROC)
! NCOMM_WRIO      : MPI_COMM_WORLD communicator
! NPROC_WRIO      : Number of tasks in COMM WORLD

! LIO_SERV        : TRUE if the current task is running an IO server
! MYPROCS_WR      : Ranks of all working tasks (running the forecast) in MPI_COMM_WORLD
! MYPROCS_IO      : Ranks of all tasks running an IO server in MPI_COMM_WORLD

! NIO_SERV_TAG    : Tag number (incremented automatically)
! NIO_SERV_METHOD : Blocking standard     = 1
!                   Non-blocking standard = 2

! NIO_SERV_BUF_MAXSIZE : max number of blocks that can be simultaneously allocated
! NIO_SERV_BUF_CURSIZE : current number of allocated blocks
! IO_SERV_BUF          : list of currently allocated blocks (1:NIO_SERV_BUF_CURSIZE)
!                        size of IO_SERV_BUF is NIO_SERV_BUF_MAXSIZE

INTEGER(KIND=JPIM), PARAMETER :: NIO_SERV_SEND_BLOCKING_STD     = 1, &
                               & NIO_SERV_SEND_NON_BLOCKING_STD = 2

! processing levels
INTEGER(KIND=JPIM), PARAMETER :: NIO_SERV_PROCESS_FRST = 0, &
                               & NIO_SERV_PROCESS_NONE = 0, &
                               & NIO_SERV_PROCESS_RECV = 1, &
                               & NIO_SERV_PROCESS_RECO = 2, &
                               & NIO_SERV_PROCESS_COMP = 3, &
                               & NIO_SERV_PROCESS_COWR = 4, &
                               & NIO_SERV_PROCESS_WRIT = 5, &
                               & NIO_SERV_PROCESS_LAST = 5

CHARACTER(LEN=10), PARAMETER :: CIO_SERV_PROCESS_LABL(NIO_SERV_PROCESS_FRST:NIO_SERV_PROCESS_LAST) &
                             & = (/ 'NONE      ', 'RECV      ', 'RECV--COMP', &
                             &      'COMP      ', 'COMP--WRIT', 'WRIT      ' /)

INTEGER (KIND=JPIM), PARAMETER :: NUNIT = 9_JPIM

INTEGER(KIND=JPIM), PARAMETER :: NIO_SERV_TAG_ZERO = 0_JPIM

TYPE IO_SERV_MEM_BLOCK
  REAL(KIND=JPRB), POINTER :: R(:,:) => NULL ()
  INTEGER(KIND=JPIM)       :: NREQID = -1
END TYPE

TYPE IO_SERV_MODELPAR
  INTEGER(KIND=JPIM) :: NSMAX      ! YOMDIM
  INTEGER(KIND=JPIM) :: NMSMAX     ! YOMDIM
  INTEGER(KIND=JPIM) :: NSEFRE     ! YOMDIM
  INTEGER(KIND=JPIM) :: NSPEC2G    ! YOMDIM
  INTEGER(KIND=JPIM), POINTER :: NISMAX (:) => NULL ()
  INTEGER(KIND=JPIM), POINTER :: NCPL4M (:) => NULL ()
  LOGICAL            :: LELAM
! FA parameters
  INTEGER (KIND=JPIM) :: NTYPTR, NTRONC, NNLATI, NNXLON, NNIVER
  INTEGER (KIND=JPIM), POINTER :: NNLOPA (:), NNOZPA (:)
  REAL (KIND=JPRB) :: RSLAPO, RCLOPO, RSLOPO, RCODIL, RREFER
  REAL (KIND=JPRB), POINTER :: RSINLA (:), RAHYBR (:), RBHYBR (:)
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

! misc

  LOGICAL :: LDUMPNORMS = .TRUE.

! processing level (see enumeration above NIO_SERV_PROCESS_NONE ...)
  INTEGER(KIND=JPIM) :: NPROCESS_LEVEL = 0

  INTEGER(KIND=JPIM) :: NCOMM_WRIO  = -1
  INTEGER(KIND=JPIM) :: MYPROC_WRIO = -1
  INTEGER(KIND=JPIM) :: MYPROC_IO   = -1
  INTEGER(KIND=JPIM) :: MYPROC_WR   = -1
  INTEGER(KIND=JPIM) :: NPROC_WRIO  = -1
  LOGICAL            :: LIO_SERV    = .FALSE.
  
  INTEGER(KIND=JPIM) :: NPROC_IO = 0
  INTEGER(KIND=JPIM), POINTER :: MYPROCS_IO(:) => NULL ()
  
  INTEGER(KIND=JPIM) :: NPROC_WR = 0
  INTEGER(KIND=JPIM), POINTER :: MYPROCS_WR(:) => NULL ()

! send specific

  INTEGER(KIND=JPIM) :: NIO_SERV_TAG         = NIO_SERV_TAG_ZERO
  INTEGER(KIND=JPIM) :: NIO_SERV_FILE        = 0
  INTEGER(KIND=JPIM) :: NIO_SERV_METHOD      = 1

  INTEGER(KIND=JPIM) :: NIO_SERV_BUF_MAXSIZE = 10 ! blocks
  INTEGER(KIND=JPIM) :: NIO_SERV_BUF_CURSIZE = 0

  TYPE(IO_SERV_MEM_BLOCK), POINTER :: IO_SERV_BUF (:) => NULL ()

  LOGICAL :: LUSE_OLD_MPIOH = .FALSE.
  INTEGER(KIND=JPIM), POINTER :: NSEND_BY_PROC_WR(:) => NULL ()
  INTEGER(KIND=JPIM) :: NPROC_IO_CURRENT = 0

! recv specific

  LOGICAL :: LUSE_MT_COMPRESS = .TRUE.
  LOGICAL :: LUSE_MT_WRITE    = .TRUE.
  LOGICAL :: LRECORD_RECV     = .FALSE.

! field fifo
  TYPE(IO_SERV_FFIELD_FIFO) :: IO_SERV_FFIFO 

! compress threads
  INTEGER(KIND=JPIM) :: NTHREADS_COMPRESS = 1
  INTEGER(KIND=JPIA), POINTER :: NCOMPRETID (:) => NULL ()

! compress field fifo
  TYPE(IO_SERV_CFIELD_FIFO) :: IO_SERV_CFIFO 

! writer threads
  INTEGER(KIND=JPIM) :: NTHREADS_WRITE = 1
  INTEGER(KIND=JPIA), POINTER :: NWRITERTID (:) => NULL ()
  LOGICAL :: L1FILE_PER_THREAD = .FALSE.


  INTEGER(KIND=JPIA) :: NWRITE_MUTEX = 0

  TYPE (IO_SERV_MODELPAR) :: MODELPAR

END TYPE

TYPE(IO_SERV) :: IO_SERV_C001

SAVE

END MODULE YOMIO_SERV


