MODULE YOMIO_SERV_COMPRESS 

!**** *YOMIO_SERV_COMPRESS*  - Defines io_serv compress variables

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 01-01-2011

!      Modifications :
!      P.Marguinaud : 11-09-2012 : Initialize IO_SERV_COMPRESS_VARS members


USE PARKIND1,   ONLY : JPRB, JPIM
USE YOMIO_SERV, ONLY : IO_SERV_FFIELD_FIFO_ELT,     &
                     & IO_SERV_CFIELD_FIFO_ELT
USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDRF
USE FA_MOD, ONLY : FA_COM
USE LFIMOD, ONLY : LFICOM

IMPLICIT NONE

TYPE IO_SERV_COMPRESS_VARS
! Compression initialized
  LOGICAL                                 :: LINIT = .FALSE.
! Incoming FIFO
  TYPE (IO_SERV_FFIELD_FIFO_ELT), POINTER :: YLF => NULL ()
! Output FIFO
  TYPE (IO_SERV_CFIELD_FIFO_ELT), POINTER :: YLC => NULL ()
! The task will stop
  LOGICAL                                 :: LLSTOP = .FALSE.
! The data will be passed to the write FIFO
  LOGICAL                                 :: LLFWRD = .FALSE.
! Header being processed
  TYPE (IO_SERV_HDRF)                     :: YLHDR
! FA & LFI structs
  TYPE (FA_COM)                           :: YLFA
  TYPE (LFICOM)                           :: YLLFI
! Size of compressed data
  INTEGER (KIND=JPIM)                     :: ISIZE  = 0_JPIM
! FA arguments
  INTEGER (KIND=JPIM)                     :: IERR   = 0_JPIM
  INTEGER (KIND=JPIM)                     :: INBARI = 0_JPIM
! Offset in incoming buffer
  INTEGER (KIND=JPIM)                     :: IOFF   = 0_JPIM
! Memory holding compressed data
  REAL (KIND=JPRB),               POINTER :: ZBUF (:) => NULL ()
END TYPE IO_SERV_COMPRESS_VARS

SAVE

END MODULE YOMIO_SERV_COMPRESS
