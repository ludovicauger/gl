MODULE YOMIO_SERV_RECV

!**** *YOMIO_SERV_RECV*  - Defines io_serv recv variables
!                          (to be used in io_serv_recv.F90)

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 01-01-2011

!      Modifications :
!      P.Marguinaud : 11-09-2012 : Initialize IO_SERV_RECV_VARS members

USE PARKIND1,       ONLY : JPIM
USE YOMIO_SERV,     ONLY : IO_SERV_FFIELD_FIFO_ELT
USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDR1

IMPLICIT NONE

TYPE IO_SERV_RECV_VARS
! Recv initialized or not ?
  LOGICAL                                :: LINIT      = .FALSE.
! Number of received messages
  INTEGER(KIND=JPIM)                     :: ISTEP      = 0_JPIM
! Message size
  INTEGER(KIND=JPIM)                     :: ICOUNT     = 0_JPIM
! Message tag
  INTEGER(KIND=JPIM)                     :: ITAG       = 0_JPIM
! Message source
  INTEGER(KIND=JPIM)                     :: ISOURCE    = 0_JPIM
! Number of elements in compression FIFO
  INTEGER(KIND=JPIM)                     :: IFC        = 0_JPIM
! Number of elements in write FIFO
  INTEGER(KIND=JPIM)                     :: ICC        = 0_JPIM
! Number of stop signals received from model tasks
  INTEGER(KIND=JPIM)                     :: ITASKDONE  = 0_JPIM
! Lun used for saving received binary data
  INTEGER(KIND=JPIM)                     :: ILUN       = 0_JPIM
! Set to true when the server has to exit
  LOGICAL                                :: LLEXIT     = .FALSE.
! Set to true when handling a stop message
  LOGICAL                                :: LLSTOP     = .FALSE.
! Pass data in compress FIFO
  LOGICAL                                :: LLFWRD     = .FALSE.
! Standalone test
  LOGICAL                                :: LLDUMM     = .FALSE.
! Compression FIFO
  TYPE(IO_SERV_FFIELD_FIFO_ELT), POINTER :: YLF        => NULL ()
! Header of the message being processed
  TYPE(IO_SERV_HDR1)                     :: YLH
! Message string
  CHARACTER(LEN=128)                     :: CLMESS     = ''
! Filename for storing binary data
  CHARACTER(LEN=128)                     :: CLF        = ''
END TYPE IO_SERV_RECV_VARS

SAVE

END MODULE YOMIO_SERV_RECV
