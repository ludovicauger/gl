MODULE YOMIO_SERV_RECV

USE PARKIND1,       ONLY : JPIM
USE YOMIO_SERV,     ONLY : IO_SERV_FFIELD_FIFO_ELT
USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDR

IMPLICIT NONE

TYPE IO_SERV_RECV_VARS
  LOGICAL                                :: LINIT = .FALSE.
  INTEGER(KIND=JPIM)                     :: ISTEP 
  INTEGER(KIND=JPIM)                     :: ICOUNT
  INTEGER(KIND=JPIM)                     :: ITAG
  INTEGER(KIND=JPIM)                     :: ISOURCE
  INTEGER(KIND=JPIM)                     :: IFC
  INTEGER(KIND=JPIM)                     :: ICC
  INTEGER(KIND=JPIM)                     :: ITASKDONE
  INTEGER(KIND=JPIM)                     :: ILUN
  LOGICAL                                :: LLEXIT
  LOGICAL                                :: LLSTOP
  LOGICAL                                :: LLFWRD
  LOGICAL                                :: LLDUMM
  TYPE(IO_SERV_FFIELD_FIFO_ELT), POINTER :: YLF
  TYPE(IO_SERV_HDR)                      :: YLH
  CHARACTER(LEN=128)                     :: CLMESS
  CHARACTER(LEN=128)                     :: CLF
END TYPE IO_SERV_RECV_VARS

SAVE

END MODULE YOMIO_SERV_RECV
