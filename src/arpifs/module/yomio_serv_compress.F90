MODULE YOMIO_SERV_COMPRESS 

USE PARKIND1,   ONLY : JPRB, JPIM
USE YOMIO_SERV, ONLY : IO_SERV_FFIELD_FIFO_ELT,     &
                     & IO_SERV_CFIELD_FIFO_ELT
USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDR
USE FA_MOD, ONLY : FA_COM
USE LFIMOD, ONLY : LFICOM

IMPLICIT NONE

TYPE IO_SERV_COMPRESS_VARS
  LOGICAL                                 :: LINIT = .FALSE.
  TYPE (IO_SERV_FFIELD_FIFO_ELT), POINTER :: YLF
  TYPE (IO_SERV_CFIELD_FIFO_ELT), POINTER :: YLC
  LOGICAL                                 :: LLSTOP
  LOGICAL                                 :: LLFWRD
  TYPE (IO_SERV_HDR)                      :: YLHDR
  TYPE (FA_COM)                           :: YLFA
  TYPE (LFICOM)                           :: YLLFI
  INTEGER (KIND=JPIM)                     :: ISIZE
  INTEGER (KIND=JPIM)                     :: IERR
  INTEGER (KIND=JPIM)                     :: INBARI
  INTEGER (KIND=JPIM)                     :: IOFF
  REAL (KIND=JPRB),               POINTER :: ZBUF (:) 
END TYPE IO_SERV_COMPRESS_VARS

SAVE

END MODULE YOMIO_SERV_COMPRESS
