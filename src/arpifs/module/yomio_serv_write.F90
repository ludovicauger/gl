MODULE YOMIO_SERV_WRITE 

USE PARKIND1,       ONLY : JPRB, JPIM, JPIA, JPIB
USE YOMIO_SERV,     ONLY : IO_SERV_CFIELD_FIFO_ELT

IMPLICIT NONE

TYPE IO_SERV_WRITE_VARS
  LOGICAL                                 :: LINIT = .FALSE.
  TYPE (IO_SERV_CFIELD_FIFO_ELT), POINTER :: YLC
  INTEGER(KIND=JPIM)                      :: ILUN
  CHARACTER(LEN=64)                       :: CLF
  CHARACTER(LEN=64)                       :: CLADDR
  LOGICAL                                 :: LLWRT
  LOGICAL                                 :: LLSTOP
  LOGICAL                                 :: LLFPT
  INTEGER(KIND=JPIM)                      :: ISTAT
  INTEGER(KIND=JPIM)                      :: IER
  INTEGER(KIND=JPIA)                      :: IFP
  INTEGER(KIND=JPIB)                      :: ISIZE
  INTEGER(KIND=JPIB)                      :: ISIZ1
  INTEGER(KIND=JPIB)                      :: ISIZ2
  INTEGER(KIND=JPIB)                      :: IMEMB
  INTEGER(KIND=JPIB)                      :: INWR
  INTEGER(KIND=JPIB)                      :: IFSTAT (13)
  INTEGER(KIND=JPIM)                      :: IFLNO
END TYPE IO_SERV_WRITE_VARS

SAVE

END MODULE YOMIO_SERV_WRITE
