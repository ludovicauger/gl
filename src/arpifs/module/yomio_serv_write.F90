MODULE YOMIO_SERV_WRITE 

!**** *YOMIO_SERV_WRITE*  - Defines write routine parameters

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 01-01-2011

USE PARKIND1,       ONLY : JPRB, JPIM, JPIA, JPIB
USE YOMIO_SERV,     ONLY : IO_SERV_CFIELD_FIFO_ELT
USE FA_MOD, ONLY : FA_COM
USE LFIMOD, ONLY : LFICOM

IMPLICIT NONE

TYPE IO_SERV_WRITE_VARS
! Init flag
  LOGICAL                                 :: LINIT = .FALSE.
! Data received by write unit
  TYPE (IO_SERV_CFIELD_FIFO_ELT), POINTER :: YLC
! Thread identifier (this is a stringified stack address)
  CHARACTER(LEN=64)                       :: CLADDR
! Binary file we write to
  CHARACTER(LEN=64)                       :: CLF
! Write flag
  LOGICAL                                 :: LLWRT
! Stop flag
  LOGICAL                                 :: LLSTOP
! Private directory name
  CHARACTER(LEN=64)                       :: CLDIR = ''

! Binary file variables

! FILE* (file pointer)
  INTEGER(KIND=JPIA)                      :: IFP     
  INTEGER(KIND=JPIB)                      :: ISIZE   ! JPRB
! record size
  INTEGER(KIND=JPIB)                      :: IMEMB   
  INTEGER(KIND=JPIB)                      :: INWR    
! Current offset in binary file
  INTEGER(KIND=JPIB)                      :: IOFFSET = 0 

! FA file variables
  TYPE (FA_COM)                           :: YLFA
  TYPE (LFICOM)                           :: YLLFI
! Current opened filename
  CHARACTER(LEN=32)                       :: CFILENAME  = ""
  INTEGER(KIND=JPIM)                      :: ISTEP      = -1
  INTEGER(KIND=JPIM)                      :: IHH        = -1

! This array tells which files are open
  LOGICAL,            POINTER             :: LLFOPEN (:) => NULL ()

END TYPE IO_SERV_WRITE_VARS

SAVE

END MODULE YOMIO_SERV_WRITE
