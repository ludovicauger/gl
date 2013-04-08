MODULE YOMIO_SERV_CFIELD

!**** *YOMIO_SERV_CFIELD*  - Defines io_serv write payhold derived type

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 01-01-2011

!      Modifications :
!      P.Marguinaud : 11-09-2012 : Cleaning


USE PARKIND1,       ONLY : JPRB, JPIM
USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDRF
USE IOFLDDESC_MOD,  ONLY : IOCPTDESC
IMPLICIT NONE

TYPE IO_SERV_CFIELD
  REAL (KIND=JPRB), POINTER :: PBUF(:) => NULL ()
  TYPE (IOCPTDESC)          :: YCPDSC
  TYPE (IO_SERV_HDRF)       :: YHDR
END TYPE

SAVE

END MODULE YOMIO_SERV_CFIELD


