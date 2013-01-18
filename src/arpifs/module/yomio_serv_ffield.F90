MODULE YOMIO_SERV_FFIELD

!**** *YOMIO_SERV_FFIELD*  - Defines compression incoming payhold derived type

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 01-01-2011


USE PARKIND1, ONLY : JPRB
IMPLICIT NONE

TYPE IO_SERV_FFIELD
  REAL(KIND=JPRB), POINTER :: PBUF(:) => NULL ()
END TYPE

SAVE

END MODULE YOMIO_SERV_FFIELD
