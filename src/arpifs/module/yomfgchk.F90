MODULE YOMFGCHK

!**** *YOMFGCHK*  - Hold arrays necessary for fgchk.F90 (Meteo-France only)

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE* 
!      Original : 05-02-2013

USE PARKIND1, ONLY : JPRB

IMPLICIT NONE

SAVE

REAL (KIND=JPRB), ALLOCATABLE :: ZFGERR (:,:)

END MODULE YOMFGCHK
