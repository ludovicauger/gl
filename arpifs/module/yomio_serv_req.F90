MODULE YOMIO_SERV_REQ

!**** *YOMIO_SERV_REQ*  - 

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 12-11-2012

USE PARKIND1, ONLY : JPIM, JPRB

USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDRG

IMPLICIT NONE

TYPE IO_SERV_REQ
  TYPE (IO_SERV_HDRG) :: YHDR                                   ! Header
  INTEGER (KIND=JPIM) :: ID (3) = (/ 0_JPIM, 0_JPIM, 0_JPIM /)  ! Request id
  REAL (KIND=JPRB), POINTER :: ZFLBUF (:) => NULL ()            ! Packed field descriptors + field data
  INTEGER (KIND=JPIM) :: NSIZER = 0_JPIM                        ! Number of points received
  LOGICAL             :: LHDROK = .FALSE.                       ! Field header set 
END TYPE IO_SERV_REQ

SAVE

END MODULE YOMIO_SERV_REQ
