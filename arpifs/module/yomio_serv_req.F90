MODULE YOMIO_SERV_REQ

!**** *YOMIO_SERV_REQ*  - 

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 12-11-2012

!     Modifications :
!     P. Marguinaud : 10-10-2013 : Make it work

USE PARKIND1, ONLY : JPIM, JPRB

USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDRG
USE IOFLDDESC_MOD, ONLY : IOFLDDESC

IMPLICIT NONE

INTEGER (KIND=JPIM), PARAMETER :: NREQIDSIZE = 4_JPIM

TYPE IO_SERV_REQ
  TYPE (IO_SERV_HDRG) :: YHDR                                                    ! Header
  INTEGER (KIND=JPIM) :: ID (NREQIDSIZE) = (/ 0_JPIM, 0_JPIM, 0_JPIM, 0_JPIM /)  ! Request id
  REAL (KIND=JPRB),    POINTER :: ZFLBUF (:) => NULL ()                          ! Packed field descriptors + field data
  TYPE (IOFLDDESC),    POINTER :: YFLDSC (:) => NULL ()                          ! Field descriptors
  INTEGER (KIND=JPIM), POINTER :: IFLOFF (:) => NULL ()                          ! Field offsets
  INTEGER (KIND=JPIM) :: NSIZER = 0_JPIM                                         ! Number of points received
  INTEGER (KIND=JPIM) :: NSIZED = 0_JPIM                                         ! Number of 8-byte words received (including header data)
  LOGICAL             :: LHDROK = .FALSE.                                        ! Field header set 
END TYPE IO_SERV_REQ

TYPE IO_SERV_REQ_PTR
  TYPE (IO_SERV_REQ), POINTER :: P => NULL ()
END TYPE IO_SERV_REQ_PTR

SAVE

END MODULE YOMIO_SERV_REQ

