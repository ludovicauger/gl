!     ################################
MODULE MODI_AROOPEN_AUX_IO_SURF
!     ################################
INTERFACE
SUBROUTINE AROOPEN_AUX_IO_SURF(HFILE,HFILETYPE,HMASK)

CHARACTER(LEN=28), INTENT(IN)  :: HFILE     ! file name
CHARACTER(LEN=6),  INTENT(IN)  :: HFILETYPE ! main program
CHARACTER(LEN=6),  INTENT(IN)  :: HMASK

END SUBROUTINE AROOPEN_AUX_IO_SURF
END INTERFACE
END MODULE MODI_AROOPEN_AUX_IO_SURF

!     #############################################################
SUBROUTINE AROOPEN_AUX_IO_SURF(HFILE,HFILETYPE,HMASK)

USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

USE MODI_GET_1D_MASK

USE MODD_IO_SURF_ARO, ONLY : NMASK, CMASK, NKPROMA, YSURFEX_CACHE_IN, &
                           & YSURFEX_CACHE_IN_AUX_IO_SURF

IMPLICIT NONE

CHARACTER(LEN=28), INTENT(IN)  :: HFILE     ! file name
CHARACTER(LEN=6),  INTENT(IN)  :: HFILETYPE ! main program
CHARACTER(LEN=6),  INTENT(IN)  :: HMASK

!     #######################################################
!
!!****  *AROOPEN_AUX_IO_SURF* - routine to open surface IO files (AROME universe)
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!      S.Malardel   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original
!!      P.Marguinaud : 11-09-2012 : Try to do something
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!

REAL, DIMENSION(:),ALLOCATABLE :: ZFULL  ! total cover
INTEGER :: IL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('AROOPEN_AUX_IO_SURF',0,ZHOOK_HANDLE)

YSURFEX_CACHE_IN => YSURFEX_CACHE_IN_AUX_IO_SURF

IL = NKPROMA

CMASK = HMASK
ALLOCATE (ZFULL (IL))
ALLOCATE (NMASK (IL))
ZFULL=1.
CALL GET_1D_MASK(IL,IL,ZFULL,NMASK)
CMASK = HMASK

IF (LHOOK) CALL DR_HOOK('AROOPEN_AUX_IO_SURF',1,ZHOOK_HANDLE)
END SUBROUTINE AROOPEN_AUX_IO_SURF
