!     ################################
MODULE MODI_AROGET_SIZE_FULL_N
!     ################################
INTERFACE
SUBROUTINE AROGET_SIZE_FULL_N(HPROGRAM,KDIM_FULL,KSIZE_FULL)

CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
INTEGER         ,  INTENT(IN)  :: KDIM_FULL  ! total number of points
INTEGER         ,  INTENT(OUT) :: KSIZE_FULL ! total number of points on this proc

END SUBROUTINE AROGET_SIZE_FULL_N
END INTERFACE
END MODULE MODI_AROGET_SIZE_FULL_N

!     #############################################################
SUBROUTINE AROGET_SIZE_FULL_N(HPROGRAM,KDIM_FULL,KSIZE_FULL)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *AROGET_SIZE_FULL_n* - routine to get number of points on this processor
!!                             (AROME universe)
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
!!      S.Malardel    *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    05/2004
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
USE MODD_IO_SURF_ARO, ONLY : NKPROMA
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
INTEGER         ,  INTENT(IN)  :: KDIM_FULL  ! total number of points
INTEGER         ,  INTENT(OUT) :: KSIZE_FULL ! total number of points on this proc
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AROGET_SIZE_FULL_N',0,ZHOOK_HANDLE)
KSIZE_FULL = NKPROMA
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('AROGET_SIZE_FULL_N',1,ZHOOK_HANDLE)
END SUBROUTINE AROGET_SIZE_FULL_N
