!     ################################
MODULE MODI_AROEND_IO_SURF_N
!     ################################
INTERFACE
SUBROUTINE AROEND_IO_SURF_N(HPROGRAM)

CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program

END SUBROUTINE AROEND_IO_SURF_N
END INTERFACE
END MODULE MODI_AROEND_IO_SURF_N

!     #############################################################
SUBROUTINE AROEND_IO_SURF_N(HPROGRAM)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *AROEND_IO_SURF_n* - routine to close IO files in MESONH universe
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
!!      Original    09/2003
!!     A.Alias 12/2008  - Call to END_IO_SURF_FA added for FA files
!-------------------------------------------------------------------------------
!
USE MODD_IO_SURF_ARO, ONLY : NMASK

IMPLICIT NONE

CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AROEND_IO_SURF_N',0,ZHOOK_HANDLE)

DEALLOCATE(NMASK)

IF (LHOOK) CALL DR_HOOK('AROEND_IO_SURF_N',1,ZHOOK_HANDLE)
END SUBROUTINE AROEND_IO_SURF_N
