!     ######spl
      SUBROUTINE AROOPEN_AUX_IO_SURF(HFILE,HFILETYPE,HMASK)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
!!	S.Malardel   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AROOPEN_AUX_IO_SURF',0,ZHOOK_HANDLE)
print*,' ROUTINE AROOPEN_AUX_IO_SURF non ecrite'
print*,' contacter S.Malardel si vous passez par la'
stop
!

!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('AROOPEN_AUX_IO_SURF',1,ZHOOK_HANDLE)
END SUBROUTINE AROOPEN_AUX_IO_SURF
