!############################
MODULE MODI_UNPACK_CH_ISBA_PATCH_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!############################
!
INTERFACE
!
SUBROUTINE UNPACK_CH_ISBA_PATCH_n(KMASK,KSIZE,KNPATCH,KPATCH)
!
INTEGER, INTENT(IN)               :: KSIZE, KPATCH, KNPATCH
INTEGER, DIMENSION(:), INTENT(IN) :: KMASK
!
END SUBROUTINE UNPACK_CH_ISBA_PATCH_n
!
END INTERFACE
!
END MODULE MODI_UNPACK_CH_ISBA_PATCH_n
!
!##############################################
SUBROUTINE UNPACK_CH_ISBA_PATCH_n(KMASK,KSIZE,KNPATCH,KPATCH)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!##############################################
!
!!****  *UNPACK_CH_ISBA_PATCH_n* - unpacks ISBA prognostic variables
!!
!!    PURPOSE
!!    -------
!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     A. Boone
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!------------------------------------------------------------------
!
USE MODD_CH_ISBA_n,      ONLY : XDEP
USE MODD_PACK_CH_ISBA,   ONLY : XP_DEP, XP_SOILRC_SO2, XP_SOILRC_O3
!
USE MODD_SURF_PAR,       ONLY : XUNDEF
!
IMPLICIT NONE
!
INTEGER, INTENT(IN)               :: KSIZE, KPATCH, KNPATCH
!
INTEGER, DIMENSION(:), INTENT(IN) :: KMASK
!
INTEGER :: JJ, JI, JSV
!
!
! Only save values for patches which are in use:
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('UNPACK_CH_ISBA_PATCH_N',0,ZHOOK_HANDLE)
XDEP(:,:,KPATCH) = XUNDEF
!
IF (KNPATCH==1) THEN
  DO JSV=1,SIZE(XDEP,2)
    XDEP(:,JSV,KPATCH) = XP_DEP        (:,JSV) 
  END DO

ELSE
  DO JSV=1,SIZE(XDEP,2)
    DO JJ=1,KSIZE
      JI                  = KMASK         (JJ)
      XDEP(JI,JSV,KPATCH) = XP_DEP        (JJ,JSV) 
    END DO
  END DO
END IF
!
DEALLOCATE(XP_SOILRC_SO2   )
DEALLOCATE(XP_SOILRC_O3    )
DEALLOCATE(XP_DEP          )
!
IF (LHOOK) CALL DR_HOOK('UNPACK_CH_ISBA_PATCH_N',1,ZHOOK_HANDLE)
END SUBROUTINE UNPACK_CH_ISBA_PATCH_n
