!#################
MODULE MODI_ISBA_FLOOD_UPDATE_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!#################
!
!
!
INTERFACE
!
!
!
      SUBROUTINE ISBA_FLOOD_UPDATE_n(PTSTEP,OFLOOD,PCPL_DRAIN,PCPL_RUNOFF,  &
                                     PCPL_LE_FLOOD,PCPL_PFLOOD,PCPL_IFLOOD)
!
!
!*      0.1    declarations of arguments
!
LOGICAL,              INTENT(IN)   :: OFLOOD
!
REAL, INTENT(IN)                   :: PTSTEP
REAL, DIMENSION(:,:), INTENT(IN)   :: PCPL_DRAIN
REAL, DIMENSION(:,:), INTENT(IN)   :: PCPL_RUNOFF
REAL, DIMENSION(:,:), INTENT(IN)   :: PCPL_LE_FLOOD
REAL, DIMENSION(:,:), INTENT(IN)   :: PCPL_PFLOOD
REAL, DIMENSION(:,:), INTENT(IN)   :: PCPL_IFLOOD
!
END SUBROUTINE ISBA_FLOOD_UPDATE_n
!
!
!
END INTERFACE
!
!
!
END MODULE MODI_ISBA_FLOOD_UPDATE_n
!
!
!     #######################################################################
      SUBROUTINE ISBA_FLOOD_UPDATE_n(PTSTEP,OFLOOD,PCPL_DRAIN,PCPL_RUNOFF,  &
                                     PCPL_LE_FLOOD,PCPL_PFLOOD,PCPL_IFLOOD)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################################
!
!!****  *ISBA_FLOOD_UPDATE_n*  
!!
!!    PURPOSE
!!    -------
!         
!     
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    none
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------ 
!!
!!      
!!    REFERENCE
!!    ---------
!!
!!      
!!    AUTHOR
!!    ------
!!
!!	B. Decharme           * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CSTS,        ONLY : XLVTT, XRHOLW
USE MODD_ISBA_GRID_n, ONLY : XMESH_SIZE
USE MODD_ISBA_n,      ONLY : XPATCH, XCPL_LE_FLOOD, XCPL_PFLOOD, &
                             XCPL_IFLOOD, XCPL_DRAIN, XCPL_RUNOFF
!
USE MODI_PACK_SAME_RANK
USE MODI_UNPACK_SAME_RANK
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
LOGICAL,              INTENT(IN)   :: OFLOOD
!
REAL, INTENT(IN)                   :: PTSTEP
REAL, DIMENSION(:,:), INTENT(IN)   :: PCPL_DRAIN
REAL, DIMENSION(:,:), INTENT(IN)   :: PCPL_RUNOFF
REAL, DIMENSION(:,:), INTENT(IN)   :: PCPL_LE_FLOOD
REAL, DIMENSION(:,:), INTENT(IN)   :: PCPL_PFLOOD
REAL, DIMENSION(:,:), INTENT(IN)   :: PCPL_IFLOOD
!
!*      0.2    declarations of local variables
!
INTEGER :: JPATCH ! tile loop counter
REAL, DIMENSION(:), ALLOCATABLE :: ZSUMPATCH
!
!-------------------------------------------------------------------------------
! Initialize and allocate local variable
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ISBA_FLOOD_UPDATE_N',0,ZHOOK_HANDLE)
ALLOCATE(ZSUMPATCH(SIZE(XPATCH,1)))
ZSUMPATCH(:) = 0.
DO JPATCH=1,SIZE(XPATCH,2)
  ZSUMPATCH(:) = ZSUMPATCH(:) + XPATCH(:,JPATCH)
END DO
!
!* update ISBA - TRIP coupling variable
!  ------------------------------------
!
!kg/m²
DO JPATCH=1,SIZE(XPATCH,2)
   WHERE (ZSUMPATCH(:) > 0.)
         XCPL_DRAIN (:) = XCPL_DRAIN (:) + PTSTEP * MAX(PCPL_DRAIN (:,JPATCH),0.0) * XPATCH(:,JPATCH)/ZSUMPATCH(:) 
         XCPL_RUNOFF(:) = XCPL_RUNOFF(:) + PTSTEP * MAX(PCPL_RUNOFF(:,JPATCH),0.0) * XPATCH(:,JPATCH)/ZSUMPATCH(:) 
   END WHERE
END DO
!
IF(OFLOOD)THEN
!        
!* update the Floodplains diagnostics for the coupling with TRIP !
!  ---------------------------------------------------------------
!
! kg/m²
  DO JPATCH=1,SIZE(XPATCH,2)
     WHERE (ZSUMPATCH(:) > 0.)
           XCPL_LE_FLOOD(:)  = XCPL_LE_FLOOD(:) + PTSTEP * PCPL_LE_FLOOD(:,JPATCH)*XPATCH(:,JPATCH)/ZSUMPATCH(:)
           XCPL_PFLOOD  (:)  = XCPL_PFLOOD  (:) + PTSTEP * PCPL_PFLOOD  (:,JPATCH)*XPATCH(:,JPATCH)/ZSUMPATCH(:)
           XCPL_IFLOOD  (:)  = XCPL_IFLOOD  (:) + PTSTEP * PCPL_IFLOOD  (:,JPATCH)*XPATCH(:,JPATCH)/ZSUMPATCH(:)
     END WHERE
  END DO
!
ENDIF
!
DEALLOCATE(ZSUMPATCH)
!
IF (LHOOK) CALL DR_HOOK('ISBA_FLOOD_UPDATE_N',1,ZHOOK_HANDLE)
END SUBROUTINE ISBA_FLOOD_UPDATE_n
!-------------------------------------------------------------------------------
