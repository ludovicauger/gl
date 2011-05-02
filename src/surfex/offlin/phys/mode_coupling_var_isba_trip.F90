!###################
MODULE MODE_COUPLING_VAR_ISBA_TRIP
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!###################
!
!!****  *MODE_COUPLING_VAR_ISBA_TRIP*
!!
!!    PURPOSE
!!    -------
!    
!      The purpose of this routine is to store here all routines 
!      used to get or to put each variable used in the coupling of ISBA - TRIP.
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!       NONE          
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	B. Decharme       * Meteo France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    15/05/08
!--------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
  INTERFACE GET_COUPLING_MASK_ISBA_TRIP_n
      MODULE PROCEDURE GET_COUPLING_MASK_ISBA_TRIP_n
  END INTERFACE

  INTERFACE PUT_COUPLING_MASK_ISBA_TRIP_n
      MODULE PROCEDURE PUT_COUPLING_MASK_ISBA_TRIP_n
  END INTERFACE

  INTERFACE GET_COUPLING_VAR_TRIP_n
      MODULE PROCEDURE GET_COUPLING_VAR_TRIP_n
  END INTERFACE

  INTERFACE GET_COUPLING_VAR_ISBA_n
      MODULE PROCEDURE GET_COUPLING_VAR_ISBA_n
  END INTERFACE
  
  INTERFACE PUT_COUPLING_VAR_ISBA_n
      MODULE PROCEDURE PUT_COUPLING_VAR_ISBA_n
  END INTERFACE
!
!-------------------------------------------------------------------------------
!
CONTAINS
!
!-------------------------------------------------------------------------------
!
!     ###############################################
      SUBROUTINE GET_COUPLING_MASK_ISBA_TRIP_n(LMASK)
!     ###############################################
!
!!    PURPOSE
!!    -------
!    
!     put the Mask lon/lat ISBA - TRIP
!
USE MODD_TRIP_GRID_n, ONLY : GMASK
!
IMPLICIT NONE
!
!*      declarations of arguments
!
LOGICAL, DIMENSION(:,:), INTENT(OUT)  :: LMASK
!
!*      declarations of local variables
!
!*      procedure
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:GET_COUPLING_MASK_ISBA_TRIP_N',0,ZHOOK_HANDLE)
LMASK(:,:) = GMASK(:,:)
!
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:GET_COUPLING_MASK_ISBA_TRIP_N',1,ZHOOK_HANDLE)
END SUBROUTINE GET_COUPLING_MASK_ISBA_TRIP_n
!
!-------------------------------------------------------------------------------
!
!     ###############################################
      SUBROUTINE PUT_COUPLING_MASK_ISBA_TRIP_n(LMASK)
!     ###############################################
!
!!    PURPOSE
!!    -------
!    
!     put the Mask lon/lat ISBA - TRIP
!
USE MODD_TRIP_GRID_n, ONLY : GMASK
!
IMPLICIT NONE
!
!*      declarations of arguments
!
LOGICAL, DIMENSION(:,:), INTENT(IN)  :: LMASK
!
!*      declarations of local variables
!
!*      procedure
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:PUT_COUPLING_MASK_ISBA_TRIP_N',0,ZHOOK_HANDLE)
ALLOCATE(GMASK(SIZE(LMASK,1),SIZE(LMASK,2)))
!
GMASK(:,:) = LMASK(:,:)
!
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:PUT_COUPLING_MASK_ISBA_TRIP_N',1,ZHOOK_HANDLE)
END SUBROUTINE PUT_COUPLING_MASK_ISBA_TRIP_n
!
!-------------------------------------------------------------------------------
!
!     ###################################################
      SUBROUTINE GET_COUPLING_VAR_TRIP_n(PFFLOOD,PHFLOOD)
!     ###################################################
!
!!    PURPOSE
!!    -------
!    
!     Get TRIP - ISBA coupling variables
!
USE MODD_TRIP_n,      ONLY : XFFLOOD_C,XHFLOOD_C 
!
IMPLICIT NONE
!
!*      declarations of arguments
!
REAL, DIMENSION(:,:), INTENT(OUT)  :: PFFLOOD
REAL, DIMENSION(:,:), INTENT(OUT)  :: PHFLOOD
!
!*      declarations of local variables
!
!*      procedure
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:GET_COUPLING_VAR_TRIP_N',0,ZHOOK_HANDLE)
PFFLOOD (:,:) = XFFLOOD_C (:,:)
PHFLOOD (:,:) = XHFLOOD_C (:,:)
!
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:GET_COUPLING_VAR_TRIP_N',1,ZHOOK_HANDLE)
END SUBROUTINE GET_COUPLING_VAR_TRIP_n
!
!-------------------------------------------------------------------------------
!
!     ###########################################################################
      SUBROUTINE GET_COUPLING_VAR_ISBA_n(PDRAIN,PRUNOFF,PLE_FLOOD,PPFLOOD,PIFLOOD)
!     ###########################################################################
!
!!    PURPOSE
!!    -------
!    
!     Get TRIP - ISBA coupling variables
!
USE MODD_ISBA_n, ONLY : XCPL_DRAIN,XCPL_RUNOFF,XCPL_LE_FLOOD,&
                        XCPL_PFLOOD,XCPL_IFLOOD 
!
IMPLICIT NONE
!
!*      declarations of arguments
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PDRAIN
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PRUNOFF
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PLE_FLOOD
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PPFLOOD
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PIFLOOD
!
!*      declarations of local variables
!
!*      procedure
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:GET_COUPLING_VAR_ISBA_N',0,ZHOOK_HANDLE)
IF(PRESENT(PDRAIN   )) PDRAIN    = XCPL_DRAIN
IF(PRESENT(PRUNOFF  )) PRUNOFF   = XCPL_RUNOFF
IF(PRESENT(PLE_FLOOD)) PLE_FLOOD = XCPL_LE_FLOOD
IF(PRESENT(PPFLOOD  )) PPFLOOD   = XCPL_PFLOOD
IF(PRESENT(PIFLOOD  )) PIFLOOD   = XCPL_IFLOOD
!
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:GET_COUPLING_VAR_ISBA_N',1,ZHOOK_HANDLE)
END SUBROUTINE GET_COUPLING_VAR_ISBA_n
!
!-------------------------------------------------------------------------------
!
!     ####################################################################
      SUBROUTINE PUT_COUPLING_VAR_ISBA_n(PDRAIN,PRUNOFF,PFFLOOD,PHFLOOD, &
                                         PLE_FLOOD,PPFLOOD,PIFLOOD       )
!     ####################################################################
!
!!    PURPOSE
!!    -------
!    
!     Get TRIP - ISBA coupling variables
!
USE MODD_ISBA_n,      ONLY : XFFLOOD,XHFLOOD,XCPL_DRAIN,XCPL_RUNOFF,&
                             XCPL_LE_FLOOD,XCPL_PFLOOD,XCPL_IFLOOD
!
IMPLICIT NONE
!
!*      declarations of arguments
!
REAL, DIMENSION(:), INTENT(IN), OPTIONAL :: PFFLOOD
REAL, DIMENSION(:), INTENT(IN), OPTIONAL :: PHFLOOD
!
REAL, DIMENSION(:), INTENT(IN), OPTIONAL :: PDRAIN
REAL, DIMENSION(:), INTENT(IN), OPTIONAL :: PRUNOFF
REAL, DIMENSION(:), INTENT(IN), OPTIONAL :: PLE_FLOOD
REAL, DIMENSION(:), INTENT(IN), OPTIONAL :: PPFLOOD
REAL, DIMENSION(:), INTENT(IN), OPTIONAL :: PIFLOOD
!
!*      declarations of local variables
!
!*      procedure
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:PUT_COUPLING_VAR_ISBA_N',0,ZHOOK_HANDLE)
IF(PRESENT(PDRAIN   )) XCPL_DRAIN    = PDRAIN    
IF(PRESENT(PRUNOFF  )) XCPL_RUNOFF   = PRUNOFF   
IF(PRESENT(PFFLOOD  )) XFFLOOD       = PFFLOOD
IF(PRESENT(PHFLOOD  )) XHFLOOD       = PHFLOOD
IF(PRESENT(PLE_FLOOD)) XCPL_LE_FLOOD = PLE_FLOOD 
IF(PRESENT(PPFLOOD  )) XCPL_PFLOOD   = PPFLOOD   
IF(PRESENT(PIFLOOD  )) XCPL_IFLOOD   = PIFLOOD   
!
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:PUT_COUPLING_VAR_ISBA_N',1,ZHOOK_HANDLE)
END SUBROUTINE PUT_COUPLING_VAR_ISBA_n
!
!-------------------------------------------------------------------------------
!
END MODULE MODE_COUPLING_VAR_ISBA_TRIP      
