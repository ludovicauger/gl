!###################
MODULE MODE_COUPLING_VAR_ISBA_TRIP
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
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!*      declarations of local variables
!
!*      procedure
!
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:GET_COUPLING_MASK_ISBA_TRIP_N',0,ZHOOK_HANDLE)
LMASK(:,:) = GMASK(:,:)
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:GET_COUPLING_MASK_ISBA_TRIP_N',1,ZHOOK_HANDLE)
!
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!*      declarations of local variables
!
!*      procedure
!
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:PUT_COUPLING_MASK_ISBA_TRIP_N',0,ZHOOK_HANDLE)
ALLOCATE(GMASK  (SIZE(LMASK,1),SIZE(LMASK,2)))
!
GMASK  (:,:) = LMASK  (:,:)
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:PUT_COUPLING_MASK_ISBA_TRIP_N',1,ZHOOK_HANDLE)
!
END SUBROUTINE PUT_COUPLING_MASK_ISBA_TRIP_n
!
!-------------------------------------------------------------------------------
!
!     ####################################################
      SUBROUTINE GET_COUPLING_VAR_TRIP_n(PFFLOOD,PPIFLOOD)
!     ####################################################
!
!!    PURPOSE
!!    -------
!    
!     Get TRIP - ISBA coupling variables
!
USE MODD_TRIP_n,      ONLY : XFFLOOD_C,XPIFLOOD_C 
!
IMPLICIT NONE
!
!*      declarations of arguments
!
REAL, DIMENSION(:,:), INTENT(OUT)  :: PFFLOOD
REAL, DIMENSION(:,:), INTENT(OUT)  :: PPIFLOOD
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!*      declarations of local variables
!
!*      procedure
!
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:GET_COUPLING_VAR_TRIP_N',0,ZHOOK_HANDLE)
PFFLOOD (:,:) = XFFLOOD_C (:,:)
PPIFLOOD(:,:) = XPIFLOOD_C(:,:)
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:GET_COUPLING_VAR_TRIP_N',1,ZHOOK_HANDLE)
!
END SUBROUTINE GET_COUPLING_VAR_TRIP_n
!
!-------------------------------------------------------------------------------
!
!     ##########################################################################
      SUBROUTINE GET_COUPLING_VAR_ISBA_n(PDRAIN,PRUNOFF,PEFLOOD,PPFLOOD,PIFLOOD)
!     ##########################################################################
!
!!    PURPOSE
!!    -------
!    
!     Get TRIP - ISBA coupling variables
!
USE MODD_ISBA_n, ONLY : XCPL_DRAIN,XCPL_RUNOFF,XCPL_EFLOOD,  &
                         XCPL_PFLOOD,XCPL_IFLOOD,XCPL_ICEFLUX,&
                         LGLACIER, TSNOW 
!
IMPLICIT NONE
!
!*      declarations of arguments
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PDRAIN
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PRUNOFF
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PEFLOOD
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PPFLOOD
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PIFLOOD
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!*      declarations of local variables
!
!*      procedure
!
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:GET_COUPLING_VAR_ISBA_N',0,ZHOOK_HANDLE)
IF(PRESENT(PDRAIN   ))THEN
   IF(LGLACIER.AND.TSNOW%SCHEME=='D95')THEN
     PDRAIN    =  XCPL_DRAIN + XCPL_ICEFLUX     
   ELSE
     PDRAIN    =  XCPL_DRAIN
   ENDIF
ENDIF
IF(PRESENT(PRUNOFF  )) PRUNOFF   = XCPL_RUNOFF
IF(PRESENT(PEFLOOD  )) PEFLOOD   = XCPL_EFLOOD
IF(PRESENT(PPFLOOD  )) PPFLOOD   = XCPL_PFLOOD
IF(PRESENT(PIFLOOD  )) PIFLOOD   = XCPL_IFLOOD
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:GET_COUPLING_VAR_ISBA_N',1,ZHOOK_HANDLE)
!
END SUBROUTINE GET_COUPLING_VAR_ISBA_n
!
!-------------------------------------------------------------------------------
!
!     ####################################################################
      SUBROUTINE PUT_COUPLING_VAR_ISBA_n(PDRAIN,PRUNOFF,PFFLOOD,PPIFLOOD,&
                                          PEFLOOD,PPFLOOD,PIFLOOD,PTSTEP  ) 
!     ####################################################################
!
!!    PURPOSE
!!    -------
!    
!     Get TRIP - ISBA coupling variables
!
USE MODD_ISBA_n,      ONLY : XFFLOOD,XPIFLOOD,XCPL_DRAIN,XCPL_RUNOFF, &
                              XCPL_EFLOOD,XCPL_PFLOOD,XCPL_IFLOOD,     &
                              XTSTEP_COUPLING 
!
IMPLICIT NONE
!
!*      declarations of arguments
!
REAL, DIMENSION(:), INTENT(IN), OPTIONAL :: PFFLOOD
REAL, DIMENSION(:), INTENT(IN), OPTIONAL :: PPIFLOOD
!
REAL, DIMENSION(:), INTENT(IN), OPTIONAL :: PDRAIN
REAL, DIMENSION(:), INTENT(IN), OPTIONAL :: PRUNOFF
REAL, DIMENSION(:), INTENT(IN), OPTIONAL :: PEFLOOD
REAL, DIMENSION(:), INTENT(IN), OPTIONAL :: PPFLOOD
REAL, DIMENSION(:), INTENT(IN), OPTIONAL :: PIFLOOD
!
REAL, INTENT(IN), OPTIONAL               :: PTSTEP
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!*      declarations of local variables
!
!*      procedure
!
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:PUT_COUPLING_VAR_ISBA_N',0,ZHOOK_HANDLE)
IF(PRESENT(PDRAIN   )) XCPL_DRAIN    = PDRAIN    
IF(PRESENT(PRUNOFF  )) XCPL_RUNOFF   = PRUNOFF   
IF(PRESENT(PFFLOOD  )) XFFLOOD       = PFFLOOD
IF(PRESENT(PPIFLOOD )) XPIFLOOD      = PPIFLOOD
IF(PRESENT(PEFLOOD  )) XCPL_EFLOOD   = PEFLOOD 
IF(PRESENT(PPFLOOD  )) XCPL_PFLOOD   = PPFLOOD   
IF(PRESENT(PIFLOOD  )) XCPL_IFLOOD   = PIFLOOD   
!
IF(PRESENT(PTSTEP  )) XTSTEP_COUPLING = PTSTEP
IF (LHOOK) CALL DR_HOOK('MODE_COUPLING_VAR_ISBA_TRIP:PUT_COUPLING_VAR_ISBA_N',1,ZHOOK_HANDLE)
!
END SUBROUTINE PUT_COUPLING_VAR_ISBA_n
!
!-------------------------------------------------------------------------------
!
END MODULE MODE_COUPLING_VAR_ISBA_TRIP      
