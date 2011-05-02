!     ##################
      MODULE MODD_AGRI_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##################
!
!!****  *MODD_AGRI_n - declaration of SEEDING date for summer crops 
!!      
!!    PURPOSE
!!    -------
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!	P. LE MOIGNE   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       06/2006
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
IMPLICIT NONE
!
!-------------------------------------------------------------------------------
TYPE AGRI_t
!                                          
INTEGER, POINTER, DIMENSION (:,:)   :: NIRRINUM       
                                        ! Stage for Irrigation (4 stages)
!
LOGICAL, POINTER,DIMENSION(:,:)     :: LIRRIGATE 
                                        ! True if irrigation performed
!
LOGICAL, POINTER,DIMENSION(:,:)     :: LIRRIDAY 
                                        ! True if irrigation occurs during present day
!                                          
REAL, POINTER, DIMENSION(:,:)       :: XTHRESHOLDSPT 
                                        ! Spatialized threshold

END TYPE AGRI_t
!-------------------------------------------------------------------------------

TYPE(AGRI_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: AGRI_MODEL

INTEGER, POINTER, DIMENSION (:,:)   :: NIRRINUM=>NULL()
LOGICAL, POINTER, DIMENSION (:,:)   :: LIRRIGATE=>NULL()
LOGICAL, POINTER, DIMENSION (:,:)   :: LIRRIDAY=>NULL()
REAL, POINTER, DIMENSION (:,:)   :: XTHRESHOLDSPT=>NULL()

CONTAINS

SUBROUTINE AGRI_GOTO_MODEL(KFROM,KTO)                                        
!
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_AGRI_N:AGRI_GOTO_MODEL',0,ZHOOK_HANDLE)
AGRI_MODEL(KFROM)%NIRRINUM=>NIRRINUM
AGRI_MODEL(KFROM)%LIRRIGATE=>LIRRIGATE
AGRI_MODEL(KFROM)%LIRRIDAY=>LIRRIDAY
AGRI_MODEL(KFROM)%XTHRESHOLDSPT=>XTHRESHOLDSPT
!
! Current model is set to model KTO
NIRRINUM=>AGRI_MODEL(KTO)%NIRRINUM          
LIRRIGATE=>AGRI_MODEL(KTO)%LIRRIGATE          
LIRRIDAY=>AGRI_MODEL(KTO)%LIRRIDAY          
XTHRESHOLDSPT=>AGRI_MODEL(KTO)%XTHRESHOLDSPT          
                                        
IF (LHOOK) CALL DR_HOOK('MODD_AGRI_N:AGRI_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE AGRI_GOTO_MODEL
!-------------------------------------------------------------------------------
!
END MODULE MODD_AGRI_n
