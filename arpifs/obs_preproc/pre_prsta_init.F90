SUBROUTINE PRE_PRSTA_INIT

!**** *PRE_PRSTA*  -  Initialise arrays in which pre_presta will collect and 
!                     print ifs observation screening statistics

!     Modifications.
!     --------------
!        A.Geer        10-Mar-2011 Separate function, split from pre_prsta.F90 
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  
USE YOMSCREE , ONLY :    NRDBRR   ,NRDBRD   ,&
 & NREVTOT  ,NDEVTOT  ,NDOBVA   ,NDEPEX   ,&
 & NDEPNE     

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('PRE_PRSTA_INIT',0,ZHOOK_HANDLE)

!* INITIALIZE THE GLOBAL ARRAYS

NRDBRR (:,:) = 0
NREVTOT(:,:) = 0
NRDBRD (:,:) = 0
NDEVTOT(:,:) = 0
NDOBVA (:,:) = 0
NDEPNE (:,:) = 0
NDEPEX (:,:) = 0

IF (LHOOK) CALL DR_HOOK('PRE_PRSTA_INIT',1,ZHOOK_HANDLE)
END SUBROUTINE PRE_PRSTA_INIT
