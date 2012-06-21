      MODULE YOMSC2O

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

! NLOCKO.    : MULTITASKING LOCK FOR COBSLAGAD AND COBSLAG
! NSC2EVO.   : EVENT FOR EACH ROW INDICATING OBSERVATION NON-LAGGED
!                                                       PART COMPLETE

      INTEGER,ALLOCATABLE:: NSC2EVOU(:) 
      INTEGER,ALLOCATABLE:: NSC2EVOV(:) 
      INTEGER,ALLOCATABLE:: NSC2EVOT(:) 
      INTEGER,ALLOCATABLE:: NSC2EVOQ(:) 
      INTEGER,ALLOCATABLE:: NSC2EVOS(:) 

      INTEGER NLOCKOU 
      INTEGER NLOCKOV 
      INTEGER NLOCKOT 
      INTEGER NLOCKOQ 
      INTEGER NLOCKOS 


!     ------------------------------------------------------------------
      END MODULE YOMSC2O
