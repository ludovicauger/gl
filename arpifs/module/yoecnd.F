      MODULE YOECND

      IMPLICIT NONE
      SAVE

!     -----------------------------------------------------------------
      REAL,ALLOCATABLE:: CEVAPCU(:) 

      REAL REPFLM 
      REAL REPFLS 
      REAL REPQMI 


!     -----------------------------------------------------------------
!*    CONTROL PARAMETERS FOR MOIST PROCESSES

! CEVAPCU(NFLEV):
! REPFLM :  Minimum flux to avoid zero division in ice proportion
!           computations
! REPFLS :  Square-root of previous flux
! REPQMI :  Minimum specific humidity (security within QNEGAT)
!     -----------------------------------------------------------------
      END MODULE YOECND
