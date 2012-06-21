      MODULE YOMCOSJO1

      IMPLICIT NONE
      SAVE

!*
!     YOMCOSJO1 - JO TABLES

!     D. VASILJEVIC    90/02/21  ECMWF

! FJO(2,NMXOTP  ,NMXSOBT ,NMXVAR  ,NMXAREA )
! FJOS(NMXSET)

      REAL,ALLOCATABLE:: FJO(:,:,:,:,:) 
      REAL,ALLOCATABLE:: FJOS(:) 



!     ------------------------------------------------------------------
      END MODULE YOMCOSJO1
