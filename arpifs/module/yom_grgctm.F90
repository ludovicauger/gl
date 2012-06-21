MODULE YOM_GRGCTM
!-------------------------------------------------------------------------
! Contains the CTM fields of the CTM tendency information
! to be recievd from  

! YLOSSRCHEM(:,:,;)  Loss rate deposition in (s-1)
! YPROCHEM(:,:,;)    Production  Chemistry in (kg/kg/s-1)
! YPROEMI(:,:,;)     Production  Emission and Deposition in (kg/kg/s-1)
! YLOSSRDEP(:,:,;)   Loss rate deposition in (s-1)
! YCONCTMGRG(:,:,;)  CTM concentration

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

REAL(KIND=JPRB), ALLOCATABLE ::  QLOSSRGRG(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE ::  QPROGRG(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE ::  QPROEMI(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE ::  QLOSSRDEP(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE ::  QCONCTMGRG(:,:,:,:)

!------------------------------------------------------------------
END MODULE YOM_GRGCTM
