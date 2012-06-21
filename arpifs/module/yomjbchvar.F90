MODULE YOMJBCHVAR

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    Coefficients of the change of variable for the 
!     background constraint Jb. Calculated in sujbchvar.F90

!     Humidity change of variable:
!     RQT(NFLEVG)       : BALANCE COEFFICIENT BETWEEN Q AND T
!     RHMIN(NFLEVG)     : MINIMUM RELATIVE HUMIDITY
!     RHSTD(NFLEVG,0:N) : NORMALIZATION STANDARD DEVIATION COEFFICIENTS
!                         FOR RH
!     O3MIN(NFLEVG)     : MINIMUM RELATIVE HUMIDITY
!     RHSTD(NFLEVG,0:M) : NORMALIZATION STANDARD DEVIATION COEFFICIENTS
!                         FOR O3

REAL(KIND=JPRB),ALLOCATABLE:: RQT(:)
REAL(KIND=JPRB),ALLOCATABLE:: RHMIN(:)
REAL(KIND=JPRB),ALLOCATABLE:: RHSTD(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: O3MIN(:)
REAL(KIND=JPRB),ALLOCATABLE:: O3STD(:,:)

!     ------------------------------------------------------------------
END MODULE YOMJBCHVAR
