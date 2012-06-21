MODULE YOMOBA

#include "tsmbkind.h"

USE PARDIMO

IMPLICIT NONE

SAVE

!-----------------------------------------------------------------------
! CD YOMOBA : Observations arrays definition
! ---------   
!-----------------------------------------------------------------------
! ROBSAR : observations array
! ROBDD1 : real first data description record array
! ROBDD2 : real second data description record array
! MOBDD1 : integer first data description record array
! MOBDD2 : integer second data description record array
! COBDD1 : character first data description record array
! COBDD2 : character second data description record array
! MNBOTP : number of  observations in ROBSAR  for each observation type
! MUTILW : number of uses in CANARI for each observed parameter

! nota bene : pseudo-XXXXX = XXXXX - 1
!-----------------------------------------------------------------------
INTEGER_M, PARAMETER :: JPDDRCH=1024
REAL_B,ALLOCATABLE:: ROBSAR(:)
REAL_B,ALLOCATABLE:: ROBDD1(:)
REAL_B,ALLOCATABLE:: ROBDD2(:)

INTEGER_M,ALLOCATABLE:: MOBDD1(:)
INTEGER_M,ALLOCATABLE:: MOBDD2(:)

CHARACTER(LEN=JPDDRCH) :: COBDD1
CHARACTER(LEN=JPDDRCH) :: COBDD2

INTEGER_M,ALLOCATABLE:: MUTILW(:)
INTEGER_M :: MNBOTP(JPNOTP)

!-----------------------------------------------------------------------
END MODULE YOMOBA
