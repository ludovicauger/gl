MODULE YOMOBA

#include "tsmbkind.h"

USE PARDIMO


IMPLICIT NONE

SAVE

!-----------------------------------------------------------------------
! CD YOMOBA : Observations arrays definition
! ---------   
! authors : Ph. CAILLE                   10/04/90
!           D. VASILJEVIC                20/04/90
!           Ph. CAILLE                   20/04/90
!           J. PAILLEUX                  22/04/90
!           J. PAILLEUX & D. VASILJEVIC  15/06/90
!           Ph. CAILLE                   01/04/96
!-----------------------------------------------------------------------
! ROBSAR : observations array
! ROBDD1 : real first data description record array
! ROBDD2 : real second data description record array
! MOBDD1 : integer first data description record array
! MOBDD2 : integer second data description record array
! COBDD1 : character first data description record array
! COBDD2 : character second data description record array
! MCMRLS : record length array ( for latitude rows ) 
! MOBPNT : pseudo-address of observations in robsar
! MPROTP : first obs. pseudo-obs. number in ROBSAR array for each obs. type
! MNBOTP : number of  observations in ROBSAR  for each observation type
! MUTILW : number of uses in CANARI for each observed parameter
! MAPOMM : for each obs., position number in ROBSAR depending on its category
!          (TOVS or non-TOVS)

! nota bene : pseudo-XXXXX = XXXXX - 1
!-----------------------------------------------------------------------
INTEGER_M, PARAMETER :: JPDDRCH=1024
REAL_B,ALLOCATABLE:: ROBSAR(:)
REAL_B,ALLOCATABLE:: ROBDD1(:,:)
REAL_B,ALLOCATABLE:: ROBDD2(:,:)

INTEGER_M,ALLOCATABLE:: MOBDD1(:,:)
INTEGER_M,ALLOCATABLE:: MOBDD2(:,:)

CHARACTER(LEN=JPDDRCH),ALLOCATABLE:: COBDD1(:)
CHARACTER(LEN=JPDDRCH),ALLOCATABLE:: COBDD2(:)

INTEGER_M,ALLOCATABLE:: MCMRLS(:)
INTEGER_M,ALLOCATABLE:: MOBPNT(:)
INTEGER_M,ALLOCATABLE:: MAPOMM(:)
INTEGER_M,ALLOCATABLE:: MUTILW(:)
INTEGER_M :: MPROTP(JPNOTP)
INTEGER_M :: MNBOTP(JPNOTP)


!-----------------------------------------------------------------------
END MODULE YOMOBA
