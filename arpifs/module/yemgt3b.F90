MODULE YEMGT3B

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

! ------------------------------------------------------
!   GMVCPL, GMVSCPL, GFLCPL replace GT3BUF. They are built like 
!             GMV with dimension YT0%NDIM, 
!             GMVS with dimension YT0%NDIMS,
!             GFL with dimension NDIMCPL  
!   NEDLST   : Nb. of points in E+I area (local var.) 
!   NLATGPP,NLONGPP: global lat,lon indx of a jproma,jgpblks point in gp-space 
!   EALFAGT3,GMGT3 : ALFA and GM array of coupling points
! *****************************************************************************

INTEGER(KIND=JPIM),ALLOCATABLE:: NLATGPP(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NLONGPP(:,:)

INTEGER(KIND=JPIM) :: NEDLST

REAL(KIND=JPRB),ALLOCATABLE:: GMVCPL(:,:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: GMVSCPL(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: GFLCPL(:,:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: EALFAGT3(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: GMGT3(:)

!  ------------------------------------------------------------
END MODULE YEMGT3B

