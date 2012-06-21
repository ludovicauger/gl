MODULE YEMGT3B


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

! ------------------------------------------------------
!   GT3BUF (NLENGT3B) : Buffer for lateral boundary fields.
!         it is just a local buffer          
!   GT3GRD (NLENGT3B) : Buffer for gradients of lateral boundary fields.
!   NLENGT3B : Length of the  buffer for lateral boundary fields.
!   NEDLST   : Nb. of points in E+I area (local var.) 
!   NLATGPP,NLONGPP: global lat,lon indx of a jproma,jgpblks point in gp-space 
!   NLATGT3,NLONGT3: global lat,lon index of coupling points
!   EALFAGT3,GMGT3 : ALFA and GM array of coupling points
!   SP3UBC : spectral boundary fields of geopotential on top of the atmosphere
!   NSP3UBC: number of fields stored in SP3UBC
! *****************************************************************************


INTEGER_M,ALLOCATABLE:: NLATGPP(:,:)
INTEGER_M,ALLOCATABLE:: NLONGPP(:,:)
INTEGER_M,ALLOCATABLE:: NLATGT3(:)
INTEGER_M,ALLOCATABLE:: NLONGT3(:)
!*   Buffer for Lateral boundary field arrays.

INTEGER_M :: NLENGT3B
INTEGER_M :: NEDLST

REAL_B,ALLOCATABLE:: GT3BUF(:)
REAL_B,ALLOCATABLE:: GT3GRD(:)
REAL_B,ALLOCATABLE:: EALFAGT3(:,:)
REAL_B,ALLOCATABLE:: GMGT3(:)
INTEGER_M :: NSP3UBC
REAL_B, ALLOCATABLE :: SP3UBC(:,:,:)

!  ------------------------------------------------------------
END MODULE YEMGT3B

