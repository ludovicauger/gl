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

!   NBZONLW,NBZONLE (JGL,MYSETB) = Number of x points in a row of I
!   NELOENG ((JGL,MYSETB)        = Number of points in a row of E

!   SP3UBC : spectral boundary fields of geopotential on top of the atmosphere
!   NSP3UBC: number of fields stored in SP3UBC
! *****************************************************************************


INTEGER_M,ALLOCATABLE:: NBZONLW(:)
INTEGER_M,ALLOCATABLE:: NBZONLE(:)
INTEGER_M,ALLOCATABLE:: NELOEN(:)
INTEGER_M,ALLOCATABLE:: NBZONC(:)

!*   Buffer for Lateral boundary field arrays.

INTEGER_M :: NLENGT3B
INTEGER_M :: NEDLST

REAL_B,ALLOCATABLE:: GT3BUF(:)
REAL_B,ALLOCATABLE:: GT3GRD(:)

INTEGER_M :: NSP3UBC
REAL_B, ALLOCATABLE :: SP3UBC(:,:,:)

!  ------------------------------------------------------------
END MODULE YEMGT3B
