MODULE YOMFPEZO



#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------


!*    variables related to postprocessing on ezone of output geometry

! NFPEL    : number of gridpoints  in local ezone
! NFPEX    : maximum number of gridpoints  in local ezone
! NFPEG    : number of gridpoints  in global ezone
! NFPSTAE  : start indexes of local extension zones within global extension zone
! NSTREFP  : number of processors for the DM computations of pp. ext. zone
! NFPEBLKS : number of blocks in local extension zone buffer
! NFPROMEL : max; lenght of a block in local extension zone buffer
! NSTAEFPB : start adresses of blocs in local extension zone buffer
! NLENEFPBL: lenght of local extension zone buffer
! EFPGM    : map-factor over local/global extension zone  
! EFPNORX  : compass (first component)  over local/global extension zone
! EFPNORY  : compass (second component)  over local/global extension zon
! EFPBUF   : ezone buffer of climatology (local)

! NSTAFPAUX: starting addresses of packets in fullpos auxilliary buffer
! NLENAUXFPBL: length of fullpos aux. buffer
! GFPAUXBUF: fullpos aux buffer 
! EZOBUF   : main ezone buffer
! EZOBUFAUX: auxilliary ezone buffer

! NSTAEDFPB : start adresses of blocs in local Ezone buffer of dynamical fields
! NSTAEPFPB : start adresses of blocs in local Ezone buffer of physical fields
! NLENEDFPBL: buffer lenght of Ezone dynamical fields
! NLENEPFPBL: buffer lenght of Ezone physical fields

! LMLEZO   : multitasking switch for ext zone computations

INTEGER_M :: NFPEL
INTEGER_M :: NFPEX
INTEGER_M :: NFPEG
INTEGER_M :: NSTREFP
INTEGER_M :: NFPEBLKS
INTEGER_M :: NFPROMEL
INTEGER_M :: NLENEFPBL
INTEGER_M :: NLENAUXFPBL
INTEGER_M :: NLENEDFPBL
INTEGER_M :: NLENEPFPBL
LOGICAL LMLEZO

INTEGER_M, ALLOCATABLE:: NFPSTAE(:)
INTEGER_M, ALLOCATABLE:: NSTAFPAUX(:)
INTEGER_M, ALLOCATABLE:: NSTAEFPB(:)
INTEGER_M, ALLOCATABLE:: NSTAEDFPB(:)
INTEGER_M, ALLOCATABLE:: NSTAEPFPB(:)
REAL_B, ALLOCATABLE:: EFPGM(:)
REAL_B, ALLOCATABLE:: EFPNORX(:)
REAL_B, ALLOCATABLE:: EFPNORY(:)
REAL_B, ALLOCATABLE:: EFPBUF(:)
REAL_B, ALLOCATABLE:: GFPAUXBUF(:)
REAL_B, ALLOCATABLE:: EZOBUF(:)
REAL_B, ALLOCATABLE:: EZOBUFAUX(:)
!     ------------------------------------------------------------------
END MODULE YOMFPEZO
