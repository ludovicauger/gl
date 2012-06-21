MODULE YOMANEB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for gridpoint workfile for analysis and new forecast errors

! NLENANEB              : length of buffer
! ANEBUF(NLENANEB)      : buffer
! NSTAANEB(NDGSA:NDGEN) : start adresses for packets within buffer
! NANEBU                : locates u errors in buffer
! NANEBV                : locates v errors in buffer
! NANEBZ                : locates geopotential errors in buffer
! NANEBQ                : locates Q errors in buffer
! NANEBT                : locates T errors in buffer
! NANEBVO               : locates vorticity errors in buffer
! NANEBRAD              : locates TOVS radiance errors in buffer
! NANEBTCW              : locates Total Column Water errors in buffer
! NANEBRH2              : locates 2M Relative Humidity errors in buffer
! NANEBU10              : locates 10M u-component errors in buffer
! NANEBV10              : locates 10M v-component errors in buffer
! NANEBT2               : locates 2M temperature errors in buffer
! NANEBO3               : locates ozone errors in buffer
! NANEBTO3              : locates total column ozone errors in buffer
! NANEBSP               : locates surface pressure errors in buffer
! NANEVARS              : number of analysis error variables
! NANERADS              : number of analysis error radiances
! NANERADL              : list of analysis error radiances channels

INTEGER_M :: NLENANEB
INTEGER_M :: NANEBU
INTEGER_M :: NANEBV
INTEGER_M :: NANEBZ
INTEGER_M :: NANEBQ
INTEGER_M :: NANEBT
INTEGER_M :: NANEBVO
INTEGER_M :: NANEBRAD
INTEGER_M :: NANEBTCW
INTEGER_M :: NANEBRH2
INTEGER_M :: NANEBU10
INTEGER_M :: NANEBV10
INTEGER_M :: NANEBT2
INTEGER_M :: NANEBO3
INTEGER_M :: NANEBTO3
INTEGER_M :: NANEBSP
INTEGER_M :: NANEVARS
INTEGER_M :: NANERADS

REAL_B,ALLOCATABLE:: ANEBUF(:)
INTEGER_M,ALLOCATABLE:: NSTAANEB(:)
INTEGER_M,ALLOCATABLE:: NANERADL(:)

!     ------------------------------------------------------------------
END MODULE YOMANEB
