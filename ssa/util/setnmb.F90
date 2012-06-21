SUBROUTINE SETNMB

#include "tsmbkind.h"

USE NMBRING
USE COMANA   , ONLY : LSSTFL


IMPLICIT NONE


!**** SUBROUTINE SETNMB - VARIABLE CODE NUMBERS

!        D. VASILJEVIC    ECMWF    17/10/1984

!     PURPOSE
!     -------

!        SET VARIABLE CODE NUMBERS

!**   INTERFACE
!     ---------

!        SETNMB IS CALLED BY SUBROUTINE INIOB

!     METHOD
!     ------

!        FORM DIFFERENT SORT OF VARIABLE NUMBERING.  COMMON/NMBRING/
!     KEEPS VARIABLE NUMBERING DEFINITIONS. CHARACTER DESCRIPTIONS OF
!     THE REPORT AND DATA EVENTS DEFINED BY NRESON ARE STORED IN
!     COMMON/CHEVFL/, AS ARE DESCRIPTIONS OF THE REPORT AND DATA FLAGS,
!     THE UPPER AIR LEVEL FLAGS AND THE SYNOP LEVEL CODES.

!**    HISTORY
!      -------

!     SS951130 - Fortran-90 version for snow analysis
!     PU920609 - USE TEMPERATURE DATA
!     PU920609 - NOT TO EXTRACT AND USE WW AND CLOUDS FROM SYNOPS
!     AE891113 - SET EVENT FOR ASYMMETRRIC SATOB WIND CHECK
!     DV890606 - SURFACE ANALYSIS AND NEW DATA STRUCTURES
!     ZZ890131 - INTRODUCTION OF 25'TH DATUM EVENT
!     DV87A616 - DIAGNOSTIC CHANGES
!     DV87A203 - COF AND PA FORMAT REDEFINITION AND PROGRAMMING
!                DOCUMENTATION ENHANCING AND GENERAL IMPROVEMENT
!-----------------------------------------------------------------------



!*       1.       NUMBERING CONSTANTS
!                 -------------------


!*          1.1   VARIABLES' EXTRACTION NUMBERING

! === END OF INTERFACE BLOCK ===
NVAR = (/  1,  2,  3,  4,  5,  6 , 7,  8 ,  9, 10, 11, 12, 13/)

!*          1.2   VARIABLES' INVENTORY TABLE

NDZEX = (/  0,  0,  0,  0,  0,  0,  1,  0/)
NZEX = (/  1,  1,  0,  1,  1,  1,  0,  1/)
NUEX = (/  1,  1,  1,  1,  1,  1,  0,  0/)
NVEX = (/  1,  1,  1,  1,  1,  1,  0,  0/)
NTDEX = (/  0,  0,  0,  0,  1,  0,  0,  0/)
NTEX  = (/  0,  1,  1,  0,  1,  0,  1,  0/)
NQEX  = (/  0,  0,  0,  0,  0,  0,  1,  0/)
NPRLEX= (/  0,  0,  0,  0,  0,  0,  1,  0/)
NT2EX = (/  1,  0,  0,  1,  1,  0,  0,  0/)
NTD2EX= (/  1,  0,  0,  0,  0,  0,  0,  0/)
NSTEX = (/  0,  0,  1,  0,  0,  0,  0,  0/)
NPTEX = (/  1,  0,  0,  0,  0,  0,  0,  0/)

!*          1.2.1 VARIABLE'S EXTRACTION INVENTORY TABLE (SYNOP
!                 ADDITIONAL GROUPS)

NWWEX = (/  0,  0,  0/)
NGCLEX= (/  0,  0,  0,  0,  0,  0/)
NACLEX= (/  0,  0,  0/)
NGRNEX= (/  1,  0,  0/)
NSPPEX= (/  0,  0/)
NICEEX= (/  0,  0,  0/)
NRAINE= (/  1,  1,  0/)
NSHIPE= (/  1,  1/)
NWAVEE= (/  0,  0,  0/)

!*          1.3   VARIABLES' OUTPUT INVENTORY TABLE

NDZOT = (/  0,  0,  0,  0,  0,  0,  1,  0/)
NZOT  = (/  1,  1,  0,  1,  1,  1,  0,  1/)
NUOT  = (/  1,  1,  1,  1,  1,  1,  0,  0/)
NVOT  = (/  1,  1,  1,  1,  1,  1,  0,  0/)
NTDOT = (/  0,  0,  0,  0,  1,  0,  0,  0/)
NTOT  = (/  0,  1,  0,  0,  1,  0,  0,  0/)
NQOT  = (/  0,  0,  0,  0,  0,  0,  1,  0/)
NRHOT = (/  1,  0,  0,  0,  1,  0,  0,  0/)
NT2OT = (/  1,  0,  0,  1,  1,  0,  0,  0/)
NTD2OT= (/  1,  0,  0,  0,  0,  0,  0,  0/)
NSTOT = (/  0,  0,  1,  0,  0,  0,  0,  0/)
NPTOT = (/  0,  0,  0,  0,  0,  0,  0,  0/)

!*          1.3.1 VARIABLES' OUTPUT INVENTORY TABLE (SYNOP
!                 ADDITIONAL GROUPS)

NCLOUT= 0
NWWOT = (/  0,  0,  0/)
NGCLOT= (/  0,  0,  0,  0,  0,  0/)
NACLOT= (/  0,  0,  0/)
NGRNOT= (/  1,  0,  0/)
NSPPOT= (/  0,  0/)
NICEOT= (/  0,  0,  0/)
NRAINO= (/  1,  1,  0/)
NSHIPO= (/  0,  0/)
NWAVEO= (/  0,  0,  0/)

!*          1.4   OUTPUT VARIABLES' NUMBERING

NVNUMB= (/   3,   4,   1,  57,  29,   9,  58,   2,  59,  39 &
     &,         40,  11,  30,  60,  61,  62,  63,  64,  65,  66 &
     &,         67,  68,  69,  70,  71,  72,  73,  74,  75,  76 &
     &,         77,  78,  79,  80,  81,  82,  83,  84,  85,  86 &
     &,         87,  88,  89,  90,  91,  92                    /)

!*          1.4   PRESET OBSERVATION NUMBER TO 0 (COUNTER)

NOBNUM= 0

!*          1.5   VARIABLES' NUMBERING FOR OBS. AND PERS. ERROR EXTRACT.


NVRPOE= (/    1,    2,    3,    4,    5/)

!*          1.6   "EVENTS" NUMBERING

NORESN = 25
NODREV = 13
NODDEV = 25
NRESON= (/    1,    2,    3,    4,    5,    6,    7,    8,    9 &
     &,          10,   11,   12,   13,   14,   15,   16,   17,   18 &
     &,          19,   20,   21,   22,   23,   24,   25 /)

!*          1.7   FIRST GUESS VARIABLE POINTER (ERROR POINTER IS +1)

NVRSEC= (/     1,        2,        3,       3,       4,       4/)

!*          1.8   MASS AND WIND OUTPUT VARIABLES FO BE USED IN ANALYSIS

NMWVNM= (/     3,        4,        1,       57,       2,     39/)
NOMWVS=6

IF (LSSTFL) THEN
  NSTEX(3) = 0
ENDIF

END SUBROUTINE SETNMB
