MODULE YOMGC


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    Grid point boundaries

! RCORI      : Coriolis parameter "f = 2 Omega sin(theta)".
! RCORIC     : 2 Omega cos(theta).
! GEMU       : sine of geographic latitude "sin(theta)".
! GSQM2      : cosine of geographic latitude "cos(theta)".
! GELAM      : geographic longitude "lambda".
! GELAT      : geographic latitude "theta".
! GECLO      : cosine of geographic longitude "cos(lambda)".
! GESLO      : sine of geographic longitude "sin(lambda)".
! GM         : mapping factor "M".
! GOMVRL     : zonal component of vector "2 vec(Omega) wedge a vec(k)".
! GOMVRM     : meridian component of vector "2 vec(Omega) wedge a vec(k)".
! GNORDL     : zonal component "gnordl" of unit vector directed towards
!              the geographic Northern pole.
! GNORDM     : meridian component "gnordm" of unit vector directed towards
!              the geographic Northern pole.
! GNORDLCL   : zonal component of vector "rssavnabla gnordl".
! GNORDMCL   : zonal component of vector "rssavnabla gnordm".
! GNORDMCM   : meridian component of vector "rssavnabla gnordm".
! OROG       : grid-point surface orography "Phi_s".
! OROGL      : zonal component of "vnabla' Phi_s".
! OROGM      : zonal component of "vnabla' Phi_s".
! OROGLL,OROGMM,OROGLM: second-order reduced derivatives of surface orography. 
! GAW        : Gaussian weight.
! NGPLAT     : DM-global number of the Gaussian grid latitude.
! NUNIQUEGP  : pointer array (see computation in sugem2.F90).

REAL_B,ALLOCATABLE:: RCORI(:)
REAL_B,ALLOCATABLE:: RCORIC(:)
REAL_B,ALLOCATABLE:: GEMU(:)
REAL_B,ALLOCATABLE:: GSQM2(:)
REAL_B,ALLOCATABLE:: GELAM(:)
REAL_B,ALLOCATABLE:: GELAT(:)
REAL_B,ALLOCATABLE:: GECLO(:)
REAL_B,ALLOCATABLE:: GESLO(:)
REAL_B,ALLOCATABLE:: GM(:)
REAL_B,ALLOCATABLE:: GOMVRL(:)
REAL_B,ALLOCATABLE:: GOMVRM(:)
REAL_B,ALLOCATABLE:: GNORDL(:)
REAL_B,ALLOCATABLE:: GNORDM(:)
REAL_B,ALLOCATABLE:: GNORDLCL(:)
REAL_B,ALLOCATABLE:: GNORDMCL(:)
REAL_B,ALLOCATABLE:: GNORDMCM(:)
REAL_B,ALLOCATABLE:: OROG(:)
REAL_B,ALLOCATABLE:: OROGL(:)
REAL_B,ALLOCATABLE:: OROGM(:)
REAL_B,ALLOCATABLE:: OROGLL(:)
REAL_B,ALLOCATABLE:: OROGMM(:)
REAL_B,ALLOCATABLE:: OROGLM(:)
REAL_B,ALLOCATABLE:: GAW(:)
INTEGER_M,ALLOCATABLE:: NGPLAT(:)
INTEGER_M,ALLOCATABLE:: NUNIQUEGP(:)

! -    containing pointers

! GCS        : ???

REAL_B :: GCS

!      ----------------------------------------------------------------
END MODULE YOMGC
