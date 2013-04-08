!
! Copyright 2011 ECMWF
! 
! This software was developed at ECMWF for evaluation
! and may be used for academic and research purposes only.
! The software is provided as is without any warranty.
! 
! This software can be used, copied and modified but not
! redistributed or sold. This notice must be reproduced
! on each copy made.
!

!> Handle geometry for the IFS model

MODULE GEOMETRY_MOD

USE PARKIND1, ONLY : JPIM, JPRB

IMPLICIT NONE

SAVE

PRIVATE

PUBLIC :: GEOMETRY, GEO_SET, GEO_SAVE, GEO_SETUP, GEO_CLONE, GEO_DELETE

! ------------------------------------------------------------------------------

TYPE :: GEOMETRY
  PRIVATE
  INTEGER(KIND=JPIM) :: RESOL
!yomcver  Variables related to vertical discretisation in finite elements
!yomdim   Dimensions of model working arrays
!yomgc    Grid point boundaries
!yomgem   NGPTOT, transformed sphere, vertical coordinates
!yomlap   Constants related to the Laplace space
!yomleg   Description of Legendre polynomials
!yommp    Variables describing distributed memory parallelization

END TYPE GEOMETRY

! ------------------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------------------

SUBROUTINE GEO_SET(SELF)
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN) :: SELF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GEOMETRY_MOD:GEO_SET',0,ZHOOK_HANDLE)

! Doing nothing for now

IF (LHOOK) CALL DR_HOOK('GEOMETRY_MOD:GEO_SET',1,ZHOOK_HANDLE)

END SUBROUTINE GEO_SET

! ------------------------------------------------------------------------------

SUBROUTINE GEO_SAVE(SELF)
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
IMPLICIT NONE
TYPE(GEOMETRY), INTENT(INOUT) :: SELF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GEOMETRY_MOD:GEO_SAVE',0,ZHOOK_HANDLE)

! Doing nothing for now

IF (LHOOK) CALL DR_HOOK('GEOMETRY_MOD:GEO_SAVE',1,ZHOOK_HANDLE)

END SUBROUTINE GEO_SAVE

! ------------------------------------------------------------------------------

SUBROUTINE GEO_SETUP(SELF)

USE YOMLUN,       ONLY : NULOUT
USE YOMCT0,       ONLY : NCONF !, LOBS
USE YOMDIM,       ONLY : NSMAX, NDGLG, NDLON, NDGSAG, NDGENG, NDGSAH, NDGENH,&
 & NDGUXL, NDLUNG, NDLUXG, NDGUNG, NDGUXG,&
 & NDGSAL, NDGENL, NDSUR1, NDLSUR, NDGSUR, NSPEC2
USE YOMLEG,       ONLY : YRCSGLEG
USE YOMGEM,       ONLY : NLOENG, NGPTOT
USE YOMGRIB,      ONLY : NGRBZ
USE YOMOPH,       ONLY : CFNGSH
USE IOSTREAM_MIX, ONLY : INI_IOSTREAM, SETUP_IOSTREAM, SETUP_IOREQUEST, IO_GET, &
 & CLOSE_IOSTREAM, TYPE_IOSTREAM, TYPE_IOREQUEST, CLOSE_IOREQUEST
USE YOMMP0,       ONLY : LSPLIT
USE YOMMP,        ONLY : MY_REGION_NS, MY_REGION_EW, NFRSTLOFF ,&
 & NPTRFLOFF,MYFRSTACTLAT,MYLSTACTLAT,NSTA,NONL ,&
 & NPTRFRSTLAT,NFRSTLAT,NLSTLAT
USE EINT_MOD,     ONLY : YROB
USE YOMHOOK,      ONLY : LHOOK, DR_HOOK
USE INTDYN_MOD, ONLY : SUINTDYN

!J hack- -------
  use yomcst_ifsaux, only : XRPI, XRA
  use yomcst,        only : RPI, RA

IMPLICIT NONE
TYPE(GEOMETRY), INTENT(INOUT) :: SELF

CHARACTER (LEN=35) ::  CLINE = '----------------------------------'
INTEGER(KIND=JPIM) :: IGRIB2D(1)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPA2(:,:)
TYPE(TYPE_IOSTREAM) :: YL_IOSTREAM
TYPE(TYPE_IOREQUEST) :: YL_IOREQUEST
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "setup_trans.h"
END INTERFACE
#include "sugem1a.intfb.h"
#include "sugem_naml.intfb.h"
#include "sudim2.intfb.h"
#include "suafn.intfb.h"
#include "suphy.intfb.h"
#include "sump.intfb.h"
#include "sulap.intfb.h"
#include "susc2b.intfb.h"
#include "suallo.intfb.h"
#include "sugem1b.intfb.h"
#include "sudim1.intfb.h"
#include "sudyn.intfb.h"
#include "slcset.intfb.h"
#include "sulega.intfb.h"
#include "sugfl.intfb.h"
#include "sugem2.intfb.h"
#include "suvert.intfb.h"
#include "suorog.intfb.h"
#include "susta.intfb.h"
#include "suvv1.intfb.h"

IF (LHOOK) CALL DR_HOOK('GEOMETRY_MOD:GEO_SETUP',0,ZHOOK_HANDLE)

CALL GEO_SET(SELF)

! Only one resolution for now
SELF%RESOL = 1

!*    Initialize dimensions (part 1), from su0yoma:276
WRITE(NULOUT,*) '------ Set up array dimensions(part 1)  ------',CLINE
CALL SUDIM1

!*    Set up unified_treatment grid-point fields, from su0yoma:284
WRITE(NULOUT,*) '---- Set up unified_treatment grid-point fields -',CLINE
CALL SUGFL

!*    Initialize Arpege field names and descriptors, from su0yoma:292
WRITE(NULOUT,*) '--- Set up Arpege file descriptors ',CLINE
CALL SUAFN

!*    Initialize dimensions (part 2), from su0yoma:310
WRITE(NULOUT,*) '------ Set up array dimensions(part 2)  ------',CLINE
CALL SUDIM2

!*    Allocate grid point and spectral arrays, from su0yoma:347
WRITE(NULOUT,*) '------ Set up : array allocations ------',CLINE
CALL SUALLO

!*    Initialize vertical coordinate
WRITE(NULOUT,*) '---- Set up vertical coordinate -------',CLINE
CALL SUVV1

!*    Initialize geometry (very first part), from su0yomb:379
WRITE(NULOUT,*) '---- Set up geometry, part 1a -------',CLINE

!J hack  ----take a punt with this (copied from SU0YOMB)---
CALL SUGEM_NAML()

!J hack  ----take another punt with this before SUGEM1A (as in SU0YOMB)---
WRITE(NULOUT,*) '------ Initialize transform package --',CLINE
CALL SETUP_TRANS(KSMAX=NSMAX,KDGL=NDGLG,KLOEN=NLOENG(1:NDGLG),&
 & LDSPLIT=LSPLIT,&
 & KRESOL=SELF%RESOL)
  
CALL SUGEM1A

!J !*    Initialize transform package, from sutrans<-su0yomb:403
!J WRITE(NULOUT,*) '------ Initialize transform package --',CLINE
!J CALL SETUP_TRANS(KSMAX=NSMAX,KDGL=NDGLG,KLOEN=NLOENG(1:NDGLG),&
!J  & LDSPLIT=LSPLIT,&
!J  & KRESOL=SELF%RESOL)

! Initialize distributed memory partitioning parameters, from su0yomb:415
WRITE(NULOUT,*) '-- Set up distributed mem partition -',CLINE
CALL SUMP

!*    Initialize Legendre polynomials, from su0yomb:417
WRITE(NULOUT,*) '---- Set up Legendre polynomials ----',CLINE
CALL SULEGA

!     Initialize Laplace space constants commons, from su0yomb:494
WRITE(NULOUT,*) '---- Set up Laplace space constants -',CLINE
CALL SULAP


!*    Initialize geometry (first part), from su0yomb:498
WRITE(NULOUT,*) '---- Set up vertical geometry -------',CLINE
!CALL SUVERT
! SM 2012/08/21 -> temp (?) fix
CALL SUVERT(.FALSE.)
WRITE(NULOUT,*) '---- Set up geometry, part 1b -------',CLINE
CALL SUGEM1B
CALL INI_IOSTREAM(PLATIG=YRCSGLEG%RLATIG(1:NDGLG))

!*    Initialize geometry (second part)), from su0yomb:531
WRITE(NULOUT,*) '---- Set up geometry, part 2 --------',CLINE
CALL SUGEM2

!*    Initialize buffers for gridpoint scanning, part 1, from su0yomb:542
!WRITE(NULOUT,*) '---- Set up gridpoint scanning, part A ----',CLINE
!CALL SUSC2A

!*    Initialize some structures used in the adiabatic model or some GP.. routines
!     Must be called before calling SUSTA and any routine calling GPHPRE.
WRITE(NULOUT,*) '---- Set up some structures used in the adiabatic model -------',CLINE
CALL SUINTDYN


!*    Initialize standard atmosphere
WRITE(NULOUT,*) '---- Set up standard atmosphere -----',CLINE
CALL SUSTA

!*    Initialize Dynamics, from su0yomb:569 (necessary for susc2b)
CALL SUDYN(NULOUT)

!J hack ------
   xrpi=rpi
   xra=ra
!  write(0,*) "JJJ GEO_SETUP: xrpi,xra=",xrpi,xra

!*    Initialize Physics, from su0yomb:591
WRITE(NULOUT,*) '---- Set up model physics -----------',CLINE
CALL SUPHY(NULOUT)

!*    Initialize buffers for gridpoint scanning, part2, from su0yomb:624
WRITE(NULOUT,*) '---- Set up gridpoint scanning, part B ----',CLINE
IF (NCONF /= 901) CALL SUSC2B

!*    Read and initialize the orography, inspired by suspec
WRITE(NULOUT,*) '---- Set up orography ----',CLINE
IGRIB2D(1) = NGRBZ
ALLOCATE(ZSPA2(NSPEC2,1))
CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CFNGSH),CDMODE='r',KIOMASTER=1)
CALL SETUP_IOREQUEST(YL_IOREQUEST,'SPECTRAL_FIELDS',LDGRIB=.TRUE.,KGRIB2D=IGRIB2D)
CALL IO_GET(YL_IOSTREAM,YL_IOREQUEST,PR2=ZSPA2)
CALL CLOSE_IOREQUEST(YL_IOREQUEST)
CALL CLOSE_IOSTREAM(YL_IOSTREAM)
WRITE(NULOUT,'(" OROGRAPHY INITIALISED FROM SPECTRAL INPUT")')
CALL SUOROG(ZSPA2(:,1))
DEALLOCATE(ZSPA2)

! YROB SETUP from section 2.2.2  susc2b<-suyomb:624

!YT IF( .FALSE. )THEN
!!IF( LOBS )THEN
!   ideally yrob%nslwide should be computed as a function of nobshor
!   assume nobshor=203 (12 points interp) as this requires the larger halo
  YROB%CVER='OB'
!   NSLWIDE=2 is required for slint and slinttl interpolations
  YROB%NSLWIDE=2
  CALL SLCSET(YROB,MY_REGION_NS,MY_REGION_EW,&
   & NDGLG,NDLON,NDGSAG,NDGENG,NDGSAL,NDGENL,NDGSAH,NDGENH,&
   & NDGUXL,NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
   & NDSUR1,NDLSUR,NDGSUR,NGPTOT,&
   & NPTRFLOFF,NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,&
   & NSTA,NONL,NLOENG,NPTRFRSTLAT,NFRSTLAT,NLSTLAT,&
   & YRCSGLEG%RMU,YRCSGLEG%RSQM2)
!YT ENDIF

CALL GEO_SAVE(SELF)

IF (LHOOK) CALL DR_HOOK('GEOMETRY_MOD:GEO_SETUP',1,ZHOOK_HANDLE)

END SUBROUTINE GEO_SETUP

! ------------------------------------------------------------------------------

SUBROUTINE GEO_CLONE(SELF,OTHER)
USE YOMLUN, ONLY : NULERR
USE YOMHOOK, ONLY : LHOOK, DR_HOOK
IMPLICIT NONE
TYPE(GEOMETRY), INTENT(INOUT) :: SELF
TYPE(GEOMETRY), INTENT(IN)    :: OTHER
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GEOMETRY_MOD:GEO_CLONE',0,ZHOOK_HANDLE)

WRITE(NULERR,*)'WARNING geometry_mod:geo_clone NOT IMPLEMENTED'

IF (LHOOK) CALL DR_HOOK('GEOMETRY_MOD:GEO_CLONE',1,ZHOOK_HANDLE)

END SUBROUTINE GEO_CLONE

! ------------------------------------------------------------------------------

SUBROUTINE GEO_DELETE(SELF)
USE YOMLUN, ONLY : NULERR
USE YOMHOOK, ONLY : LHOOK, DR_HOOK
IMPLICIT NONE
TYPE(GEOMETRY), INTENT(INOUT) :: SELF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GEOMETRY_MOD:GEO_DELETE',0,ZHOOK_HANDLE)

WRITE(NULERR,*)'WARNING geometry_mod:geo_delete NOT IMPLEMENTED'

IF (LHOOK) CALL DR_HOOK('GEOMETRY_MOD:GEO_DELETE',1,ZHOOK_HANDLE)

END SUBROUTINE GEO_DELETE

! ------------------------------------------------------------------------------

END MODULE GEOMETRY_MOD
