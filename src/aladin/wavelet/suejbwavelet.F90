SUBROUTINE SUEJBWAVELET
! Purpose :
! ---------
! Main setup routine for wavelet-Jb in ALADIN 

! Interface :
! -----------

! Externals :
! -----------
!   POSNAM, SUEJBWAVALLOC, SUEJBWAVDAT

! Method :
! --------

! Reference :
! -----------
!   Alex Deckmyn : complex wavelets for B.E.C.

! Author :
! --------
!   Alex Deckmyn    RMIB

! Modifications:
! --------------
!   29-Sep-2008     Original

! End Modifications
!------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULNAM, NULOUT
USE YEMWAVELET,ONLY : NWAVITER,NWAVSCALES,NGPX,NGPY,&
                    & NWAVDIMX,NWAVDIMY  ,NWAVLATS
USE WAV_LIFTING_MOD, ONLY : NPERIODIC

!------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------

#include "nemwavelet.h"

#include "posnam.intfb.h"
#include "suejbwavalloc.intfb.h"

!------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEJBWAVELET',0,ZHOOK_HANDLE)
!------------------------------------------------------------------

WRITE (NULOUT,*) 'SUEJBWAVELET: basic setup and allocations'
! Some default values:
NPERIODIC=1
NWAVITER=2

! read the main wavelet namelist
! this also includes the filter initialisation
CALL POSNAM(NULNAM,'NEMWAVELET')
READ(NULNAM,NEMWAVELET)

! allocate various variables
! initialise some variables (e.g. scalesizex, NWAVBLOCKS...)
CALL SUEJBWAVALLOC

WRITE (NULOUT,*) 'NWAVLATS, NWAVDIMX, NWAVDIMY',NWAVLATS,NWAVDIMX,NWAVDIMY

!------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEJBWAVELET',1,ZHOOK_HANDLE)
END SUBROUTINE SUEJBWAVELET
