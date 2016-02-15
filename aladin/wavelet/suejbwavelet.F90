SUBROUTINE SUEJBWAVELET(YDDIMV,YD_JB_STRUCT)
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
!   18-May-2011     OOPS
!   B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                            and renamed namelist
!                            O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1  ,ONLY : JPRB, JPIM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULNAM, NULOUT
USE YOMJG, ONLY : TYPE_JB_STRUCT

!------------------------------------------------------------------

IMPLICIT NONE
TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(TYPE_JB_STRUCT), INTENT(INOUT) :: YD_JB_STRUCT
INTEGER(KIND=JPIM)   :: NPERIODIC
INTEGER(KIND=JPIM)   :: NWAVITER
INTEGER(KIND=JPIM)   :: NWAVSCALES
INTEGER(KIND=JPIM)   :: NGPX
INTEGER(KIND=JPIM)   :: NGPY
INTEGER(KIND=JPIM)   :: NWAVDIMX
INTEGER(KIND=JPIM)   :: NWAVDIMY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------

#include "nemwavelet.nam.h"

#include "posnam.intfb.h"
#include "suejbwavalloc.intfb.h"

!------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEJBWAVELET',0,ZHOOK_HANDLE)
!------------------------------------------------------------------

WRITE (NULOUT,*) 'SUEJBWAVELET: basic setup and allocations'
! Some default values:
YD_JB_STRUCT%LAMWAVELET_CONFIG%NPERIODIC=1
YD_JB_STRUCT%LAMWAVELET_CONFIG%NWAVITER=2

! read the main wavelet namelist
! this also includes the filter initialisation
CALL POSNAM(NULNAM,'NEMWAVELET')
READ(NULNAM,NEMWAVELET)

! allocate various variables
! initialise some variables (e.g. scalesizex, NWAVBLOCKS...)
CALL SUEJBWAVALLOC(YDDIMV)

WRITE (NULOUT,*) 'NWAVLATS, NWAVDIMX, NWAVDIMY',YD_JB_STRUCT%LAMWAVELET_INFO%NWAVLATS,&
     & YD_JB_STRUCT%LAMWAVELET_INFO%NWAVDIMX,&
     & YD_JB_STRUCT%LAMWAVELET_INFO%NWAVDIMY

!------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEJBWAVELET',1,ZHOOK_HANDLE)
END SUBROUTINE SUEJBWAVELET
