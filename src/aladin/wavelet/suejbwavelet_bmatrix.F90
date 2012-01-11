SUBROUTINE SUEJBWAVELET_BMATRIX
! Purpose :
! ---------
! Setup routine for wavelet-Jb in ALADIN: read the B matrix 

! Interface :
! -----------

! Externals :
! -----------
!  SUEJBWAV_READ_SIGMAB,SUEJBWAV_READ_EIGVAL,SUEJBWAV_READ_EIGVEC 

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
USE YOMLUN    ,ONLY : NULOUT

!------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------

#include "suejbwav_read_sigmab.intfb.h"
#include "suejbwav_read_eigval.intfb.h"
#include "suejbwav_read_eigvec.intfb.h"

!------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEJBWAVELET_BMATRIX',0,ZHOOK_HANDLE)
!------------------------------------------------------------------

WRITE (NULOUT,*) '---- SUEJBWAVELET_BMATRIX: reading B from input files'

! Read the input files
CALL SUEJBWAV_READ_SIGMAB
CALL SUEJBWAV_READ_EIGVAL
CALL SUEJBWAV_READ_EIGVEC

WRITE (NULOUT,*) '---- SUEJBWAVELET_BMATRIX: finished '

!------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEJBWAVELET_BMATRIX',1,ZHOOK_HANDLE)
END SUBROUTINE SUEJBWAVELET_BMATRIX
