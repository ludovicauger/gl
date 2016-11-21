SUBROUTINE SUETLDIAG

! ------------------------------------------------------------------

!**** *SUETLDIAG*  Initialize control of different tangent-linear (TL)
!                  and adjoint (AD) diagnostics

! Purpose:
! --------
!      Initialize YOETLDIAG, the module that controls
!      TL/AD diagnostics

! Interface:
! ----------
!   CALL  *SETLDIAG* FROM *SU0YOMB*

! Externals:
! ----------
!   None.

! Method:
! -------

! Author:
! -------
!   11-April-2016 M. Janiskova               *ECMWF*

! Modifications:
! --------------

! ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

USE YOMLUN   , ONLY : NULOUT  ,NULNAM
USE YOETLDIAG, ONLY : NSIM4DWR,LINCRPR ,LINCTV ,LEDIAGTL, LTL4DREP

! ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! -----------------------------------------------------------------

#include "naetldiag.nam.h"
#include "posnam.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUETLDIAG',0,ZHOOK_HANDLE)

!*       1. INITIALIZE LOGICAL SWITCHES FOR TL/AD DIAGNOSTICS
!        ----------------------------------------------------

! Value of NSIM4D to write out increments from 4D-Var
! (if default value then increments at NSIM4DL are written)

NSIM4DWR = 10000

! Packing and precision for storing increments

LINCRPR = .FALSE.

! Storing T increments either as T (when false) or Tv (virtual temperature 
! when using grid-point q in order not to lose precision in conversions 
! Tv -> T for writting file and T -> Tv for reading file)

LINCTV = .FALSE.

! Writting/setting some fields or writting norms for TL diagnostics

LEDIAGTL = .FALSE.

! Re-constructing model parts of 4D-Var by others configurations suich as:
!  * NCONF = 401 - test of adjoint
!  * NCONF = 501 - test of TL
!  * NCONF = 601 - singular-vector computation

LTL4DREP = .FALSE.

! ------------------------------------------------------------------

!*       2. MODIFY DEFAULT VALUES
!        ------------------------

CALL POSNAM(NULNAM,'NAETLDIAG')
READ       (NULNAM, NAETLDIAG)

! ------------------------------------------------------------------

!*       3. PRINT SELECTED SETUP 
!        -----------------------

WRITE(NULOUT,'('' ***NAETLDIAG: Selected setup for TL/AD diagnostics ***'')')
WRITE(NULOUT,'('' NSIM4DWR = '',I5,'' LINCRPR = '',L5,'' LINCTV = '',L5,&
 & '' LLEDIAGTL = '',L5,'' LTL4DREP = '',L5)') &
 & NSIM4DWR, LINCRPR, LINCTV, LEDIAGTL, LTL4DREP

! -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUETLDIAG',1,ZHOOK_HANDLE)
END SUBROUTINE SUETLDIAG
