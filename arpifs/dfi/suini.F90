SUBROUTINE SUINI

!**** *SUINI*  - INITIALIZE COMMON YEMINI

!     PURPOSE
!     -------
!      INITIALIZE CONTROL VARIABLES FOR INITIALIZATION

!**   INTERFACE
!     ---------
!        *CALL* *SUINI*

!     EXTERNALS:
!     ----------
!                SUDFI - INITIALIZE DIGITAL FILTERING VARIABLES

!     EXPLICIT ARGUMENTS : None
!     ------------------

!     REFERENCE
!     ---------
!     ARPEGE/ALADIN documentation

!     AUTHOR
!     ------
!      Gabor Radnoti GMAP/MICECO
!      Original: 1992.12.24

!     MODIFICATIONS
!     -------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      P.Termonia   : 08-12-22 move the call to SUDFI to SU0YOMB (for SSDFI)
!      L Auger :  15 Mai 2011 add LFIX_DFI2 , should be yes, false allow to reproduce bug
!      before cy37
!     -------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LFPART2
USE YOMLUN   , ONLY : NULOUT, NULNAM
USE YOMINI   , ONLY : LDFI, LBIAS, LINCR, LINITER, LSCRINI, LFIX_DFI2

IMPLICIT NONE

#include "namini.nam.h"

!*      1. SET UP DEFAULT VALUES FOR YEMINI
!          --------------------------------

!        1.1 Set implicit default values

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "posnam.intfb.h"
IF (LHOOK) CALL DR_HOOK('SUINI',0,ZHOOK_HANDLE)
LDFI=.FALSE.
LBIAS=.FALSE.
LINCR=.FALSE.
LINITER=.FALSE.
LSCRINI=.FALSE.
LFIX_DFI2=.TRUE.

!*      2. READ NAMINI
!          -----------

CALL POSNAM(NULNAM,'NAMINI')
READ(NULNAM,NAMINI)

IF (LFPART2) LDFI=.FALSE.
IF (.NOT.LDFI) THEN
  LBIAS= .FALSE.
  LINCR= .FALSE.
ENDIF
IF (LBIAS) THEN
  LINCR= .FALSE.
ENDIF

!*      3. PRINT FINAL VALUES AND WARNING
!          -------------------------------

WRITE(NULOUT,*) '****COMMON /YEMINI/****'
WRITE(NULOUT,*) 'LDFI = ', LDFI

IF (LDFI) THEN
  WRITE(NULOUT,*) 'INITIAL FIELDS ARE INITIALIZED BY DFI IN ARPEGE/ALADIN'
ELSE
  WRITE(NULOUT,*) 'INITIAL FIELDS ARE NOT INITIALIZED IN ARPEGE/ALADIN'
ENDIF
IF (LBIAS) THEN
  WRITE(NULOUT,*) 'COMPUTING INITIALIZATION INCREMENT ; NSTOP RESET TO 0 !'
ENDIF
IF (LINCR) WRITE(NULOUT,*) 'INCREMENTAL INITIALIZATION'

IF (LHOOK) CALL DR_HOOK('SUINI',1,ZHOOK_HANDLE)
END SUBROUTINE SUINI
