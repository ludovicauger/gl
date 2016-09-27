SUBROUTINE SUFPIOS

!**** *SUFPIOS* - SET UP FULLPOS I/O SCHEME

!     Purpose.   TO SET UP COMMMON BLOCK YOMFPIOS WHICH CONTAINS   -
!     --------   PARAMETERS FOR USING THE MIO PACKAGE ON WORK
!                FILES. OPENS WORK FILES.
!                SET UP CONTROL ARRAYS AND LENGHTS OF BUFFERS
!                IF NO WORKFILES

!**   Interface.
!     ----------
!        *CALL* *SUFPIOS*

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments :
!        --------------------
!         See modules above.

!     Method.
!     -------

!     Externals.
!     ----------
!       SUFPSC2B.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     Modifications.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 09-Dec-2015 NFPWRITE
!      R. El Khatib : 09-Dec-2015 NFPADDING
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMFPC   , ONLY : LWIDER_DOM
USE YOMFPG   , ONLY : LFPEZO
USE YOMFPIOS , ONLY : NFPXFLD, NFPWRITE, NFPADDING

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "posnam.intfb.h"

#include "namfpios.nam.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFPIOS',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    I/O PARAMETERS UNDER USER CONTROL.
!              ----------------------------------

!*       1.1   SET DEFAULT VALUE (< 0 <=> max value)


NFPXFLD=-999
NFPWRITE=1
IF (LWIDER_DOM.AND..NOT.LFPEZO) THEN
  ! padding possible (and probably recommended) if no extension zone
  NFPADDING=1
ELSE
  NFPADDING=0
ENDIF

!*       1.2   READ NAMELIST.

CALL POSNAM(NULNAM,'NAMFPIOS')
READ(NULNAM,NAMFPIOS)

!*       4.  PRINT OUT FINAL VALUES

WRITE(UNIT=NULOUT,FMT='(A)') ' '
WRITE(NULOUT,'('' SUFPIOS PRINTS OUT'')')
WRITE(NULOUT,'('' NFPXFLD = '',I6,'' NFPWRITE = '',I2,'' NFPADDING = '',I2)') NFPXFLD,NFPWRITE,NFPADDING

IF (LHOOK) CALL DR_HOOK('SUFPIOS',1,ZHOOK_HANDLE)

END SUBROUTINE SUFPIOS
