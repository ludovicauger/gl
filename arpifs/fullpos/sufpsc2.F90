SUBROUTINE SUFPSC2(KPROMA,KFPWIDE)

!**** *SUFPSC2*  - FULL-POS HORIZONTAL SCANNING

!     PURPOSE.
!     --------
!        TO SET UP MODULE YOMFPSC2 WHICH CONTAINS THE CONTROL PARAMETERS AND
!        ARRAYS TO SCAN THE POST-PROCESSING BUFFERS PER ROW
!        DM-features linked to arrival geometry.

!        The following variables (in YOMFPSC2) are computed:
!         NFPROMA
!         NFPBLOCS, NFPSTART, NFPEND, NFPSORT, NFPBLOFF

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPSC2*

!        EXPLICIT ARGUMENTS
!        ------------------
!        KPROMA : default segmentation
!        KFPWIDE : width of halos

!        IMPLICIT ARGUMENTS
!        --------------------
!        See modules below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION ABOUT FULL-POS

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      G. Radnoti   : 95-01-23   full pos of aladin

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 03-01-29 Remove SM aspects/cleanings
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud     : 01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 23-may-2005 NFPBLOFF
!      M. Jidane    : 19-04-2006  Correction of a bug in allocation of NFPBLOFF
!      K. Yessad    : 27-Feb-2007 Adapt to arrival geometry, clean.
!      R. El Khatib : 16-Jul-2012 Enable NFPROMA < 0
!      R. El Khatib 27-Jul-2016 setup of NFPSLWIDE + code reordering
!-----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMFPG   , ONLY : NFPRGPL  ,LFPOSBUF
USE YOMFPSC2 , ONLY : NFPROMA, NFPSLWIDE

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KPROMA
INTEGER(KIND=JPIM), INTENT(INOUT) :: KFPWIDE
INTEGER(KIND=JPIM) :: IPROMA

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "namfpsc2.nam.h"

!     ------------------------------------------------------------------

#include "posnam.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPSC2',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1. COMPUTES SEGMENTATION 
!           ---------------------

NFPROMA=KPROMA
NFPSLWIDE=KFPWIDE

  !      1.1 Read namelist & control

CALL POSNAM(NULNAM,'NAMFPSC2')
READ(NULNAM,NAMFPSC2)

IF (LFPOSBUF) THEN

  IF (NFPROMA < 0 ) THEN
    NFPROMA=-NFPROMA
  ELSE
    IPROMA=MIN(NFPROMA,NFPRGPL)
    NFPROMA=MAX(1,IPROMA+1-MOD(IPROMA,2))
  ENDIF

ELSE

  NFPROMA=KPROMA

ENDIF

NFPSLWIDE=MAX(NFPSLWIDE,KFPWIDE)
KFPWIDE=NFPSLWIDE

WRITE(NULOUT,'('' MODULE YOMFPSC2 '')')
WRITE(NULOUT,'('' NFPROMA = '',I6, '' NFPSLWIDE = '',I6)') NFPROMA, NFPSLWIDE

! -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPSC2',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPSC2
