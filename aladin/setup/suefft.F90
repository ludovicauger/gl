SUBROUTINE SUEFFT

!**** *SUEFFT * - Routine to set up constants used for meridional
!                            FFT transforms

!     Purpose.
!     --------
!           Initialization of YEMFFT
!**   Interface.
!     ----------
!        *CALL* *SUEFFT*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :   Common YOMDIM
!        --------------------   Common YEMFFT

!     Method.
!     -------
!         Calls FFTFAX to set up TRIGSE and IFAXE

!     Externals.
!     ----------
!           FFTFAX in ECLIB.
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation
!      ECLIB documntation.

!     Author.
!     -------
!            Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 91-12-05
!        Checked 95-06-01 :  F90-LD
!        02-03-22: A. Bogatchev cleaning of code NFFTCR=2
!        02-04-09: A. Bogatchev cleaning NFFTCR
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGSAL   ,NDGSAG   ,NDGENG ,NDGENL,   NDLON
USE YEMFFT   , ONLY : TRIGSE   ,NFAXE    ,TRIGSG   ,NFAXG
USE YOMGEM   , ONLY : NLOENG
USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: JGL


!     ------------------------------------------------------------------

!*       1.    INITIALIZE FFT. (for global variable)

DO JGL=1,NDGLG
  CALL SET99(TRIGSG(1,JGL),NFAXG(1,JGL),NLOENG(JGL))
ENDDO

CALL SET99(TRIGSE,NFAXE,NDGLG)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUEFFT
