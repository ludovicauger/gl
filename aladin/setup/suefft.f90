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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NFFTCR
USE YOMDIM   , ONLY : NDGLG    ,NDGSAL   ,NDGSAG   ,NDGENG ,NDGENL,   NDLON
USE YEMFFT   , ONLY : TRIGSE   ,NFAXE    ,TRIGSG   ,NFAXG
USE YOMGEM   , ONLY : NLOENG
USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: JGL


!     ------------------------------------------------------------------

!*       1.    INITIALIZE FFT. (for global variable)

IF(NFFTCR == 1) THEN
  DO JGL=1,NDGLG
    CALL SET99(TRIGSG(1,JGL),NFAXG(1,JGL),NLOENG(JGL))
  ENDDO
ELSEIF(NFFTCR == 2)THEN
  DO JGL=1,NDGLG
    CALL FFTFAX(NLOENG(JGL),NFAXG(1,JGL),TRIGSG(1,JGL))
  ENDDO
ELSE
  CALL ABOR1('ERROR NFFTCR')
ENDIF

IF (NFFTCR == 1) THEN
  CALL SET99(TRIGSE,NFAXE,NDGLG)
ELSEIF (NFFTCR == 2) THEN
  CALL FFTFAX(NDGLG,NFAXE,TRIGSE)
ENDIF

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUEFFT
