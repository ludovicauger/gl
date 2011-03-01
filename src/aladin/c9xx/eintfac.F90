SUBROUTINE EINTFAC(PUVAVG,KSIGN)

!**** *EINTFAC*- Interface between global spectral array(s) specific
!                for ALADIN and local ones

!     Purpose.
!     --------
!     COPIES GLOBAL ALADIN SPECTRAL ARRAY TO ARRAY FROM ARGUMENT
!     OR THE OTHER WAY ROUND
!**   Interface.
!     ----------
!        *CALL* *EINTFAC

!        Explicit arguments :
!        --------------------
!                            PUVAVG : INTERFACE ARRAY FOR SPA1
!                            KSIGN  : DIRECTION OF COPY
!                                     +1: FROM GLOB. TO LOC.
!                                     -1: FROM LOC. TO GLOB.
!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------

!     Externals.
!     ----------
!     Reference.
!     ----------

!     ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------

!       Gabor Radnoti GMAP/MICECO

!     Modifications.
!     --------------
!        Original : 92-12-24
!        Checked  : 95-05-04  F90-LD
!    R. El Khatib : 01-12-06 Cleaning sm variables
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        G.Radnoti: 04-03-19 nflevg becomes nflevl for Aladin B-level
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL
USE YOMSP    , ONLY : SPA1

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUVAVG(NFLEVL,2) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSIGN 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EINTFAC',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1. Copy
!           ----

IF (KSIGN /= 1.AND.KSIGN /= -1) THEN
  WRITE(6,*) ' KSIGN MUST BE 1 OR -1 IN *EINTFAC*'
  CALL ABOR1('EINTFAC : KSIGN MUST BE 1 OR -1')
ENDIF
IF (KSIGN == 1) THEN
  DO JLEV=1,NFLEVL
    PUVAVG(JLEV,1) = SPA1(JLEV,1)
    PUVAVG(JLEV,2) = SPA1(JLEV,2)
  ENDDO
ELSE
  DO JLEV=1,NFLEVL
    SPA1(JLEV,1) = PUVAVG(JLEV,1)
    SPA1(JLEV,2) = PUVAVG(JLEV,2)
  ENDDO
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EINTFAC',1,ZHOOK_HANDLE)
END SUBROUTINE EINTFAC
