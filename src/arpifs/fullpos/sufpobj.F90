SUBROUTINE SUFPOBJ

!**** *SUFPOBJ* - SET UP FULLPOS OBJECTS

!     Purpose.   TO DEFINE THE NUMBER OF FULLPOS OBJECTS, THE NAMELIST FILE FOR EACH OF THEM
!     --------   AND THE CONFIGURATION OF POST-PROCESSING FOR EACH OF THEM

!**   Interface.
!     ----------
!        *CALL* *SUFPOBJ*

!        Explicit arguments :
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
!      ORIGINAL : 28-Aug-2018

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPOBJ , ONLY : NFPOBJ, NFPCONF, CNAMELIST
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMCT0   , ONLY : NFPOS

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ISTAT, J
CHARACTER (LEN = 8) ::  CLNUL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "posnam.intfb.h"

#include "namfpobj.nam.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFPOBJ',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

WRITE(NULOUT,'('' == Full-Pos : setup multi-objects handlling == '')')

!*       1.   DEFAULT VALUES
!             --------------

NFPOBJ=1
NFPCONF(:)=NFPOS
WRITE(UNIT=CLNUL,FMT='(I8)') NULNAM
CNAMELIST(:)=TRIM('fort.'//ADJUSTL(CLNUL))


!*       2.   READ NAMELIST
!             -------------

CALL POSNAM(NULNAM,'NAMFPOBJ')
READ (NULNAM,NAMFPOBJ)

!*       3.   CONTROL VALIDITY
!             ----------------

IF (NFPOS == 0) THEN
  ! still that variable has the ability to switch off completely the post-processing
  NFPOBJ=0
ELSEIF (NFPOBJ <= 0) THEN
  ! Invalid number => restore the default single object
  NFPOBJ=1
  NFPCONF(:)=NFPOS
  WRITE(UNIT=CLNUL,FMT='(I8)') NULNAM
  CNAMELIST(:)=TRIM('fort.'//ADJUSTL(CLNUL))
ELSE
  ! there are only 2 possible configurations
  DO J=1,NFPOBJ
    NFPCONF(J)=MAX(1,MIN(2,NFPCONF(J)))
  ENDDO
ENDIF

!*       4. PRINT OUTS
!           ----------

WRITE(NULOUT,'('' NFPOBJ = '',I2)') NFPOBJ
DO J=1,NFPOBJ
  WRITE(NULOUT,'('' NFPCONF('',I2.2,'') = '',I2,'' CNAMELIST('',I2.2,'') = '',A )') J, NFPCONF(J), J, TRIM(CNAMELIST(J))
ENDDO

IF (LHOOK) CALL DR_HOOK('SUFPOBJ',1,ZHOOK_HANDLE)

END SUBROUTINE SUFPOBJ
