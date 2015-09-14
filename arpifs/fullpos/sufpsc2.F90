SUBROUTINE SUFPSC2(YDDIM)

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
!        NONE.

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
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-----------------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMFPG   , ONLY : NFPRGPL  ,LFPOSBUF
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPROMA  ,NFPSTART ,NFPEND   ,NFPSORT  ,NFPBLOFF
USE YOMFPC   , ONLY : LTRACEFP ,LALLOFP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
INTEGER(KIND=JPIM) :: IBLOC, IPROMA, IRANK, J

CHARACTER(LEN=39) :: CLFMT='(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)'
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "namfpsc2.nam.h"

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPSC2',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YDDIM%NPROMA)

!     ------------------------------------------------------------------

!*       1. COMPUTES SEGMENTATION 
!           ---------------------

NFPROMA=NPROMA

IF (LFPOSBUF) THEN

  !      1.1 Read namelist & control

  CALL POSNAM(NULNAM,'NAMFPSC2')
  READ(NULNAM,NAMFPSC2)

  IF (NFPROMA < 0 ) THEN
    NFPROMA=-NFPROMA
  ELSE
    IPROMA=MIN(NFPROMA,NFPRGPL)
    NFPROMA=MAX(1,IPROMA+1-MOD(IPROMA,2))
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       2. COMPUTES NUMBER OF BLOCS AND RELATED CONTROL ARRAYS
!           ---------------------------------------------------

SELECT CASE (NFPRGPL)
CASE (1:)
  NFPBLOCS=(NFPRGPL-1)/NFPROMA +1
CASE (0)
  NFPBLOCS=0
CASE DEFAULT
  CALL ABOR1('SUFPSC2:ILLEGAL VALUE NFPRGPL')
END SELECT

IF (ALLOCATED(NFPSTART)) DEALLOCATE(NFPSTART)
ALLOCATE(NFPSTART(NFPBLOCS))
IF (ALLOCATED(NFPEND)) DEALLOCATE(NFPEND)
ALLOCATE(NFPEND(NFPBLOCS))
IF (ALLOCATED(NFPBLOFF)) DEALLOCATE(NFPBLOFF)
ALLOCATE(NFPBLOFF(NFPBLOCS))
IF (LALLOFP) THEN
  WRITE(NULOUT,CLFMT) 'NFPSTART ',SIZE(NFPSTART),SHAPE(NFPSTART)
  WRITE(NULOUT,CLFMT) 'NFPEND   ',SIZE(NFPEND),SHAPE(NFPEND)
  WRITE(NULOUT,CLFMT) 'NFPBLOFF ',SIZE(NFPBLOFF),SHAPE(NFPBLOFF)
ENDIF
DO J=1,NFPBLOCS-1
  NFPSTART(J)=1
  NFPEND  (J)=NFPROMA
  NFPBLOFF(J)=NFPROMA*(J-1)
ENDDO
IF (NFPBLOCS > 0) THEN
  NFPSTART(NFPBLOCS)=1
  NFPEND  (NFPBLOCS)=NFPRGPL-NFPROMA*(NFPBLOCS-1)
  NFPBLOFF(NFPBLOCS)=NFPROMA*(NFPBLOCS-1)
ENDIF

IF (ALLOCATED(NFPSORT)) DEALLOCATE(NFPSORT)
ALLOCATE(NFPSORT(NFPROMA,NFPBLOCS))
IF (LALLOFP) WRITE(NULOUT,CLFMT) 'NFPSORT   ',SIZE(NFPSORT),SHAPE(NFPSORT)
DO J=1,NFPRGPL
  IBLOC=(J-1)/NFPROMA+1
  IRANK=J-(IBLOC-1)*NFPROMA
  NFPSORT(IRANK,IBLOC)=J
ENDDO

!     ------------------------------------------------------------------

!*       3.  PRINT OUT FINAL VALUES
!            ----------------------

IF (LTRACEFP) THEN

  WRITE(NULOUT,'(A)') ' '
  WRITE(NULOUT,'('' MODULE YOMFPSC2 '')')
  WRITE(NULOUT,'('' NFPROMA = '',I6,'' NFPBLOCS = '',I6)') NFPROMA, NFPBLOCS
  WRITE(NULOUT,'('' (IBLOC NFPSTART NFPEND) '')')
  WRITE(NULOUT,'(4(1X,''('',I4,2I6,'')''))') &
   & (J,NFPSTART(J),NFPEND(J), J=1, NFPBLOCS)  

ENDIF

! -------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUFPSC2',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPSC2
