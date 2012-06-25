SUBROUTINE EBIPOS

!**** *EBIPOS * - Biperiodicization of vertically post-processed fields

!     Purpose.
!     --------
!        To biperiodicize fields which would not be biperiodic after
!        the vertical post-processing in the model geometry
!        (if they are originating from fluxes for instance : so they might not
!        be defined completely in the extension zone).

!**   Interface.  CALL EBIPOS
!     ---------- 

!     Explicit arguments :
!     --------------------
!        None.

!     Externals.
!     ----------
!        DIWRGRFP, DISGRIDFP, FPBIPERE

!     Reference.
!     ----------
!        Fullpos technical & users guide.

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 03-04-23
!          M. Hamrud    : 01-Oct-2003 CY28 Cleaning
!          F. Taillefer : 21-Oct-2004 Add LDZON
!        A. Stanesic   18-Apr-2008 Externalise biperiodicisation
!     Apr 2008  K. Yessad: use DISGRID instead of DISGRID_C + cleanings
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : MYPROC
USE YOMDIM   , ONLY : NPROMA   ,NDLUXG   ,NDGUXG   ,NDLON   ,NDGLG
USE YOMFPDIM , ONLY : NFPGT1
USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN ,NFPTRDYN
USE YOMAFN   , ONLY : TFP_ASMC
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
USE YOMOMPDIST,ONLY : GPP

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: INFG  ! Global number of fields to biperiodicize
INTEGER(KIND=JPIM) :: IPROC ! Processor id which performs the biperiodicization
INTEGER(KIND=JPIM) :: J, IJ, JL, JF, IP, JKGLO, IST, IEND, IKIND, IBL

LOGICAL :: LLBI(NFPGT1) ! .TRUE. if the field should be biperiodicized

REAL(KIND=JPRB), ALLOCATABLE :: ZGPL(:,:) ! Local fields to biperiodicize
REAL(KIND=JPRB), ALLOCATABLE :: ZGPG(:,:) ! Global fields to biperiodicize
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "fpbipere.h"
END INTERFACE

#include "abor1.intfb.h"
#include "disgrid.intfb.h"
#include "diwrgrid.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EBIPOS',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!       1. Select and count fields which need biperiodicization

IF (NFPGT1 > 0) THEN
  LLBI(:)=.FALSE.
  IP=0
  DO J=1,NFPOSDYN
    IJ=NFPTRDYN(J)
    SELECT CASE (QFPTYPE%ISF(IJ))
    CASE (1:)
      IF (IJ == TFP_ASMC%ICOD) THEN
        IP=QFPTYPE%IGT1(IJ,1)-1
        DO JL=1,QFPTYPE%ILEV(IJ)
          DO JF=1,QFPTYPE%ISKP(IJ)
            IP=IP+1
            LLBI(IP)=.TRUE.
          ENDDO
        ENDDO
      ENDIF
    END SELECT
  ENDDO
  IF (IP > NFPGT1) CALL ABOR1('EBIPOS : INTERNAL ERROR IP')
  INFG=COUNT(LLBI)
ELSE
  INFG=0
ENDIF

!     ------------------------------------------------------------------
!       2. Action

IF (INFG > 0) THEN

  ALLOCATE(ZGPL(NGPTOT,INFG))
  IST=1

!       2.1 Local extraction of fields to biperiodicise

  DO JKGLO=1,NGPTOT,NPROMA
    IBL=(JKGLO-1)/NPROMA+1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IP=0
    DO JF=1,NFPGT1
      IF (LLBI(JF)) THEN
        IP=IP+1
        DO J=IST,IEND
          ZGPL(J+JKGLO-1,IP)=GPP(J,JF,IBL)
        ENDDO
      ENDIF
    ENDDO
  ENDDO

!       2.2 Biperiodicisation handled by only 1 processor

  SELECT CASE (NPROC)
  CASE (1)
    CALL FPBIPERE(NDLUXG,NDGUXG,NDLON,NDGLG,INFG,NGPTOTG,ZGPL,0,LDZON=.TRUE.)
  CASE DEFAULT
    IPROC=1
    IF (MYPROC /= IPROC) THEN
!       Send fields to processor IPROC :
      IKIND=0
      DO JF=1,INFG
        IP=JF
        CALL DIWRGRID(IPROC,IP,IKIND,NGPTOT,ZGPL(1,IP))
      ENDDO
!       Receive back biperiodicized fields :
      IKIND=1
      DO JF=1,INFG
        IP=JF
        CALL DISGRID(IP,IKIND,NGPTOT,ZGPL(1,IP),LDC=.TRUE.,KIOPROC=IPROC)
      ENDDO
    ELSE
!       Processor IPROC receives fields 
      ALLOCATE(ZGPG(NGPTOTG,INFG))
      IKIND=1
      DO JF=1,INFG
        IP=JF
!         My stuff
        DO J=1,NGPTOT
          ZGPG(J,IP)=ZGPL(J,IP)
        ENDDO
!         The other's
        CALL DIWRGRID(IPROC,IP,IKIND,NGPTOTG,ZGPG(1,IP))
      ENDDO
      CALL FPBIPERE(NDLUXG,NDGUXG,NDLON,NDGLG,INFG,NGPTOTG,ZGPG,0,LDZON=.TRUE.)
!       Send back biperiodicized fields :
      IKIND=0
      DO JF=1,INFG
        IP=JF
!         My stuff
        DO J=1,NGPTOT
          ZGPL(J,IP)=ZGPG(J,IP)
        ENDDO
!         The other's
        CALL DISGRID(IP,IKIND,NGPTOTG,ZGPG(1,IP),LDC=.TRUE.,KIOPROC=IPROC)
      ENDDO
      DEALLOCATE(ZGPG)
    ENDIF
  END SELECT

!       2.3 Local insertion of biperiodicised fields

  DO JKGLO=1,NGPTOT,NPROMA
    IBL=(JKGLO-1)/NPROMA+1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IP=0
    DO JF=1,NFPGT1
      IF (LLBI(JF)) THEN
        IP=IP+1
        DO J=IST,IEND
          GPP(J,JF,IBL)=ZGPL(J+JKGLO-1,IP)
        ENDDO
      ENDIF
    ENDDO
  ENDDO

  DEALLOCATE(ZGPL)

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EBIPOS',1,ZHOOK_HANDLE)
END SUBROUTINE EBIPOS
