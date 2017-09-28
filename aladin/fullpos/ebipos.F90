SUBROUTINE EBIPOS(YDGEOMETRY)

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
!          R. El Khatib : 23-Apr-2010 use disgrid_mod & diwrgrid_mod
!         P.Marguinaud  : 04-06-2012 : Fix indices in arrays passed to DIWRGRID_RECV;
!                         practically speaking, the only expected impact should be 
!                         on humidity convergence
!         A. Bogatchev 11-04-2013 phasing cy40, coherence with modified modules
!                                and renamed namelists and functions
!                                O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP0   , ONLY : NPROC, MYPROC
USE YOMFPDIM , ONLY : NFPGT1
USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN ,NFPTRDYN
USE YOMAFN   , ONLY : TFP_ASMC, TFP_VSMC
USE YOMOMPDIST,ONLY : GPP
USE DISGRID_MOD, ONLY : DISGRID_SEND, DISGRID_RECV
USE DIWRGRID_MOD, ONLY : DIWRGRID_SEND, DIWRGRID_RECV


!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN)   :: YDGEOMETRY
INTEGER(KIND=JPIM) :: INFG  ! Global number of fields to biperiodicize
INTEGER(KIND=JPIM) :: IPROC ! Processor id which performs the biperiodicization
INTEGER(KIND=JPIM) :: J, IJ, JL, JF, IP, JKGLO, IST, IEND, IBL

LOGICAL :: LLBI(NFPGT1) ! .TRUE. if the field should be biperiodicized

REAL(KIND=JPRB), ALLOCATABLE :: ZGPL(:,:) ! Local fields to biperiodicize
REAL(KIND=JPRB), ALLOCATABLE :: ZGPG(:,:) ! Global fields to biperiodicize
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "fpbipere.h"

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EBIPOS',0,ZHOOK_HANDLE)

ASSOCIATE(NPROMA=>YDGEOMETRY%YRDIM%NPROMA, NDLUXG=>YDGEOMETRY%YRDIM%NDLUXG, NDGUXG=>YDGEOMETRY%YRDIM%NDGUXG, &
 & NDGLG=>YDGEOMETRY%YRDIM%NDGLG, NDLON=>YDGEOMETRY%YRDIM%NDLON, NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT, NGPTOTG=>YDGEOMETRY%YRGEM%NGPTOTG)
!     ------------------------------------------------------------------

!       1. Select and count fields which need biperiodicization

IF (NFPGT1 > 0) THEN
  LLBI(:)=.FALSE.
  IP=0
  DO J=1,NFPOSDYN
    IJ=NFPTRDYN(J)
    SELECT CASE (QFPTYPE%ISF(IJ))
    CASE (1:)
      IF (IJ == TFP_ASMC%ICOD .OR. IJ == TFP_VSMC%ICOD) THEN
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
      DO JF=1,INFG
        CALL DIWRGRID_SEND(YDGEOMETRY%YRGEM,IPROC,1,ZGPL(1,JF),JF)
      ENDDO
!       Receive back biperiodicized fields :
      DO JF=1,INFG
        CALL DISGRID_RECV(YDGEOMETRY,IPROC,1,ZGPL(1,JF),JF)
      ENDDO
    ELSE
!       Processor IPROC receives fields 
      ALLOCATE(ZGPG(NGPTOTG,INFG))
      DO JF=1,INFG
        CALL DIWRGRID_RECV(YDGEOMETRY,1,ZGPL(:,JF),JF,ZGPG(:,JF))
      ENDDO
      CALL FPBIPERE(NDLUXG,NDGUXG,NDLON,NDGLG,INFG,NGPTOTG,ZGPG,0,LDZON=.TRUE.)
!       Send back biperiodicized fields :
      DO JF=1,INFG
        CALL DISGRID_SEND(YDGEOMETRY,1,ZGPG(:,JF),JF,ZGPL(:,JF))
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

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EBIPOS',1,ZHOOK_HANDLE)
END SUBROUTINE EBIPOS

