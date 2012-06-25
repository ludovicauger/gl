SUBROUTINE FPEZO2H(CDCONF)

!**** *FPEZO2H: Post-processing of extension zone

!     Purpose.
!     --------

!          Control subroutine for post-processing of extension zone :
!          Fill a buffer with fields to biperiodicise
!          then biperiodicise, then finally apply a correction to control
!          the non-physical overshoots of biperiodicisation.

!**   Interface.
!     ----------
!        *CALL* *FPEZO2H(CDCONF)*

!     Explicit arguments :
!     --------------------
!        CDCONF - Configuration of work :
!                 'A' : dynamic fields
!                 'G' : auxilary surface fields
!                 'P' : surface fields

!     Implicit arguments :  See modules above
!     --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      SUFPSC2B, FPEZONE, PREFPBIPOS, POSFPBIPOS, SUEFPBIP.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      G. Radnoti
!      Original : 98-09-29

!     Modifications.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      D. Degrauwe : 02-2012 Boyd Biperiodization
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPDIM , ONLY : NFPBFOUT
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPROMA, NFPSTART ,NFPEND
USE YOMFPEZO , ONLY : NFPEBLKS
USE YOMDFPB  , ONLY : NELENHFP ,HEFPBUF  ,NESTAHFP, HFPBUF   ,NSTAHFPB
USE YOMPFPB  , ONLY : NELENGFP ,GEFPBUF  ,NESTAGFP

USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN  ,NFPTRDYN
USE YOMAFN   , ONLY : TFP_SP

USE YOMCT0, ONLY : LFPART2
USE YOMFPC   , ONLY : LFPBOYD

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: ZBUF(:), ZBUF2(:)  ! biperiodicisation buffers
REAL(KIND=JPRB) :: ZROW(NFPROMA,NFPBFOUT) ! row of post-processed fields
REAL(KIND=JPRB) :: ZEGP(NFPROMA,NFPBFOUT) ! row of fields to biperiodicize

INTEGER(KIND=JPIM) :: ILENBUF                 ! lenghth of biperiodicisation buffer
INTEGER(KIND=JPIM) :: JBLOC                   ! Working block index
INTEGER(KIND=JPIM), ALLOCATABLE :: ISTABUF(:) ! start adress of block in buffer
INTEGER(KIND=JPIM) :: ICOD(NFPBFOUT), IJ, JI, IST, IEND, JL, IPTR, JF
LOGICAL :: LLBIP(NFPBFOUT)           ! .T. if biperiodicisation must be performed
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posfpbipos.intfb.h"
#include "prefpbipos.intfb.h"
#include "fpezone.intfb.h"
#include "suefpbip.intfb.h"
#include "sufpsc2b.intfb.h"
#include "sc2rdgfp.intfb.h"
#include "sc2wrgfp.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPEZO2H',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!        1.   Allocate and setup input buffer

ALLOCATE(ISTABUF(NFPBLOCS))
CALL SUFPSC2B(NFPBFOUT,ISTABUF,ILENBUF,NFPROMA,NFPBLOCS)
ALLOCATE(ZBUF(ILENBUF),ZBUF2(ILENBUF))

!        2.   Fill input buffer

DO JBLOC=1,NFPBLOCS
  CALL PREFPBIPOS(JBLOC,CDCONF,ZBUF,ILENBUF,ISTABUF(JBLOC))
ENDDO

!        3.   Biperiodicize fields

! Notice : LLBIP is used to save cpu time. Its usefulness is not sure !
SELECT CASE (CDCONF)
CASE ('A')
  LLBIP(:)=.TRUE.
  CALL FPEZONE(LLBIP,ZBUF,ILENBUF,ISTABUF,HEFPBUF,NELENHFP,NESTAHFP, & 
   & .TRUE.,ZBUF2)
CASE ('G')
  CALL SUEFPBIP(.FALSE.,LLBIP)
  CALL FPEZONE(LLBIP,ZBUF,ILENBUF,ISTABUF,GEFPBUF,NELENGFP,NESTAGFP, &
   & .FALSE.,ZBUF2)
CASE  ('P')
  CALL SUEFPBIP(.TRUE.,LLBIP)
  CALL FPEZONE(LLBIP,ZBUF,ILENBUF,ISTABUF,HEFPBUF,NELENHFP,NESTAHFP, &
   & .FALSE.,ZBUF2)
CASE DEFAULT
  CALL ABOR1('FPEZO2H : UNKNOWN CONFIGURATION')
END SELECT

! Boyd business: put zbuf2 into hfpbuf
IF (LFPBOYD.AND..NOT.LFPART2) THEN
  
  DO JBLOC=1,NFPBLOCS

    ! inverse of prefpbipos
    IST =NFPSTART(JBLOC)
    IEND=NFPEND  (JBLOC)
    ! inverse of sc2wrgfp
    CALL SC2RDGFP(NFPROMA,NFPBFOUT,ZBUF2,ISTABUF(JBLOC),IST,IEND,ZEGP)

    IF (CDCONF=='A') THEN
      ! inverse of fpfillb
      IPTR=0
      DO JF=1,NFPOSDYN
        IJ=NFPTRDYN(JF)
        DO JL=1,QFPTYPE%ILEV(IJ)
          IPTR=IPTR+1
          ICOD(IPTR)=IJ
        ENDDO
      ENDDO
      IF (IPTR /= NFPBFOUT) CALL ABOR1('FPEZO2H : INTERNAL ERROR IN IPTR')
      DO JF=1,NFPBFOUT
        IF (ICOD(JF) == TFP_SP%ICOD) THEN
          ! Replace Ln(Ps) by Ps :
          DO JI=IST,IEND
            ZROW(JI,JF)=EXP(ZEGP(JI,JF))
          ENDDO
        ELSE
          DO JI=IST,IEND
            ZROW(JI,JF)=ZEGP(JI,JF)
          ENDDO
        ENDIF
      ENDDO
      ! inverse of sc2rdgfp
      CALL SC2WRGFP(NFPROMA,NFPBFOUT,HFPBUF,NSTAHFPB(JBLOC),IST,IEND,ZROW)  
    ENDIF

  ENDDO
ENDIF

!        4.   Deallocate input buffer

DEALLOCATE(ZBUF,ZBUF2)
DEALLOCATE(ISTABUF)

!        5;   Corrections on biperiodicized fields

DO JBLOC=1,NFPEBLKS
  CALL POSFPBIPOS(JBLOC,CDCONF)
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPEZO2H',1,ZHOOK_HANDLE)
END SUBROUTINE FPEZO2H
