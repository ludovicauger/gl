SUBROUTINE FPEZO2H(CDCONF)

!**** *FPEZO2H: Post-processing of extension zone

!     Purpose.
!     --------

!          Control subroutine for post-processing of extension zone :
!          Fill a buffer with fields to biperiodicise
!          then biperiodicise, then finally apply a correction to control
!          the non-physical overshoots of biperiodicisation.
!          The whole computation is performed over C+I+E but over C+I it is (it
!          must !) be neutral

!**   Interface.
!     ----------
!        *CALL* *FPEZO2H(CDCONF)*

!     Explicit arguments :
!     --------------------
!        CDCONF - Configuration of work :
!                 'A' : dynamic fields / gp and fitted fields in two flows
!                 'B' : dynamic fields / gp and fitted fields in a single flow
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
!      R. El Khatib 31-Aug-2012 new E-zone management
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPDIM , ONLY : NFPAUXB  ,NFPGT1  ,NFPDYNB
USE YOM4FPOS , ONLY : NFPOSPHY
USE PTRFPB2  , ONLY : NFPVT0
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPROMA, NFPSTART ,NFPEND

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: ZBUF(:), ZBUF2(:)  ! biperiodicisation buffers

INTEGER(KIND=JPIM) :: ILENBUF                 ! lenghth of biperiodicisation buffer
INTEGER(KIND=JPIM) :: JBLOC                   ! Working block index
INTEGER(KIND=JPIM) :: ISTABUF(NFPBLOCS)       ! start adress of block in buffer
LOGICAL, ALLOCATABLE :: LLBIP(:)              ! .T. if biperiodicisation must be performed
CHARACTER(LEN=1)   :: CLCONF='F'
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posfpbipos.intfb.h"
#include "prefpbipos.intfb.h"
#include "fpezone.intfb.h"
#include "suefpbip.intfb.h"
#include "sufpsc2b.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPEZO2H',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

SELECT CASE (CDCONF)
CASE ('A')
  IF (NFPAUXB > 0) THEN
    CALL SUFPSC2B(NFPAUXB,ISTABUF,ILENBUF,NFPROMA,NFPBLOCS)
    ALLOCATE(ZBUF(ILENBUF))
    ALLOCATE(LLBIP(NFPAUXB))
    DO JBLOC=1,NFPBLOCS
      CALL PREFPBIPOS(JBLOC,NFPAUXB,CDCONF,ZBUF,ISTABUF(JBLOC))
    ENDDO
    CALL SUEFPBIP(NFPAUXB,CDCONF,LLBIP)
    ALLOCATE(ZBUF2(ILENBUF))
    CALL FPEZONE(LLBIP,ZBUF,ILENBUF,ISTABUF,NFPAUXB,.TRUE.,ZBUF2)
    DEALLOCATE(ZBUF)
    DO JBLOC=1,NFPBLOCS
      CALL POSFPBIPOS(JBLOC,NFPAUXB,CDCONF,ZBUF2,ISTABUF(JBLOC))
    ENDDO
    DEALLOCATE(ZBUF2)
  ENDIF
  IF (NFPGT1 > 0) THEN
!   We use a special configuration letter to handle 3D array 'gpp' rather than
!   1D buffer, until 1D buffers are replaced by 3D arrays and put as arguments
    CALL SUFPSC2B(NFPGT1,ISTABUF,ILENBUF,NFPROMA,NFPBLOCS)
    ALLOCATE(ZBUF(ILENBUF))
    IF (ALLOCATED(LLBIP)) DEALLOCATE(LLBIP)
    ALLOCATE(LLBIP(NFPGT1))
    DO JBLOC=1,NFPBLOCS
      CALL PREFPBIPOS(JBLOC,NFPGT1,CLCONF,ZBUF,ISTABUF(JBLOC))
    ENDDO
    CALL SUEFPBIP(NFPGT1,CLCONF,LLBIP)
    ALLOCATE(ZBUF2(ILENBUF))
    CALL FPEZONE(LLBIP,ZBUF,ILENBUF,ISTABUF,NFPGT1,.TRUE.,ZBUF2)
    DEALLOCATE(ZBUF)
    DO JBLOC=1,NFPBLOCS
      CALL POSFPBIPOS(JBLOC,NFPGT1,CLCONF,ZBUF2,ISTABUF(JBLOC))
    ENDDO
    DEALLOCATE(ZBUF2)
  ENDIF
CASE ('B')
  IF (NFPDYNB > 0) THEN
    CALL SUFPSC2B(NFPDYNB,ISTABUF,ILENBUF,NFPROMA,NFPBLOCS)
    ALLOCATE(ZBUF(ILENBUF))
    ALLOCATE(LLBIP(NFPDYNB))
    DO JBLOC=1,NFPBLOCS
      CALL PREFPBIPOS(JBLOC,NFPDYNB,CDCONF,ZBUF,ISTABUF(JBLOC))
    ENDDO
    CALL SUEFPBIP(NFPDYNB,CDCONF,LLBIP)
    ALLOCATE(ZBUF2(ILENBUF))
    CALL FPEZONE(LLBIP,ZBUF,ILENBUF,ISTABUF,NFPDYNB,.TRUE.,ZBUF2)
    DEALLOCATE(ZBUF)
    DO JBLOC=1,NFPBLOCS
      CALL POSFPBIPOS(JBLOC,NFPDYNB,CDCONF,ZBUF2,ISTABUF(JBLOC))
    ENDDO
    DEALLOCATE(ZBUF2)
  ENDIF
CASE ('G')
  CALL SUFPSC2B(NFPVT0,ISTABUF,ILENBUF,NFPROMA,NFPBLOCS)
  ALLOCATE(ZBUF(ILENBUF))
  ALLOCATE(LLBIP(NFPVT0))
  DO JBLOC=1,NFPBLOCS
    CALL PREFPBIPOS(JBLOC,NFPVT0,CDCONF,ZBUF,ISTABUF(JBLOC))
  ENDDO
  CALL SUEFPBIP(NFPVT0,CDCONF,LLBIP)
  ALLOCATE(ZBUF2(ILENBUF))
  CALL FPEZONE(LLBIP,ZBUF,ILENBUF,ISTABUF,NFPVT0,.FALSE.,ZBUF2)
  DEALLOCATE(ZBUF)
  DO JBLOC=1,NFPBLOCS
    CALL POSFPBIPOS(JBLOC,NFPVT0,CDCONF,ZBUF2,ISTABUF(JBLOC))
  ENDDO
  DEALLOCATE(ZBUF2)
CASE  ('P')
  CALL SUFPSC2B(NFPOSPHY,ISTABUF,ILENBUF,NFPROMA,NFPBLOCS)
  ALLOCATE(ZBUF(ILENBUF))
  ALLOCATE(LLBIP(NFPOSPHY))
  DO JBLOC=1,NFPBLOCS
    CALL PREFPBIPOS(JBLOC,NFPOSPHY,CDCONF,ZBUF,ISTABUF(JBLOC))
  ENDDO
  CALL SUEFPBIP(NFPOSPHY,CDCONF,LLBIP)
  ALLOCATE(ZBUF2(ILENBUF))
  CALL FPEZONE(LLBIP,ZBUF,ILENBUF,ISTABUF,NFPOSPHY,.FALSE.,ZBUF2)
  DEALLOCATE(ZBUF)
  DO JBLOC=1,NFPBLOCS
    CALL POSFPBIPOS(JBLOC,NFPOSPHY,CDCONF,ZBUF2,ISTABUF(JBLOC))
  ENDDO
  DEALLOCATE(ZBUF2)
CASE DEFAULT
  CALL ABOR1('FPEZO2H : UNKNOWN CONFIGURATION')
END SELECT

IF (ALLOCATED(LLBIP)) DEALLOCATE(LLBIP)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPEZO2H',1,ZHOOK_HANDLE)
END SUBROUTINE FPEZO2H
