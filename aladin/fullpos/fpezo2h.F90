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
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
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

REAL(KIND=JPRB), ALLOCATABLE :: ZBUF(:,:,:), ZBUF2(:,:,:)  ! biperiodicisation buffers

INTEGER(KIND=JPIM) :: JBLOC                   ! Working block index
INTEGER(KIND=JPIM) :: IST, IEND
LOGICAL, ALLOCATABLE :: LLBIP(:)              ! .T. if biperiodicisation must be performed
CHARACTER(LEN=1)   :: CLCONF='F'
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posfpbipos.intfb.h"
#include "prefpbipos.intfb.h"
#include "fpezone.intfb.h"
#include "suefpbip.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPEZO2H',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

SELECT CASE (CDCONF)
CASE ('A')
  IF (NFPAUXB > 0) THEN
    ALLOCATE(ZBUF(NFPROMA,NFPAUXB,NFPBLOCS))
    ALLOCATE(LLBIP(NFPAUXB))
    DO JBLOC=1,NFPBLOCS
      IST=NFPSTART(JBLOC)
      IEND=NFPEND(JBLOC)
      CALL PREFPBIPOS(JBLOC,IST,IEND,NFPAUXB,CDCONF,ZBUF(:,:,JBLOC))
    ENDDO
    CALL SUEFPBIP(NFPAUXB,CDCONF,LLBIP)
    ALLOCATE(ZBUF2(NFPROMA,NFPAUXB,NFPBLOCS))
    CALL FPEZONE(LLBIP,ZBUF,NFPAUXB,.TRUE.,ZBUF2)
    DEALLOCATE(ZBUF)
    DO JBLOC=1,NFPBLOCS
      IST=NFPSTART(JBLOC)
      IEND=NFPEND(JBLOC)
      CALL POSFPBIPOS(IST,IEND,JBLOC,NFPAUXB,CDCONF,ZBUF2(:,:,JBLOC))
    ENDDO
    DEALLOCATE(ZBUF2)
  ENDIF
  IF (NFPGT1 > 0) THEN
!   We use a special configuration letter to handle 3D array 'gpp' rather than
!   1D buffer, until 1D buffers are replaced by 3D arrays and put as arguments
    ALLOCATE(ZBUF(NFPROMA,NFPGT1,NFPBLOCS))
    IF (ALLOCATED(LLBIP)) DEALLOCATE(LLBIP)
    ALLOCATE(LLBIP(NFPGT1))
    DO JBLOC=1,NFPBLOCS
      IST=NFPSTART(JBLOC)
      IEND=NFPEND(JBLOC)
      CALL PREFPBIPOS(JBLOC,IST,IEND,NFPGT1,CLCONF,ZBUF(:,:,JBLOC))
    ENDDO
    CALL SUEFPBIP(NFPGT1,CLCONF,LLBIP)
    ALLOCATE(ZBUF2(NFPROMA,NFPGT1,NFPBLOCS))
    CALL FPEZONE(LLBIP,ZBUF,NFPGT1,.TRUE.,ZBUF2)
    DEALLOCATE(ZBUF)
    DO JBLOC=1,NFPBLOCS
      IST=NFPSTART(JBLOC)
      IEND=NFPEND(JBLOC)
      CALL POSFPBIPOS(IST,IEND,JBLOC,NFPGT1,CLCONF,ZBUF2(:,:,JBLOC))
    ENDDO
    DEALLOCATE(ZBUF2)
  ENDIF
CASE ('B')
  IF (NFPDYNB > 0) THEN
    ALLOCATE(ZBUF(NFPROMA,NFPDYNB,NFPBLOCS))
    ALLOCATE(LLBIP(NFPDYNB))
    DO JBLOC=1,NFPBLOCS
      IST=NFPSTART(JBLOC)
      IEND=NFPEND(JBLOC)
      CALL PREFPBIPOS(JBLOC,IST,IEND,NFPDYNB,CDCONF,ZBUF(:,:,JBLOC))
    ENDDO
    CALL SUEFPBIP(NFPDYNB,CDCONF,LLBIP)
    ALLOCATE(ZBUF2(NFPROMA,NFPDYNB,NFPBLOCS))
    CALL FPEZONE(LLBIP,ZBUF,NFPDYNB,.TRUE.,ZBUF2)
    DEALLOCATE(ZBUF)
    DO JBLOC=1,NFPBLOCS
      IST=NFPSTART(JBLOC)
      IEND=NFPEND(JBLOC)
      CALL POSFPBIPOS(IST,IEND,JBLOC,NFPDYNB,CDCONF,ZBUF2(:,:,JBLOC))
    ENDDO
    DEALLOCATE(ZBUF2)
  ENDIF
CASE ('G')
  ALLOCATE(ZBUF(NFPROMA,NFPVT0,NFPBLOCS))
  ALLOCATE(LLBIP(NFPVT0))
  DO JBLOC=1,NFPBLOCS
    IST=NFPSTART(JBLOC)
    IEND=NFPEND(JBLOC)
    CALL PREFPBIPOS(JBLOC,IST,IEND,NFPVT0,CDCONF,ZBUF(:,:,JBLOC))
  ENDDO
  CALL SUEFPBIP(NFPVT0,CDCONF,LLBIP)
  ALLOCATE(ZBUF2(NFPROMA,NFPVT0,NFPBLOCS))
  CALL FPEZONE(LLBIP,ZBUF,NFPVT0,.FALSE.,ZBUF2)
  DEALLOCATE(ZBUF)
  DO JBLOC=1,NFPBLOCS
    IST=NFPSTART(JBLOC)
    IEND=NFPEND(JBLOC)
    CALL POSFPBIPOS(IST,IEND,JBLOC,NFPVT0,CDCONF,ZBUF2(:,:,JBLOC))
  ENDDO
  DEALLOCATE(ZBUF2)
CASE  ('P')
  ALLOCATE(ZBUF(NFPROMA,NFPOSPHY,NFPBLOCS))
  ALLOCATE(LLBIP(NFPOSPHY))
  DO JBLOC=1,NFPBLOCS
    IST=NFPSTART(JBLOC)
    IEND=NFPEND(JBLOC)
    CALL PREFPBIPOS(JBLOC,IST,IEND,NFPOSPHY,CDCONF,ZBUF(:,:,JBLOC))
  ENDDO
  CALL SUEFPBIP(NFPOSPHY,CDCONF,LLBIP)
  ALLOCATE(ZBUF2(NFPROMA,NFPOSPHY,NFPBLOCS))
  CALL FPEZONE(LLBIP,ZBUF,NFPOSPHY,.FALSE.,ZBUF2)
  DEALLOCATE(ZBUF)
  DO JBLOC=1,NFPBLOCS
    IST=NFPSTART(JBLOC)
    IEND=NFPEND(JBLOC)
    CALL POSFPBIPOS(IST,IEND,JBLOC,NFPOSPHY,CDCONF,ZBUF2(:,:,JBLOC))
  ENDDO
  DEALLOCATE(ZBUF2)
CASE DEFAULT
  CALL ABOR1('FPEZO2H : UNKNOWN CONFIGURATION')
END SELECT

IF (ALLOCATED(LLBIP)) DEALLOCATE(LLBIP)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPEZO2H',1,ZHOOK_HANDLE)
END SUBROUTINE FPEZO2H
