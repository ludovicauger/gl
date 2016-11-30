SUBROUTINE FPEZO2H(YDSTA,LDBOYD,LDRAW,CDCONF,PDATA,PDATA_DEP)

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
!        LDBOYD : .TRUE. if Boyd biperiodicization algorithm should be used
!        LDRAW  : .TRUE. if the biperiodicization should be straightforward 
!              on the input (raw) data ; otherwise the biperiodicization should
!              be preceeded by a modification of the input fields (possibly with
!              respect to a reference like climatology), and followed by a correction 
!              on the biperiodicized fields to recover the original field and
!              possibly remove non-physical overshoots.
!        CDCONF - Configuration of work :
!                 'A' : gp dynamic fields
!                 'F' : spectrally fitted dynamic fields
!                 'B' : dynamic fields (gp and fitted) in a single array
!                 'G' : auxilary surface fields
!                 'P' : surface fields
!        PDATA : input/output data array
!        PDATA_DEP : input data array if present

!     Implicit arguments :  See modules above
!     --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      FPEZONE, PREFPBIPOS, POSFPBIPOS, SUEFPBIP.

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
!      R. El Khatib 06-Sept-2013 Modularization
!      R. El Khatib 27-Sep-2013 Flexible location of biperiodicization
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMFPDIM , ONLY : NFPAUXB  ,NFPGT1  ,NFPDYNB
USE YOM4FPOS , ONLY : NFPOSPHY
USE PTRFPB2  , ONLY : NFPVT0
USE YOMFPSC2 , ONLY : NFPSTART ,NFPEND
USE YOMSTA   , ONLY : TSTA

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSTA)        ,INTENT(IN)    :: YDSTA
LOGICAL           ,INTENT(IN)    :: LDBOYD
LOGICAL           ,INTENT(IN)    :: LDRAW
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDATA(:,:,:)
REAL(KIND=JPRB)   ,OPTIONAL, INTENT(IN) :: PDATA_DEP(:,:,:)

!     ------------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: ZBUF(:,:,:), ZBUF2(:,:,:)  ! biperiodicisation buffers

INTEGER(KIND=JPIM) :: JBLOC                   ! Working block index
INTEGER(KIND=JPIM) :: IST, IEND, IFLD
INTEGER(KIND=JPIM) :: IFIELDS ! Number of fields in input array
INTEGER(KIND=JPIM) :: IFPBLOCS ! Number of gridpoint blocks in array
INTEGER(KIND=JPIM) :: IFPROMA ! maximum size of a gridpoint blocks
LOGICAL, ALLOCATABLE :: LLBIP(:)              ! .T. if biperiodicisation must be performed
LOGICAL :: LLDEP2A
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

IFIELDS=SIZE(PDATA,2)

IF (IFIELDS > 0) THEN
  WRITE(NULOUT,'('' FPEZO2H('',A1,'')'')') CDCONF
  ALLOCATE(LLBIP(IFIELDS))
  IF (LDRAW) THEN
    LLBIP(:)=.TRUE. ! a great simplification ; or we should fetch info from fposhor
    IF (PRESENT(PDATA_DEP)) THEN
      IF (SIZE(PDATA_DEP,2) /= IFIELDS) THEN
        WRITE(NULOUT,'('' SIZE(PDATA,2) = '',I4,'' SIZE(PDATA_DEP,2) = '',I4)') &
         & IFIELDS,SIZE(PDATA_DEP,2)
        CALL ABOR1('FPEZO2H : INTERNAL ERROR PDATA/PDATA_DEP')
      ENDIF
      LLDEP2A=.TRUE.
      CALL FPEZONE(LLDEP2A,LLBIP,PDATA_DEP,IFIELDS,LDBOYD,PDATA)
    ELSE
      LLDEP2A=.FALSE.
      CALL FPEZONE(LLDEP2A,LLBIP,PDATA,IFIELDS,LDBOYD,PDATA)
    ENDIF
  ELSE
    IF (PRESENT(PDATA_DEP)) THEN
      CALL ABOR1('FPEZO2H : INTERNAL ERROR PDATA_DEP PRESENT WITH LDRAW=F')
    ENDIF
    SELECT CASE (CDCONF)
    CASE ('F')
      IFLD=NFPGT1
    CASE ('A')
      IFLD=NFPAUXB
    CASE ('B')
      IFLD=NFPDYNB
    CASE ('G')
      IFLD=NFPVT0
    CASE ('P')
      IFLD=NFPOSPHY
    CASE DEFAULT
      CALL ABOR1('FPEZO2H : UNKNOWN CONFIGURATION')
    END SELECT
    IF (IFLD /= IFIELDS) THEN
      WRITE(NULOUT,'('' SIZE(PDATA,2) = '',I4,'' IFLD = '',I4)') IFIELDS,IFLD
      CALL ABOR1('FPEZO2H : INTERNAL ERROR PDATA/CDCONF')
    ENDIF
    CALL SUEFPBIP(IFIELDS,CDCONF,LLBIP)
    IF (ANY(LLBIP(:))) THEN
      IFPROMA=SIZE(PDATA,1)
      IFPBLOCS=SIZE(PDATA,3)
      ALLOCATE(ZBUF(IFPROMA,IFIELDS,IFPBLOCS))
      DO JBLOC=1,IFPBLOCS
        IST=NFPSTART(JBLOC)
        IEND=NFPEND(JBLOC)
        CALL PREFPBIPOS(JBLOC,IST,IEND,IFIELDS,CDCONF,PDATA(:,:,JBLOC),ZBUF(:,:,JBLOC))
      ENDDO
      ALLOCATE(ZBUF2(IFPROMA,IFIELDS,IFPBLOCS))
      LLDEP2A=.FALSE.
      CALL FPEZONE(LLDEP2A,LLBIP,ZBUF,IFIELDS,LDBOYD,ZBUF2)
      DEALLOCATE(ZBUF)
      DO JBLOC=1,IFPBLOCS
        IST=NFPSTART(JBLOC)
        IEND=NFPEND(JBLOC)
        CALL POSFPBIPOS(YDSTA,IST,IEND,JBLOC,IFIELDS,CDCONF,ZBUF2(:,:,JBLOC),PDATA(:,:,JBLOC))
      ENDDO
      DEALLOCATE(ZBUF2)
    ENDIF
  ENDIF
  DEALLOCATE(LLBIP)
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPEZO2H',1,ZHOOK_HANDLE)
END SUBROUTINE FPEZO2H
