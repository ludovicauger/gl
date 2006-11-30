SUBROUTINE SUEFPBIP(LDAUX,LDBIP)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PTRFPB2  , ONLY : NFPVT0
USE YOMRFPDS , ONLY : NRFPOS
USE YOMFPC   , ONLY : NFPCLI
USE YOMFPDIM , ONLY : NFPBFOUT

#ifdef DOC

!**** *SUEFPBIP: Set up the list of fields to be biperiodicised

!     Purpose.
!     --------
!          To set up the list of fields to be biperiodicised in order
!          to avoid useless computations.

!**   Interface.
!     ----------
!        *CALL* *SUEFPBIP(LDAUX,LDBIP)*

!     Explicit arguments :
!     --------------------
!        LDAUX : .TRUE. if secondary buffer list to setup
!        LDBIP  : .TRUE. if the field should be biperiodicised

!     Implicit arguments :  See modules above
!     --------------------

!     Method.
!     -------
!        Use the subroutines for post-processing of physical fields
!        with one dummy word length for rows.

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib

!     Modifications.
!     --------------
!        Original : 99-02-17 from G. Radnoti (FPEZO2H)
!    Ryad El Khatib 00-04-13 - IKIND for fpnilphy
!    Ryad El Khatib 00-08-23 - CFPVT0
!    R. El Khatib : 00-08-18 derived type
!    R. El Khatib : 01-03-26 change IKIND to prevent unexpected abort
!    R. El Khatib : 03-04-17 Fullpos improvments
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

LOGICAL           ,INTENT(IN)    :: LDAUX 
LOGICAL           ,INTENT(OUT)   :: LDBIP(NFPBFOUT) 
REAL(KIND=JPRB), ALLOCATABLE :: ZROW(:,:), ZCLI(:,:), ZAUX(:,:)
LOGICAL :: LLINTER
LOGICAL :: LLCLI(NFPBFOUT), LLNIL(NFPBFOUT)

INTEGER(KIND=JPIM) :: IEND, IPROMA, IST, J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fpcliphy.intfb.h"
#include "fpnilphy.intfb.h"

!     ------------------------------------------------------------------

!*       1.    SETUP DUMMY COMPUTATION ROWS
!              ----------------------------

IF (LHOOK) CALL DR_HOOK('SUEFPBIP',0,ZHOOK_HANDLE)
IPROMA=1
IST=1
IEND=1

LDBIP (:)=.TRUE.
ALLOCATE(ZROW(IPROMA,NFPBFOUT))
ZROW(:,:)=0.0_JPRB

!        2.    DECIDE WHICH FIELDS TO BIPERIODICISE
!              ------------------------------------

LLCLI (:)=.FALSE.
IF (NFPCLI > 0) THEN
  ALLOCATE(ZCLI(IPROMA,NRFPOS))
  ZCLI(:,:)=0.0_JPRB
  CALL FPCLIPHY(NFPBFOUT,IST,IEND,ZROW,IPROMA,LLCLI,ZCLI,NRFPOS)
  DEALLOCATE(ZCLI)
ENDIF

LLNIL (:)=.FALSE.
IF (.NOT.LDAUX .AND. NFPVT0 > 0) THEN
  ALLOCATE(ZAUX(IPROMA,NFPVT0))
  ZAUX(:,:)=0.0_JPRB
  LLINTER=.FALSE.
  CALL FPNILPHY(NFPBFOUT,IST,IEND,ZROW,IPROMA,LLNIL,ZAUX,NFPVT0,LLINTER)
  DEALLOCATE(ZAUX)
ENDIF

DO J=1,NFPBFOUT
  LDBIP(J)=.NOT.(LLNIL(J).OR.LLCLI(J))
ENDDO

DEALLOCATE(ZROW)

IF (LHOOK) CALL DR_HOOK('SUEFPBIP',1,ZHOOK_HANDLE)
END SUBROUTINE SUEFPBIP
