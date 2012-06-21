SUBROUTINE SUEFPBIP(LDAUX,LDBIP)

#include "tsmbkind.h"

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
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

LOGICAL, INTENT(IN)  :: LDAUX
LOGICAL, INTENT(OUT) :: LDBIP(NFPBFOUT)

REAL_B, ALLOCATABLE :: ZROW(:,:), ZCLI(:,:), ZAUX(:,:)
LOGICAL :: LLINTER
LOGICAL :: LLCLI(NFPBFOUT), LLNIL(NFPBFOUT)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IPROMA, IST, J

!     ------------------------------------------------------------------

!*       1.    SETUP DUMMY COMPUTATION ROWS
!              ----------------------------

IPROMA=1
IST=1
IEND=1

LDBIP (:)=.TRUE.
ALLOCATE(ZROW(IPROMA,NFPBFOUT))
ZROW(:,:)=_ZERO_

!        2.    DECIDE WHICH FIELDS TO BIPERIODICISE
!              ------------------------------------


LLCLI (:)=.FALSE.
IF (NFPCLI > 0) THEN
  ALLOCATE(ZCLI(IPROMA,NRFPOS))
  ZCLI(:,:)=_ZERO_
  CALL FPCLIPHY(NFPBFOUT,IST,IEND,ZROW,IPROMA,LLCLI,ZCLI,NRFPOS)
  DEALLOCATE(ZCLI)
ENDIF

LLNIL (:)=.FALSE.
IF (.NOT.LDAUX .AND. NFPVT0 > 0) THEN
  ALLOCATE(ZAUX(IPROMA,NFPVT0))
  ZAUX(:,:)=_ZERO_
  LLINTER=.FALSE.
  CALL FPNILPHY(NFPBFOUT,IST,IEND,ZROW,IPROMA,LLNIL,ZAUX,NFPVT0,LLINTER)
  DEALLOCATE(ZAUX)
ENDIF

DO J=1,NFPBFOUT
  LDBIP(J)=.NOT.(LLNIL(J).OR.LLCLI(J))
ENDDO

DEALLOCATE(ZROW)

RETURN
END SUBROUTINE SUEFPBIP
