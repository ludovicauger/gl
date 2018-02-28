SUBROUTINE SUEFPBIP(YDCLIMO,KFPCLI,YDAFN,KFIELDS,KCOD,CDCONF,LDBIP,YDRQAUX)

!**** *SUEFPBIP: Set up the list of fields to be biperiodicised

!     Purpose.
!     --------
!          To set up the list of fields to be biperiodicised in order
!          to avoid useless computations.

!**   Interface.
!     ----------
!        *CALL* *SUEFPBIP(KFIELDS,CDCONF,LDBIP)*

!     Explicit arguments :
!     --------------------
!        KFPCLI  : climatology usage
!        KFIELDS : Number of fields in row
!        CDCONF - Configuration of work :
!                 'A' : dynamic fields / gp fields only
!                 'F' : dynamic fields / fitted fields only
!                 'B' : dynamic fields / all of them
!                 'G' : auxilary surface fields
!                 'P' : surface fields
!        LDBIP  : .TRUE. if the field should be biperiodicised

!     Implicit arguments :  See modules below
!     --------------------

!     Method.
!     -------
!        Use the subroutines for post-processing of physical fields.

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Ryad El Khatib
!      Original : 99-02-17 from G. Radnoti

!     Modifications.
!     --------------
!      R. El Khatib : 01-03-26 change IKIND to prevent unexpected abort
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad: 31-01-2007 Cleaning + adapt calls to FPCLIPHY and FPNILPHY
!      R. El Khatib 27-Sep-2013 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE TYPE_FPOSBUF, ONLY : FPOSBUF
USE YOMFP4L, ONLY : TRQFP
USE YOMAFN, ONLY : TAFN

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE (FPOSBUF),  INTENT(IN) :: YDCLIMO
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPCLI
TYPE (TAFN),  INTENT(IN) :: YDAFN
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOD(KFIELDS)
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF
LOGICAL           ,INTENT(OUT)   :: LDBIP(KFIELDS) 
TYPE(TRQFP), INTENT(IN), OPTIONAL :: YDRQAUX

!     ------------------------------------------------------------------

LOGICAL :: LLINTER
LOGICAL :: LLCLI(KFIELDS), LLNIL(KFIELDS)

INTEGER(KIND=JPIM) :: IEND, IPROMA, IST, JF, IAUX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "fpcliphy.intfb.h"
#include "fpnilphy.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEFPBIP',0,ZHOOK_HANDLE)
ASSOCIATE(YDRQCLI=>YDCLIMO%YRQPHY, GFP=>YDAFN%GFP, TFP=>YDAFN%TFP)

!     ------------------------------------------------------------------

!*       1.    SETUP DUMMY COMPUTATION ROWS
!              ----------------------------

IPROMA=1
IST=1
IEND=1
IAUX=0

LDBIP (:)=.TRUE.

!     ------------------------------------------------------------------

!        2.    DECIDE WHICH FIELDS TO BIPERIODICISE
!              ------------------------------------

LLCLI (:)=.FALSE.
IF (KFPCLI > 0) THEN
  CALL FPCLIPHY(YDRQCLI,GFP,KFIELDS,KCOD,IST,IEND,IPROMA,LDCLI=LLCLI)
ENDIF
LLNIL (:)=.FALSE.
SELECT CASE (CDCONF)
CASE ('G')
  LLINTER=.FALSE.
  CALL FPNILPHY(YDRQCLI,YDAFN,KFIELDS,KCOD,IST,IEND,IPROMA,IAUX,LLINTER,YDRQAUX=YDRQAUX,LDNIL=LLNIL)
  DO JF=1,KFIELDS
    LDBIP(JF)=.NOT.(LLNIL(JF).OR.LLCLI(JF))
  ENDDO
CASE ('P')
  DO JF=1,KFIELDS
    LDBIP(JF)=.NOT.(LLNIL(JF).OR.LLCLI(JF))
  ENDDO
CASE DEFAULT
  CALL ABOR1('SUEFPBIP : UNKNOWN CONFIGURATION')
END SELECT

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEFPBIP',1,ZHOOK_HANDLE)
END SUBROUTINE SUEFPBIP
