SUBROUTINE POSFPBIPOS(YDQTYPE,YDCLIMO,PWSXI,PWDXI,YDNAMFPSCI,YDAFN,YDEPHY,YDPHY,YDPHY1,KST,KEND,KFPROMA,LDFPOSHOR,KBLOCK,KFIELDS,KCOD, &
 & CDCONF,PBUFIN,PDATA,YDAUX)

!**** *POSFPBIPOS*  - Reads biperiodicized fields , correct them
!                  and writes back to final buffer.

!**   INTERFACE.
!     ----------
!       *CALL* *POSFPBIPOS(KBLOCK,CDCONF)*

!     EXPLICIT ARGUMENTS
!     --------------------
!        KBLOCK : working block number
!        KFIELDS: number of fields
!        CDCONF  : configuration of work
!                 'B' : all dynamic fields ; else surface fields
!        PBUFIN : input buffer to correct
!        PDATA : output data

!     IMPLICIT ARGUMENTS
!     ------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!       Calls FPNILPHY,FPCORPHY,FPCLIPHY,FPCORDYN

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      G. Radnoti
!      980909 ORIGINAL

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-03-26 change IKIND to prevent unexpected abort
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad: 31-01-2007 Cleaning + adapt calls to FPCLIPHY and FPNILPHY
!      R. El Khatib 31-Aug-2012 new E-zone management
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!      R. El Khatib 27-Sep-2013 Cleaning
!     ------------------------------------------------------------------

USE YOEPHY   , ONLY : TEPHY
USE YOMPHY   , ONLY : TPHY
USE YOMPHY1  , ONLY : TPHY1
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE TYPE_FPOSBUF, ONLY : FPOSBUF
USE YOMFP4L, ONLY : TRQFP
USE YOMAFN   , ONLY : TAFN
USE YOMFPC   , ONLY : TNAMFPSCI
USE TYPE_FPRQDYNS, ONLY : TYPE_FPRQDYN

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE (TYPE_FPRQDYN),  INTENT(IN) :: YDQTYPE
TYPE (FPOSBUF)    ,INTENT(IN)    :: YDCLIMO
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWSXI
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWDXI
TYPE(TNAMFPSCI)   ,INTENT(IN)    :: YDNAMFPSCI
TYPE(TAFN)        ,INTENT(IN)    :: YDAFN
TYPE(TEPHY)       ,INTENT(IN)    :: YDEPHY
TYPE(TPHY)        ,INTENT(IN)    :: YDPHY
TYPE(TPHY1)       ,INTENT(IN)    :: YDPHY1
INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPROMA
LOGICAL           ,INTENT(IN)    :: LDFPOSHOR
INTEGER(KIND=JPIM),INTENT(IN)    :: KBLOCK 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOD(KFIELDS)
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PBUFIN(:,:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDATA(:,:)
TYPE (FPOSBUF)    ,INTENT(IN), OPTIONAL    :: YDAUX

!     ------------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: ZAUX(:,:)   ! auxilary surface fields

LOGICAL :: LLINTER
TYPE (TNAMFPSCI) :: YLNAMFPSCI
INTEGER(KIND=JPIM) :: JF, IAUX
TYPE (TRQFP) :: YLRQAUX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "fpcliphy.intfb.h"
#include "fpcordyn.intfb.h"
#include "fpcorphy.intfb.h"
#include "fpnilphy.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('POSFPBIPOS',0,ZHOOK_HANDLE)
ASSOCIATE(NFPVT0=>YDAUX%YRQPHY%NFIELDG, YDRQCLI=>YDCLIMO%YRQPHY, &
 & RFPBUF=>YDCLIMO%FPBUF, NFPVSO=>YDCLIMO%YRQPHY%NFIELDG, &
 & GFP=>YDAFN%GFP, YDTFP=>YDAFN%TFP, NFPCLI=>YDNAMFPSCI%NFPCLI)

!     ------------------------------------------------------------------

!*       1. Preparations

YLNAMFPSCI=YDNAMFPSCI
YLNAMFPSCI%NFPLAKE=0
!     ------------------------------------------------------------------

!*       2. Read fields, correct them and write back

SELECT CASE (CDCONF)

CASE ('B')

  CALL FPCORDYN(YDQTYPE,YLNAMFPSCI,YDTFP,KFIELDS,KST,KEND,PBUFIN,KFPROMA,CDCONF=CDCONF)

CASE DEFAULT

  ! Use climatology if present
  IF (NFPCLI > 0) THEN
    CALL FPCLIPHY(YDRQCLI,GFP,KFIELDS,KCOD,KST,KEND,KFPROMA,PCLI=RFPBUF(:,:,KBLOCK),PROW=PBUFIN)
  ENDIF
  ! Use auxilary row if present
  IF (PRESENT(YDAUX)) THEN
    LLINTER=.FALSE.
    CALL FPNILPHY(YDRQCLI,YDAFN,KFIELDS,KCOD,KST,KEND,KFPROMA,NFPVT0,LLINTER, &
     & YDRQAUX=YDAUX%YRQPHY,PAUX=YDAUX%FPBUF(:,:,KBLOCK),PROW=PBUFIN)
    CALL FPCORPHY(YDRQCLI,YLNAMFPSCI,YDAFN,YDEPHY,YDPHY,YDPHY1,KST,KEND,KFPROMA,LDFPOSHOR,KFIELDS,KCOD,PBUFIN, &
     & NFPVT0,YDAUX%FPBUF(:,:,KBLOCK),YDAUX%YRQPHY,NFPVSO,RFPBUF(:,:,KBLOCK),PWSXI,PWDXI,LDALT=.FALSE.)
  ELSE
    IAUX=0
    ALLOCATE(ZAUX(0,0))
    CALL FPCORPHY(YDRQCLI,YLNAMFPSCI,YDAFN,YDEPHY,YDPHY,YDPHY1,KST,KEND,KFPROMA,LDFPOSHOR,KFIELDS,KCOD,PBUFIN, &
     & IAUX,ZAUX,YLRQAUX,NFPVSO,RFPBUF(:,:,KBLOCK),PWSXI,PWDXI,LDALT=.FALSE.)
    DEALLOCATE(ZAUX)
  ENDIF
      
END SELECT

DO JF=1,KFIELDS
  PDATA(KST:KEND,JF)=PBUFIN(KST:KEND,JF)
ENDDO
!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('POSFPBIPOS',1,ZHOOK_HANDLE)
END SUBROUTINE POSFPBIPOS
