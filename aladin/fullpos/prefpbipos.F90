SUBROUTINE PREFPBIPOS(YDCLIMO,PWSXI,PWDXI,YDNAMFPSCI,YDAFN,YDML_PHY_MF,KBLOC,KST,KEND,KFPROMA,LDFPOSHOR,KFIELDS,KCOD,CDCONF, &
 & PDATA,PBUF,YDAUX)

!**** *PREFPBIPOS*  - Prepare to fill biperiodicisation buffer (Aladin-Fullpos)

!     PURPOSE.
!     --------

!      To extract the necessary fields to fill the buffer
!      which contains the fields to be biperiodicised.

!**   INTERFACE.
!     ----------
!       *CALL* *PREFPBIPOS(...)*

!        EXPLICIT ARGUMENTS
!        ------------------
!        KBLOC   : bloc number
!        KST     : start index in row
!        KEND    : end index in row
!       KFPROMA : maximum number of gridpoint in row
!       LDFPOSHOR: .TRUE. if actual horizontal interpolations
!        KFIELDS : number of fields
!        CDCONF  : Configuration of work
!                 'B' : all dynamic fields
!                 'G' : auxilary surface fields
!                 'P' : surface fields
!        PDATA   : Input data
!        PBUF    : Input biperiodicization buffer

!        IMPLICIT ARGUMENTS
!        ------------------
!          See above USE

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!     Calls FPFILLB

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
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib 31-Aug-2012 new E-zone management
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!      R. El Khatib 27-Sep-2013 Cleaning
!     ------------------------------------------------------------------

USE MODEL_PHYSICS_MF_MOD , ONLY : MODEL_PHYSICS_MF_TYPE
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE TYPE_FPOSBUF, ONLY : FPOSBUF
USE YOMAFN   , ONLY : TAFN
USE YOMFPC   , ONLY : TNAMFPSCI

!     ------------------------------------------------------------------

IMPLICIT NONE
  
TYPE (FPOSBUF),  INTENT(IN) :: YDCLIMO
REAL(KIND=JPRB)   ,INTENT(IN)  :: PWSXI
REAL(KIND=JPRB)   ,INTENT(IN)  :: PWDXI
TYPE (TNAMFPSCI),  INTENT(IN) :: YDNAMFPSCI
TYPE (TAFN)       ,INTENT(IN)  :: YDAFN
TYPE(MODEL_PHYSICS_MF_TYPE),INTENT(IN):: YDML_PHY_MF
INTEGER(KIND=JPIM),INTENT(IN)  :: KBLOC
INTEGER(KIND=JPIM),INTENT(IN)  :: KST 
INTEGER(KIND=JPIM),INTENT(IN)  :: KEND
INTEGER(KIND=JPIM),INTENT(IN)  :: KFPROMA
LOGICAL           ,INTENT(IN)  :: LDFPOSHOR
INTEGER(KIND=JPIM),INTENT(IN)  :: KFIELDS
INTEGER(KIND=JPIM),INTENT(IN)  :: KCOD(KFIELDS)
CHARACTER(LEN=1)  ,INTENT(IN)  :: CDCONF 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PDATA(:,:)
REAL(KIND=JPRB)   ,INTENT(OUT) :: PBUF(:,:) 
TYPE (FPOSBUF)    ,INTENT(IN), OPTIONAL :: YDAUX

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IAUX

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "fpfillb.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREFPBIPOS',0,ZHOOK_HANDLE)
ASSOCIATE(RFPBUF=>YDCLIMO%FPBUF, YDRQCLI=>YDCLIMO%YRQPHY)
!     ------------------------------------------------------------------

!     2. Read input fields & fields codes

SELECT CASE (CDCONF)

CASE ('B') ! Dynamics / gp fields

  IAUX=0
  CALL FPFILLB(YDRQCLI,YDNAMFPSCI,YDAFN,YDML_PHY_MF,KST,KEND,KFPROMA,LDFPOSHOR,PDATA(:,:),KCOD,RFPBUF(:,:,KBLOC),PWSXI,PWDXI, &
   & CDCONF,KFIELDS,PBUF(:,:),IAUX)

CASE DEFAULT ! surface fields
    
  IF (PRESENT(YDAUX)) THEN
    IAUX=YDAUX%YRQPHY%NFIELDG
    CALL FPFILLB(YDRQCLI,YDNAMFPSCI,YDAFN,YDML_PHY_MF,KST,KEND,KFPROMA,LDFPOSHOR,PDATA(:,:),KCOD,RFPBUF(:,:,KBLOC),PWSXI,PWDXI, &
     & CDCONF,KFIELDS,PBUF(:,:),YDAUX%YRQPHY%NFIELDG,YDAUX%YRQPHY,YDAUX%FPBUF(:,:,KBLOC))
  ELSE
    IAUX=0
    CALL FPFILLB(YDRQCLI,YDNAMFPSCI,YDAFN,YDML_PHY_MF,KST,KEND,KFPROMA,LDFPOSHOR,PDATA(:,:),KCOD,RFPBUF(:,:,KBLOC),PWSXI,PWDXI, &
     & CDCONF,KFIELDS,PBUF(:,:),IAUX)
  ENDIF

END SELECT

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('PREFPBIPOS',1,ZHOOK_HANDLE)
END SUBROUTINE PREFPBIPOS
