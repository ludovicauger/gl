SUBROUTINE POSFPBIPOS(YDEPHY,YDPHY,YDPHY1,KST,KEND,KFPROMA,LDFPOSHOR,KBLOCK,KFIELDS,CDCONF,PBUFIN,PDATA)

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
!                 'A' : gridoint dynamic fields
!                 'F' : spectrally fitted dynamic fields
!                 'B' : all dynamic fields
!                 'G' : auxilary surface fields
!                 'P' : surface fields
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

USE YOMFPC   , ONLY : NFPCLI
USE YOMRFPB  , ONLY : RFPBUF
USE YOMPFPB  , ONLY : GFPBUF
USE YOMRFPDS , ONLY : NFPVSO
USE PTRFPB2  , ONLY : NFPVT0

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TEPHY)       ,INTENT(IN)    :: YDEPHY
TYPE(TPHY)        ,INTENT(IN)    :: YDPHY
TYPE(TPHY1)       ,INTENT(IN)    :: YDPHY1
INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPROMA
LOGICAL           ,INTENT(IN)    :: LDFPOSHOR
INTEGER(KIND=JPIM),INTENT(IN)    :: KBLOCK 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PBUFIN(:,:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDATA(:,:)

!     ------------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: ZAUX(:,:)   ! auxilary surface fields

LOGICAL :: LLAUX                   ! .T. if auxilary row at disposal
LOGICAL :: LLINTER

INTEGER(KIND=JPIM) :: IFPLAKE, JI, JF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "fpcliphy.intfb.h"
#include "fpcordyn.intfb.h"
#include "fpcorphy.intfb.h"
#include "fpnilphy.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('POSFPBIPOS',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1. Preparations

IFPLAKE=0
!     ------------------------------------------------------------------

!*       2. Read fields, correct them and write back

SELECT CASE (CDCONF)

CASE ('A','B')

  CALL FPCORDYN(KFIELDS,KST,KEND,PBUFIN,KFPROMA,CDCONF=CDCONF)
  DO JF=1,KFIELDS
    DO JI=KST,KEND
      PDATA(JI,JF)=PBUFIN(JI,JF)
    ENDDO
  ENDDO

CASE ('F')

  CALL FPCORDYN(KFIELDS,KST,KEND,PBUFIN,KFPROMA,CDCONF=CDCONF)
  DO JF=1,KFIELDS
    DO JI=KST,KEND
      PDATA(JI,JF)=PBUFIN(JI,JF)
    ENDDO
  ENDDO

CASE ('G')

  ALLOCATE(ZAUX(KFPROMA,NFPVT0))
  ! Use climatology if present
  IF (NFPCLI > 0) THEN
    CALL FPCLIPHY(KFIELDS,KST,KEND,KFPROMA,NFPVSO,PCLI=RFPBUF(:,:,KBLOCK),PROW=PBUFIN)
  ENDIF
  LLAUX=.FALSE.
  CALL FPCORPHY(YDEPHY,YDPHY,YDPHY1,KST,KEND,KFPROMA,LDFPOSHOR,KFIELDS,IFPLAKE,NFPCLI,PBUFIN,NFPVT0,ZAUX,NFPVSO,&
   & RFPBUF(:,:,KBLOCK),LLAUX,LDALT=.FALSE.)
  DEALLOCATE(ZAUX)
  DO JF=1,KFIELDS
    DO JI=KST,KEND
      PDATA(JI,JF)=PBUFIN(JI,JF)
    ENDDO
  ENDDO

CASE ('P')

  ! Use climatology if present
  IF (NFPCLI > 0) THEN
    CALL FPCLIPHY(KFIELDS,KST,KEND,KFPROMA,NFPVSO,PCLI=RFPBUF(:,:,KBLOCK),PROW=PBUFIN)
  ENDIF
  ! Use auxilary row if present
  IF (NFPVT0 > 0) THEN
    LLINTER=.FALSE.
    CALL FPNILPHY(KFIELDS,KST,KEND,KFPROMA,NFPVT0,LLINTER,PAUX=GFPBUF(:,:,KBLOCK),&
     & PROW=PBUFIN)
    LLAUX=.TRUE.
    CALL FPCORPHY(YDEPHY,YDPHY,YDPHY1,KST,KEND,KFPROMA,LDFPOSHOR,KFIELDS,IFPLAKE,NFPCLI,PBUFIN,NFPVT0,GFPBUF(:,:,KBLOCK),NFPVSO,&
     & RFPBUF(:,:,KBLOCK),LLAUX,LDALT=.FALSE.)
  ELSE
    ALLOCATE(ZAUX(KFPROMA,NFPVT0))
    LLAUX=.FALSE.
    CALL FPCORPHY(YDEPHY,YDPHY,YDPHY1,KST,KEND,KFPROMA,LDFPOSHOR,KFIELDS,IFPLAKE,NFPCLI,PBUFIN,NFPVT0,ZAUX,NFPVSO,&
     & RFPBUF(:,:,KBLOCK),LLAUX,LDALT=.FALSE.)
    DEALLOCATE(ZAUX)
  ENDIF
  DO JF=1,KFIELDS
    DO JI=KST,KEND
      PDATA(JI,JF)=PBUFIN(JI,JF)
    ENDDO
  ENDDO
      
CASE DEFAULT

  CALL ABOR1('POSFPBIPOS : UNKNOWN CONFIGURATION')

END SELECT

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('POSFPBIPOS',1,ZHOOK_HANDLE)
END SUBROUTINE POSFPBIPOS
