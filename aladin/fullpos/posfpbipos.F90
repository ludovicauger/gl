SUBROUTINE POSFPBIPOS(KST,KEND,KBLOCK,KFIELDS,CDCONF,PBUFIN)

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
!        PBUFIN : input data to correct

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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPC   , ONLY : NFPCLI   ,NFPLAKE
USE YOMDFPB  , ONLY : HFPBUF
USE YOMRFPB  , ONLY : RFPBUF
USE YOMPFPB  , ONLY : GFPBUF
USE YOMOMPDIST ,ONLY : GPP
USE YOMFPSC2 , ONLY : NFPROMA
USE YOMRFPDS , ONLY : NRFPOS
USE PTRFPB2  , ONLY : NFPVT0

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
INTEGER(KIND=JPIM),INTENT(IN)    :: KBLOCK 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PBUFIN(:,:)

!     ------------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: ZAUX(:,:)   ! auxilary surface fields

LOGICAL :: LLAUX                   ! .T. if auxilary row at disposal
LOGICAL :: LLINTER

INTEGER(KIND=JPIM) :: IFPLAKE, IBLOC, JI, JF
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

! Dirty trick indeed : FPLAKE should not be called inside FPCORPHY !
IFPLAKE=NFPLAKE
NFPLAKE=0
IBLOC=0
!     ------------------------------------------------------------------

!*       2. Read fields, correct them and write back

SELECT CASE (CDCONF)

CASE ('A','B')

  IF (SIZE(PBUFIN,1) /= SIZE(HFPBUF,1)) CALL ABOR1('POSFPBIPOS : INTERNAL ERROR PBUFIN/HFPBUF')
  CALL FPCORDYN(KFIELDS,KST,KEND,PBUFIN,NFPROMA,CDCONF=CDCONF)
  DO JF=1,KFIELDS
    DO JI=KST,KEND
      HFPBUF(JI,JF,KBLOCK)=PBUFIN(JI,JF)
    ENDDO
  ENDDO

CASE ('F')

  IF (SIZE(PBUFIN,2) /= SIZE(GPP,2)) CALL ABOR1('POSFPBIPOS : INTERNAL ERROR PBUFIN/GPP')
  CALL FPCORDYN(KFIELDS,KST,KEND,PBUFIN,NFPROMA,CDCONF=CDCONF)
  DO JF=1,KFIELDS
    DO JI=KST,KEND
      GPP(JI,JF,KBLOCK)=PBUFIN(JI,JF)
    ENDDO
  ENDDO

CASE ('G')

  IF (SIZE(PBUFIN,1) /= SIZE(GFPBUF,1)) CALL ABOR1('POSFPBIPOS : INTERNAL ERROR PBUFIN/GFPBUF')
  ALLOCATE(ZAUX(NFPROMA,NFPVT0))
  ! Use climatology if present
  IF (NFPCLI > 0) THEN
    CALL FPCLIPHY(KFIELDS,KST,KEND,NFPROMA,NRFPOS,PCLI=RFPBUF(:,:,KBLOCK),PROW=PBUFIN)
  ENDIF
  LLAUX=.FALSE.
  CALL FPCORPHY(IBLOC,KST,KEND,NFPROMA,KFIELDS,PBUFIN,NFPVT0,ZAUX,NRFPOS, &
   & RFPBUF(:,:,KBLOCK),LLAUX,LDALT=.FALSE.)  
  DEALLOCATE(ZAUX)
  DO JF=1,KFIELDS
    DO JI=KST,KEND
      GFPBUF(JI,JF,KBLOCK)=PBUFIN(JI,JF)
    ENDDO
  ENDDO

CASE ('P')

  IF (SIZE(PBUFIN,1) /= SIZE(HFPBUF,1)) CALL ABOR1('POSFPBIPOS : INTERNAL ERROR PBUFIN/HFPBUF')
  ! Use climatology if present
  IF (NFPCLI > 0) THEN
    CALL FPCLIPHY(KFIELDS,KST,KEND,NFPROMA,NRFPOS,PCLI=RFPBUF(:,:,KBLOCK),PROW=PBUFIN)
  ENDIF
  ! Use auxilary row if present
  IF (NFPVT0 > 0) THEN
    LLINTER=.FALSE.
    CALL FPNILPHY(KFIELDS,KST,KEND,NFPROMA,NFPVT0,LLINTER,PAUX=GFPBUF(:,:,KBLOCK), &
     & PROW=PBUFIN)
    LLAUX=.TRUE.
    CALL FPCORPHY(IBLOC,KST,KEND,NFPROMA,KFIELDS,PBUFIN,NFPVT0,GFPBUF(:,:,KBLOCK),NRFPOS, &
     & RFPBUF(:,:,KBLOCK),LLAUX,LDALT=.FALSE.)  
  ELSE
    ALLOCATE(ZAUX(NFPROMA,NFPVT0))
    LLAUX=.FALSE.
    DEALLOCATE(ZAUX)
    CALL FPCORPHY(IBLOC,KST,KEND,NFPROMA,KFIELDS,PBUFIN,NFPVT0,ZAUX,NRFPOS, &
     & RFPBUF(:,:,KBLOCK),LLAUX,LDALT=.FALSE.)  
  ENDIF
  DO JF=1,KFIELDS
    DO JI=KST,KEND
      HFPBUF(JI,JF,KBLOCK)=PBUFIN(JI,JF)
    ENDDO
  ENDDO
      
CASE DEFAULT

  CALL ABOR1('POSFPBIPOS : UNKNOWN CONFIGURATION')

END SELECT

NFPLAKE=IFPLAKE
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('POSFPBIPOS',1,ZHOOK_HANDLE)
END SUBROUTINE POSFPBIPOS
