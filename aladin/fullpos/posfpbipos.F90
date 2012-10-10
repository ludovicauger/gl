SUBROUTINE POSFPBIPOS(KBLOCK,KFIELDS,CDCONF,PBUFIN,KSTABUF)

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
!        KSTABUF : Start adress in input buffer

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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPC   , ONLY : NFPCLI   ,NFPLAKE
USE YOMDFPB  , ONLY : HFPBUF  ,NSTAHFPB
USE YOMRFPB  , ONLY : RFPBUF  ,NSTARFPB
USE YOMPFPB  , ONLY : GFPBUF  ,NSTAGFPB
USE YOMOMPDIST ,ONLY : GPP
USE YOMFPSC2 , ONLY : NFPROMA  ,NFPSTART   ,NFPEND
USE YOMRFPDS , ONLY : NRFPOS
USE PTRFPB2  , ONLY : NFPVT0

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KBLOCK 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBUFIN(:)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZROWE(NFPROMA,KFIELDS) ! output fields
REAL(KIND=JPRB), ALLOCATABLE :: ZCLI(:,:)   ! output climatology & geometry
REAL(KIND=JPRB), ALLOCATABLE :: ZAUX(:,:)   ! auxilary surface fields

LOGICAL :: LLAUX                   ! .T. if auxilary row at disposal
LOGICAL :: LLINTER

INTEGER(KIND=JPIM) :: IEND, IST, IFPLAKE, IBLOC, JI, JF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "fpcliphy.intfb.h"
#include "fpcordyn.intfb.h"
#include "fpcorphy.intfb.h"
#include "fpnilphy.intfb.h"
#include "sc2rdgfp.intfb.h"
#include "sc2wrgfp.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('POSFPBIPOS',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1. Preparations

IST =NFPSTART(KBLOCK)
IEND=NFPEND(KBLOCK)

! Dirty trick indeed : FPLAKE should not be called inside FPCORPHY !
IFPLAKE=NFPLAKE
NFPLAKE=0
IBLOC=0
!     ------------------------------------------------------------------

!*       2. Read fields, correct them and write back

CALL SC2RDGFP(NFPROMA,KFIELDS,PBUFIN,KSTABUF,IST,IEND,ZROWE)

SELECT CASE (CDCONF)

CASE ('A','B')

  IF (SIZE(PBUFIN,1) /= SIZE(HFPBUF,1)) CALL ABOR1('POSFPBIPOS : INTERNAL ERROR PBUFIN/HFPBUF')
  CALL FPCORDYN(KFIELDS,IST,IEND,ZROWE,NFPROMA,CDCONF=CDCONF)
  CALL SC2WRGFP(NFPROMA,KFIELDS,HFPBUF,NSTAHFPB(KBLOCK),IST,IEND,ZROWE)

CASE ('F')

  IF (SIZE(ZROWE,2) /= SIZE(GPP,2)) CALL ABOR1('POSFPBIPOS : INTERNAL ERROR PBUFIN/GPP')
  CALL FPCORDYN(KFIELDS,IST,IEND,ZROWE,NFPROMA,CDCONF=CDCONF)
  DO JF=1,KFIELDS
    DO JI=IST,IEND
      GPP(JI,JF,KBLOCK)=ZROWE(JI,JF)
    ENDDO
  ENDDO

CASE ('G')

  IF (SIZE(PBUFIN,1) /= SIZE(GFPBUF,1)) CALL ABOR1('POSFPBIPOS : INTERNAL ERROR PBUFIN/GFPBUF')
  ALLOCATE(ZCLI(NFPROMA,NRFPOS))
  ALLOCATE(ZAUX(NFPROMA,NFPVT0))
  ! Use climatology if present
  IF (NFPCLI > 0) THEN
    CALL SC2RDGFP(NFPROMA,NRFPOS,RFPBUF,NSTARFPB(KBLOCK),IST,IEND,ZCLI)
    CALL FPCLIPHY(KFIELDS,IST,IEND,NFPROMA,NRFPOS,PCLI=ZCLI,PROW=ZROWE)
  ENDIF
  LLAUX=.FALSE.
  CALL FPCORPHY(IBLOC,IST,IEND,NFPROMA,KFIELDS,ZROWE,NFPVT0,ZAUX,NRFPOS, &
   & ZCLI,LLAUX,LDALT=.FALSE.)  
  DEALLOCATE(ZAUX)
  DEALLOCATE(ZCLI)
  CALL SC2WRGFP(NFPROMA,KFIELDS,GFPBUF,NSTAGFPB(KBLOCK),IST,IEND,ZROWE)

CASE ('P')

  IF (SIZE(PBUFIN,1) /= SIZE(HFPBUF,1)) CALL ABOR1('POSFPBIPOS : INTERNAL ERROR PBUFIN/HFPBUF')
  ALLOCATE(ZCLI(NFPROMA,NRFPOS))
  ALLOCATE(ZAUX(NFPROMA,NFPVT0))
  ! Use climatology if present
  IF (NFPCLI > 0) THEN
    CALL SC2RDGFP(NFPROMA,NRFPOS,RFPBUF,NSTARFPB(KBLOCK),IST,IEND,ZCLI)
    CALL FPCLIPHY(KFIELDS,IST,IEND,NFPROMA,NRFPOS,PCLI=ZCLI,PROW=ZROWE)
  ENDIF
  ! Use auxilary row if present
  IF (NFPVT0 > 0) THEN
    CALL SC2RDGFP(NFPROMA,NFPVT0,GFPBUF,NSTAGFPB(KBLOCK),IST,IEND,ZAUX)
    LLINTER=.FALSE.
    CALL FPNILPHY(KFIELDS,IST,IEND,NFPROMA,NFPVT0,LLINTER,PAUX=ZAUX, &
     & PROW=ZROWE)
    LLAUX=.TRUE.
  ELSE
    LLAUX=.FALSE.
  ENDIF
  CALL FPCORPHY(IBLOC,IST,IEND,NFPROMA,KFIELDS,ZROWE,NFPVT0,ZAUX,NRFPOS, &
   & ZCLI,LLAUX,LDALT=.FALSE.)  
  DEALLOCATE(ZAUX)
  DEALLOCATE(ZCLI)
  CALL SC2WRGFP(NFPROMA,KFIELDS,HFPBUF,NSTAHFPB(KBLOCK),IST,IEND,ZROWE)
      
CASE DEFAULT

  CALL ABOR1('POSFPBIPOS : UNKNOWN CONFIGURATION')

END SELECT

NFPLAKE=IFPLAKE
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('POSFPBIPOS',1,ZHOOK_HANDLE)
END SUBROUTINE POSFPBIPOS
