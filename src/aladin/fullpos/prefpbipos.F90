SUBROUTINE PREFPBIPOS(KBLOC,CDCONF,PBUF,KLEN,KSTABUF)

!**** *PREFPBIPOS*  - Prepare to fill biperiodicisation buffer (Aladin-Fullpos)

!     PURPOSE.
!     --------

!      To extract the necessary fields to fill the buffer
!      which contains the fields to be biperiodicised.

!**   INTERFACE.
!     ----------
!       *CALL* *PREFPBIPOS(KBLOC,CDCONF,PBUF,KLEN,KSTABUF)*

!        EXPLICIT ARGUMENTS
!        ------------------
!        KBLOC   : block index
!        CDCONF  : Configuration of work
!        PBUF    : Input buffer
!        KLEN    : Input buffer length
!        KSTABUF : Start adress in input buffer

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
!        G. Radnoti

!     MODIFICATIONS.
!     --------------
!        980909 ORIGINAL
!        R. El Khatib : 99-02-18 interface
!        R. Randriamampianina 00-11-02 remove two arguments KIO.. and LDIO..
!        R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 03-04-17 Fullpos improvments
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPDIM , ONLY : NFPBFOUT
USE PTRFPB2  , ONLY : NFPVT0
USE YOMFPSC2 , ONLY : NFPROMA  ,NFPSTART ,NFPEND
USE YOMRFPDS , ONLY : NRFPOS
USE YOMDFPB  , ONLY : HFPBUF   ,NSTAHFPB
USE YOMRFPB  , ONLY : RFPBUF   ,NSTARFPB
USE YOMPFPB  , ONLY : GFPBUF   ,NSTAGFPB
USE YOMFPC   , ONLY : NFPCLI
USE PTRFP4   , ONLY : YRQGFP
USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN  ,NFPTRDYN

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBLOC 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBUF(KLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZAUX(NFPROMA,NFPVT0)   ! row of auxilary fields
REAL(KIND=JPRB) :: ZCLI(NFPROMA,NRFPOS)   ! row of climatological fields
REAL(KIND=JPRB) :: ZROW(NFPROMA,NFPBFOUT) ! row of post-processed fields
REAL(KIND=JPRB) :: ZEGP(NFPROMA,NFPBFOUT) ! row of fields to biperiodicize

INTEGER(KIND=JPIM) :: IEND, IST, JF, IPTR, IJ, JL

INTEGER(KIND=JPIM) :: ICOD(NFPBFOUT)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "fpfillb.intfb.h"
#include "sc2rdgfp.intfb.h"
#include "sc2wrgfp.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREFPBIPOS',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!     1. Preparations

IST =NFPSTART(KBLOC)
IEND=NFPEND  (KBLOC)

!     2. Read input fields & fields codes

SELECT CASE (CDCONF)

CASE ('A') ! Dynamics

  IPTR=0
  DO JF=1,NFPOSDYN
    IJ=NFPTRDYN(JF)
    DO JL=1,QFPTYPE%ILEV(IJ)
      IPTR=IPTR+1
      ICOD(IPTR)=IJ
    ENDDO
  ENDDO
  IF (IPTR /= NFPBFOUT) CALL ABOR1('PREFPBIPOS : INTERNAL ERROR IN IPTR')
  CALL SC2RDGFP(NFPROMA,NFPBFOUT,HFPBUF,NSTAHFPB(KBLOC),IST,IEND,ZROW)

CASE ('G') ! Auxilary surface fields
    
  DO JF=1,NFPBFOUT
    ICOD(JF)=YRQGFP%ICOD(JF)
  ENDDO
  CALL SC2RDGFP(NFPROMA,NFPBFOUT,GFPBUF,NSTAGFPB(KBLOC),IST,IEND,ZROW)

  IF (NFPCLI > 0) THEN
    CALL SC2RDGFP(NFPROMA,NRFPOS,RFPBUF,NSTARFPB(KBLOC),IST,IEND,ZCLI)
  ENDIF

CASE ('P') ! Main surface fields

  DO JF=1,NFPBFOUT
    ICOD(JF)=YRQGFP%ICOD(JF)
  ENDDO
  CALL SC2RDGFP(NFPROMA,NFPBFOUT,HFPBUF,NSTAHFPB(KBLOC),IST,IEND,ZROW)

  IF (NFPCLI > 0) THEN
    CALL SC2RDGFP(NFPROMA,NRFPOS,RFPBUF,NSTARFPB(KBLOC),IST,IEND,ZCLI)
  ENDIF

  IF (NFPVT0 > 0) THEN
    CALL SC2RDGFP(NFPROMA,NFPVT0,GFPBUF,NSTAGFPB(KBLOC),IST,IEND,ZAUX)
  ENDIF

CASE DEFAULT

  CALL ABOR1('PREFPBIPOS : UNKNOWN CONFIGURATION')

END SELECT

!     3. Compute fields to biperiodicize

CALL FPFILLB(IST,IEND,ZROW,ICOD,ZCLI,ZAUX,CDCONF,ZEGP)

!     4. Fill buffer with fields to biperiodicize

CALL SC2WRGFP(NFPROMA,NFPBFOUT,PBUF,KSTABUF,IST,IEND,ZEGP)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREFPBIPOS',1,ZHOOK_HANDLE)
END SUBROUTINE PREFPBIPOS
