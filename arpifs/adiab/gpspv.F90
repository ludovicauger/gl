SUBROUTINE GPSPV(CDCONF,LDFULLIMP,LDNHSITER,LDLADNMI,LDTL,KST,KEND,PGM &
                &,PSPT0 ,PSPT0L,PSPT0M ,PSPT9  ,PSPT9L ,PSPT9M &
                &,PZSPT0,PZPRE0,PZSPT0L,PZPRE0L,PZSPT0M,PZPRE0M &
                &,PZSPT9,PZPRE9,PZSPT9L,PZPRE9L,PZSPT9M,PZPRE9M &
                &,CDLOCK)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCT0   , ONLY : LTWOTL   ,LPC_FULL  ,LNHDYN
USE YOMSIMPHL, ONLY : LSIMPH

#ifdef DOC
!**** *GPSPV* - 

!     Purpose.
!     --------
!           

!**   Interface.
!     ----------
!        *CALL* *GPSPV(...)*

!        Explicit arguments :
!        --------------------
!          LDTL: true if gpspv is called from TL/AD models

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
       

!     Author.
!     -------


!     Modifications.
!     --------------
!        R. El Khatib : 01-08-07 Pruning options
!        J.Vivoda 03-2002 PC schemes for NH dynamics (LPC_XXXX keys)
!        C. Fischer 02-06-27 : cdlock & ldtl
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
CHARACTER*1 CDCONF
LOGICAL LDFULLIMP, LDNHSITER, LDLADNMI, LDTL
INTEGER_M :: KEND
INTEGER_M :: KST

CHARACTER*5,INTENT(IN) :: CDLOCK

REAL_B :: PGM    (NPROMA)
REAL_B :: PSPT0  (NPROMA)
REAL_B :: PSPT0L (NPROMA)
REAL_B :: PSPT0M (NPROMA)
REAL_B :: PSPT9  (NPROMA)
REAL_B :: PSPT9L (NPROMA)
REAL_B :: PSPT9M (NPROMA)
REAL_B :: PZSPT0 (NPROMA)
REAL_B :: PZSPT0L(NPROMA)
REAL_B :: PZSPT0M(NPROMA)
REAL_B :: PZSPT9 (NPROMA)
REAL_B :: PZSPT9L(NPROMA)
REAL_B :: PZSPT9M(NPROMA)
REAL_B :: PZPRE0 (NPROMA,0:NFLEVG)
REAL_B :: PZPRE9 (NPROMA,0:NFLEVG)
REAL_B :: PZPRE0L(NPROMA)
REAL_B :: PZPRE0M(NPROMA)
REAL_B :: PZPRE9L(NPROMA)
REAL_B :: PZPRE9M(NPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JROF
LOGICAL LLCT,LL9,LLPRE9

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GPSPV') CALL ABOR1('GPSPV: BAD NUMBER OF ARGUMENTS!')

LLCT=(LDFULLIMP.AND.CDCONF.EQ.'T').OR.(LPC_FULL.AND.CDCONF.EQ.'S')
LL9=(.NOT.LTWOTL.AND..NOT.LDNHSITER).OR.LLCT
LLPRE9=(((LSIMPH.AND..NOT.LDLADNMI).OR.LNHDYN).AND.LDTL).OR..NOT.LDTL


DO JROF=KST,KEND
  PZSPT0 (JROF       )=PSPT0 (JROF)
  PZPRE0 (JROF,NFLEVG)=EXP(PSPT0(JROF))
  PZSPT0L(JROF       )=PSPT0L(JROF)*PGM(JROF)
  PZPRE0L(JROF       )=PSPT0L(JROF)*PZPRE0(JROF,NFLEVG)*PGM(JROF)
  PZSPT0M(JROF       )=PSPT0M(JROF)*PGM(JROF)
  PZPRE0M(JROF       )=PSPT0M(JROF)*PZPRE0(JROF,NFLEVG)*PGM(JROF)
  IF (LL9) THEN
    PZSPT9 (JROF       )=PSPT9 (JROF)
    PZSPT9L(JROF       )=PSPT9L(JROF)    *PGM(JROF)
    PZSPT9M(JROF       )=PSPT9M(JROF)    *PGM(JROF)
    IF (LLPRE9) THEN
      PZPRE9 (JROF,NFLEVG)=EXP(PSPT9(JROF))
      PZPRE9L(JROF       )=PSPT9L(JROF) *PZPRE9(JROF,NFLEVG)*PGM(JROF)
      PZPRE9M(JROF       )=PSPT9M(JROF) *PZPRE9(JROF,NFLEVG)*PGM(JROF)
    ENDIF
  ENDIF
ENDDO

RETURN
END SUBROUTINE GPSPV
