SUBROUTINE Q_FIX (KSTART,KPROF,PQT1,PQ,PSPT1)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG,NPROMA
USE YOEPHY   , ONLY : LEQNGT
USE YOMPHY2  , ONLY : TSPHY
USE YOMGEM   , ONLY : VBH      ,VAH

#ifdef DOC

!**** *Q_FIX

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *Q_FIX(...)*

!        Explicit arguments : 
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Deborah Salmond  *ECMWF*

!     Modifications.
!     --------------
!     K. YESSAD (03-JAN-2002): pruning of NLOSP=1 + cleaning.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY:
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT1(NPROMA) 
REAL(KIND=JPRB) :: ZPRS1(NPROMA,0:NFLEVG), ZPRSF1(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTENQ(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZFCQNG(NPROMA,0:NFLEVG)
INTEGER(KIND=JPIM) :: JL,JK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gppre.intfb.h"
#include "qnegat.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('Q_FIX',0,ZHOOK_HANDLE)
IF ( LEQNGT ) THEN

  DO JL=KSTART,KPROF
    ZPRS1(JL,NFLEVG) = EXP(PSPT1(JL))
  ENDDO
  
  CALL GPPRE(NPROMA,KSTART,KPROF,NFLEVG,VAH,VBH,ZPRS1,ZPRSF1)
  
  DO JK=1,NFLEVG
    DO JL=KSTART,KPROF
      ZTENQ(JL,JK)=(PQT1(JL,JK)-PQ(JL,JK))/TSPHY
    ENDDO
  ENDDO
  
  !* CALL QNEGAT
  CALL QNEGAT &
   & ( KSTART,KPROF , NPROMA , 1 , NFLEVG,&
   & TSPHY,&
   & PQT1 , ZTENQ, ZPRS1,&
   ! FLUX OUTPUTS
   & ZFCQNG )  
  
  DO JK=1,NFLEVG
    DO JL=KSTART,KPROF
      PQT1(JL,JK)=PQ(JL,JK)+ZTENQ(JL,JK)*TSPHY
    ENDDO
  ENDDO
  
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('Q_FIX',1,ZHOOK_HANDLE)
END SUBROUTINE Q_FIX
