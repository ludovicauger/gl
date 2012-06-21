SUBROUTINE Q_FIX (KSTART,KPROF,PQT1,PQ,PSPT1)

#include "tsmbkind.h"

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
!
!     Author.
!     -------
!        Deborah Salmond  *ECMWF*

!     Modifications.
!     --------------
!     K. YESSAD (03-JAN-2002): pruning of NLOSP=1 + cleaning.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY:
INTEGER_M,INTENT(IN) ::  KSTART,KPROF
REAL_B,INTENT(INOUT) ::  PQT1(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PQ(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSPT1(NPROMA)

! * LOCAL:
REAL_B :: ZPRS1(NPROMA,0:NFLEVG), ZPRSF1(NPROMA,NFLEVG)
REAL_B :: ZTENQ(NPROMA,NFLEVG)
REAL_B :: ZFCQNG(NPROMA,0:NFLEVG)
INTEGER_M JL,JK

!     ------------------------------------------------------------------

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
   &( KSTART,KPROF , NPROMA , 1 , NFLEVG &
   &, TSPHY &
   &, PQT1 , ZTENQ, ZPRS1 &
  ! FLUX OUTPUTS
   &, ZFCQNG )
  
  DO JK=1,NFLEVG
    DO JL=KSTART,KPROF
      PQT1(JL,JK)=PQ(JL,JK)+ZTENQ(JL,JK)*TSPHY
    ENDDO
  ENDDO
  
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE Q_FIX
