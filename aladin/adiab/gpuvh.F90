SUBROUTINE GPUVH(KPROMA,KSTART,KPROF,PUT0,PVT0,PLNPR,PALPH,PLHU,PLHV)

!**GPUVH*
!     Purpose.
!     --------
! Calculate the Horizontal Wind in between-levels

!**   Interface.
!     ----------

!        Explicit arguments :  PLHU, PLHV (Output)
!        --------------------

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        J.Boutahar   *MAROC-METEO*

!     Modifications.
!     --------------
!        Original : 97-06-05
!    R. El Khatib : 01-12-06 Cleaning sm variables
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLHU(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLHV(KPROMA,0:NFLEVG) 
!     ------------------------------------------------------------------

!*       0.    ARGUMENTS.
!              ----------
INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZWL1U
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!*       1.    X - Term
!              -----------------------------

!*       1.1 Calculate half-level winds without the boundaries

IF (LHOOK) CALL DR_HOOK('GPUVH',0,ZHOOK_HANDLE)
DO JROF=KSTART,KPROF
  DO JLEV=2, NFLEVG - 1

    ZWL1U=(PLNPR(JROF,JLEV+1)-PALPH(JROF,JLEV+1))/(PLNPR(JROF,&
     & JLEV+1)&
     & -PALPH(JROF,JLEV+1)+PALPH(JROF,JLEV))  
    PLHU(JROF,JLEV) = ZWL1U*PUT0(JROF,JLEV)+(1.0_JPRB-ZWL1U)*PUT0(JROF,JLEV+1)
    PLHV(JROF,JLEV) = ZWL1U*PVT0(JROF,JLEV)+(1.0_JPRB-ZWL1U)*PVT0(JROF,JLEV+1)

  ENDDO
ENDDO

DO JROF=KSTART,KPROF

!* Top half levels: wind

  ZWL1U=(PLNPR(JROF,2)-PALPH(JROF,2))/(PLNPR(JROF,2)-PALPH(JROF,2)&
   & +PALPH(JROF,1))  

  PLHU(JROF,1) = ZWL1U*PUT0(JROF,1)+(1.0_JPRB-ZWL1U)*PUT0(JROF,2)
  PLHV(JROF,1) = ZWL1U*PVT0(JROF,1)+(1.0_JPRB-ZWL1U)*PVT0(JROF,2)

!* 3:

  PLHU(JROF,3)=(2.0_JPRB*PLHU(JROF,3)+PLHU(JROF,2))/3._JPRB
  PLHV(JROF,3)=(2.0_JPRB*PLHV(JROF,3)+PLHV(JROF,2))/3._JPRB

!* 2:

  PLHU(JROF,2)=(2.0_JPRB*PLHU(JROF,1)+PLHU(JROF,2))/3._JPRB
  PLHV(JROF,2)=(2.0_JPRB*PLHV(JROF,1)+PLHV(JROF,2))/3._JPRB

!* 1:

  PLHU(JROF,1) = PUT0(JROF,1)
  PLHV(JROF,1) = PVT0(JROF,1)

!* 0:

  PLHU(JROF,0) = PUT0(JROF,1)
  PLHV(JROF,0) = PVT0(JROF,1)

!* Bottom half levels: wind

!* NFLEVG-3:

  PLHU(JROF,NFLEVG-3)=(2.0_JPRB*PLHU(JROF,NFLEVG-3)+PLHU(JROF,NFLEVG-2))/3._JPRB
  PLHV(JROF,NFLEVG-3)=(2.0_JPRB*PLHV(JROF,NFLEVG-3)+PLHV(JROF,NFLEVG-2))/3._JPRB

!* NFLEVG-2:

  PLHU(JROF,NFLEVG-2)=(2.0_JPRB*PLHU(JROF,NFLEVG-1)+PLHU(JROF,NFLEVG-2))/3._JPRB
  PLHV(JROF,NFLEVG-2)=(2.0_JPRB*PLHV(JROF,NFLEVG-1)+PLHV(JROF,NFLEVG-2))/3._JPRB

!* NFLEVG-1:

  PLHU(JROF,NFLEVG-1) = PUT0(JROF,NFLEVG)
  PLHV(JROF,NFLEVG-1) = PVT0(JROF,NFLEVG)

!* NFLEVG:

  PLHU(JROF,NFLEVG) = PLHU(JROF,NFLEVG-1)
  PLHV(JROF,NFLEVG) = PLHV(JROF,NFLEVG-1)

ENDDO

IF (LHOOK) CALL DR_HOOK('GPUVH',1,ZHOOK_HANDLE)
END SUBROUTINE GPUVH
