SUBROUTINE GPTOPB1(KST,KEND,&
 & PTENU,PTENV,PTENT,PTENQ,PTENL,PTENI,PTENA,&
 & PSLB1U0,PSLB1V0,PSLB1T0,PSLB1Q0,PSLB2L1,PSLB2I1,PSLB2A1 )  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA

#ifdef DOC

!**** *GPTOPB1

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *GPTOPB1(...)*

!        Explicit arguments : see CPG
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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENU(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENV(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENT(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENQ(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENI(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENA(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSLB1U0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSLB1V0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSLB1T0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSLB1Q0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSLB2L1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSLB2I1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSLB2A1(NPROMA,NFLEVG) 
!     tendencies

INTEGER(KIND=JPIM) :: JLEV, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPTOPB1',0,ZHOOK_HANDLE)
DO JLEV=1,NFLEVG
  DO JROF=KST,KEND
    PSLB1U0(JROF,JLEV)=PTENU(JROF,JLEV)
    PSLB1V0(JROF,JLEV)=PTENV(JROF,JLEV)
    PSLB1T0(JROF,JLEV)=PTENT(JROF,JLEV)
    PSLB1Q0(JROF,JLEV)=PTENQ(JROF,JLEV)
    PSLB2L1(JROF,JLEV)=PTENL(JROF,JLEV)
    PSLB2I1(JROF,JLEV)=PTENI(JROF,JLEV)
    PSLB2A1(JROF,JLEV)=PTENA(JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPTOPB1',1,ZHOOK_HANDLE)
END SUBROUTINE GPTOPB1

