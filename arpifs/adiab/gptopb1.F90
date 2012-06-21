SUBROUTINE GPTOPB1(KST,KEND &
 &,PTENU,PTENV,PTENT,PTENQ,PTENL,PTENI,PTENA &
 &,PSLB1U0,PSLB1V0,PSLB1T0,PSLB1Q0,PSLB2L1,PSLB2I1,PSLB2A1 )


#include "tsmbkind.h"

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
!
!     Author.
!     -------
!        Deborah Salmond  *ECMWF*

!     Modifications.
!     --------------
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KST

!     DUMMY REAL SCALARS
REAL_B :: PTMST

!     tendencies

REAL_B :: PTENU (NPROMA,NFLEVG), PTENQ(NPROMA,NFLEVG)
REAL_B :: PTENV (NPROMA,NFLEVG), PTENI(NPROMA,NFLEVG)
REAL_B :: PTENT (NPROMA,NFLEVG), PTENL(NPROMA,NFLEVG)
REAL_B :: PTENA (NPROMA,NFLEVG)

REAL_B :: PSLB1U0(NPROMA,NFLEVG)
REAL_B :: PSLB1V0(NPROMA,NFLEVG)
REAL_B :: PSLB1T0(NPROMA,NFLEVG)
REAL_B :: PSLB1Q0(NPROMA,NFLEVG)
REAL_B :: PSLB2L1(NPROMA,NFLEVG)
REAL_B :: PSLB2I1(NPROMA,NFLEVG)
REAL_B :: PSLB2A1(NPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF


!     ------------------------------------------------------------------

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

RETURN
END SUBROUTINE GPTOPB1

