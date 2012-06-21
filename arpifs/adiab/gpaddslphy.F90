SUBROUTINE GPADDSLPHY(KST,KEND,PTMST &
 &,PTENU,PTENV,PTENT,PTENQ,PTENL,PTENI,PTENA,PTENO3 &
 &,PSLB1U0,PSLB1V0,PSLB1T0 &
 &,PSLB1Q0,PSLB2L1,PSLB2I1 &
 &,PSLB2A1,PSLB2O31)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,LGPL     ,LGPI     ,&
            &LGPA     ,LGPO3    ,LSPL     ,LSPI     ,LSPA
USE YOMDYN   , ONLY : LADVAMV

#ifdef DOC
!**** *GPADDSLPHY - add physics tendencies to RHS of semi-lagrangian buffers

!     Purpose. add physics tendencies to RHS 
!     -------- 

!**   Interface.
!     ----------
!        *CALL* *GPADDSLPHY(...)*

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
!        Nils Wedi  *ECMWF*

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
REAL_B :: PTENA (NPROMA,NFLEVG), PTENO3(NPROMA,NFLEVG)

REAL_B :: PSLB1U0(NPROMA,NFLEVG)
REAL_B :: PSLB1V0(NPROMA,NFLEVG)
REAL_B :: PSLB1T0(NPROMA,NFLEVG)
REAL_B :: PSLB1Q0(NPROMA,NFLEVG)
REAL_B :: PSLB2L1(NPROMA,NFLEVG)
REAL_B :: PSLB2I1(NPROMA,NFLEVG)
REAL_B :: PSLB2A1(NPROMA,NFLEVG)
REAL_B :: PSLB2O31(NPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF


!     ------------------------------------------------------------------

DO JLEV=1,NFLEVG
  DO JROF=KST,KEND
    PSLB1U0(JROF,JLEV)=PSLB1U0(JROF,JLEV)+PTENU(JROF,JLEV)*PTMST
    PSLB1V0(JROF,JLEV)=PSLB1V0(JROF,JLEV)+PTENV(JROF,JLEV)*PTMST
    PSLB1T0(JROF,JLEV)=PSLB1T0(JROF,JLEV)+PTENT(JROF,JLEV)*PTMST
    PSLB1Q0(JROF,JLEV)=PSLB1Q0(JROF,JLEV)+PTENQ(JROF,JLEV)*PTMST
    IF(LGPO3) THEN
      PSLB2O31(JROF,JLEV)=PSLB2O31(JROF,JLEV)+PTENO3(JROF,JLEV)*PTMST
    ENDIF
    IF (LADVAMV) THEN
! PTENL and PTENI contain the total amount of liquid water and ice
      IF(LSPL.OR.LGPL) THEN
        PSLB2L1(JROF,JLEV)=PSLB2L1(JROF,JLEV)+PTENL(JROF,JLEV)
      ENDIF
      IF(LSPI.OR.LGPI) THEN
        PSLB2I1(JROF,JLEV)=PSLB2I1(JROF,JLEV)+PTENI(JROF,JLEV)
      ENDIF
      IF(LSPA.OR.LGPA) THEN
        PSLB2A1(JROF,JLEV)=PSLB2A1(JROF,JLEV)+PTENA(JROF,JLEV)*PTMST
      ENDIF
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPADDSLPHY
