SUBROUTINE VTRAN(KSE,KSPEC2,PVORDI,PDIVDI,PTDI,PSPDI,PVOR,PDIV,PT,&
                 &KVMOD,KSIGN,KMODE)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMDYN   , ONLY : SIMO     ,SIMI     ,SIVP

#ifdef DOC

!**** *VTRAN* - VERTICAL TRANSFORMS FOR NMI.

!     PURPOSE.   TO PERFORM THE VERTICAL TRANSFORMS REQUIRED DURING
!     --------   NORMAL MODE INITIALIZATION FOR A 3-D P. E. MODEL

!**   INTERFACE.
!     ----------
!      *CALL* *VTRAN(KSE,KSPEC2,PVORDI,PDIVDI,PTDI,PSPDI,PVOR,PDIV,PT,KSIGN,KMODE)

!        EXPLICIT ARGUMENTS :  KSE    - NUMBER OF COLUMNS PROCESSED
!        ------------------    KSPEC2 - "HORIZONTAL" DIMENSION OF ARRAYS

!                              PVORDI - VORTICITY   ) SPECTRAL COEFFS IN
!                              PDIVDI - DIVERGENCE  ) THE HORIZONTAL,
!                KMODE=1 |.....PTDI   - "P"         ) "PHYSICAL" SPACE IN
!                        |.....PSPDI  - NOT USED    ) THE VERTICAL

!                KMODE=2 |.....PTDI   - TEMPERATURE ) "PHYSICAL" SPACE IN
!                        |.....PSPDI  - LN(PS)      ) THE VERTICAL

!                              PVOR   - VORTICITY   ) SPECTRAL COEFFS IN THE
!                              PDIV   - DIVERGENCE  ) HORIZONTAL, "NORMAL MODE"
!                              PT     - "P"         ) SPACE IN THE VERTICAL

!                              KVMOD  - NUMBER OF VERTICAL MODES
!                              KSIGN  - = +1 FOR TRANSFORMS FROM NORMAL MODE
!                                            SPACE TO PHYSICAL SPACE,
!                                       = -1 FOR TRANSFORMS FROM PHYSICAL SPACE
!                                            TO NORMAL MODE SPACE.

!        IMPLICIT ARGUMENTS : none
!        ------------------

!     METHOD.   MULTIPLICATION OF COLUMN VECTORS BY THE MATRIX OF
!     -------   VERTICAL NORMAL MODES, OR ITS INVERSE.
!               EXTRA MANIPULATIONS BETWEEN T, LN(PS) AND "P",
!               DEPENDING ON KMODE.

!         see ARPEGE documentation vol1 chapter 5

!     EXTERNALS.  MXMAOP - MATRIX MULTIPLY (CALLS SGEMMX)
!     ----------  SIGAM  - operator gamma and mu
!                 SITNU  - operator tau and nu

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        CLIVE TEMPERTON  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 90-01-14
!        MODIFIED : 93-02-02 Bill Heckley - To allow flexibility of
!                                           T, ln(ps) as input or "P".
!        D. Giard : 93-03-19 "horizontal" dimension as argument
!        L. Isaksen : 94-11-11 Number of columns processed an argument
!        L. Isaksen : 95-06-06 Reordering of spectral arrays
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KMODE
INTEGER_M :: KSE
INTEGER_M :: KSIGN
INTEGER_M :: KSPEC2
INTEGER_M :: KVMOD



!     ------------------------------------------------------------------

REAL_B :: PVORDI(NFLEVG,KSPEC2), PDIVDI(NFLEVG,KSPEC2)
REAL_B :: PTDI(NFLEVG,KSPEC2), PSPDI(KSPEC2)

REAL_B :: PVOR(KSPEC2,NFLEVG), PDIV(KSPEC2,NFLEVG), PT(KSPEC2,NFLEVG)

REAL_B :: ZP(NFLEVG,KSE), ZT(KSE,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL, JM


!     ------------------------------------------------------------------

!*       1.    TRANSFORM TO NORMAL MODE SPACE
!              ------------------------------


IF (KSIGN == -1) THEN

!*       1.1   VORTICITY AND DIVERGENCE

  CALL MXMAOP(SIMI,1,NFLEVG,PVORDI,1,NFLEVG,PVOR,KSPEC2,1,KVMOD,NFLEVG,KSE)
  CALL MXMAOP(SIMI,1,NFLEVG,PDIVDI,1,NFLEVG,PDIV,KSPEC2,1,KVMOD,NFLEVG,KSE)

!*       1.2   COMPUTE AND TRANSFORM 'P'

  IF (KMODE == 1) THEN
    CALL MXMAOP(SIMI,1,NFLEVG,PTDI,1,NFLEVG,PT,KSPEC2,1,KVMOD,NFLEVG,KSE)
  ELSE
    CALL SIGAM(1,NFLEVG,ZP,PTDI,PSPDI,KSE)
    CALL MXMAOP(SIMI,1,NFLEVG,ZP,1,NFLEVG,PT,KSPEC2,1,KVMOD,NFLEVG,KSE)
  ENDIF

!     ------------------------------------------------------------------


!*       2.   TRANSFORM TO PHYSICAL SPACE
!             ---------------------------

ELSEIF (KSIGN == +1) THEN

!*       2.1   VORTICITY AND DIVERGENCE

  CALL MXMAOP(SIMO,1,NFLEVG,PVOR,KSPEC2,1,PVORDI,1,NFLEVG,NFLEVG,KVMOD,KSE)
  CALL MXMAOP(SIMO,1,NFLEVG,PDIV,KSPEC2,1,PDIVDI,1,NFLEVG,NFLEVG,KVMOD,KSE)

!*       2.2   COMPUTE T, PS

  IF (KMODE == 1) THEN
    CALL MXMAOP(SIMO,1,NFLEVG,PT,KSPEC2,1,PTDI,1,NFLEVG,NFLEVG,KVMOD,KSE)
  ELSE

!*          COMPUTE (B)-1 P

    DO JM=1,KVMOD
      DO JL=1,KSE
        ZT(JL,JM) = PT(JL,JM)/SIVP(JM)
      ENDDO
    ENDDO

    CALL MXMAOP(SIMO,1,NFLEVG,ZT,KSE,1,ZP,1,NFLEVG,NFLEVG,KVMOD,KSE)

!*          COMPUTE PS and T

    CALL SITNU(1,NFLEVG,ZP,PTDI,PSPDI,KSE)
  ENDIF

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE VTRAN
