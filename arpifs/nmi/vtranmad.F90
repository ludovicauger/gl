SUBROUTINE VTRANMAD(KSPEC2,PVORDI,PDIVDI,PTDI,PSPDI,PVOR,PDIV,PT,&
                    &KVMOD,KSIGN,KMODE)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG

#ifdef DOC
!**** *VTRANMAD* - MACRO TASKING INTERFACE TO VERTICAL TRANSFORMS FOR NMI.

!     PURPOSE.   MACRO TASKING INTERFACE TO VTRANAD
!     -------- 

!**   INTERFACE.
!     ----------
!      *CALL* *VTRANMAD(KSPEC2,PVORDI,PDIVDI,PTDI,PSPDI,PVOR,PDIV,PT,KSIGN,KMODE)

!        EXPLICIT ARGUMENTS :  KSPEC2 - "HORIZONTAL" DIMENSION OF ARRAYS
!        ------------------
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
!     -------   VERTICAL NORMAL MODES, OR ITS INVERSE. EXTRA
!               MANIPULATIONS BETWEEN T, LN(PS) AND "P", DEPENDING
!               ON KMODE.

!         see ARPEGE documentation vol1 chapter 5

!     EXTERNALS.  VTRANAD - Vertical transform during NMI
!     ----------  

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        Lars Isaksen *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-01-11 
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KMODE
INTEGER_M :: KSIGN
INTEGER_M :: KSPEC2
INTEGER_M :: KVMOD



!     ------------------------------------------------------------------

REAL_B :: PVORDI(NFLEVG,KSPEC2), PDIVDI(NFLEVG,KSPEC2)
REAL_B :: PTDI(NFLEVG,KSPEC2), PSPDI(KSPEC2)

REAL_B :: PVOR(KSPEC2,NFLEVG), PDIV(KSPEC2,NFLEVG), PT(KSPEC2,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IREST, ISMIN, IST, JROC


!     ------------------------------------------------------------------

CALL VTRANAD(KSPEC2,KSPEC2,PVORDI,PDIVDI,PTDI,PSPDI,&
 &PVOR,PDIV,PT,KVMOD,KSIGN,KMODE)
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE VTRANMAD
