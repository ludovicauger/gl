SUBROUTINE VTRANMAD(KSPEC2,PVORDI,PDIVDI,PTDI,PSPDI,PVOR,PDIV,PT,&
                    &KVMOD,KSIGN,KMODE)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMCT0   , ONLY : NTASKS   ,LMLTSK
USE YOMMUL   , ONLY : NTSKCA   ,NSTKSZ   ,NSTKINC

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
INTEGER_M ::  ISE(NTASKS)
EXTERNAL VTRANAD

!     LOCAL INTEGER SCALARS
INTEGER_M :: IREST, ISMIN, IST, JROC


!     ------------------------------------------------------------------

IF(LMLTSK) THEN
  ISMIN=KSPEC2/NTASKS
  IREST=KSPEC2-NTASKS*ISMIN
  IST=1
  DO JROC=1,NTASKS-1
    IF (JROC <= IREST) THEN
      ISE(JROC)=ISMIN+1
    ELSE
      ISE(JROC)=ISMIN
    ENDIF
    NTSKCA(3,JROC) = JROC
    NTSKCA(5,JROC) = NSTKSZ/2
    NTSKCA(7,JROC) = NSTKINC
#ifdef SX4
    CALL PTFORK(NTSKCA(2,JROC),NTSKCA(3,JROC),VTRANAD,ISE(JROC),KSPEC2,&
#else
    CALL TSKSTART(NTSKCA(1,JROC),VTRANAD,ISE(JROC),KSPEC2,&
#endif
     &PVORDI(1,IST),PDIVDI(1,IST),PTDI(1,IST),PSPDI(IST),&
     &PVOR(IST,1),PDIV(IST,1),PT(IST,1),&
     &KVMOD,KSIGN,KMODE)
    IST=IST+ISE(JROC)
  ENDDO

  ISE(NTASKS)=MIN(ISMIN,KSPEC2-IST+1)
  CALL VTRANAD(ISE(NTASKS),KSPEC2,&
   &PVORDI(1,IST),PDIVDI(1,IST),PTDI(1,IST),PSPDI(IST),&
   &PVOR(IST,1),PDIV(IST,1),PT(IST,1),&
   &KVMOD,KSIGN,KMODE)

  DO JROC=1,NTASKS-1
    CALL TSKWAIT(NTSKCA(1,JROC))
  ENDDO
ELSE
  CALL VTRANAD(KSPEC2,KSPEC2,PVORDI,PDIVDI,PTDI,PSPDI,&
   &PVOR,PDIV,PT,KVMOD,KSIGN,KMODE)
ENDIF
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE VTRANMAD
