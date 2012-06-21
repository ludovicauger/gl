SUBROUTINE GPHLUVTL(KPROMA,KSTART,KPROF &
                 &,PUT5,PVT5 &
                 &,PLHU5,PLHV5,PWW5 &
                 &,POROGL,POROGM &
                 &,POROGLL,POROGMM,POROGLM &
                 &,PVORT5,PDIVT5 &
                 &,PUT5L,PVT5L &
                 &,PALPH5,PTT5,PRRED5 &
                 &,PUT0,PVT0 &
                 &,PLHU0,PLHV0,PWW0 &
                 &,PVORT0,PDIVT0 &
                 &,PUT0L,PVT0L &
                 &,PALPH0,PTT0,PRRED0,CDLOCK )

!**** *GPHLUVTL* - wind components calculation in half-levels

!     Purpose.
!     --------
!           Compute wind components in half-levels
!           for non-hydrostatic dynamics in tangent linear model

!**   Interface.
!     ----------
!        *CALL* *GPHLUVTL(

!        Explicit arguments :
!        --------------------


!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        Interpolation from full-levels using logaritmic pressure profile
!        Then modify values on the top and bottom using boundary condition
!        (at the bottom free-slip condition)
!        Store also the weights of vertical interpolation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Martin Charron,  CNRM/GMAP - visiteur

!     Modifications.
!     --------------
!        Original : September 1998
!        Modified 02-07-02 by C. Fischer : remove computation of trajectory
!     ---------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMCT0   , ONLY : LVSLWBC
USE YOMCST   , ONLY : RG


!     ------------------------------------------------------------------

!*       0.    ARGUMENTS.
!              ----------

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART

CHARACTER*8,INTENT(IN) :: CDLOCK

REAL_B,INTENT(IN) :: PUT0  (KPROMA,NFLEVG), PVT0  (KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PUT5  (KPROMA,NFLEVG), PVT5  (KPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PLHU0 (KPROMA,0:NFLEVG), PLHV0 (KPROMA,0:NFLEVG)
REAL_B,INTENT(IN) :: PLHU5 (KPROMA,0:NFLEVG), PLHV5 (KPROMA,0:NFLEVG)
REAL_B,INTENT(IN) :: PWW0  (KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PWW5  (KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: POROGL(KPROMA)
REAL_B,INTENT(IN) :: POROGM(KPROMA)
REAL_B,INTENT(IN) :: POROGLL(KPROMA)
REAL_B,INTENT(IN) :: POROGMM(KPROMA)
REAL_B,INTENT(IN) :: POROGLM(KPROMA)
REAL_B,INTENT(IN) :: PVORT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PVORT5(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PDIVT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PDIVT5(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PUT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PUT5L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PVT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PVT5L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PALPH0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PALPH5(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTT5(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PRRED0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PRRED5(KPROMA,NFLEVG)

! INTERNAL VARIABLES

REAL_B :: ZWL1U5, ZWL1U0, ZRG2, ZDELTU0, ZDELTV0

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GPHLUVTL') CALL ABOR1('GPHLUVTL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

DO JROF=KSTART,KPROF
  DO JLEV=1, NFLEVG - 1

    ZWL1U5=PWW5(JROF,JLEV)
    ZWL1U0=PWW0(JROF,JLEV)
    PLHU0(JROF,JLEV) = ZWL1U5*PUT0(JROF,JLEV)+&
     &ZWL1U0*PUT5(JROF,JLEV)+ &
     &(_ONE_-ZWL1U5)*PUT0(JROF,JLEV+1)-&
     &PUT5(JROF,JLEV+1)*ZWL1U0
    PLHV0(JROF,JLEV) = ZWL1U5*PVT0(JROF,JLEV)+&
     &ZWL1U0*PVT5(JROF,JLEV)+ &
     &(_ONE_-ZWL1U5)*PVT0(JROF,JLEV+1)-&
     &PVT5(JROF,JLEV+1)*ZWL1U0

  ENDDO
ENDDO

!     ------------------------------------------------------------------

DO JROF=KSTART,KPROF

!* Top half levels: wind

!* 3:

  PLHU0(JROF,3)=(_TWO_*PLHU0(JROF,3)+PLHU0(JROF,2))/3._JPRB
  PLHV0(JROF,3)=(_TWO_*PLHV0(JROF,3)+PLHV0(JROF,2))/3._JPRB

!* 2:

  PLHU0(JROF,2)=(_TWO_*PLHU0(JROF,1)+PLHU0(JROF,2))/3._JPRB
  PLHV0(JROF,2)=(_TWO_*PLHV0(JROF,1)+PLHV0(JROF,2))/3._JPRB
!* 1:

  PLHU0(JROF,1) = PUT0(JROF,1)
  PLHV0(JROF,1) = PVT0(JROF,1)

!* 0:

  PLHU0(JROF,0) = PUT0(JROF,1)
  PLHV0(JROF,0) = PVT0(JROF,1)

!* Bottom half levels: wind

  IF (LVSLWBC) THEN

    ZRG2=RG*RG

    ZDELTU0 = _ONE_/( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) * (&
     &(PTT5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*&
     &PALPH0(JROF,NFLEVG)+PALPH5(JROF,NFLEVG)*&
     &PTT5(JROF,NFLEVG)*PRRED0(JROF,NFLEVG)+&
     &PALPH5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*&
     &PTT0(JROF,NFLEVG))*(2*POROGL(JROF)*&
     &PUT5L(JROF,NFLEVG)&
     &+POROGL(JROF)*( PDIVT5(JROF,NFLEVG)&
     &-PUT5L(JROF,NFLEVG) )&
     &+POROGM(JROF)*(PVT5L(JROF,NFLEVG)&
     &-PVORT5(JROF,NFLEVG))&
     &+PUT5(JROF,NFLEVG)*POROGLL(JROF)&
     &+PVT5(JROF,NFLEVG)*POROGLM(JROF))+ &
     &PALPH5(JROF,NFLEVG)*PTT5(JROF,NFLEVG)&
     &*PRRED5(JROF,NFLEVG)  * &
     &(2*POROGL(JROF)*PUT0L(JROF,NFLEVG)&
     &+POROGL(JROF)*( PDIVT0(JROF,NFLEVG)&
     &-PUT0L(JROF,NFLEVG) )&
     &+POROGM(JROF)*(PVT0L(JROF,NFLEVG)&
     &-PVORT0(JROF,NFLEVG))&
     &+PUT0(JROF,NFLEVG)*POROGLL(JROF)&
     &+PVT0(JROF,NFLEVG)*POROGLM(JROF))  )

    ZDELTV0 = _ONE_/( ZRG2+POROGL(JROF)**2+POROGM(JROF)**2 ) * (&
     &(PTT5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*&
     &PALPH0(JROF,NFLEVG)+PALPH5(JROF,NFLEVG)*&
     &PTT5(JROF,NFLEVG)*PRRED0(JROF,NFLEVG)+&
     &PALPH5(JROF,NFLEVG)*PRRED5(JROF,NFLEVG)*&
     &PTT0(JROF,NFLEVG))*(POROGM(JROF)*&
     &PUT5L(JROF,NFLEVG)&
     &+2*POROGM(JROF)*( PDIVT5(JROF,NFLEVG)&
     &-PUT5L(JROF,NFLEVG) )&
     &+POROGL(JROF)*PVT5L(JROF,NFLEVG)&
     &+PUT5(JROF,NFLEVG)*POROGLM(JROF)&
     &+PVT5(JROF,NFLEVG)*POROGMM(JROF))+ &
     &PALPH5(JROF,NFLEVG)*PTT5(JROF,NFLEVG)&
     &*PRRED5(JROF,NFLEVG)  * &
     &(POROGM(JROF)*PUT0L(JROF,NFLEVG)&
     &+2*POROGM(JROF)*( PDIVT0(JROF,NFLEVG)&
     &-PUT0L(JROF,NFLEVG) )&
     &+POROGL(JROF)*PVT0L(JROF,NFLEVG)&
     &+PUT0(JROF,NFLEVG)*POROGLM(JROF)&
     &+PVT0(JROF,NFLEVG)*POROGMM(JROF))  )

!* NFLEVG:

    PLHU0(JROF,NFLEVG) = PUT0(JROF,NFLEVG) - ZDELTU0
    PLHV0(JROF,NFLEVG) = PVT0(JROF,NFLEVG) - ZDELTV0

  ELSE

!* NFLEVG-3:

    PLHU0(JROF,NFLEVG-3)=(_TWO_*PLHU0(JROF,NFLEVG-3)+&
     &PLHU0(JROF,NFLEVG-2))/3._JPRB
    PLHV0(JROF,NFLEVG-3)=(_TWO_*PLHV0(JROF,NFLEVG-3)+&
     &PLHV0(JROF,NFLEVG-2))/3._JPRB

!* NFLEVG-2:

    PLHU0(JROF,NFLEVG-2)=(_TWO_*PLHU0(JROF,NFLEVG-1)+&
     &PLHU0(JROF,NFLEVG-2))/3._JPRB
    PLHV0(JROF,NFLEVG-2)=(_TWO_*PLHV0(JROF,NFLEVG-1)+&
     &PLHV0(JROF,NFLEVG-2))/3._JPRB

!* NFLEVG-1:

    PLHU0(JROF,NFLEVG-1) = PUT0(JROF,NFLEVG)
    PLHV0(JROF,NFLEVG-1) = PVT0(JROF,NFLEVG)

!* NFLEVG:

    PLHU0(JROF,NFLEVG) = PLHU0(JROF,NFLEVG-1)
    PLHV0(JROF,NFLEVG) = PLHV0(JROF,NFLEVG-1)

  ENDIF

ENDDO

RETURN
END SUBROUTINE GPHLUVTL
