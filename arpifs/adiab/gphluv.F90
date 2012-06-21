SUBROUTINE GPHLUV(KPROMA,KSTART,KPROF,&
 & PUT0,PVT0,&
 & PLHU0,PLHV0,PWW0,&
 & POROGL,POROGM,&
 & POROGLL,POROGMM,POROGLM,&
 & PVORT0,PDIVT0,&
 & PUT0L,PVT0L,&
 & PALPH0,PTT0,PRRED0,CDLOCK )  

!**** *GPHLUV* - wind components calculation in half-levels

!     Purpose.
!     --------
!           Compute wind components in half-levels (PLHU0,PLHV0)
!           for non-hydrostatic dynamics

!**   Interface.
!     ----------
!        *CALL* *GPHLUV()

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
!        Radmila Bubnova & Martin Janousek,  CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : February 1996
!        10-11-97 : making more general module
!        Modified : JUNE  1998 by Danijel Cemas (Lower boundary 
!                   condition for pseudo vertical divergence)
!        Modified 02-07-02 by C. Fischer : intents for dummy arrays
!        Modified 08-2002 C. Smith and K. YESSAD:
!         - make optional the vertical averaging.
!         - some cleanings and optimisations.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG
USE YOMCT0   , ONLY : LVSLWBC
USE YOMCST   , ONLY : RG
USE YOMDYN   , ONLY : LVERAVE_HLUV

!     ------------------------------------------------------------------

IMPLICIT NONE

! * DUMMY (for comments see CPG_GP):
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLHU0(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLHV0(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWW0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGMM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVORT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRRED0(KPROMA,NFLEVG) 
CHARACTER(LEN=6)  ,INTENT(IN)    :: CDLOCK 
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZRG2, ZDELTU, ZDELTV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('GPHLUV',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'GPHLUV') CALL ABOR1('GPHLUV: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*    1. General case:

DO JLEV=1, NFLEVG - 1
  PLHU0(KSTART:KPROF,JLEV) = &
   & PWW0(KSTART:KPROF,JLEV)*PUT0(KSTART:KPROF,JLEV) &
   & +(1.0_JPRB-PWW0(KSTART:KPROF,JLEV))*PUT0(KSTART:KPROF,JLEV+1)  
  PLHV0(KSTART:KPROF,JLEV) = &
   & PWW0(KSTART:KPROF,JLEV)*PVT0(KSTART:KPROF,JLEV) &
   & +(1.0_JPRB-PWW0(KSTART:KPROF,JLEV))*PVT0(KSTART:KPROF,JLEV+1)  
ENDDO

!     ------------------------------------------------------------------

!*    2. Top half levels: wind

IF (LVERAVE_HLUV) THEN

  !* 3:
  PLHU0(KSTART:KPROF,3)=(2.0_JPRB*PLHU0(KSTART:KPROF,3)+PLHU0(KSTART:KPROF,2))/3._JPRB
  PLHV0(KSTART:KPROF,3)=(2.0_JPRB*PLHV0(KSTART:KPROF,3)+PLHV0(KSTART:KPROF,2))/3._JPRB

  !* 2:
  PLHU0(KSTART:KPROF,2)=(2.0_JPRB*PLHU0(KSTART:KPROF,1)+PLHU0(KSTART:KPROF,2))/3._JPRB
  PLHV0(KSTART:KPROF,2)=(2.0_JPRB*PLHV0(KSTART:KPROF,1)+PLHV0(KSTART:KPROF,2))/3._JPRB

  !* 1:
  PLHU0(KSTART:KPROF,1) = PUT0(KSTART:KPROF,1)
  PLHV0(KSTART:KPROF,1) = PVT0(KSTART:KPROF,1)

ENDIF

!* 0:
PLHU0(KSTART:KPROF,0) = PUT0(KSTART:KPROF,1)
PLHV0(KSTART:KPROF,0) = PVT0(KSTART:KPROF,1)

!     ------------------------------------------------------------------

!*    3. Bottom half levels: wind

IF (LVSLWBC) THEN

  DO JROF=KSTART,KPROF

    ZRG2=RG*RG
    ZDELTU = (PALPH0(JROF,NFLEVG)*PTT0(JROF,NFLEVG)&
     & *PRRED0(JROF,NFLEVG)&
     & /(ZRG2+POROGL(JROF)**2+POROGM(JROF)**2))&
     & * (2.0_JPRB*POROGL(JROF)*PUT0L(JROF,NFLEVG)&
     & +POROGL(JROF)*(PDIVT0(JROF,NFLEVG)&
     & -PUT0L(JROF,NFLEVG))&
     & +POROGM(JROF)*(PVT0L(JROF,NFLEVG)&
     & -PVORT0(JROF,NFLEVG))&
     & +PUT0(JROF,NFLEVG)*POROGLL(JROF)&
     & +PVT0(JROF,NFLEVG)*POROGLM(JROF))  
    ZDELTV = (PALPH0(JROF,NFLEVG)*PTT0(JROF,NFLEVG)&
     & *PRRED0(JROF,NFLEVG)&
     & /(ZRG2+POROGL(JROF)**2+POROGM(JROF)**2))&
     & * ( POROGM(JROF)*PUT0L(JROF,NFLEVG)+&
     & 2.0_JPRB*POROGM(JROF)*(PDIVT0(JROF,NFLEVG)&
     & -PUT0L(JROF,NFLEVG))&
     & +POROGL(JROF)*PVT0L(JROF,NFLEVG)&
     & +PUT0(JROF,NFLEVG)*POROGLM(JROF)&
     & +PVT0(JROF,NFLEVG)*POROGMM(JROF))  

    !* NFLEVG:
    PLHU0(JROF,NFLEVG) = PUT0(JROF,NFLEVG) - ZDELTU
    PLHV0(JROF,NFLEVG) = PVT0(JROF,NFLEVG) - ZDELTV

  ENDDO

ELSE

  IF (LVERAVE_HLUV) THEN

    !* NFLEVG-3:
    PLHU0(KSTART:KPROF,NFLEVG-3)=(2.0_JPRB*PLHU0(KSTART:KPROF,NFLEVG-3)+&
     & PLHU0(KSTART:KPROF,NFLEVG-2))/3._JPRB  
    PLHV0(KSTART:KPROF,NFLEVG-3)=(2.0_JPRB*PLHV0(KSTART:KPROF,NFLEVG-3)+&
     & PLHV0(KSTART:KPROF,NFLEVG-2))/3._JPRB  

    !* NFLEVG-2:
    PLHU0(KSTART:KPROF,NFLEVG-2)=(2.0_JPRB*PLHU0(KSTART:KPROF,NFLEVG-1)+&
     & PLHU0(KSTART:KPROF,NFLEVG-2))/3._JPRB  
    PLHV0(KSTART:KPROF,NFLEVG-2)=(2.0_JPRB*PLHV0(KSTART:KPROF,NFLEVG-1)+&
     & PLHV0(KSTART:KPROF,NFLEVG-2))/3._JPRB  

    !* NFLEVG-1:
    PLHU0(KSTART:KPROF,NFLEVG-1) = PUT0(KSTART:KPROF,NFLEVG)
    PLHV0(KSTART:KPROF,NFLEVG-1) = PVT0(KSTART:KPROF,NFLEVG)

  ENDIF

  !* NFLEVG:
  PLHU0(KSTART:KPROF,NFLEVG) = PUT0(KSTART:KPROF,NFLEVG)
  PLHV0(KSTART:KPROF,NFLEVG) = PVT0(KSTART:KPROF,NFLEVG)

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPHLUV',1,ZHOOK_HANDLE)
END SUBROUTINE GPHLUV
