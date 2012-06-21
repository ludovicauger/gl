SUBROUTINE GPHLUVTL(KPROMA,KSTART,KPROF,&
 & PUT5,PVT5,&
 & PLHU5,PLHV5,PWW5,&
 & POROGL,POROGM,&
 & POROGLL,POROGMM,POROGLM,&
 & PVORT5,PDIVT5,&
 & PUT5L,PVT5L,&
 & PALPH5,PTT5,PRRED5,&
 & PUT0,PVT0,&
 & PLHU0,PLHV0,PWW0,&
 & PVORT0,PDIVT0,&
 & PUT0L,PVT0L,&
 & PALPH0,PTT0,PRRED0,CDLOCK )  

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

!         See CPG_GP for comments.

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

! Modifications
! -------------
!   Original : September 1998
!   Modified 02-07-02 by C. Fischer : remove computation of trajectory
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   08-Jun-2004 J. Masek   NH cleaning (LVSLWBC)
! End Modifications
!---------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMDIM   , ONLY : NFLEVG
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)                  :: PLHU5(KPROMA,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PLHV5(KPROMA,0:NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWW5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGMM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVORT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT5L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT5L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRRED5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLHU0(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLHV0(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWW0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVORT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRRED0(KPROMA,NFLEVG) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZWL1U5, ZWL1U0

INTEGER(KIND=JPIM) :: JLEV, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPHLUVTL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GPHLUVTL') CALL ABOR1('GPHLUVTL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

DO JROF=KSTART,KPROF
  DO JLEV=1, NFLEVG - 1

    ZWL1U5=PWW5(JROF,JLEV)
    ZWL1U0=PWW0(JROF,JLEV)
    PLHU0(JROF,JLEV) = ZWL1U5*PUT0(JROF,JLEV)+&
     & ZWL1U0*PUT5(JROF,JLEV)+ &
     & (1.0_JPRB-ZWL1U5)*PUT0(JROF,JLEV+1)-&
     & PUT5(JROF,JLEV+1)*ZWL1U0  
    PLHV0(JROF,JLEV) = ZWL1U5*PVT0(JROF,JLEV)+&
     & ZWL1U0*PVT5(JROF,JLEV)+ &
     & (1.0_JPRB-ZWL1U5)*PVT0(JROF,JLEV+1)-&
     & PVT5(JROF,JLEV+1)*ZWL1U0  

  ENDDO
ENDDO

!     ------------------------------------------------------------------

DO JROF=KSTART,KPROF

  !* Top half levels: wind

  !* 3:
  PLHU0(JROF,3)=(2.0_JPRB*PLHU0(JROF,3)+PLHU0(JROF,2))/3._JPRB
  PLHV0(JROF,3)=(2.0_JPRB*PLHV0(JROF,3)+PLHV0(JROF,2))/3._JPRB

  !* 2:
  PLHU0(JROF,2)=(2.0_JPRB*PLHU0(JROF,1)+PLHU0(JROF,2))/3._JPRB
  PLHV0(JROF,2)=(2.0_JPRB*PLHV0(JROF,1)+PLHV0(JROF,2))/3._JPRB

  !* 1:
  PLHU0(JROF,1) = PUT0(JROF,1)
  PLHV0(JROF,1) = PVT0(JROF,1)

  !* 0:
  PLHU0(JROF,0) = PUT0(JROF,1)
  PLHV0(JROF,0) = PVT0(JROF,1)

  !* Bottom half levels: wind

  !* NFLEVG-3:
  PLHU0(JROF,NFLEVG-3)=(2.0_JPRB*PLHU0(JROF,NFLEVG-3)+&
   & PLHU0(JROF,NFLEVG-2))/3._JPRB  
  PLHV0(JROF,NFLEVG-3)=(2.0_JPRB*PLHV0(JROF,NFLEVG-3)+&
   & PLHV0(JROF,NFLEVG-2))/3._JPRB  

  !* NFLEVG-2:
  PLHU0(JROF,NFLEVG-2)=(2.0_JPRB*PLHU0(JROF,NFLEVG-1)+&
   & PLHU0(JROF,NFLEVG-2))/3._JPRB  
  PLHV0(JROF,NFLEVG-2)=(2.0_JPRB*PLHV0(JROF,NFLEVG-1)+&
   & PLHV0(JROF,NFLEVG-2))/3._JPRB  

  !* NFLEVG-1:
  PLHU0(JROF,NFLEVG-1) = PUT0(JROF,NFLEVG)
  PLHV0(JROF,NFLEVG-1) = PVT0(JROF,NFLEVG)

  !* NFLEVG:
  PLHU0(JROF,NFLEVG) = PLHU0(JROF,NFLEVG-1)
  PLHV0(JROF,NFLEVG) = PLHV0(JROF,NFLEVG-1)

ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPHLUVTL',1,ZHOOK_HANDLE)
END SUBROUTINE GPHLUVTL
