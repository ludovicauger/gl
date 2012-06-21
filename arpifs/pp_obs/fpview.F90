SUBROUTINE FPVIEW(KPROMA,KST,KND,KOPLEV,PSP1,PSP2,PRES2,PDPBLC,PALFA)


!**** *FPVIEW* - FULLPOS Vertical Interpolation Entry Weights.

!     PURPOSE.
!     --------
!           Compute weights for vertical interpolations combining 2 profiles

!**   INTERFACE.
!     ----------
!        *CALL* *FPVIEW*

!        EXPLICIT ARGUMENTS :
!        --------------------
!        KPROMA : horizontal dimension
!        KST    : starting value of work.
!        KND    : depth of work.
!        KOPLEV : number of output levels.
!        PSP1   : surface pressure 1
!        PSP2   : surface pressure 2 
!        PDPBLC : critical thickness of PBL (in Pa)
!        PRES2  : pressures 2.
!        PALFA  : Weights for vertical profiles.


!        IMPLICIT ARGUMENTS
!        ------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ARPEGE/ALADIN DOCUMENTATION.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE* 

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 00-08-10 After VEINE
!     ------------------------------------------------------------------

#include "tsmbkind.h"


IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KPROMA, KST, KND, KOPLEV
REAL_B, INTENT(IN) :: PDPBLC
REAL_B, INTENT(IN) :: PSP1(KPROMA), PSP2(KPROMA) 
REAL_B, INTENT(IN) :: PRES2(KPROMA,KOPLEV)
REAL_B, INTENT(OUT) :: PALFA(KPROMA,KOPLEV)


REAL_B :: ZALT(KPROMA)  ! =1 if (|Ps1 -Ps2| > PDPBLC) ; else =0
REAL_B :: ZPBOT(KPROMA) ! Pressure on bottom of PBL
REAL_B :: ZPTOP(KPROMA) ! Pressure on top of PBL

INTEGER_M :: JLEV, JI

REAL_B :: ZARG, ZXX, ZEPS

!     LOCAL REAL FUNCTIONS
REAL_B :: ZFXX

! ------------------------------------------------------------------
! * DEFINE REAL FUNCTION FOR CALCULATION OF WEIGHTS ALFA

ZFXX(ZARG) = 3._JPRB*ZARG*ZARG - 2._JPRB*ZARG*ZARG*ZARG



!*       3.    WEIGHTS ALFA FOR 2 VERTICAL PROFILES.
!              -------------------------------------


DO JI=KST,KND
  ZALT(JI) = MAX(_ZERO_,SIGN(_ONE_,ABS(PSP1(JI)-PSP2(JI))-PDPBLC))
  ZPBOT(JI) = ZALT(JI)*MIN(PSP1(JI),PSP2(JI)) &
   &+(_ONE_-ZALT(JI))*(MAX(PSP1(JI),PSP2(JI))-PDPBLC)
  ZPTOP(JI) = ZALT(JI)*(ZPBOT(JI)-PDPBLC)+(1-ZALT(JI)) *&
   &(MIN(PSP1(JI),PSP2(JI))-PDPBLC)
ENDDO

ZEPS=0.001_JPRB
DO JLEV=1,KOPLEV
  DO JI=KST,KND
    ZXX = (ZPBOT(JI)-PRES2(JI,JLEV))/MAX((ZPBOT(JI)-ZPTOP(JI)),ZEPS)
    PALFA(JI,JLEV) = MAX(_ZERO_,SIGN(_ONE_,ZPBOT(JI)-PRES2(JI,JLEV))) *&
     &(_ONE_ + MAX(_ZERO_,SIGN(_ONE_,PRES2(JI,JLEV)-ZPTOP(JI)))*&
     &(ZFXX(ZXX) - _ONE_))
  ENDDO
ENDDO

RETURN
END SUBROUTINE FPVIEW
