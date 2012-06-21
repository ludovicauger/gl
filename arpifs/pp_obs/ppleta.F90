SUBROUTINE PPLETA(KPROMA,KST,KND,KLEV,KOPLEV,PXLEV,PVAH,PVBH,PS,&
 &PRESF,PRESHB,PRESHT)


#include "tsmbkind.h"

#ifdef DOC

!**** *PPLETA*  - FULL-POS upper air pressure post-processing from eta system

!     PURPOSE.
!     --------
!        To compute upper air pressures from a given vertical hybrid system 
!         and the surface pressure.

!**   INTERFACE.
!     ----------
!       *CALL* *PPLETA*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KPROMA  : horizontal dimension
!        KST     : start of work
!        KND     : depth of work
!        KLEV    : total number of levels in eta system     
!        KOPLEV  : numer of levels among all eta system
!        PXLEV   : indexes of output levels (as a real array)
!        PVAH    : function *A*                       
!        PVBH    : function *B*                       
!        PS      : output surface pressure
!        PRESF   : full level pressures
!        PRESHB  : true half level pressures (on bottom full levels) 
!        PRESHT  : pseudo - half level pressures (on top full levels) 

!        IMPLICIT ARGUMENTS
!        ------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!    R. El Khatib : 00-08-11 partial merge with FPPS 
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

INTEGER_M, INTENT(IN)  :: KPROMA, KST, KND
INTEGER_M, INTENT(IN)  :: KLEV, KOPLEV
REAL_B,    INTENT(IN)  :: PVAH(0:KLEV), PVBH(0:KLEV)
REAL_B,    INTENT(IN)  :: PS(KPROMA), PXLEV(KOPLEV)
REAL_B,    INTENT(OUT) :: PRESF(KPROMA,KOPLEV)
REAL_B,    INTENT(OUT) :: PRESHB(KPROMA,KOPLEV),PRESHT(KPROMA,KOPLEV)

REAL_B :: ZDELP (KPROMA,KLEV), ZRDELP(KPROMA,KLEV), ZRPP  (KPROMA,KLEV)
REAL_B :: ZLNPR (KPROMA,KLEV), ZALPH (KPROMA,KLEV), ZRPRE (KPROMA,KLEV)
REAL_B :: ZRTGR (KPROMA,KLEV), ZPRESF(KPROMA,KLEV)
REAL_B :: ZPRESH(KPROMA,0:KLEV)
REAL_B :: ZVDELB(KLEV), ZVC(KLEV)

INTEGER_M :: JL
INTEGER_M :: IPTRLEV(KOPLEV) ! IPTRLEV : absolute indexes of levels

!------------------------------------------------------------------------


!*       1.    COMPUTE OUTPUT PRESSURE LEVELS
!              ------------------------------


!        1.1   PRESSURES OF OUTPUT ETA SYSTEM

DO JL=1,KLEV
  ZVC(JL)=PVAH(JL)*PVBH(JL-1)-PVAH(JL-1)*PVBH(JL)
  ZVDELB(JL)=PVBH(JL)-PVBH(JL-1)
ENDDO
ZPRESH(KST:KND,KLEV) = PS(KST:KND)
CALL GPPREH(KPROMA,KST,KND,KLEV,PVAH,PVBH,ZPRESH)
CALL GPXYB(KPROMA,KST,KND,KLEV,ZVDELB,ZVC,ZPRESH,ZDELP,ZRDELP,ZLNPR,ZALPH,&
 &ZRTGR,ZRPRE,ZRPP)
CALL GPPREF(KPROMA,KST,KND,KLEV,PVAH,PVBH,ZALPH,ZPRESH,ZPRESF)

!        1.2   SELECT EFFECTIVE OUTPUT UPPER AIR PRESSURES

DO JL=1,KOPLEV
  IPTRLEV(JL)=INT(PXLEV(JL),JPIM)
  PRESF (KST:KND,JL)=ZPRESF(KST:KND,IPTRLEV(JL))
  PRESHB(KST:KND,JL)=ZPRESH(KST:KND,IPTRLEV(JL))
  PRESHT(KST:KND,JL)=ZPRESH(KST:KND,IPTRLEV(JL)-1)
ENDDO

!------------------------------------------------------------------

RETURN
END SUBROUTINE PPLETA
