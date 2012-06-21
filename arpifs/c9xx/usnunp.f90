SUBROUTINE USNUNP (KUSNP,PFS,PHH,PHP,PHM,PRR,PUR,PTT)

!     PURPOSE.
!     --------

!       This routine unpacks the *USNAVY* data.

!**   INTERFACE.
!     ----------

!     CALL USNUNP (KUSNP,PFS,PHH,PHP,PHM,PRR,PUR,PTT)
!        KUSNP = input data (on a latitude circle)
!        PFS = fraction of ocean
!        PHH = mean orography
!        PHP = maximum orography
!        PHM = minimum orography
!        PRR = peak density
!        PUR = fraction of urbanisation.
!        PTT = orientation of the ridges (0 when isotropic, RPI when E-0)

!     METHOD.
!     -------

!       The integer value is divided by successive powers of 2.
!       The moduli provide the unpacked values.

!     EXTERNALS.
!     ----------

!        NONE.

!     AUTHORS.
!     --------

!         J.F. GELEYN  M. DEQUE  1 FEB 91.

!         MODIFIED BY E. CORDONEANU ON 92-02-15 (DIRECTION OF THE RIDGE)


#include "tsmbkind.h"

USE PARCLI   , ONLY : JPNAV
USE YOMCST   , ONLY : RPI



IMPLICIT NONE
INTEGER_M :: KUSNP(JPNAV*2),IS(JPNAV*2),IV(JPNAV*2)
REAL_B :: PFS(JPNAV*2),PHH(JPNAV*2),PHP(JPNAV*2),&
  &PHM(JPNAV*2),PRR(JPNAV*2),PUR(JPNAV*2),PTT(JPNAV*2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I21, I30, I39, I48, I5, I53, I7, I9, JU


!     ------------------------------------------------------------------
!*
!     1. PROCESSING.
!        -----------


I5=2**5
I7=2**7
I9=2**9
I21=2**21
I30=2**30
I39=2**39
I48=2**48
I53=2**53
DO JU=1,JPNAV*2
  PTT(JU)=RPI/18._JPRB*MOD(KUSNP(JU)/I48,I5)
  PUR(JU)=MOD(KUSNP(JU),I7)/100._JPRB
  PFS(JU)=MOD(KUSNP(JU)/I7,I7)/100._JPRB
  IV(JU)=MOD(KUSNP(JU)/I21,I9)
  IS(JU)=MAX(0,SIGN(1,IV(JU)-400))
  PHM(JU)=30.48_JPRB*((1-IS(JU))*IV(JU)+IS(JU)*(400-IV(JU)))
  IV(JU)=MOD(KUSNP(JU)/I30,I9)
  IS(JU)=MAX(0,SIGN(1,IV(JU)-400))
  PHP(JU)=30.48_JPRB*((1-IS(JU))*IV(JU)+IS(JU)*(400-IV(JU)))
  IV(JU)=MOD(KUSNP(JU)/I39,I9)
  IS(JU)=MAX(0,SIGN(1,IV(JU)-400))
  PHH(JU)=30.48_JPRB*((1-IS(JU))*IV(JU)+IS(JU)*(400-IV(JU)))
  PRR(JU)=KUSNP(JU)/I53
ENDDO

RETURN
END SUBROUTINE USNUNP
