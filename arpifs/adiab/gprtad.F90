SUBROUTINE GPRTAD(LDSPRT,KPROMA,KSTART,KEND,KLEV,PRD,PRV,&
                &PR5,PT5,PT5L,PT5M,PQ5L,PQ5M,&
                &PR,PT,PTL,PTM,PQL,PQM,PRT,PRTL,PRTM,CDLOCK)

!*    *GPRTAD* 

!     Purpose
!     -------  To calculate RT and its derivates 
!     Interface
!     ---------


!     Explicit arguments
!     ------------------
!     Input:
!    -------
!              LDSPRT   : .TRUE. if PTL and PTM already contain
!                         the derivatives of 'TV')
!              KPROMA   : Horizontal dimension
!              KSTART   : Start index
!              KEND     : End index
!              KLEV     : number of levels
!              PRD      : Rd
!              PRV      : Rv
!              PR       : R
!              PT       : T
!              PTL ,PTM : Horizontal derivatives of T
!              PQL, PQM : Horizontal derivatives of q
!     Trajectory:
!    ------------
!              PR5       : R
!              PT5       : T
!              PT5L ,PT5M : Horizontal derivatives of T
!              PQ5L, PQ5M : Horizontal derivatives of q
!     Output:
!    --------
!              PRT       : RT
!              PRTL,PRTM : Horizontal derivatives of RT

!     Author
!     ------
!           C. Fischer *METEO-FRANCE*
!     Modifications
!     -------------
!           Original: 02/06/28

!----------------------------------------------------------


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KLEV
INTEGER_M :: KPROMA
INTEGER_M :: KSTART

CHARACTER*6,INTENT(IN) :: CDLOCK

!     DUMMY REAL SCALARS
REAL_B :: PRD
REAL_B :: PRV

LOGICAL, INTENT(IN) :: LDSPRT

REAL_B, INTENT(IN) :: PT5 (KPROMA,KLEV), PR5 (KPROMA,KLEV)
REAL_B, INTENT(IN) :: PT5L(KPROMA,KLEV), PT5M(KPROMA,KLEV)
REAL_B, INTENT(IN) :: PQ5L(KPROMA,KLEV), PQ5M(KPROMA,KLEV)

REAL_B, INTENT(INOUT) :: PT (KPROMA,KLEV), PR (KPROMA,KLEV)
REAL_B, INTENT(INOUT) :: PTL(KPROMA,KLEV), PTM(KPROMA,KLEV)
REAL_B, INTENT(INOUT) :: PQL(KPROMA,KLEV), PQM(KPROMA,KLEV)
REAL_B, INTENT(INOUT) :: PRT (KPROMA,KLEV)
REAL_B, INTENT(INOUT) :: PRTL(KPROMA,KLEV),PRTM(KPROMA,KLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JLH

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GPRTAD') CALL ABOR1('GPRTAD: BAD NUMBER OF ARGUMENTS!')

!---------------------------------------------------------------
!*       1. Compute RT and its derivatives


DO JLEV=1,KLEV
  DO JLH=KSTART,KEND
    IF (LDSPRT) THEN
      PTL(JLH,JLEV) =PTL(JLH,JLEV) +PRD*PRTL(JLH,JLEV)
      PTM(JLH,JLEV) =PTM(JLH,JLEV) +PRD*PRTM(JLH,JLEV)
      PRTL(JLH,JLEV)=_ZERO_
      PRTM(JLH,JLEV)=_ZERO_
    ELSE
      PQM(JLH,JLEV) =PQM(JLH,JLEV) +&
       &(PRV-PRD)*PT5(JLH,JLEV)*PRTM(JLH,JLEV)
      PT(JLH,JLEV)  =PT(JLH,JLEV) +&
       &(PRV-PRD)*PQ5M(JLH,JLEV)*PRTM(JLH,JLEV)
      PTM(JLH,JLEV) =PTM(JLH,JLEV) +&
       &PR5(JLH,JLEV)*PRTM(JLH,JLEV)
      PR(JLH,JLEV)  =PR(JLH,JLEV) +&
       &PT5M(JLH,JLEV)*PRTM(JLH,JLEV)
      PRTM(JLH,JLEV)=_ZERO_
      PQL(JLH,JLEV) =PQL(JLH,JLEV) +&
       &(PRV-PRD)*PT5(JLH,JLEV)*PRTL(JLH,JLEV)
      PT(JLH,JLEV)  =PT(JLH,JLEV) +&
       &(PRV-PRD)*PQ5L(JLH,JLEV)*PRTL(JLH,JLEV)
      PTL(JLH,JLEV) =PTL(JLH,JLEV) +&
       &PR5(JLH,JLEV)*PRTL(JLH,JLEV)
      PR(JLH,JLEV)  =PR(JLH,JLEV) +&
       &PT5L(JLH,JLEV)*PRTL(JLH,JLEV)
      PRTL(JLH,JLEV)=_ZERO_
    ENDIF
    PT(JLH,JLEV) =PT(JLH,JLEV) +PR5(JLH,JLEV)*PRT(JLH,JLEV)
    PR(JLH,JLEV) =PR(JLH,JLEV) +PT5(JLH,JLEV)*PRT(JLH,JLEV)
    PRT(JLH,JLEV)=_ZERO_
  ENDDO
ENDDO



RETURN
END SUBROUTINE GPRTAD
