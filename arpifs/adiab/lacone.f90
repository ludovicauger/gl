SUBROUTINE LACONE(KPROMA,KSTART,KPROF,KFLEV,KSTTYP &
                 &,POMEGA,PDSTRET,PC2M1,PC2P1,PMUCEN,PRA,PI &
                 &,PLON,PLAT,POMVR9L,POMVR9M)

#ifdef DOC

!**** *LACONE*  - Analytic computation of 2.Omega.Vec.r 

!     Purpose.
!     --------
!           Computes 2.Omega.Vec.r analytically at any point of the sphere,
!           not necessary a grid-point.

!**   Interface.
!     ----------
!        *CALL* *LACONE( ... )

!        Explicit arguments :
!        --------------------
!        INPUT :
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          POMEGA  - Omega.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          PMUCEN  - sinus of the geographical latitude of the 
!                    high resolution pole.
!          PRA     - Earth radius.
!          PI      - Number PI.
!          PLON    - computational sphere longitude. 
!          PLAT    - computational sphere latitude.

!        OUTPUT :
!          POMVR9L - zonal component of 2*Omega*Vec*r at the point of
!                    coordinates (PLON,PLAT).
!          POMVR9M - meridian component of 2*Omega*Vec*r at the point of
!                    coordinates (PLON,PLAT).

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        none.
!        Called by LAPINE.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD (METEO-FRANCE/CNRM/GMAP).

!     Modifications.
!     --------------
!        Original: MARCH 1996.
!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART
INTEGER_M :: KSTTYP

!     DUMMY REAL SCALARS
REAL_B :: PC2M1
REAL_B :: PC2P1
REAL_B :: PDSTRET
REAL_B :: PI
REAL_B :: PMUCEN
REAL_B :: POMEGA
REAL_B :: PRA



!     INPUT:
REAL_B :: PLON(KPROMA,KFLEV)
REAL_B :: PLAT(KPROMA,KFLEV)
!     OUTPUT:
REAL_B :: POMVR9L(KPROMA,KFLEV)
REAL_B :: POMVR9M(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: Z2OMR, Z2OMR2C, ZA, ZB, ZCA, ZCOLA, ZCOLO,&
          &ZE, ZSA, ZSILA, ZSILO, ZSQM2CEN


!        1. COMPUTATION.
!        ---------------

IF (KSTTYP == 1) THEN

  Z2OMR2C=_TWO_*POMEGA*PRA*PDSTRET

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZSILA=SIN(PLAT(JROF,JLEV))
      ZCOLA=SQRT(_ONE_-ZSILA*ZSILA)
      ZA =_ONE_/(PC2P1+PC2M1*ZSILA)
      POMVR9L(JROF,JLEV)=Z2OMR2C*ZCOLA*ZA
      POMVR9M(JROF,JLEV)=_ZERO_
    ENDDO
  ENDDO

ELSEIF (KSTTYP == 2) THEN

  ZSQM2CEN = SQRT(_ONE_ - PMUCEN*PMUCEN)
  Z2OMR=_TWO_*POMEGA*PRA

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZSILA=SIN(PLAT(JROF,JLEV))
      ZCOLA=SQRT(_ONE_-ZSILA*ZSILA)
      ZSILO=SIN(PLON(JROF,JLEV))
      ZE=SIGN(_ONE_,MOD(PLON(JROF,JLEV)+1.5_JPRB*PI,_TWO_*PI)-PI)
      ZCOLO=ZE*SQRT(_ONE_-ZSILO*ZSILO)
      ZA =_ONE_/(PC2P1+PC2M1*ZSILA)
      ZB =PC2P1*ZSILA+PC2M1
      ZCA=ZA*(PDSTRET*PMUCEN*ZCOLA-ZB*ZSQM2CEN*ZCOLO)
      ZSA=-ZSQM2CEN*ZSILO
      POMVR9L(JROF,JLEV)=Z2OMR*ZCA
      POMVR9M(JROF,JLEV)=-Z2OMR*ZSA
    ENDDO
  ENDDO

ENDIF

RETURN
END SUBROUTINE LACONE



