SUBROUTINE LACONETL(KPROMA,KSTART,KPROF,KFLEV,KSTTYP &
                 &,POMEGA,PDSTRET,PC2M1,PC2P1,PMUCEN,PRA,PI &
                 &,PLON5,PLAT5,POMVR9L5,POMVR9M5 &
                 &,PLON,PLAT,POMVR9L,POMVR9M)

#ifdef DOC

!**** *LACONETL*  - Analytic computation of 2.Omega.Vec.r 

!     Purpose.
!     --------
!           Computes 2.Omega.Vec.r analytically at any point of the sphere,
!           not necessary a grid-point.    (tangent-linear version)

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
!          PLON5   - computational sphere longitude. (trajectory) 
!          PLAT5   - computational sphere latitude.  (trajectory)
!          PLON    - computational sphere longitude. 
!          PLAT    - computational sphere latitude.

!        OUTPUT :
!          POMVR9L5- zonal component of 2*Omega*Vec*r at the point of
!                    coordinates (PLON5,PLAT5).
!          POMVR9M5- meridian component of 2*Omega*Vec*r at the point of
!                    coordinates (PLON5,PLAT5).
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
!        Called by LAPINETL.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Clive Temperton (ECMWF), after LACONE.

!     Modifications.
!     --------------
!        Original: 99-01-07.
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
REAL_B :: PLON5(KPROMA,KFLEV)
REAL_B :: PLAT5(KPROMA,KFLEV)
REAL_B :: PLON(KPROMA,KFLEV)
REAL_B :: PLAT(KPROMA,KFLEV)
!     OUTPUT:
REAL_B :: POMVR9L5(KPROMA,KFLEV)
REAL_B :: POMVR9M5(KPROMA,KFLEV)
REAL_B :: POMVR9L(KPROMA,KFLEV)
REAL_B :: POMVR9M(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: Z2OMR, Z2OMR2C, ZA, ZA5, ZB, ZCA, ZCOLA,&
          &ZCOLA5, ZCOLO, ZE, ZSA, ZSILA, ZSILA5, ZSILO, &
          &ZSQM2CEN


!        1. COMPUTATION.
!        ---------------

IF (KSTTYP == 1) THEN

  Z2OMR2C=_TWO_*POMEGA*PRA*PDSTRET

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZSILA5=SIN(PLAT5(JROF,JLEV))
      ZCOLA5=SQRT(_ONE_-ZSILA5*ZSILA5)
      ZSILA=ZCOLA5*PLAT(JROF,JLEV)
      ZCOLA=-ZSILA5*PLAT(JROF,JLEV)
      ZA5 =_ONE_/(PC2P1+PC2M1*ZSILA5)
      ZA=-PC2M1*ZSILA*ZA5*ZA5
      POMVR9L5(JROF,JLEV)=Z2OMR2C*ZCOLA5*ZA5
      POMVR9L(JROF,JLEV)=Z2OMR2C*(ZCOLA*ZA5+ZCOLA5*ZA)
      POMVR9M5(JROF,JLEV)=_ZERO_
      POMVR9M(JROF,JLEV)=_ZERO_
    ENDDO
  ENDDO

ELSEIF (KSTTYP == 2) THEN     !!! TL not done !!!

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
END SUBROUTINE LACONETL



