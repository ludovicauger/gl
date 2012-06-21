SUBROUTINE SUCUDL(KDEB,KEND,PV,PDV)

#ifdef DOC

!      Purpose.
!      --------
!               Semi-LAgrangian scheme; initialisation of coefficients
!                 to compute zonal derivatives used in CUD-5 interpolations.

!**   Interface.
!     ----------
!       *CALL*  *SUCUDL(KDEB,KEND,PV,PDV)

!    Explicit arguments
!    -------------------
!        INPUT:

!          KDEB    - First element of arrays.
!          KEND    - Last element of arrays.
!          PV      - Vector containing data for one latitude.

!        OUTPUT:

!          PDV     - Zonal derivatives: gives weights if PV contains the
!                    canonic basis of unitar vectors.

!     Implicit arguments :
!     --------------------
!          None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by SUCUD0.

!     Reference.
!     ----------

!    Author.
!    -------
!        M. TOLSTYKH and K. YESSAD.
!        After old version of routine LACUDL.
!        Original : 05-94

!     Modifications.
!     --------------

!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDEB
INTEGER_M :: KEND


!     LOCAL REAL PARAMETERS
REAL_B :: PPC2D0
REAL_B :: PPC2D1
REAL_B :: PPC2D2
REAL_B :: PPQ0
REAL_B :: PPQM
REAL_B :: PPQP

PARAMETER (PPC2D2 = .124986982E-01_JPRB,&
           &PPC2D1 = -.123724357E+00_JPRB, PPC2D0 = .122474487E+01_JPRB )
PARAMETER (PPQM = .397949936495_JPRB, PPQP = .007383396838357_JPRB,&
           &PPQ0 = .5946666666667_JPRB)

!     INPUT:
REAL_B :: PV(KDEB:KEND,-7:7)
!     OUTPUT:
REAL_B :: PDV(KDEB:KEND)
!     LOCAL:
REAL_B :: ZFL(KDEB:KEND,-4:4)
REAL_B :: ZUPW(KDEB:KEND,-6:6)
REAL_B :: ZL1(KDEB:KEND,-3:3)
REAL_B :: ZL2(KDEB:KEND,-3:3)
REAL_B :: ZCFUW(-3:3)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JN, JR

!     ------------------------------------------------------------------

ZCFUW(-3) = -.001124960521801_JPRB
ZCFUW(-2) = .007288084191134_JPRB
ZCFUW(-1) = -.04721133171717_JPRB
ZCFUW(0)  = .3058285878707_JPRB
ZCFUW(1)  = -.04778003356662_JPRB
ZCFUW(2)  = .007464742325953_JPRB
ZCFUW(3)  = -.001166227265708_JPRB

DO JN=-6,6
  DO JR=KDEB,KEND
    ZUPW(JR,JN) = PV(JR,JN+1) - 2.E0_JPRB*PV(JR,JN) + PV(JR,JN-1)
  ENDDO
ENDDO

DO JN=-4,4
  DO JR=KDEB,KEND
    ZFL(JR,JN) = ZUPW(JR,JN)*PPC2D0 &
     &+ PPC2D1*(ZUPW(JR,JN+1)+ZUPW(JR,JN-1))&
     &+ PPC2D2*(ZUPW(JR,JN+2)+ZUPW(JR,JN-2))
  ENDDO
ENDDO

DO JN=-3,3
  DO JR=KDEB,KEND
    ZL1(JR,JN)=PPQP*ZFL(JR,JN+1)+PPQM*ZFL(JR,JN-1)+PPQ0*ZFL(JR,JN)
    ZL2(JR,JN)=PPQM*ZFL(JR,JN+1)+PPQP*ZFL(JR,JN-1)+PPQ0*ZFL(JR,JN)
  ENDDO
ENDDO

!DIR$ IVDEP
!OCL NOVREC
DO JR=KDEB,KEND
  PDV(JR) = _HALF_ * (PV(JR,1) - PV(JR,-1))&
   &+ ZCFUW(-3)*(ZL1(JR,-3)-ZL2(JR, 3))&
   &+ ZCFUW(-2)*(ZL1(JR,-2)-ZL2(JR, 2))&
   &+ ZCFUW(-1)*(ZL1(JR,-1)-ZL2(JR, 1))&
   &+ ZCFUW( 0)*(ZL1(JR, 0)-ZL2(JR, 0))&
   &+ ZCFUW( 1)*(ZL1(JR, 1)-ZL2(JR,-1))&
   &+ ZCFUW( 2)*(ZL1(JR, 2)-ZL2(JR,-2))&
   &+ ZCFUW( 3)*(ZL1(JR, 3)-ZL2(JR,-3))
ENDDO

! ---------------------------------------------------------------

RETURN
END SUBROUTINE SUCUDL



