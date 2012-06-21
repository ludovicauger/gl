SUBROUTINE SUCUDM(KDEB,KEND,PV,PDV1,PDV2)

#ifdef DOC

!      Purpose.
!      --------
!               Semi-LAgrangian scheme; initialisation of coefficients
!                 to compute meridian derivatives used in CUD-5 interpolations.

!**   Interface.
!     ----------
!       *CALL*  *SUCUDM(KDEB,KEND,PV,PDV1,PDV2)

!    Explicit arguments
!    -------------------
!        INPUT:

!          KDEB    - First element of arrays.
!          KEND    - Last element of arrays.
!          PV      - Vector containing data for one longitude.

!        OUTPUT:

!          PDV1    - Meridian derivatives for latitude number 1
!                    (immediatly north of interpolation point):
!                    gives weights for latitude 1 if PV contains the
!                    canonic basis of unitar vectors.
!          PDV2    - Meridian derivatives for latitude number 2
!                    (immediatly south of interpolation point):
!                    gives weights for latitude 2 if PV contains the
!                    canonic basis of unitar vectors.

!    Implicit arguments
!    -------------------
!         None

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
!        After old version of routine LACUDM.
!        Original : 01-95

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
REAL_B :: PV(KDEB:KEND,-3:6)
!     OUTPUT:
REAL_B :: PDV1(KDEB:KEND),PDV2(KDEB:KEND)
!     LOCAL:
REAL_B :: ZFL(KDEB:KEND,-2:5)
REAL_B :: ZUPW(KDEB:KEND,-2:5)
REAL_B :: ZL1(KDEB:KEND,-1:4)
REAL_B :: ZL2(KDEB:KEND,-1:4)
REAL_B :: ZCFUW(-1:3)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JN, JR


!     ------------------------------------------------------------------


ZCFUW(-1) =  .007288084191134_JPRB
ZCFUW( 0) = -.04721133171717_JPRB
ZCFUW( 1) =  .3058285878707_JPRB
ZCFUW( 2) = -.04778003356662_JPRB
ZCFUW( 3) =  .007464742325953_JPRB

DO JN=-2,5
  DO JR=KDEB,KEND
    ZUPW(JR,JN) = PV(JR,JN+1) - 2.E0_JPRB*PV(JR,JN) + PV(JR,JN-1)
  ENDDO
ENDDO

DO JN=0,3
  DO JR=KDEB,KEND
    ZFL(JR,JN) = ZUPW(JR,JN)*PPC2D0 &
     &+ PPC2D1*(ZUPW(JR,JN+1)+ZUPW(JR,JN-1))&
     &+ PPC2D2*(ZUPW(JR,JN+2)+ZUPW(JR,JN-2))
  ENDDO
ENDDO

DO JR=KDEB,KEND
  ZFL(JR,-2)=ZUPW(JR,-2)
  ZFL(JR,-1)=(ZUPW(JR,-2)+ZUPW(JR,0))*PPC2D1+ZUPW(JR,-1)*PPC2D0
  ZFL(JR, 4)=(ZUPW(JR, 3)+ZUPW(JR,5))*PPC2D1+ZUPW(JR, 4)*PPC2D0
  ZFL(JR, 5)=ZUPW(JR,5)
ENDDO

DO JN=-1,4
  DO JR=KDEB,KEND
    ZL1(JR,JN)=PPQP*ZFL(JR,JN+1)+PPQM*ZFL(JR,JN-1)+PPQ0*ZFL(JR,JN)
    ZL2(JR,JN)=PPQM*ZFL(JR,JN+1)+PPQP*ZFL(JR,JN-1)+PPQ0*ZFL(JR,JN)
  ENDDO
ENDDO

!DIR$ IVDEP
!OCL NOVREC
DO JR=KDEB,KEND
  PDV2(JR) = _HALF_ * (PV(JR,3) - PV(JR,1))&
   &+ ZCFUW(-1)*(ZL1(JR,0)-ZL2(JR,4))&
   &+ ZCFUW( 0)*(ZL1(JR,1)-ZL2(JR,3))&
   &+ ZCFUW( 1)*(ZL1(JR,2)-ZL2(JR,2))&
   &+ ZCFUW( 2)*(ZL1(JR,3)-ZL2(JR,1))&
   &+ ZCFUW( 3)*(ZL1(JR,4)-ZL2(JR,0))
  PDV1(JR) = _HALF_ * (PV(JR,2) - PV(JR,0))&
   &+ ZCFUW(-1)*(ZL1(JR,-1)-ZL2(JR, 3))&
   &+ ZCFUW( 0)*(ZL1(JR, 0)-ZL2(JR, 2))&
   &+ ZCFUW( 1)*(ZL1(JR, 1)-ZL2(JR, 1))&
   &+ ZCFUW( 2)*(ZL1(JR, 2)-ZL2(JR, 0))&
   &+ ZCFUW( 3)*(ZL1(JR, 3)-ZL2(JR,-1))
ENDDO

! ---------------------------------------------------------------

RETURN
END SUBROUTINE SUCUDM



