SUBROUTINE SUGAW36(KOUTENV,KN,PL,PDL,PW)

!**** *SUGAW36 * - Routine to initialize the Gaussian
!                  abcissa and the associated weights
!                  Frozen CY36 version.

!     Purpose.
!     --------
!           Initialize arrays PL,PDL and PW (quadrature abscissas and weights)
!**   Interface.
!     ----------
!        *CALL* *SUGAW36(...) *

!        Explicit arguments :
!        --------------------
!           INPUT:
!              KOUTENV  : Contains printings environment variables.
!                         KOUTENV(1): output logical unit.
!                         KOUTENV(2): option for level of printings.
!                         KOUTENV(3): IO processor.
!                         KOUTENV(4): 1: current proc = io proc; 0 otherwise.
!              KN       : Number of Gauss abscissas

!           OUTPUT:
!              PL (KN)  : Abscissas of Gauss
!              PDL(KN)  : Idem in quadruple precision
!              PW (KN)  : Weights of the Gaussian integration

!     PL (i) is the abscissa i starting from the northern pole, it is
!     the cosine of the colatitude of the corresponding row of the collocation grid.

!        Implicit arguments :
!        --------------------
!       None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     S.L. Belousov, Tables of normalized associated Legendre Polynomials, Pergamon Press (1962)
!     P.N. Swarztrauber, On computing the points and weights for Gauss-Legendre quadrature,
!     SIAM J. Sci. Comput. Vol. 24 (3) pp. 945-954 (2002)

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original          : 87-10-15

!     Modifications.
!     --------------
!      K. Yessad (Sep 2008): cleaning, improve comments.
!      K. YESSAD (NOV 2008): make consistent arp/SUGAW36 and tfl/SUGAW.
!      Nils Wedi + Mats Hamrud, 2009-02-05 revised following Swarztrauber, 2002
!      K. Yessad (June 2009): externalisation + in-lining.
!      GCO + K. Yessad (Dec 2012): restore quadruple precision features.
!      K. Yessad (Dec 2012): simplify use of SUGAW36.
!      K. Yessad (Mar 2013): do printings on IO processor only.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE PARKIND2  ,ONLY : JPRH
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCST_IFSAUX, ONLY : XRPI     ,XRA

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KOUTENV(4)
INTEGER(KIND=JPIM),INTENT(IN) :: KN
REAL(KIND=JPRB),INTENT(OUT)   :: PL(KN)
REAL(KIND=JPRH),INTENT(OUT)   :: PDL(KN)
REAL(KIND=JPRB),INTENT(OUT)   :: PW(KN)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IULOUT, IPRINTLEV
REAL(KIND=JPRB) :: ZFN(0:KN,0:KN),ZFNLAT(0:KN/2),ZFNN
REAL(KIND=JPRB) :: ZLI(KN),ZT(KN),ZREG(KN),ZMOD(KN),ZM(KN),ZR(KN)
INTEGER(KIND=JPIM) :: ITER(KN)
INTEGER(KIND=JPIM) :: IALLOW, INS2, ISYM, IFLAG, ITEMAX, IODD, IK, JGL, JTER, JN
INTEGER(KIND=JPIM) :: ISTART
REAL(KIND=JPRB) :: Z, ZEPS, ZPI, ZRA, ZW, ZX, ZXN
REAL(KIND=JPRH) :: ZDLX,ZDLXN,ZDLK,ZDLLDN,ZZDLXN,ZDLMOD
INTEGER(KIND=JPIM), PARAMETER :: JPKD=KIND(ZDLX)
INTEGER(KIND=JPIM), PARAMETER :: JPKS=KIND(ZX)
LOGICAL :: LLP1, LLP2

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGAW36',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1. Initialization.
!           ---------------

ZRA=XRA  ! Earth radius
ZPI=XRPI ! Constant Pi
INS2 = KN/2+MOD(KN,2)

IULOUT=KOUTENV(1) ! output logical unit
IPRINTLEV=KOUTENV(2) ! option for printings
LLP1 = (KOUTENV(4) == 1)
LLP2 = IPRINTLEV>0 .AND. (KOUTENV(4) == 1)

!*       1.1 Calculation of ZFNLAT.
!            (Fourier coefficients of series expansion for
!            the ordinary Legendre polynomials).

! Belousov, Swarztrauber use ZFN(0,0)=SQRT(2._JPRB)
! IFS normalisation chosen to be 0.5*Integral(Pnm**2) = 1
ISTART=1
ZFN(0,0)=2._JPRB
DO JN=ISTART,KN
  ZFNN=ZFN(0,0)
  DO JGL=1,JN
    ZFNN=ZFNN*SQRT(1._JPRB-0.25_JPRB/REAL(JGL**2,JPRB))
  ENDDO
  IODD=MOD(JN,2) 
  ZFN(JN,JN)=ZFNN
  DO JGL=2,JN-IODD,2
    ZFN(JN,JN-JGL)=ZFN(JN,JN-JGL+2) &
     & *REAL((JGL-1)*(2*JN-JGL+2),JPRB)/REAL(JGL*(2*JN-JGL+1),JPRB)
  ENDDO
ENDDO
IODD=MOD(KN,2)
IK=IODD   
DO JGL=IODD,KN,2
  ZFNLAT(IK)=ZFN(KN,JGL)
  IK=IK+1
ENDDO 

!*       1.2 Find first approximation of the roots of the
!            Legendre polynomial of degree KN.
DO JGL=1,INS2
  Z = REAL(4*JGL-1,JPRB)*ZPI/REAL(4*KN+2,JPRB)
  PL(JGL) = Z+1.0_JPRB/(TAN(Z)*REAL(8*KN**2,JPRB))
  ZREG(JGL) = COS(Z)
  ZLI(JGL) = COS(PL(JGL))
ENDDO

!     ------------------------------------------------------------------

!*      2. Computes roots and weights for transformed theta 
!          ------------------------------------------------

ZEPS = EPSILON(Z)
ITEMAX = 20
IODD=MOD(KN,2)

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JGL)
DO JGL=INS2,1,-1

  ! * Initialization.

  ZX = PL(JGL)
  ZDLX = REAL(ZX,JPKD)
  IFLAG = 0

  ! * Newton iteration.

  DO JTER=1,ITEMAX+1

    ITER(JGL) = JTER

    ! - Newton iteration step.

    ZDLK = 0.0_JPRB
    IF( IODD==0 ) ZDLK=0.5_JPRB*ZFNLAT(0)
    ZZDLXN = 0.0_JPRB
    ZDLLDN = 0.0_JPRB
    IK=1

    IF(IFLAG == 0)THEN
      DO JN=2-IODD,KN,2
        ! normalised ordinary Legendre polynomial == \overbar{P_n}^0
        ZDLK = ZDLK + ZFNLAT(IK)*COS(REAL(JN,JPKD)*ZDLX)
        ! normalised derivative == d/d\theta(\overbar{P_n}^0)
        ZDLLDN = ZDLLDN - ZFNLAT(IK)*REAL(JN,JPKD)*SIN(REAL(JN,JPKD)*ZDLX)
        IK=IK+1
      ENDDO
      ! Newton method
      ZDLMOD = -ZDLK/ZDLLDN
      ZZDLXN = ZDLX+ZDLMOD
      ZXN = REAL(ZZDLXN,JPKS)
      ZDLXN = ZZDLXN
      ZMOD(JGL) = REAL(ZDLMOD,JPKS)
    ENDIF

    ! - Computes weight.

    IF(IFLAG == 1)THEN
      DO JN=2-IODD,KN,2
        ! normalised derivative
        ZDLLDN = ZDLLDN - ZFNLAT(IK)*REAL(JN,JPKD)*SIN(REAL(JN,JPKD)*ZDLX)
        IK=IK+1
      ENDDO
      ZW = REAL(2*KN+1,JPKD)/ZDLLDN**2
    ENDIF

    ZX = ZXN
    ZDLX = ZDLXN

    IF(IFLAG == 1) EXIT
    IF(ABS(ZMOD(JGL)) <= ZEPS*1000._JPRB) IFLAG = 1
  ENDDO

  PL(JGL) = ZXN
  PDL(JGL) = ZDLXN
  PW(JGL) = ZW

ENDDO
!$OMP END PARALLEL DO

! convert to physical latitude space PMU
!DIR$ IVDEP
!OCL NOVREC
DO JGL=1,INS2
  PL(JGL) = COS(PL(JGL))
  PDL(JGL) = COS(PDL(JGL))
ENDDO

!DIR$ IVDEP
!OCL NOVREC
DO JGL=1,KN/2
  ISYM = KN-JGL+1
  PL(ISYM) = -PL(JGL)
  PDL(ISYM) = -PDL(JGL)
  PW(ISYM) = PW(JGL)
ENDDO

!     ------------------------------------------------------------------

!*      3. Diagnostics.
!          ------------

IALLOW = 10
DO JGL=1,INS2
  IF(ITER(JGL) > IALLOW)THEN
    IF(LLP1)THEN
      WRITE(UNIT=IULOUT,FMT='('' CONVERGENCE FAILED IN SUGAW36 '')')
      WRITE(UNIT=IULOUT,FMT='('' ALLOWED : '',I4,'' NECESSARY : '',I4)') IALLOW,ITER(JGL)
    ENDIF
    CALL ABOR1(' SUGAW36: CONVERGENCE FAILED ')
  ENDIF
ENDDO

IF(LLP2)THEN
  DO JGL=1,INS2
    ZM(JGL) = (ACOS(PL(JGL))-ACOS(ZLI(JGL)))*ZRA
    ZR(JGL) = (ACOS(PL(JGL))-ACOS(ZREG(JGL)))*ZRA
    ZT(JGL) = ACOS(PL(JGL))*180._JPRB/ZPI
    WRITE(UNIT=IULOUT,FMT=&
     &'('' ROW ='',I4,'' ITERATIONS='',I4,'' ROOT='',F30.20,&
     &'' WEIGHT='',F30.20,'' MODIF :'',E8.2)')JGL,ITER(JGL),PL(JGL)&
     &,PW(JGL),PL(JGL)-ZLI(JGL)
    WRITE(UNIT=IULOUT,FMT=&
     &'(10X,'' LAST INC. : '',E8.2,'' MODIF IN M : '',F10.3,&
     &'' FROM THE REGULAR GRID : '',F10.3,'' COLAT '',F10.3)')&
     &ZMOD(JGL),ZM(JGL),ZR(JGL),ZT(JGL)
  ENDDO
  CALL FLUSH(IULOUT)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUGAW36',1,ZHOOK_HANDLE)
END SUBROUTINE SUGAW36
