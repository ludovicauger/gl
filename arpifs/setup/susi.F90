#ifdef VPP
!OCL SCALAR
#endif
SUBROUTINE SUSI(YDGEOMETRY,YDRIP,YDDYN,YDEDYN,KULOUT)

!**** *SUSI*   - Initialize constants and control for the dynamics:
!                semi-implicit scheme operators.

!     Purpose.
!     --------
!        Computes the operator B=mu*nu+gamma*tau which is used in
!        the semi-implicit scheme in order to work on the Hough space.
!        The inverse 1/B and also the eigenvalues and the eigenvectors
!        of B are computed.
!        * B is stored in array SIB.
!        * The eigenvalues of B are stored in array SIVP.
!        * The eigenvectors of B are stored in array SIMO.
!        * The inverse of SIMO is stored in array SIMI.
!        * The inverse of B is stored in array SIBI.
!        * The call to SUHEG fills the arrays SIHEG and SIHEG2.
!        In the hydrostatic model, only the content of SIHEG and SIHEG2
!         depend on "Delta t".

!**   Interface.
!     ----------
!        *CALL* *SUSI(KULOUT)

!     Explicit arguments :
!     --------------------
!        KULOUT : Logical unit for the output

!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD (after old part 7 of SUDYN).

! Modifications
! -------------
!   Original : 08-Dec-2004
!   I. Santos, I. Martinez (Mar 2010): Variable map factor for RTM.
!   K. Yessad (Dec 2011): Use GPHPRE.
!   M. Fisher   7-March-2012 Move SIBI out of Jb (to allow late Jb setup)
!     ------------------------------------------------------------------

USE YOMRIP       , ONLY : TRIP
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDYN   , ONLY : TDYN
USE YEMDYN   , ONLY : TEDYN
USE YOMCST   , ONLY : RD       
USE INTDYN_MOD,ONLY : YYTXYB

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
TYPE(TDYN)     ,INTENT(INOUT)    :: YDDYN
TYPE(TEDYN)    ,INTENT(INOUT)    :: YDEDYN
TYPE(TRIP)     ,INTENT(INOUT)    :: YDRIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JPLL
PARAMETER(JPLL=1)

REAL(KIND=JPRB) :: ZPRES(JPLL,0:YDGEOMETRY%YRDIMV%NFLEVG),ZPRESF(JPLL,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZXYB(JPLL,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB%NDIM)
REAL(KIND=JPRB) :: ZWORK(2*YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZWO(YDGEOMETRY%YRDIMV%NFLEVG+1),ZA(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG),&
 & ZFR(YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZFI(YDGEOMETRY%YRDIMV%NFLEVG),ZMO(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG)

INTEGER(KIND=JPIM) :: IWO(YDGEOMETRY%YRDIMV%NFLEVG+1)
INTEGER(KIND=JPIM) :: IER, ISIGN, JL1, JL2, JLEV, JLON, J

REAL(KIND=JPRB) :: ZDET, ZEPS, ZSUM, ZTES
REAL(KIND=JPRB) :: ZDIAG_AVG

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "eigsol.h"
#include "gphpre.intfb.h"
#include "scordo.intfb.h"
#include "submat.intfb.h"
#include "sueheg.intfb.h"
#include "suheg.intfb.h"

!     ------------------------------------------------------------------


IF (LHOOK) CALL DR_HOOK('SUSI',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP,  &
 & YDVAB=>YDGEOMETRY%YRVAB, YDVETA=>YDGEOMETRY%YRVETA, YDVFE=>YDGEOMETRY%YRVFE, YDSTA=>YDGEOMETRY%YRSTA,  &
 & YDSTADLR=>YDGEOMETRY%YRSTADLR, YDLAP=>YDGEOMETRY%YRLAP, YDCSGLEG=>YDGEOMETRY%YRCSGLEG,  &
 & YDVSPLIP=>YDGEOMETRY%YRVSPLIP, YDVSLETA=>YDGEOMETRY%YRVSLETA, YDHSLMER=>YDGEOMETRY%YRHSLMER,  &
 & YDCSGEOM=>YDGEOMETRY%YRCSGEOM, &
  & YDCSGEOM_NB=>YDGEOMETRY%YRCSGEOM_NB, YDGSGEOM=>YDGEOMETRY%YRGSGEOM, YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB,  &
  & YDSPGEOM=>YDGEOMETRY%YSPGEOM)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, &
 & LSIDG=>YDDYN%LSIDG, SIALPH=>YDDYN%SIALPH, SIB=>YDDYN%SIB, SIBI=>YDDYN%SIBI, &
 & SIDELP=>YDDYN%SIDELP, SIDPHI=>YDDYN%SIDPHI, SILNPR=>YDDYN%SILNPR, &
 & SIMI=>YDDYN%SIMI, SIMO=>YDDYN%SIMO, SIPR=>YDDYN%SIPR, SIRDEL=>YDDYN%SIRDEL, &
 & SITIME=>YDDYN%SITIME, SITLAF=>YDDYN%SITLAF, SITLAH=>YDDYN%SITLAH, &
 & SITR=>YDDYN%SITR, SIVP=>YDDYN%SIVP, VNORM=>YDDYN%VNORM, &
 & LESIDG=>YDEDYN%LESIDG)
!     ------------------------------------------------------------------

!*       1.    INITIALIZE SEMI-IMPLICIT AND VERTICAL NORMAL MODES
!              FOR THE 3D PRIMITIVE EQUATION MODEL.
!              --------------------------------------------------

!*       1.1   INITIALIZE SEMI-IMPLICIT COMPUTATION.

ZDET=0.0_JPRB
IER=0
ZTES=0.0_JPRB

DO JLON=1,JPLL
  ZPRES(JLON,NFLEVG)=SIPR
ENDDO

CALL GPHPRE(JPLL,NFLEVG,JPLL,JPLL,YDVAB,ZPRES,PXYB=ZXYB,PRESF=ZPRESF)

DO JLEV=1,NFLEVG
  SIDELP(JLEV)=ZXYB(1,JLEV,YYTXYB%M_DELP)
  SIRDEL(JLEV)=ZXYB(1,JLEV,YYTXYB%M_RDELP)
  SILNPR(JLEV)=ZXYB(1,JLEV,YYTXYB%M_LNPR)
  SIALPH(JLEV)=ZXYB(1,JLEV,YYTXYB%M_ALPH)
  SITLAH(JLEV)=ZPRES(1,JLEV)
ENDDO
DO JLEV=1,NFLEVG
  SITLAF(JLEV)=ZXYB(1,JLEV,YYTXYB%M_DELP)/ZXYB(1,JLEV,YYTXYB%M_LNPR)
  SIDPHI(JLEV)=RD*SITR*ZXYB(1,JLEV,YYTXYB%M_LNPR)
ENDDO

DO JLEV=1,NFLEVG
  WRITE(UNIT=KULOUT,FMT='('' JLEV = '',I3.3,&
   & '' SITLAF = '',E14.8,'' SIDPHI = '',E14.8)')&
   & JLEV,SITLAF(JLEV),SIDPHI(JLEV)  
ENDDO

SITLAH(0)=ZPRES(1,0)

!*       1.2   INITIALIZE MATRIX B (SIB)

CALL SUBMAT(YDGEOMETRY,YDDYN)
  
!*       1.3   SOLVE EIGEN PROBLEM

DO JL1=1,NFLEVG
  DO JL2=1,NFLEVG
    ZA(JL1,JL2)=SIB(JL1,JL2)
  ENDDO
ENDDO

CALL EIGSOL(NFLEVG,NFLEVG,ZA,ZFR,ZFI,1,ZMO,IWO,ZWO,IER)
IF(IER /= 0)THEN
  CALL ABOR1('SUSI: ABORT IN SUSI AFTER CALL TO RG')
ENDIF
CALL SCORDO(NFLEVG,ZFR,ZFI,ZMO,ZA)

DO JL1=1,NFLEVG
  DO JL2=1,NFLEVG
    SIMO(JL1,NFLEVG+1-JL2)=ZMO(JL1,JL2)
  ENDDO
ENDDO

DO JL1=1,NFLEVG
  SIVP(NFLEVG+1-JL1)=ZFR(JL1)
ENDDO

ZTES=MAXVAL(ZFI)

!        1.4   NORMALIZE THE VERTICAL MODES
!                               --
! NEW SCALING     , > X(J)**2 *DP(J)/PSOL = VNORM
!                               --
!  (PRESERVING THE AMPLITUDE OF THE EIGENMODE AS THE VERTICAL RESOLUTION
!   -NFLEVG- CHANGES , C.TEMPERTON  09/91)

DO JL1=1,NFLEVG
  ZSUM = 0._JPRB
  DO JL2=1,NFLEVG
    ZSUM=ZSUM+SIMO(JL2,JL1)*SIMO(JL2,JL1)*SIDELP(JL2)
  ENDDO
  ZSUM = ZSUM/SIPR/VNORM
  ZSUM = SQRT(ZSUM)
  DO JL2=1,NFLEVG
    SIMO(JL2,JL1) = SIMO(JL2,JL1)/ZSUM
  ENDDO
ENDDO

!        1.5   CHECK SIGNS OF VERTICAL MODES

DO JL1=1,NFLEVG
  ISIGN = +1
  IF (SIMO(NFLEVG,JL1) < 0.0_JPRB) ISIGN = -ISIGN
  IF (ISIGN == -1) THEN
    DO JL2=1,NFLEVG
      SIMO(JL2,JL1) = -SIMO(JL2,JL1)
    ENDDO
  ENDIF
ENDDO

DO JL1=1,NFLEVG
  DO JL2=1,NFLEVG
    ZMO(JL1,JL2) = SIMO(JL1,JL2)
  ENDDO
ENDDO

!*       1.6   INVERSE MODE MATRIX

! ky: part 1.6 could be simply recoded as follows:
! CALL MINV_CALLER(.TRUE.,NFLEVG,SIMO,SIMI)

!* for more than 83 levels it is not possible to pass through MINV
!  and therefore matrix has to be rescaled before inversion
!  and than set back. We use average absolute value on diagonal
!  ZDIAG_AVG to rescale matrix
ZDIAG_AVG=0.0_JPRB
DO JL1=1,NFLEVG
  ZDIAG_AVG = ZDIAG_AVG + ABS(ZMO(JL1,JL1))
ENDDO
ZDIAG_AVG = ZDIAG_AVG/REAL(NFLEVG,JPRB)
! rescaling
IF( ZDIAG_AVG > 0.0_JPRB )THEN
  DO JL1=1,NFLEVG
    DO JL2=1,NFLEVG
      ZMO(JL1,JL2)=ZMO(JL1,JL2)/ZDIAG_AVG
    ENDDO
  ENDDO
ENDIF

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
CALL MINV(ZMO,NFLEVG,NFLEVG,ZWORK,ZDET,ZEPS,0,1)

! rescaling back to original values
IF( ZDIAG_AVG > 0.0_JPRB )THEN
  DO JL1=1,NFLEVG
    DO JL2=1,NFLEVG
      ZMO(JL1,JL2)=ZMO(JL1,JL2)/ZDIAG_AVG
    ENDDO
  ENDDO
ENDIF

DO JL1=1,NFLEVG
  DO JL2=1,NFLEVG
    SIMI(JL1,JL2) = ZMO(JL1,JL2)
  ENDDO
ENDDO

!*       1.7   PRINT OUT INFORMATION ON VERTICAL MODES

WRITE(KULOUT,481) SITR,SIPR,(J,YDVAB%VAH(J-1),YDVAB%VBH(J-1),SIVP(J),J=1,NFLEVG)
481 FORMAT('1VERTICAL MODES FOR SITR=',F6.1,' K;   SIPR=',F8.0,&
 & ' PA'///,' VERTICAL RESOLUTION         A(K)            B(K)',&
 & 26X,'EIGENVALUES '/&
 & (20X,I4,G13.5,4X,G13.5,18X,G13.5))  
WRITE(KULOUT,482) ZTES
482 FORMAT(///'0LARGEST IMAGINARY PART OF EIGENVALUES:',G13.5)
IF (ZTES /= 0.0_JPRB) THEN
  ! * Print the imaginary part of eigenvalues.
  WRITE(UNIT=KULOUT,FMT='('' IMAGINARY PARTS OF EIGENVALUES'')')
  WRITE(KULOUT,FMT='(14(1X,E8.2))')(ZFI(NFLEVG+1-J),J=1,NFLEVG)
  ! * For the non-zero imaginary parts, print the eigenvectors.
  DO JL2=1,NFLEVG
    IF (ABS(ZFI(NFLEVG+1-JL2)) > 0.0_JPRB) THEN
      WRITE(UNIT=KULOUT,FMT='(1X)')
      WRITE(KULOUT,FMT='(A,I4)') ' SIMO for VP number ',JL2
      WRITE(KULOUT,FMT='(14(1X,E8.2))')(SIMO(JL1,JL2),JL1=1,NFLEVG)
    ENDIF
  ENDDO
  WRITE(UNIT=KULOUT,FMT='(1X)')
  CALL ABOR1(' SUSI: Eigenvalues of B are not all real > 0')
ENDIF

!*       1.8   SOLVE INVERSE HELMOLTZ EQUATION IF LSIDG=.T.

IF (LSIDG) THEN
  SITIME=-1.0_JPRB
  CALL SUHEG(YDGEOMETRY,YDRIP,YDDYN)
ENDIF
IF (LESIDG) THEN
  SITIME=-1.0_JPRB
  CALL SUEHEG(YDGEOMETRY,YDDYN,YDEDYN,YDRIP)
ENDIF

!*       1.9   CALCULATE INVERSE OF THE B MATRIX.

! ky: part 1.9 could be simply recoded as follows:
! CALL MINV_CALLER(.TRUE.,NFLEVG,SIB,SIBI)

DO JL1=1,NFLEVG
  DO JL2=1,NFLEVG
    SIBI(JL1,JL2) = SIB(JL1,JL2)
  ENDDO
ENDDO

!* for more than 83 levels it is not possible to pass through MINV
!  and therefore matrix has to be rescaled before inversion
!  and than set back. We use average absolute value on diagonal
!  ZDIAG_AVG to rescale matrix
ZDIAG_AVG=0.0_JPRB
DO JL1=1,NFLEVG
  ZDIAG_AVG = ZDIAG_AVG + ABS(SIBI(JL1,JL1))
ENDDO
ZDIAG_AVG = ZDIAG_AVG/REAL(NFLEVG,JPRB)
! rescaling
IF( ZDIAG_AVG > 0.0_JPRB )THEN
  DO JL1=1,NFLEVG
    DO JL2=1,NFLEVG
      SIBI(JL1,JL2)=SIBI(JL1,JL2)/ZDIAG_AVG
    ENDDO
  ENDDO
ENDIF

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
CALL MINV(SIBI,NFLEVG,NFLEVG,ZWORK,ZDET,ZEPS,0,1)

! rescaling back to original values
IF( ZDIAG_AVG > 0.0_JPRB )THEN
  DO JL1=1,NFLEVG
    DO JL2=1,NFLEVG
      SIBI(JL1,JL2)=SIBI(JL1,JL2)/ZDIAG_AVG
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSI',1,ZHOOK_HANDLE)
END SUBROUTINE SUSI
