!OCL  SCALAR
SUBROUTINE SUSINMI(KULOUT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
USE YOMCT0   , ONLY : LSIDG
USE YOMDYN
USE YOMCST   , ONLY : RD
USE YOMNMIA  , ONLY : LCONMO

#ifdef DOC

!**** *SUSINMI*   - Initialize semi-implicit and vertical normal modes

!     Purpose.
!     --------
!           Overwrite parts of YOMDYN, the common that controls the
!           dynamics of the model with values computed with constants
!           SITR and SIPR modified (two sets of constants for 4D-Var,
!           one for the Jb computation and Jc computation as 3D-Var, and
!           another one for the model as in nconf=1.
!           Initialize semi-implicit
!           including computation of vertical structure matrix.
!           Also computes vertical modes .
!**   Interface.
!     ----------
!        *CALL* *SUSINMI(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output      (I)

!        Implicit arguments :
!        --------------------
!         See above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     GPPREH - compute half-layers pressures
!     GPPREF - compute full-layers pressures
!     GPXYB  - compute auxillary variables for hybrid coordinates
!     SUBMAT - compute vertical structure matrix B
!     SUHEG  - solve helmholtz equation if LSIDG=.T.
!     RG     - from EISPACK, eigenvalue/vector solver
!     EIGSOL - interface for RG.
!     SCORDO - sort eigenvalues/vectors
!     MINV   - matrix inversion.

!     Called by CNT3 or CNT3AD.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Florence Rabier  *ECMWF* (copied from part of SUDYN)

!     Modifications.
!     --------------
!        Original : 96-01-09
!        K. YESSAD: 98-08-10: 
!         - removal of obsolete and useless variables in  'USE YOMDYN'.
!         - correction of some false comments.
!        C. Temperton 99-08-16: removed redundant NVINTSL,RKROMA,LVADL
!        R. El Khatib 01-04-18 : cleanings
!        R. El Khatib : 01-08-07 Pruning options
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

#endif

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
INTEGER(KIND=JPIM), EXTERNAL :: ISAMAX

INTEGER(KIND=JPIM) :: JPLL

PARAMETER(JPLL=1)
REAL(KIND=JPRB) :: ZPRES(JPLL ,0:NFLEVG),ZPRESF(JPLL ,NFLEVG)
REAL(KIND=JPRB) :: ZRPRE(JPLL ,  NFLEVG),ZRPP  (JPLL ,NFLEVG)
REAL(KIND=JPRB) :: ZDELP(JPLL ,NFLEVG),ZRDELP(JPLL ,NFLEVG),ZLNPR(JPLL ,NFLEVG)
REAL(KIND=JPRB) :: ZALPH(JPLL ,NFLEVG),ZRTGR(JPLL ,NFLEVG)
REAL(KIND=JPRB) :: ZWORK(2*NFLEVG)
REAL(KIND=JPRB) :: ZWO(NFLEVG+1),ZA(NFLEVG,NFLEVG),ZFR(NFLEVG)
REAL(KIND=JPRB) :: ZFI(NFLEVG),ZMO(NFLEVG,NFLEVG)
INTEGER(KIND=JPIM) :: IWO(NFLEVG+1)

INTEGER(KIND=JPIM) :: IER, ISIGN, J, JJ, JL1, JL2, JLEV, JLON

REAL(KIND=JPRB) :: ZDET, ZEPS, ZSUM, ZTES
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "eigsol.intfb.h"
#include "gppref.intfb.h"
#include "gppreh.intfb.h"
#include "gpxyb.intfb.h"
#include "scordo.intfb.h"
#include "submat.intfb.h"
#include "suheg.intfb.h"

!     ------------------------------------------------------------------

!*       1.    INITIALIZE SEMI-IMPLICIT AND VERTICAL NORMAL MODES.
!              ---------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUSINMI',0,ZHOOK_HANDLE)
ZDET=0._JPRB
IER=0
IF(NFLEVG > 1) THEN

!*       1.1   INITIALIZE SEMI-IMPLICIT COMPUTATION.

  DO JLON=1,JPLL
    ZPRES(JLON,NFLEVG)=SIPR
  ENDDO

  CALL GPPREH(JPLL,JPLL,JPLL,NFLEVG,VAH,VBH,ZPRES)
  CALL GPXYB(JPLL,JPLL,JPLL,NFLEVG,VDELB,VC,&
   & ZPRES,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP)  
  CALL GPPREF(JPLL,JPLL,JPLL,NFLEVG,VAH,VBH,ZALPH,ZPRES,ZPRESF)

  DO JLEV=1,NFLEVG
    SIDELP(JLEV)=ZDELP(1,JLEV)
    SIRDEL(JLEV)=ZRDELP(1,JLEV)
    SILNPR(JLEV)=ZLNPR(1,JLEV)
    SIALPH(JLEV)=ZALPH(1,JLEV)
    SITLAH(JLEV)=ZPRES(1,JLEV)
    SITLAF(JLEV)=ZDELP(1,JLEV)/ZLNPR(1,JLEV)
    SIDPHI(JLEV)=RD*SITR*ZLNPR(1,JLEV)
  ENDDO

  SITLAH(0)=ZPRES(1,0)

!*       1.2   INITIALIZE MATRIX B (SIB)

  CALL SUBMAT

!*       1.4   SOLVE EIGEN PROBLEM
  DO JL1=1,NFLEVG
    DO JL2=1,NFLEVG
      ZA(JL1,JL2)=SIB(JL1,JL2)
    ENDDO
  ENDDO

  CALL EIGSOL(NFLEVG,NFLEVG,ZA,ZFR,ZFI,1,ZMO,IWO,ZWO,IER)
  IF(IER /= 0)THEN
    CALL ABOR1('ABORT IN SUDYN AFTER CALL TO RG')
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

  ZTES=ZFI(ISAMAX(NFLEVG,ZFI,1))

!        1.5   NORMALIZE THE VERTICAL MODES
!                               --
! NEW SCALING     , > X(J)**2 *DP(J)/PSOL = VNORM
!                               --
!  (PRESERVING THE AMPLITUDE OF THE EIGENMODE AS THE VERTICAL RESOLUTION
!   -NFLEV- CHANGES , C.TEMPERTON  09/91)

  DO J=1,NFLEVG
    ZSUM = 0._JPRB
    DO JJ=1,NFLEVG
      ZSUM=ZSUM+SIMO(JJ,J)*SIMO(JJ,J)*SIDELP(JJ)
    ENDDO
    ZSUM = ZSUM/SIPR/VNORM
    ZSUM = SQRT(ZSUM)
    DO JJ=1,NFLEVG
      SIMO(JJ,J) = SIMO(JJ,J)/ZSUM
    ENDDO
  ENDDO

!*       1.6   CHECK SIGNS OF VERTICAL MODES

  DO J=1,NFLEVG
    ISIGN = +1
    IF (SIMO(NFLEVG,J) < 0.0_JPRB) ISIGN = -ISIGN
    IF (ISIGN == -1) THEN
      DO JJ=1,NFLEVG
        SIMO(JJ,J) = -SIMO(JJ,J)
      ENDDO
    ENDIF
  ENDDO

  DO JL1=1,NFLEVG
    DO JL2=1,NFLEVG
      ZMO(JL1,JL2) = SIMO(JL1,JL2)
    ENDDO
  ENDDO

!*       1.7   INVERSE MODE MATRIX

  ZEPS=100.0_JPRB*TINY(1.0_JPRB)
  CALL MINV(ZMO,NFLEVG,NFLEVG,ZWORK,ZDET,ZEPS,0,1)
  DO JL1=1,NFLEVG
    DO JL2=1,NFLEVG
      SIMI(JL1,JL2) = ZMO(JL1,JL2)
    ENDDO
  ENDDO

!*       1.8   PRINT OUT INFORMATION ON VERTICAL MODES

  IF (LCONMO) THEN
    WRITE(KULOUT,181) SITR,SIPR,(J,VAH(J-1),VBH(J-1),SIVP(J),J=1,NFLEVG)
    181 FORMAT('1VERTICAL MODES FOR SITR=',F6.1,' K;   SIPR=',F8.0,&
     & ' PA'///,' VERTICAL RESOLUTION         A(K)            B(K)',&
     & 26X,'EIGENVALUES '/&
     & ('0',20X,I4,G13.5,4X,G13.5,18X,G13.5))  
    WRITE(KULOUT,182) ZTES
    182 FORMAT(///'0LARGEST IMAGINARY PART OF EIGENVALUES:',G13.5)
    IF (ZTES /= 0) THEN
      WRITE(UNIT=KULOUT,FMT='('' IMAGINARY PARTS OF EIGENVALUES'')')
      WRITE(KULOUT,FMT='(14(1X,E8.2))')(ZFI(NFLEVG+1-J),J=1,NFLEVG)
    ENDIF
  ENDIF

!*       1.9   SOLVE INVERSE HELMOTZ EQUATION IF LSIDG=.T.

  IF (LSIDG) THEN
    SITIME=-1.0_JPRB
    CALL SUHEG
  ENDIF

ELSE

  SIVP(1)=REFGEO

  IF (LSIDG) THEN
    SITIME=-1.0_JPRB
    CALL SUHEG
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('SUSINMI',1,ZHOOK_HANDLE)
END SUBROUTINE SUSINMI
