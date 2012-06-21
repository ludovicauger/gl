!OCL  SCALAR
SUBROUTINE SUSINMI(KULOUT)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
USE YOMCT0   , ONLY : LSIDG
USE YOMDYN   , ONLY : SIALPH   ,SILNPR   ,SIDELP   ,SIRDEL   ,&
            &SITLAH   ,SITLAF   ,SIDPHI   ,SIB      ,SIMO     ,&
            &SIMI     ,SIVP     ,NORMV    ,REFGEO   ,SIPR     ,&
            &SITR     ,SITIME   ,VNORM    ,RWTORO   ,VCFLTORO ,&
            &LADVFW   ,VCAK     ,VCTR     ,VCPR
USE YOMCST   , ONLY : RG       ,RD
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
!     ------------------------------------------------------------------

#endif

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ISAMAX



!     DUMMY INTEGER SCALARS
INTEGER_M :: KULOUT



!     LOCAL INTEGER PARAMETERS
INTEGER_M :: JPLL

PARAMETER(JPLL=1)
REAL_B :: ZPRES(JPLL ,0:NFLEVG),ZPRESF(JPLL ,NFLEVG)
REAL_B :: ZRPRE(JPLL ,  NFLEVG),ZRPP  (JPLL ,NFLEVG)
REAL_B :: ZDELP(JPLL ,NFLEVG),ZRDELP(JPLL ,NFLEVG),ZLNPR(JPLL ,NFLEVG)
REAL_B :: ZALPH(JPLL ,NFLEVG),ZRTGR(JPLL ,NFLEVG)
REAL_B :: ZHEL(NFLEVG,NFLEVG),ZWORK(2*NFLEVG)
REAL_B :: ZWO(NFLEVG+1),ZA(NFLEVG,NFLEVG),ZFR(NFLEVG)
REAL_B :: ZFI(NFLEVG),ZMO(NFLEVG,NFLEVG)
INTEGER_M :: IWO(NFLEVG+1)
REAL_B :: ZL(0:NFLEVG,0:NFLEVG)
REAL_B :: ZTL(0:NFLEVG,0:NFLEVG)
REAL_B :: ZD(0:NFLEVG,NFLEVG)
REAL_B :: ZDD(0:NFLEVG,NFLEVG)
REAL_B :: ZAI(0:NFLEVG),ZAR(0:NFLEVG)
REAL_B :: ZS(NFLEVG-2,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IER, ISIGN, J, JJ, JL1, JL2, JLEV, JLON,&
             &NDLNPR, NITMP, NLOSP, NQLAG, NSITER, NSLTOR, &
             &NSPDLAG, NSREFDH, NSREFDHU, NSVDLAG, NTLAG, &
             &NVLAG, NWLAG

!     LOCAL LOGICAL SCALARS
LOGICAL :: L2TLFF, LADVAMV, LADVF, LCORAN, LCUTRA, LELTRA,&
           &LEVGO, LFREIN, LHVSV, LHVO3, LIMPF, LLN2HYD, LMASPRT, &
           &LQMHP, LQMHPD, LQMHQ, LQMHT, LQMHV, LQMHVD, &
           &LQMHW, LQMP, LQMPD, LQMQ, LQMT, LQMV, LQMVD, &
           &LQMW, LSETTLS, LVADRES,LSIMPLE_FIRST,LSIMPLE_LAST, &
           &LSIMPLE_ITER

!     LOCAL REAL SCALARS
REAL_B :: BETADT, BETAZQ, FLCCRI, FRANDH, HDFRDIV,&
          &HDFRPD, HDFRQ, HDFRO3, HDFRSP, HDFRSV, HDFRT, HDFRVD, &
          &HDFRVOR, HDIRDIV, HDIRPD, HDIRQ, HDIRO3, HDIRSP, &
          &HDIRSV, HDIRT, HDIRVD, HDIRVOR, HDURDIV, &
          &HDURPD, HDURQ, HDURO3, HDURSP, HDURSV, HDURT, HDURVD, &
          &HDURVOR, RCMSLP0, REPS1, REPS2, REPSM1, REPSM2, &
          &REPSP1, REXPDH, REXPDHU, RFREIN,  &
          &RPRESCR, RSTRETE, RTEMRB, SIPRUB, SIQR, SITRUB, &
          &SLEVDH, SLEVDH2, SLEVDHU, SLEVDHU2, TSTEP, &
          &VESL, VETAON, VETAOX, VMAX1, VMAX2, VMXPLA, &
          &XIDT, ZDET, ZEPS, ZSUM, ZTES


#include "namdyn.h"

!     ------------------------------------------------------------------

!*       1.    INITIALIZE SEMI-IMPLICIT AND VERTICAL NORMAL MODES.
!              ---------------------------------------------------

ZDET=0._JPRB
IER=0
IF(NFLEVG > 1) THEN

!*       1.1   INITIALIZE SEMI-IMPLICIT COMPUTATION.

  DO JLON=1,JPLL
    ZPRES(JLON,NFLEVG)=SIPR
  ENDDO

  CALL GPPREH(JPLL,JPLL,JPLL,NFLEVG,VAH,VBH,ZPRES)
  CALL GPXYB(JPLL,JPLL,JPLL,NFLEVG,VDELB,VC,&
   &ZPRES,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP)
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
! NORMV = 0 : L2-NORM IS USED , > X(J)**2 = 1.
!                               --
!                               --
! NORMV = 1 : NEW SCALING     , > X(J)**2 *DP(J)/PSOL = VNORM
!                               --
!  (PRESERVING THE AMPLITUDE OF THE EIGENMODE AS THE VERTICAL RESOLUTION
!   -NFLEV- CHANGES , C.TEMPERTON  09/91)

  DO J=1,NFLEVG
    ZSUM = 0._JPRB
    DO JJ=1,NFLEVG
      IF (NORMV == 0) ZSUM=ZSUM+SIMO(JJ,J)*SIMO(JJ,J)
      IF (NORMV == 1) ZSUM=ZSUM+SIMO(JJ,J)*SIMO(JJ,J)*SIDELP(JJ)
    ENDDO
    IF (NORMV == 1) ZSUM = ZSUM/SIPR/VNORM
    ZSUM = SQRT(ZSUM)
    DO JJ=1,NFLEVG
      SIMO(JJ,J) = SIMO(JJ,J)/ZSUM
    ENDDO
  ENDDO

!*       1.6   CHECK SIGNS OF VERTICAL MODES

  DO J=1,NFLEVG
    ISIGN = +1
    IF (SIMO(NFLEVG,J) < _ZERO_) ISIGN = -ISIGN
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

  ZEPS=100.0_JPRB*TINY(_ONE_)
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
     &' PA'///,' VERTICAL RESOLUTION         A(K)            B(K)',&
     &26X,'EIGENVALUES '/&
     &('0',20X,I4,G13.5,4X,G13.5,18X,G13.5))
    WRITE(KULOUT,182) ZTES
    182 FORMAT(///'0LARGEST IMAGINARY PART OF EIGENVALUES:',G13.5)
    IF (ZTES /= 0) THEN
      WRITE(UNIT=KULOUT,FMT='('' IMAGINARY PARTS OF EIGENVALUES'')')
      WRITE(KULOUT,FMT='(14(1X,E8.2))')(ZFI(NFLEVG+1-J),J=1,NFLEVG)
    ENDIF
  ENDIF

!*       1.9   SOLVE INVERSE HELMOTZ EQUATION IF LSIDG=.T.

  IF (LSIDG) THEN
    SITIME=-_ONE_
    CALL SUHEG
  ENDIF

ELSE

  SIVP(1)=REFGEO

  IF (LSIDG) THEN
    SITIME=-_ONE_
    CALL SUHEG
  ENDIF

ENDIF


RETURN
END SUBROUTINE SUSINMI
