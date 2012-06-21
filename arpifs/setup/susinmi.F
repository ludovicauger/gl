!OCL  SCALAR
      SUBROUTINE SUSINMI(KULOUT)


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
      USE YOMCT0   , ONLY : LSIDG
      USE YOMDYN   , ONLY : SIALPH   ,SILNPR   ,SIDELP   ,SIRDEL   ,
     &            SITLAH   ,SITLAF   ,SIDPHI   ,SIB      ,SIMO     ,
     &            SIMI     ,SIVP     ,NSREFDHU ,NLOSP    ,NVLAG    ,
     &            NWLAG    ,NTLAG    ,NQLAG    ,NSPDLAG  ,NSVDLAG  ,
     &            NVINTSL  ,NITMP    ,NSITER   ,NSREFDH  ,NORMV    ,
     &            NSLTOR   ,NDLNPR   ,NODEC    ,TSTEP    ,REPS1    ,
     &            REPS2    ,RKROMA   ,REPSP1   ,REXPDH   ,HDIRVOR  ,
     &            HDIRDIV  ,HDIRT    ,HDIRQ    ,HDIRPD   ,HDIRVD   ,
     &            HDIRSV   ,HDIRSP   ,RSTRETE  ,REXPDHU  ,SLEVDHU  ,
     &            SLEVDHU2 ,HDURVOR  ,HDURDIV  ,HDURT    ,HDURQ    ,
     &            HDURPD   ,HDURVD   ,HDURSV   ,HDURSP   ,BETADT   ,
     &            BETAZQ   ,REFGEO   ,SIPR     ,SITR     ,SIQR     ,
     &            SITIME   ,FRANDH   ,SLEVDH   ,SLEVDH2  ,VMXPLA   ,
     &            VNORM    ,VMAX1    ,VMAX2    ,VESL     ,VESLA    ,
     &            FLCCRI   ,RFREIN   ,REPSM1   ,REPSM2   ,RCMSLP0  ,
     &            XIDT     ,VETAON   ,VETAOX   ,HDFRVOR  ,HDFRDIV  ,
     &            HDFRT    ,HDFRQ    ,HDFRPD   ,HDFRVD   ,HDFRSV   ,
     &            HDFRSP   ,LVADL    ,LVADRES  ,LFREIN   ,LADVAMV  ,
     &            LADVF    ,LCORAN   ,LIMPF    ,LQMW     ,LQMHW    ,
     &            LQMT     ,LQMHT    ,LQMP     ,LQMHP    ,LQMQ     ,
     &            LQMHQ    ,LQMV     ,LQMHV    ,LQMPD    ,LQMHPD   ,
     &            LQMVD    ,LQMHVD   ,L2TLAW   ,L2TLAT   ,LEVGO    ,
     &            L2TLFF   ,LHVSV    ,LAVTRA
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
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMDYN
!        COMMON YOMARG

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     GPPRE  - compute pressures
!     GPXYB  - compute auxillary variables for hybrid coordinates
!     SUSMAP - initialize coefficients for spectral multiplications
!              by (GM**2) (GM=map factor).
!     SUBMAT - compute vertical structure matrix B
!     SUHEG  - solve helmholtz equation if LSIDG=.T.
!     RG     - from EISPACK, eigenvalue/vector solver
!     SCORDO - sort eigenvalues/vectors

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
!     ------------------------------------------------------------------

#endif
      IMPLICIT LOGICAL(L)

#include "namdyn.h"

      PARAMETER(JPLL=1)
      REAL ZPRES(JPLL ,0:NFLEVG),ZPRESF(JPLL ,NFLEVG)
      REAL ZRPRE(JPLL ,  NFLEVG),ZRPP  (JPLL ,NFLEVG)
      REAL ZDELP(JPLL ,NFLEVG),ZRDELP(JPLL ,NFLEVG),ZLNPR(JPLL ,NFLEVG)
      REAL ZALPH(JPLL ,NFLEVG),ZRTGR(JPLL ,NFLEVG)
      REAL ZHEL(NFLEVG,NFLEVG),ZWORK(2*NFLEVG)
      REAL ZWO(NFLEVG+1),ZA(NFLEVG,NFLEVG),ZFR(NFLEVG)
      REAL ZFI(NFLEVG),ZMO(NFLEVG,NFLEVG)
      INTEGER IWO(NFLEVG+1)
      REAL ZL(0:NFLEVG,0:NFLEVG)
      REAL ZTL(0:NFLEVG,0:NFLEVG)
      REAL ZD(0:NFLEVG,NFLEVG)
      REAL ZDD(0:NFLEVG,NFLEVG)
      REAL ZAI(0:NFLEVG),ZAR(0:NFLEVG)
      REAL ZS(NFLEVG-2,NFLEVG)
!     ------------------------------------------------------------------

!*       1.    INITIALIZE SEMI-IMPLICIT AND VERTICAL NORMAL MODES.
!              ---------------------------------------------------

      ZDET=0.
      IER=0
      IF(NFLEVG.GT.1) THEN

!*       1.1   INITIALIZE SEMI-IMPLICIT COMPUTATION.

        DO JLON=1,JPLL
          ZPRES(JLON,NFLEVG)=SIPR
        ENDDO

        CALL GPPREH(JPLL,JPLL,JPLL,NFLEVG,VAH,VBH,ZPRES)
        CALL GPXYB(JPLL,JPLL,JPLL,NFLEVG,VDELB,VC,
     &   ZPRES,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP)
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
        IF(IER.NE.0)THEN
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
          ZSUM = 0.0
          DO JJ=1,NFLEVG
            IF (NORMV.EQ.0) ZSUM=ZSUM+SIMO(JJ,J)*SIMO(JJ,J)
            IF (NORMV.EQ.1) ZSUM=ZSUM+SIMO(JJ,J)*SIMO(JJ,J)*SIDELP(JJ)
          ENDDO
          IF (NORMV.EQ.1) ZSUM = ZSUM/SIPR/VNORM
          ZSUM = SQRT(ZSUM)
          DO JJ=1,NFLEVG
            SIMO(JJ,J) = SIMO(JJ,J)/ZSUM
          ENDDO
        ENDDO

!*       1.6   CHECK SIGNS OF VERTICAL MODES

        DO J=1,NFLEVG
          ISIGN = +1
          IF (SIMO(NFLEVG,J).LT.0.0) ISIGN = -ISIGN
          IF (ISIGN.EQ.-1) THEN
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

        ZEPS=100.0*TINY(1.0)
        CALL MINV(ZMO,NFLEVG,NFLEVG,ZWORK,ZDET,ZEPS,0,1)
        DO JL1=1,NFLEVG
          DO JL2=1,NFLEVG
            SIMI(JL1,JL2) = ZMO(JL1,JL2)
          ENDDO
        ENDDO

!*       1.8   PRINT OUT INFORMATION ON VERTICAL MODES

        IF (LCONMO) THEN
          WRITE(KULOUT,181) SITR,SIPR,
     &     (J,VAH(J-1),VBH(J-1),SIVP(J),J=1,NFLEVG)
 181      FORMAT('1VERTICAL MODES FOR SITR=',F6.1,' K;   SIPR=',F8.0,
     &     ' PA'///,' VERTICAL RESOLUTION         A(K)            B(K)',
     &     26X,'EIGENVALUES '/
     &     ('0',20X,I4,G13.5,4X,G13.5,18X,G13.5))
          WRITE(KULOUT,182) ZTES
 182      FORMAT(///'0LARGEST IMAGINARY PART OF EIGENVALUES:',G13.5)
          IF (ZTES.NE.0) THEN
            WRITE(UNIT=KULOUT,FMT='('' IMAGINARY PARTS OF 
     &       EIGENVALUES'')')
            WRITE(KULOUT,FMT='(14(1X,E8.2))')(ZFI(NFLEVG+1-J),J=1,
     &       NFLEVG)
          ENDIF
        ENDIF

!*       1.9   SOLVE INVERSE HELMOTZ EQUATION IF LSIDG=.T.

        IF (LSIDG) THEN
          SITIME=-1.
          CALL SUHEG
        ENDIF

      ELSE

        SIVP(1)=REFGEO

        IF (LSIDG) THEN
          SITIME=-1.
          CALL SUHEG
        ENDIF

      ENDIF


      RETURN
      END SUBROUTINE SUSINMI
