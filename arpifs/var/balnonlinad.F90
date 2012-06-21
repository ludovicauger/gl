SUBROUTINE BALNONLINAD (PVOR,PVOR7,PZZP)

!**** *BALNONLINAD*  - nonlinear balance equation *ADJOINT*

!     Purpose.
!     --------
!           calculate geopotential perturbation from vorticity perturbation
!           using the tabgent linear of the nonlinear balance equation

!**   Interface. CALL BALNONLINAD (...)
!     ----------

!     Explicit arguments :
!     --------------------
!      Input:
!        PVOR (NFLEVL,KSPEC2) vorticity perturbation
!        PVOR7(NFLEVL,KSPEC2) background vorticity

!      Output:
!        PZZP (NFLEVL,KSPEC2) balanced geopotential perturbation

!     Method.
!     -------
!       Solve the nonlinear balance equation.

!     Author.        Mike Fisher
!     -------

!     Modifications.
!     --------------
!        Original : 2002-01-17 Mike Fisher 
!        2003-01-10 Mike Fisher : Corrected a bug in the calculation of v.grad(v)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL, NSPEC2, NPROMA, NFLEVG, NUMP, NSMAX
USE YOMMP    , ONLY : NBSETLEV
USE YOMGEM   , ONLY : NGPTOT
USE YOMGC    , ONLY : GEMU, GSQM2, RCORI
USE YOMCST   , ONLY : RA
USE YOMLAP   , ONLY : NASM0, MYMS, RLAPIN


IMPLICIT NONE


REAL_B,INTENT(OUT)   :: PZZP(NFLEVL,NSPEC2)
REAL_B,INTENT(INOUT) :: PVOR(NFLEVL,NSPEC2), PVOR7(NFLEVL,NSPEC2)

REAL_B :: ZGP (NPROMA,6*NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
        & ZGP7(NPROMA,6*NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
        & ZGPNSU (NPROMA,NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
        & ZGPNSU7(NPROMA,NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
        & ZGPNSV (NPROMA,NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
        & ZGPNSV7(NPROMA,NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
        & ZGP2(NPROMA,2*NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
        & ZVORL(NFLEVL,NSPEC2), ZDIVL(NFLEVL,NSPEC2)

INTEGER_M :: JKGLO, ICEND, IBL, JLEV, INM, JMLOC, IM, JIR, JN, &
          &  IOFF_VOR, IOFF_DIV, IOFF_U, IOFF_V, IOFF_EW_U, IOFF_EW_V

INTERFACE
#include "inv_trans.h"
#include "inv_transad.h"
#include "dir_transad.h"
END INTERFACE

!     ------------------------------------------------------------------

!      1. Transform to grid space (background)

CALL GSTATS(1851,0)
ZDIVL(:,:) = 0.0_JPRB
CALL GSTATS(1851,1)

CALL INV_TRANS (PSPVOR=PVOR7, PSPDIV=ZDIVL, LDUVDER=.TRUE., &
              & LDVORGP=.TRUE., LDDIVGP=.TRUE., &
              & KPROMA=NPROMA, KVSETUV=NBSETLEV, PGP=ZGP7)

IOFF_VOR  = 0
IOFF_DIV  = NFLEVG
IOFF_U    = 2*NFLEVG
IOFF_V    = 3*NFLEVG
IOFF_EW_U = 4*NFLEVG
IOFF_EW_V = 5*NFLEVG

!      2. Calculate meridional derivatives of wind components (background)

CALL GSTATS(1873,0)
DO JKGLO=1,NGPTOT,NPROMA
  ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  DO JLEV=1,NFLEVG
    ZGPNSU7(1:ICEND,JLEV,IBL) =  ZGP7(1:ICEND,JLEV+IOFF_EW_V,IBL) &
                             & - ZGP7(1:ICEND,JLEV+IOFF_VOR,IBL)  &
                             & + ZGP7(1:ICEND,JLEV+IOFF_U,IBL)    &
                             &  *GEMU(JKGLO:JKGLO-1+ICEND)   &
                             &  /GSQM2(JKGLO:JKGLO-1+ICEND)/RA

    ZGPNSV7(1:ICEND,JLEV,IBL) =  ZGP7(1:ICEND,JLEV+IOFF_DIV,IBL)  &
                               - ZGP7(1:ICEND,JLEV+IOFF_EW_U,IBL) &
                             & + ZGP7(1:ICEND,JLEV+IOFF_V,IBL)    &
                             &  *GEMU(JKGLO:JKGLO-1+ICEND)   &
                             &  /GSQM2(JKGLO:JKGLO-1+ICEND)/RA

  ENDDO
ENDDO

!      5. Invert Laplacian to solve: del_squared (phi) = div(RHS)

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  DO JIR=0,MIN(1,IM)
    DO JN=IM,NSMAX
      INM=NASM0(IM)+(JN-IM)*2+JIR
      DO JLEV=1,NFLEVL
        ZDIVL(JLEV,INM) = RLAPIN(JN)*PZZP(JLEV,INM)
        PZZP (JLEV,INM) = 0.0_JPRB
      ENDDO
    ENDDO
  ENDDO
ENDDO

!      4. Transform back to spectral space

DO JKGLO=1,NGPTOT,NPROMA
  ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  ZGP2(1:ICEND,:,IBL) = 0.0_JPRB
ENDDO

ZVORL(:,:) = 0.0_JPRB
CALL GSTATS(1873,1)

CALL DIR_TRANSAD (PGP=ZGP2, PSPVOR=ZVORL, PSPDIV=ZDIVL, &
                & KVSETUV=NBSETLEV, KPROMA=NPROMA)

!      3. Calculate : RHS = -f(k x v) + v.grad(v) = -((f+zeta) x v + grad(v.v)/2)

CALL GSTATS(1851,0)
DO JKGLO=1,NGPTOT,NPROMA
  ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  DO JLEV=1,NFLEVG

    ZGPNSV(1:ICEND,JLEV,IBL) = &
           & -ZGP7(1:ICEND,JLEV+IOFF_V,IBL)*ZGP2(1:ICEND,NFLEVG+JLEV,IBL)

    ZGP(1:ICEND,JLEV+IOFF_V,IBL) = &
           & -ZGPNSV7(1:ICEND,JLEV,IBL)*ZGP2(1:ICEND,NFLEVG+JLEV,IBL)

    ZGPNSU (1:ICEND,JLEV,IBL) = &
           &  -ZGP7(1:ICEND,JLEV+IOFF_U,IBL)*ZGP2(1:ICEND,NFLEVG+JLEV,IBL)

    ZGP(1:ICEND,JLEV+IOFF_U,IBL) = &
           &  -ZGPNSU7(1:ICEND,JLEV,IBL)*ZGP2(1:ICEND,NFLEVG+JLEV,IBL)

    ZGP(1:ICEND,JLEV+IOFF_VOR,IBL) = &
           &  -ZGP7(1:ICEND,JLEV+IOFF_U,IBL)*ZGP2(1:ICEND,NFLEVG+JLEV,IBL)

    ZGP(1:ICEND,JLEV+IOFF_U,IBL) = ZGP(1:ICEND,JLEV+IOFF_U,IBL) &
           &  -(RCORI(JKGLO:JKGLO-1+ICEND)+ZGP7(1:ICEND,JLEV+IOFF_VOR,IBL)) &
           &  *ZGP2(1:ICEND,NFLEVG+JLEV,IBL)

    ZGP(1:ICEND,JLEV+IOFF_EW_V,IBL) = &
           &  -ZGP2(1:ICEND,JLEV,IBL)*ZGP7(1:ICEND,JLEV+IOFF_V,IBL)

    ZGP(1:ICEND,JLEV+IOFF_V,IBL) = ZGP(1:ICEND,JLEV+IOFF_V,IBL) &
           &  -ZGP2(1:ICEND,JLEV,IBL)*ZGP7(1:ICEND,JLEV+IOFF_EW_V,IBL) 

    ZGP (1:ICEND,JLEV+IOFF_EW_U,IBL) = &
           &  -ZGP7(1:ICEND,JLEV+IOFF_U,IBL)*ZGP2(1:ICEND,JLEV,IBL)

    ZGP(1:ICEND,JLEV+IOFF_U,IBL) = ZGP(1:ICEND,JLEV+IOFF_U,IBL) &
           &  -ZGP7(1:ICEND,JLEV+IOFF_EW_U,IBL)*ZGP2(1:ICEND,JLEV,IBL)

    ZGP(1:ICEND,JLEV+IOFF_VOR,IBL) = ZGP(1:ICEND,JLEV+IOFF_VOR,IBL) &
           &  +ZGP7(1:ICEND,JLEV+IOFF_V,IBL)*ZGP2(1:ICEND,JLEV,IBL)

    ZGP(1:ICEND,JLEV+IOFF_V,IBL) = ZGP(1:ICEND,JLEV+IOFF_V,IBL) &
           &  +(RCORI(JKGLO:JKGLO-1+ICEND)+ZGP7(1:ICEND,JLEV+IOFF_VOR,IBL)) &
           &  *ZGP2(1:ICEND,JLEV,IBL)

!      2. Calculate meridional derivatives of wind components

    ZGP (1:ICEND,JLEV+IOFF_DIV,IBL)  = ZGPNSV (1:ICEND,JLEV,IBL)

    ZGP (1:ICEND,JLEV+IOFF_EW_U,IBL) = ZGP (1:ICEND,JLEV+IOFF_EW_U,IBL) &
                                    & -ZGPNSV (1:ICEND,JLEV,IBL)

    ZGP (1:ICEND,JLEV+IOFF_V,IBL)    = ZGP (1:ICEND,JLEV+IOFF_V,IBL)    &
                                      & + ZGPNSV (1:ICEND,JLEV,IBL)        &
                                      &  *GEMU(JKGLO:JKGLO-1+ICEND)     &
                                      &  /GSQM2(JKGLO:JKGLO-1+ICEND)/RA

    ZGP (1:ICEND,JLEV+IOFF_EW_V,IBL) = ZGP (1:ICEND,JLEV+IOFF_EW_V,IBL) &
                                    & +ZGPNSU (1:ICEND,JLEV,IBL)

    ZGP (1:ICEND,JLEV+IOFF_VOR,IBL)  = ZGP (1:ICEND,JLEV+IOFF_VOR,IBL) &
                                    & -ZGPNSU (1:ICEND,JLEV,IBL)

    ZGP (1:ICEND,JLEV+IOFF_U,IBL)    = ZGP (1:ICEND,JLEV+IOFF_U,IBL) &
                                   & + ZGPNSU (1:ICEND,JLEV,IBL)     &
                                   &  *GEMU(JKGLO:JKGLO-1+ICEND)     &
                                   &  /GSQM2(JKGLO:JKGLO-1+ICEND)/RA
  ENDDO
ENDDO
CALL GSTATS(1851,1)

!      1. Transform to grid space

CALL INV_TRANSAD (PSPVOR=ZVORL, PSPDIV=ZDIVL, LDUVDER=.TRUE., &
                & LDVORGP=.TRUE., LDDIVGP=.TRUE., &
                & KPROMA=NPROMA, KVSETUV=NBSETLEV, PGP=ZGP)

PVOR(:,:) = PVOR(:,:) + ZVORL(:,:)

RETURN
END SUBROUTINE BALNONLINAD
