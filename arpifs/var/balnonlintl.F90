SUBROUTINE BALNONLINTL (YDLAP,PVOR,PVOR7,PZZP)

!**** *BALNONLINTL*  - nonlinear balance equation *TL*

!     Purpose.
!     --------
!           calculate geopotential perturbation from vorticity perturbation
!           using the tabgent linear of the nonlinear balance equation

!**   Interface. CALL BALNONLINTL (...)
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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : NSPEC2, NPROMA, NUMP, NSMAX
USE YOMDIMV  , ONLY : NFLEVL, NFLEVG
USE YOMMP    , ONLY : NBSETLEV
USE YOMGEM   , ONLY : NGPTOT
USE YOMGC    , ONLY : YRGSGEOM
USE YOMCST   , ONLY : RA
USE YOMLAP   , ONLY : TYPE_LAP

IMPLICIT NONE

TYPE(TYPE_LAP)    ,INTENT(IN)    :: YDLAP
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVOR(NFLEVL,NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVOR7(NFLEVL,NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZZP(NFLEVL,NSPEC2) 

REAL(KIND=JPRB) :: ZGP (NPROMA,6*NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
 & ZGP7(NPROMA,6*NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
 & ZGPNSU (NPROMA,NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
 & ZGPNSU7(NPROMA,NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
 & ZGPNSV (NPROMA,NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
 & ZGPNSV7(NPROMA,NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
 & ZGP2(NPROMA,2*NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
 & ZVORL(NFLEVL,NSPEC2), ZDIVL(NFLEVL,NSPEC2)  

INTEGER(KIND=JPIM) :: JKGLO, ICEND, IBL, JLEV, INM, JMLOC, IM, JIR, JN, &
 & IOFF_VOR, IOFF_DIV, IOFF_U, IOFF_V, IOFF_EW_U, IOFF_EW_V  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "inv_trans.h"
#include "dir_trans.h"
END INTERFACE

!     ------------------------------------------------------------------

!      1. Transform to grid space

IF (LHOOK) CALL DR_HOOK('BALNONLINTL',0,ZHOOK_HANDLE)
DO JN=1,NSPEC2
  DO IM=1,NFLEVL
    ZDIVL(IM,JN) = 0.0_JPRB
  ENDDO
ENDDO

CALL INV_TRANS (PSPVOR=PVOR7, PSPDIV=ZDIVL, LDUVDER=.TRUE., &
 & LDVORGP=.TRUE., LDDIVGP=.TRUE., &
 & KPROMA=NPROMA, KVSETUV=NBSETLEV, PGP=ZGP7)  

CALL INV_TRANS (PSPVOR=PVOR, PSPDIV=ZDIVL, LDUVDER=.TRUE., &
 & LDVORGP=.TRUE., LDDIVGP=.TRUE., &
 & KPROMA=NPROMA, KVSETUV=NBSETLEV, PGP=ZGP)  

IOFF_VOR  = 0
IOFF_DIV  = NFLEVG
IOFF_U    = 2*NFLEVG
IOFF_V    = 3*NFLEVG
IOFF_EW_U = 4*NFLEVG
IOFF_EW_V = 5*NFLEVG

!      2. Calculate meridional derivatives of wind components

CALL GSTATS(1225,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) &
!$OMP& PRIVATE(JKGLO,ICEND,IBL,JLEV,ZGPNSU7,ZGPNSV7,ZGPNSU,ZGPNSV)
DO JKGLO=1,NGPTOT,NPROMA
  ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  DO JLEV=1,NFLEVG
    ZGPNSU7(1:ICEND,JLEV,IBL) =  ZGP7(1:ICEND,JLEV+IOFF_EW_V,IBL) &
     & - ZGP7(1:ICEND,JLEV+IOFF_VOR,IBL)  &
     & + ZGP7(1:ICEND,JLEV+IOFF_U,IBL)    &
     & *YRGSGEOM(IBL)%GEMU(1:ICEND)   &
     & /YRGSGEOM(IBL)%GSQM2(1:ICEND)/RA  

    ZGPNSV7(1:ICEND,JLEV,IBL) =  ZGP7(1:ICEND,JLEV+IOFF_DIV,IBL)  &
     & - ZGP7(1:ICEND,JLEV+IOFF_EW_U,IBL) &
     & + ZGP7(1:ICEND,JLEV+IOFF_V,IBL)    &
     & *YRGSGEOM(IBL)%GEMU(1:ICEND)   &
     & /YRGSGEOM(IBL)%GSQM2(1:ICEND)/RA  

    ZGPNSU (1:ICEND,JLEV,IBL) =  ZGP (1:ICEND,JLEV+IOFF_EW_V,IBL) &
     & - ZGP (1:ICEND,JLEV+IOFF_VOR,IBL)  &
     & + ZGP (1:ICEND,JLEV+IOFF_U,IBL)    &
     & *YRGSGEOM(IBL)%GEMU(1:ICEND)   &
     & /YRGSGEOM(IBL)%GSQM2(1:ICEND)/RA  

    ZGPNSV (1:ICEND,JLEV,IBL) =  ZGP (1:ICEND,JLEV+IOFF_DIV,IBL)  &
     & - ZGP (1:ICEND,JLEV+IOFF_EW_U,IBL) &
     & + ZGP (1:ICEND,JLEV+IOFF_V,IBL)    &
     & *YRGSGEOM(IBL)%GEMU(1:ICEND)   &
     & /YRGSGEOM(IBL)%GSQM2(1:ICEND)/RA  

!      3. Calculate : RHS = -(f k x v + v.grad(v)) = -((f+zeta) x v + grad(v.v)/2)

    ZGP2(1:ICEND,JLEV,IBL) = &
     & (YRGSGEOM(IBL)%RCORI(1:ICEND)+ZGP7(1:ICEND,JLEV+IOFF_VOR,IBL))   &
     & *ZGP (1:ICEND,JLEV+IOFF_V,IBL)                             &
     & +                            ZGP (1:ICEND,JLEV+IOFF_VOR,IBL)    &
     & *ZGP7(1:ICEND,JLEV+IOFF_V,IBL)                             &
     & -ZGP (1:ICEND,JLEV+IOFF_U,IBL)*ZGP7(1:ICEND,JLEV+IOFF_EW_U,IBL) &
     & -ZGP7(1:ICEND,JLEV+IOFF_U,IBL)*ZGP (1:ICEND,JLEV+IOFF_EW_U,IBL) &
     & -ZGP (1:ICEND,JLEV+IOFF_V,IBL)*ZGP7(1:ICEND,JLEV+IOFF_EW_V,IBL) &
     & -ZGP7(1:ICEND,JLEV+IOFF_V,IBL)*ZGP (1:ICEND,JLEV+IOFF_EW_V,IBL)  

    ZGP2(1:ICEND,NFLEVG+JLEV,IBL) = &
     & -(YRGSGEOM(IBL)%RCORI(1:ICEND)+ZGP7(1:ICEND,JLEV+IOFF_VOR,IBL))   &
     & *ZGP (1:ICEND,JLEV+IOFF_U,IBL)                             &
     & -                            ZGP (1:ICEND,JLEV+IOFF_VOR,IBL)    &
     & *ZGP7(1:ICEND,JLEV+IOFF_U,IBL)&
     & -ZGP (1:ICEND,JLEV+IOFF_U,IBL)*ZGPNSU7(1:ICEND,JLEV,IBL)        &
     & -ZGP7(1:ICEND,JLEV+IOFF_U,IBL)*ZGPNSU (1:ICEND,JLEV,IBL)        &
     & -ZGP (1:ICEND,JLEV+IOFF_V,IBL)*ZGPNSV7(1:ICEND,JLEV,IBL)        &
     & -ZGP7(1:ICEND,JLEV+IOFF_V,IBL)*ZGPNSV (1:ICEND,JLEV,IBL)  

  ENDDO
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1225,1)

!      4. Transform back to spectral space

CALL DIR_TRANS (PGP=ZGP2, PSPVOR=ZVORL, PSPDIV=ZDIVL, &
 & KVSETUV=NBSETLEV, KPROMA=NPROMA)  

!      5. Invert Laplacian to solve: del_squared (phi) = div(RHS)

DO JMLOC=1,NUMP
  IM=YDLAP%MYMS(JMLOC)
! DO JIR=0,MIN(1,IM)
  DO JIR=0,1
    DO JN=IM,NSMAX
      INM=YDLAP%NASM0(IM)+(JN-IM)*2+JIR
      IF(IM == 0 .AND. JIR == 1)THEN
        DO JLEV=1,NFLEVL
          PZZP(JLEV,INM)=0.0_JPRB
        ENDDO
      ELSE
        DO JLEV=1,NFLEVL
          PZZP(JLEV,INM)=YDLAP%RLAPIN(JN)*ZDIVL(JLEV,INM)
        ENDDO
      ENDIF
    ENDDO
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('BALNONLINTL',1,ZHOOK_HANDLE)
END SUBROUTINE BALNONLINTL
