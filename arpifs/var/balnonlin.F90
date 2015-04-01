SUBROUTINE BALNONLIN (YDLAP,PVOR,PZZP)

!**** *BALNONLIN*  - nonlinear balance equation

!     Purpose.
!     --------
!           calculate nonlinearly-balanced geopotential from vorticity

!**   Interface. CALL BALNONLIN (...)
!     ----------

!     Explicit arguments :
!     --------------------
!      Input:
!        PVOR (NFLEVL,KSPEC2) vorticity

!      Output:
!        PZZP (NFLEVL,KSPEC2) nonlinearly-balanced geopotential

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
!        T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMMP    , ONLY : YRMP
USE YOMGEM   , ONLY : YRGEM
USE YOMGSGEOM, ONLY : YRGSGEOM
USE YOMCST   , ONLY : RA
USE YOMLAP   , ONLY : TLAP

IMPLICIT NONE

TYPE(TLAP)        ,INTENT(IN)    :: YDLAP
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVOR(YRDIMV%NFLEVL,YRDIM%NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZZP(YRDIMV%NFLEVL,YRDIM%NSPEC2) 

REAL(KIND=JPRB) :: ZGP (YRDIM%NPROMA,6*YRDIMV%NFLEVG,(YRGEM%NGPTOT+YRDIM%NPROMA-1)/YRDIM%NPROMA), &
 & ZGPNSU (YRDIM%NPROMA,YRDIMV%NFLEVG,(YRGEM%NGPTOT+YRDIM%NPROMA-1)/YRDIM%NPROMA), &
 & ZGPNSV (YRDIM%NPROMA,YRDIMV%NFLEVG,(YRGEM%NGPTOT+YRDIM%NPROMA-1)/YRDIM%NPROMA), &
 & ZGP2(YRDIM%NPROMA,2*YRDIMV%NFLEVG,(YRGEM%NGPTOT+YRDIM%NPROMA-1)/YRDIM%NPROMA), &
 & ZVORL(YRDIMV%NFLEVL,YRDIM%NSPEC2), ZDIVL(YRDIMV%NFLEVL,YRDIM%NSPEC2)  

INTEGER(KIND=JPIM) :: JKGLO, ICEND, IBL, JLEV, INM, JMLOC, IM, JIR, JN, &
 & IOFF_VOR, IOFF_DIV, IOFF_U, IOFF_V, IOFF_EW_U, IOFF_EW_V  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "inv_trans.h"
#include "dir_trans.h"

!     ------------------------------------------------------------------

!      1. Transform to grid space

IF (LHOOK) CALL DR_HOOK('BALNONLIN',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YRDIM%NPROMA, NRESOL=>YRDIM%NRESOL, NSMAX=>YRDIM%NSMAX, &
 & NSPEC2=>YRDIM%NSPEC2, NUMP=>YRDIM%NUMP, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLEVL=>YRDIMV%NFLEVL, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & NBSETLEV=>YRMP%NBSETLEV)
ZDIVL(:,:) = 0.0_JPRB

CALL INV_TRANS (PSPVOR=PVOR, PSPDIV=ZDIVL, LDUVDER=.TRUE., &
 & LDVORGP=.TRUE., LDDIVGP=.TRUE., &
 & KRESOL=NRESOL, KPROMA=NPROMA, KVSETUV=NBSETLEV, PGP=ZGP)  

IOFF_VOR  = 0
IOFF_DIV  = NFLEVG
IOFF_U    = 2*NFLEVG
IOFF_V    = 3*NFLEVG
IOFF_EW_U = 4*NFLEVG
IOFF_EW_V = 5*NFLEVG

!      2. Calculate meridional derivatives of wind components

DO JKGLO=1,NGPTOT,NPROMA
  ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  DO JLEV=1,NFLEVG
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
     & (YRGSGEOM(IBL)%RCORI(1:ICEND)+ZGP(1:ICEND,JLEV+IOFF_VOR,IBL))  &
     & *ZGP(1:ICEND,JLEV+IOFF_V,IBL) &
     & -ZGP(1:ICEND,JLEV+IOFF_U,IBL)*ZGP(1:ICEND,JLEV+IOFF_EW_U,IBL) &
     & -ZGP(1:ICEND,JLEV+IOFF_V,IBL)*ZGP(1:ICEND,JLEV+IOFF_EW_V,IBL)   

    ZGP2(1:ICEND,NFLEVG+JLEV,IBL) = &
     & -(YRGSGEOM(IBL)%RCORI(1:ICEND)+ZGP(1:ICEND,JLEV+IOFF_VOR,IBL))  &
     & *ZGP(1:ICEND,JLEV+IOFF_U,IBL) &
     & -ZGP(1:ICEND,JLEV+IOFF_U,IBL)*ZGPNSU(1:ICEND,JLEV,IBL)        &
     & -ZGP(1:ICEND,JLEV+IOFF_V,IBL)*ZGPNSV(1:ICEND,JLEV,IBL)  
  ENDDO
ENDDO

!      4. Transform back to spectral space

CALL DIR_TRANS (PGP=ZGP2, PSPVOR=ZVORL, PSPDIV=ZDIVL, &
 & KVSETUV=NBSETLEV, KRESOL=NRESOL, KPROMA=NPROMA)  

!      5. Invert Laplacian to solve: del_squared (phi) = div(RHS)

DO JMLOC=1,NUMP
  IM=YDLAP%MYMS(JMLOC)
  DO JIR=0,MIN(1,IM)
    DO JN=IM,NSMAX
      INM=YDLAP%NASM0(IM)+(JN-IM)*2+JIR
      DO JLEV=1,NFLEVL
        PZZP(JLEV,INM)=YDLAP%RLAPIN(JN)*ZDIVL(JLEV,INM)
      ENDDO
    ENDDO
  ENDDO
ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('BALNONLIN',1,ZHOOK_HANDLE)
END SUBROUTINE BALNONLIN
