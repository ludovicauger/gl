SUBROUTINE EBALNONLINTL (PVOR,PVOR7,PZZP)

!**** *EBALNONLINTL*  - nonlinear balance equation *TL*

!     Purpose.
!     --------
!           calculate geopotential perturbation from vorticity perturbation
!           using the tabgent linear of the nonlinear balance equation

!**   Interface. CALL EBALNONLINTL (...)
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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YEMLAP   , ONLY : NPME    ,RLEPINM, NESM0, NCPL4M

USE YOMDIM   , ONLY : NFLEVL, NSPEC2, NPROMA, NFLEVG, NUMP
USE YOMMP    , ONLY : NBSETLEV
USE YOMGEM   , ONLY : NGPTOT
USE YOMGC    , ONLY : GEMU, GSQM2, RCORI
USE YOMCST   , ONLY : RA
USE YOMLAP   , ONLY : MYMS

IMPLICIT NONE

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

INTEGER(KIND=JPIM) :: JKGLO, ICEND, IBL, JLEV, INM, JMLOC, IM, JN, &
 & IOFF_VOR, IOFF_DIV, IOFF_U, IOFF_V, IOFF_EW_U, IOFF_EW_V  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: ZMEANU(NFLEVL), ZMEANV(NFLEVL) 

INTERFACE
#include "einv_trans.h"
#include "edir_trans.h"
END INTERFACE

!     ------------------------------------------------------------------

!      1. Transform to grid space

IF (LHOOK) CALL DR_HOOK('EBALNONLINTL',0,ZHOOK_HANDLE)

DO JN=1,NSPEC2
  DO IM=1,NFLEVL
    ZDIVL(IM,JN) = 0.0_JPRB
  ENDDO
ENDDO

DO IM=1,NFLEVL
  ZMEANU(IM) = 0.0_JPRB
  ZMEANV(IM) = 0.0_JPRB
ENDDO
  
CALL EINV_TRANS (PSPVOR=PVOR7, PSPDIV=ZDIVL, LDUVDER=.TRUE., &
 & LDVORGP=.TRUE., LDDIVGP=.TRUE., &
 & KPROMA=NPROMA, KVSETUV=NBSETLEV, PGP=ZGP7, PMEANU=ZMEANU, &
 & PMEANV=ZMEANV)  

CALL EINV_TRANS (PSPVOR=PVOR, PSPDIV=ZDIVL, LDUVDER=.TRUE., &
 & LDVORGP=.TRUE., LDDIVGP=.TRUE., &
 & KPROMA=NPROMA, KVSETUV=NBSETLEV, PGP=ZGP, PMEANU=ZMEANU, &
 & PMEANV=ZMEANV)  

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
     & *GEMU(JKGLO:JKGLO-1+ICEND)   &
     & /GSQM2(JKGLO:JKGLO-1+ICEND)/RA  

    ZGPNSV7(1:ICEND,JLEV,IBL) =  ZGP7(1:ICEND,JLEV+IOFF_DIV,IBL)  &
     & - ZGP7(1:ICEND,JLEV+IOFF_EW_U,IBL) &
     & + ZGP7(1:ICEND,JLEV+IOFF_V,IBL)    &
     & *GEMU(JKGLO:JKGLO-1+ICEND)   &
     & /GSQM2(JKGLO:JKGLO-1+ICEND)/RA  

    ZGPNSU (1:ICEND,JLEV,IBL) =  ZGP (1:ICEND,JLEV+IOFF_EW_V,IBL) &
     & - ZGP (1:ICEND,JLEV+IOFF_VOR,IBL)  &
     & + ZGP (1:ICEND,JLEV+IOFF_U,IBL)    &
     & *GEMU(JKGLO:JKGLO-1+ICEND)   &
     & /GSQM2(JKGLO:JKGLO-1+ICEND)/RA  

    ZGPNSV (1:ICEND,JLEV,IBL) =  ZGP (1:ICEND,JLEV+IOFF_DIV,IBL)  &
     & - ZGP (1:ICEND,JLEV+IOFF_EW_U,IBL) &
     & + ZGP (1:ICEND,JLEV+IOFF_V,IBL)    &
     & *GEMU(JKGLO:JKGLO-1+ICEND)   &
     & /GSQM2(JKGLO:JKGLO-1+ICEND)/RA  

!      3. Calculate : RHS = -(f k x v + v.grad(v)) = -((f+zeta) x v + grad(v.v)/2)

    ZGP2(1:ICEND,JLEV,IBL) = &
     & (RCORI(JKGLO:JKGLO-1+ICEND)+ZGP7(1:ICEND,JLEV+IOFF_VOR,IBL))   &
     & *ZGP (1:ICEND,JLEV+IOFF_V,IBL)                             &
     & +                            ZGP (1:ICEND,JLEV+IOFF_VOR,IBL)    &
     & *ZGP7(1:ICEND,JLEV+IOFF_V,IBL)                             &
     & -ZGP (1:ICEND,JLEV+IOFF_U,IBL)*ZGP7(1:ICEND,JLEV+IOFF_EW_U,IBL) &
     & -ZGP7(1:ICEND,JLEV+IOFF_U,IBL)*ZGP (1:ICEND,JLEV+IOFF_EW_U,IBL) &
     & -ZGP (1:ICEND,JLEV+IOFF_V,IBL)*ZGP7(1:ICEND,JLEV+IOFF_EW_V,IBL) &
     & -ZGP7(1:ICEND,JLEV+IOFF_V,IBL)*ZGP (1:ICEND,JLEV+IOFF_EW_V,IBL)  

    ZGP2(1:ICEND,NFLEVG+JLEV,IBL) = &
     & -(RCORI(JKGLO:JKGLO-1+ICEND)+ZGP7(1:ICEND,JLEV+IOFF_VOR,IBL))   &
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

CALL EDIR_TRANS (PGP=ZGP2, PSPVOR=ZVORL, PSPDIV=ZDIVL, &
 & KVSETUV=NBSETLEV, KPROMA=NPROMA, PMEANU=ZMEANU, &
 & PMEANV=ZMEANV)  

!      5. Invert Laplacian to solve: del_squared (phi) = div(RHS)

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  DO JN=0,NCPL4M(IM)-1
    INM=NESM0(IM)+JN
    IF(IM == 0 .AND. JN == 0)THEN
      DO JLEV=1,NFLEVL
        PZZP(JLEV,INM)=0.0_JPRB
      ENDDO
    ELSE
      DO JLEV=1,NFLEVL
        PZZP(JLEV,INM)=RLEPINM(NPME(IM)+JN/4)*ZDIVL(JLEV,INM)
      ENDDO
    ENDIF
  ENDDO
ENDDO



IF (LHOOK) CALL DR_HOOK('EBALNONLINTL',1,ZHOOK_HANDLE)
END SUBROUTINE EBALNONLINTL
