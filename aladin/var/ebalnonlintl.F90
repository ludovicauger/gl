SUBROUTINE EBALNONLINTL (YDLAP,YDLEP,PVOR,PVOR7,PZZP)

!**** *EBALNONLINTL*  - nonlinear balance equation *TL*

!     Purpose.
!     --------
!           calculate geopotential perturbation from vorticity perturbation
!           using the tangent linear of the nonlinear balance equation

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
!        G. Faure     25-sep-2008 optional scale-dependent relaxation of balance, 
!        and removal of (small, but irrelevant for plane geometry) curvature terms 
!        T. Montmerle (May 2011) : oopsimization
!        M. Plu     29-feb-2012 relaxation is applied on vorticity, and a
!	 threshold on background vorticity is introduced (optional)
!        B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                               and renamed function
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YEMLAP   , ONLY : TYPE_LEP
USE YEMGEO   , ONLY : ELY
USE YOMDIM   , ONLY : NSPEC2, NPROMA, NUMP, NSMAX, NMSMAX
USE YOMDIMV  , ONLY : NFLEVL, NFLEVG
USE YOMMP    , ONLY : NBSETLEV
USE YOMGEM   , ONLY : NGPTOT
USE YOMGC    , ONLY : YRGSGEOM
USE YOMCST   , ONLY : RPI
USE YOMLAP   , ONLY : TYPE_LAP 
USE YOMJG    , ONLY : JB_STRUCT ! ELC, THRVORTNL, LJB_NONLINEAR_BALANCE_RELAX
                        !LJB_NONLINEAR_BALANCE_THR, THRVORTNL
!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVOR(NFLEVL,NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVOR7(NFLEVL,NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZZP(NFLEVL,NSPEC2) 
TYPE(TYPE_LAP)    ,INTENT(IN)    :: YDLAP
TYPE(TYPE_LEP)    ,INTENT(IN)    :: YDLEP

!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZVOR7REL(NFLEVL,NSPEC2), ZVORREL(NFLEVL,NSPEC2)
REAL(KIND=JPRB) :: ZGP (NPROMA,6*NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
 & ZGP7(NPROMA,6*NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
 & ZGPNSU (NPROMA,NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
 & ZGPNSU7(NPROMA,NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
 & ZGPNSV (NPROMA,NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
 & ZGPNSV7(NPROMA,NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
 & ZGP2(NPROMA,2*NFLEVG,(NGPTOT+NPROMA-1)/NPROMA), &
 & ZVORL(NFLEVL,NSPEC2), ZDIVL(NFLEVL,NSPEC2), &
 & ZGPVOR7REL (NPROMA,NFLEVG,(NGPTOT+NPROMA-1)/NPROMA)

INTEGER(KIND=JPIM) :: JKGLO, ICEND, IBL, JLEV, INM, JMLOC, IN, IM, JN, &
 & IOFF_VOR, IOFF_DIV, IOFF_U, IOFF_V, IOFF_EW_U, IOFF_EW_V, &
  & IKSTAR, IKSTAR_ELC
  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: ZMEANU(NFLEVL), ZMEANV(NFLEVL)

REAL(KIND=JPRB) :: ZRELAX

!     ------------------------------------------------------------------

#include "einv_trans.h"
#include "edir_trans.h"

#include "fkstar.func.h" 
#include "ereespe.intfb.h"
#include "esperee.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EBALNONLINTL',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!      1. Transform to grid space

DO JN=1,NSPEC2
  DO JLEV=1,NFLEVL
    ZDIVL(JLEV,JN) = 0.0_JPRB
  ENDDO
ENDDO

DO JLEV=1,NFLEVL
  ZMEANU(JLEV) = 0.0_JPRB
  ZMEANV(JLEV) = 0.0_JPRB
ENDDO

IOFF_VOR  = 0
IOFF_DIV  = NFLEVG
IOFF_U    = 2*NFLEVG
IOFF_V    = 3*NFLEVG
IOFF_EW_U = 4*NFLEVG
IOFF_EW_V = 5*NFLEVG

IF (JB_STRUCT%CONFIG%LJB_NONLINEAR_BALANCE_RELAX) THEN
 !apply relaxation on background vorticity and perturbation

 ! Calculation of the associated total wave number,
 ! following the convention of the function FKSTAR
 IKSTAR_ELC=INT(ELY/JB_STRUCT%CONFIG%ELC+0.49)

 ! Note that the shape of the spectral relaxation function
 ! is inspired by the spectral filter used in fltbgerr.F90
 DO JMLOC=1,NUMP
  IM=YDLAP%MYMS(JMLOC)
  DO JN=0,YDLEP%NCPL4M(IM)-1
    INM=YDLEP%NESM0(IM)+JN
    IN=JN/4
    IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
    ZRELAX = COS(0.5_JPRB*RPI* &
      & REAL(MIN(IKSTAR,IKSTAR_ELC),JPRB)/REAL(IKSTAR_ELC,JPRB))**2
    DO JLEV=1,NFLEVL
      ZVOR7REL(JLEV,INM)=ZRELAX*PVOR7(JLEV,INM)
      ZVORREL(JLEV,INM)=ZRELAX*PVOR(JLEV,INM)
    ENDDO
  ENDDO
 ENDDO
ELSE
 ZVOR7REL = PVOR7
 ZVORREL = PVOR
ENDIF

IF (JB_STRUCT%CONFIG%LJB_NONLINEAR_BALANCE_THR) THEN

 CALL ESPEREE(NFLEVL,NFLEVG,ZVOR7REL,ZGPVOR7REL) 

 !Apply threshold on background vorticity
 DO JKGLO=1,NGPTOT,NPROMA
   ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
   IBL=(JKGLO-1)/NPROMA+1
   DO JLEV=1,NFLEVG
     DO IM = 1, ICEND
       IF (ZGPVOR7REL(IM,JLEV,IBL)>JB_STRUCT%CONFIG%THRVORTNL) THEN
         ZGPVOR7REL(IM,JLEV,IBL)=JB_STRUCT%CONFIG%THRVORTNL
       ELSEIF (ZGPVOR7REL(IM,JLEV,IBL)<-JB_STRUCT%CONFIG%THRVORTNL) THEN
         ZGPVOR7REL(IM,JLEV,IBL)=-JB_STRUCT%CONFIG%THRVORTNL
       ENDIF
     ENDDO
   ENDDO
 ENDDO

 CALL EREESPE(NFLEVL,NFLEVG,ZVOR7REL,ZGPVOR7REL) 

ENDIF

CALL EINV_TRANS (PSPVOR=ZVOR7REL, PSPDIV=ZDIVL, LDUVDER=.TRUE., &
 & LDVORGP=.TRUE., LDDIVGP=.TRUE., &
 & KPROMA=NPROMA, KVSETUV=NBSETLEV, PGP=ZGP7, PMEANU=ZMEANU, &
 & PMEANV=ZMEANV)  

CALL EINV_TRANS (PSPVOR=ZVORREL, PSPDIV=ZDIVL, LDUVDER=.TRUE., &
 & LDVORGP=.TRUE., LDDIVGP=.TRUE., &
 & KPROMA=NPROMA, KVSETUV=NBSETLEV, PGP=ZGP, PMEANU=ZMEANU, &
 & PMEANV=ZMEANV)  


!      2. Calculate meridional derivatives of wind components

CALL GSTATS(1225,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) &
!$OMP& PRIVATE(JKGLO,ICEND,IBL,JLEV,ZGPNSU7,ZGPNSV7,ZGPNSU,ZGPNSV)
DO JKGLO=1,NGPTOT,NPROMA
  ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  DO JLEV=1,NFLEVG
    ZGPNSU7(1:ICEND,JLEV,IBL) =  ZGP7(1:ICEND,JLEV+IOFF_EW_V,IBL) &
     & - ZGP7(1:ICEND,JLEV+IOFF_VOR,IBL)  
!     & + ZGP7(1:ICEND,JLEV+IOFF_U,IBL)    &
!     & *YRGSGEOM(IBL)%GEMU(1:ICEND)   &
!     & /YRGSGEOM(IBL)%GSQM2(1:ICEND)/RA  

    ZGPNSV7(1:ICEND,JLEV,IBL) =  ZGP7(1:ICEND,JLEV+IOFF_DIV,IBL)  &
     & - ZGP7(1:ICEND,JLEV+IOFF_EW_U,IBL) 
!     & + ZGP7(1:ICEND,JLEV+IOFF_V,IBL)    &
!     & *YRGSGEOM(IBL)%GEMU(1:ICEND)   &
!     & /YRGSGEOM(IBL)%GSQM2(1:ICEND)/RA  

    ZGPNSU (1:ICEND,JLEV,IBL) =  ZGP (1:ICEND,JLEV+IOFF_EW_V,IBL) &
     & - ZGP (1:ICEND,JLEV+IOFF_VOR,IBL)  
!     & + ZGP (1:ICEND,JLEV+IOFF_U,IBL)    &
!     & *YRGSGEOM(IBL)%GEMU(1:ICEND)   &
!     & /YRGSGEOM(IBL)%GSQM2(1:ICEND)/RA  

    ZGPNSV (1:ICEND,JLEV,IBL) =  ZGP (1:ICEND,JLEV+IOFF_DIV,IBL)  &
     & - ZGP (1:ICEND,JLEV+IOFF_EW_U,IBL) 
!     & + ZGP (1:ICEND,JLEV+IOFF_V,IBL)    &
!     & *YRGSGEOM(IBL)%GEMU(1:ICEND)   &
!     & /YRGSGEOM(IBL)%GSQM2(1:ICEND)/RA  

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

CALL EDIR_TRANS (PGP=ZGP2, PSPVOR=ZVORL, PSPDIV=ZDIVL, &
 & KVSETUV=NBSETLEV, KPROMA=NPROMA, PMEANU=ZMEANU, &
 & PMEANV=ZMEANV)  

!      5. Invert Laplacian to solve: del_squared (phi) = div(RHS)

DO JMLOC=1,NUMP
  IM=YDLAP%MYMS(JMLOC)
  DO JN=0,YDLEP%NCPL4M(IM)-1
    INM=YDLEP%NESM0(IM)+JN
    IF(IM == 0 .AND. JN == 0)THEN
      DO JLEV=1,NFLEVL
        PZZP(JLEV,INM)=0.0_JPRB
      ENDDO
    ELSE
      DO JLEV=1,NFLEVL
        PZZP(JLEV,INM)=YDLEP%RLEPINM(YDLEP%NPME(IM)+JN/4)*ZDIVL(JLEV,INM)
      ENDDO
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EBALNONLINTL',1,ZHOOK_HANDLE)
END SUBROUTINE EBALNONLINTL
