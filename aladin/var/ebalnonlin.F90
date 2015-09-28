SUBROUTINE EBALNONLIN(YDGEOMETRY,YDLAP,YDLEP,PVOR,PZZP)

!**** *EBALNONLIN*  - nonlinear balance equation

!     Purpose.
!     --------
!           calculate nonlinearly-balanced geopotential from vorticity

!**   Interface. CALL EBALNONLIN (...)
!     ----------

!     Explicit arguments :
!     --------------------
!      Input:
!        PVOR (YRDIMV%NFLEVL,KSPEC2) vorticity

!      Output:
!        PZZP (YRDIMV%NFLEVL,KSPEC2) nonlinearly-balanced geopotential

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
!        02-Dec-2005   Ghislain Faure : adaptation for Aladin
!        G. Faure     25-sep-2008 optional scale-dependent relaxation of balance, 
!        and removal of (small, but irrelevant for plane geometry) curvature terms 
!        T. Montmerle (May 2011) : oopsimization
!        B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                               and renamed function
!        B. Bochenek (Apr 2015): Phasing: update
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YEMGEO   , ONLY : YREGEO
USE YEMLAP   , ONLY : TLEP

USE YOMGSGEOM, ONLY : YRGSGEOM
USE YOMCST   , ONLY : RPI
USE YOMLAP   , ONLY : TLAP
USE YOMJG    , ONLY : JB_STRUCT  ! ELC, LJB_NONLINEAR_BALANCE_RELAX

!------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVOR(YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZZP(YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2) 
TYPE(TLAP)    ,INTENT(IN)    :: YDLAP
TYPE(TLEP)    ,INTENT(IN)    :: YDLEP

!------------------------------------------------------------------

REAL(KIND=JPRB) :: ZGP (YDGEOMETRY%YRDIM%NPROMA,6*YDGEOMETRY%YRDIMV%NFLEVG,(YDGEOMETRY%YRGEM%NGPTOT+YDGEOMETRY%YRDIM%NPROMA-1) &
 & /YDGEOMETRY%YRDIM%NPROMA),&
 & ZGPNSU (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,(YDGEOMETRY%YRGEM%NGPTOT+YDGEOMETRY%YRDIM%NPROMA-1) &
 & /YDGEOMETRY%YRDIM%NPROMA),&
 & ZGPNSV (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,(YDGEOMETRY%YRGEM%NGPTOT+YDGEOMETRY%YRDIM%NPROMA-1) &
 & /YDGEOMETRY%YRDIM%NPROMA),&
 & ZGP2(YDGEOMETRY%YRDIM%NPROMA,2*YDGEOMETRY%YRDIMV%NFLEVG,(YDGEOMETRY%YRGEM%NGPTOT+YDGEOMETRY%YRDIM%NPROMA-1) &
 & /YDGEOMETRY%YRDIM%NPROMA),&
 & ZVORL(YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2), ZDIVL(YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2)  

INTEGER(KIND=JPIM) :: JKGLO, ICEND, IBL, JLEV, INM, JMLOC, IN, IM, JN,&
 & IOFF_VOR, IOFF_DIV, IOFF_U, IOFF_V, IOFF_EW_U, IOFF_EW_V,&
 & IKSTAR, IKSTAR_ELC
 
REAL(KIND=JPRB) :: ZRELAX

REAL(KIND=JPRB) :: ZMEANU(YDGEOMETRY%YRDIMV%NFLEVL), ZMEANV(YDGEOMETRY%YRDIMV%NFLEVL) 

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------

#include "einv_trans.h"
#include "edir_trans.h"

#include "fkstar.func.h" 

!------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EBALNONLIN',0,ZHOOK_HANDLE)

ASSOCIATE( &
 & NFLEVL=>YDGEOMETRY%YRDIMV%NFLEVL, NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & NSPEC2=>YDGEOMETRY%YRDIM%NSPEC2, NPROMA=>YDGEOMETRY%YRDIM%NPROMA, NUMP=>YDGEOMETRY%YRDIM%NUMP, &
 & NSMAX=>YDGEOMETRY%YRDIM%NSMAX, NMSMAX=>YDGEOMETRY%YRDIM%NMSMAX, NRESOL=>YDGEOMETRY%YRDIM%NRESOL, &
 & NBSETLEV=>YDGEOMETRY%YRMP%NBSETLEV, &
 & NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT, &
 & ELY=>YREGEO%ELY)
!------------------------------------------------------------------

!      1. Transform to grid space

ZDIVL(:,:) = 0.0_JPRB

DO JLEV=1,NFLEVL
  ZMEANU(JLEV) = 0.0_JPRB
  ZMEANV(JLEV) = 0.0_JPRB
ENDDO

CALL EINV_TRANS(PSPVOR=PVOR, PSPDIV=ZDIVL, LDUVDER=.TRUE., &
 & LDVORGP=.TRUE., LDDIVGP=.TRUE., &
 & KRESOL=NRESOL,KPROMA=NPROMA, KVSETUV=NBSETLEV, PGP=ZGP, PMEANU=ZMEANU, &
 & PMEANV=ZMEANV)  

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

CALL EDIR_TRANS(PGP=ZGP2, PSPVOR=ZVORL, PSPDIV=ZDIVL, &
 & KVSETUV=NBSETLEV, KRESOL=NRESOL, KPROMA=NPROMA, PMEANU=ZMEANU, &
 & PMEANV=ZMEANV)  

!      5. Invert Laplacian to solve: del_squared (phi) = div(RHS)

DO JMLOC=1,NUMP
  IM=YDLAP%MYMS(JMLOC)
  DO JN=0,YDLEP%NCPL4M(IM)-1
    INM=YDLEP%NESM0(IM)+JN
    DO JLEV=1,NFLEVL
      PZZP(JLEV,INM)=YDLEP%RLEPINM(YDLEP%NPME(IM)+JN/4)*ZDIVL(JLEV,INM)
    ENDDO
  ENDDO
ENDDO

!      6. Apply optional scale-dependent relaxation of non linear balance

IF (JB_STRUCT%CONFIG%LJB_NONLINEAR_BALANCE_RELAX) THEN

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
      PZZP(JLEV,INM)=ZRELAX*PZZP(JLEV,INM)
    ENDDO
  ENDDO
ENDDO

ENDIF 

!------------------------------------------------------------------
END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('EBALNONLIN',1,ZHOOK_HANDLE)
END SUBROUTINE EBALNONLIN
