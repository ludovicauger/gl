SUBROUTINE BALOMEGATL (YDLAP,PVOR,PT,PVOR7,PT7,PDIV)

!**** *BALOMEGATL* - approximate quasi-geotrophic omega equation *TL*

!     Purpose.
!     --------
!           calculate a balanced divergence perturbation for Jb

!**   Interface. CALL BALOMEGATL (...)
!     ----------

!     Explicit arguments :
!     --------------------
!      Input:
!        PVOR (NFLEVL,KSPEC2) vorticity perturbation
!        PT   (NFLEVL,KSPEC2) temperature perturbation
!        PVOR7(NFLEVL,KSPEC2) background vorticity
!        PT7  (NFLEVL,KSPEC2) background temperature
!        PDIV (NFLEVL,KSPEC2) divergence perturbation

!      Output:
!        PDIV(KFLEV,KSPEC2) perturbation omega-equation divergence

!     Method.
!     -------
!       Solve omega equation. NB: I've made some pretty crude
!       approximations (e.g. pretending I'm in pressure coordinates).

!       NB: the omega equation is linearized about the background, not
!       the trajectory. This is because, in the change of variable, PVOR
!       and PT are departures from the background, not from the trajectory.

!       See Hoskins, Draghici and Davies, 1978, QJRMS pp33-38 for
!       the derivation of the Q-vector form of the omega equation.

!     Author.        Mike Fisher
!     -------

!     Modifications.
!     --------------
!        Original : 2001-11-10 Mike Fisher 
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!        T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMMP0   , ONLY : MYSETN
USE YOMMP    , ONLY : YRMP
USE YOMGEM   , ONLY : YRGEM
USE YOMGSGEOM, ONLY : YRGSGEOM
USE YOMSTA   , ONLY : YRSTA
USE YOMCST   , ONLY : RD, RKAPPA, ROMEGA, RA
USE YOMLAP   , ONLY : TLAP
USE YOMMSC   , ONLY : N_DEFAULT_REAL_KIND, N_DOUBLE_KIND
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TLAP)        ,INTENT(IN)    :: YDLAP
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVOR(YRDIMV%NFLEVL,YRDIM%NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PT(YRDIMV%NFLEVL,YRDIM%NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVOR7(YRDIMV%NFLEVL,YRDIM%NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PT7(YRDIMV%NFLEVL,YRDIM%NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIV(YRDIMV%NFLEVL,YRDIM%NSPEC2) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZGP (YRDIM%NPROMA,9*YRDIMV%NFLEVG,(YRGEM%NGPTOT+YRDIM%NPROMA-1)/YRDIM%NPROMA), &
 & ZGPNSU (YRDIM%NPROMA,YRDIMV%NFLEVG,(YRGEM%NGPTOT+YRDIM%NPROMA-1)/YRDIM%NPROMA), &
 & ZGPNSV (YRDIM%NPROMA,YRDIMV%NFLEVG,(YRGEM%NGPTOT+YRDIM%NPROMA-1)/YRDIM%NPROMA), &
 & ZGP7(YRDIM%NPROMA,9*YRDIMV%NFLEVG,(YRGEM%NGPTOT+YRDIM%NPROMA-1)/YRDIM%NPROMA), &
 & ZGPNSU7(YRDIM%NPROMA,YRDIMV%NFLEVG,(YRGEM%NGPTOT+YRDIM%NPROMA-1)/YRDIM%NPROMA), &
 & ZGPNSV7(YRDIM%NPROMA,YRDIMV%NFLEVG,(YRGEM%NGPTOT+YRDIM%NPROMA-1)/YRDIM%NPROMA), &
 & ZGP2(YRDIM%NPROMA,3*YRDIMV%NFLEVG,(YRGEM%NGPTOT+YRDIM%NPROMA-1)/YRDIM%NPROMA), &
 & ZVORL(YRDIMV%NFLEVL,YRDIM%NSPEC2), ZBTXL(YRDIMV%NFLEVL,YRDIM%NSPEC2), &
 & ZDIVG(YRDIMV%NFLEVG,YRMP%NSPEC2V), &
 & ZLOCALG(YRDIMV%NFLEVG,YRMP%NSPEC2V), &
 & ZSTAB(YRDIMV%NFLEVG), ZDIAG(YRDIMV%NFLEVG), ZBELOW(YRDIMV%NFLEVG-1),  &
 & ZABOVE(YRDIMV%NFLEVG-1),ZWORK(YRDIMV%NFLEVG), ZDWORK(YRDIMV%NFLEVG), &
 & ZBWORK(YRDIMV%NFLEVG-1), ZAWORK(YRDIMV%NFLEVG-1)  

REAL(KIND=JPRB) :: ZCORI, ZDP

INTEGER(KIND=JPIM) :: JKGLO, ICEND, IBL, IUP, IDOWN, INFO, &
 & JLEV, JSP, IN, IOFF_VOR, IOFF_DIV, IOFF_U, IOFF_V, IOFF_NS_T, &
 & IOFF_EW_U, IOFF_EW_V, IOFF_EW_T, ILEV  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "inv_trans.h"
#include "dir_trans.h"

#include "abor1.intfb.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

ASSOCIATE(NFLEVL=>YRDIMV%NFLEVL, NFLEVG=>YRDIMV%NFLEVG, &
 & NSPEC2=>YRDIM%NSPEC2, NPROMA=>YRDIM%NPROMA, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & NSPEC2V=>YRMP%NSPEC2V, NBSETLEV=>YRMP%NBSETLEV, NPTRSV=>YRMP%NPTRSV)
IF (LHOOK) CALL DR_HOOK('BALOMEGATL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!      1. Transform to grid space

CALL GSTATS(1835,0)
PDIV(:,:) = 0.0_JPRB
CALL GSTATS(1835,1)

CALL INV_TRANS (PSPVOR=PVOR, PSPDIV=PDIV, PSPSCALAR=PT, LDUVDER=.TRUE., &
 & LDSCDERS=.TRUE., LDVORGP=.TRUE., LDDIVGP=.TRUE., &
 & KPROMA=NPROMA, KVSETUV=NBSETLEV, KVSETSC=NBSETLEV, PGP=ZGP)  

CALL INV_TRANS (PSPVOR=PVOR7, PSPDIV=PDIV, PSPSCALAR=PT7, LDUVDER=.TRUE., &
 & LDSCDERS=.TRUE., LDVORGP=.TRUE., LDDIVGP=.TRUE., &
 & KPROMA=NPROMA, KVSETUV=NBSETLEV, KVSETSC=NBSETLEV, PGP=ZGP7)  
IOFF_VOR  = 0
IOFF_DIV  = NFLEVG
IOFF_U    = 2*NFLEVG
IOFF_V    = 3*NFLEVG

IOFF_NS_T = 5*NFLEVG
IOFF_EW_U = 6*NFLEVG
IOFF_EW_V = 7*NFLEVG
IOFF_EW_T = 8*NFLEVG

!      2. Calculate meridional derivatives of wind components

CALL GSTATS(1836,0)
DO JKGLO=1,NGPTOT,NPROMA
  ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  DO JLEV=1,NFLEVG
    ZGPNSU (1:ICEND,JLEV,IBL) =  ZGP (1:ICEND,JLEV+IOFF_EW_V,IBL) &
     & - ZGP (1:ICEND,JLEV+IOFF_VOR,IBL)  &
     & + ZGP (1:ICEND,JLEV+IOFF_U,IBL)    &
     & *YRGSGEOM(IBL)%GEMU(1:ICEND)   &
     & /YRGSGEOM(IBL)%GSQM2(1:ICEND)/RA  

    ZGPNSU7(1:ICEND,JLEV,IBL) =  ZGP7(1:ICEND,JLEV+IOFF_EW_V,IBL) &
     & - ZGP7(1:ICEND,JLEV+IOFF_VOR,IBL)  &
     & + ZGP7(1:ICEND,JLEV+IOFF_U,IBL)    &
     & *YRGSGEOM(IBL)%GEMU(1:ICEND)   &
     & /YRGSGEOM(IBL)%GSQM2(1:ICEND)/RA  

    ZGPNSV (1:ICEND,JLEV,IBL) =  ZGP (1:ICEND,JLEV+IOFF_DIV,IBL)  &
     & - ZGP (1:ICEND,JLEV+IOFF_EW_U,IBL) &
     & + ZGP (1:ICEND,JLEV+IOFF_V,IBL)    &
     & *YRGSGEOM(IBL)%GEMU(1:ICEND)   &
     & /YRGSGEOM(IBL)%GSQM2(1:ICEND)/RA  

    ZGPNSV7(1:ICEND,JLEV,IBL) =  ZGP7(1:ICEND,JLEV+IOFF_DIV,IBL)  &
     & - ZGP7(1:ICEND,JLEV+IOFF_EW_U,IBL) &
     & + ZGP7(1:ICEND,JLEV+IOFF_V,IBL)    &
     & *YRGSGEOM(IBL)%GEMU(1:ICEND)   &
     & /YRGSGEOM(IBL)%GSQM2(1:ICEND)/RA  

!      3. Calculate Q-vector (and additional beta-effect term)

    ZGP2(1:ICEND,JLEV,IBL) = &
     & -( ZGP7(1:ICEND,IOFF_EW_U+JLEV,IBL)*ZGP (1:ICEND,IOFF_EW_T+JLEV,IBL)   &
     & +ZGP (1:ICEND,IOFF_EW_U+JLEV,IBL)*ZGP7(1:ICEND,IOFF_EW_T+JLEV,IBL)   &
     & +ZGP7(1:ICEND,IOFF_EW_V+JLEV,IBL)*ZGP (1:ICEND,IOFF_NS_T+JLEV,IBL)   &
     & +ZGP (1:ICEND,IOFF_EW_V+JLEV,IBL)*ZGP7(1:ICEND,IOFF_NS_T+JLEV,IBL)   &
     & )*RD/YRSTA%STPRE(JLEV)  

    ZGP2(1:ICEND,NFLEVG+JLEV,IBL) = &
     & -( ZGPNSU7(1:ICEND,JLEV,IBL)*ZGP (1:ICEND,IOFF_EW_T+JLEV,IBL)   &
     & +ZGPNSU (1:ICEND,JLEV,IBL)*ZGP7(1:ICEND,IOFF_EW_T+JLEV,IBL)   &
     & +ZGPNSV7(1:ICEND,JLEV,IBL)*ZGP (1:ICEND,IOFF_NS_T+JLEV,IBL)   &
     & +ZGPNSV (1:ICEND,JLEV,IBL)*ZGP7(1:ICEND,IOFF_NS_T+JLEV,IBL)   &
     & )*RD/YRSTA%STPRE(JLEV)  

    ZGP2(1:ICEND,2*NFLEVG+JLEV,IBL) = &
     & - ZGP (1:ICEND,IOFF_EW_T+JLEV,IBL) &
     & *2.0_JPRB*ROMEGA*YRGSGEOM(IBL)%GSQM2(1:ICEND)/RA &
     & *RD/YRSTA%STPRE(JLEV)  
  ENDDO
ENDDO
CALL GSTATS(1836,1)

!      4. Transform back to spectral space

CALL DIR_TRANS (PGP=ZGP2, PSPVOR=ZVORL, PSPDIV=PDIV, PSPSCALAR=ZBTXL, &
 & KVSETUV=NBSETLEV, KVSETSC=NBSETLEV, KPROMA=NPROMA)  

!      5. Calculate RHS of omega equation: -2*div(Q) + beta term

CALL GSTATS(1840,0)
PDIV(:,:) = -2.0_JPRB * PDIV(:,:) + ZBTXL(:,:)

!      6. Transpose to full vertical columns

CALL GSTATS(1840,1)

CALL TRMTOS (PSPDIV=PDIV, PSPDIVG=ZDIVG)

!      7. Calculate the reference stability sigma=-(RT/p) d(ln(theta))/dp

CALL GSTATS(1837,0)
DO JLEV=1,NFLEVG
  IUP   = MAX(1,JLEV-1)
  IDOWN = MIN(NFLEVG,JLEV+1)
  ZSTAB(JLEV)= (-RD*YRSTA%STTEM(JLEV)/YRSTA%STPRE(JLEV)) &
   & *( LOG(YRSTA%STTEM(IUP  )) - RKAPPA*LOG(YRSTA%STPRE(IUP  )) &
   & -LOG(YRSTA%STTEM(IDOWN)) + RKAPPA*LOG(YRSTA%STPRE(IDOWN)) &
   & )/(YRSTA%STPRE(IUP)-YRSTA%STPRE(IDOWN))  
ENDDO

!      8. Invert the linear operator to get the perturbation omega

ZCORI = 2.0_JPRB * ROMEGA / SQRT(2.0_JPRB)

DO JLEV=2,NFLEVG-1
  IUP   = JLEV-1
  IDOWN = JLEV+1

  ZDP = 2.0_JPRB / (YRSTA%STPRE(IUP)-YRSTA%STPRE(IDOWN))
  ZABOVE(JLEV  ) =  ZCORI*ZCORI*ZDP/(YRSTA%STPRE(JLEV)-YRSTA%STPRE(IDOWN))
  ZBELOW(JLEV-1) =  ZCORI*ZCORI*ZDP/(YRSTA%STPRE(IUP )-YRSTA%STPRE(JLEV ))
  ZDIAG(JLEV)    = -(ZABOVE(JLEV)+ZBELOW(JLEV-1))
ENDDO

ILEV=1
IDOWN = ILEV+1
ZDP = -2.0_JPRB / YRSTA%STPRE(IDOWN)
ZABOVE(ILEV) =  ZCORI*ZCORI*ZDP/(YRSTA%STPRE(ILEV)-YRSTA%STPRE(IDOWN))
ZDIAG(ILEV)  = -ZABOVE(ILEV)

ILEV=NFLEVG
IUP =ILEV-1
ZDP = 1.0_JPRB / (YRSTA%STPRE(IUP)-YRSTA%STPRE(ILEV))
ZBELOW(ILEV-1) =  ZCORI*ZCORI*ZDP/(YRSTA%STPRE(IUP)-YRSTA%STPRE(ILEV))
ZDIAG(ILEV)    = -ZBELOW(ILEV-1)

DO JSP=1,NSPEC2V
  IN=YDLAP%NVALUE(JSP+NPTRSV(MYSETN)-1)

  IF (IN==0) THEN
    ZLOCALG(:,JSP) = 0.0_JPRB
  ELSE
    ZDWORK(:) = ZDIAG(:) + YDLAP%RLAPDI(IN)*ZSTAB(:)
    ZAWORK(:) = ZABOVE(:)
    ZBWORK(:) = ZBELOW(:)
    ZWORK(:)  = ZDIVG(:,JSP)

    IF (JPRB ==  N_DEFAULT_REAL_KIND) THEN
      CALL SGTSV (NFLEVG,1,ZBWORK,ZDWORK,ZAWORK,ZWORK,NFLEVG,INFO)
    ELSEIF (JPRB == N_DOUBLE_KIND) THEN
      CALL DGTSV (NFLEVG,1,ZBWORK,ZDWORK,ZAWORK,ZWORK,NFLEVG,INFO)
    ELSE
      call ABOR1('REAL(KIND=JPRB) is neither default real nor double precision')
    ENDIF

    IF (INFO /= 0) THEN
      WRITE (NULOUT,*) 'BALOMEGA: SGTSV/DGTSV RETURNED INFO=',INFO
      CALL ABOR1 ('BALOMEGA: failed to solve tridiagonal system')
    ENDIF

    ZLOCALG(:,JSP) = ZWORK(:)
  ENDIF
ENDDO

!      9. Differentiate omega to get the divergence perturbation

ZDIVG(1,:) = -(ZLOCALG(1,:)-ZLOCALG(2,:))/(YRSTA%STPRE(1)-YRSTA%STPRE(2))

DO JLEV=2,NFLEVG-1
  ZDIVG(JLEV,:) = -(ZLOCALG(JLEV-1,:)-ZLOCALG(JLEV+1,:)) &
   & /(YRSTA%STPRE(JLEV-1)-YRSTA%STPRE(JLEV+1))  
ENDDO

ZDIVG(NFLEVG,:) = -(ZLOCALG(NFLEVG-1,:)-ZLOCALG(NFLEVG,:)) &
 & /(YRSTA%STPRE(NFLEVG-1)-YRSTA%STPRE(NFLEVG))  
CALL GSTATS(1837,1)

!      10. Transpose back to distributed levels

CALL TRSTOM (PSPDIVG=ZDIVG, PSPDIV=PDIV)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BALOMEGATL',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE BALOMEGATL
