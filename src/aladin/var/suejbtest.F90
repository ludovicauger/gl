SUBROUTINE SUEJBTEST(KPRT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG    ,NFLSUR   ,NSMAX    ,&
 & NSPEC2
USE YOMJG    , ONLY : LSUBBG
USE YOMLUN   , ONLY : NULOUT
USE YOMSPJB  , ONLY : SPA3JB   ,SPA2JB   ,SPVORJB  ,SPDIVJB  ,&
 & SPTJB    ,SPQJB    ,SPSPJB   ,SPA1JB
USE YEMLAP   , ONLY : NESM0    ,NESPZERO
USE YOMCVA   , ONLY : YVAZX     ,YVAZG   ,NVA2D    ,NVA3D
USE RANDOM_NUMBERS

#ifdef DOC
!**** *SUEJBTEST* - Test technical correctness of background contraint Jb

!     Purpose. Check the change of variable.
!     --------

!     Interface. CALL SUEJBTEST(KPRT)
!     ----------

!     Explicit arguments : KPRT (input) = level of verbosity
!     --------------------

!     Implicit arguments : common YOMJG and related files.
!     --------------------

!     Method.
!     -------
!         Test adjoint identity between CVAR2IN/CVAR2INAD
!         Test invertibility between CVAR2/CVAR2IN
!         Test invertibility between CVAR2AD/CVAR2INAD

!     Externals: see below.
!     ----------

!     Author : Andras Horanyi *CNRM/GMAP/EXT*     (based on SUJBTEST)
!     --------

!     Modifications :
!     ---------------
!     97-11-26  ORIGINAL
!     99-06-10  C. Fischer update for al11t2
!    R. El Khatib : 01-12-06 Cleaning sm variables
!    C. Fischer : 03-06-02 Modified layout of nespzero
!     02-09-30 M.FIsher   : RANDOM_NUMBERS
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        C.Soci        07-Oct-2004 CY29 update
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!        Arguments
INTEGER(KIND=JPIM),INTENT(IN)    :: KPRT 
REAL(KIND=JPRB) :: ZRAND(NSPEC2),ZRANDM(2)
REAL(KIND=JPRB) ::  ZX3(NFLSUR,NSPEC2,NVA3D), ZX2(NSPEC2,NVA2D), ZX1(NFLEVG,2)
REAL(KIND=JPRB) :: ZFX3(NFLSUR,NSPEC2,NVA3D),ZFX2(NSPEC2,NVA2D),ZFX1(NFLEVG,2)
REAL(KIND=JPRB) ::  ZY3(NFLSUR,NSPEC2,NVA3D), ZY2(NSPEC2,NVA2D), ZY1(NFLEVG,2)
REAL(KIND=JPRB) :: ZFY3(NFLSUR,NSPEC2,NVA3D),ZFY2(NSPEC2,NVA2D),ZFY1(NFLEVG,2)

INTEGER(KIND=JPIM) :: JL, JXY, JJ

LOGICAL :: LLSUBBG

REAL(KIND=JPRB) :: ZS1, ZS1D, ZS1M, ZS1P, ZS1Q, ZS1T, ZS1V,&
 & ZS2, ZS2D, ZS2M, ZS2P, ZS2Q, ZS2T, ZS2V, &
 & ZS3D, ZSM  
REAL(KIND=JPRB) :: ZHOOK_HANDLE
TYPE(randomNumberStream) :: YL_RANDOM_STREAM

#include "abor1.intfb.h"
#include "cvar2.intfb.h"
#include "cvar2ad.intfb.h"
#include "cvar2in.intfb.h"
#include "cvar2inad.intfb.h"
#include "setran.intfb.h"

!     -----------------------------------------------------------------

!        1. Preliminary checks

IF (LHOOK) CALL DR_HOOK('SUEJBTEST',0,ZHOOK_HANDLE)
WRITE(NULOUT,*) 'SUJBTEST - Testing Jb components'
CALL ABOR1('SUEJBTEST cannot do message passing')
LLSUBBG=LSUBBG
LSUBBG=.FALSE.

!        2. Create 2 random spectral perturbations

CALL SETRAN (0,YL_RANDOM_STREAM)

LOOPXY : DO JXY=1,2
  DO JL=1,NFLEVG
    CALL UNIFORM_DISTRIBUTION (ZRAND,YL_RANDOM_STREAM)
    SPVORJB(JL,:) = 1.0_JPRB-2.0_JPRB*ZRAND(:)
    SPVORJB(JL,NESM0(0)) = 0.0_JPRB
    CALL UNIFORM_DISTRIBUTION (ZRAND,YL_RANDOM_STREAM)
    SPDIVJB(JL,:) = 1.0_JPRB-2.0_JPRB*ZRAND(:)
    SPDIVJB(JL,NESM0(0)) = 0.0_JPRB
    CALL UNIFORM_DISTRIBUTION (ZRAND,YL_RANDOM_STREAM)
    SPTJB  (JL,:) = 1.0_JPRB-2.0_JPRB*ZRAND(:)
    CALL UNIFORM_DISTRIBUTION (ZRAND,YL_RANDOM_STREAM)
    SPQJB  (JL,:) = 1.0_JPRB-2.0_JPRB*ZRAND(:)
    CALL UNIFORM_DISTRIBUTION (ZRAND,YL_RANDOM_STREAM)
    SPA1JB (JL,:) = 1.0_JPRB -2.0_JPRB*ZRANDM(:)
  ENDDO

  CALL UNIFORM_DISTRIBUTION (ZRAND,YL_RANDOM_STREAM)
  SPSPJB(:) = 1.0_JPRB-2.0_JPRB*ZRAND(:)

!  force mean value coefficients to zero - only global

  DO JJ = 1, 2*(NSMAX+1)
    SPA3JB(:,NESPZERO(JJ),:)=0.0_JPRB
    SPSPJB(NESPZERO(JJ))=0.0_JPRB
  ENDDO

  IF (JXY==1) THEN
    ZX3(:,:,:)=SPA3JB(:,:,:)
    ZX2(:,:)  =SPA2JB(:,:)
    ZX1(:,:)  =SPA1JB(:,:)
    WRITE(NULOUT,*) ' Norm of perturbation X :',&
     & SUM(ZX3(:,:,:)*ZX3(:,:,:))+SUM(ZX2(:,1)*ZX2(:,1))&
     & +SUM(ZX1(:,:)*ZX1(:,:))  
  ELSE
    ZY3(:,:,:)=SPA3JB(:,:,:)
    ZY2(:,:)  =SPA2JB(:,:)
    ZY1(:,:)  =SPA1JB(:,:)
    WRITE(NULOUT,*) ' Norm of perturbation Y :',&
     & SUM(ZY3(:,:,:)*ZY3(:,:,:))+SUM(ZY2(:,1)*ZY2(:,1))&
     & +SUM(ZY1(:,:)*ZY1(:,:))  
  ENDIF
ENDDO LOOPXY

!        3. Test of the adjoint between CVAR2IN/CVAR2INAD

WRITE(NULOUT,*) '    Testing adjoint between CVAR2IN/CVAR2INAD'
SPA3JB(:,:,:)=ZX3(:,:,:)
SPA2JB(:,:)  =ZX2(:,:)
SPA1JB(:,:)  =ZX1(:,:)
!FB       this tests jgnr only
!FB       call stepo('0AA00XAG0')
CALL CVAR2IN(YVAZX)
ZFX3(:,:,:)=SPA3JB(:,:,:)
ZFX2(:,:)  =SPA2JB(:,:)
ZFX1(:,:)  =SPA1JB(:,:)
SPA3JB(:,:,:)=ZY3(:,:,:)
SPA2JB(:,:)  =ZY2(:,:)
SPA1JB(:,:)  =ZY1(:,:)
!FB      this tests jgnrad only
!FB      call stepoad('0AA00XAG0')
CALL CVAR2INAD(YVAZG)
ZFY3(:,:,:)=SPA3JB(:,:,:)
ZFY2(:,:)  =SPA2JB(:,:)
ZFY1(:,:)  =SPA1JB(:,:)
ZS1=SUM(ZFX3(:,:,:)*ZY3(:,:,:))+SUM(ZFX2(:,1)*ZY2(:,1))+&
 & SUM(ZFX1(:,:)*ZY1(:,:))  
ZS2=SUM(ZX3(:,:,:)*ZFY3(:,:,:))+SUM(ZX2(:,1)*ZFY2(:,1))+&
 & SUM(ZX1(:,:)*ZFY1(:,:))  
WRITE(NULOUT,*) ' < CVAR2IN.X , Y >   = ',ZS1
WRITE(NULOUT,*) ' < X , CVAR2INAD Y > = ',ZS2
ZSM=ABS((ZS1+ZS2)/2.0_JPRB)
IF (ZSM >TINY(ZSM)) WRITE(NULOUT,*) ' Relative error =',&
 & ABS(ZS2-ZS1)/ZSM/EPSILON(ZSM),' times the real epsilon'  
!          this details the scalar product per variable (useful if univariate)
ZS1V=SUM(ZFX3(:,:,1)*ZY3(:,:,1))
ZS2V=SUM(ZX3(:,:,1)*ZFY3(:,:,1))
ZS1D=SUM(ZFX3(:,:,2)*ZY3(:,:,2))
ZS2D=SUM(ZX3(:,:,2)*ZFY3(:,:,2))
ZS1T=SUM(ZFX3(:,:,3)*ZY3(:,:,3))
ZS2T=SUM(ZX3(:,:,3)*ZFY3(:,:,3))
ZS1Q=SUM(ZFX3(:,:,4)*ZY3(:,:,4))
ZS2Q=SUM(ZX3(:,:,4)*ZFY3(:,:,4))
ZS1P=SUM(ZFX2(:,1)*ZY2(:,1))
ZS2P=SUM(ZX2(:,1)*ZFY2(:,1))
ZS1M =SUM(ZFX1(:,:)*ZY1 (:,:))
ZS2M =SUM(ZX1 (:,:)*ZFY1(:,:))
IF (KPRT>=1) THEN
  WRITE(NULOUT,*) ' Breakdown per param(useless if multivariate):'
  WRITE(NULOUT,*) '    VOR components : ',ZS1V,ZS2V
  WRITE(NULOUT,*) '    DIV components : ',ZS1D,ZS2D
  WRITE(NULOUT,*) '     T  components : ',ZS1T,ZS2T
  WRITE(NULOUT,*) '     Q  components : ',ZS1Q,ZS2Q
  WRITE(NULOUT,*) '     SP components : ',ZS1P,ZS2P
  WRITE(NULOUT,*) 'MEAN WIND comp.    : ',ZS1M,ZS2M
ENDIF

!         4. Test of the inverse between CVAR2/CVAR2IN
!            (Hopeless with non-uniform background errors or
!             with T,ps->P transform !)

WRITE(NULOUT,*) ' '
WRITE(NULOUT,*) '    Testing inverse between CVAR2/CVAR2IN'
SPA3JB(:,:,:)=ZX3(:,:,:)
SPA2JB(:,:)  =ZX2(:,:)
SPA1JB(:,:)  =ZX1(:,:)
!FB      This tests cvaru3 only
!FB      CALL CVARU3(YVAZX)
!FB      CALL CVARU3I(YVAZX)
CALL CVAR2(YVAZX)
CALL CVAR2IN(YVAZX)
ZFX3(:,:,:)=SPA3JB(:,:,:)-ZX3(:,:,:)
ZFX2(:,:)  =SPA2JB(:,:)-ZX2(:,:)
ZFX1(:,:)  =SPA1JB(:,:)-ZX1(:,:)
ZS3D=SUM(ZFX3(:,:,:)*ZFX3(:,:,:))
ZS2D=SUM(ZFX2(:,:)*ZFX2(:,:))
ZS1D=SUM(ZFX1(:,:)*ZFX1(:,:))
WRITE(NULOUT,*) ' dist( CVAR2IN.CVAR2.X , X ) = ',ZS3D+ZS2D+ZS1D
WRITE(NULOUT,*) '  breakdown 3D/2D/1D fields=',ZS3D,ZS2D,ZS1D
IF (KPRT>=1) THEN
  ZS1V=SUM(ZX3(:,:,1)*ZX3(:,:,1))
  ZS2V=SUM(SPA3JB(:,:,1)*SPA3JB(:,:,1))
  ZS1D=SUM(ZX3(:,:,2)*ZX3(:,:,2))
  ZS2D=SUM(SPA3JB(:,:,2)*SPA3JB(:,:,2))
  ZS1T=SUM(ZX3(:,:,3)*ZX3(:,:,3))
  ZS2T=SUM(SPA3JB(:,:,3)*SPA3JB(:,:,3))
  ZS1Q=SUM(ZX3(:,:,4)*ZX3(:,:,4))
  ZS2Q=SUM(SPA3JB(:,:,4)*SPA3JB(:,:,4))
  ZS1P=SUM(ZX2(:,1)*ZX2(:,1))
  ZS2P=SUM(SPA2JB(:,1)*SPA2JB(:,1))
  ZS1M=SUM(ZX1(:,:)*ZX1(:,:))
  ZS2M=SUM(SPA1JB(:,:)*SPA1JB(:,:))
  WRITE(NULOUT,*) '  VOR components : ',ZS1V,ZS2V
  WRITE(NULOUT,*) '  DIV components : ',ZS1D,ZS2D
  WRITE(NULOUT,*) '   T  components : ',ZS1T,ZS2T
  WRITE(NULOUT,*) '   Q  components : ',ZS1Q,ZS2Q
  WRITE(NULOUT,*) '   SP components : ',ZS1P,ZS2P
  WRITE(NULOUT,*) 'MEAN WIND comp.  : ',ZS1M,ZS2M
ENDIF

WRITE(NULOUT,*) ' '
SPA3JB(:,:,:)=ZY3(:,:,:)
SPA2JB(:,:)  =ZY2(:,:)
SPA1JB(:,:)  =ZY1(:,:)
!FB     This tests cvaru3 only
!FB      CALL CVARU3I(YVAZX)
!FB      CALL CVARU3(YVAZX)
CALL CVAR2IN(YVAZX)
CALL CVAR2(YVAZX)
ZFY3(:,:,:)=SPA3JB(:,:,:)-ZY3(:,:,:)
ZFY2(:,:)  =SPA2JB(:,:)-ZY2(:,:)
ZFY1(:,:)  =SPA1JB(:,:)-ZY1(:,:)
ZS3D=SUM(ZFY3(:,:,:)*ZFY3(:,:,:))
ZS2D=SUM(ZFY2(:,:)*ZFY2(:,:))
ZS1D=SUM(ZFY1(:,:)*ZFY1(:,:))
WRITE(NULOUT,*) ' dist( CVAR2.CVAR2IN.Y , Y ) = ',ZS3D+ZS2D+ZS1D
WRITE(NULOUT,*) '  breakdown 3D/2D/1D fields=',ZS3D,ZS2D,ZS1D
IF (KPRT>=1) THEN
  ZS1V=SUM(ZY3(:,:,1)*ZY3(:,:,1))
  ZS2V=SUM(SPA3JB(:,:,1)*SPA3JB(:,:,1))
  ZS1D=SUM(ZY3(:,:,2)*ZY3(:,:,2))
  ZS2D=SUM(SPA3JB(:,:,2)*SPA3JB(:,:,2))
  ZS1T=SUM(ZY3(:,:,3)*ZY3(:,:,3))
  ZS2T=SUM(SPA3JB(:,:,3)*SPA3JB(:,:,3))
  ZS1Q=SUM(ZY3(:,:,4)*ZY3(:,:,4))
  ZS2Q=SUM(SPA3JB(:,:,4)*SPA3JB(:,:,4))
  ZS1P=SUM(ZY2(:,1)*ZY2(:,1))
  ZS2P=SUM(SPA2JB(:,1)*SPA2JB(:,1))
  ZS1M=SUM(ZY1(:,:)*ZY1(:,:))
  ZS2M=SUM(SPA1JB(:,:)*SPA1JB(:,:))
  WRITE(NULOUT,*) '  VOR components : ',ZS1V,ZS2V
  WRITE(NULOUT,*) '  DIV components : ',ZS1D,ZS2D
  WRITE(NULOUT,*) '   T  components : ',ZS1T,ZS2T
  WRITE(NULOUT,*) '   Q  components : ',ZS1Q,ZS2Q
  WRITE(NULOUT,*) '   SP components : ',ZS1P,ZS2P
  WRITE(NULOUT,*) ' MEAN WIND comp. : ',ZS1M,ZS2M
ENDIF

!         5. Test of the inverse between CVAR2AD/CVAR2INAD
!            (Hopeless with non-uniform background errors or
!             with T,ps->P transform !)

WRITE(NULOUT,*) ' '
WRITE(NULOUT,*) '    Testing inverse between CVAR2AD/CVAR2INAD'
SPA3JB(:,:,:)=ZX3(:,:,:)
SPA2JB(:,:)  =ZX2(:,:)
SPA1JB(:,:)  =ZX1(:,:)
!FB      This tests cvaru3 only
!FB      CALL CVARU3AD(YVAZG)
!FB      CALL CVARU3IAD(YVAZG)
CALL CVAR2AD(YVAZG)
CALL CVAR2INAD(YVAZG)
ZFX3(:,:,:)=SPA3JB(:,:,:)-ZX3(:,:,:)
ZFX2(:,:)  =SPA2JB(:,:)-ZX2(:,:)
ZFX1(:,:)  =SPA1JB(:,:)-ZX1(:,:)
ZS3D=SUM(ZFX3(:,:,:)*ZFX3(:,:,:))
ZS2D=SUM(ZFX2(:,:)*ZFX2(:,:))
ZS1D=SUM(ZFX1(:,:)*ZFX1(:,:))
WRITE(NULOUT,*) ' dist( CVAR2INAD.CVAR2AD.X , X ) = ',ZS3D+ZS2D+ZS1D
WRITE(NULOUT,*) '  breakdown 3D/2D/1D fields=',ZS3D,ZS2D,ZS1D
IF (KPRT>=1) THEN
  ZS1V=SUM(ZX3(:,:,1)*ZX3(:,:,1))
  ZS2V=SUM(SPA3JB(:,:,1)*SPA3JB(:,:,1))
  ZS1D=SUM(ZX3(:,:,2)*ZX3(:,:,2))
  ZS2D=SUM(SPA3JB(:,:,2)*SPA3JB(:,:,2))
  ZS1T=SUM(ZX3(:,:,3)*ZX3(:,:,3))
  ZS2T=SUM(SPA3JB(:,:,3)*SPA3JB(:,:,3))
  ZS1Q=SUM(ZX3(:,:,4)*ZX3(:,:,4))
  ZS2Q=SUM(SPA3JB(:,:,4)*SPA3JB(:,:,4))
  ZS1P=SUM(ZX2(:,1)*ZX2(:,1))
  ZS2P=SUM(SPA2JB(:,1)*SPA2JB(:,1))
  ZS1M=SUM(ZX1(:,:)*ZX1(:,:))
  ZS2M=SUM(SPA1JB(:,:)*SPA1JB(:,:))
  WRITE(NULOUT,*) '  VOR components : ',ZS1V,ZS2V
  WRITE(NULOUT,*) '  DIV components : ',ZS1D,ZS2D
  WRITE(NULOUT,*) '   T  components : ',ZS1T,ZS2T
  WRITE(NULOUT,*) '   Q  components : ',ZS1Q,ZS2Q
  WRITE(NULOUT,*) '   SP components : ',ZS1P,ZS2P
  WRITE(NULOUT,*) ' MEAN WIND comp. : ',ZS1M,ZS2M
ENDIF

WRITE(NULOUT,*) ' '
SPA3JB(:,:,:)=ZY3(:,:,:)
SPA2JB(:,:)  =ZY2(:,:)
SPA1JB(:,:)  =ZY1(:,:)
!FB      This tests cvaru3 only
!FB      CALL CVARU3IAD(YVAZG)
!FB      CALL CVARU3AD(YVAZG)
CALL CVAR2INAD(YVAZG)
CALL CVAR2AD(YVAZG)
ZFY3(:,:,:)=SPA3JB(:,:,:)-ZY3(:,:,:)
ZFY2(:,:)  =SPA2JB(:,:)-ZY2(:,:)
ZFY1(:,:)  =SPA1JB(:,:)-ZY1(:,:)
ZS3D=SUM(ZFY3(:,:,:)*ZFY3(:,:,:))
ZS2D=SUM(ZFY2(:,:)*ZFY2(:,:))
ZS1D=SUM(ZFY1(:,:)*ZFY1(:,:))
WRITE(NULOUT,*) ' dist( CVAR2AD.CVAR2INAD.Y , Y ) = ',ZS3D+ZS2D+ZS1D
WRITE(NULOUT,*) '  breakdown 3D/2D fields=',ZS3D,ZS2D,ZS1D
IF (KPRT>=1) THEN
  ZS1V=SUM(ZY3(:,:,1)*ZY3(:,:,1))
  ZS2V=SUM(SPA3JB(:,:,1)*SPA3JB(:,:,1))
  ZS1D=SUM(ZY3(:,:,2)*ZY3(:,:,2))
  ZS2D=SUM(SPA3JB(:,:,2)*SPA3JB(:,:,2))
  ZS1T=SUM(ZY3(:,:,3)*ZY3(:,:,3))
  ZS2T=SUM(SPA3JB(:,:,3)*SPA3JB(:,:,3))
  ZS1Q=SUM(ZY3(:,:,4)*ZY3(:,:,4))
  ZS2Q=SUM(SPA3JB(:,:,4)*SPA3JB(:,:,4))
  ZS1P=SUM(ZY2(:,1)*ZY2(:,1))
  ZS2P=SUM(SPA2JB(:,1)*SPA2JB(:,1))
  ZS1M=SUM(ZY1(:,:)*ZY1(:,:))
  ZS2M=SUM(SPA1JB(:,:)*SPA1JB(:,:))
  WRITE(NULOUT,*) '  VOR components : ',ZS1V,ZS2V
  WRITE(NULOUT,*) '  DIV components : ',ZS1D,ZS2D
  WRITE(NULOUT,*) '   T  components : ',ZS1T,ZS2T
  WRITE(NULOUT,*) '   Q  components : ',ZS1Q,ZS2Q
  WRITE(NULOUT,*) '   SP components : ',ZS1P,ZS2P
  WRITE(NULOUT,*) ' MEAN WIND comp. : ',ZS1M,ZS2M
ENDIF

LSUBBG=LLSUBBG
!       Stop here because SPA3/2/1 may now be unsuitable for the subsequent job
WRITE(NULOUT,*) 'End of testing, bye.'
STOP

IF (LHOOK) CALL DR_HOOK('SUEJBTEST',1,ZHOOK_HANDLE)
END SUBROUTINE SUEJBTEST
