SUBROUTINE SUEJBTEST(YDMTRAJ,YDGFL,YDGMV,KPRT)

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
!      97-11-26  ORIGINAL

!     Modifications :
!     ---------------
!      R. El Khatib : 01-12-06 Cleaning sm variables
!      C. Fischer : 03-06-02 Modified layout of nespzero
!      02-09-30 M.FIsher   : RANDOM_NUMBERS_MIX
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      C.Soci        07-Oct-2004 CY29 update
!      T. Montmerle: May 2011      oopsimization
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE MTRAJ_MOD  , ONLY : MTRAJ
USE YOMGFL     , ONLY : TGFL
USE YOMGMV     , ONLY : TGMV
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMJG    , ONLY : JB_STRUCT ! LSUBBG, JB_DATA%SPJB
USE YOMLUN   , ONLY : NULOUT
USE YEMLAP   , ONLY : YRLEP
USE YOMMP    , ONLY : YRMP
USE YOMCVA   , ONLY : CVA_STRUCT,CVA_DATA
USE RANDOM_NUMBERS_MIX
!USE SPECTRAL_FIELDS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
TYPE(MTRAJ), INTENT(INOUT)       :: YDMTRAJ
INTEGER(KIND=JPIM),INTENT(IN)    :: KPRT 
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZRAND(YRDIM%NSPEC2),ZRANDM(2)
REAL(KIND=JPRB) ::  ZX3(YRDIMV%NFLSUR,YRDIM%NSPEC2,CVA_DATA%NVA3D), ZX2(YRDIM%NSPEC2,CVA_DATA%NVA2D), ZX1(YRDIMV%NFLEVG,2)
REAL(KIND=JPRB) :: ZFX3(YRDIMV%NFLSUR,YRDIM%NSPEC2,CVA_DATA%NVA3D),ZFX2(YRDIM%NSPEC2,CVA_DATA%NVA2D),ZFX1(YRDIMV%NFLEVG,2)
REAL(KIND=JPRB) ::  ZY3(YRDIMV%NFLSUR,YRDIM%NSPEC2,CVA_DATA%NVA3D), ZY2(YRDIM%NSPEC2,CVA_DATA%NVA2D), ZY1(YRDIMV%NFLEVG,2)
REAL(KIND=JPRB) :: ZFY3(YRDIMV%NFLSUR,YRDIM%NSPEC2,CVA_DATA%NVA3D),ZFY2(YRDIM%NSPEC2,CVA_DATA%NVA2D),ZFY1(YRDIMV%NFLEVG,2)

INTEGER(KIND=JPIM) :: JL, JXY, JJ

LOGICAL :: LLSUBBG

REAL(KIND=JPRB) :: ZS1, ZS1D, ZS1M, ZS1P, ZS1Q, ZS1T, ZS1V,&
 & ZS2, ZS2D, ZS2M, ZS2P, ZS2Q, ZS2T, ZS2V, ZS3D, ZSM  
REAL(KIND=JPRB) :: ZHOOK_HANDLE
TYPE(RANDOMNUMBERSTREAM) :: YL_RANDOM_STREAM

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cvar2.intfb.h"
#include "cvar2ad.intfb.h"
#include "cvar2in.intfb.h"
#include "cvar2inad.intfb.h"
#include "setran.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEJBTEST',0,ZHOOK_HANDLE)

ASSOCIATE(NSMAX=>YRDIM%NSMAX, NSPEC2=>YRDIM%NSPEC2, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLSUR=>YRDIMV%NFLSUR, &
 & NPSP=>YRMP%NPSP)
!     -----------------------------------------------------------------

!        1. Preliminary checks

WRITE(NULOUT,*) 'SUJBTEST - Testing Jb components'
CALL ABOR1('SUEJBTEST cannot do message passing')
LLSUBBG=JB_STRUCT%JB_DATA%LSUBBG
JB_STRUCT%JB_DATA%LSUBBG=.FALSE.

!        2. Create 2 random spectral perturbations

CALL SETRAN (0,YL_RANDOM_STREAM)

LOOPXY : DO JXY=1,2
  DO JL=1,NFLEVG
    CALL UNIFORM_DISTRIBUTION (ZRAND,YL_RANDOM_STREAM)
    JB_STRUCT%JB_DATA%SPJB%VOR(JL,:) = 1.0_JPRB-2.0_JPRB*ZRAND(:)
    JB_STRUCT%JB_DATA%SPJB%VOR(JL,YRLEP%NESM0(0)) = 0.0_JPRB
    CALL UNIFORM_DISTRIBUTION (ZRAND,YL_RANDOM_STREAM)
    JB_STRUCT%JB_DATA%SPJB%DIV(JL,:) = 1.0_JPRB-2.0_JPRB*ZRAND(:)
    JB_STRUCT%JB_DATA%SPJB%DIV(JL,YRLEP%NESM0(0)) = 0.0_JPRB
    CALL UNIFORM_DISTRIBUTION (ZRAND,YL_RANDOM_STREAM)
    JB_STRUCT%JB_DATA%SPJB%T  (JL,:) = 1.0_JPRB-2.0_JPRB*ZRAND(:)
    CALL UNIFORM_DISTRIBUTION (ZRAND,YL_RANDOM_STREAM)
    JB_STRUCT%JB_DATA%SPJB%Q  (JL,:) = 1.0_JPRB-2.0_JPRB*ZRAND(:)
    CALL UNIFORM_DISTRIBUTION (ZRAND,YL_RANDOM_STREAM)
    JB_STRUCT%JB_DATA%SPJB%SP1D (JL,:) = 1.0_JPRB -2.0_JPRB*ZRANDM(:)
  ENDDO

  CALL UNIFORM_DISTRIBUTION (ZRAND,YL_RANDOM_STREAM)
  IF (NPSP==1) JB_STRUCT%JB_DATA%SPJB%SP(:) = 1.0_JPRB-2.0_JPRB*ZRAND(:)

!  force mean value coefficients to zero - only global

  DO JJ = 1, 2*(NSMAX+1)
    JB_STRUCT%JB_DATA%SPJB%SP3D(:,YRLEP%NESPZERO(JJ),:)=0.0_JPRB
    IF (NPSP==1) JB_STRUCT%JB_DATA%SPJB%SP(YRLEP%NESPZERO(JJ))=0.0_JPRB
  ENDDO

  IF (JXY==1) THEN
    ZX3(:,:,:)=JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)
    ZX2(:,:)  =JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)
    ZX1(:,:)  =JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)
    WRITE(NULOUT,*) ' Norm of perturbation X :',&
     & SUM(ZX3(:,:,:)*ZX3(:,:,:))+SUM(ZX2(:,1)*ZX2(:,1))&
     & +SUM(ZX1(:,:)*ZX1(:,:))  
  ELSE
    ZY3(:,:,:)=JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)
    ZY2(:,:)  =JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)
    ZY1(:,:)  =JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)
    WRITE(NULOUT,*) ' Norm of perturbation Y :',&
     & SUM(ZY3(:,:,:)*ZY3(:,:,:))+SUM(ZY2(:,1)*ZY2(:,1))&
     & +SUM(ZY1(:,:)*ZY1(:,:))  
  ENDIF
ENDDO LOOPXY

!        3. Test of the adjoint between CVAR2IN/CVAR2INAD

WRITE(NULOUT,*) '    Testing adjoint between CVAR2IN/CVAR2INAD'
JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)=ZX3(:,:,:)
JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)  =ZX2(:,:)
JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)  =ZX1(:,:)
!FB       this tests jgnr only
!FB       call stepo('0AA00XAG0')
CALL CVAR2IN(YDMTRAJ,YDGFL,YDGMV,CVA_STRUCT%YVAZX)
ZFX3(:,:,:)=JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)
ZFX2(:,:)  =JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)
ZFX1(:,:)  =JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)
JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)=ZY3(:,:,:)
JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)  =ZY2(:,:)
JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)  =ZY1(:,:)
!FB      this tests jgnrad only
!FB      call stepoad('0AA00XAG0')
CALL CVAR2INAD(YDMTRAJ,YDGFL,YDGMV,CVA_STRUCT%YVAZG)
ZFY3(:,:,:)=JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)
ZFY2(:,:)  =JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)
ZFY1(:,:)  =JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)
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
JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)=ZX3(:,:,:) 
JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)  =ZX2(:,:)
JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)  =ZX1(:,:)
!FB      This tests cvaru3 only
!FB      CALL CVARU3(CVA_STRUCT%YVAZX)
!FB      CALL CVARU3I(CVA_STRUCT%YVAZX)
CALL CVAR2(YDGMV,YDMTRAJ%YRGMV5,CVA_STRUCT%YVAZX)
CALL CVAR2IN(YDMTRAJ,YDGFL,YDGMV,CVA_STRUCT%YVAZX)
ZFX3(:,:,:)=JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)-ZX3(:,:,:)
ZFX2(:,:)  =JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)-ZX2(:,:)
ZFX1(:,:)  =JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)-ZX1(:,:)
ZS3D=SUM(ZFX3(:,:,:)*ZFX3(:,:,:))
ZS2D=SUM(ZFX2(:,:)*ZFX2(:,:))
ZS1D=SUM(ZFX1(:,:)*ZFX1(:,:))
WRITE(NULOUT,*) ' dist( CVAR2IN.CVAR2.X , X ) = ',ZS3D+ZS2D+ZS1D
WRITE(NULOUT,*) '  breakdown 3D/2D/1D fields=',ZS3D,ZS2D,ZS1D
IF (KPRT>=1) THEN
  ZS1V=SUM(ZX3(:,:,1)*ZX3(:,:,1))
  ZS2V=SUM(JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,1)*JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,1))
  ZS1D=SUM(ZX3(:,:,2)*ZX3(:,:,2))
  ZS2D=SUM(JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,2)*JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,2))
  ZS1T=SUM(ZX3(:,:,3)*ZX3(:,:,3))
  ZS2T=SUM(JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,3)*JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,3))
  ZS1Q=SUM(ZX3(:,:,4)*ZX3(:,:,4))
  ZS2Q=SUM(JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,4)*JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,4))
  ZS1P=SUM(ZX2(:,1)*ZX2(:,1))
  ZS2P=SUM(JB_STRUCT%JB_DATA%SPJB%SP2D(:,1)*JB_STRUCT%JB_DATA%SPJB%SP2D(:,1))
  ZS1M=SUM(ZX1(:,:)*ZX1(:,:))
  ZS2M=SUM(JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)*JB_STRUCT%JB_DATA%SPJB%SP1D(:,:))
  WRITE(NULOUT,*) '  VOR components : ',ZS1V,ZS2V
  WRITE(NULOUT,*) '  DIV components : ',ZS1D,ZS2D
  WRITE(NULOUT,*) '   T  components : ',ZS1T,ZS2T
  WRITE(NULOUT,*) '   Q  components : ',ZS1Q,ZS2Q
  WRITE(NULOUT,*) '   SP components : ',ZS1P,ZS2P
  WRITE(NULOUT,*) 'MEAN WIND comp.  : ',ZS1M,ZS2M
ENDIF

WRITE(NULOUT,*) ' '
JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)=ZY3(:,:,:)
JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)  =ZY2(:,:)
JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)  =ZY1(:,:)
!FB     This tests cvaru3 only
!FB      CALL CVARU3I(CVA_STRUCT%YVAZX)
!FB      CALL CVARU3(CVA_STRUCT%YVAZX)
CALL CVAR2IN(YDMTRAJ,YDGFL,YDGMV,CVA_STRUCT%YVAZX)
CALL CVAR2(YDGMV,YDMTRAJ%YRGMV5,CVA_STRUCT%YVAZX)
ZFY3(:,:,:)=JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)-ZY3(:,:,:)
ZFY2(:,:)  =JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)-ZY2(:,:)
ZFY1(:,:)  =JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)-ZY1(:,:)
ZS3D=SUM(ZFY3(:,:,:)*ZFY3(:,:,:))
ZS2D=SUM(ZFY2(:,:)*ZFY2(:,:))
ZS1D=SUM(ZFY1(:,:)*ZFY1(:,:))
WRITE(NULOUT,*) ' dist( CVAR2.CVAR2IN.Y , Y ) = ',ZS3D+ZS2D+ZS1D
WRITE(NULOUT,*) '  breakdown 3D/2D/1D fields=',ZS3D,ZS2D,ZS1D
IF (KPRT>=1) THEN
  ZS1V=SUM(ZY3(:,:,1)*ZY3(:,:,1))
  ZS2V=SUM(JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,1)*JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,1))
  ZS1D=SUM(ZY3(:,:,2)*ZY3(:,:,2))
  ZS2D=SUM(JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,2)*JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,2))
  ZS1T=SUM(ZY3(:,:,3)*ZY3(:,:,3))
  ZS2T=SUM(JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,3)*JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,3))
  ZS1Q=SUM(ZY3(:,:,4)*ZY3(:,:,4))
  ZS2Q=SUM(JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,4)*JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,4))
  ZS1P=SUM(ZY2(:,1)*ZY2(:,1))
  ZS2P=SUM(JB_STRUCT%JB_DATA%SPJB%SP2D(:,1)*JB_STRUCT%JB_DATA%SPJB%SP2D(:,1))
  ZS1M=SUM(ZY1(:,:)*ZY1(:,:))
  ZS2M=SUM(JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)*JB_STRUCT%JB_DATA%SPJB%SP1D(:,:))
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
JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)=ZX3(:,:,:)
JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)  =ZX2(:,:)
JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)  =ZX1(:,:)
!FB      This tests cvaru3 only
!FB      CALL CVARU3AD(CVA_STRUCT%YVAZG)
!FB      CALL CVARU3IAD(CVA_STRUCT%YVAZG)
CALL CVAR2AD(YDGMV,YDMTRAJ%YRGMV5,CVA_STRUCT%YVAZG)
CALL CVAR2INAD(YDMTRAJ,YDGFL,YDGMV,CVA_STRUCT%YVAZG)
ZFX3(:,:,:)=JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)-ZX3(:,:,:)
ZFX2(:,:)  =JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)-ZX2(:,:)
ZFX1(:,:)  =JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)-ZX1(:,:)
ZS3D=SUM(ZFX3(:,:,:)*ZFX3(:,:,:))
ZS2D=SUM(ZFX2(:,:)*ZFX2(:,:))
ZS1D=SUM(ZFX1(:,:)*ZFX1(:,:))
WRITE(NULOUT,*) ' dist( CVAR2INAD.CVAR2AD.X , X ) = ',ZS3D+ZS2D+ZS1D
WRITE(NULOUT,*) '  breakdown 3D/2D/1D fields=',ZS3D,ZS2D,ZS1D
IF (KPRT>=1) THEN
  ZS1V=SUM(ZX3(:,:,1)*ZX3(:,:,1))
  ZS2V=SUM(JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,1)*JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,1))
  ZS1D=SUM(ZX3(:,:,2)*ZX3(:,:,2))
  ZS2D=SUM(JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,2)*JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,2))
  ZS1T=SUM(ZX3(:,:,3)*ZX3(:,:,3))
  ZS2T=SUM(JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,3)*JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,3))
  ZS1Q=SUM(ZX3(:,:,4)*ZX3(:,:,4))
  ZS2Q=SUM(JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,4)*JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,4))
  ZS1P=SUM(ZX2(:,1)*ZX2(:,1))
  ZS2P=SUM(JB_STRUCT%JB_DATA%SPJB%SP2D(:,1)*JB_STRUCT%JB_DATA%SPJB%SP2D(:,1))
  ZS1M=SUM(ZX1(:,:)*ZX1(:,:))
  ZS2M=SUM(JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)*JB_STRUCT%JB_DATA%SPJB%SP1D(:,:))
  WRITE(NULOUT,*) '  VOR components : ',ZS1V,ZS2V
  WRITE(NULOUT,*) '  DIV components : ',ZS1D,ZS2D
  WRITE(NULOUT,*) '   T  components : ',ZS1T,ZS2T
  WRITE(NULOUT,*) '   Q  components : ',ZS1Q,ZS2Q
  WRITE(NULOUT,*) '   SP components : ',ZS1P,ZS2P
  WRITE(NULOUT,*) ' MEAN WIND comp. : ',ZS1M,ZS2M
ENDIF

WRITE(NULOUT,*) ' '
JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)=ZY3(:,:,:)
JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)  =ZY2(:,:)
JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)  =ZY1(:,:)
!FB      This tests cvaru3 only
!FB      CALL CVARU3IAD(CVA_STRUCT%YVAZG)
!FB      CALL CVARU3AD(CVA_STRUCT%YVAZG)
CALL CVAR2INAD(YDMTRAJ,YDGFL,YDGMV,CVA_STRUCT%YVAZG)
CALL CVAR2AD(YDGMV,YDMTRAJ%YRGMV5,CVA_STRUCT%YVAZG)
ZFY3(:,:,:)=JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)-ZY3(:,:,:)
ZFY2(:,:)  =JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)-ZY2(:,:)
ZFY1(:,:)  =JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)-ZY1(:,:)
ZS3D=SUM(ZFY3(:,:,:)*ZFY3(:,:,:))
ZS2D=SUM(ZFY2(:,:)*ZFY2(:,:))
ZS1D=SUM(ZFY1(:,:)*ZFY1(:,:))
WRITE(NULOUT,*) ' dist( CVAR2AD.CVAR2INAD.Y , Y ) = ',ZS3D+ZS2D+ZS1D
WRITE(NULOUT,*) '  breakdown 3D/2D fields=',ZS3D,ZS2D,ZS1D
IF (KPRT>=1) THEN
  ZS1V=SUM(ZY3(:,:,1)*ZY3(:,:,1))
  ZS2V=SUM(JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,1)*JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,1))
  ZS1D=SUM(ZY3(:,:,2)*ZY3(:,:,2))
  ZS2D=SUM(JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,2)*JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,2))
  ZS1T=SUM(ZY3(:,:,3)*ZY3(:,:,3))
  ZS2T=SUM(JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,3)*JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,3))
  ZS1Q=SUM(ZY3(:,:,4)*ZY3(:,:,4))
  ZS2Q=SUM(JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,4)*JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,4))
  ZS1P=SUM(ZY2(:,1)*ZY2(:,1))
  ZS2P=SUM(JB_STRUCT%JB_DATA%SPJB%SP2D(:,1)*JB_STRUCT%JB_DATA%SPJB%SP2D(:,1))
  ZS1M=SUM(ZY1(:,:)*ZY1(:,:))
  ZS2M=SUM(JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)*JB_STRUCT%JB_DATA%SPJB%SP1D(:,:))
  WRITE(NULOUT,*) '  VOR components : ',ZS1V,ZS2V
  WRITE(NULOUT,*) '  DIV components : ',ZS1D,ZS2D
  WRITE(NULOUT,*) '   T  components : ',ZS1T,ZS2T
  WRITE(NULOUT,*) '   Q  components : ',ZS1Q,ZS2Q
  WRITE(NULOUT,*) '   SP components : ',ZS1P,ZS2P
  WRITE(NULOUT,*) ' MEAN WIND comp. : ',ZS1M,ZS2M
ENDIF

JB_STRUCT%JB_DATA%LSUBBG=LLSUBBG
!       Stop here because SPA3/2/1 may now be unsuitable for the subsequent job
WRITE(NULOUT,*) 'End of testing, bye.'
STOP

!     ------------------------------------------------------------------
END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('SUEJBTEST',1,ZHOOK_HANDLE)
END SUBROUTINE SUEJBTEST
