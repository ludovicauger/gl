SUBROUTINE ECOSJR

!**** *ECOSJR*  - COST FUNCTION IN SPECTRAL SPACE

!     Purpose.
!     --------
!     EVALUATE THE COST-FUNCTION AND THE GRADIENT

!**   Interface.
!     ----------
!        *CALL* *ECOSJR

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Liviu DRAGULANESCU  (based on COSJR of Arpege)
!      Original : 97-05-08

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      02-04-23 : C. Fischer phase with cy25
!      03-04-08 : C. Fischer phase with cy26
!      V. Guidard    01-Apr-2004 bugfix on FUVB
!      K. Yessad (jul 2011): report COSJR bugfix introduced in CY37R3.
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : YRDIM
USE YOMDIMF  , ONLY : NF3D     ,NFD2D
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDYN   , ONLY : SIDELP   ,SITR     ,SIRPRG   ,SIRPRN
USE YOMLUN   , ONLY : NULOUT
USE YOMCT3   , ONLY : NSTEP
USE YOMCOSJR , ONLY : FALTSEL  ,FSURSEL  ,FSPALT   ,FSPSUR
USE YOMCST   , ONLY : RCPD     ,RLVTT
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,SPSP     ,SPUB, SPVB
USE YOMSP5   , ONLY : SP5VOR   ,SP5DIV   ,SP5T     ,SP5Q     ,SP5SP    ,SP5UB, SP5VB
USE YOMSPJB , ONLY : SP7VOR   ,SP7DIV   ,SP7T     ,SP7Q  , SP7SP, SP7UB, SP7VB
USE YOMLAP   , ONLY : YRLAP 
USE YEMLAP   , ONLY : YRLEP
USE YOMVAR   , ONLY : NSIM4D   ,NDIAG
USE YOMLCZ   , ONLY : LOCNORM  ,COENEWQTERM
USE YOMMP    , ONLY : YRMP
USE YEMCOSJR , ONLY : FUVB
USE MPL_MODULE

!     ------------------------------------------------------------------

IMPLICIT NONE

!     ZFSPALT(.,.,.) : CONTRIBUTION FOR THE COST FUNCTION OF EACH SET
!                      OF OBSERVATIONS (BY WAVE NUMBER)
!           IF (LZOWA)      ==> ZONAL WAVE NUMBER
!           ELSE            ==> TOTAL WAVE NUMBER
REAL(KIND=JPRB) :: ZFSPALT(YRDIMV%NFLEVL,NF3D,YRDIM%NUMP), ZFSPSUR(NFD2D,YRDIM%NUMP)
REAL(KIND=JPRB) :: ZSPVOR(YRDIMV%NFLEVL,YRDIM%NSPEC2),ZSPDIV(YRDIMV%NFLEVL,YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZSPT  (YRDIMV%NFLEVL,YRDIM%NSPEC2),ZSPQ  (YRDIMV%NFLEVL,YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZSPSP (      YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZSPUB(YRDIMV%NFLEVL),ZSPVB(YRDIMV%NFLEVL)

INTEGER(KIND=JPIM) :: IM, IMN, ISP, JLEV, JMLOC, JN, JVAR, ILEV

REAL(KIND=JPRB) :: Z, ZDIV, ZQ, ZSP, ZSPB, ZT, ZVOR, ZZF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "stepo.intfb.h"
#include "stepoad.intfb.h"
#include "stepotl.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(NFLEVL=>YRDIMV%NFLEVL, NFLEVG=>YRDIMV%NFLEVG, &
 & NSPEC2=>YRDIM%NSPEC2, NUMP=>YRDIM%NUMP, &
 & NPSP=>YRMP%NPSP, MYLEVS=>YRMP%MYLEVS)

IF (LHOOK) CALL DR_HOOK('ECOSJR',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1. Starts COSTRA.
!           --------------
ZFSPALT(:,:,:)=FSPALT(:,:,:)
IF (NPSP == 1) ZFSPSUR(:,:)=FSPSUR(:,:)

!      --------------------------------------------------------------

!*       2. COMPUTATION OF THE COST FUNCTION AND ITS GRADIENT.
!           -------------------------------------------------

!                           save current model state
ZSPVOR(:,:)=SPVOR(:,:)
ZSPDIV(:,:)=SPDIV(:,:)
ZSPT(:,:)  =SPT(:,:)
ZSPQ(:,:)  =SPQ(:,:)
ZSPUB(:)   =SPUB(:)
ZSPVB(:)   =SPVB(:)
IF (NPSP == 1) ZSPSP(:)=SPSP(:)

!                          compute X - Xref (works at any time)
SPVOR(:,:)=SP5VOR(:,:)-SP7VOR(:,:)
SPDIV(:,:)=SP5DIV(:,:)-SP7DIV(:,:)
SPT(:,:)  =SP5T(:,:)  -SP7T(:,:)
SPQ(:,:)  =SP5Q(:,:)  -SP7Q(:,:)
SPUB(:)   =SP5UB(:)   -SP7UB(:)
SPVB(:)   =SP5VB(:)   -SP7VB(:)
IF (NPSP == 1) SPSP(:)=SP5SP(:)-SP7SP(:)

!                  Mask Operator
IF(LOCNORM) THEN
  CALL STEPO  ('0K0000000')
  CALL STEPOTL('0GB0L0AA0')
ENDIF

DO JMLOC=1,NUMP
  IM=YRLAP%MYMS(JMLOC)
  DO JN=0,YRLEP%NCPL4M(IM)-1
    ISP=YRLEP%NESM0(IM)+JN
    IMN=YRLEP%NPME(IM)+JN/4

    ZSP=SIRPRG/SIRPRN/2.0_JPRB
    Z=ZSP*(SPSP(ISP))**2
    SPSP(ISP)=FSURSEL(1)*ZSP*SPSP(ISP)*2.0_JPRB
    FSPSUR(1,JMLOC) = FSPSUR(1,JMLOC) + Z
!                 3D Weights
    DO JLEV=1,NFLEVL
      ILEV=MYLEVS(JLEV)
      ZVOR=-YRLEP%RLEPINM(IMN)*SIDELP(ILEV)/2.0_JPRB
      ZDIV=-YRLEP%RLEPINM(IMN)*SIDELP(ILEV)/2.0_JPRB
      ZT  =RCPD*SIDELP(ILEV)/SITR/2.0_JPRB
      ZQ=COENEWQTERM*( (RLVTT**2)/(RCPD*SITR) )&
       & *SIDELP(ILEV)/2.0_JPRB  
!               Jr & gradJr, Vorticity
      Z=ZVOR*(SPVOR(JLEV,ISP))**2
      SPVOR(JLEV,ISP)=FALTSEL(ILEV,1)*ZVOR*SPVOR(JLEV,ISP)*2.0_JPRB
      FSPALT (JLEV,1,JMLOC)=FSPALT (JLEV,1,JMLOC)+Z
!               Jr & gradJr, Divergence
      Z=ZDIV*(SPDIV(JLEV,ISP))**2
      SPDIV(JLEV,ISP)=FALTSEL(ILEV,2)*ZDIV*SPDIV(JLEV,ISP)*2.0_JPRB
      FSPALT (JLEV,2,JMLOC)=FSPALT (JLEV,2,JMLOC)+Z
!               Jr & gradJr, Temperature
      Z=ZT*(SPT(JLEV,ISP))**2
      SPT(JLEV,ISP)=FALTSEL(ILEV,3)*ZT*SPT(JLEV,ISP)*2.0_JPRB
      FSPALT (JLEV,3,JMLOC)=FSPALT (JLEV,3,JMLOC)+Z
!               Jr & gradJr, Humidity
      Z=ZQ*(SPQ(JLEV,ISP))**2
      SPQ(JLEV,ISP)=FALTSEL(ILEV,4)*ZQ*SPQ(JLEV,ISP)*2.0_JPRB
      FSPALT(JLEV,4,JMLOC)=FSPALT(JLEV,4,JMLOC)+Z
    ENDDO
  ENDDO
ENDDO

DO JLEV=1,NFLEVG
  ZSPB=SIDELP(JLEV)/2.0_JPRB
  Z=ZSPB*(SPUB(JLEV))**2
  FUVB(JLEV,1)=FUVB(JLEV,1)+Z
  SPUB(JLEV)=ZSPB*SPUB(JLEV)*2.0_JPRB
  Z=ZSPB*(SPVB(JLEV))**2
  FUVB(JLEV,2)=FUVB(JLEV,2)+Z
  SPVB(JLEV)=ZSPB*SPVB(JLEV)*2.0_JPRB
ENDDO

!               Adjoint Mask operator
IF(LOCNORM)  THEN
  CALL STEPOAD('0GB0L0AA0')
ENDIF
!               gradJ = gradJ + gradJr
SPVOR(:,:)=SPVOR(:,:)+ZSPVOR(:,:)
SPDIV(:,:)=SPDIV(:,:)+ZSPDIV(:,:)
SPT(:,:)=SPT(:,:)+ZSPT(:,:)
SPQ(:,:)=SPQ(:,:)+ZSPQ(:,:)

SPUB(:)=SPUB(:)+ZSPUB(:)
SPVB(:)=SPVB(:)+ZSPVB(:)

IF (NPSP == 1) THEN
  SPSP(:)=SPSP(:)+ZSPSP(:)
ENDIF

!     ------------------------------------------------------------------

!*       3. Writes diagnostics.
!           -------------------

IF (NDIAG /= 0) THEN
  ZFSPALT(:,:,:)=FSPALT(:,:,:)-ZFSPALT(:,:,:)
  ZZF=0.0_JPRB
  DO JMLOC=1,NUMP
    DO JVAR=1,NF3D
      DO JLEV=1,NFLEVL
        ZZF=ZZF+ZFSPALT(JLEV,JVAR,JMLOC)
      ENDDO
    ENDDO
  ENDDO
  IF (NPSP == 1) THEN
    ZFSPSUR(:,:)=FSPSUR(:,:)-ZFSPSUR(:,:)
    DO JMLOC=1,NUMP
      DO JVAR=1,NFD2D
        ZZF=ZZF+ZFSPSUR(JVAR,JMLOC)
      ENDDO
    ENDDO
  ENDIF

  CALL MPL_ALLREDUCE(ZZF,'SUM',LDREPROD=.FALSE.,CDSTRING='ECOSJR:')

  WRITE(UNIT=NULOUT,FMT='(1X,''SIMUL= '',I3,2X,''NSTEP = ''&
   & ,I3,2X,''CONTRIBUTION = '',E13.7)') NSIM4D, NSTEP, ZZF  
  WRITE(NULOUT,*) 'COENEWQTERM = ',COENEWQTERM
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ECOSJR',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE ECOSJR
