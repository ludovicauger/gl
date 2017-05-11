SUBROUTINE ECOSJR(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC)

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
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT3   , ONLY : NSTEP
USE YOMCOSJR , ONLY : FALTSEL  ,FSURSEL  ,FSPALT   ,FSPSUR
USE YOMCST   , ONLY : RCPD     ,RLVTT
USE YOMSP5   , ONLY : SPA5
USE YOMVAR   , ONLY : NSIM4D   ,NDIAG
USE YOMLCZ   , ONLY : LOCNORM  ,COENEWQTERM
USE YEMCOSJR , ONLY : FUVB
USE MPL_MODULE
USE VARBC_CLASS, ONLY : CLASS_VARBC

!     ------------------------------------------------------------------

IMPLICIT NONE

!     ZFSPALT(.,.,.) : CONTRIBUTION FOR THE COST FUNCTION OF EACH SET
!                      OF OBSERVATIONS (BY WAVE NUMBER)
!           IF (LZOWA)      ==> ZONAL WAVE NUMBER
!           ELSE            ==> TOTAL WAVE NUMBER
TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
TYPE(MODEL)    ,INTENT(INOUT)   :: YDMODEL
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC
REAL(KIND=JPRB) :: ZFSPALT(YDGEOMETRY%YRDIMV%NFLEVL,YDMODEL%YRML_GCONF%YRDIMF%NF3D,YDGEOMETRY%YRDIM%NUMP),ZFSPSUR(YDMODEL%YRML_GCONF%YRDIMF%NFD2D,YDGEOMETRY%YRDIM%NUMP)
REAL(KIND=JPRB) :: ZSPVOR(YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2),&
 & ZSPDIV(YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZSPT  (YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2),&
 & ZSPQ  (YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZSPSP (      YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZSPUB(YDGEOMETRY%YRDIMV%NFLEVL),ZSPVB(YDGEOMETRY%YRDIMV%NFLEVL)

INTEGER(KIND=JPIM) :: IM, IMN, ISP, JLEV, JMLOC, JN, JVAR, ILEV

REAL(KIND=JPRB) :: Z, ZDIV, ZQ, ZSP, ZSPB, ZT, ZVOR, ZZF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "stepo.intfb.h"
#include "stepoad.intfb.h"
#include "stepotl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ECOSJR',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, &
 & YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDSP=>YDFIELDS%YRSPEC, YRLEP=>YDGEOMETRY%YRELAP, YRLAP=>YDGEOMETRY%YRLAP, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
 & YDMP=>YDGEOMETRY%YRMP, YDDIMF=>YDMODEL%YRML_GCONF%YRDIMF,YDDYN=>YDMODEL%YRML_DYN%YRDYN)

ASSOCIATE( &
 & NF3D=>YDDIMF%NF3D, NFD2D=>YDDIMF%NFD2D, &
 & NSPEC2=>YDDIM%NSPEC2, NUMP=>YDDIM%NUMP, &
 & NPSP=>YDMP%NPSP, MYLEVS=>YDMP%MYLEVS, &
 & NFLEVL=>YDDIMV%NFLEVL, NFLEVG=>YDDIMV%NFLEVG, &
 & SIDELP=>YDDYN%SIDELP, SITR=>YDDYN%SITR, SIRPRG=>YDDYN%SIRPRG, &
 & SIRPRN=>YDDYN%SIRPRN)
!     ------------------------------------------------------------------

!*       1. Starts COSTRA.
!           --------------
ZFSPALT(:,:,:)=FSPALT(:,:,:)
IF (NPSP == 1) ZFSPSUR(:,:)=FSPSUR(:,:)

!      --------------------------------------------------------------

!*       2. COMPUTATION OF THE COST FUNCTION AND ITS GRADIENT.
!           -------------------------------------------------

!                           save current model state
ZSPVOR(:,:)=YDSP%VOR(:,:)
ZSPDIV(:,:)=YDSP%DIV(:,:)
ZSPT(:,:)  =YDSP%T(:,:)
ZSPQ(:,:)  =YDSP%Q(:,:)
ZSPUB(:)   =YDSP%UB(:)
ZSPVB(:)   =YDSP%VB(:)
IF (NPSP == 1) ZSPSP(:)=YDSP%SP(:)

!                          compute X - Xref (works at any time)
CALL ABOR1('CODE IS BROKEN BECAUSE SPA7 NO LONGER EXISTS 1')
!!SPA3%VOR(:,:)=SPA5%VOR(:,:)- YD_BG%SPEC(NUPTRA)%VOR(:,:)
!!SPA3%DIV(:,:)=SPA5%DIV(:,:)- YD_BG%SPEC(NUPTRA)%DIV(:,:)
!!SPA3%T(:,:)  =SPA5%T(:,:)  - YD_BG%SPEC(NUPTRA)%T(:,:)
!!SPA3%Q(:,:)  =SPA5%Q(:,:)  - YD_BG%SPEC(NUPTRA)%Q(:,:)
!!SPA3%UB(:)   =SPA5%UB(:)   - YD_BG%SPEC(NUPTRA)%UB(:)
!!SPA3%VB(:)   =SPA5%VB(:)   - YD_BG%SPEC(NUPTRA)%VB(:)
!!IF (NPSP == 1) SPA3%SP(:)=SPA5%SP(:)- YD_BG%SPEC(NUPTRA)%SP(:)

!                  Mask Operator
IF(LOCNORM) THEN
  CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'0K0000000',YDVARBC)
  CALL STEPOTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'0GB0L0AA0')
ENDIF

DO JMLOC=1,NUMP
  IM=YRLAP%MYMS(JMLOC)
  DO JN=0,YRLEP%NCPL4M(IM)-1
    ISP=YRLEP%NESM0(IM)+JN
    IMN=YRLEP%NPME(IM)+JN/4

    ZSP=SIRPRG/SIRPRN/2.0_JPRB
    Z=ZSP*(YDSP%SP(ISP))**2
    YDSP%SP(ISP)=FSURSEL(1)*ZSP*YDSP%SP(ISP)*2.0_JPRB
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
      Z=ZVOR*(YDSP%VOR(JLEV,ISP))**2
      YDSP%VOR(JLEV,ISP)=FALTSEL(ILEV,1)*ZVOR*YDSP%VOR(JLEV,ISP)*2.0_JPRB
      FSPALT (JLEV,1,JMLOC)=FSPALT (JLEV,1,JMLOC)+Z
!               Jr & gradJr, Divergence
      Z=ZDIV*(YDSP%DIV(JLEV,ISP))**2
      YDSP%DIV(JLEV,ISP)=FALTSEL(ILEV,2)*ZDIV*YDSP%DIV(JLEV,ISP)*2.0_JPRB
      FSPALT (JLEV,2,JMLOC)=FSPALT (JLEV,2,JMLOC)+Z
!               Jr & gradJr, Temperature
      Z=ZT*(YDSP%T(JLEV,ISP))**2
      YDSP%T(JLEV,ISP)=FALTSEL(ILEV,3)*ZT*YDSP%T(JLEV,ISP)*2.0_JPRB
      FSPALT (JLEV,3,JMLOC)=FSPALT (JLEV,3,JMLOC)+Z
!               Jr & gradJr, Humidity
      Z=ZQ*(YDSP%Q(JLEV,ISP))**2
      YDSP%Q(JLEV,ISP)=FALTSEL(ILEV,4)*ZQ*YDSP%Q(JLEV,ISP)*2.0_JPRB
      FSPALT(JLEV,4,JMLOC)=FSPALT(JLEV,4,JMLOC)+Z
    ENDDO
  ENDDO
ENDDO

DO JLEV=1,NFLEVG
  ZSPB=SIDELP(JLEV)/2.0_JPRB
  Z=ZSPB*(YDSP%UB(JLEV))**2
  FUVB(JLEV,1)=FUVB(JLEV,1)+Z
  YDSP%UB(JLEV)=ZSPB*YDSP%UB(JLEV)*2.0_JPRB
  Z=ZSPB*(YDSP%VB(JLEV))**2
  FUVB(JLEV,2)=FUVB(JLEV,2)+Z
  YDSP%VB(JLEV)=ZSPB*YDSP%VB(JLEV)*2.0_JPRB
ENDDO

!               Adjoint Mask operator
IF(LOCNORM)  THEN
  CALL STEPOAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'0GB0L0AA0',YDVARBC)
ENDIF
!               gradJ = gradJ + gradJr
YDSP%VOR(:,:)=YDSP%VOR(:,:)+ZSPVOR(:,:)
YDSP%DIV(:,:)=YDSP%DIV(:,:)+ZSPDIV(:,:)
YDSP%T(:,:)=YDSP%T(:,:)+ZSPT(:,:)
YDSP%Q(:,:)=YDSP%Q(:,:)+ZSPQ(:,:)

YDSP%UB(:)=YDSP%UB(:)+ZSPUB(:)
YDSP%VB(:)=YDSP%VB(:)+ZSPVB(:)

IF (NPSP == 1) THEN
  YDSP%SP(:)=YDSP%SP(:)+ZSPSP(:)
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

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ECOSJR',1,ZHOOK_HANDLE)
END SUBROUTINE ECOSJR
