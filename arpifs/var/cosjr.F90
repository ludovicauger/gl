SUBROUTINE COSJR(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL)

!**** *COSJR*  - COST FUNCTION IN SPECTRAL SPACE

!     Purpose.
!     --------
!     EVALUATE THE COST-FUNCTION AND THE GRADIENT

!**   Interface.
!     ----------
!        *CALL* *COSJR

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
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15 under the name COSTRA

!     Modifications.
!     --------------
!      Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      A. Geer      27-Jul-2015  VarBC is now an object passed by argument, for OOPS
!      O. Marsden   August 2016  Removed use of SPA3
!     ------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT3   , ONLY : NSTEP
USE YOMCOSJR , ONLY : FALTSEL, FSURSEL, FSPALT, FSPSUR
USE YOMCST   , ONLY : RCPD, RLVTT
USE YOMSP5   , ONLY : SPA5
USE YOMSPJB  , ONLY : SPA7
USE YOMVAR   , ONLY : NSIM4D, NDIAG, LZOWA, LREFINC
USE YOMLCZ   , ONLY : LOCNORM, COENEWQTERM
USE MPL_MODULE
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE VARBC_CLASS, ONLY : CLASS_VARBC

IMPLICIT NONE

!      -----------------------------------------------------------
TYPE(GEOMETRY)   ,INTENT(INOUT) :: YDGEOMETRY !! INOUT needed for STEPOAD call
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)      ,INTENT(INOUT) :: YDMODEL

REAL(KIND=JPRB) :: ZFSPALT(YDGEOMETRY%YRDIMV%NFLEVL,YDMODEL%YRML_GCONF%YRDIMF%NF3D,YDGEOMETRY%YRDIM%NUMP),&
 &                 ZFSPSUR(YDMODEL%YRML_GCONF%YRDIMF%NFD2D,YDGEOMETRY%YRDIM%NUMP)
REAL(KIND=JPRB) :: ZSPVOR(YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2),&
 & ZSPDIV(YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZSPT  (YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2),&
 & ZSPQ  (YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZSPO3 (YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2),ZSPSP (       YDGEOMETRY%YRDIM%NSPEC2)

INTEGER(KIND=JPIM) :: ILEV, IM, INM, IX, JIR, JLEV, JMLOC, JN, JVAR  

REAL(KIND=JPRB) :: Z, ZDIV, ZMET, ZO3, ZQ, ZSP, ZT, ZVOR, ZZF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "stepo.intfb.h"
#include "stepoad.intfb.h"
#include "stepotl.intfb.h"
#include "spnorm.intfb.h"

!     ZFSPALT(.,.,.) : CONTRIBUTION FOR THE COST FUNCTION FROM COSJR 

!           IF (LZOWA)      ==> ZONAL WAVE NUMBER
!           ELSE            ==> TOTAL WAVE NUMBER

!      --------------------------------------------------------------

!*       1. Starts COSTRA.
!           --------------
IF (LHOOK) CALL DR_HOOK('COSJR',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL, &
 & YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
 & YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP, &
 & YDDYN=>YDMODEL%YRML_DYN%YRDYN,YGFL=>YDMODEL%YRML_GCONF%YGFL,YDDIMF=>YDMODEL%YRML_GCONF%YRDIMF)

ASSOCIATE(YO3=>YGFL%YO3, &
 & NSMAX=>YDDIM%NSMAX, NSPEC2=>YDDIM%NSPEC2, NUMP=>YDDIM%NUMP, &
 & NF3D=>YDDIMF%NF3D, NFD2D=>YDDIMF%NFD2D, &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & SIDELP=>YDDYN%SIDELP, SIRPRG=>YDDYN%SIRPRG, SIRPRN=>YDDYN%SIRPRN, &
 & SITR=>YDDYN%SITR, &
 & MYMS=>YDLAP%MYMS, NASM0=>YDLAP%NASM0, RLAPIN=>YDLAP%RLAPIN, &
 & MYLEVS=>YDMP%MYLEVS, NPSP=>YDMP%NPSP)
ZFSPALT(:,:,:)=FSPALT(:,:,:)
IF (NPSP == 1) ZFSPSUR(:,:)=FSPSUR(:,:)

!      --------------------------------------------------------------

!*       2. COMPUTATION OF THE COST FUNCTION AND ITS GRADIENT.
!           -------------------------------------------------

!                           save current model state
ZSPVOR(:,:)=YDFIELDS%YRSPEC%VOR(:,:)
ZSPDIV(:,:)=YDFIELDS%YRSPEC%DIV(:,:)
ZSPT(:,:)  =YDFIELDS%YRSPEC%T(:,:)
ZSPQ(:,:)  =YDFIELDS%YRSPEC%Q(:,:)
IF (YO3%LSP) ZSPO3(:,:)=YDFIELDS%YRSPEC%O3(:,:)
IF (NPSP==1) ZSPSP(:)=YDFIELDS%YRSPEC%SP(:)

!                       Check the TL version (or not) for the 801.

!                       Compute dX - Xfcast - Xref
!                       This only works at the end of the integration,
!                       because SPVOR (etc.) has not been touched since CNT3TL.
!                       SPVOR (etc.) contains dX fieldset.
!                       SP5 contains Xfcast fieldset.
!                       In case LREFINC = T, SP7 contains a delta fieldset (Xref1 - Xref2)
!                       In case LREFINC = F, SP7 contains a full fielset Xref

  IF (LREFINC) THEN
!   CALL ABOR1('CODE IS BROKEN BECAUSE SPA7 NO LONGER EXISTS 1')
      YDFIELDS%YRSPEC%VOR(:,:) = SPA7%VOR(:,:)  !! was SPA3
      YDFIELDS%YRSPEC%DIV(:,:) = SPA7%DIV(:,:)
      YDFIELDS%YRSPEC%T(:,:)   = SPA7%T(:,:)
      YDFIELDS%YRSPEC%Q(:,:)   = SPA7%Q(:,:)
      IF (YO3%LSP) YDFIELDS%YRSPEC%O3(:,:) = SPA7%O3(:,:)
      IF (NPSP==1) YDFIELDS%YRSPEC%SP(:)   = SPA7%SP(:)
    WRITE(NULOUT,*) '1---------spnorm  BACKGROUND%sp in spa3'
    CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC)
  ELSE
!   CALL ABOR1('CODE IS BROKEN BECAUSE SPA7 NO LONGER EXISTS 2')
      YDFIELDS%YRSPEC%VOR(:,:) = SPA5%VOR(:,:) - SPA7%VOR(:,:)  !! was SPA3
      YDFIELDS%YRSPEC%DIV(:,:) = SPA5%DIV(:,:) - SPA7%DIV(:,:)
      YDFIELDS%YRSPEC%T(:,:)   = SPA5%T(:,:)   - SPA7%T(:,:)
      YDFIELDS%YRSPEC%Q(:,:)   = SPA5%Q(:,:)   - SPA7%Q(:,:)
      IF (YO3%LSP) YDFIELDS%YRSPEC%O3(:,:) = SPA5%O3(:,:) - SPA7%O3(:,:)
      IF (NPSP==1) YDFIELDS%YRSPEC%SP(:)   = SPA5%SP(:)   - SPA7%SP(:)
  ENDIF

!                  Mask Operator
IF(LOCNORM) THEN
  CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'0K0000000')
  CALL STEPOTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'0GB0L0AA0')
ENDIF

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  ZMET=1.0_JPRB+REAL(MIN(1,IM),JPRB)
  DO JIR=0,MIN(IM,1)
    DO JN=IM,NSMAX
      INM=NASM0(IM)+(JN-IM)*2+JIR
      IF(LZOWA)THEN
        IX=JMLOC
      ELSE
        IX=JN+1
      ENDIF
!              Jr & gradJr, Surface Pressure
      IF (NPSP == 1) THEN
        ZSP=SIRPRG/SIRPRN/2.0_JPRB
        Z=ZMET*ZSP*(YDFIELDS%YRSPEC%SP(INM))**2     !! was SPA3
        YDFIELDS%YRSPEC%SP(INM)=FSURSEL(1)*ZSP*YDFIELDS%YRSPEC%SP(INM)*2.0_JPRB  !! was SPA3
        FSPSUR(1,IX) = FSPSUR(1,IX) + Z
      ENDIF
!              3D Weights
      DO JLEV=1,NFLEVL
        ILEV=MYLEVS(JLEV)
!            The gradient gets good if I put SIDELP=1. Why?(F. Bouttier)
        ZVOR=-RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
        ZDIV=-RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
        ZT  =RCPD*SIDELP(ILEV)/SITR/2.0_JPRB
        ZQ=COENEWQTERM*( (RLVTT**2)/(RCPD*SITR) )&
         & *SIDELP(ILEV)/2.0_JPRB  
!               Jr & gradJr, Vorticity
        Z=ZMET*ZVOR*(YDFIELDS%YRSPEC%VOR(JLEV,INM))**2  !! was SPA3
        YDFIELDS%YRSPEC%VOR(JLEV,INM)=FALTSEL(ILEV,1)*ZVOR*YDFIELDS%YRSPEC%VOR(JLEV,INM)*2.0_JPRB !! was SPA3
        FSPALT (JLEV,1,IX)=FSPALT (JLEV,1,IX)+Z
!               Jr & gradJr, Divergence
        Z=ZMET*ZDIV*(YDFIELDS%YRSPEC%DIV(JLEV,INM))**2  !! was SPA3
        YDFIELDS%YRSPEC%DIV(JLEV,INM)=FALTSEL(ILEV,2)*ZDIV*YDFIELDS%YRSPEC%DIV(JLEV,INM)*2.0_JPRB
        FSPALT (JLEV,2,IX)=FSPALT (JLEV,2,IX)+Z
!               Jr & gradJr, Temperature
        Z=ZMET*ZT*(YDFIELDS%YRSPEC%T(JLEV,INM))**2  !! was SPA3
        YDFIELDS%YRSPEC%T(JLEV,INM)=FALTSEL(ILEV,3)*ZT*YDFIELDS%YRSPEC%T(JLEV,INM)*2.0_JPRB !! was SPA3
        FSPALT (JLEV,3,IX)=FSPALT (JLEV,3,IX)+Z
!               Jr & gradJr, Humidity
        Z=ZMET*ZQ*(YDFIELDS%YRSPEC%Q(JLEV,INM))**2
        YDFIELDS%YRSPEC%Q(JLEV,INM)=FALTSEL(ILEV,4)*ZQ*YDFIELDS%YRSPEC%Q(JLEV,INM)*2.0_JPRB  !! was SPA3
        FSPALT (JLEV,4,IX)=FSPALT (JLEV,4,IX)+Z
      ENDDO
      IF (YO3%LSP) THEN
        DO JLEV=1,NFLEVL
          ILEV=MYLEVS(JLEV)
          ZO3=0.0_JPRB
!                 Jr & gradJr, Ozone
          Z=ZMET*ZO3*(YDFIELDS%YRSPEC%O3(JLEV,INM))**2  !! was SPA3
          YDFIELDS%YRSPEC%O3(JLEV,INM)=FALTSEL(ILEV,5)*ZO3*YDFIELDS%YRSPEC%O3(JLEV,INM)*2.0_JPRB  !! was SPA3
          FSPALT (JLEV,5,IX)=FSPALT (JLEV,5,IX)+Z
        ENDDO
      ENDIF
    ENDDO
  ENDDO
ENDDO
!               Adjoint Mask operator
IF(LOCNORM)  THEN
  CALL STEPOAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'0GB0L0AA0')
ENDIF
!               gradJ = gradJ + gradJr
YDFIELDS%YRSPEC%VOR(:,:)=YDFIELDS%YRSPEC%VOR(:,:)+ZSPVOR(:,:)  !! was SPA3
YDFIELDS%YRSPEC%DIV(:,:)=YDFIELDS%YRSPEC%DIV(:,:)+ZSPDIV(:,:)  !! was SPA3
YDFIELDS%YRSPEC%T(:,:)=YDFIELDS%YRSPEC%T(:,:)+ZSPT(:,:)
YDFIELDS%YRSPEC%Q(:,:)=YDFIELDS%YRSPEC%Q(:,:)+ZSPQ(:,:)
IF (YO3%LSP) YDFIELDS%YRSPEC%O3(:,:)=YDFIELDS%YRSPEC%O3(:,:)+ZSPO3(:,:)

IF (NPSP == 1) THEN
  YDFIELDS%YRSPEC%SP(:)=YDFIELDS%YRSPEC%SP(:)+ZSPSP(:)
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

  CALL MPL_ALLREDUCE(ZZF,'SUM',LDREPROD=.FALSE.,CDSTRING='COSJR:')

  WRITE(UNIT=NULOUT,FMT='(1X,''SIMUL= '',I3,2X,''NSTEP = ''&
   & ,I3,2X,''CONTRIBUTION = '',E13.7)') NSIM4D, NSTEP, ZZF  
  WRITE(NULOUT,*) 'COENEWQTERM = ',COENEWQTERM
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('COSJR',1,ZHOOK_HANDLE)
END SUBROUTINE COSJR
