SUBROUTINE CGR1(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC)

!**** *CGR1*  - Controls the sensitivity job at level 1.

!     Purpose.
!     --------
!           Controls the job at level 1.
!           Sensitivity to boundary conditions (orography)

!**   Interface.
!     ----------
!        *CALL* *CGR1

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
!     ----------     SU1YOM - initialize level 1 commons
!                    SIM4D  - Computes gradient
!                    SCAAS  - Scalar product
!                    GRTEST - Test of the gradient
!                    M1QN3  - Minimisation routine

!     Reference.
!     ----------
!        ...

!     Author.
!     -------
!      Laurent LABBE *CNRM/GMAP*
!      Original : 93-01-25 (from routine CVA1)

!     Modifications.
!     --------------
!      Modified : 02-08-08 by Y.Tremolet (use control_vectors)
!      Modified : 03-09-30 by C. Fischer remove calls to suellt, suellt7
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Sep 2008): prune enhanced diffusion (lfrein).
!      F. Vana, R. Brozkova 13-Jan-2009 : switching off physics and GFL
!                                         advection after NL M-F integration
!      M.Fisher 15-Feb-2013 : YVAZX etc. are now in CVA_STRUCT
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!      O. Marsden    August 2016 Removed use of SPA3, aobrted call to GRTEST because GOMs
!                                are not available at this point in calling tree

!     --------------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD   , ONLY : FIELDS
USE MTRAJ_MOD    , ONLY : MTRAJ
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE JO_TABLE_MOD , ONLY : JO_TABLE
USE YOMCT0       , ONLY : NCONF, LELAM, LECMWF
USE YOMCVA       , ONLY : CVA_STRUCT
USE YOMCT1       , ONLY : N1POS, N1GDI, N1SDI
USE YOMLUN       , ONLY : NULOUT
USE YOMVAR       , ONLY : NITER, NSIMU, NINFRA, NMIMP, NSIM4D, NSIM4DL, RDX, RXMIN,&
 &                        RCVGE, LTEST, LTWANA, LWREINI  
! USE YOMSENS  , ONLY : LMINI
USE YOMVRTLX     , ONLY : L801TL, LMINI
USE YOMIOMI      , ONLY : NMUPD, LWARM_RD
USE GFL_SUBS_MOD , ONLY : DEACT_CLOUD_GFL
USE VARBC_CLASS  , ONLY: CLASS_VARBC
USE CONTROL_VECTORS_MOD


!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)   ,INTENT(INOUT) :: YDGEOMETRY   !! INOUT needed for call to CNT
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)      ,INTENT(INOUT) :: YDMODEL
TYPE(JO_TABLE)   ,INTENT(INOUT) :: YDJOT
TYPE(CLASS_VARBC),INTENT(INOUT) :: YDVARBC

EXTERNAL CTONB,CTCAB
TYPE(CONTROL_VECTOR) :: YLVAZX2,YLVAZG2,YL_ZD
TYPE(CONTROL_VECTOR) :: YL_ZYBAR(NMUPD),YL_ZSBAR(NMUPD)
TYPE(CONTROL_VECTOR) :: YL_ZDIAG

INTEGER(KIND=JPIM) :: I, IMP, INDIC, INFO, INMUPD, IO, ISIM, ITER, JUPD,&
 & IDUM, IVADIM, IILM, JGFL

INTEGER(KIND=JPIM) :: ITBMIN(5),ILM(NMUPD+3)

REAL(KIND=JPRB) :: ZDF1, ZDX, ZEPS, ZF, ZFI, ZG2, ZGF, ZGI, ZGN
REAL(KIND=JPRB) :: ZCOST2,ZSTEP,ZTRIAL
REAL(KIND=JPRB) :: ZSIZE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cain.intfb.h"
#include "cnt2.intfb.h"
#include "ewreini.intfb.h"
!#include "grtest.intfb.h"
#include "scaas.intfb.h"
#include "sim4d.intfb.h"
#include "stepo.intfb.h"
#include "su1yom.intfb.h"
#include "suallt.intfb.h"
#include "suallt7.intfb.h"
#include "suhess.intfb.h"
#include "suslb.intfb.h"
#include "suswn.intfb.h"
#include "suclopn.intfb.h"
#include "suaersn.intfb.h"

!     ------------------------------------------------------------------

!*       1.    Initialize YOMCT1 and control variable
!              --------------------------------------

IF (LHOOK) CALL DR_HOOK('CGR1',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 &  YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
 &  YDMP=>YDGEOMETRY%YRMP, &
 & YDPHY=>YDMODEL%YRML_PHY_MF%YRPHY,YDPHNC=>YDMODEL%YRML_PHY_SLIN%YRPHNC,YDERAD=>YDMODEL%YRML_PHY_RAD%YRERAD, &
 & YDSIMPHL=>YDMODEL%YRML_PHY_MF%YRSIMPHL, &
 & YDPHY2=>YDMODEL%YRML_PHY_MF%YRPHY2,YDPHY0=>YDMODEL%YRML_PHY_MF%YRPHY0, &
 & YGFL=>YDMODEL%YRML_GCONF%YGFL,YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY,YDPHLC=>YDMODEL%YRML_PHY_SLIN%YRPHLC)

ASSOCIATE(NUMFLDS=>YGFL%NUMFLDS, YA=>YGFL%YA, YCOMP=>YGFL%YCOMP, YI=>YGFL%YI, &
 & YL=>YGFL%YL, YQ=>YGFL%YQ, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LAGPHY=>YDEPHY%LAGPHY, LECOND=>YDEPHY%LECOND, LECUMF=>YDEPHY%LECUMF, &
 & LEDCLD=>YDEPHY%LEDCLD, LEEVAP=>YDEPHY%LEEVAP, LEGWDG=>YDEPHY%LEGWDG, &
 & LEO3CH=>YDEPHY%LEO3CH, LEOZOC=>YDEPHY%LEOZOC, LEPCLD=>YDEPHY%LEPCLD, &
 & LEPHYS=>YDEPHY%LEPHYS, LEQNGT=>YDEPHY%LEQNGT, LERADI=>YDEPHY%LERADI, &
 & LERADS=>YDEPHY%LERADS, LESICE=>YDEPHY%LESICE, LESURF=>YDEPHY%LESURF, &
 & LEVDIF=>YDEPHY%LEVDIF, &
 & NSW=>YDERAD%NSW, NTSW=>YDERAD%NTSW, &
 & GFL=>YDGFL%GFL, &
 & LSPHLC=>YDPHLC%LSPHLC, &
 & LENCLD2=>YDPHNC%LENCLD2, LERADSW2=>YDPHNC%LERADSW2, &
 & LETRAJP=>YDPHNC%LETRAJP, &
 & LMPHYS=>YDPHY%LMPHYS, LNEIGE=>YDPHY%LNEIGE, LCVRA=>YDPHY%LCVRA, &
 & LGWD=>YDPHY%LGWD, LHMTO=>YDPHY%LHMTO, LNEBCO=>YDPHY%LNEBCO, &
 & LNEBN=>YDPHY%LNEBN, LRAY=>YDPHY%LRAY, L3MT=>YDPHY%L3MT, &
 & LCVPRO=>YDPHY%LCVPRO, LSFHYD=>YDPHY%LSFHYD, LSTRA=>YDPHY%LSTRA, &
 & LTHERMO=>YDPHY%LTHERMO, LVDIF=>YDPHY%LVDIF, LCVPP=>YDPHY%LCVPP, &
 & LCDDPRO=>YDPHY%LCDDPRO, LCONDWT=>YDPHY%LCONDWT, LPTKE=>YDPHY%LPTKE, &
 & LSIMPH=>YDSIMPHL%LSIMPH, LTRAJPS=>YDSIMPHL%LTRAJPS, &
 & ECMNP=>YDPHY0%ECMNP, GWDCD=>YDPHY0%GWDCD, GWDSE=>YDPHY0%GWDSE, &
 & XMULAF=>YDPHY2%XMULAF)
CALL ALLOCATE_CTLVEC(YLVAZX2)
CALL ALLOCATE_CTLVEC(YLVAZG2)
CALL ALLOCATE_CTLVEC(YL_ZD)
CALL SU1YOM(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC)
IF (NCONF /= 801) THEN
  N1POS=0
ENDIF
N1GDI=0
N1SDI=1

!      -------------------------------------------------------------------

!*          1.5 dummy initialisation for SUHESS.

IILM=1
IDUM=-999
IVADIM=CVA_STRUCT%YVAZX%NSIZEG

!      ------------------------------------------------------------------

!*       2.    Call level 2 control routine.
!              -----------------------------

!*       2.1  Trajectory computation if L801TL
!             --------------------------------
IF(L801TL) THEN
  CALL SUALLT7(YDGEOMETRY,YDMODEL%YRML_GCONF)
  CALL CNT2(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC)
  IF (LECMWF) THEN
    LEPHYS=.FALSE.
    LEVDIF=.FALSE.
    LESURF=.FALSE.
    LECOND=.FALSE.
    LECUMF=.FALSE.
    LEEVAP=.FALSE.
    LEGWDG=.FALSE.
    LEOZOC=.FALSE.
    LEQNGT=.FALSE.
    LERADI=.FALSE.
    LERADS=.FALSE.
    LESICE=.FALSE.
    LEDCLD=.FALSE.
    LAGPHY=.FALSE.
    LEO3CH=.FALSE.
    LEPCLD=.FALSE.
   ! TL and AD models do not support cloud fields. yet.
    CALL DEACT_CLOUD_GFL(YDDIMV,YDMODEL)
  ELSE
    LMPHYS=.FALSE.
    LCVPP=.FALSE.
    LTHERMO=.FALSE.
    LVDIF=.FALSE.
    LRAY=.FALSE.
    LGWD=.FALSE.
    LCVRA=.FALSE.
    LSTRA=.FALSE.
    LSFHYD=.FALSE.
    LNEBCO=.FALSE.
    LNEBN=.FALSE.
    L3MT=.FALSE.
    LCVPRO=.FALSE.
    LCDDPRO=.FALSE.
    LPTKE=.FALSE.
    LCONDWT=.FALSE.
    LNEIGE=.FALSE.
    LHMTO=.FALSE.
    DO JGFL=1,NUMFLDS
      YCOMP(JGFL)%LADV=.FALSE.
    ENDDO
    IF (LTRAJPS) THEN
      LSIMPH=.TRUE.
      YQ%LADV=.TRUE.
      LNEIGE=.TRUE.
      LSPHLC=.FALSE.
      ECMNP=7000._JPRB
      GWDCD=6._JPRB
      GWDSE=3.5E-03_JPRB
      XMULAF=0.0_JPRB
    ENDIF
  ENDIF
  CALL SUSLB(YDDIMV,YDMODEL)
ENDIF

IF (LETRAJP) THEN
!  LSPHLC=.FALSE.
  LEPHYS=.TRUE.
  LAGPHY=.TRUE.
  CALL SUSLB(YDDIMV,YDMODEL)
  IF (LERADSW2 .AND. NSW > 2) THEN
    !       use only 2 spectral intervals for linearized sw
    WRITE(NULOUT,*) 'USING 2 SPEC.INTERVALS FOR LINEARIZED SW'
    NSW=2
    CALL SUSWN(YDERAD,NTSW,NSW)
    CALL SUCLOPN(YDERAD,NTSW,NSW,NFLEVG)
    CALL SUAERSN (NTSW, NSW)
  ENDIF

! Put perturbation of cloud variables to zero
  IF (LENCLD2) THEN
    GFL(:,:,YA%MP,:) = 0.0_JPRB
    GFL(:,:,YL%MP,:) = 0.0_JPRB
    GFL(:,:,YI%MP,:) = 0.0_JPRB
  ENDIF
ENDIF

!*       2.2  First call to simulator
!             -----------------------
!!
IF (LELAM) THEN
  CALL SUALLT(YDGEOMETRY,YDMTRAJ,YDFIELDS%YRGMV,YDFIELDS%YRSURF,YDMODEL)
ENDIF
!!
ZF=0.0_JPRB
INDIC=4
CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,INDIC,IDUM,CVA_STRUCT%YVAZX,ZF,CVA_STRUCT%YVAZG,0,YDJOT,YDVARBC)
ZFI=ZF

ZGI=0.0_JPRB
CALL SCAAS(IDUM,CVA_STRUCT%YVAZG,CVA_STRUCT%YVAZG,ZGI)
WRITE(UNIT=NULOUT,FMT='('' INITIAL GRADIENT NORM SQUARED :''&
 & ,E14.7,''COST FUNCTION : '',E14.7)')&
 & ZGI,ZF  
!      ------------------------------------------------------------------

!*       3.    Test of the gradient.
!              ---------------------
IF(LTEST)THEN
    CALL ABOR1('GRTEST needs SUPERGOM arguments, unavailable in CGR1 : aborting')
!!  CALL GRTEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC,SIM4D,SCAAS,CVA_STRUCT%YVAZX,RDX,15,NULOUT)
ELSEIF(LELAM .AND. LWREINI) THEN

!        3.1   Write perturbed initial file for Aladin 
!              --------------------------------------
  CALL EWREINI(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,SIM4D,CVA_STRUCT%YVAZX,CVA_STRUCT%YVAZG,RDX,YDVARBC)
ENDIF
!      -----------------------------------------------------------------

!*       4.   Cost function minimisation
!             --------------------------

IF(LMINI.AND..NOT.L801TL)THEN

!*       4.1  Various initializations
!             -----------------------
  DO I=1,5
    ITBMIN(I)=0
  ENDDO
  ZDX=RXMIN
  ZDF1=ZF/NINFRA
  ZEPS=RCVGE
  IMP=NMIMP
  IO=NULOUT
  INFO=0
  ITER=NITER
  ISIM=NSIMU
  CALL ALLOCATE_CTLVEC(YL_ZDIAG)
  INMUPD=NMUPD
  DO JUPD=1,INMUPD
    CALL ALLOCATE_CTLVEC(YL_ZYBAR(JUPD))
    CALL ALLOCATE_CTLVEC(YL_ZSBAR(JUPD))
  ENDDO

!*       4.2  Quasi Newton minimisation
!             -------------------------
  CALL SUHESS(YDGEOMETRY,NMUPD,YL_ZDIAG,YL_ZYBAR,YL_ZSBAR,&
   & ITBMIN,ILM,IILM,ZSIZE,LWARM_RD)  
  CALL M1QN3(SIM4D,SCAAS,CTONB,CTCAB,IVADIM,CVA_STRUCT%YVAZX,ZF,CVA_STRUCT%YVAZG,ZDX,&
   & ZDF1,ZEPS,IMP,IO,INFO,&
   & ITER,ISIM,ITBMIN,NMUPD,INMUPD,YL_ZDIAG,YL_ZYBAR,YL_ZSBAR)  

  WRITE(NULOUT,*) 'Output mode of m1qn3=',INFO,' which means :'
  IF(INFO<0)  WRITE(NULOUT,*) ' simulator returned indic<0'
  IF(INFO==0) WRITE(NULOUT,*) ' simulator returned indic=0'
  IF(INFO==1) WRITE(NULOUT,*) ' gradient test is satisfied'
  IF(INFO==2) WRITE(NULOUT,*) ' error in m1qn3 input arguments'
  IF(INFO==3) WRITE(NULOUT,*) ' line-search blocked on tmax'
  IF(INFO==4) WRITE(NULOUT,*) ' max number of iterations reached'
  IF(INFO==5) WRITE(NULOUT,*) ' max number of simulations reached'
  IF(INFO==6) WRITE(NULOUT,*) ' line-search blocked on dxmin'
  IF(INFO==7) WRITE(NULOUT,*) ' bad gradient, line-search failed'
  IF(INFO>7)  WRITE(NULOUT,*) '   (unknown output mode ???)'

!*       4.3  Writes the optimized orography on file
!             --------------------------------------

  CALL CAIN(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,CVA_STRUCT%YVAZX,YDVARBC)

  NSIM4D=NSIM4DL
  LTWANA=.TRUE.
  CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'A00000000',YDJOT=YDJOT)
  LTWANA=.FALSE.

!*       4.4  Test of the quality of the gradient
!             -----------------------------------
  ZF=0.0_JPRB
  INDIC=4
  CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,INDIC,IDUM,CVA_STRUCT%YVAZX,ZF,CVA_STRUCT%YVAZG,NSIM4D,YDJOT,YDVARBC)

  ZGF=0.0_JPRB
  CALL SCAAS(IDUM,CVA_STRUCT%YVAZG,CVA_STRUCT%YVAZG,ZGF)
  WRITE(UNIT=NULOUT,FMT='('' FINAL GRADIENT NORM SQUARED :''&
   & ,E14.7,''COST FUNCTION : '',E14.7)')&
   & ZGF,ZF  
  WRITE(UNIT=NULOUT,FMT='('' RATIO FINAL/INITIAL GRADIENT :''&
   & ,E14.7,''COST FUNCTION : '',E14.7)')&
   & ZGF/ZGI,ZF/ZFI  

  CALL DEALLOCATE_CTLVEC(YL_ZDIAG)
  DO JUPD=1,INMUPD
    CALL DEALLOCATE_CTLVEC(YL_ZYBAR(JUPD))
    CALL DEALLOCATE_CTLVEC(YL_ZSBAR(JUPD))
  ENDDO
ENDIF

!      -----------------------------------------------------------------

!*       5.   Cost function minimisation in the case 801
!             ------------------------------------------

IF ( L801TL .AND. LMINI ) THEN

!*       5.1  Various initializations
!             -----------------------
  DO I=1,5
    ITBMIN(I)=0
  ENDDO
  ZDX=RXMIN
  ZDF1=ZF/NINFRA
  ZEPS=RCVGE
  IMP=NMIMP
  IMP=10
  IO=NULOUT
  INFO=0
  ITER=NITER
  ISIM=NSIMU
  CALL ALLOCATE_CTLVEC(YL_ZDIAG)
  INMUPD=NMUPD
  DO JUPD=1,INMUPD
    CALL ALLOCATE_CTLVEC(YL_ZYBAR(JUPD))
    CALL ALLOCATE_CTLVEC(YL_ZSBAR(JUPD))
  ENDDO

!*       5.2  Quasi Newton minimisation
!             -------------------------
  IF (LMINI) THEN
    CALL SUHESS(YDGEOMETRY,NMUPD,YL_ZDIAG,YL_ZYBAR,YL_ZSBAR,&
     & ITBMIN,ILM,IILM,ZSIZE,LWARM_RD)  
    CALL M1QN3(SIM4D,SCAAS,CTONB,CTCAB,IVADIM,&
     & CVA_STRUCT%YVAZX,ZF,CVA_STRUCT%YVAZG,ZDX,&
     & ZDF1,ZEPS,IMP,IO,INFO,&
     & ITER,ISIM,ITBMIN,NMUPD,INMUPD,YL_ZDIAG,YL_ZYBAR,YL_ZSBAR)  

    IF (ZFI<=0.) ZFI=1.
    IF (ZGI<=0.) ZGI=1.
    ZGF=0.
    CALL SCAAS(IDUM,CVA_STRUCT%YVAZG,CVA_STRUCT%YVAZG,ZGF)
    WRITE(UNIT=NULOUT,FMT='('' FINAL GRADIENT NORM SQUARED :''&
     & ,E14.7,''COST FUNCTION : '',E14.7)') ZGF,ZF  
    WRITE(UNIT=NULOUT,FMT='('' RATIO FINAL/INITIAL GRADIENT :''&
     & ,E14.7,''COST FUNCTION : '',E14.7)') ZGF/ZGI,ZF/ZFI  

    ! Re-test gradient after minimization
    IF (LTEST) THEN
      CALL ABOR1('GRTEST needs SUPERGOM arguments, unavailable in CGR1 : aborting')
      !!CALL GRTEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC,SIM4D,SCAAS,CVA_STRUCT%YVAZX,RDX,15,NULOUT)  
    END IF

    CALL DEALLOCATE_CTLVEC(YL_ZDIAG)
    DO JUPD=1,INMUPD
      CALL DEALLOCATE_CTLVEC(YL_ZYBAR(JUPD))
      CALL DEALLOCATE_CTLVEC(YL_ZSBAR(JUPD))
    ENDDO

  ELSE

!*       5.3  Compute step-size
!             -----------------
!           ZD= DESCENT DIRECTION
    YL_ZD%DATA = -CVA_STRUCT%YVAZG%DATA
    ZGI=0.0_JPRB
    CALL SCAAS(IDUM,YL_ZD,YL_ZD,ZGI)
    WRITE(UNIT=NULOUT,FMT='('' INITIAL GRADIENT NORM SQUARED :'',E14.7)') ZGI
    ZTRIAL=1.0_JPRB/SQRT(ZGI)
!           TRIAL POINT
    YLVAZX2%DATA = CVA_STRUCT%YVAZX%DATA + ZTRIAL * YL_ZD%DATA
    INDIC=4
    ZCOST2=0.0_JPRB
    CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,INDIC,IDUM,YLVAZX2,ZCOST2,YLVAZG2,0,YDJOT,YDVARBC)
    ZGN=0.0_JPRB
    CALL SCAAS(IDUM,YLVAZG2,YLVAZG2,ZGN)
    WRITE(UNIT=NULOUT&
     & ,FMT='('' AT TRIAL POINT  GRADIENT NORM SQUARED :''&
     & ,E14.7,''COST FUNCTION : '',E14.7)')&
     & ZGN,ZCOST2  
!           CALCULATE OPTIMAL STEP LENGTH
    ZGN=0.0_JPRB
    CALL SCAAS(IDUM,CVA_STRUCT%YVAZG,YL_ZD,ZGN)
    ZG2=0.0_JPRB
    CALL SCAAS(IDUM,YLVAZG2,YL_ZD,ZG2)
    ZSTEP=ZGN*ZTRIAL/(ZGN-ZG2)
    WRITE(UNIT=NULOUT,FMT='('' STEP SIZE :'',E14.7)') ZSTEP
!           EVALUATION OF THE COST AND GRADIENT AT NEW POINT
    YLVAZX2%DATA = CVA_STRUCT%YVAZX%DATA + ZSTEP * YL_ZD%DATA
    INDIC=4
    ZCOST2=0.0_JPRB
    CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,INDIC,IDUM,YLVAZX2,ZCOST2,YLVAZG2,0,YDJOT,YDVARBC)
    ZGN=0.0_JPRB
    CALL SCAAS(IDUM,YLVAZG2,YLVAZG2,ZGN)
    WRITE(UNIT=NULOUT&
     & ,FMT='('' AT NEW POINT  GRADIENT NORM SQUARED :''&
     & ,E14.7,''COST FUNCTION : '',E14.7)')&
     & ZGN,ZCOST2  
  ENDIF
ENDIF

CALL DEALLOCATE_CTLVEC(YLVAZX2)
CALL DEALLOCATE_CTLVEC(YLVAZG2)
CALL DEALLOCATE_CTLVEC(YL_ZD)
!      ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CGR1',1,ZHOOK_HANDLE)
END SUBROUTINE CGR1
