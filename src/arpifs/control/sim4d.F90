SUBROUTINE SIM4D(KINDIC,KDPROB,YDVAZX,PZF,YDVAZG,KITER)

!**** *SIM4D*  - Controls 4-D variational job at level 2.

!     Purpose.
!     --------
!           Simulator (in minimization language). Compute the cost-function
!        and its gradient by calling the model and its adjoint.

!     Interface.
!     ----------
!        *CALL* *SIM4D(...)

!        Explicit arguments :
!        --------------------
!        KINDIC : not used (for interface with M1QN3)
!        KDPROB : not used (for interface with M1QN3)
!        YDVAZX  : STATE VARIABLE
!        PZF    : COST FUNCTION
!        YDVAZG  : GRADIENT
!        KITER  : index of iteration given by the caller

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        SU2YOM, SUSPE0, CAINAD, SUSPEC, CAIN, CNT3, CNT3AD,
!       EVALJG, EVCOST, SUALLDFI, DEALLDFI, EVJCDFI

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!      Y.Tremolet    02-08-07 : Use control_vectors.
!      P. Smolikova 02-09-30 : interface to SUSPEC for d4 in NH
!      C. Fischer   03-09-30 : add zjblam to Jb and remove call to suellt
!      D. Dee        03-11-25 : introduced AFJPCOST for parameter estimation
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      P.Burton :  29-09-04 LVARBC cleanup
!      M.Hamrud      01-Dec-2005 Generalized IO scheme
!      F. Vana, R. Brozkova 13-Jan-2009 : switching off M-F physics before
!                                         variational computation
!      M. Fisher 15-Feb-2013 : Introduce SCALP_STRUCT and CVA_STRUCT
!     ----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF, NSTOP, LGUESS, NPROC, LECMWF, LELAM
USE YOMCT1   , ONLY : N1SDI
USE YOMSLREP , ONLY : LSLADREP
USE YOMCT3   , ONLY : NSTEP
USE YOMCOSJB , ONLY : FJBCOST, LJBZERO, LJPZERO, LJTZERO, LJLZERO
USE YOMCOSJO , ONLY : LADJOBS
USE YOMCVA   , ONLY : SCALP_STRUCT, CVA_STRUCT, CVA_DATA
USE YOMVAR   , ONLY : NSIMU, NSIM4D, NDIAG, NFRREF, NFRANA, NFRGRA, &
 & NSIM4DL, NITER4D, LTWGRA, LSKIPMIN, LMODERR ,&
 & LGRASCAL, LJCDFI, LMPCGL, LAVCGL, LCONGRAD, LTWLCZ, NWQBAR, LQBAR
USE YOMSIMPHL, ONLY : LSIMPH, LTRAJPS
USE YOPHLC   , ONLY : LSPHLC
USE YOMPHY   , ONLY : LMPHYS, LNEIGE, LCVRA, LGWD, LHMTO, LNEBCO, LRAY, LSFHYD, &
 & L3MT, LCVPRO, LCDDPRO, LSTRA, LTHERMO, LVDIF, LNEBN, LCVPP, LPTKE, LCONDWT
USE YOMPHY0  , ONLY : ECMNP, GWDCD, GWDSE
USE YOMPHY2  , ONLY : XMULAF
USE YOMSP    , ONLY : SPA2, SPA3, SPA1
USE YOMVRTL  , ONLY : L131TL, LTLINT
USE YOMLCZ   , ONLY : LFORCE, LFORCEWR, YFORINC
USE YOMJG    , ONLY : JB_STRUCT
USE YOMJA    ,ONLY : FJACOST, LJAZERO, BETA_ENS, BETA_JB
USE YOMJQ    , ONLY : FJQCOST, LJQZERO
USE VARBC_SETUP,ONLY: AFJPCOST
USE YOMMP    , ONLY : NPSP
USE YOMDIMF  , ONLY : NFD2D
USE YOMGFL   , ONLY : GFL
USE YOM_YGFL , ONLY : YGFL, YGFLC, YQ, YO3
USE YOMMODERR, ONLY : NTYPE_MODERR, SPMODERR, GPMODERR, NDIM_MODERR, NPRTMODERR
USE CONTROL_VECTORS
USE GRIDPOINT_FIELDS_MIX, ONLY : ASSIGNMENT(=)

IMPLICIT NONE

INTEGER(KIND=JPIM)                 :: KINDIC ! Argument NOT used
INTEGER(KIND=JPIM)                 :: KDPROB ! Argument NOT used
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZX 
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PZF 
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZG 
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KITER 
!     ------------------------------------------------------------------

!   IANATS/IGRATS : ARRAY CONTAINING ITERATIONS FOR WHICH THE
!   ANALYSIS/GRADIENT WILL BE WRITTEN TO FILE
INTEGER(KIND=JPIM) :: IANATS(0:NSIM4DL/NFRANA),IGRATS(0:NSIM4DL/NFRGRA)
INTEGER(KIND=JPIM) :: IREFTS(0:NSTOP/NFRREF)

TYPE(control_vector) :: YL_ZWORK

LOGICAL :: LLFIRST, LLINOR, llprt

INTEGER(KIND=JPIM) :: ICONF, J, IDUM, jj, JGFL, ISEED, ISEED0


REAL(KIND=JPRB) :: ZPSC, zjbtovs, zjblam, zjbpara, zjbcost, zjqcost, zjbts
REAL(KIND=JPRB) :: zjbca
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "cain.intfb.h"
#include "chavar.intfb.h"
#include "chavarin.intfb.h"
#include "chavarinad.intfb.h"
#include "cnt3.intfb.h"
#include "cnt3ad.intfb.h"
#include "cnt3tl.intfb.h"
#include "evcost.intfb.h"
#include "evjcdfi.intfb.h"
#include "fjvarbc.intfb.h"
#include "lcnortl.intfb.h"
#include "monvar.intfb.h"
#include "precond.intfb.h"
#include "scaas.intfb.h"
#include "stepo.intfb.h"
#include "su2yom.intfb.h"
#include "sualldfi.intfb.h"
#include "suallt.intfb.h"
#include "sbsfgs.intfb.h"
#include "sucos.intfb.h"
#include "dealldfi.intfb.h"
#include "suspec.intfb.h"
#include "suslad3.intfb.h"
#include "deallt.intfb.h"
#include "evjq.intfb.h"
#include "cainin.intfb.h"
#include "sp_trunc.intfb.h"
#include "setran.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SIM4D',0,ZHOOK_HANDLE)
CALL GSTATS(21,0)

IDUM=-999
NITER4D=KITER

IF (NSIM4D<=1.OR.NSIM4D==NSIM4DL) write(nulout,*)'SIM4D: LSUBBG=', &
                                          & JB_STRUCT%JB_DATA%LSUBBG

IF (LSKIPMIN.AND.NSIM4D==NSIM4DL) YDVAZX=0.0_JPRB

!        1.    Initialize
!              -----------

!        1.1   INITIALISE ANALYSIS/GRADIENT WRITE-OUT EVENTS

WRITE(NULOUT,*) '-------Simulator : initializations ---------',&
 & '-------------------------------'  
CALL MONVAR(IREFTS,IANATS,IGRATS)
IF(NSIM4D == 0) THEN
  WRITE(UNIT=NULOUT,FMT='('' AN WRITE-OUT EVENTS, IANATS '')')
  WRITE(UNIT=NULOUT,FMT='(40I2)') (IANATS(J),J=0,NSIMU/NFRANA)
  WRITE(UNIT=NULOUT,FMT='('' GR WRITE OUT EVENTS, IGRATS '')')
  WRITE(UNIT=NULOUT,FMT='(40I2)') (IGRATS(J),J=0,NSIMU/NFRGRA)
ENDIF

CALL SU2YOM
NSTEP=0

!        1.2   RE-INITIALISE COST FUNCTIONS

ICONF=NCONF/100

IF(ICONF == 1.OR.ICONF == 7.OR.ICONF == 8)THEN
  CALL SUCOS
ENDIF

!        1.3   RESET GRADIENT (YDVAZG) TO ZERO.
!*             OR TO GRADIENT OF Jb

CALL GSTATS(49,0)
IF(LGUESS)THEN
  WRITE(NULOUT,*) '-------Simulator : cost-function Jb --------',&
   & '-------------------------------'  

  YDVAZG%data(:) = YDVAZX%data(:)
  IF (JB_STRUCT%JB_DATA%LSUBBG .AND. .NOT.LADJOBS) THEN
    IF (JB_STRUCT%CONFIG%LCTLFG) THEN
      YDVAZG%data(:) = YDVAZG%data(:) + CVA_STRUCT%YVAZ0%data(:)
    ELSEIF (LMODERR) THEN
      YDVAZG%moderr(:) = YDVAZG%moderr(:) + CVA_STRUCT%YVAZ0%moderr(:)
    ENDIF
  ENDIF

  IF (LJBZERO.AND.YDVAZG%linitcv) YDVAZG%initcv%data(:) = 0.0_JPRB
  IF (LJTZERO.AND.YDVAZG%ltovscv) YDVAZG%tovscv(:) = 0.0_JPRB
  IF (LJLZERO.AND.YDVAZG%lam1d  ) YDVAZG%lamcv (:) = 0.0_JPRB
  IF (LJQZERO.OR.(LMODERR.AND.NTYPE_MODERR==1)) THEN
    IF (YDVAZG%nmoderr>0) YDVAZG%moderr(:) = 0.0_JPRB
  ENDIF

  IF(YDVAZG%nalpha>0) THEN
    IF (LJAZERO.AND.YDVAZG%lalpha) YDVAZG%alpha(:)=0.0_JPRB
  ENDIF 

  IF (YDVAZX%npara>0) THEN
    IF (LJPZERO) THEN
      AFJPCOST=0.0_JPRB
      YDVAZG%params(:) = 0.0_JPRB
    ELSE
      CALL FJVARBC(AFJPCOST, YDVAZX%params, YDVAZG%params, YDVAZX%npara)  
    ENDIF
  ENDIF

  CALL CTLVEC_SQNORM(YDVAZG, FJBCOST, FJQCOST, zjbtovs, zjblam, & 
& zjbpara, zjbts, proda=FJACOST)
  WRITE(NULOUT,*) 'debug:sim4d:ctlvec_sqnorm:', FJBCOST, NSIM4D
  WRITE(NULOUT,*) 'debug:sim4d:CTLVEC_SQNORM:FJACOST:',FJACOST, NSIM4D
   IF (LQBAR) CALL SP_TRUNC(YDVAZX,NWQBAR)
   IF (LQBAR) CALL SP_TRUNC(YDVAZG,NWQBAR) 
  CALL CTLVEC_SQNORM(YDVAZG, FJBCOST, FJQCOST, zjbtovs, zjblam, & 
& zjbpara, zjbts, proda=FJACOST)
  WRITE(NULOUT,*) 'debug:sim4d:ctlvec_sqnorm:', FJBCOST


  IF (YDVAZG%nalpha>0) THEN
   FJBCOST=FJBCOST*BETA_JB
   FJACOST=FJACOST*BETA_ENS 
   WRITE(NULOUT,*) 'debug:sim4d:ctlvec_sqnorm:FJB,FJA', &
     & FJBCOST, FJACOST, BETA_JB, BETA_ENS  
  ENDIF
     

  FJBCOST = 0.5_JPRB * (FJBCOST + zjbtovs + zjblam + zjbts)
  FJQCOST = 0.5_JPRB * FJQCOST
  FJACOST=0.5*FJACOST

 WRITE(NULOUT,*) 'debug:sim4d:CTLVEC_SQNORM:FJBCOST:',FJBCOST
 WRITE(NULOUT,*) 'debug:sim4d:CTLVEC_SQNORM:FJACOST:',FJACOST 


ELSE     ! if not(LGUESS) - it happens e.g. for sensitivity computations
  WRITE(NULOUT,*) '-------Simulator : no Jb, gradient set to zero ------',&
   & '-------------------------------'  
  YDVAZG=0.0_JPRB
ENDIF
CALL GSTATS(49,1)

!        1.4   ALLOCATE ADDITIONAL MEMORY FOR TRAJECTORY.

CALL SETRAN (96753,KOUTSEED=ISEED)

IF(NCONF == 801) CALL SUALLT

!     .   1.5  Initialize the digital filter when the Jc is formulated
!     .        in terms of the DFI (memory allocation done in SU2DFI)

IF(L131TL.AND.LJCDFI) THEN
  CALL SUALLDFI(NULOUT)
ENDIF

!     ------------------------------------------------------------------

!        2.  Fill SPA3 by the control variable and come back to physical
!            space.
!        ---------------------------------------------------------------
CALL GSTATS(50,0)
LLINOR=.FALSE.
LLFIRST=.TRUE.
IF(ICONF /= 1) THEN
  CALL SUSPEC(SPA3,SPA2,SPA1,KFILE=1)
  CALL ALLOCATE_CTLVEC(YL_ZWORK)
  CALL CHAVAR(YL_ZWORK)
  CALL CAIN  (YL_ZWORK)
  CALL DEALLOCATE_CTLVEC(YL_ZWORK)
ENDIF

!        2.5   CHANGE FROM CONTROL VARIABLES TO MODEL VARIABLES

WRITE(NULOUT,*) '-------Simulator : convert state from control ',&
 & 'to physical space -----------'  

CALL CHAVARIN (YDVAZX)

!        2.7   CHANGE FROM MODEL VARIABLES to TL MODEL VARIABLES

IF (L131TL) THEN
  WRITE(NULOUT,*) '-------Simulator : change from model to TL ',&
   & ' variables -------------------'  
  IF (JB_STRUCT%JB_DATA%LSUBBG) CALL SBSFGS
ENDIF

IF (NSIM4D==0) CALL FLUSH(NULOUT)

IF (LSKIPMIN.AND.NSIM4D==NSIM4DL) THEN
  IF (NPSP==1) SPA2(:,1:NFD2D)=0.0_JPRB
  SPA3(:,:,:)=0.0_JPRB
  IF (YQ%LGP)  GFL(:,:,YQ%MP ,:)=0.0_JPRB
  IF (YO3%LGP) GFL(:,:,YO3%MP,:)=0.0_JPRB
  IF (LMODERR) THEN
    DO jj=1,NDIM_MODERR
      SPMODERR(jj)=0.0_JPRB
      GPMODERR(jj)=0.0_JPRB
    ENDDO
  ENDIF
ENDIF

CALL GSTATS(50,2)

!     ------------------------------------------------------------------

!        3.    DIRECT INTEGRATION.
!              -------------------

WRITE(NULOUT,*) '-------Simulator : call direct and adjoint ',&
 & ' model -----------------------'  
IF (L131TL) THEN
  LTLINT=.TRUE.
  IF(L131TL) THEN
    IF (LFORCE) THEN
      IF (NSIM4D==NSIM4DL) THEN
        LTWLCZ=.TRUE.
        CALL CAININ (YFORINC)
        CALL STEPO('A00000000')
        LTWLCZ=.FALSE.
      ENDIF
      CALL ALLOCATE_CTLVEC(YL_ZWORK)
      LFORCEWR=.TRUE.
      CALL LCNORTL
      LFORCEWR=.FALSE.
      IF (.NOT.LELAM) THEN
        YL_ZWORK=0.0_JPRB
        CALL CAIN(YL_ZWORK)
      ELSE
        IF (NPSP==1) SPA2(:,1:NFD2D)=0.0_JPRB
        SPA3(:,:,:)=0.0_JPRB
        IF (YQ%LGP)  GFL(:,:,YQ%MP ,:)=0.0_JPRB 
      ENDIF
      CALL DEALLOCATE_CTLVEC(YL_ZWORK)
    ENDIF
    CALL CNT3TL
  ENDIF
  LTLINT=.FALSE.
ELSE
  !! k.y: no ABOR1 should be put there! (used at METEO-FRANCE)
  !! CALL ABOR1('SIM4D: CALL CNT3: Is that ever used?')
  CALL CNT3
ENDIF
IF (NSIM4D==0) CALL FLUSH(NULOUT)

!     Computation of Jc when the DFI is used

IF(L131TL.AND.LJCDFI) THEN
  llprt=(NSIM4D==NSIM4DL)
  CALL EVJCDFI(NULOUT,llprt)
ENDIF

! Grad Jq can only be computed after TL has run if NTYPE_MODERR==1
IF ((LMODERR.AND.NTYPE_MODERR==1).AND..NOT.LJQZERO) THEN
  CALL EVJQ
ENDIF

!     ------------------------------------------------------------------

!        4.    ADJOINT INTEGRATION.
!              --------------------

! First switching off the MF non-linear physics
!  (to be able to run simplified physics, if asked)
IF(ICONF == 8.AND.(.NOT.LECMWF))THEN
  LMPHYS=.FALSE.
  LCVPP=.FALSE.
  LTHERMO=.FALSE.
  LVDIF=.FALSE.
  LRAY=.FALSE.
  LGWD=.FALSE.
  LCVRA=.FALSE.
  LSTRA=.FALSE.
  L3MT=.FALSE.
  LCVPRO=.FALSE.
  LCDDPRO=.FALSE.
  LPTKE=.FALSE.
  LCONDWT=.FALSE.
  LSFHYD=.FALSE.
  LNEBCO=.FALSE.
  LNEBN=.FALSE.
  LNEIGE=.FALSE.
  LHMTO=.FALSE.
  DO JGFL=1,YGFL%NUMFLDS
    YGFLC(JGFL)%LADV=.FALSE.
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

CALL CNT3AD
IF (LSLADREP.AND.NSIM4D==0.AND.NPROC>1)THEN
  WRITE(NULOUT,'("SIM4D: CALLING SUSLAD3")')
  CALL SUSLAD3
ENDIF
IF (NSIM4D==0) CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------

!        5.    COME BACK TO CONTROL VARIABLE SPACE AND FILL THE GRADIENT.
!              -----------------------------------------------------------

!        5.2   COME BACK TO CONTROL VARIABLE SPACE

CALL GSTATS(50,30)
IF (YDVAZG%nalpha>0) THEN
 YDVAZG%alpha(:)=YDVAZG%alpha(:)*BETA_ENS
 IF (YDVAZG%linitcv) THEN
  YDVAZG%initcv%data(:)=YDVAZG%initcv%data(:)*BETA_JB
 ENDIF
ENDIF
CALL CHAVARINAD (YDVAZG)
WRITE(*,*) 'debug:sim4d:gradient after adjoint', LQBAR
IF (LQBAR) CALL SP_TRUNC(YDVAZG,NWQBAR)
CALL GSTATS(50,1)

!     ------------------------------------------------------------------

!*       6.    SUM UP COST FUNCTION, RELEASE SPACE FOR TRAJECTORY.
!              ---------------------------------------------------

IF(NCONF == 801) CALL DEALLT

CALL GSTATS(48,0)
CALL EVCOST(PZF)
CALL SCAAS(IDUM,YDVAZG,YDVAZG,ZPSC)
ZPSC=SQRT(ZPSC)
CALL GSTATS(48,1)
IF (.NOT.(LCONGRAD.OR.LAVCGL) .OR. NITER4D <= 5 .OR. NSIM4D==NSIM4DL) THEN
  WRITE(NULOUT,'('' GREPGRAD - LSIMPLE,ITER,SIM,GRAD,J   '',&
   & 2(1X,I3),2(1X,E22.16))')&
   & NITER4D,NSIM4D,ZPSC,PZF  
ENDIF

IF(NITER4D <= 5 .OR. NSIM4D==NSIM4DL) THEN

  WRITE(NULOUT,'('' GREPGRAD_hex - ITER,SIM,GRAD,J   '',&
   & 2(1X,I3),2(1X,Z17))')&
   & NITER4D,NSIM4D,ZPSC,PZF  
ENDIF

!     .   6.1  Deallocate memory used by the DFI

IF(L131TL.AND.LJCDFI) THEN
  CALL DEALLDFI(NULOUT)
ENDIF

!     ------------------------------------------------------------------

!        7.    DIAGNOSTIC WRITE OUT OF GRADIENT
!              --------------------------------

IF(ICONF == 1) THEN
  IF(IGRATS(NSIM4D/NFRGRA) == 1.AND.MOD(NSIM4D,NFRGRA) == 0 &
     & .OR. NSIM4D == NSIM4DL) THEN  

    IF (LGRASCAL) THEN
!           WRITE GRADIENT WITH RESPECT TO SCALP INNER-PRODUCT
      CALL CAIN(YDVAZG)
      LTWGRA=.TRUE.

      CALL STEPO('A00000000')
      LTWGRA=.FALSE.
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!        8.    WRITE ANALYSIS
!              --------------

!        8.2   INCREASE SIMULATION COUNTER

IF((ICONF == 1.OR.ICONF == 8).AND.NDIAG /= 0.AND.NSIM4D /= NSIM4DL) THEN
  NSIM4D=NSIM4D+1
ENDIF
IF (NSIM4D<=2) THEN
  CALL FLUSH(NULOUT)
ELSE
  N1SDI=0
ENDIF

!        8.5   CONVERT GRADIENT FROM SCAAS TO PROSCA INNER PRODUCT
!              ---------------------------------------------------
!            (Note: CONGRAD preconditions using an explicit change
!             of variable, so don't do anything here if LAVCGL==.true.)

IF (LMPCGL .AND. .NOT.(LAVCGL .OR. LCONGRAD)) THEN
  YDVAZG%data = YDVAZG%data * SCALP_STRUCT%YSCALPSQRT%data
  CALL PRECOND(YDVAZG,-1)
  YDVAZG%data = YDVAZG%data * SCALP_STRUCT%YRSCALPSQRT%data
ENDIF

IF (NPRTMODERR>=2.AND.(NSIM4D<=2.OR.NSIM4D==NSIM4DL)) THEN
  CALL CTLVEC_SQNORM(YDVAZG, zjbcost, zjqcost, zjbtovs, zjblam, &
& zjbpara, zjbts, proda=zjbca)
  WRITE(NULOUT,*)'SIM4D NORM GRAD IC, MODERR, ALPHA=',&
& SQRT(zjbcost),SQRT(zjqcost),SQRT(zjbca)
ENDIF
!     ------------------------------------------------------------------

CALL GSTATS(21,1)
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SIM4D',1,ZHOOK_HANDLE)
END SUBROUTINE SIM4D
