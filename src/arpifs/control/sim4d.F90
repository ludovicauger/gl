SUBROUTINE SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,KINDIC,KDPROB,YDVAZX,PZF,YDVAZG,KITER,YDVARBC)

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
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC by argument

!     ----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF, NCNTVAR, LGUESS, LBACKG, LECMWF, LELAM
USE YOMRIP   , ONLY : YRRIP
USE YOMMP0   , ONLY : NPROC
USE YOMCT1   , ONLY : N1SDI
USE YOMCT3   , ONLY : NSTEP
USE YOMCOSJB , ONLY : FJBCOST, LJBZERO, LJPZERO, LJTZERO, LJLZERO
USE YOMCOSJO , ONLY : LADJOBS
USE YOMCVA   , ONLY : SCALP_STRUCT, CVA_STRUCT
USE YOMVAR   , ONLY : NSIMU, NSIM4D, NDIAG, NFRREF, NFRANA, NFRGRA,&
 & NSIM4DL, NITER4D, LTWGRA, LTWINC, LSKIPMIN, LMODERR ,&
 & LGRASCAL, LJCDFI, LMPCGL, LAVCGL, LCONGRAD, LSLADREP, LTWLCZ
USE YOMSIMPHL, ONLY : YRSIMPHL
USE YOPHLC   , ONLY : YRPHLC
USE YOMPHY   , ONLY : YRPHY
USE YOMPHY0  , ONLY : YRPHY0
USE YOMPHY2  , ONLY : YRPHY2
USE YOMSP    , ONLY : SPA3
  USE YOMVRTL  , ONLY : L131TL,  LTLINT
  USE YOMVRTLX , ONLY : L801TL
USE YOMLCZ   , ONLY : LFORCE, LFORCEWR, YFORINC
USE YOMJG    , ONLY : JB_STRUCT
USE YOMJQ    , ONLY : FJQCOST, LJQZERO
USE VARBC_CLASS,ONLY: CLASS_VARBC
USE YOMDIMF  , ONLY : YRDIMF
USE YOM_YGFL , ONLY : YGFL
USE YOMMODERR, ONLY : SPMODERR, GPMODERR, NDIM_MODERR, NPRTMODERR
USE CONTROL_VECTORS
USE GRIDPOINT_FIELDS_MIX, ONLY : ASSIGNMENT(=)
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE YOMSPJB, ONLY : BACKGROUND
USE YOMTRAJ, ONLY : TRAJEC

!     ----------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY),       INTENT(INOUT) :: YDGEOMETRY
TYPE(FIELDS),         INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ),          INTENT(INOUT) :: YDMTRAJ
TYPE(CONTROL_VECTOR), INTENT(INOUT) :: YDVAZX 
REAL(KIND=JPRB),      INTENT(INOUT) :: PZF 
TYPE(CONTROL_VECTOR), INTENT(INOUT) :: YDVAZG 
INTEGER(KIND=JPIM),   INTENT(IN)    :: KITER 
TYPE(CLASS_VARBC),    INTENT(INOUT) :: YDVARBC

INTEGER(KIND=JPIM)                 :: KINDIC ! Argument NOT used
INTEGER(KIND=JPIM)                 :: KDPROB ! Argument NOT used

!     ------------------------------------------------------------------

!   IANATS/IGRATS : ARRAY CONTAINING ITERATIONS FOR WHICH THE
!   ANALYSIS/GRADIENT WILL BE WRITTEN TO FILE
INTEGER(KIND=JPIM) :: IANATS(0:NSIM4DL/NFRANA),IGRATS(0:NSIM4DL/NFRGRA)
INTEGER(KIND=JPIM) :: IREFTS(0:YRRIP%NSTOP/NFRREF)

TYPE(CONTROL_VECTOR) :: YL_ZWORK

LOGICAL :: LLFIRST, LLINOR, LLPRT

INTEGER(KIND=JPIM) :: ICONF, J, IDUM, JJ, JGFL

REAL(KIND=JPRB) :: ZPSC, ZJBTOVS, ZJBLAM, ZJBPARA, ZJBCOST, ZJQCOST, ZJBTS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "cain.intfb.h"
#include "cainin.intfb.h"
#include "chavar.intfb.h"
#include "chavarin.intfb.h"
#include "chavarinad.intfb.h"
#include "cnt3.intfb.h"
#include "cnt3ad.intfb.h"
#include "cnt3tl.intfb.h"
#include "evcost.intfb.h"
#include "evjcdfi.intfb.h"
#include "lcnortl.intfb.h"
#include "monvar.intfb.h"
#include "ppclose.intfb.h"
#include "ppflush.intfb.h"
#include "precond.intfb.h"
#include "scaas.intfb.h"
#include "stepo.intfb.h"
#include "su2yom.intfb.h"
#include "sualldfi.intfb.h"
#include "suallt.intfb.h"
#include "deallt.intfb.h"
#include "sbsfgs.intfb.h"
#include "sucos.intfb.h"
#include "dealldfi.intfb.h"
#include "suspec.intfb.h"
#include "suslad3.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SIM4D',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)

ASSOCIATE(ECMNP=>YRPHY0%ECMNP, GWDCD=>YRPHY0%GWDCD, GWDSE=>YRPHY0%GWDSE, &
 & XMULAF=>YRPHY2%XMULAF, &
 & NFD2D=>YRDIMF%NFD2D, &
 & NPSP=>YDMP%NPSP, &
 & YQ=>YGFL%YQ, YO3=>YGFL%YO3, YCOMP=>YGFL%YCOMP, &
 & GFL=>YDGFL%GFL, &
 & LTRAJPS=>YRSIMPHL%LTRAJPS, LSIMPH=>YRSIMPHL%LSIMPH, &
 & LNEBCO=>YRPHY%LNEBCO, LCDDPRO=>YRPHY%LCDDPRO, LNEBN=>YRPHY%LNEBN, &
 & LMPHYS=>YRPHY%LMPHYS, LVDIF=>YRPHY%LVDIF, LCVPRO=>YRPHY%LCVPRO, &
 & LSTRA=>YRPHY%LSTRA, LRAY=>YRPHY%LRAY, LCVRA=>YRPHY%LCVRA, LPTKE=>YRPHY%LPTKE, &
 & LGWD=>YRPHY%LGWD, LCVPP=>YRPHY%LCVPP, L3MT=>YRPHY%L3MT, &
 & LCONDWT=>YRPHY%LCONDWT, LNEIGE=>YRPHY%LNEIGE, LHMTO=>YRPHY%LHMTO, &
 & LSFHYD=>YRPHY%LSFHYD, LTHERMO=>YRPHY%LTHERMO, &
 & NUMFLDS=>YGFL%NUMFLDS, LSPHLC=>YRPHLC%LSPHLC, &
 & NSTOP=>YRRIP%NSTOP)
CALL GSTATS(21,0)

IDUM=-999
NITER4D=KITER

IF (NSIM4D<=1.OR.NSIM4D==NSIM4DL) WRITE(NULOUT,*)'SIM4D: LSUBBG=',&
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
  CALL SUCOS(YDMP)
ENDIF

!        1.3   RESET GRADIENT (YDVAZG) TO ZERO.
!*             OR TO GRADIENT OF Jb

CALL GSTATS(49,0)
IF(LGUESS)THEN
  WRITE(NULOUT,*) '-------Simulator : cost-function Jb --------',&
   & '-------------------------------'  

  YDVAZG%DATA(:) = YDVAZX%DATA(:)
  IF (JB_STRUCT%JB_DATA%LSUBBG .AND. .NOT.LADJOBS) THEN
    IF (JB_STRUCT%CONFIG%LCTLFG) THEN
      YDVAZG%DATA(:) = YDVAZG%DATA(:) + CVA_STRUCT%YVAZ0%DATA(:)
    ELSEIF (LMODERR) THEN
      YDVAZG%MODERR(:) = YDVAZG%MODERR(:) + CVA_STRUCT%YVAZ0%MODERR(:)
    ENDIF
  ENDIF

  IF (LJBZERO.AND.YDVAZG%LINITCV) YDVAZG%INITCV%DATA(:) = 0.0_JPRB
  IF (LJTZERO.AND.YDVAZG%LTOVSCV) YDVAZG%TOVSCV(:) = 0.0_JPRB
  IF (LJLZERO.AND.YDVAZG%LAM1D  ) YDVAZG%LAMCV (:) = 0.0_JPRB
  IF (LJQZERO.AND.YDVAZG%NMODERR>0) YDVAZG%MODERR(:) = 0.0_JPRB

  IF (YDVAZX%NPARA>0) THEN
    IF (LJPZERO) THEN
      YDVARBC%AFJPCOST=0.0_JPRB
      YDVAZG%PARAMS(:) = 0.0_JPRB
    ELSE
      CALL YDVARBC%COMPUTE_JP(YDVARBC%AFJPCOST, YDVAZX%PARAMS, YDVAZG%PARAMS, YDVAZX%NPARA)
    ENDIF
  ENDIF

  CALL CTLVEC_SQNORM(YDGEOMETRY, YDVAZG, FJBCOST, FJQCOST, ZJBTOVS, ZJBLAM, ZJBPARA, ZJBTS)

  FJBCOST = 0.5_JPRB * (FJBCOST + ZJBTOVS + ZJBLAM + ZJBTS)
  FJQCOST = 0.5_JPRB * FJQCOST

ELSE     ! if not(LGUESS) - it happens e.g. for sensitivity computations
  WRITE(NULOUT,*) '-------Simulator : no Jb, gradient set to zero ------',&
   & '-------------------------------'  
  YDVAZG=0.0_JPRB
ENDIF
CALL GSTATS(49,1)

!        1.4   ALLOCATE ADDITIONAL MEMORY FOR TRAJECTORY.

IF(NCONF == 801.AND..NOT.L131TL.AND..NOT.L801TL) THEN
  CALL SUALLT(YDGEOMETRY,YDMTRAJ,YDFIELDS%YRGMV,YDFIELDS%YRSURF)
ENDIF

!     .   1.5  Initialize the digital filter when the Jc is formulated
!     .        in terms of the DFI (memory allocation done in SU2DFI)

IF(L131TL.AND.LJCDFI) THEN
  CALL SUALLDFI(YDGEOMETRY,NULOUT)
ENDIF

!JJJ No LAVARC in 40r1
! IF(L131TL.AND.LAVARC) THEN
!   CALL SUALLAV(NULOUT)
! ENDIF

!     ------------------------------------------------------------------

!        2.  Fill SPA3 by the control variable and come back to physical
!            space.
!        ---------------------------------------------------------------
CALL GSTATS(50,0)
LLINOR=.FALSE.
LLFIRST=.TRUE.
IF(ICONF /= 1) THEN
  CALL SUSPEC(YDGEOMETRY,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,SPA3,KFILE=1)
  CALL ALLOCATE_CTLVEC(YL_ZWORK)
  CALL CHAVAR(YDGEOMETRY,YDGFL,YDGMV,YDGMV5,YL_ZWORK,BACKGROUND,TRAJEC(0),YDVARBC,JB_STRUCT)
  CALL CAIN(YDGEOMETRY,YDGFL,YL_ZWORK,YDVARBC)
  CALL DEALLOCATE_CTLVEC(YL_ZWORK)
ENDIF

!        2.5   CHANGE FROM CONTROL VARIABLES TO MODEL VARIABLES

WRITE(NULOUT,*) '-------Simulator : convert state from control ',&
 & 'to physical space -----------'  

CALL CHAVARIN(YDGEOMETRY,YDMTRAJ,YDGFL,YDGMV,YDVAZX,BACKGROUND,TRAJEC(0),YDVARBC,JB_STRUCT)

!        2.7   CHANGE FROM MODEL VARIABLES to TL MODEL VARIABLES

IF (L131TL.OR.L801TL) THEN
  WRITE(NULOUT,*) '-------Simulator : change from model to TL ',&
   & ' variables -------------------'  
  IF (JB_STRUCT%JB_DATA%LSUBBG) CALL SBSFGS(YDGEOMETRY,YDGFL,YDGMV,YDGMV5,BACKGROUND)
ENDIF

IF (L801TL) THEN
!back to model variables
  IF(LBACKG) THEN
    CALL ALLOCATE_CTLVEC(YL_ZWORK)
    CALL CAININ(YDGEOMETRY,YDGFL,YL_ZWORK,YDVARBC)
    JB_STRUCT%JB_DATA%LSUBBG=.FALSE.
    NCNTVAR=2
    CALL CHAVARIN(YDGEOMETRY,YDMTRAJ,YDGFL,YDGMV,YL_ZWORK,BACKGROUND,TRAJEC(0),YDVARBC,JB_STRUCT)
    NCNTVAR=1
    JB_STRUCT%JB_DATA%LSUBBG=.TRUE.
    CALL DEALLOCATE_CTLVEC(YL_ZWORK)
  ENDIF

  LTWINC = .TRUE.
  NSTEP = 0
  CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,'A00000000',SPA3,YDVARBC)
  CALL PPFLUSH
  CALL PPCLOSE
  LTWINC = .FALSE.
ENDIF
IF (NSIM4D==0) CALL FLUSH(NULOUT)

IF (LSKIPMIN.AND.NSIM4D==NSIM4DL) THEN
  IF (NPSP==1) SPA3%SP2D(:,1:NFD2D)=0.0_JPRB
  SPA3%SP3D(:,:,:)=0.0_JPRB
  IF (YQ%LGP)  GFL(:,:,YQ%MP ,:)=0.0_JPRB
  IF (YO3%LGP) GFL(:,:,YO3%MP,:)=0.0_JPRB
  IF (LMODERR) THEN
    DO JJ=1,NDIM_MODERR
      SPMODERR(JJ)=0.0_JPRB
      GPMODERR(JJ)=0.0_JPRB
    ENDDO
  ENDIF
ENDIF

CALL GSTATS(50,2)

!     ------------------------------------------------------------------

!        3.    DIRECT INTEGRATION.
!              -------------------

WRITE(NULOUT,*) '-------Simulator : call direct and adjoint ',&
 & ' model -----------------------'  
IF (L131TL.OR.L801TL) THEN
  LTLINT=.TRUE.
  IF(L131TL.OR.L801TL) THEN
    IF (LFORCE) THEN
      IF (NSIM4D==NSIM4DL) THEN
        LTWLCZ=.TRUE.
        WRITE(NULOUT,'("SIM4D: EOIN NOT SURE ABOUT THIS ONE!")')
!EW        CALL CAININ (YFORINC)
        CALL CAININ(YDGEOMETRY,YDGFL,YL_ZWORK,YDVARBC)
!EW        CALL STEPO('A00000000')
        CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,'A00000000', SPA3,YDVARBC)
        LTWLCZ=.FALSE.
      ENDIF
      CALL ALLOCATE_CTLVEC(YL_ZWORK)
      LFORCEWR=.TRUE.
      CALL LCNORTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
      LFORCEWR=.FALSE.
      IF (.NOT.LELAM) THEN
        YL_ZWORK=0.0_JPRB
        CALL CAIN(YDGEOMETRY,YDGFL,YL_ZWORK,YDVARBC)
      ELSE
        IF (NPSP==1) SPA3%SP2D(:,1:NFD2D)=0.0_JPRB
        SPA3%SP3D(:,:,:)=0.0_JPRB
        IF (YQ%LGP)  GFL(:,:,YQ%MP ,:)=0.0_JPRB 
      ENDIF
      CALL DEALLOCATE_CTLVEC(YL_ZWORK)
    ENDIF
    CALL CNT3TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
  ENDIF
  LTLINT=.FALSE.
ELSE
  !! k.y: no ABOR1 should be put there! (used at METEO-FRANCE)
  !! CALL ABOR1('SIM4D: CALL CNT3: Is that ever used?')
  CALL CNT3(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
ENDIF
IF (NSIM4D==0) CALL FLUSH(NULOUT)

!     Computation of Jc when the DFI is used

IF(L131TL.AND.LJCDFI) THEN
  LLPRT=(NSIM4D==NSIM4DL)
  CALL EVJCDFI(YDGEOMETRY,NULOUT,LLPRT)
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

CALL CNT3AD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
IF (LSLADREP.AND.NSIM4D==0.AND.NPROC>1)THEN
  WRITE(NULOUT,'("SIM4D: CALLING SUSLAD3")')
  CALL SUSLAD3(YDGEOMETRY)
ENDIF
IF (NSIM4D==0) CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------

!        5.    COME BACK TO CONTROL VARIABLE SPACE AND FILL THE GRADIENT.
!              -----------------------------------------------------------

!        5.2   COME BACK TO CONTROL VARIABLE SPACE

CALL GSTATS(50,3)
IF (L801TL.AND.LBACKG) THEN
  WRITE(NULOUT,*) 'APPLY SQRT B'
  NCNTVAR=2
  JB_STRUCT%JB_DATA%LSUBBG=.FALSE.
  CALL CHAVARINAD(YDGEOMETRY,YDMTRAJ,YDGFL,YDGMV,YDVAZG,BACKGROUND,TRAJEC(0),YDVARBC,JB_STRUCT)
  JB_STRUCT%JB_DATA%LSUBBG=.TRUE.
  NCNTVAR=1
ELSE
  CALL CHAVARINAD(YDGEOMETRY,YDMTRAJ,YDGFL,YDGMV,YDVAZG,BACKGROUND,TRAJEC(0),YDVARBC,JB_STRUCT)
ENDIF
CALL GSTATS(50,1)

!     ------------------------------------------------------------------

!*       6.    SUM UP COST FUNCTION, RELEASE SPACE FOR TRAJECTORY.
!              ---------------------------------------------------

IF(NCONF == 801.AND..NOT.L131TL.AND..NOT.L801TL) THEN
  CALL DEALLT(YDDIM,YDMTRAJ,YDGMV,YDSURF)
ENDIF

CALL GSTATS(48,0)
CALL EVCOST(YDGEOMETRY,PZF,YDVARBC%AFJPCOST)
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
!JJJ No LAVARC in 40r1
! IF(L131TL.AND.LAVARC) THEN
!   CALL DEALLAV(NULOUT)
! ENDIF
!     ------------------------------------------------------------------

!        7.    DIAGNOSTIC WRITE OUT OF GRADIENT
!              --------------------------------

IF(ICONF == 1) THEN
  IF(IGRATS(NSIM4D/NFRGRA) == 1.AND.MOD(NSIM4D,NFRGRA) == 0&
     & .OR. NSIM4D == NSIM4DL) THEN  

    IF (LGRASCAL) THEN
!           WRITE GRADIENT WITH RESPECT TO SCALP INNER-PRODUCT
      CALL CAIN(YDGEOMETRY,YDGFL,YDVAZG,YDVARBC)
      LTWGRA=.TRUE.

      CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,'A00000000', SPA3,YDVARBC)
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
  YDVAZG%DATA = YDVAZG%DATA * SCALP_STRUCT%YSCALPSQRT%DATA
  CALL PRECOND(YDVAZG,-1)
  YDVAZG%DATA = YDVAZG%DATA * SCALP_STRUCT%YRSCALPSQRT%DATA
ENDIF

IF (NPRTMODERR>=2.AND.(NSIM4D<=2.OR.NSIM4D==NSIM4DL)) THEN
  CALL CTLVEC_SQNORM(YDGEOMETRY, YDVAZG, ZJBCOST, ZJQCOST, ZJBTOVS, ZJBLAM, ZJBPARA, ZJBTS)
  WRITE(NULOUT,*)'SIM4D NORM GRAD IC, MODERR=',SQRT(ZJBCOST),SQRT(ZJQCOST)
ENDIF
!     ------------------------------------------------------------------

CALL GSTATS(21,1)
!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SIM4D',1,ZHOOK_HANDLE)
END SUBROUTINE SIM4D
