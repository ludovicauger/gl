SUBROUTINE CVA1

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG
USE YOMVAR   , ONLY :    LAVCGL
USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,LOBS     ,&
 & LOBSREF    
USE YOMCT0B  , ONLY : LECMWF
USE YOMCT1   , ONLY : N1POS    ,LRFILAF
USE YOMLUN   , ONLY : NULOUT
USE YOMECTAB , ONLY : NTSLOTNO
USE YOEPHY   , ONLY : LEPHYS   ,LECOND   ,LECUMF   ,&
 & LEDCLD   ,LEEVAP   ,LEGWDG   ,LEOZOC   ,LEQNGT   ,&
 & LERADI   ,LERADS   ,LESICE   ,&
 & LESURF   ,LEVDIF   ,LAGPHY  
USE YOPHLC   , ONLY : LSPHLC   ,LVDFLC   ,LSDRLC   ,LZMCON   ,LKEXP
USE YOPHNC   , ONLY : LETRAJP  ,LERADSW2
USE YOMVRTL  , ONLY : L131TL   ,LDRYTL
USE YOMPHY   , ONLY : LMPHYS   ,LNEIGE   ,LCVRA    ,LGWD     ,&
 & LHMTO    ,LNEBCO   ,LNEBT    ,LRAY     ,LSFHYD   ,&
 & LSTRA    ,LTHERMO  ,LVDIF    ,LNEBN    ,LCVPP  
USE YOMPHY0  , ONLY : USURIC   ,ECMNP    ,ALMAV    ,BEDIFV   ,UHDIFV
USE YOMPHY2  , ONLY : XMULAF
USE YOMSIMPHL, ONLY : LSIMPH   ,LTRAJPS
USE YOMDYN   , ONLY : LFREIN   ,LFREINF  ,LCHDIF
USE TRAJECTORY, ONLY: LTRAJSAVE, LTRAJSAVE_SLAG, LTRAJSAVE_PHYS, LTRAJSAVE_CST
USE YOMCST   , ONLY : RV, RD
USE YOERAD   , ONLY : NSW      ,NTSW
USE YOMSKF   , ONLY : LROKF
USE GFL_SUBS ,ONLY  : DEACT_CLOUD_GFL
#ifdef DOC

!     *CVA1*  - Controls variational assimilation job at level 1.

!     Purpose.
!     --------
!           Controls variational assimilation job at level 1.

!     Interface.
!     ----------
!        *CALL* *CVA1

!     Externals.   SU1YOM - initialize level 1 commons
!     ----------   SUSPEC - initialize initial conditions
!                  CNT2   - control integration of model at level 2
!                  SUOBS  - Initialize obs. processing
!                  CVA2   - Minimization
!                  TEST_VAR        - Test variational subroutines
!                  FORECAST_ERROR  - Forecast error computation
!                  ROKFCOVAR       - Propagate the covariance matrix for the Farrell/Ioannou
!                                    Reduced-Order Kalman Filter.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        MODIFIED BY D. VASILJEVIC : 90-11-13
!        MODIFIED BY F. RABIER AND J.N THEPAUT : 91-01-15 (diagnostics)
!        MODIFIED BY D. VASILJEVIC : 90-11-13
!        MODIFIED BY W. HECKLEY    : 91-02-20
!        MODIFIED BY D. VASILJEVIC : 91-02-18
!        MODIFIED BY D. VASILJEVIC : 91-05-23
!        MODIFIED BY J.N THEPAUT : 91-09-16 (minimisation algorithms)
!        Bill Heckley and Ross Hoffman: 92-03-06  (RXMIN defined in SUVAR)
!        P.Courtier preconditioning (for cy9).
!        P.Courtier LSIMOB cleaning (for cy10).
!        J.N Thepaut : 94-07-12 - intro of TL incremental.
!        Mike Fisher : 95-01-20 - options to minimize using CONGRAD and
!                                 to generate random background vectors
!        L. Isaksen  : 95-06-06 - Reordering of spectral arrays
!        M. Hamrud   : 95-10-01 - Interface block for SUSPEC
!        M. Fisher   : 95-09-20 - Determine convergence using RCVGE
!        F. Bouttier : 96-01-11 - New GRTEST, cleaning, rm VATRA, call SUHESS
!        P.Courtier  : 96-03-05 - Cleaning lsimob=.t.
!        F.Rabier    : 96-10-15 - Move 'read ITBMIN' from getmini to suhess
!        F.Veerse    : 97-06-04 - Call to GETMINI for cold start at DMN
!        M.Janiskova : 97-06-12 - Set-up simplified phys.param.of Meteo-France
!        J.Barkmeijer: 96-12-12 - option to compute SV's using 3D-Var Hessian
!        F.Bouttier  : 97-07-28 - Clean & Protect gradient test against varQC
!        E.Holm      : 97-12-01 - Ozone included
!        M.Hamrud    : 98-01-10 - Minimisation parallelized
!        M.Hamrud    : 98-03-06 - Moved GETMINI+ to SUVAZX
!        F.Veerse    : 97-11-13 - LFREIN=.T. for DMN eulerian reference traj.
!        M.Janiskova : 97-11-14 - changed set-up of MF low res. physics
!        L.Dragulanescu:97-11-04- 3DVAR ALADIN
!        R. El Khatib: 98-04-02 - Cleanup 3DVAR ALADIN
!        J.N. Thepaut: 98-09-02 - tidy up LFREIN
!        M. Torki    : 99-02-20 - option to minimize using N1CG1 (precond. CG)
!        M. Torki    : 99-04-16 - introduction of Multi-incremental
!        A. Horanyi  : 99-07-08 - call SUCOS before calling CNT2
!        P.Moll      : 99-08-03 - previous call of SUCOS if MF  
!        Y.Tremolet  : 00-06-16 - Split into CVA1, CVA2 and FORECAST_ERROR.
!        C. Temperton: 00-11-06 - bugfix for ozone advection.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     Note : the call to bgvecs has been moved to su0yomb
!     ------------------------------------------------------------------

!        1.    Initialize level 1 commons.
!              ---------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cnt2.intfb.h"
#include "cva2.intfb.h"
#include "forecast_error.intfb.h"
#include "rokfcovar.intfb.h"
#include "su1yom.intfb.h"
#include "suaersn.intfb.h"
#include "suclopn.intfb.h"
#include "sucos.intfb.h"
#include "suobs.intfb.h"
#include "suslb.intfb.h"
#include "suswn.intfb.h"
IF (LHOOK) CALL DR_HOOK('CVA1',0,ZHOOK_HANDLE)
CALL GSTATS(20,0)

CALL GSTATS(1847,0)
!     ------------------------------------------------------------------

!        3.       REAL OBSERVATIONS
!                 -----------------

WRITE(NULOUT,*) '--- Variational job : setup observations ',&
 & '----------------------------------'  

!       Define time slot
IF((NCONF == 131.AND.NSTOP == 0))    THEN
  NTSLOTNO=1
ENDIF
CALL GSTATS(1847,1)
!        Initialise observation processing for Jo cost-function
IF (LOBS) CALL SUOBS
!     ------------------------------------------------------------------

WRITE(NULOUT,*) '--- Variational job : setup initial fields ',&
 & '----------------------------'  

CALL SU1YOM     ! Calls SUVAZX

!     ------------------------------------------------------------------

!        4.       TRAJECTORY FOR LINEARIZATION
!                 ----------------------------

IF(NCONF == 131) THEN
  WRITE(NULOUT,*) '--- Variational job : setup linearization ',&
   & 'trajectory -----------------------'  

  IF (LOBS) THEN
    LOBSREF=.TRUE.
  ELSE
    LOBSREF=.FALSE.
  ENDIF
  LRFILAF=.FALSE.
  N1POS=0
  IF(LECMWF) THEN
    LFREIN=.FALSE.
    IF(LFREINF) LCHDIF=.TRUE.
  ELSE
    CALL SUCOS
  ENDIF

  CALL CNT2

  LTRAJSAVE=.false.
  LTRAJSAVE_CST =.false.
  LTRAJSAVE_SLAG=.false.
  LTRAJSAVE_PHYS=.false.

!       switch off brake for adjoint whatever the setup is

  LFREIN=.FALSE.
  N1POS=1
  LOBSREF=.FALSE.
  IF(L131TL) THEN
    IF (LDRYTL) THEN
      WRITE(NULOUT,*) ' *** Using dry R in TL/AD model ***'
      ! This is dirty. Constants should never be modified.
      ! To be cleaned when we understand the problem.../FB
      RV=RD
      !RCPV=RCPD   ! to be tested later
    ENDIF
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

      IF (LETRAJP.AND.LSPHLC) THEN
        WRITE(NULOUT,*)&
         & ' LINEAR PHYSICS ACTIVATED ',&
         & ' ==> SIMPLIFIED VERTICAL DIFFUSION SET TO FALSE '  
      ENDIF

      IF (LETRAJP) THEN
        LEPHYS=.TRUE.
        LAGPHY=.TRUE.
        LSPHLC=.FALSE.
        
        IF (LERADSW2 .AND. NSW > 2) THEN
!       use only 2 spectral intervals for linearized sw
          NSW=2
          CALL SUSWN   (NTSW,NSW)
          CALL SUCLOPN (NTSW,NSW,NFLEVG)
          CALL SUAERSN (NTSW,NSW)
        ENDIF
      ENDIF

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
      LNEBT=.FALSE.
      LNEBCO=.FALSE.
      LNEBN=.FALSE.
      LNEIGE=.FALSE.
      LHMTO=.FALSE.

      IF (LTRAJPS) THEN
        LSIMPH=.TRUE.
        LNEIGE=.TRUE.
        LSPHLC=.FALSE.
        ECMNP=7000._JPRB
        USURIC=0.0_JPRB
        XMULAF=0.0_JPRB
        ALMAV=75.
        BEDIFV=0.4
        UHDIFV=4.E-04
      ELSE
        LSPHLC=.TRUE.
        LVDFLC=.TRUE.
        LSDRLC=.TRUE.
        LZMCON=.TRUE.
        LKEXP =.TRUE.
      ENDIF
    ENDIF

  ENDIF
  IF(LECMWF)THEN
    ! TL and AD models do not support cloud fields. yet.
    CALL DEACT_CLOUD_GFL
    ! SUSLB need to be called again to make things consistent
    CALL SUSLB
  ENDIF
ENDIF
!     ------------------------------------------------------------------

!      5.  Do the job
!          ----------

IF (LAVCGL) THEN
  CALL FORECAST_ERROR
ELSEIF (LROKF) THEN
  CALL ROKFCOVAR
ELSE
  CALL CVA2
ENDIF

!     ------------------------------------------------------------------

WRITE(NULOUT,*) '--- End of variational job.-------------------'
CALL GSTATS(20,1)

IF (LHOOK) CALL DR_HOOK('CVA1',1,ZHOOK_HANDLE)
END SUBROUTINE CVA1
