MODULE YOMVAR


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Switches for variational assimilation
! LTEST    : .T. = TEST OF THE GRADIENT BEFORE THE MINIMIZATION
! L_TESTVAR: .T. = TEST ELEMENTS OF VARIATIONAL ASSIMILATION
! L_CHECK_CONVERGENCE : .T. = ABORT IF THE MINIMIZATION FAILS
! R_NORM_REDUCTION_ABORT_LEVEL: = ABORT IF THE RATIO OF FINAL/INITIAL
!                            GRADIENT NORM SQUARED EXCEEDS THIS FACTOR
! LEKF    : .T. = perform computations for the explicit Kalman filter
! LTOVSCV : .T. = SWITCH FOR TOVS CONTROL VARIABLE
! LJC     : .T. = ADD A JC TERM IN THE COST FUNCTION
! LJCNMI  : .T. = ADD :dG/dt:2 IN THE JC TERM OF THE COST FUNCTION
! LJCDFI  : .T. = compute a digital formulation of a Jc term
! LUSEJCDFI: .T. = a Jc-DFI term is added to the cost function when
! LJCNMTL :  .T. = compute Jc in terms of increments.
! LUSEJCNMI: .T. = a Jc-NMI term is added to the cost function when
! LTRREF  : Controls what is read/write in array SPA5 or SPA7
!          .T.: reference trajectory  ---> SPA7
!          .F.: current trajectory    ---> SPA5
! LZOWA   : .T. = DIAGNOSTIC OF COST FUNCTION BY ZONAL WAVE NUMBER
!           .F. = DIAGNOSTIC OF COST FUNCTION BY TOTAL WAVE NUMBER
! LTWANA  : .T. = WRITE ON FA FILES THE CURRENT ANALYSIS
! LTWGRA  : .T. = WRITE ON FA FILES THE CURRENT GRADIENT
! LTWLCZ  : .T. = WRITE ON FA FILES THE CURRENT SV
! LTWINC  : .T. = WRITE ON FA FILES THE CURRENT INCREMENT
! LTWBGV  : .T. = WRITE ON FA FILES A RANDOM BACKGROUND VECTOR
! LTWCGL  : .T. = WRITE ON FA FILES AN EIGENVECTOR OF THE HESSIAN
! LGRASCAL: .T. = WRITE GRADIENT WITH RESPECT TO SCALP INNER PRODUCT.
! NITER   : MAX NUMBER OF ITERATIONS
! NSIMU   : MAX NUMBER OF SIMULATIONS
! NINFRA  : EXPECTED FRACTION OF THE DIMINUTION OF THE COST FUNCTION
! RCVGE   : CONVERGENCE REACHED WHEN THE NORM OF THE GRADIENT IS
!           REDUCED BY A FACTOR OF RCVGE.
! NMIMP   : CONTROLS THE IMPRESSIONS OF THE OPTIMIZER
! NSIM4D  : COUNTER (number of calls to SIM4D)
! NITER4D : COUNTER (number of iterations of the minimisation)
! NSIM4DL : VALUE OF NSIM4D AT LAST SIMULATION
! NDIAG   : Diagnostic management (switched on only for M1GCX)
! RDX     : starting point for GRTEST (generally 1.E-15)
! RXMIN   : minimum distance in the sup-norm distinguishable by the optimizer
! ALPHAG  : weighting coefficient for the weak constraint term Jc.
! NOANEF  : Number of analysis error fields
! NPCKFANE: Packing factor for analysis error
! NEXPBANE: Number of bits for exponent of analysis error
! NBGVECS : Number of random background vectors to be generated.
! LBGTRUNC: .T. ===> filter the randomization estimate of sigma_b.
! NBGTRUNC: wavenumber above which sigma_b coefficients are zero.
! LBGOBS  : .T. ===> Compute Bg errors for observed quantities.
! LBGM    : .T. ===> Propagate bg-errors using TL model.
! LWREINI : .T. ===> write perturbed initial file for LELAM and not LTEST
! LWRIBVEC: .T. ===> write random background vectors to files
! LWRIEVEC: .T. ===> write eigenvectors of the Hessian to files
! NWRIEVEC: Maximum number of Hessian eigenvectors to write
! LEVECCNTL : .T. ===> write eigenvectors in control space (before CHAVARIN)
! LEVECGRIB : .T. ===> write eigenvectors in GRIB format
! LWRISIGB: .T. ===> write standard deviation of background error
! LWRISIGA: .T. ===> write standard deviation of analysis   error
! LWRISIGF: .T. ===> write standard deviation of forecast   error
! CFNSIGB : file to which standard deviation of background error is written
! CFNSIGA : file to which standard deviation of analysis   error is written
! CFNSIGF : file to which standard deviation of forecast   error is written
! MBGVEC  : COUNTER (number of random vector being constructed).
! NFGFCLEN: Length of first guess forecast (hours)
! LN1CG1  : .T. ===> Minimize using N1CG1
! LTNBFGS : .T. ===> Minimize using TNBFGS (not yet)
! LMULTINC: .T. ===> Use Multi-incremental
! L3DFGAT : .T. ===> Use 3d FGAT (4dVar with TL model=identity in minimization)
! NPRECO  : 0 ===> N1CG1 : unpreconditioned CG
!         : 2 ===> N1CG1 : L_BFGS preconditioning
! NBFGSB  : 0 ===> N1CG1 : don't build any preconditioner
!         : 2 ===> N1CG1 : build a L_BFGS preconditioner
! N1IMP   : Printing level
! NSELECT : Selection of the pairs to build the L_BFGS preconditioner
!         : 0 ===> FIFO strategy (last pairs saved)
!         : 1 ===> Uniform selection (pairs are distributed uniformly through CG run)
!         : 2 ===> Selection by the Rayleigh quotient
! ZEPSNEG : N1CG1 : control the positivity of the Hessian during the minimization

!========= SIMULATED OBSERVATION EVENTS MANAGEMENT==================

! NFRREF  : frequency of reference observation events
! NREFTS  : array containing observation events steps
!     EXPLANATION :
!     1) IF NREFTS(0)=0 ACTION IF MOD(JSTEP,NFRREF)=0
!     2) IF NREFTS(0)>0 NREFTS(0) SIGNIFICANT NUMBERS IN
! NREFTS ARE THEN CONSIDERED AND :
!       ACTION FOR JSTEP=NREFTS(.)*NFRREF

!========= WRITES CURRENT ANALYSIS ON FILES =================

! NFRANA  : frequency of writes, relative to the number of simulations
! NANATS  : array containing write events steps
!     EXPLANATION :
!     1) IF NANATS(0)=0 ACTION IF MOD(JSTEP,NFRANA)=0
!     2) IF NANATS(0)>0 NANATS(0) SIGNIFICANT NUMBERS IN
! NANATS ARE THEN CONSIDERED AND :
!       ACTION FOR NSIM4D=NANATS(.)*NFRANA

!========= WRITES CURRENT GRADIENT ON FILES =================

! NFRGRA  : frequency of writes, relative to the number of simulations
! NGRATS  : array containing write events steps
!     EXPLANATION : As for NFRANA and NANATS above

!========= WRITES MODEL - OP. ANALYSIS ON FILES =================

! NFRCAN  : frequency of writes, relative to the number of time steps
! NCANTS  : array containing write events steps
!     EXPLANATION :
!     1) IF NCANTS(0)=0 ACTION IF MOD(JSTEP,NFRCAN)=0
!     2) IF NCANTS(0)>0 NCANTS(0) SIGNIFICANT NUMBERS IN
! NCANTS ARE THEN CONSIDERED AND :
!       ACTION FOR NSIM4D=NCANTS(.)*NFRCAN
! CARE HAS TO BE TAKEN TO MAKE SURE THAT THE TIME OF COMPARISON MATCHES
! THE TIME WHERE OPERATIONAL ANALYSIS ARE AVAILABLE.


!========= ASSIMILATION WITH THE T.L. MODEL (nconf 131) ==========
! NUPTRA  : number of updates of the trajectory during the minimisation.

!========= Combined conjugate-gradient and Lanczos algorithm =====
! LAVCGL  : .T. ====> use combined conjugate-gradient / Lanczos scheme
! LMPCGL  : .T. ====> precondition conjugate-gradient minimization
! R_MAX_CNUM_PC : Maximum allowed condition number for the preconditioner
! CFNPCV  : filename prefix for files containing preconditioner vectors
! NPCVECS : number of vectors which make up the preconditioner
! EVBCGL  : max relative error in eigenvalues of written-out vectors
! MCGLVEC : COUNTER identifies the vector being written
! LGCV    : .T. => Calculate the Generalized Cross Validation function
! NITERGCV: Number of iterations for trace calculation
! LGCVJO  : (Internal) calculate Jo gradient for random departues.
! GCVJO   : (Internal) Jo at analysis point
! LADJUSTAE: Use ADJUSTAE to adjust the mean analysis error
! NITADJAE:  Number of iterations for mean analysis error calculation
! LFDBERR :  .T. => write bg and an error estimates to FDB

INTEGER_M, PARAMETER :: JPNRFT=40
INTEGER_M :: NREFTS(0:JPNRFT)
INTEGER_M :: NANATS(0:JPNRFT)
INTEGER_M :: NGRATS(0:JPNRFT)
INTEGER_M :: NCANTS(0:JPNRFT)
CHARACTER*80 CFNSIGB
CHARACTER*80 CFNSIGA
CHARACTER*80 CFNSIGF
CHARACTER*80 CFNPCV
INTEGER_M :: NITER
INTEGER_M :: NSIMU
INTEGER_M :: NINFRA
INTEGER_M :: NMIMP
INTEGER_M :: NSIM4D
INTEGER_M :: NDIAG
INTEGER_M :: NFRREF
INTEGER_M :: NFRANA
INTEGER_M :: NFRCAN
INTEGER_M :: NFRGRA
INTEGER_M :: NSIM4DL
INTEGER_M :: NUPTRA
INTEGER_M :: NPCVECS
INTEGER_M :: NBGVECS
INTEGER_M :: MCGLVEC
INTEGER_M :: MBGVEC
INTEGER_M :: NOANEF
INTEGER_M :: NPCKFANE
INTEGER_M :: NEXPBANE
INTEGER_M :: NFGFCLEN
INTEGER_M :: NITER4D
INTEGER_M :: NBGTRUNC
INTEGER_M :: NITERGCV
INTEGER_M :: NITADJAE
INTEGER_M :: NWRIEVEC
REAL_B :: RDX
REAL_B :: ALPHAG
REAL_B :: RXMIN
REAL_B :: EVBCGL
REAL_B :: RCVGE
REAL_B :: R_NORM_REDUCTION_ABORT_LEVEL
REAL_B :: GCVJO
REAL_B :: ZEPSNEG
REAL_B :: R_MAX_CNUM_PC
LOGICAL LTEST
LOGICAL L_TESTVAR
LOGICAL LTRREF
LOGICAL LZOWA
LOGICAL LJC
LOGICAL LJCNMI
LOGICAL LJCNMTL
LOGICAL LTWANA
LOGICAL LTWGRA
LOGICAL LTWLCZ
LOGICAL LAVCGL
LOGICAL LMPCGL
LOGICAL LTWINC
LOGICAL LGRASCAL
LOGICAL LTWBGV
LOGICAL LTWCGL
LOGICAL LWRIBVEC
LOGICAL LWRIEVEC
LOGICAL LEVECCNTL
LOGICAL LEVECGRIB
LOGICAL LWRISIGB
LOGICAL LWRISIGA
LOGICAL LWRISIGF
LOGICAL LBGTRUNC
LOGICAL LBGOBS
LOGICAL LBGM
LOGICAL L_CHECK_CONVERGENCE
LOGICAL LEKF
LOGICAL LJCDFI
LOGICAL LUSEJCDFI
LOGICAL LUSEJCNMI
LOGICAL LTOVSCV
LOGICAL LGCV
LOGICAL LGCVJO
LOGICAL LADJUSTAE
LOGICAL LWREINI
LOGICAL LTNBFGS
LOGICAL LN1CG1
LOGICAL LMULTINC
LOGICAL L3DFGAT
LOGICAL LFDBERR
INTEGER_M :: N1IMP
INTEGER_M :: NPRECO
INTEGER_M :: NBFGSB
INTEGER_M :: NSELECT
!     ------------------------------------------------------------------
END MODULE YOMVAR
