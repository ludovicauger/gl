SUBROUTINE SUVAR(KULOUT)

!**** *SUVAR*   - Routine to initialize variational flags common

!     Purpose.
!     --------
!           Initialize variational control common
!**   Interface.
!     ----------
!        *CALL* *SUVAR(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMVAR

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Authors.
!     -------
!        Philippe Courtier  and Jean-Noel Thepaut *DMN/ECMWF*

!     Modifications.
!     --------------
!        Original : 90-12-01
!        modified by F.Rabier and J.N Thepaut : 91-01-15
!        J.N Thepaut : 91-02-15  (JC management)
!        J.N Thepaut : 91-08-22  (diagnostics 4D var with real obs.)
!        Bill Heckley: 91-06-06  (Jg management)
!        Bill Heckley and Ross Hoffman: 92-03-06  (RXMIN defined in SUVAR)
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified by J.N. Thepaut : 93-06-10 Lanczos parameters.
!        Modified by F. Rabier : 95-01-25 Option LSTEP for sensitivity.
!        Modified by Mike Fisher  : 95-01-20 CGL parameters
!        Modified by Mike Fisher  : 95-09-20 setup for RCVGE
!        Modified by F. Bouttier  : 96-01-12 replace .not.LOBSDIF by LOBSTL
!        Modified by Mike Fisher  : 95-09-20 setup for RCVGE
!        Modified by J.N. Thepaut : 95-01-10 Full-Pos parameters in variational.
!        Modified by P. Gauthier  : 99-01-12 Parameters LJCDFI,LUSEJCDFI
!                                            and LUSEJCNMI added
!        Modified by E. Andersson : 98-06-18 Bg errors for radiances
!        Modified by E. Andersson : 98-08-05 TOVS control variable
!        Modified by M. Torki     : 99-02-20 N1CG1 (precond. CG) parameters
!        Modified by Y. Tremolet  : 00-03-20 Added call to SUEDFI and
!                                            default switches for Jc-DFI.
!     -------------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULNAM
USE YOMVAR   , ONLY : JPNRFT   ,NREFTS   ,NANATS   ,NGRATS   ,&
            &NCANTS   ,CFNSIGB  ,CFNSIGA  ,CFNSIGF  ,CFNPCV   ,&
            &NITER    ,NSIMU    ,NINFRA   ,&
            &NMIMP    ,NSIM4D   ,NDIAG    ,&
            &NFRREF   ,NFRANA   ,NFRCAN   ,NFRGRA   ,NSIM4DL  ,&
            &NUPTRA   ,NPCVECS  ,NBGVECS  ,&
            &NFGFCLEN ,RDX      ,ALPHAG   ,RXMIN    ,EVBCGL   ,&
            &RCVGE    ,R_NORM_REDUCTION_ABORT_LEVEL ,&
            &LTEST    ,LTRREF   ,LZOWA    ,L_TESTVAR,&
            &LJC      ,LJCNMI   ,LJCNMTL  ,&
            &LTWANA   ,LTWGRA   ,LAVCGL   ,&
            &LMPCGL   ,LTWINC   ,&
            &LGRASCAL ,LWRIBVEC ,LWRIEVEC ,LWRISIGB ,LWRISIGA ,&
            &LWRISIGF ,&
            &L_CHECK_CONVERGENCE,NBGTRUNC ,LBGTRUNC ,&
            &LEKF     ,LTOVSCV  ,LBGOBS   ,LBGM     ,LGCV     ,&
            &LGCVJO   ,NITERGCV ,NITADJAE ,LADJUSTAE,LWREINI  ,&
            &LJCDFI  , LUSEJCDFI,LUSEJCNMI,ZEPSNEG  ,&
            &LTNBFGS  ,LN1CG1   ,LMULTINC ,N1IMP    ,NSELECT  ,&
            &NPRECO   ,NBFGSB   ,L3DFGAT
USE YOMSENS  , ONLY : LGRVOL   ,NPSCAL   ,NGNMI    ,NJROPT   ,&
            &RPLON    ,RPLAT   ,&
            &LMINI
USE YOMVRTL  , ONLY : L131TL   ,L801TL   ,LTLINT   ,LOBSTL   ,LDRYTL,&
            &LINCV,LINCVDBG,NUPINCV,RINCVLIM,RINCVSLOP
USE YOMVFP   , ONLY : LREFFP   ,LSPINT
USE YOMCT0   , ONLY : NCONF    ,LOBSC1   ,NSTOP
USE YOMCT0B  , ONLY : LECMWF
USE YOMTNEWT , ONLY : LTNEWT   ,LSIMPLE  ,LIDMODEL ,NITERIN  ,GREDTN  ,&
            &MEMTN   ,MEMTNIN


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KULOUT



!     LOCAL INTEGER SCALARS
INTEGER_M :: J

!     LOCAL REAL SCALARS
REAL_B :: Z

#include "namvar.h"
#include "namvrtl.h"
#include "namsens.h"
#include "namvfp.h"
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------

!        1.1 Set implicit default values

LTEST =.FALSE.
L_TESTVAR =.FALSE.
L_CHECK_CONVERGENCE = .TRUE.
R_NORM_REDUCTION_ABORT_LEVEL = 0.01_JPRB
LEKF=.FALSE.
IF (NCONF/100 == 0) THEN
  LJC   =.FALSE.
ELSE
  LJC   =.TRUE.
ENDIF
LJCNMI    = .FALSE.
LJCNMTL   = .TRUE.
LUSEJCNMI = .TRUE.

LJCDFI    = .FALSE.
LUSEJCDFI = .FALSE.

LTRREF=.FALSE.
LAVCGL=.FALSE.
LMPCGL=.FALSE.
LWRIBVEC=.FALSE.
LWRIEVEC=.FALSE.
LWRISIGB=.FALSE.
LWRISIGA=.FALSE.
LWRISIGF=.FALSE.
LZOWA=.TRUE.
LWREINI=.FALSE.
LTWANA=.FALSE.
LTWGRA=.FALSE.
LTWINC=.FALSE.
LMINI=.FALSE.
NITER =50
NSIMU =60
NINFRA=10
NPCVECS = 10
EVBCGL = 1e-1_JPRB
!  NINFRA WILL BE CHANGED IN SUIOMI ACCORDING TO LWARM
RCVGE=1.E-2_JPRB
NFGFCLEN=6
NMIMP=4
NSIM4D=0
NSIM4DL=999
NDIAG=1
RDX=1.E-11_JPRB
ALPHAG=1.E+6_JPRB
RXMIN = SQRT(EPSILON(Z))
NFRREF=1
DO J=0,JPNRFT
  NREFTS(J)=0
ENDDO
NFRANA=10
DO J=0,JPNRFT
  NANATS(J)=0
ENDDO
NFRGRA=1000
DO J=0,JPNRFT
  NGRATS(J)=0
ENDDO
NFRCAN=6
DO J=0,JPNRFT
  NCANTS(J)=0
ENDDO
LGRASCAL=.FALSE.
NUPTRA=99999
IF(NCONF == 131) THEN
  NBGVECS=50
  LBGTRUNC=.TRUE.
  NBGTRUNC=1000
  LBGOBS=.TRUE.
  LBGM=.FALSE.
ELSE
  NBGVECS=0
  LBGTRUNC=.FALSE.
  NBGTRUNC=1000
  LBGOBS=.FALSE.
  LBGM=.FALSE.
ENDIF
LTOVSCV=LOBSC1 .OR. NCONF/100 == 1
LGCV  =.FALSE.
LGCVJO=.FALSE.
NITERGCV=40
LADJUSTAE=.FALSE.
NITADJAE=40
CFNSIGB='sigma_b'
CFNSIGA='sigma_a'
CFNSIGF='sigma_f'
CFNPCV ='precon'
! Variables related to NAMSENS
NPSCAL=1
NGNMI=0
RPLON=0._JPRB
RPLAT=45._JPRB

! Variables of YOMVRTL/NAMVRTL
L131TL=.FALSE.
L801TL=.FALSE.
LOBSTL=.FALSE.
LTLINT=.FALSE.
LDRYTL=.FALSE.
LINCV=.FALSE.
LINCVDBG=.FALSE.
NUPINCV=1
RINCVLIM=1.
RINCVSLOP=5.

LGRVOL=.FALSE.
NJROPT=1

LSPINT=.FALSE.

LTNEWT =.FALSE.
LSIMPLE=.FALSE.
LIDMODEL=.FALSE.
L3DFGAT=.FALSE.
NITERIN=3
MEMTN=50
MEMTNIN=50
GREDTN=0.1_JPRB

!     1.2 Modify default values according to LECMWF

IF (LECMWF) THEN
  NGRATS(0)=1
  NGRATS(1)=1
  IF (NCONF/100 == 0) THEN
    LREFFP=.TRUE.
  ENDIF
  IF (NCONF==131 .AND. NSTOP>1) THEN
    LJCDFI    = .TRUE.
    LUSEJCDFI = .TRUE.
    LJC       = .FALSE.
    LJCNMI    = .FALSE.
    LJCNMTL   = .FALSE.
    LUSEJCNMI = .FALSE.
    ALPHAG=10.
  ENDIF
ENDIF

LTNBFGS=.FALSE.
LN1CG1=.FALSE.
N1IMP=5
ZEPSNEG=1.E-8_JPRB
NPRECO=0
NBFGSB=2
NSELECT=1
LMULTINC=.FALSE.
!      ----------------------------------------------------------------

!*       2.    Modifies default values.
!              ------------------------

CALL POSNAM(NULNAM,'NAMVAR')
READ(NULNAM,NAMVAR)

CALL POSNAM(NULNAM,'NAMVRTL')
READ(NULNAM,NAMVRTL)

CALL POSNAM(NULNAM,'NAMSENS')
READ(NULNAM,NAMSENS)

CALL POSNAM(NULNAM,'NAMVFP')
READ(NULNAM,NAMVFP)

IF(.NOT.LJCNMI.AND..NOT.LJCNMTL) THEN
  LJC=.FALSE.
ENDIF

!*       2.1   Make sure AN diagnostics switches don't interfere
!*             with other configurations.
IF (NCONF/100 /= 1) THEN
  NFRANA=1
  DO J=0,JPNRFT
    NANATS(J)=0
  ENDDO
  NFRGRA=1
  DO J=0,JPNRFT
    NGRATS(J)=0
  ENDDO
ENDIF

!*       2.2   Sensitivity configurations 8xx
IF (NCONF/100 == 8) THEN
  NFRGRA=1
  NGRATS(0)=0
ENDIF

!*       2.3   Check & Alter obviously wrong namelist variables

!     check: OBSTL requires L131TL
IF (.NOT.L131TL) LOBSTL=.FALSE.

!*    check: LAVCGL requires config 131
IF (NCONF /= 131) LAVCGL = .FALSE.

!*    check: NUPTRA must be specified in the namelist for security
IF ( (LOBSC1.OR.(NCONF==131)) .AND. (NUPTRA==99999) )&
  &CALL ABOR1('NUPTRA must be specified in NAMVAR (e.g.-1)')

!*    check: LBGOBS and LBGM require randomisation
IF(LBGOBS .AND. NBGVECS == 0)&
  &CALL ABOR1('LBGOBS requires randomisation, but NBGVECS=0')
IF(LBGM .AND. NBGVECS == 0)&
  &CALL ABOR1('LBGM requires randomisation, but NBGVECS=0')

IF (LJCDFI .AND. (NCONF==131)) CALL SUEDFI

!      -----------------------------------------------------------

!*       3.    Print final values.
!              -------------------

WRITE(KULOUT,'('' COMMON YOMVAR '')')
WRITE(KULOUT,'('' LTEST = '',L2 &
    &,'' LTRREF = '',L2,'' LZOWA = '',L2 &
    &,'' LWREINI = '',L2)')&
 &LTEST,LTRREF,LZOWA,LWREINI
WRITE(KULOUT,'('' LJC = '',L2,'' LJCNMI = '',L2 &
     &,'' LJCDFI = '',L2,'' LUSEJCDFI = '',L2,'' LUSEJCNMI = '',L2 &
     &,'' LJCNMTL= '',L2,'' ALPHAG = '',E13.7,/&
     &,'' LGRASCAL = '',L2,'' LAVCGL = '',L2,/&
     &,'' LWRISIGB= '',L2,'' LWRISIGA= '',L2,'' LWRISIGF= '',L2,/&
     &,'' LWRIBVEC= '',L2,'' LWRIEVEC= ''L2,'' LMPCGL= '',L2,/&
    &,'' LTNBFGS= '',L2,'' LN1CG1= '',L2,'' LMULTINC= '',L2)')&
     &LJC,LJCNMI,LJCDFI,LUSEJCDFI,LUSEJCNMI,LJCNMTL,ALPHAG,LGRASCAL,&
     &LAVCGL,LWRISIGB,LWRISIGA,LWRISIGF,LWRIBVEC,LWRIEVEC,LMPCGL,&
     &LTNBFGS,LN1CG1,LMULTINC
WRITE(KULOUT,'('' NITER  = '',I6,'' NSIMU  = '',I6 &
     &,'' NINFRA = '',I6,'' RCVGE  = '',E13.7 &
     &,'' NMIMP  = '',I6 &
     &,'' N1IMP = '',I6,'' NSELECT = '',I6,'' NPRECO = '',I6 &
     &,'' NBFGSB = '',I6,'' ZEPSNEG = '',E13.7 &
     &,'' NSIM4D = '',I6,'' NDIAG = '',I6,'' NSIM4DL = '',I6)')&
 &NITER ,NSIMU ,NINFRA,RCVGE,NMIMP,N1IMP,&
 &NSELECT,NPRECO,NBFGSB,ZEPSNEG,&
 &NSIM4D,NDIAG,NSIM4DL
WRITE(KULOUT,'('' RDX  = '',E13.7,'' RXMIN = '',E13.7)')RDX,RXMIN
WRITE(KULOUT,'('' NFRREF = '',I6,'' NFRANA = '',I6 &
 &,'' NFRGRA = '',I6,'' NFRCAN = '',I6)')&
 &NFRREF,NFRANA,NFRGRA,NFRCAN
WRITE(KULOUT,*)' NREFTS = ',NREFTS(0),(NREFTS(J),J=1,ABS(NREFTS(0)))
WRITE(KULOUT,*)' NANATS = ',NANATS(0),(NANATS(J),J=1,ABS(NANATS(0)))
WRITE(KULOUT,*)' NGRATS = ',NGRATS(0),(NGRATS(J),J=1,ABS(NGRATS(0)))
WRITE(KULOUT,*)' NCANTS = ',NCANTS(0),(NCANTS(J),J=1,ABS(NCANTS(0)))
WRITE(KULOUT,'('' NUPTRA = '',I6,'' NBGVECS= '',I6 &
    &,'' LBGTRUNC= '',L2,'' NBGTRUNC= '',I6 &
    &,'' LBGOBS= '',L2,'' LBGM= '',L2)')&
 &NUPTRA,NBGVECS,LBGTRUNC,NBGTRUNC,LBGOBS,LBGM
WRITE(KULOUT,*) ' LTOVSCV=',LTOVSCV
WRITE(KULOUT,*) ' LEKF=',LEKF
WRITE(KULOUT,*) ' L_CHECK_CONVERGENCE = ',L_CHECK_CONVERGENCE
WRITE(KULOUT,*) ' R_NORM_REDUCTION_ABORT_LEVEL = ',&
                  &R_NORM_REDUCTION_ABORT_LEVEL

WRITE(KULOUT,'('' COMMON YOMSENS'')')
WRITE(KULOUT,'('' LMINI = '',L2 &
    &,'' NPSCAL = '',I6,'' NGNMI = '',I6)')&
 &LMINI,NPSCAL,NGNMI
WRITE(KULOUT,'('' RPLON = '',E9.3,'' RPLAT = '',E9.3)')&
 &RPLON,RPLAT
WRITE(KULOUT,'('' LGRVOL = '',L2,'' NJROPT = '',I6)') LGRVOL,NJROPT

WRITE(KULOUT,'('' COMMON YOMVRTL '')')
WRITE(KULOUT,*) 'L131TL=',L131TL,' L801TL=',L801TL,' LOBSTL=',LOBSTL
WRITE(KULOUT,*) 'LDRYTL=',LDRYTL
WRITE(KULOUT,*) 'LINCV=',LINCV,' LINCVDBG=',LINCVDBG,' NUPINCV=',NUPINCV,&
               &'RINCVLIM=',RINCVLIM,' RINCVSLOP=',RINCVSLOP

WRITE(KULOUT,'('' COMMON YOMVFP '')')
WRITE(KULOUT,'('' LREFFP = '',L2 &
   &,'' LSPINT = '',L2)')&
 &LREFFP,LSPINT

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUVAR
