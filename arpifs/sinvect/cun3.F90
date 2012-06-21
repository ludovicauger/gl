SUBROUTINE CUN3

#ifdef DOC

!**** *CUN3*  - Level 2 control for unstable mode computation


!     Purpose.
!     --------
!           Compute reference trajectory and call the Jacobi-Davidson solver

!**   Interface.
!     ----------
!        *CALL* *CUN3*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.   SU2YOM - initialize level 2 commons
!     ----------   SUALLT - allocate space for trajectory
!                  CNT3   - controls direct integration
!                  SUPERT - initialize perturbation
!                  CAIN   - canonical injection
!                  CNT3TL - controls tangent linear integration
!                  CAININ - inverse of the Canonical injection
!                  SCAAS  - scalar product
!                  CAININAD - adjoint of inverse Canonical injection
!                  CNT3AD - controls adjoint integration
!                  SULCZ  - Set up the Lanczos variables
!                  NALAN2 - Connection to Jacobi-Davidson algorithm
!                  SIM4D  - gradient of costfunction
!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"

!     Author.
!     -------
!        Jan Barkmeijer :  adapted from CUN2 by Roberto Buizza

!     Modifications.
!     --------------
!        Original       : 96-09-23
!        Mike Fisher    : 97-01-31 write vectors for SKF
!        Mike Fisher    : 97-12-03 spectral SCALP for NLANTYPE=5,6,8,9
!        Mike Fisher    : 97-12-05 call cun3 directly from CNT0
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE PARDIMO  , ONLY : JPNOTP   ,JPXVAR
USE YOMDIM   , ONLY : NFLEV    ,NFLEVG   ,LGPUA    ,LGPL     ,&
            &LGPI     , LGPA   ,NFGPUA
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,&
            &SPO3     ,SPW      ,SPS      ,SPSPD   ,SPSVD    ,&
            &SPSV     ,SPSP     ,SPOR
USE YOMVAR   , ONLY : NSIM4D   ,NDIAG    ,NSIM4DL  ,NUPTRA   ,&
            &RDX      ,LTEST    ,LTRREF
USE YOMCVA   , ONLY : NVADIM   ,NVAFRE   ,VAZX     ,VAZG     ,&
            &SCALP_DV ,SCALP    ,WORK_CVS
USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,LGUESS   ,&
            &LOBS     ,LOBSREF  ,LSIMOB   ,LELAM   ,NHISTS   ,&
            &NFRHIS   ,LOBSC1
USE YOMCT0B  , ONLY : LECMWF
USE YOMCT1   , ONLY : N1POS    ,N1GDI    ,N1SDI    ,LRFILAF  ,N1HIS
USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2   ,NSTP
USE YOMLUN   , ONLY : NULOUT   ,NULUSR4
USE YOMECTAB , ONLY : NTSLOTNO
USE YOEPHY   , ONLY : LEPHYS   ,LEAERO   ,LECOND   ,LECUMF   ,&
            &LEDCLD   ,LEEVAP   ,LEGWDG   ,LEOZOC  ,LEQNGT   ,&
            &LERADC   ,LERADI   ,LERADS   ,LESATU  ,LESICE   ,&
            &LESURF   ,LEVDIF   ,LAGPHY
USE YOPHLC   , ONLY : LSPHLC   ,LVDFLC   ,LSDRLC   ,LZMCON   ,LKEXP
USE YOPHNC   , ONLY : LETRAJP
USE YOMVRTL  , ONLY : L131TL   ,LOBSTL
USE YOMPHY   , ONLY : LMPHYS   ,LNEIGE   ,LCVRA    ,LGWD     ,&
            &LHMTO    ,LNEBCO   ,LNEBT    ,LRAY    ,LSFHYD   ,&
            &LSTRA    ,LTHERMO  ,LVDIF
USE YOMSIMPHL, ONLY : LSIMPH   ,LTRAJPS  ,LSMOOTHA ,&
            &LGWDSP   ,LSTRASP  ,LVDIFSP

USE YEMSP    , ONLY : SPUB     ,SPVB
USE YOMCOSJO , ONLY : LVARQC
USE YOMMP    , ONLY : MYPROC
USE YOMLCZ   , ONLY : NITERL   ,NLANTYPE ,NEIGEVO  ,NINNER   ,&
            &NJDSTOP  ,XKAPA    ,LEVOLC   ,LOCNORM ,NOPMSTOP ,&
            &LJACDAV  ,VAZX0    ,VAZG0
USE YOMGRB   , ONLY : NSEC1
USE YOMJG    , ONLY : LSUBFG
USE YOMCT3   , ONLY : NSTEP
USE YOMSKF   , ONLY : LWRISKF  ,NWRISKF  ,MSKFVEC  ,LTWSKFY  ,LTWSKFZ  ,LSKF&
                    &,SKFROT
USE YOMCAIN  , ONLY : CAIN     ,CAININ   ,CAININAD
USE YOM_DISTRIBUTED_VECTORS
USE SUB_SCAAS


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIM, IEND, IINSV, IOMASTER, IOUSV, &
             &IRET, IRITZREAD, ISTART, ISTOP, IWEIG, J, &
             &JEIG, JLEV, INFGPUA

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFIRST, LLINOR, LLSKF, LLSPOR, &
          & LLEPHYS, LLEVDIF, LLESURF, LLECOND, LLECUMF, LLEEVAP, LLEGWDG, &
          & LLEOZOC, LLEQNGT, LLERADC, LLERADI, LLERADS, LLESICE, LLEAERO, &
          & LLEDCLD, LLESATU, LLAGPHY, LLGPUA , LLGPL  , LLGPI  , LLGPA

!     LOCAL REAL SCALARS
REAL_B :: ZDUMMY, ZF, ZFI, ZGI, ZKAPA, ZPS01, ZPS03, ZRITZ, ZVAZGNO


INTERFACE
#include "suspec.h"
END INTERFACE

REAL_B :: ZSPUB(1:NFLEV), ZSPVB(1:NFLEV)
REAL_B :: ZVEIG(NVADIM), ZVATRA(NVADIM),ZVAZG(NVADIM)
TYPE(DISTRIBUTED_VECTOR) :: ZWEIGHTS
EXTERNAL SIM4D

!     ------------------------------------------------------------------

!*    1. Initializations.
!     -------------------
WRITE(NULOUT,*) 'ROUTINE CUN3'
ISTART=VAZX%LOCAL_START
IEND=VAZX%LOCAL_END


!        1.1   Initialize level 1 commons.
!              ---------------------------

CALL SU1YOM     ! Calls SUVAZX

!     ------------------------------------------------------------------

!        2.    SIMULATED OBSERVATIONS.
!              -----------------------

IF(LSIMOB)THEN
  WRITE(NULOUT,*) '--- Setup simulated ',&
   &'spectral observations ------------'
  CALL SUALLT7
  IF (LELAM) CALL SUELLT7
  LLINOR=.FALSE.
  IF(LELAM)THEN
    LLFIRST=.TRUE.
    LLSPOR=.FALSE.
  ENDIF
  CALL SUSPEC(LLFIRST,2,SPVOR,SPDIV,SPT,SPQ,SPO3,SPW,SPS,SPSPD,&
   &SPSVD,SPSV,SPSP,SPOR,ZSPUB,ZSPVB,LLINOR,LLSPOR)
  LTRREF=.TRUE.
  IF(LELAM)THEN
    DO JLEV=1,NFLEVG
      SPUB(JLEV)=ZSPUB(JLEV)
      SPVB(JLEV)=ZSPVB(JLEV)
    ENDDO
  ENDIF
  CALL CNT2
  LTRREF=.FALSE.
ENDIF
!     ------------------------------------------------------------------

!        3.       REAL OBSERVATIONS
!                 -----------------

IF(.NOT.LSIMOB)THEN
  WRITE(NULOUT,*) '--- Setup observations ',&
   &'----------------------------------'

!       Define time slot
  IF(NCONF == 151.OR.(NCONF == 131.AND.NSTOP == 0))    THEN
    NTSLOTNO=1
  ENDIF
!        Initialise observation processing for Jo cost-function
  IF (LOBS) CALL SUOBS
ENDIF
!     ------------------------------------------------------------------

!        4.       TRAJECTORY FOR LINEARIZATION
!                 ----------------------------

IF(NCONF == 131.AND..NOT.LSIMOB) THEN
  WRITE(NULOUT,*) '--- Setup initial state',&
   &' ----------------------------------'
  WRITE(NULOUT,*) '--- for update no.',NUPTRA

  IF (LOBS) THEN
    LOBSREF=.TRUE.
  ELSE
    LOBSREF=.FALSE.
  ENDIF

  LRFILAF=.FALSE.
  N1POS=0
  CALL CNT2
  N1POS=1
  LOBSREF=.FALSE.
ENDIF

CALL PHYSICS_OFF

!     ------------------------------------------------------------------

!        6.1 Compute initial cost-function and gradient.

WRITE(NULOUT,*) '--- Initial call to ',&
                &'simulator ----------------------------'

!     Variational quality control is not allowed
LVARQC(:,:)=.FALSE.

ZF=_ZERO_
NSIM4D=0
N1POS=1
N1SDI=1
N1GDI=1
CALL SIM4D(4,NVADIM,VAZX,ZF,VAZG,NSIM4D)
ZVAZGNO=_ZERO_
ZFI=ZF
CALL SCAAS(NVADIM,VAZG,VAZG,ZVAZGNO)
ZGI=ZVAZGNO
WRITE(UNIT=NULOUT,FMT='('' INITIAL GRADIENT NORM SQUARED : ''&
    &,E14.7,'' COST FUNCTION : '',E14.7)')&
     &ZGI,ZFI

!        6.2   CHECK GRADIENT.


IF(LTEST) THEN
  WRITE(NULOUT,*) '--- Test gradient ','minimization ----------------------'
  NDIAG=0
  N1POS=0
  N1SDI=0
  N1GDI=0
  NSIM4D=0
  CALL GRTEST(SIM4D,SCAAS_DV_DV,NVADIM,VAZX,ZF,VAZG,RDX,28,NULOUT)
  NSIM4D=1
  NDIAG=1
ENDIF

!     7.1 Setting logicals as used in configuration 601

WRITE(NULOUT,*) 'VARIATIONAL LOGICALS BEFORE CUN3'

WRITE(NULOUT,'('' L131TL='',L1)') L131TL
WRITE(NULOUT,'('' LOBSTL='',L1)') LOBSTL
WRITE(NULOUT,'('' LSIMOB='',L1)') LSIMOB
WRITE(NULOUT,'('' LOBSREF='',L1)') LOBSREF
WRITE(NULOUT,'('' LOBSC1='',L1)') LOBSC1
WRITE(NULOUT,'('' LOBS='',L1)') LOBS

!     setting in 601


L131TL=.FALSE.
LOBSTL=.FALSE.
LSIMOB=.TRUE.
LOBS=.FALSE.

!     7.2 Relevant parameter settings

NCONF=601
IDIM=NVADIM

NOPMSTOP=NSTOP
NSTOP=NJDSTOP
!j      NITERL=2
!j      NINNER=2 
IWEIG=NEIGEVO
ZKAPA=XKAPA

!     7.3 Initialize YOMCT2

CALL SU2YOM

!     1.2 Allocate extra space for SPA3T/SPA2T and compute 601 SCALP
!         first deallocate SP5A3/SP5A2 and SPA3T/SPA2T

CALL SUUNLT
CALL SUALLT

WRITE(NULOUT,*) 'NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2 =',&
               &NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2

!      7.4 Trajectory computation

CALL CHAVARIN (VAZX)

N1HIS=1
CALL PHYSICS_ON

CALL CNT3

CALL PHYSICS_OFF

!     7.5 resetting logicals to configuration 131

L131TL=.TRUE.
LOBSTL=.TRUE.
LSIMOB=.FALSE.
LOBS=.TRUE.
!     -----------------------------------------------------------------

!*    8. Calculation of the modes that maximize the ratio between the  
!      the SUSCAL (nconf=601) norm and the Hessian norm. 
!     --------------------------------------------------------------------

!*    8.3 Jacobi-Davidson computation of the eigensystem:
!         - define the parameters
!           - IDIM    : problem dimension
!           - NITERL   : maximum number of JD outer iterations
!           - NINNER   : number of JD inner iterations
!           - IWEIG   :  maximum number of wanted eigenvalues
!           - ZKAPA   : accetable precision for an eigenvalue
!           - call routine at level 1 NALAN2

!     -----------------------------------------------------------------

REWIND(NULUSR4)
WRITE(NULUSR4,*) 'MITER= ',NITERL,' ','INNER= ',NINNER
WRITE(NULUSR4,*) IDIM,ZKAPA,NSTOP
WRITE(NULUSR4,*) 'NLANTYPE= ',NLANTYPE

!    create starting vector
!    scalp is related to 601 inner product 

IF (LSKF) THEN
  ZVATRA(:) = SKFROT(1)
ELSE
  DO J=1,NVADIM
    ZVATRA(J)=(_ONE_+SIN(_ONE_+J))*1.E-2_JPRB
  ENDDO
ENDIF

NCONF=601
CALL SUSCAL

WHERE (SCALP(:)== _ZERO_) ZVATRA(:) = 0.


! compute gradient VAZG0 at background VAZX0
! used in OPM

CALL ALLOCATE_VECTOR (VAZX0,NVADIM)
CALL ALLOCATE_VECTOR (VAZG0,NVADIM)

NSIM4D=1
NCONF=131
CALL SUSCAL
ISTOP=NSTOP
NSTOP=NOPMSTOP

VAZX0 = VAZX
CALL SIM4D(4,NVADIM,VAZX0,ZF,VAZG0,NSIM4D)

NSTOP=ISTOP
CALL SCAAS(NVADIM,VAZG0,VAZG0,ZDUMMY)
WRITE(NULOUT,*) 'NORM VAZG0 IN CUN3=',ZDUMMY

CALL NALAN2 (IDIM,NITERL,NINNER,IWEIG,ZKAPA,ZVATRA,NVADIM)

!* 9.  Test eigenvector and growth rate 
!  ------------------------------------

IF(LEVOLC) THEN
  NCONF=601
  CALL SUSCAL
  CALL ALLOCATE_VECTOR(ZWEIGHTS,NVADIM)
  ZWEIGHTS = SCALP_DV
  NCONF=131
  CALL SUSCAL

!     Open files: input svifs where SVs(t=0) have been written by NALAN2
!                 output svevo where to write SVs(t=tend)

  IOMASTER=1
  IF(MYPROC == IOMASTER) THEN
    IRET=0
    CALL PBOPEN(IINSV,'svifs','R',IRET)
    IF(IRET /= 0) THEN
      WRITE(NULOUT,'('' >> Sub CVA1: PBOPEN FAILED on svifs'')')
      WRITE(NULOUT,'(''              IRET='',I10)') IRET
      CALL ABOR1('CUN2: PBOPEN FAILED')
    ENDIF

    IRET=0
    CALL PBOPEN(IOUSV,'svevo','W',IRET)
    IF(IRET /= 0) THEN
      WRITE(NULOUT,'('' >> Sub CVA1: PBOPEN FAILED on svevo'')')
      WRITE(NULOUT,'(''              IRET='',I10)') IRET
      CALL ABOR1('CUN2: PBOPEN FAILED')
    ENDIF
  ENDIF

  L131TL=.FALSE.
  LOBSTL=.FALSE.
  LOBS  =.FALSE.
  LSIMOB=.FALSE.

! needed for nstar2 & nstop2 & nstp
! and to allocate sp5 again (suunlt in sim4d)

  CALL SU2YOM
  WRITE(NULOUT,*) 'NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2 =',&
   &NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2

  IRITZREAD=1
  MSKFVEC=1

!    IRITZREAD is reset to NSEC1(44) later

!       ---------------------------------------------------------------
  DO JEIG=1,NEIGEVO
!       ---------------------------------------------------------------
    IF(JEIG <= IRITZREAD) THEN

!     9.2 Read a perturbation

      CALL RDTLLCZ(IINSV,ZVEIG)

!     - control

!     NSEC1(42) = singular vector number
!     NSEC1(54-55) = they are used to store the ritz numbers (set in
!                    NALAN1). Given RITZ, then:
!                    NSEC1(54)=NINT( LOG10(RITZ)-5 )
!                    NSEC1(55)=NINT( RITZ/( EXP(LOG(10.)*NSEC1(54) )
!                    Thus: RITZ=NSEC1(55)*EXP( LOG(10.)*NSEC1(54) )

      WRITE(NULOUT,'('' >> CVA1: JEIG='',I5)') JEIG
      WRITE(NULOUT,'('' SV number -  NSEC1(42)='',I5)')NSEC1(42)
      WRITE(NULOUT,'('' NSEC1(54)='',I10)') NSEC1(54)
      WRITE(NULOUT,'('' NSEC1(55)='',I10)') NSEC1(55)
      ZRITZ=NSEC1(55)*EXP( LOG(10._JPRB)*NSEC1(54) )
      WRITE(NULOUT,'('' RITZ     ='',E12.5)') ZRITZ

      IRITZREAD=NSEC1(44)

!     3.3 Linear model integration

      WORK_CVS%LOCAL=ZVEIG(ISTART:IEND)*ZVEIG(ISTART:IEND)*ZWEIGHTS%LOCAL
      ZPS01 = SUM (WORK_CVS)

      CALL CAIN (ZVEIG)
!JAN            NSIM4D=NSIM4DL

!     9.3.1 TL integration

      IF (LWRISKF) THEN
        N1HIS=1
        NFRHIS = 1
        NHISTS(0) = 1
        NHISTS(1) = NWRISKF
      ELSE
        N1HIS=0
      ENDIF

      LTWSKFY=.TRUE.
      NCONF=601
      CALL CNT3TL
      NCONF=131
      LTWSKFY=.FALSE.

!     9.3.2 Output the final state in unit IEV98

      CALL CAININ  (VAZG)
      ZVAZG(:)=VAZG
      CALL WRTLLCZ (IOUSV,ZVAZG)

      WORK_CVS%LOCAL=VAZG%LOCAL*VAZG%LOCAL*ZWEIGHTS%LOCAL
      ZPS03 = SUM (WORK_CVS)
      WRITE(NULOUT,'('' Growth rate test '')')
      WRITE(NULOUT,'('' <x;M*x>       = '',E26.20)') ZPS01
      WRITE(NULOUT,'('' <TL*x;M*TL*x> = '',E26.20)') ZPS03
      WRITE(NULUSR4,'('' Growth rate test '')')
      WRITE(NULUSR4,'('' <x;M*x>       = '',E26.20)') ZPS01
      WRITE(NULUSR4,'('' <TL*x;M*TL*x> = '',E26.20)') ZPS03

!      9.3.4 Adjoint integration for Simplified Kalman Filter vectors

      IF (LWRISKF) THEN
        IF(LOCNORM) CALL LCNORTL

        IF(NLANTYPE == 8.OR. NLANTYPE == 9) THEN
          LSUBFG=.FALSE.
          LLSKF=LSKF
          LSKF=.FALSE.
          SPQ(:,:) = _ZERO_
          CALL CHAVAR   (VAZG)
          CALL CHAVARAD (VAZG)
          SPQ(:,:) = _ZERO_
          LSUBFG=.TRUE.
          LSKF=LLSKF
        ELSE
          CALL CAININ (VAZX)
          WHERE (SCALP_DV%local(:)/= _ZERO_ )
            VAZG%LOCAL(:) = VAZX%LOCAL(:)*ZWEIGHTS%LOCAL(:) /SCALP_DV%local(:)
          ELSEWHERE
            VAZG%LOCAL(:) = _ZERO_
          ENDWHERE
          CALL CAININAD (VAZG)
        ENDIF

        IF (LOCNORM) CALL LCNORAD
        N1HIS=1
        NFRHIS = 1
        NHISTS(0) = 1
        NHISTS(1) = NWRISKF
        LTWSKFZ=.TRUE.
        NCONF=601
        CALL CNT3AD
        NCONF=131
        LTWSKFZ=.FALSE.
      ENDIF

      MSKFVEC=MSKFVEC+1
    ENDIF
!       --------------------------------------------------------------
  ENDDO
!       --------------------------------------------------------------
  CALL DEALLOCATE_VECTOR(ZWEIGHTS)
ENDIF
!     -----------------------------------------------------------------

!     Close files svifs and svevo

IOMASTER=1
IF(MYPROC == IOMASTER) THEN
  IRET=0
  CALL PBCLOSE(IINSV,IRET)
  IF(IRET /= 0) THEN
    WRITE(NULOUT,'('' >> Sub CUN2: PBCLOSE FAILED on svifs'')')
    WRITE(NULOUT,'(''              IRET='',I10)') IRET
    CALL ABOR1('CUN2: PBCLOSE FAILED')
  ENDIF

  IRET=0
  CALL PBCLOSE(IOUSV,IRET)
  IF(IRET /= 0) THEN
    WRITE(NULOUT,'('' >> Sub CUN2: PBCLOSE FAILED on svevo'')')
    WRITE(NULOUT,'(''              IRET='',I10)') IRET
    CALL ABOR1('CUN2: PBCLOSE FAILED')
  ENDIF
ENDIF

CALL DEALLOCATE_VECTOR (VAZX0)
CALL DEALLOCATE_VECTOR (VAZG0)
!     -----------------------------------------------------------------

WRITE(NULOUT,*) 'END OF JACOBI-DAVIDSON'
RETURN

CONTAINS
  SUBROUTINE PHYSICS_OFF
    LLEPHYS=LEPHYS ; LEPHYS=.FALSE.
    LLEVDIF=LEVDIF ; LEVDIF=.FALSE.
    LLESURF=LESURF ; LESURF=.FALSE.
    LLECOND=LECOND ; LECOND=.FALSE.
    LLECUMF=LECUMF ; LECUMF=.FALSE.
    LLEEVAP=LEEVAP ; LEEVAP=.FALSE.
    LLEGWDG=LEGWDG ; LEGWDG=.FALSE.
    LLEOZOC=LEOZOC ; LEOZOC=.FALSE.
    LLEQNGT=LEQNGT ; LEQNGT=.FALSE.
    LLERADC=LERADC ; LERADC=.FALSE.
    LLERADI=LERADI ; LERADI=.FALSE.
    LLERADS=LERADS ; LERADS=.FALSE.
    LLESICE=LESICE ; LESICE=.FALSE.
    LLEAERO=LEAERO ; LEAERO=.FALSE.
    LLEDCLD=LEDCLD ; LEDCLD=.FALSE.
    LLESATU=LESATU ; LESATU=.FALSE.
    LLAGPHY=LAGPHY ; LAGPHY=.FALSE.
    LLGPUA =LGPUA  ; LGPUA =.FALSE.
    LLGPL  =LGPL   ; LGPL  =.FALSE.
    LLGPI  =LGPI   ; LGPI  =.FALSE.
    LLGPA  =LGPA   ; LGPA  =.FALSE.
    INFGPUA=NFGPUA ; NFGPUA=0
    RETURN
  END SUBROUTINE PHYSICS_OFF

  SUBROUTINE PHYSICS_ON
    LEPHYS=LLEPHYS
    LEVDIF=LLEVDIF
    LESURF=LLESURF
    LECOND=LLECOND
    LECUMF=LLECUMF
    LEEVAP=LLEEVAP
    LEGWDG=LLEGWDG
    LEOZOC=LLEOZOC
    LEQNGT=LLEQNGT
    LERADC=LLERADC
    LERADI=LLERADI
    LERADS=LLERADS
    LESICE=LLESICE
    LEAERO=LLEAERO
    LEDCLD=LLEDCLD
    LESATU=LLESATU
    LAGPHY=LLAGPHY
    LGPUA =LLGPUA
    LGPL  =LLGPL
    LGPI  =LLGPI
    LGPA  =LLGPA
    NFGPUA=INFGPUA
    RETURN
  END SUBROUTINE PHYSICS_ON
END SUBROUTINE CUN3
!     -----------------------------------------------------------------

