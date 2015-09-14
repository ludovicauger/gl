SUBROUTINE CUN2(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!**** *CUN2*  - Level 2 control for unstable mode computation

!     Purpose.
!     --------
!           Compute mean trajectory and call the Lanczos NAG solver

!**   Interface.
!     ----------
!        *CALL* *CUN2*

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
!     ----------   CNT3   - controls direct integration
!                  SUPERT - initialize perturbation
!                  CAIN   - canonical injection
!                  CNT3TL - controls tangent linear integration
!                  CAININ - inverse of the Canonical injection
!                  SCAAS  - scalar product
!                  CNT3AD - controls adjoint integration
!                  SULCZ  - Set up the Lanczos variables
!                  NALAN1 - Connection to Lanczos algorithm
!                  SPNORM -spectral norm computation
!                  RDTLLCZ- read perturbation in grib format
!                  WRTLLCZ- write perturbation in grib format
!                  ERDTLLCZ- read perturbation in grib format (Ald)
!                  EWRTLLCZ- write perturbation in grib format (Ald)

!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"

!     Author.
!     -------
!      Roberto Buizza :                   *ECMWF*
!      Original : 92-02-25

!     Modifications.
!     --------------
!      Y Tremolet 02-08-08 Use control_vectors.
!      C. Fischer 03-09-30 remove call to suellt
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      JJMorcrette 04-04-2005 SRTM
!      M. Janiskova  01-Jan-2006 Set cloud related perturbations to zero
!      M.Hamrud      01-May-2006 Generalized IO scheme
!      M. Leutbecher 01-Nov-2007 SMS or ECFLOW event i when initial SVs available
!   R. El Khatib 12-Dec-2014 replace odb routine util_cgetenv by f2003 intrinsic get_environment_variable
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LELAM, NCONF, LOPDIS, LECMWF, CEVENT
USE YOMCT1   , ONLY : N1POS, N1HIS, N1GDI, N1SDI
USE YOMVAR   , ONLY : NSIM4D, NSIM4DL
USE YOMLCZ   , ONLY : NITERL, NEIGEVO, XKAPA, LANCZOS, LEVOLC,&
 & LFORCE, LFORCEWR, LOCNORM, LSPTRLC1, NWTRMAX1, LSYMCHECK,&
 & NWTRMIN1, NLANTYPE, LRAIN, LSELSP, L_USE_CONGRAD, NWEIGL,&
 & NRITZREAD, NRITZNUMB, NRITZGBH1, NRITZGBH2, RITZVALS, LSMSSIG_SVINI
USE YOEPHY   , ONLY : YREPHY
USE YOPHNC   , ONLY : YRPHNC
USE YOPHLC   , ONLY : YRPHLC
USE YOERAD   , ONLY : YRERAD
USE YOMSP    , ONLY : SPA3
USE YOMVCGL  , ONLY : YVCGLEV, RCGLEV
USE CONTROL_VECTORS_COMM_MOD
USE CONTROL_VECTORS
USE IOSTREAM_MIX , ONLY : SETUP_IOSTREAM, TYPE_IOSTREAM, CLOSE_IOSTREAM
USE GFL_SUBS_MOD ,ONLY  : DEACT_CLOUD_GFL
USE YOM_YGFL , ONLY : YGFL
USE YOMMP0   , ONLY : MYPROC
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE VARBC_CLASS,ONLY: CLASS_VARBC

IMPLICIT NONE

!     ------------------------------------------------------------------
TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC

REAL(KIND=JPRB), ALLOCATABLE :: ZVATRA(:)
TYPE(CONTROL_VECTOR) :: YL_ZVEIG
TYPE(CONTROL_VECTOR) :: YL_ZVAZX, YL_ZVAZG
TYPE(CONTROL_VECTOR) :: YL_ZWORK1, YL_ZWORK2, YL_ZWORK3
TYPE(TYPE_IOSTREAM)  :: YL_IOSTR_SVEVO, YL_IOSTR_SVIFS
REAL(KIND=JPRB) :: ZNORM,ZNORM1,ZNORM2

INTEGER(KIND=JPIM) :: IDIM, IINSV, IITER, IMTRA, IOMASTER,&
 & IOUSV, IRITZREAD, IWEIG, IWRKDIM, JEIG, IDUM  

REAL(KIND=JPRB) :: ZKAPA, ZPS01, ZPS03, ZRITZ, ZVALU
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER (LEN = 40) ::  CLSETEV
CHARACTER (LEN = 256) ::  CLSMSNAME,CLECFNAME

CHARACTER (LEN = 7) ::  CL_CPENV
CHARACTER (LEN = 8) ::  CL_CPENV_ECF
PARAMETER ( CL_CPENV = "SMSNAME" )
PARAMETER ( CL_CPENV_ECF = "ECF_NAME" )
INTEGER(KIND=JPIM) :: ICPLEN, ICPLEN_ECF, ISTAT

#include "cain.intfb.h"
#include "cainad.intfb.h"
#include "cainin.intfb.h"
#include "caininad.intfb.h"
#include "cnt3.intfb.h"
#include "cnt3ad.intfb.h"
#include "cnt3tl.intfb.h"
#include "erdtllcz.intfb.h"
#include "ewrtllcz.intfb.h"
#include "lcnorad.intfb.h"
#include "lcnortl.intfb.h"
#include "nalan1.intfb.h"
#include "opk.intfb.h"
#include "rdtllcz.intfb.h"
#include "scaas.intfb.h"
#include "spnorm.intfb.h"
#include "sptrlcz.intfb.h"
#include "su2yom.intfb.h"
#include "suaersn.intfb.h"
#include "suclopn.intfb.h"
#include "supert.intfb.h"
#include "suswn.intfb.h"
#include "wrtllcz.intfb.h"

!     ------------------------------------------------------------------

!*    1. Initializations.
!     -------------------

IF (LHOOK) CALL DR_HOOK('CUN2',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)

ASSOCIATE(YA=>YGFL%YA, YI=>YGFL%YI, YL=>YGFL%YL, YR=>YGFL%YR, YS=>YGFL%YS, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LAGPHY=>YREPHY%LAGPHY, LEPHYS=>YREPHY%LEPHYS, &
 & NSW=>YRERAD%NSW, NTSW=>YRERAD%NTSW, &
 & GFL=>YDGFL%GFL, &
 & LSPHLC=>YRPHLC%LSPHLC, &
 & LENCLD2=>YRPHNC%LENCLD2, LERADSW2=>YRPHNC%LERADSW2, LETRAJP=>YRPHNC%LETRAJP)
IDUM=-999

IF(MYPROC==1.AND.LSMSSIG_SVINI)CALL SIGMASTER()
!     1.1 Initialize YOMCT2

CALL SU2YOM


!     1.3 Initialization of the perturbation

CALL ALLOCATE_CTLVEC(YL_ZVAZX)

ZVALU=.000001_JPRB
CALL SUPERT(YDGEOMETRY,YL_ZVAZX,ZVALU)

!     1.4 Trajectory computation (if LECMWF else -> cun1 : TB)

IF(LECMWF) THEN
  CALL SPNORM(YDGEOMETRY,SPA3)
  N1HIS=1

  WRITE(NULOUT,'('' >> Sub CUN2 : COMPUTE TRAJECTORY'')')
  CALL CNT3(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

  ! modifications for running TL/AD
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
      WRITE(NULOUT,*) 'USING 2 SPEC.INTERVALS FOR LINEARIZED SW'
      NSW=2
      CALL SUSWN   (NTSW, NSW)
      CALL SUCLOPN (NTSW, NSW, NFLEVG)
      CALL SUAERSN (NTSW, NSW)
    ENDIF
  ENDIF

ENDIF
!     -----------------------------------------------------------------

!*    2. Calculation of the modes that maximize the norm defined by SUSCAL
!     --------------------------------------------------------------------

!*    2.1 Define parameters

NSIM4D=0
N1SDI=0
N1GDI=0
N1POS=0
LOPDIS=.FALSE.

!     Re-set some variable used in the prognostic cloud scheme to
!     run TL and AD

WRITE(NULOUT,'('' >> Sub CUN2 '')')

CALL DEACT_CLOUD_GFL(YDDIMV)

! Put perturbation of cloud variables to zero

IF (LENCLD2) THEN
  GFL(:,:,YA%MP,:) = 0.0_JPRB
  GFL(:,:,YL%MP,:) = 0.0_JPRB
  GFL(:,:,YI%MP,:) = 0.0_JPRB
  GFL(:,:,YR%MP,:) = 0.0_JPRB
  GFL(:,:,YS%MP,:) = 0.0_JPRB
ENDIF

IF (LSYMCHECK) THEN
  WRITE(NULOUT,*)'OPK SYMMETRIC?'

  CALL ALLOCATE_CTLVEC(YL_ZWORK1)
  CALL ALLOCATE_CTLVEC(YL_ZWORK2)
  CALL ALLOCATE_CTLVEC(YL_ZWORK3)

  ZVALU=1.0_JPRB
  CALL SUPERT(YDGEOMETRY,YL_ZWORK1,ZVALU)
  ZNORM=DOT_PRODUCT(YL_ZWORK1,YL_ZWORK1)
  YL_ZWORK1%DATA = YL_ZWORK1%DATA / SQRT(ZNORM)

  CALL SUPERT(YDGEOMETRY,YL_ZWORK2,ZVALU)
  ZNORM=DOT_PRODUCT(YL_ZWORK2,YL_ZWORK2)
  YL_ZWORK2%DATA = YL_ZWORK2%DATA / SQRT(ZNORM)

! [OPK w1,w2] = [w1,OPK w2]

  CALL OPK(YDGEOMETRY,YDFIELDS,YDMTRAJ,YL_ZWORK1,YL_ZWORK3,YDVARBC)

  ZNORM1=DOT_PRODUCT(YL_ZWORK3,YL_ZWORK2)

  CALL OPK(YDGEOMETRY,YDFIELDS,YDMTRAJ,YL_ZWORK2,YL_ZWORK3,YDVARBC)

  ZNORM2=DOT_PRODUCT(YL_ZWORK1,YL_ZWORK3)

  CALL DEALLOCATE_CTLVEC(YL_ZWORK1)
  CALL DEALLOCATE_CTLVEC(YL_ZWORK2)
  CALL DEALLOCATE_CTLVEC(YL_ZWORK3)

  ZNORM=0.5_JPRB*(ZNORM1+ZNORM2)
  IF (ZNORM/=0.0_JPRB) ZNORM=ABS((ZNORM1-ZNORM2)/ZNORM)
  WRITE(NULOUT,*)'SYMMETRIC OPK?: ',ZNORM1,ZNORM2,ZNORM
ENDIF

!*    2.2 Define the initial vector for Lanczos

IF(LANCZOS) THEN

!*    2.3 Lanczos computation of the eigensystem:
!         - define the Lanczos parameters
!           - IDIM    : problem dimension
!           - IWRKDIM : dimension of the working array
!           - IITER   : maximum number of Lanczos iteration
!           - IWEIG   : maximum number of wanted eigenvalues
!           - ZKAPA   : accetable precision for an eigenvalue
!             (see LANNAG documentation for further details)
!         - call routine at level 1 NALAN1

  IDIM=YL_ZVAZX%NSIZEG
  IITER=NITERL

!     To avoid the possibility of memory overwriting the maximum 
!     number of wanted eigenvalues has been set equal to the maximum 
!     number of iterations (R Buizza - 02/11/94)

!     Yet another reason to use CONGRAD!!!! (Mike)

  IF (L_USE_CONGRAD) THEN
    IWEIG=NWEIGL
  ELSE
    IWEIG=NITERL
  ENDIF

  IWRKDIM=6*IDIM+10+4*IITER+IITER*IITER
  ZKAPA=XKAPA

  IMTRA=IWRKDIM+2*NITERL+1
  WRITE(NULOUT,*) ' Work array size (ex-NMTRA) = ',IMTRA
  ALLOCATE(ZVATRA(IMTRA))
  CALL ALLGATHER_CTLVEC(YDGEOMETRY,YL_ZVAZX, ZVATRA(1:IDIM))

  CALL NALAN1(YDGEOMETRY,YDFIELDS,YDMTRAJ,IDIM,IWRKDIM,IITER,IWEIG,ZKAPA,ZVATRA,IMTRA,YDVARBC)

  DEALLOCATE(ZVATRA)
  !
  !   inform SMS that initial SVs are available
  ! 
  IF (LSMSSIG_SVINI.AND.(MYPROC == 1)) THEN
    CLSETEV=TRIM(CEVENT)//' i'
    CLSMSNAME="                                             "
    CLECFNAME="                                             "
    CALL GET_ENVIRONMENT_VARIABLE(NAME=CL_CPENV, VALUE=CLSMSNAME, LENGTH=ICPLEN, STATUS=ISTAT)
    IF (ISTAT /= 0) THEN
      CLSMSNAME='NOSMS'
      ICPLEN=5
    ENDIF
    CALL GET_ENVIRONMENT_VARIABLE(NAME=CL_CPENV_ECF, VALUE=CLECFNAME, LENGTH=ICPLEN_ECF, STATUS=ISTAT)
    IF (ISTAT /= 0) THEN
      CLECFNAME='NOECF'
      ICPLEN=5
    ENDIF
    IF ((ICPLEN > 0.AND.CLSMSNAME(1:5) /= 'NOSMS') .OR.  (&
      & ICPLEN_ECF > 0.AND.CLECFNAME(1:5) /= 'NOECF')    ) THEN
      CALL SYSTEM(CLSETEV)
      WRITE(UNIT=NULOUT,FMT='(A20,''  i posted '')') CEVENT
    ELSE
      WRITE(UNIT=NULOUT,&
           & FMT='(A20,''  i '',&
           & '' not posted  because neither SMSNAME nor ECF_NAME is defined. LEN='',&
           & I3,A16,A16)') CEVENT, ICPLEN, CLSMSNAME,CLECFNAME  
    ENDIF
  ENDIF
ENDIF
!     ------------------------------------------------------------------

!*    3. Test the growth rate of some modes
!     -------------------------------------

IF(LEVOLC .AND. LECMWF) THEN

!     Open files: input svifs where SVs(t=0) have been written by NALAN1
!                 output svevo where to write SVs(t=tend)

  IOMASTER=1
  CALL SETUP_IOSTREAM(YL_IOSTR_SVIFS,'CIO','svifs',CDMODE='r',KIOMASTER=IOMASTER,LDNOHELP=.TRUE.)
  CALL SETUP_IOSTREAM(YL_IOSTR_SVEVO,'CIO','svevo',CDMODE='w',KIOMASTER=IOMASTER)

!       Set IRITZREAD equal to the number of computed singular vectors
!       (local sector NSEC1(44)

  IRITZREAD=1
  CALL ALLOCATE_CTLVEC(YL_ZVEIG)
  CALL ALLOCATE_CTLVEC(YL_ZVAZG)

!       ---------------------------------------------------------------
  DO JEIG=1,NEIGEVO
!       ---------------------------------------------------------------
    IF(JEIG <= IRITZREAD) THEN

!     3.2 Read a perturbation from file / memory
      IF (.NOT.LANCZOS) THEN
        IF (LELAM) THEN
          CALL ERDTLLCZ(IINSV,YL_ZVEIG)
        ELSE
          CALL RDTLLCZ(YDGEOMETRY,YL_IOSTR_SVIFS,YL_ZVEIG)
        ENDIF
      ELSE
        YL_ZVEIG = YVCGLEV(JEIG)
        ZRITZ = RITZVALS(JEIG)
        NRITZGBH1=NINT( LOG10(ZRITZ)-5 )
        NRITZGBH2=NINT( ZRITZ/(EXP(LOG(10._JPRB)*NRITZGBH1)) )
        NRITZNUMB=JEIG
      ENDIF
!     - control

!     NSEC1(42) = singular vector number
!     NSEC1(54-55) = they are used to store the ritz numbers (set in
!                    NALAN1). Given RITZ, then:
!                    NSEC1(54)=NINT( LOG10(RITZ)-5 )
!                    NSEC1(55)=NINT( RITZ/( EXP(LOG(10.)*NSEC1(54) )
!                    Thus: RITZ=NSEC1(55)*EXP( LOG(10.)*NSEC1(54) )

      WRITE(NULOUT,'('' >> CUN2: JEIG='',I5)') JEIG
      WRITE(NULOUT,'('' SV number -  NSEC1(42)='',I5)')NRITZNUMB
      WRITE(NULOUT,'('' NSEC1(54)='',I10)') NRITZGBH1
      WRITE(NULOUT,'('' NSEC1(55)='',I10)') NRITZGBH2
      ZRITZ=NRITZGBH2*EXP( LOG(10._JPRB)*NRITZGBH1 )
      WRITE(NULOUT,'('' RITZ     ='',E12.5)') ZRITZ

      IRITZREAD=NRITZREAD

!     3.3 Linear model integration

      CALL SCAAS(IDUM,YL_ZVEIG,YL_ZVEIG,ZPS01)
      CALL CAIN(YDGEOMETRY,YDGFL,YL_ZVEIG,YDVARBC)

!     check if data of previous TL run can be used
!          (important for semi-Lagrangian scheme)

      IF (JEIG==1 .AND. .NOT.LANCZOS) THEN
        NSIM4D=0
      ELSE
        NSIM4D=NSIM4DL
      ENDIF

!     - tendency forcing

      IF (LFORCE) THEN
        SPA3%SP(:)=0.0_JPRB
        LFORCEWR=.TRUE.
        CALL LCNORTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
        LFORCEWR=.FALSE.
        YL_ZVAZX=0.0_JPRB
        CALL CAIN(YDGEOMETRY,YDGFL,YL_ZVAZX,YDVARBC)
      ENDIF

!     3.3.1 TL integration

      N1HIS=0
      IF (NLANTYPE==10) THEN
        CALL CNT3TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
        CALL CNT3TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
      ELSEIF (NLANTYPE==11) THEN
        CALL CNT3TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
        IF (LOCNORM) CALL LCNORTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
        IF (LSPTRLC1) THEN
          CALL CAININ(YDGEOMETRY,YDGFL,YL_ZVAZX,YDVARBC)
          YL_ZVAZG=YL_ZVAZX
          CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL CAIN(YDGEOMETRY,YDGFL,YL_ZVAZG,YDVARBC)
        ENDIF
        CALL CAININ(YDGEOMETRY,YDGFL,YL_ZVAZG,YDVARBC)
        CALL CAININAD(YDGEOMETRY,YDGFL,YL_ZVAZG,YDVARBC)
        IF(LSPTRLC1) THEN
          CALL CAINAD(YDGEOMETRY,YDGFL,YL_ZVAZX,YDVARBC)
          YL_ZVAZG=YL_ZVAZX
          CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL CAININAD(YDGEOMETRY,YDGFL,YL_ZVAZG,YDVARBC)
        ENDIF
        IF(LOCNORM) CALL LCNORAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
        CALL CNT3AD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
        YL_ZVAZG%DATA(:) = 0.0_JPRB
        CALL CAINAD(YDGEOMETRY,YDGFL,YL_ZVAZG,YDVARBC)
        ZRITZ = RCGLEV(JEIG)
        YL_ZVAZG%DATA(:) = YL_ZVAZG%DATA(:)/SQRT(ZRITZ)
        CALL CAIN(YDGEOMETRY,YDGFL,YL_ZVAZG,YDVARBC)
      ELSE
        CALL CNT3TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
      ENDIF
      N1HIS=1

!     3.3.2 Local projection operator

      IF(LRAIN) THEN
        WRITE(NULOUT,*) 'PUT RAIN IN SP FIELD'
        SPA3%SP(:)=0.0
        CALL CAININ(YDGEOMETRY,YDGFL,YL_ZVAZX,YDVARBC)
        LSELSP=.TRUE.
        CALL LCNORTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
        CALL CAININ(YDGEOMETRY,YDGFL,YL_ZVAZG,YDVARBC)
        YL_ZVAZG%DATA = YL_ZVAZX%DATA + YL_ZVAZG%DATA
        NCONF=131
        CALL CAIN(YDGEOMETRY,YDGFL,YL_ZVAZG,YDVARBC)
        NCONF=601
      ENDIF

!     3.3.3 Ouput the finale state in unit IEV98

      CALL CAININ(YDGEOMETRY,YDGFL,YL_ZVAZG,YDVARBC)
      IF (LELAM) THEN
        CALL EWRTLLCZ(IOUSV,YL_ZVAZG)
      ELSE
        CALL WRTLLCZ(YDGEOMETRY,YL_IOSTR_SVEVO,YL_ZVAZG)
      ENDIF

      IF (NLANTYPE==11) THEN
        CALL SCAAS(IDUM,YL_ZVEIG,YL_ZVAZG,ZPS03)
        WRITE(NULOUT,*) 'Inner product of Y and X (should be one)=',ZPS03
      ELSE
        CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZPS03)
        WRITE(NULOUT,'('' Growth rate test '')')
        WRITE(NULOUT,'('' <x;M*x>       = '',E26.19)') ZPS01
        WRITE(NULOUT,'('' <TL*x;M*TL*x> = '',E26.19)') ZPS03
      ENDIF

    ENDIF
!       --------------------------------------------------------------
  ENDDO
!     -----------------------------------------------------------------
  CALL DEALLOCATE_CTLVEC(YL_ZVEIG)
  CALL DEALLOCATE_CTLVEC(YL_ZVAZX)
  CALL DEALLOCATE_CTLVEC(YL_ZVAZG)

!     Close files svifs and svevo

  CALL CLOSE_IOSTREAM(YL_IOSTR_SVIFS)
  CALL CLOSE_IOSTREAM(YL_IOSTR_SVEVO)
  
  IF (ALLOCATED(YVCGLEV) ) THEN
    DO JEIG=1,SIZE(YVCGLEV)
      CALL DEALLOCATE_CTLVEC(YVCGLEV(JEIG))
    ENDDO
    DEALLOCATE (YVCGLEV)
  ENDIF
  IF (ALLOCATED(RCGLEV) )   DEALLOCATE (RCGLEV)
  IF (ALLOCATED(RITZVALS))DEALLOCATE (RITZVALS)
!       --------------------------------------------------------------
ENDIF
!     -----------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CUN2',1,ZHOOK_HANDLE)
END SUBROUTINE CUN2
!     -----------------------------------------------------------------

