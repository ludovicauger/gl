SUBROUTINE CUN2

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LELAM    ,NCONF, LOPDIS
USE YOMCT0B  , ONLY : LECMWF
USE YOMCT1   , ONLY : N1POS    ,N1HIS    ,N1GDI    ,N1SDI
USE YOMVAR   , ONLY : NSIM4D   ,NSIM4DL
USE YOMLCZ   , ONLY : NITERL   ,NEIGEVO  ,XKAPA    ,LANCZOS  ,LEVOLC,&
                     &LFORCE   ,LFORCEWR ,LOCNORM  ,LSPTRLC1 ,NWTRMAX1, LSYMCHECK, &
                     &NWTRMIN1 ,NLANTYPE, NSEC1STORE, LRAIN    ,LSELSP, L_USE_CONGRAD, &
                     &NWEIGL
USE YOMGRB   , ONLY : NSEC1
USE YOMMP    , ONLY : MYPROC
USE YOMSP    , ONLY : SPSP
USE YOMVCGL  , ONLY : VCGLEV, RCGLEV, NVCGLEV
USE CONTROL_VECTORS_COMM
USE CONTROL_VECTORS
USE GFL_SUBS ,ONLY  : DEACT_CLOUD_GFL

#ifdef DOC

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
!     ----------   SUALLT - allocate space for trajectory
!                  CNT3   - controls direct integration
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
!        Roberto Buizza :                   *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-02-25
!        Modification: R Buizza  93-10-27 Covariance matrix constraint
!                      R Buizza  94-01-28 To read trajectory from miotra
!                      R Buizza  94-11-02 To avoid memory overwrite
!                      L Isaksen 96-02-20 Change VATRA to ZVATRA
!                       Buizza   96-06-05 Output in GRIB format 
!                      C Fischer 98-05-05 Add Aladin specific routines
!                      T Bergot  98-08    tests in NALAN1 if not LECMWF
!                                         + traj in cun1
!        R. El Khatib 99-02-05 ESPNORMSM => SPNORM
!                      Y Tremolet 02-08-08 Use control_vectors.
!        C. Fischer 03-09-30 remove call to suellt
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     ------------------------------------------------------------------
REAL_B, ALLOCATABLE :: ZVATRA(:)
TYPE(control_vector) :: ZVEIG
TYPE(control_vector) :: ZVAZX, ZVAZG
TYPE(control_vector) :: ZWORK1, ZWORK2, ZWORK3
REAL_B :: ZNORM,ZNORM1,ZNORM2

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIM, IINSV, IITER, IMTRA, IOMASTER,&
             &IOUSV, IRET, IRITZREAD, IWEIG, IWRKDIM, JEIG,I, idum

!     LOCAL REAL SCALARS
REAL_B :: ZKAPA, ZPS01, ZPS03, ZRITZ, ZVALU
REAL_B, ALLOCATABLE :: zzz(:)
INTEGER_M :: ii

!     ------------------------------------------------------------------

!*    1. Initializations.
!     -------------------

idum=-999

!     1.1 Initialize YOMCT2

CALL SU2YOM

!     1.2  Allocate extra space for trajectory

IF (LECMWF) THEN
  CALL SUALLT
ENDIF

!     1.3 Initialization of the perturbation

CALL ALLOCATE_CTLVEC(ZVAZX)

ZVALU=.000001_JPRB
CALL SUPERT(ZVAZX,ZVALU)

!     1.4 Trajectory computation (if LECMWF else -> cun1 : TB)

IF(LECMWF) THEN
  CALL SPNORM(0)
  N1HIS=1

  WRITE(NULOUT,'('' >> Sub CUN2 : COMPUTE TRAJECTORY'')')
  CALL CNT3
ENDIF
!     -----------------------------------------------------------------

!*    2. Calculation of the modes that maximize the norm defined by SUSCAL
!     --------------------------------------------------------------------

!*    2.1 Define parameters

NSIM4D=0
N1SDI=0
N1GDI=0
N1POS=0
LOPDIS=.false.

!     Re-set some variable used in the prognostic cloud scheme to
!     run TL and AD

WRITE(NULOUT,'('' >> Sub CUN2 '')')

CALL DEACT_CLOUD_GFL
CALL SUSLB


IF (LSYMCHECK) THEN
  WRITE(NULOUT,*)'OPK SYMMETRIC?'

  CALL ALLOCATE_CTLVEC(ZWORK1)
  CALL ALLOCATE_CTLVEC(ZWORK2)
  CALL ALLOCATE_CTLVEC(ZWORK3)

  ZVALU=_ONE_
  CALL SUPERT(ZWORK1,ZVALU)
  ZNORM=DOT_PRODUCT(ZWORK1,ZWORK1)
  ZWORK1%data = ZWORK1%data / SQRT(ZNORM)

  CALL SUPERT(ZWORK2,ZVALU)
  ZNORM=DOT_PRODUCT(ZWORK2,ZWORK2)
  ZWORK2%data = ZWORK2%data / SQRT(ZNORM)

! [OPK w1,w2] = [w1,OPK w2]

  CALL OPK(ZWORK1,ZWORK3)

  ZNORM1=DOT_PRODUCT(ZWORK3,ZWORK2)

  CALL OPK(ZWORK2,ZWORK3)

  ZNORM2=DOT_PRODUCT(ZWORK1,ZWORK3)

  CALL DEALLOCATE_CTLVEC(ZWORK1)
  CALL DEALLOCATE_CTLVEC(ZWORK2)
  CALL DEALLOCATE_CTLVEC(ZWORK3)

  ZNORM=_HALF_*(ZNORM1+ZNORM2)
  IF (ZNORM/=_ZERO_) ZNORM=ABS((ZNORM1-ZNORM2)/ZNORM)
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

  IDIM=ZVAZX%nsizeg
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
  CALL ALLGATHER_CTLVEC(ZVAZX, ZVATRA(1:idim))

  CALL NALAN1 (IDIM,IWRKDIM,IITER,IWEIG,ZKAPA,ZVATRA,IMTRA)

  DEALLOCATE(ZVATRA)
ENDIF
!     ------------------------------------------------------------------

!*    3. Test the growth rate of some modes
!     -------------------------------------

IF(LEVOLC .AND. LECMWF) THEN

!     Open files: input svifs where SVs(t=0) have been written by NALAN1
!                 output svevo where to write SVs(t=tend)

  IOMASTER=1
  IF(MYPROC == IOMASTER) THEN
    IRET=0
    CALL PBOPEN(IINSV,'svifs','R',IRET)
    IF(IRET /= 0) THEN
      WRITE(NULOUT,'('' >> Sub CUN2: PBOPEN FAILED on svifs'')')
      WRITE(NULOUT,'(''              IRET='',I10)') IRET
      CALL ABOR1('CUN2: PBOPEN FAILED')
    ENDIF

    IRET=0
    CALL PBOPEN(IOUSV,'svevo','W',IRET)
    IF(IRET /= 0) THEN
      WRITE(NULOUT,'('' >> Sub CUN2: PBOPEN FAILED on svevo'')')
      WRITE(NULOUT,'(''              IRET='',I10)') IRET
      CALL ABOR1('CUN2: PBOPEN FAILED')
    ENDIF
  ENDIF

!       Set IRITZREAD equal to the number of computed singular vectors
!       (local sector NSEC1(44)

  IRITZREAD=1
  CALL ALLOCATE_CTLVEC(ZVEIG)
  CALL ALLOCATE_CTLVEC(ZVAZG)

!       ---------------------------------------------------------------
  DO JEIG=1,NEIGEVO
!       ---------------------------------------------------------------
    IF(JEIG <= IRITZREAD) THEN

!     3.2 Read a perturbation from file / memory
      IF (.NOT.LANCZOS) THEN
        IF (LELAM) THEN
          CALL ERDTLLCZ(IINSV,ZVEIG)
        ELSE
          CALL RDTLLCZ(IINSV,ZVEIG)
        ENDIF
      ELSE
        ZVEIG = VCGLEV(JEIG)
        NSEC1(:) = NSEC1STORE(:,JEIG)
      ENDIF
!     - control

!     NSEC1(42) = singular vector number
!     NSEC1(54-55) = they are used to store the ritz numbers (set in
!                    NALAN1). Given RITZ, then:
!                    NSEC1(54)=NINT( LOG10(RITZ)-5 )
!                    NSEC1(55)=NINT( RITZ/( EXP(LOG(10.)*NSEC1(54) )
!                    Thus: RITZ=NSEC1(55)*EXP( LOG(10.)*NSEC1(54) )

      WRITE(NULOUT,'('' >> CUN2: JEIG='',I5)') JEIG
      WRITE(NULOUT,'('' SV number -  NSEC1(42)='',I5)')NSEC1(42)
      WRITE(NULOUT,'('' NSEC1(54)='',I10)') NSEC1(54)
      WRITE(NULOUT,'('' NSEC1(55)='',I10)') NSEC1(55)
      ZRITZ=NSEC1(55)*EXP( LOG(10._JPRB)*NSEC1(54) )
      WRITE(NULOUT,'('' RITZ     ='',E12.5)') ZRITZ

      IRITZREAD=NSEC1(44)

!     3.3 Linear model integration

      CALL SCAAS(idum,ZVEIG,ZVEIG,ZPS01)
      CALL CAIN(ZVEIG)
      NSIM4D=NSIM4DL

!     - tendency forcing

      IF (LFORCE) THEN
        SPSP(:)=_ZERO_
        LFORCEWR=.TRUE.
        CALL LCNORTL
        LFORCEWR=.FALSE.
        ZVAZX=_ZERO_
        CALL CAIN(ZVAZX)
      ENDIF

!     3.3.1 TL integration

      N1HIS=0
      IF (NLANTYPE==10) THEN
        CALL CNT3TL
        CALL CNT3TL
      ELSE IF (NLANTYPE==11) THEN
        CALL CNT3TL
        IF (LOCNORM) CALL LCNORTL
        IF (LSPTRLC1) THEN
          CALL CAININ (ZVAZX)
          ZVAZG=ZVAZX
          CALL SPTRLCZ(ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL CAIN (ZVAZG)
        ENDIF
        CALL CAININ (ZVAZG)
        CALL CAININAD (ZVAZG)
          IF(LSPTRLC1) THEN
          CALL CAINAD (ZVAZX)
          ZVAZG=ZVAZX
          CALL SPTRLCZ(ZVAZG,NWTRMIN1,NWTRMAX1)
          CALL CAININAD (ZVAZG)
        ENDIF
        IF(LOCNORM) CALL LCNORAD
        CALL CNT3AD
        ZVAZG%data(:) = 0.0_JPRB
        CALL CAINAD (ZVAZG)
        ZRITZ = RCGLEV(JEIG)
        ZVAZG%data(:) = ZVAZG%data(:)/SQRT(ZRITZ)
        CALL CAIN   (ZVAZG)
      ELSE
        CALL CNT3TL
      ENDIF
      N1HIS=1

!     3.3.2 Local projection operator

!           IF(LOCNORM) THEN
!             CALL LCNORTL
!           ENDIF

      IF(LRAIN) THEN
        WRITE(NULOUT,*) 'PUT RAIN IN SP FIELD'
        SPSP(:)=0.0
        CALL CAININ(ZVAZX)
        LSELSP=.TRUE.
        CALL LCNORTL
        CALL CAININ(ZVAZG)
        ZVAZG%data = ZVAZX%data + ZVAZG%data
        NCONF=131
        CALL CAIN (ZVAZG)
        NCONF=601
      ENDIF

!     3.3.3 Ouput the finale state in unit IEV98

      CALL CAININ(ZVAZG)
      IF (LELAM) THEN
        CALL EWRTLLCZ(IOUSV,ZVAZG)
      ELSE
        CALL WRTLLCZ (IOUSV,ZVAZG)
      ENDIF

      IF (NLANTYPE==11) THEN
        CALL SCAAS(idum,ZVEIG,ZVAZG,ZPS03)
        WRITE(NULOUT,*) 'Inner product of Y and X (should be one)=',ZPS03
      ELSE
        CALL SCAAS(idum,ZVAZG,ZVAZG,ZPS03)
        WRITE(NULOUT,'('' Growth rate test '')')
        WRITE(NULOUT,'('' <x;M*x>       = '',E26.19)') ZPS01
        WRITE(NULOUT,'('' <TL*x;M*TL*x> = '',E26.19)') ZPS03
      ENDIF

    ENDIF
!       --------------------------------------------------------------
  ENDDO
!     -----------------------------------------------------------------
  CALL DEALLOCATE_CTLVEC(ZVEIG)
  CALL DEALLOCATE_CTLVEC(ZVAZX)
  CALL DEALLOCATE_CTLVEC(ZVAZG)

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
  
  IF (ALLOCATED(VCGLEV) ) THEN
    DO JEIG=1,SIZE(VCGLEV)
      CALL DEALLOCATE_CTLVEC(VCGLEV(JEIG))
    ENDDO
    DEALLOCATE (VCGLEV)
  ENDIF
  IF (ALLOCATED(RCGLEV) )   DEALLOCATE (RCGLEV)
  IF (ALLOCATED(NSEC1STORE))DEALLOCATE (NSEC1STORE)
!       --------------------------------------------------------------
ENDIF
!     -----------------------------------------------------------------
RETURN
END SUBROUTINE CUN2
!     -----------------------------------------------------------------

