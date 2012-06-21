SUBROUTINE CUN2


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFGPUA   ,LGPL     ,LGPI     ,LGPA     ,LGPUA
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LTRAJ    ,LELAM
USE YOMCT0B  , ONLY : LECMWF
USE YOMCT1   , ONLY : N1POS    ,N1HIS    ,N1GDI    ,N1SDI
USE YOMCVA   , ONLY : NVADIM
USE YOMVAR   , ONLY : NSIM4D   ,NSIM4DL
USE YOMLCZ   , ONLY : NITERL   ,NEIGEVO  ,XKAPA    ,LANCZOS  ,LEVOLC,&
                     &LFORCE   ,LFORCEWR
USE YOMGRB   , ONLY : NSEC1
USE YOMMP    , ONLY : MYPROC
USE YOMSP    , ONLY : SPSP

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
!                  SUELLT - Allocate mean wind (Ald)
!                  ECAIN  - canonical injection (Ald)
!                  ECAININ- inverse of canonical injection (Ald)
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
!     ------------------------------------------------------------------
#endif
USE YOMCAIN , ONLY : CAIN,  CAININ
USE YEMECAIN, ONLY : ECAIN, ECAININ
USE SUB_SCAAS

IMPLICIT NONE

!     ------------------------------------------------------------------
REAL_B :: ZVEIG(NVADIM)
REAL_B,ALLOCATABLE :: ZVATRA(:)
REAL_B :: ZVAZX(NVADIM),ZVAZG(NVADIM)
REAL_B :: ZNORM,ZWORK1(NVADIM),ZWORK2(NVADIM),ZWORK3(NVADIM)
REAL_B :: ZNORM1,ZNORM2

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIM, IINSV, IITER, IMPX, IMTRA, IOMASTER,&
             &IOUSV, IRET, IRITZREAD, IWEIG, IWRKDIM, JEIG,I

!     LOCAL REAL SCALARS
REAL_B :: ZKAPA, ZPS01, ZPS03, ZRITZ, ZVALU

!     ------------------------------------------------------------------

!*    1. Initializations.
!     -------------------

!     1.1 Initialize YOMCT2

CALL SU2YOM

!     1.2  Allocate extra space for trajectory

IF (LECMWF) THEN
  CALL SUALLT
  IF (LELAM) CALL SUELLT
ENDIF

!     1.3 Initialization of the perturbation

ZVALU=.000001_JPRB
CALL SUPERT(0,ZVAZX,ZVALU)

!     1.4 Trajectory computation (if LECMWF else -> cun1 : TB)

IF(LECMWF) THEN
  CALL SPNORM(0)
  N1HIS=1

!     Trajectory computation
!     (trajectory is computed only if LTRAJ=.F., otherwise it is read
!      from the file miotra, where it has been writted before, e.g.
!      because computed at higher resolution)

  IF(.NOT.LTRAJ) THEN
    WRITE(NULOUT,'('' >> Sub CUN2 : COMPUTE TRAJECTORY'')')
    CALL CNT3
  ELSE
    WRITE(NULOUT,'('' >> Sub CUN2 : TRAJECTORY READ'')')
  ENDIF
ENDIF
!     -----------------------------------------------------------------

!*    2. Calculation of the modes that maximize the norm defined by SUSCAL
!     --------------------------------------------------------------------

!*    2.1 Define parameters

IMPX=NVADIM+1
NSIM4D=0
N1SDI=0
N1GDI=0
N1POS=0

!     Re-set some variable used in the prognostic cloud scheme to
!     run TL and AD

WRITE(NULOUT,'('' >> Sub CUN2 '')')
WRITE(NULOUT,'('' Progn cloud scheme: traj computed with:'')')
WRITE(NULOUT,'('' LGPUA ='',L1)') LGPUA
WRITE(NULOUT,'('' LGPL  ='',L1)') LGPL
WRITE(NULOUT,'('' LGPI  ='',L1)') LGPI
WRITE(NULOUT,'('' LGPA  ='',L1)') LGPA
WRITE(NULOUT,'('' NFGPUA='',I5)') NFGPUA
WRITE(NULOUT,'('' Re-set these variables to run TL-AD'')')

LGPUA=.FALSE.
LGPL=.FALSE.
LGPI=.FALSE.
LGPA=.FALSE.
NFGPUA=0
CALL SUSLB

WRITE(NULOUT,'('' Progn cloud scheme: TL/AD computed with:'')')
WRITE(NULOUT,'('' LGPUA ='',L1)') LGPUA
WRITE(NULOUT,'('' LGPL  ='',L1)') LGPL
WRITE(NULOUT,'('' LGPI  ='',L1)') LGPI
WRITE(NULOUT,'('' LGPA  ='',L1)') LGPA
WRITE(NULOUT,'('' NFGPUA='',I5)') NFGPUA

!!!!!!!!!!!!
Write(nulout,*) 'OPK symmetric  ????? '
Write(nulout,*) 'spsp=0 essential: done in suscal !!!'

ZVALU=_ONE_
CALL SUPERT(0,ZWORK1,ZVALU)
znorm=_ZERO_
do i=1,nvadim
znorm=znorm+zwork1(i)*zwork1(i)
enddo
zwork1(:)=zwork1(:)/sqrt(znorm)

CALL SUPERT(0,ZWORK2,ZVALU)
znorm=_ZERO_
do i=1,nvadim
znorm=znorm+zwork2(i)*zwork2(i)
enddo
zwork2(:)=zwork2(:)/sqrt(znorm)

! [OPK w1,w2] = [w1,OPK w2]

  ZNORM1=_ZERO_
  ZNORM2=_ZERO_
  CALL OPK(NVADIM,ZWORK1,ZWORK3)

do i=1,nvadim,1500
write(nulout,*) i,zwork1(i),zwork2(i),zwork3(i)
enddo

  DO I=1,NVADIM
    ZNORM1=ZNORM1+ZWORK3(I)*ZWORK2(I)
  ENDDO

  CALL OPK(NVADIM,ZWORK2,ZWORK3)

  DO I=1,NVADIM
    ZNORM2=ZNORM2+ZWORK1(I)*ZWORK3(I)
  ENDDO

  WRITE(NULOUT,*) 'SYMMETRIC OPK ',ZNORM1,ZNORM2


!!!!!!!!!!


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

  IDIM=NVADIM
  IITER=NITERL

!     To avoid the possibility of memory overwriting the maximum 
!     number of wanted eigenvalues has been set equal to the maximum 
!     number of iterations (R Buizza - 02/11/94)

!       IWEIG=NWEIGL

  IWEIG=NITERL

  IWRKDIM=6*IDIM+10+4*IITER+IITER*IITER
  ZKAPA=XKAPA

  IMTRA=IWRKDIM+2*NITERL+1
  WRITE(NULOUT,*) ' Work array size (ex-NMTRA) = ',IMTRA
  ALLOCATE(ZVATRA(IMTRA))
  ZVATRA(1:NVADIM)=ZVAZX(1:NVADIM)

  CALL NALAN1 (IDIM,IWRKDIM,IITER,IWEIG,ZKAPA,ZVATRA,IMTRA)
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
!       ---------------------------------------------------------------
  DO JEIG=1,NEIGEVO
!       ---------------------------------------------------------------
    IF(JEIG <= IRITZREAD) THEN

!     3.2 Read a perturbation

      IF (LELAM) THEN
        CALL ERDTLLCZ(IINSV,ZVEIG)
      ELSE
        CALL RDTLLCZ(IINSV,ZVEIG)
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

      CALL SCAAS(NVADIM,ZVEIG,ZVEIG,ZPS01)
      IF (LELAM) THEN
        CALL ECAIN(ZVEIG)
      ELSE
        CALL CAIN(ZVEIG)
      ENDIF
      NSIM4D=NSIM4DL

!     - tendency forcing

      IF (LFORCE) THEN
        SPSP(:)=_ZERO_
        LFORCEWR=.TRUE.
        CALL LCNORTL
        LFORCEWR=.FALSE.
        ZVAZX(:)=_ZERO_
        CALL CAIN(ZVAZX)
      ENDIF

!     3.3.1 TL integration

      N1HIS=0
      CALL CNT3TL
      N1HIS=1

!     3.3.2 Local projection operator

!           IF(LOCNORM) THEN
!             CALL LCNORTL
!           ENDIF

!     3.3.3 Ouput the finale state in unit IEV98

      IF (LELAM) THEN
        CALL ECAININ(ZVAZG)
      ELSE
        CALL CAININ(ZVAZG)
      ENDIF
      IF (LELAM) THEN
        CALL EWRTLLCZ(IOUSV,ZVAZG)
      ELSE
        CALL WRTLLCZ (IOUSV,ZVAZG)
      ENDIF

      CALL SCAAS(NVADIM,ZVAZG,ZVAZG,ZPS03)
      WRITE(NULOUT,'('' Growth rate test '')')
      WRITE(NULOUT,'('' <x;M*x>       = '',E26.19)') ZPS01
      WRITE(NULOUT,'('' <TL*x;M*TL*x> = '',E26.19)') ZPS03
    ENDIF
!       --------------------------------------------------------------
  ENDDO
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
!       --------------------------------------------------------------
ENDIF
!     -----------------------------------------------------------------
RETURN
END SUBROUTINE CUN2
!     -----------------------------------------------------------------

