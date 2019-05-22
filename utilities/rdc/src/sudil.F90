SUBROUTINE SUDIL(KNSMAX,KNSMIN,KNSLIM,KDGLG,KPROC,KMYPROC,KOUTENV,PSTRET,&
 & LDIMST,KNIMES,KFACTM,KTAG,LDOPT_NSLIM,KTEST,KTESTIO,LDIOPNM,KMBX)

!**** *SUDIL* - Manage computation of dilatation matrix.

!      Purpose.
!      --------
!           Prepares and manage the computation of the dilatation
!           matrix used in the Schmidt transform.
!           Version which can run on several nodes, exchanging PNM across nodes.
!           No intermediate file is used to store PNM.

!**    Interface.
!      ----------
!         *CALL *SUDIL*

!      Explicit arguments.
!      -------------------
!            KNSMAX       - Larger truncation                                 (input)
!            KNSMIN       - Smaller truncation                                (input)
!            KNSLIM       - Intermediate truncation for optimisations         (input)
!            KDGLG        - Number of latitudes (must be an even number)      (input)
!            KPROC        - Number of mpi tasks                               (input)
!            KMYPROC      - Current mpi task                                  (input)
!            KOUTENV      - Contains output environment variables             (input)
!            PSTRET       - Stretching factor                                 (input)
!            LDIMST       - Option of statistics prints when closing          (input)
!                            files containing dilatation matrices.
!            KNIMES       - Mail level for this file.                         (input)
!            KFACTM       - Multiplication factor for this file.              (input)
!            KTAG         - Tag for communications.                           (input)
!            LDOPT_NSLIM  - Controls optimisations to write WNUC articles     (input)
!            KTEST        - For testing in DILATB                             (input)
!            KTESTIO      - For testing I/Os                                  (input)
!            LDIOPNM      - I/O scheme on Legendre polynomials                (input)
!            KMBX         - Mailbox size                                      (input)

!      Implicit arguments.
!      -------------------

!      Method.
!      -------
!         See documentation.

!      Reference.
!      ----------
!         Arpege note 19 (in French).

!      Externals.
!      ---------

!      Author.
!      -------
!         Michel Rochas, DMN.
!         Original : 91-01-28.

!      Modifications.
!      --------------
!         M.Hamrud      01-Oct-2003 CY28 Cleaning
!         K. Yessad: Jul 2005 : A-level parallelisation.
!         K. Yessad (Sept 2008): Gaussian lat and weights => dummy arg
!         K. Yessad (June 2009): externalisation.
!         K. Yessad (March 2013): optimisations, porting on scalar architecture machines.
!         R. El Khatib 20-Jun-2013 Optimization & modularization
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB, JPRD
USE MPL_MODULE, ONLY : MPL_SEND, MPL_RECV, MPL_BARRIER
USE DILATATION_MOD, ONLY : DILAT_CALC, DILAT_DEVIATION, DILAT_CONTROL,  &
 & DILAT_MAPPING

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KNSMAX
INTEGER(KIND=JPIM),INTENT(IN) :: KNSMIN
INTEGER(KIND=JPIM),INTENT(IN) :: KNSLIM
INTEGER(KIND=JPIM),INTENT(IN) :: KDGLG
INTEGER(KIND=JPIM),INTENT(IN) :: KPROC
INTEGER(KIND=JPIM),INTENT(IN) :: KMYPROC
INTEGER(KIND=JPIM),INTENT(IN) :: KOUTENV(6)
REAL(KIND=JPRB),   INTENT(IN) :: PSTRET
LOGICAL,           INTENT(IN) :: LDIMST
INTEGER(KIND=JPIM),INTENT(IN) :: KNIMES
INTEGER(KIND=JPIM),INTENT(IN) :: KFACTM
INTEGER(KIND=JPIM),INTENT(IN) :: KTAG
LOGICAL,           INTENT(IN) :: LDOPT_NSLIM
INTEGER(KIND=JPIM),INTENT(IN) :: KTEST
INTEGER(KIND=JPIM),INTENT(IN) :: KTESTIO
LOGICAL,           INTENT(IN) :: LDIOPNM
INTEGER(KIND=JPIM),INTENT(IN) :: KMBX

!     ------------------------------------------------------------------

! Geometry:
REAL(KIND=JPRD), ALLOCATABLE :: ZMU(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZW(:), ZMAPP(:)

! Legendre polynomials:
INTEGER(KIND=JPIM) :: ISPOLEGS, INUMP, ISPOLEGC, IDGNH, IDGLG
INTEGER(KIND=JPIM), ALLOCATABLE :: IPMS(:), IPMSC(:) ! Adress in polynomials for given M
INTEGER(KIND=JPIM), ALLOCATABLE :: IUMPP(:), IALLMS(:), IPTRMS(:), IMYMS(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPNMS(:,:) ! PNM for small truncation KNSMIN
REAL(KIND=JPRB), ALLOCATABLE :: ZPNMC(:,:) ! PNM for large truncation KNSMAX
REAL(KIND=JPRB), ALLOCATABLE :: ZROW(:,:) ! PNM for I/O scheme

! Output matrices:
REAL(KIND=JPRB),ALLOCATABLE :: ZMATX(:,:,:), ZRECV(:)

! loop indices:
INTEGER(KIND=JPIM) :: JM, JI, JSETW, JGL, JS

! output logical units:
INTEGER(KIND=JPIM) :: IULOUT,IULMAT(0:1), IULPNMS, IULPNMC

! Matrix filenames :
CHARACTER(LEN=7) :: CLNAME(0:1)
CHARACTER(LEN=5) :: CLWAVE(0:KNSMIN)
CHARACTER(LEN=10) :: CLPNMS, CLPNMC

! printings:
LOGICAL :: LLP1, LLP2
INTEGER(KIND=JPIM) :: IPRINTLEV

! distribution :
INTEGER(KIND=JPIM) :: ISHAPERECV(3), ISHAPESND(1)
INTEGER(KIND=JPIM) :: IOPROC, IPRGPNS, IPRTRW, IPRTRV
INTEGER(KIND=JPIM) :: IWSET(0:KNSMIN)

! miscellaneous:
INTEGER(KIND=JPIM) :: ID1, ID2, IREP, IM, INARI, IBUFLEN
CHARACTER(LEN=5) :: CLMODE='FINAL'
REAL(KIND=JPRB) :: ZMAX(0:KNSMIN), ZMAXRECV
LOGICAL :: LLSTOP(0:KNSMIN)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "setup_trans0.h"
#include "setup_trans.h"
#include "trans_inq.h"
#include "dilatb.h"

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUDIL',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*        1. Initialisations.
!            ----------------

!*        1.1 Initialisations

IULOUT=KOUTENV(1)    ! output logical unit
IPRINTLEV=KOUTENV(2) ! levels of printings
IOPROC=KOUTENV(3)    ! IO processor
LLP1 = (KOUTENV(4) == 1)
LLP2 = IPRINTLEV>=2 .AND. LLP1
IULMAT(1)=KOUTENV(5) ! dilatation matrix logical unit
IULMAT(0)=KOUTENV(6) ! contraction matrix logical unit
CLNAME(1)='MATDILA'
CLNAME(0)='MATCONT'
INARI=0
IF (LDIOPNM) THEN
  DO JM=0,KNSMIN
    WRITE(CLWAVE(JM),'(I5.5)') JM
  ENDDO
  WRITE(CLPNMS,'(''PNMS_'',I5.5)') KMYPROC
  WRITE(CLPNMC,'(''PNMC_'',I5.5)') KMYPROC
  IULPNMS=1
  DO WHILE (IULPNMS==6 .OR. IULPNMS==IULOUT .OR. IULPNMS==IULMAT(0) .OR.  &
   & IULPNMS==IULMAT(1))
    IULPNMS=IULPNMS+1
  ENDDO
  IULPNMC=1
  DO WHILE (IULPNMC==6 .OR. IULPNMC==IULOUT .OR. IULPNMC==IULMAT(0) .OR.  &
   & IULPNMC==IULMAT(1) .OR. IULPNMC==IULPNMS)
    IULPNMC=IULPNMC+1
  ENDDO
  IF (KMYPROC == 1) THEN
    WRITE(IULOUT,'('' IULPNMS = '',I4, '' IULPNMC = '',I4)') IULPNMS, IULPNMC
  ENDIF
ENDIF

CALL LFINMG(IPRINTLEV,IULOUT)

!         1.2 Main setup of spectral transforms

CALL FLUSH(IULOUT)
IPRTRV=1
IPRGPNS=KPROC
IPRTRW=KPROC

!         1.3 Legendre polynomials for high truncation KNSMAX.

CALL SETUP_TRANS0(KOUT=IULOUT,KERR=0,LDMPOFF=.FALSE., &
 & KPRGPNS=IPRGPNS,KPRGPEW=IPRTRV,KPRTRW=IPRTRW)
CALL SETUP_TRANS(KTMAX=KNSMAX,KSMAX=KNSMIN,KDGL=KDGLG,LDLINEAR_GRID=.TRUE., &
 & LDUSEFLT=.FALSE.,LDUSERPNM=.TRUE.,LDKEEPRPNM=.TRUE.,LDPNMONLY=.TRUE.)
CALL TRANS_INQ(KLEI3=IDGNH,KSPOLEGL=ISPOLEGC,KNUMP=INUMP)
ALLOCATE(ZPNMC(IDGNH,ISPOLEGC),IPMSC(0:KNSMAX),ZMU(2*IDGNH),ZW(2*IDGNH),IMYMS(INUMP))
CALL TRANS_INQ(PMU=ZMU,PGW=ZW,PRPNM=ZPNMC,KPMS=IPMSC,KMYMS=IMYMS)
CALL TRANS_END(CLMODE)

IF (LDIOPNM) THEN
  CALL LFIOUV(IREP,IULPNMC,.TRUE.,CLPNMC,'NEW',.TRUE.,LDIMST,KNIMES,INUMP,INARI)
  DO JM=1,INUMP
    IM=IMYMS(JM)
    ALLOCATE(ZROW(KNSMAX-IM+1,IDGNH))
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JGL,JS)
    DO JGL=1,IDGNH
      DO JS=1,KNSMAX-IM+1
        ZROW(JS,JGL)=ZPNMC(JGL,IPMSC(IM)-KNSMAX+KNSMIN+1+JS)
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
    CALL LFIECR(IREP,IULPNMC,CLWAVE(IM),ZROW,SIZE(ZROW))
    DEALLOCATE(ZROW)
  ENDDO
  DEALLOCATE(ZPNMC)
ENDIF

!         1.4 Legendre polynomials for low truncation KNSMIN.

CALL SETUP_TRANS0(KOUT=IULOUT,KERR=0,LDMPOFF=.FALSE., &
 & KPRGPNS=IPRGPNS,KPRGPEW=IPRTRV,KPRTRW=IPRTRW)
CALL SETUP_TRANS(KSMAX=KNSMIN,KDGL=KDGLG,LDLINEAR_GRID=.TRUE., &
 & LDUSEFLT=.FALSE.,LDUSERPNM=.TRUE.,LDKEEPRPNM=.TRUE.,PSTRET=PSTRET, &
 & LDPNMONLY=.TRUE.)
CALL TRANS_INQ(KLEI3=IDGLG,KSPOLEGL=ISPOLEGS)
ALLOCATE(ZPNMS(IDGLG,ISPOLEGS),IPMS(0:KNSMIN))
ALLOCATE(IUMPP(IPRTRW),IALLMS(KNSMIN+1),IPTRMS(IPRTRW))
CALL TRANS_INQ(PRPNM=ZPNMS,KPMS=IPMS,KUMPP=IUMPP, &
 & KALLMS=IALLMS(:),KPTRMS=IPTRMS(:))
CALL TRANS_END(CLMODE)

IF (LDIOPNM) THEN
  CALL LFIOUV(IREP,IULPNMS,.TRUE.,CLPNMS,'NEW',.TRUE.,LDIMST,KNIMES,INUMP,INARI)
  DO JM=1,INUMP
    IM=IMYMS(JM)
    ALLOCATE(ZROW(KNSMIN-IM+1,IDGLG))
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JGL,JS)
    DO JGL=1,IDGLG
      DO JS=1,KNSMIN-IM+1
        ZROW(JS,JGL)=ZPNMS(JGL,IPMS(IM)+1+JS)
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
    CALL LFIECR(IREP,IULPNMS,CLWAVE(IM),ZROW,SIZE(ZROW))
    DEALLOCATE(ZROW)
  ENDDO
  DEALLOCATE(ZPNMS)
ENDIF

IF (KMYPROC == 1) THEN
  WRITE(IULOUT,'('' IDGLG = '',I6, &
   & '' ISPOLEGS = '',I8,'' INUMP = '',I4)') IDGLG,ISPOLEGS,INUMP
  WRITE(IULOUT,'('' IDGNH = '',I6,'' ISPOLEGC = '',I8)') IDGNH,ISPOLEGC
  IF (KDGLG /= IDGLG) THEN
    WRITE(IULOUT,*) 'ERROR ON KDGLG, PROBABLY BECAUSE KDGNH IS ODD.'
    CALL ABOR1('SUDIL : NUMBER OF LATITUDES HAS BEEN REDEFINED.')
  ENDIF
ENDIF

IF (LLP2) THEN
  WRITE(IULOUT,*) ''
  WRITE(IULOUT,*) 'SUDIL: part 1 complete'
  WRITE(IULOUT,*) ''
  CALL FLUSH(IULOUT)
ENDIF

!     ------------------------------------------------------------------


!*        2. Compute and write out global matrixes
!            -------------------------------------

!         2.1 Various initializations

! Find which W-set for for each global wave
DO JSETW=1,IPRTRW
  DO JM=1,IUMPP(JSETW)
    IWSET(IALLMS(IPTRMS(JSETW)+JM-1))=JSETW
  ENDDO
ENDDO

!         2.2 Computation of map factor from the non-stretched sines of latitudes

ALLOCATE(ZMAPP(2*IDGNH))
CALL DILAT_MAPPING(PSTRET,ZMU(:),ZMAPP(:))

!         2.3 Computation, distribution and I/Os

! Prevent Mailbox overflow
LLSTOP(:)=.FALSE.
IF (KPROC > 1 .AND. KTESTIO == 1) THEN
  IF (IWSET(0) == IOPROC) THEN
    IBUFLEN=0
  ELSE
    IBUFLEN=(KNSMAX+1)*(KNSMIN+1)*2*JPRB*2/KPROC
  ENDIF
  DO JM=1,KNSMIN
    IF (IWSET(JM) /= IOPROC) THEN
      ID1=KNSMAX-JM+1
      ID2=KNSMIN-JM+1
      IBUFLEN=IBUFLEN+(ID1*ID2*2)*JPRB*2/KPROC
    ENDIF
    IF (IBUFLEN > KMBX) THEN
      LLSTOP(JM-1)=.TRUE.
      IBUFLEN=0
    ENDIF
  ENDDO
  IF (KMYPROC==1 .AND. ANY(LLSTOP(:))) THEN
    WRITE(IULOUT,*) 'PREVENTIVE MPI BARRIERS AT WAVE NUMBERS :'
    DO JM=0,KNSMIN
      IF (LLSTOP(JM)) WRITE(IULOUT,*) JM
    ENDDO
  ENDIF
ENDIF

DO JM=0,KNSMIN
  ID1=KNSMAX-JM+1
  ID2=KNSMIN-JM+1
  IF (IWSET(JM) == KMYPROC) THEN
    ALLOCATE(ZMATX(ID1,ID2,0:1))
    IF (LDIOPNM) THEN
      ALLOCATE(ZROW(KNSMIN-JM+1,IDGLG))
      CALL LFILEC(IREP,IULPNMS,CLWAVE(JM),ZROW,SIZE(ZROW))
      ALLOCATE(ZPNMS(IDGLG,KNSMIN-JM+1))
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JGL,JS)
      DO JS=1,KNSMIN-JM+1
        DO JGL=1,IDGLG
          ZPNMS(JGL,JS)=ZROW(JS,JGL)
        ENDDO
      ENDDO
!$OMP END PARALLEL DO
      DEALLOCATE(ZROW)
      ALLOCATE(ZROW(KNSMAX-JM+1,IDGNH))
      CALL LFILEC(IREP,IULPNMC,CLWAVE(JM),ZROW,SIZE(ZROW))
      ALLOCATE(ZPNMC(IDGNH,KNSMAX-JM+1))
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JGL,JS)
      DO JS=1,KNSMAX-JM+1
        DO JGL=1,IDGNH
          ZPNMC(JGL,JS)=ZROW(JS,JGL)
        ENDDO
      ENDDO
!$OMP END PARALLEL DO
      DEALLOCATE(ZROW)
      CALL DILAT_CALC(JM,KNSMAX,KNSMIN,IDGNH,ZPNMS(:,:), &
       & ZW(1:IDGNH),ZMAPP,ZPNMC(:,:),ZMATX(:,:,0),ZMATX(:,:,1))
      DEALLOCATE(ZPNMS)
      DEALLOCATE(ZPNMC)
    ELSE
      CALL DILAT_CALC(JM,KNSMAX,KNSMIN,IDGNH,ZPNMS(:,IPMS(JM)+2), &
       & ZW(1:IDGNH),ZMAPP,ZPNMC(:,IPMSC(JM)-KNSMAX+KNSMIN+2),ZMATX(:,:,0), &
       & ZMATX(:,:,1))
    ENDIF
    IF (KTEST==2 .OR. (KTEST==1 .AND. JM==0)) THEN
      CALL DILAT_DEVIATION(ZMATX(:,:,0),ZMATX(:,:,1),ZMAX(JM))
    ENDIF
    IF (KTESTIO == 1) THEN
      IF (KMYPROC /= IOPROC) THEN
        ISHAPESND(1)=SIZE(ZMATX)
!       write(0,*), 'KMYPROC=',KMYPROC,' sends to ',IOPROC, 'wave ',JM
        CALL MPL_SEND(RESHAPE(ZMATX,ISHAPESND),KDEST=IOPROC,KTAG=KTAG+2*(JM+1), &
         & CDSTRING='SUDIL:')
      ELSE
!       write(0,*), 'KMYPROC=',KMYPROC,' writes ',IWSET(JM), 'wave ',JM
        CALL DILATB(JM,KNSMAX,KNSMIN,KNSLIM,IULMAT,LDOPT_NSLIM,ZMATX, &
         & CLNAME,PSTRET,LDIMST,KNIMES,KFACTM,IULOUT)
      ENDIF
    ENDIF
    DEALLOCATE(ZMATX)
  ELSE
    IF (KMYPROC == IOPROC .AND. KTESTIO == 1) THEN
      ISHAPERECV(1)=ID1
      ISHAPERECV(2)=ID2
      ISHAPERECV(3)=2
      ALLOCATE(ZRECV(PRODUCT(ISHAPERECV)))
!     write(0,*), 'KMYPROC=',KMYPROC,' recv from ',IWSET(JM), 'wave ',JM
      CALL MPL_RECV(ZRECV,KSOURCE=IWSET(JM),KTAG=KTAG+2*(JM+1),CDSTRING='SUDIL:')
!     write(0,*), 'KMYPROC=',KMYPROC,' recv OK ',IWSET(JM), 'wave ',JM
      CALL DILATB(JM,KNSMAX,KNSMIN,KNSLIM,IULMAT,LDOPT_NSLIM,RESHAPE(ZRECV,ISHAPERECV), &
       & CLNAME,PSTRET,LDIMST,KNIMES,KFACTM,IULOUT)
!     write(0,*), 'KMYPROC=',KMYPROC,' writes ',IWSET(JM), 'wave ',JM
      DEALLOCATE(ZRECV)
    ENDIF
  ENDIF
!  IF (kmyproc==1 .AND.LLSTOP(JM)) write(0,*) 'barrier ',jm
  IF (LLSTOP(JM)) CALL MPL_BARRIER(CDSTRING='SUDIL:')
ENDDO

IF (.NOT.LDIOPNM) THEN
  DEALLOCATE(ZPNMS)
  DEALLOCATE(ZPNMC)
ENDIF

IF (LLP2) THEN
  WRITE(IULOUT,*) ''
  WRITE(IULOUT,*) 'SUDIL: part 3 complete (dil/cont matrices have been computed and written) '
  WRITE(IULOUT,*) ''
  CALL FLUSH(IULOUT)
ENDIF

!*        3. Close files
!            -----------

IF (LDIOPNM) THEN
  CALL LFIFER(IREP,IULPNMS,'DELETE')
  CALL LFIFER(IREP,IULPNMC,'DELETE')
ENDIF
IF (KMYPROC == IOPROC .AND. KTESTIO == 1) THEN
  DO JI=0,1
    CALL LFIFER(IREP,IULMAT(JI),'KEEP')
  ENDDO
ENDIF

!*        4. Final matrixes test
!            -------------------

CALL MPL_BARRIER(CDSTRING='SUDIL:')

IF (KTEST==2) THEN
  CALL DILAT_CONTROL(KMYPROC,IOPROC,IWSET(0:KNSMIN),IULOUT,ZMAX(0:KNSMIN))
ELSEIF (KTEST==1) THEN
  CALL DILAT_CONTROL(KMYPROC,IOPROC,IWSET(0:0),IULOUT,ZMAX(0:0))
ENDIF

IF (LLP2) THEN
  WRITE(IULOUT,*) ''
  WRITE(IULOUT,*) 'SUDIL: part 4 complete (dil/cont matrices have been tested and files closed) '
  WRITE(IULOUT,*) ''
  CALL FLUSH(IULOUT)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUDIL',1,ZHOOK_HANDLE)
END SUBROUTINE SUDIL
