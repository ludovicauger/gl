SUBROUTINE SUDIL(KNSMAX,KNSMIN,KNSLIM,KDGLG,KDGNH,KPROC,KMYPROC,KOUTENV,PSTRET,&
 & LDIMST,KNIMES,KFACTM,KTAG,P_DLMU,PW,LDOPT_NSLIM,LDOPT_PNM,LD_PERLAT,KTEST)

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
!            KDGNH        - KDGLG/2                                           (input)
!            KPROC        - Number of processors                              (input)
!            KMYPROC      - My processor                                      (input)
!            KOUTENV      - Contains output environment variables             (input)
!            PSTRET       - Stretching factor                                 (input)
!            LDIMST       - Option of statistics prints when closing          (input)
!                            files containing dilatation matrices.
!            KNIMES       - Mail level for this file.                         (input)
!            KFACTM       - Multiplication factor for this file.              (input)
!            KTAG         - Tag for communications.                           (input)
!            P_DLMU       - Gaussian latitudes                                (input)
!            PW           - Gaussian weights                                  (input)
!            LDOPT_NSLIM  - Controls optimisations to write WNUC articles     (input)
!            LDOPT_PNM    - Calls SUPLIC instead of SUPLIS to make PNM        (input)
!            LD_PERLAT    - T: do send/recv communications latitude per       (input)
!                           latitude to reduce volume of data in mailbox,
!                           if KPROC>1.
!            KTEST        - For testing in DILATB                             (input)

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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE PARKIND2  ,ONLY : JPRH

USE MPL_MODULE

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KNSMAX
INTEGER(KIND=JPIM),INTENT(IN) :: KNSMIN
INTEGER(KIND=JPIM),INTENT(IN) :: KNSLIM
INTEGER(KIND=JPIM),INTENT(IN) :: KDGLG
INTEGER(KIND=JPIM),INTENT(IN) :: KDGNH
INTEGER(KIND=JPIM),INTENT(IN) :: KPROC
INTEGER(KIND=JPIM),INTENT(IN) :: KMYPROC
INTEGER(KIND=JPIM),INTENT(IN) :: KOUTENV(6)
REAL(KIND=JPRB),   INTENT(IN) :: PSTRET
LOGICAL,           INTENT(IN) :: LDIMST
INTEGER(KIND=JPIM),INTENT(IN) :: KNIMES
INTEGER(KIND=JPIM),INTENT(IN) :: KFACTM
INTEGER(KIND=JPIM),INTENT(IN) :: KTAG
REAL(KIND=JPRH),   INTENT(IN) :: P_DLMU(KDGLG)
REAL(KIND=JPRB),   INTENT(IN) :: PW(KDGLG)
LOGICAL,           INTENT(IN) :: LDOPT_NSLIM
LOGICAL,           INTENT(IN) :: LDOPT_PNM
LOGICAL,           INTENT(IN) :: LD_PERLAT
INTEGER(KIND=JPIM),INTENT(IN) :: KTEST

!     ------------------------------------------------------------------

! Geometry:
REAL(KIND=JPRH) :: Z_DLMU(KDGLG),Z_DLSINTA(KDGLG)
REAL(KIND=JPRB) :: ZW(KDGLG)
REAL(KIND=JPRB) :: ZMAPP(KDGLG)
REAL(KIND=JPRH) :: Z_DLSINE,Z_DLTAN
REAL(KIND=JPRH),ALLOCATABLE :: Z_DLMUL(:),Z_DLSINTAL(:),ZWL(:)

! Splitting latitudes among nodes:
INTEGER(KIND=JPIM) :: IDGNHX
INTEGER(KIND=JPIM) :: IDGNHL0(KPROC)
INTEGER(KIND=JPIM) :: IDGNHL
INTEGER(KIND=JPIM) :: IDGLL
INTEGER(KIND=JPIM) :: IPROCGL(KDGLG)
INTEGER(KIND=JPIM) :: IGLG(KDGLG)
INTEGER(KIND=JPIM) :: IGLG0(KDGLG,KPROC)

! Splitting zonal wavenumbers among nodes:

INTEGER(KIND=JPIM) :: INASM0(0:KNSMIN)
INTEGER(KIND=JPIM) :: INPROCM(0:KNSMIN)
INTEGER(KIND=JPIM) :: INUMPP(KPROC)
INTEGER(KIND=JPIM) :: INUMPS
INTEGER(KIND=JPIM) :: INUMPSX
INTEGER(KIND=JPIM) :: IMYMS(KNSMIN+1)
INTEGER(KIND=JPIM) :: IRDEBSL(KNSMIN+2)
INTEGER(KIND=JPIM) :: IRDEBCL(KNSMIN+2)
INTEGER(KIND=JPIM) :: IIRDEBSL(0:KNSMIN+1)
INTEGER(KIND=JPIM) :: IIRDEBCL(0:KNSMIN+1)

! Indices and dimensions for some PNM:
INTEGER(KIND=JPIM) :: IRDEBS(0:KNSMIN+1) ! the address of ZPNMS(n,m) entering DILAT is ZPNMS(.,IRDEBS(m)+KNSMIN-n).
INTEGER(KIND=JPIM) :: IRDEBC(0:KNSMIN+1) ! the address of ZPNMC(n,m) entering DILAT is ZPNMC(.,IRDEBC(m)+KNSMAX-n).
INTEGER(KIND=JPIM) :: IPNMS              ! number of coefficients per latitude in ZPNMS
INTEGER(KIND=JPIM) :: IPNMC              ! number of coefficients per latitude in ZPNMC
INTEGER(KIND=JPIM) :: IPNMSL             ! local version of IPNMS
INTEGER(KIND=JPIM) :: IPNMCL             ! local version of IPNMC

! Output of SUPLIS but not used elsewhere:
REAL(KIND=JPRH) :: Z_DLPNMS(0:KNSMIN,0:KNSMIN),Z_DLAS(0:KNSMIN),Z_DLIS(0:KNSMIN)
REAL(KIND=JPRH) :: Z_DLPNMC(0:KNSMAX,0:KNSMAX),Z_DLAC(0:KNSMAX),Z_DLIC(0:KNSMAX)
! Inout of SUPLIC but not used elsewhere:
REAL(KIND=JPRH) :: Z_DLXS(0:KNSMIN,6),Z_DLYS(0:KNSMIN,0:KNSMIN,3)
REAL(KIND=JPRH) :: Z_DLXC(0:KNSMAX,6),Z_DLYC(0:KNSMAX,0:KNSMAX,3)

! Legendre polynomials:
REAL(KIND=JPRB), ALLOCATABLE :: ZPNMS(:,:) ! PNM for small truncation KNSMIN
REAL(KIND=JPRB), ALLOCATABLE :: ZPNMC(:,:) ! PNM for large truncation KNSMAX
REAL(KIND=JPRB), ALLOCATABLE :: ZPNMS_IN(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPNMC_IN(:,:)

! Output matrices:
REAL(KIND=JPRB),ALLOCATABLE :: ZALPHA(:,:),ZBETA(:,:)

! loop indices:
INTEGER(KIND=JPIM) :: JGL, JM, JN, JMLOC, JGLLOC

! for LFI software:
INTEGER(KIND=JPIM) :: IERR, INAR, INARI, IRP

! output logical units:
INTEGER(KIND=JPIM) :: IULOUT,IULDILA,IULCONT

! printings:
LOGICAL :: LLP1, LLP2

! miscellaneous:
INTEGER(KIND=JPIM) :: IMGLO, IGLS, ISE, IGLGLO, ITYP, ID1, ID2, IOPROC, IPRINTLEV
INTEGER(KIND=JPIM), PARAMETER :: JPKD=KIND(Z_DLMU)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

INTERFACE
#include "dilat.h"
#include "dilatb.h"
#include "sump_dila.h"
#include "sump_dilb.h"
#include "suplis.h"
#include "suplic.h"
#include "trltom_dil.h"
END INTERFACE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUDIL',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*        1. Initialisations.
!            ----------------

IF (KPROC > 1) CALL MPL_BARRIER(CDSTRING='SUDIL:')

!*        1.1 Simple initialisations, checkings.

IULOUT=KOUTENV(1)    ! output logical unit
IPRINTLEV=KOUTENV(2) ! levels of printings
IOPROC=KOUTENV(3)    ! IO processor
LLP1 = (KOUTENV(4) == 1)
LLP2 = IPRINTLEV>=2 .AND. (KOUTENV(4) == 1)
IULDILA=KOUTENV(5)   ! dilatation matrix logical unit
IULCONT=KOUTENV(6)   ! contraction matrix logical unit

! * Checkings.
IERR=0
IF (KDGLG /= 2*KDGNH) IERR=IERR+1

IF (IERR > 0) THEN
  IF (LLP1) THEN
    WRITE(IULOUT,*) ' SUDIL: in configuration 911, the following'
    WRITE(IULOUT,*) '  conditions must be fulfilled: KDGLG=2*KDGNH'
  ENDIF
  CALL ABOR1(' SUDIL: KDGLG and KDGNH inconsistent')
ENDIF

!*        1.2 Split latitudes among nodes.

IF (KPROC > 1) THEN
  CALL SUMP_DILA(KDGLG,KDGNH,KPROC,KMYPROC,KOUTENV,&
   & IDGNHX,IDGNHL0,IDGNHL,IDGLL,IPROCGL,IGLG,IGLG0)
ENDIF

!         1.3 Split zonal wavenumbers (m=0 to KNSMIN) among nodes.
!             Compute local versions IRDEBSL, IRDEBCL, IPNMSL, IPNMCL.

IF (KPROC > 1) THEN
  ! split zonal wavenumbers among nodes.
  CALL SUMP_DILB(KNSMIN,KNSMAX,KPROC,KMYPROC,KOUTENV, &
   & INASM0,INPROCM,INUMPP,INUMPS,INUMPSX,IMYMS, &
   & IRDEBSL,IRDEBCL,IPNMSL,IPNMCL)
ENDIF

!         1.4 IRDEBS, IRDEBC, IPNMS, IPNMC.

DO JM=0,KNSMIN+1
  IRDEBC(JM)=1+(KNSMAX+1)*(KNSMAX+2)/2-(KNSMAX+1-JM)*(KNSMAX+2-JM)/2
  IRDEBS(JM)=1+(KNSMIN+1)*(KNSMIN+2)/2-(KNSMIN+1-JM)*(KNSMIN+2-JM)/2
ENDDO
IPNMC=(KNSMIN+1)*(KNSMIN+2)/2+(KNSMAX-KNSMIN)*(KNSMIN+1)
IPNMS=(KNSMIN+1)*(KNSMIN+2)/2
IF ((IRDEBS(KNSMIN+1)-1) /= IPNMS) CALL ABOR1(' SUDIL: IRDEBS and IPNMS not consistent!')
IF ((IRDEBC(KNSMIN+1)-1) /= IPNMC) CALL ABOR1(' SUDIL: IRDEBC and IPNMC not consistent!')

!         1.6 Z_DLSINTA, Z_DLMU and ZW.

Z_DLTAN=(1.0_JPRB-REAL(PSTRET,JPKD)**2)/(1.0_JPRB+REAL(PSTRET,JPKD)**2)
Z_DLMU(1:KDGLG)=P_DLMU(1:KDGLG)
ZW(1:KDGLG)=PW(1:KDGLG)
DO JGL=1,KDGNH
  Z_DLSINTA(JGL)=(Z_DLTAN+Z_DLMU(JGL))/(1.0_JPRB+Z_DLTAN*Z_DLMU(JGL))
ENDDO
DO JGL=1,KDGNH
  IGLS=2*KDGNH-JGL+1
  Z_DLSINTA(IGLS)=(Z_DLTAN-Z_DLMU(JGL))/(1.0_JPRB-Z_DLTAN*Z_DLMU(JGL))
ENDDO

!         1.7 ZMAPP.

Z_DLSINE=2.0_JPRB*REAL(PSTRET,JPKD)/(1.0_JPRB+REAL(PSTRET,JPKD)**2)
DO JGL=1,KDGNH
  ZMAPP(JGL)=REAL((Z_DLSINE/(1.0_JPRB+Z_DLTAN*P_DLMU(JGL)))**2,JPRB)
ENDDO
DO JGL=1,KDGNH
  IGLS=2*KDGNH-JGL+1
  ZMAPP(IGLS)=REAL((Z_DLSINE/(1.0_JPRB-Z_DLTAN*P_DLMU(JGL)))**2,JPRB)
ENDDO

IF (KPROC > 1) CALL MPL_BARRIER(CDSTRING='SUDIL:')

IF (LLP2) THEN
  WRITE(IULOUT,*) ''
  WRITE(IULOUT,*) 'SUDIL: part 1 complete'
  WRITE(IULOUT,*) ''
  CALL FLUSH(IULOUT)
ENDIF

!     ------------------------------------------------------------------

!*        3. Computes Legendre polynomials.
!            ------------------------------

!         3.1 Computation of Legendre polynomials for truncation KNSMIN.

IF (KPROC > 1) THEN

  ALLOCATE(Z_DLMUL(IDGLL))
  ALLOCATE(ZWL(IDGLL))
  ALLOCATE(Z_DLSINTAL(IDGLL))
  ALLOCATE(ZPNMS_IN(IDGLL,IPNMS))

  DO JGLLOC=1,IDGLL
    IGLGLO=IGLG(JGLLOC)
    Z_DLMUL(JGLLOC)=Z_DLMU(IGLGLO)
    ZWL(JGLLOC)=ZW(IGLGLO)
    Z_DLSINTAL(JGLLOC)=Z_DLSINTA(IGLGLO)
  ENDDO

  IF (LDOPT_PNM) THEN
    CALL SUPLIC(KNSMIN,KNSMIN,IDGLL,.TRUE.,Z_DLSINTAL,Z_DLXS,Z_DLYS,ZPNMS_IN)
  ELSE
    CALL SUPLIS(KNSMIN,KNSMIN,IDGLL,Z_DLSINTAL,ZPNMS_IN,Z_DLPNMS,Z_DLAS,Z_DLIS)
  ENDIF

  DEALLOCATE(Z_DLSINTAL)

ELSE

  ALLOCATE(ZPNMS(KDGLG,IPNMS))
  IF (LDOPT_PNM) THEN
    CALL SUPLIC(KNSMIN,KNSMIN,KDGLG,.TRUE.,Z_DLSINTA,Z_DLXS,Z_DLYS,ZPNMS)
  ELSE
    CALL SUPLIS(KNSMIN,KNSMIN,KDGLG,Z_DLSINTA,ZPNMS,Z_DLPNMS,Z_DLAS,Z_DLIS)
  ENDIF

ENDIF

!         3.2 Computation of Legendre polynomials for truncation KNSMAX,
!             then multiplication by Gauss weights.

IF (KPROC > 1) THEN

  ALLOCATE(ZPNMC_IN(IDGNHL,IPNMC))
  IF (LDOPT_PNM) THEN
    CALL SUPLIC(KNSMIN,KNSMAX,IDGNHL,.TRUE.,Z_DLMUL,Z_DLXC,Z_DLYC,ZPNMC_IN)
  ELSE
    CALL SUPLIS(KNSMIN,KNSMAX,IDGNHL,Z_DLMUL,ZPNMC_IN,Z_DLPNMC,Z_DLAC,Z_DLIC)
  ENDIF

  ISE=0
  DO JM=0,KNSMIN
    DO JN=KNSMAX,JM,-1
      ISE=ISE+1
      DO JGLLOC=1,IDGNHL
        ZPNMC_IN(JGLLOC,ISE)=ZPNMC_IN(JGLLOC,ISE)*ZWL(JGLLOC)
      ENDDO
    ENDDO
  ENDDO

  DEALLOCATE(Z_DLMUL)
  DEALLOCATE(ZWL)

ELSE

  ALLOCATE(ZPNMC(KDGNH,IPNMC))
  IF (LDOPT_PNM) THEN
    CALL SUPLIC(KNSMIN,KNSMAX,KDGNH,.TRUE.,Z_DLMU,Z_DLXC,Z_DLYC,ZPNMC)
  ELSE
    CALL SUPLIS(KNSMIN,KNSMAX,KDGNH,Z_DLMU,ZPNMC,Z_DLPNMC,Z_DLAC,Z_DLIC)
  ENDIF

  ISE=0
  DO JM=0,KNSMIN
    DO JN=KNSMAX,JM,-1
      ISE=ISE+1
      DO JGL=1,KDGNH
        ZPNMC(JGL,ISE)=ZPNMC(JGL,ISE)*ZW(JGL)
      ENDDO
    ENDDO
  ENDDO

ENDIF

!         3.3 Transposition of PNM for truncation KNSMIN.

IF (KPROC > 1) THEN

  ALLOCATE(ZPNMS(KDGLG,IPNMSL))

  ITYP=2
  CALL TRLTOM_DIL(KDGLG,IDGLL,KNSMIN,KPROC,KMYPROC,INUMPS,ITYP,&
   & IPNMS,IPNMSL,KTAG,IRDEBS,INPROCM,IMYMS,IGLG,IGLG0,IDGNHL0,LD_PERLAT,&
   & ZPNMS_IN,ZPNMS)

  DEALLOCATE(ZPNMS_IN)

ENDIF

!         3.4 Transposition of PNM for truncation KNSMAX.

IF (KPROC > 1) THEN

  ALLOCATE(ZPNMC(KDGNH,IPNMCL))

  ITYP=1
  CALL TRLTOM_DIL(KDGNH,IDGNHL,KNSMIN,KPROC,KMYPROC,INUMPS,ITYP,&
   & IPNMC,IPNMCL,KTAG,IRDEBC,INPROCM,IMYMS,IGLG,IGLG0,IDGNHL0,LD_PERLAT,&
   & ZPNMC_IN,ZPNMC)

  DEALLOCATE(ZPNMC_IN)

ENDIF

IF (KPROC > 1) CALL MPL_BARRIER(CDSTRING='SUDIL:')

IF (LLP2) THEN
  WRITE(IULOUT,*) ''
  WRITE(IULOUT,*) 'SUDIL: part 3 complete (PNM have been computed) '
  WRITE(IULOUT,*) ''
  CALL FLUSH(IULOUT)
ENDIF

!     ------------------------------------------------------------------

!*        4. Open LFI files for matrices.
!            ----------------------------

IF ((KPROC == 1) .OR. (KPROC > 1 .AND. KMYPROC == IOPROC)) THEN

  IRP=0
  INARI=0
  IF (KNSLIM < KNSMAX .AND. .NOT.LDOPT_NSLIM) THEN
    INAR=2*(KNSMIN+1)
  ELSE
    INAR=KNSMIN+1
  ENDIF
  CALL LFIAFM(IRP,IULDILA,KFACTM)
  CALL LFIOUV(IRP,IULDILA,.TRUE.,'MATDILA','NEW',.TRUE.,LDIMST,KNIMES,INAR,INARI)
  CALL LFIAFM(IRP,IULCONT,KFACTM)
  CALL LFIOUV(IRP,IULCONT,.TRUE.,'MATCONT','NEW',.TRUE.,LDIMST,KNIMES,INAR,INARI)

  ! Auto-documentation :
  CALL LFIINTECR(IRP,IULDILA,'NSMIN',KNSMIN,1)
  CALL LFIINTECR(IRP,IULDILA,'NSMAX',KNSMAX,1)
  IF (KNSLIM <= KNSMAX) CALL LFIINTECR(IRP,IULDILA,'NSLIM',KNSLIM,1)
  CALL LFIECR(IRP,IULDILA,'RSTRET',PSTRET,1)
  CALL LFIINTECR(IRP,IULCONT,'NSMIN',KNSMIN,1)
  CALL LFIINTECR(IRP,IULCONT,'NSMAX',KNSMAX,1)
  IF (KNSLIM <= KNSMAX) CALL LFIINTECR(IRP,IULCONT,'NSLIM',KNSLIM,1)
  CALL LFIECR(IRP,IULCONT,'RSTRET',PSTRET,1)

ENDIF

IF (KPROC > 1) CALL MPL_BARRIER(CDSTRING='SUDIL:')

IF (LLP2) THEN
  WRITE(IULOUT,*) ''
  WRITE(IULOUT,*) 'SUDIL: part 4 complete (LFI files for dil/cont matrices are open) '
  WRITE(IULOUT,*) ''
  CALL FLUSH(IULOUT)
ENDIF

!     ------------------------------------------------------------------

!*        5. Computes matrix.
!            ----------------

!         5.3 Compute dilatation/contraction matrices,
!             send them to the main processor,
!             and write them on LFI files.

!         5.3.1 Case kproc=1.

IF (KPROC == 1) THEN

  DO JM=0,KNSMIN
    ALLOCATE(ZALPHA(KNSMAX-JM+1,KNSMIN-JM+1))
    ALLOCATE(ZBETA(KNSMAX-JM+1,KNSMIN-JM+1))
    CALL DILAT(JM,KNSMAX,KNSMIN,&
     & KDGNH,ZPNMS(1,IRDEBS(JM)),ZMAPP,ZPNMC(1,IRDEBC(JM)),&
     & ZALPHA,ZBETA)
    CALL DILATB(JM,KNSMAX,KNSMIN,KNSLIM,&
     & IULDILA,IULCONT,IULOUT,KTEST,LDOPT_NSLIM,ZALPHA,ZBETA)
    DEALLOCATE(ZALPHA)
    DEALLOCATE(ZBETA)
  ENDDO

ENDIF

!         5.3.2 Case kproc>1 and kmyproc /= ioproc.

! The current processor computes ZALPHA and ZBETA for the DM-local
! zonal wavenumbers 1 to INUMPS and sends them to the processor IOPROC.

IF (KPROC > 1 .AND. KMYPROC /= IOPROC) THEN

  DO JMLOC=1,INUMPS
    IMGLO=IMYMS(JMLOC)
    ALLOCATE(ZALPHA(KNSMAX-IMGLO+1,KNSMIN-IMGLO+1))
    ALLOCATE(ZBETA(KNSMAX-IMGLO+1,KNSMIN-IMGLO+1))
    ID1=KNSMAX-IMGLO+1
    ID2=KNSMIN-IMGLO+1
    CALL DILAT(IMGLO,KNSMAX,KNSMIN,&
     & KDGNH,ZPNMS(1,IRDEBSL(JMLOC)),ZMAPP,ZPNMC(1,IRDEBCL(JMLOC)),&
     & ZALPHA,ZBETA)
    CALL MPL_SEND(ZALPHA(1:ID1,1:ID2),KDEST=IOPROC,&
     & KTAG=KTAG+2*(IMGLO+1),CDSTRING='SUDIL:')
    CALL MPL_SEND(ZBETA(1:ID1,1:ID2),KDEST=IOPROC,&
     & KTAG=KTAG+2*(IMGLO+1)-1,CDSTRING='SUDIL:')
    DEALLOCATE(ZALPHA)
    DEALLOCATE(ZBETA)
    CALL MPL_BARRIER(CDSTRING='SUDIL:')
  ENDDO
  DO JMLOC=INUMPS+1,INUMPSX
    CALL MPL_BARRIER(CDSTRING='SUDIL:')
  ENDDO

ENDIF

!         5.3.3 Case kproc>1 and kmyproc = ioproc.

! The current processor computes ZALPHA and ZBETA for the DM-local
! zonal wavenumbers 1 to INUMPS and receives the ZALPHA and ZBETA
! computed by the other processors.
! All the ZALPHA and ZBETA are written on LFI files by this processor.

IF (KPROC > 1 .AND. KMYPROC == IOPROC) THEN

  DO JMLOC=1,INUMPS
    IMGLO=IMYMS(JMLOC)
    IIRDEBSL(IMGLO)=IRDEBSL(JMLOC)
    IIRDEBCL(IMGLO)=IRDEBCL(JMLOC)
  ENDDO

  DO JM=0,KNSMIN

    ALLOCATE(ZALPHA(KNSMAX-JM+1,KNSMIN-JM+1))
    ALLOCATE(ZBETA(KNSMAX-JM+1,KNSMIN-JM+1))
    ID1=KNSMAX-JM+1
    ID2=KNSMIN-JM+1
    IF (INPROCM(JM) == IOPROC) THEN
      CALL DILAT(JM,KNSMAX,KNSMIN,&
       & KDGNH,ZPNMS(1,IIRDEBSL(JM)),ZMAPP,ZPNMC(1,IIRDEBCL(JM)),&
       & ZALPHA,ZBETA)
    ELSE
      CALL MPL_RECV(ZALPHA(1:ID1,1:ID2),KSOURCE=INPROCM(JM),&
       & KTAG=KTAG+2*(JM+1),CDSTRING='SUDIL:')
      CALL MPL_RECV(ZBETA(1:ID1,1:ID2),KSOURCE=INPROCM(JM),&
       & KTAG=KTAG+2*(JM+1)-1,CDSTRING='SUDIL:')
    ENDIF
    CALL DILATB(JM,KNSMAX,KNSMIN,KNSLIM,&
     & IULDILA,IULCONT,IULOUT,KTEST,LDOPT_NSLIM,ZALPHA,ZBETA)
    DEALLOCATE(ZALPHA)
    DEALLOCATE(ZBETA)
    IF (MOD(JM+1,KPROC) == 0) CALL MPL_BARRIER(CDSTRING='SUDIL:')

  ENDDO

  IF(MOD(KNSMIN+1,KPROC) /= 0) CALL MPL_BARRIER(CDSTRING='SUDIL:')

ENDIF

!         5.4 Deallocate the PNM arrays.

DEALLOCATE(ZPNMS)
DEALLOCATE(ZPNMC)

IF (KPROC > 1) CALL MPL_BARRIER(CDSTRING='SUDIL:')

IF (LLP2) THEN
  WRITE(IULOUT,*) ''
  WRITE(IULOUT,*) 'SUDIL: part 5 complete (dil/cont matrices have been computed and written) '
  WRITE(IULOUT,*) ''
  CALL FLUSH(IULOUT)
ENDIF

!     ------------------------------------------------------------------

!*        6. Close LFI files.
!            ---- -----------

IF ((KPROC == 1) .OR. (KPROC > 1 .AND. KMYPROC == IOPROC)) THEN
  CALL LFIFER(IRP,IULDILA,'KEEP')
  CALL LFIFER(IRP,IULCONT,'KEEP')
ENDIF

IF (KPROC > 1) CALL MPL_BARRIER(CDSTRING='SUDIL:')

IF (LLP2) THEN
  WRITE(IULOUT,*) ''
  WRITE(IULOUT,*) 'SUDIL: part 6 complete (LFI files have been closed) '
  WRITE(IULOUT,*) ''
  CALL FLUSH(IULOUT)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUDIL',1,ZHOOK_HANDLE)
END SUBROUTINE SUDIL

