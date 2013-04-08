SUBROUTINE SUDIL_IO(KNSMAX,KNSMIN,KNSLIM,KDGLG,KDGNH,KREG,KPROC,KMYPROC,KOUTENV,PSTRET,&
 & LDIMST,KNIMES,KFACTM,KTAG,P_DLMU,PW,LDOPT_NSLIM,LDOPT_PNM,KTEST)

!**** *SUDIL_IO* - Manage computation of dilatation matrix.

!      Purpose.
!      --------
!           Prepares and manage the computation of the dilatation
!           matrix used in the Schmidt transform.
!           Version storing intermediate PNM in a file.

!**    Interface.
!      ----------
!         *CALL *SUDIL_IO*

!      Explicit arguments.
!      -------------------
!            KNSMAX       - Larger truncation                                 (input)
!            KNSMIN       - Smaller truncation                                (input)
!            KNSLIM       - Intermediate truncation for optimisations         (input)
!            KDGLG        - Number of latitudes (must be an even number)      (input)
!            KDGNH        - KDGLG/2                                           (input)
!            KREG         - Number of regions                                 (input)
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
!         Michel Rochas, DMN: original SUDIL (janv 1991).
!         Karim YESSAD, after SUDIL (march 2013).

!      Modifications.
!      --------------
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
INTEGER(KIND=JPIM),INTENT(IN) :: KREG
INTEGER(KIND=JPIM),INTENT(IN) :: KPROC
INTEGER(KIND=JPIM),INTENT(IN) :: KMYPROC
INTEGER(KIND=JPIM),INTENT(IN) :: KOUTENV(8)
REAL(KIND=JPRB),   INTENT(IN) :: PSTRET
LOGICAL,           INTENT(IN) :: LDIMST
INTEGER(KIND=JPIM),INTENT(IN) :: KNIMES
INTEGER(KIND=JPIM),INTENT(IN) :: KFACTM
INTEGER(KIND=JPIM),INTENT(IN) :: KTAG
REAL(KIND=JPRH),   INTENT(IN) :: P_DLMU(KDGLG)
REAL(KIND=JPRB),   INTENT(IN) :: PW(KDGLG)
LOGICAL,           INTENT(IN) :: LDOPT_NSLIM
LOGICAL,           INTENT(IN) :: LDOPT_PNM
INTEGER(KIND=JPIM),INTENT(IN) :: KTEST

!     ------------------------------------------------------------------

! Geometry:
REAL(KIND=JPRH) :: Z_DLMU(KDGLG/KREG+2,KREG),Z_DLSINTA(KDGLG/KREG+2,KREG)
REAL(KIND=JPRB) :: ZW(KDGLG/KREG+2,KREG)
REAL(KIND=JPRB) :: ZMAPP(KDGLG)
REAL(KIND=JPRH) :: Z_DLSINE,Z_DLTAN

! Splitting latitudes among regions:
INTEGER(KIND=JPIM) :: IREGL           ! region index for latitudes
INTEGER(KIND=JPIM) :: II
INTEGER(KIND=JPIM) :: IDGNH_REGX      ! maximum possible NOR.HEM number of lat per region
INTEGER(KIND=JPIM) :: IDGNH_REG(KREG) ! actual NOR.HEM number of lat for each region
INTEGER(KIND=JPIM) :: IREGLT(KDGNH)   ! ireglt(lat): rank of the region which contains latitude "lat"
INTEGER(KIND=JPIM) :: IGL_REGI(KDGNH) ! igl_regi(lat): "regional rank" of latitude "lat"
INTEGER(KIND=JPIM) :: IGL_REG(KDGLG/KREG+2,KREG) ! igl_reg(regional rank of lat, region) = latitude "lat"

! Splitting zonal wavenumbers among regions:
INTEGER(KIND=JPIM) :: IREGM            ! region index for zonal wavenumbers
INTEGER(KIND=JPIM) :: IDM_REGX         ! maximum possible number of zonal wavenumbers per region
INTEGER(KIND=JPIM) :: IDM_REG(KREG)    ! actual number of zonal wavenumbers for each region
INTEGER(KIND=JPIM) :: IREGMT(0:KNSMIN) ! iregmt(m): rank of the region which contains zonal wavenumber "m"
INTEGER(KIND=JPIM) :: IM_REG((KNSMIN+1)/KREG+2,KREG) ! im_reg(regional rank of m, region) = m
INTEGER(KIND=JPIM) :: IREGML(KREG)     ! region index for zonal wavenumbers: DM-local version

! Splitting regions among processors:
INTEGER(KIND=JPIM) :: IPROC(KREG)      ! iproc(jregm): processor which deals with region "jregm"
INTEGER(KIND=JPIM) :: IPROM            ! processor index for regions

! Indices and dimensions for some PNM:
INTEGER(KIND=JPIM) :: INDEXS, INDEXC
INTEGER(KIND=JPIM) :: ISDEBS(0:KNSMIN  ) ! the address of ZPNMS(n,m) computed in SUPLIS is ZPNMS(.,ISDEBS(m)+KNSMIN-n).
INTEGER(KIND=JPIM) :: ISENDS(0:KNSMIN  ) ! isends(m)=isdebs(m)+irlens(m)-1
INTEGER(KIND=JPIM) :: ISDEBC(0:KNSMIN  ) ! the address of ZPNMC(n,m) computed in SUPLIS is ZPNMC(.,ISDEBC(m)+KNSMAX-n).
INTEGER(KIND=JPIM) :: ISENDC(0:KNSMIN  ) ! isendc(m)=isdebc(m)+irlenc(m)-1
INTEGER(KIND=JPIM) :: IRDEBS(0:KNSMIN+1) ! the address of ZPNMS(n,m) entering DILAT is ZPNMS(.,IRDEBS(m)+KNSMIN-n).
INTEGER(KIND=JPIM) :: IRLENS(0:KNSMIN+1) ! irlens(m)=(knsmin+1-m)
INTEGER(KIND=JPIM) :: IRENDS(0:KNSMIN+1) ! irends(m)=irdebs(m)+irlens(m)-1
INTEGER(KIND=JPIM) :: IRDEBC(0:KNSMIN+1) ! the address of ZPNMC(n,m) entering DILAT is ZPNMC(.,IRDEBC(m)+KNSMAX-n).
INTEGER(KIND=JPIM) :: IRLENC(0:KNSMIN+1) ! irlenc(m)=(knsmax+1-m)
INTEGER(KIND=JPIM) :: IRENDC(0:KNSMIN+1) ! irendc(m)=irdebc(m)+irlenc(m)-1
INTEGER(KIND=JPIM) :: IPNMS              ! number of coefficients per latitude in ZPNMS
INTEGER(KIND=JPIM) :: IPNMC              ! number of coefficients per latitude in ZPNMC
INTEGER(KIND=JPIM) :: IDIM_PNMS_REG(KREG)! number of coefficients per region and latitude in ZPNMS and ZPNMS_REG
INTEGER(KIND=JPIM) :: IDIM_PNMC_REG(KREG)! number of coefficients per region and latitude in ZPNMC and ZPNMC_REG

! Output of SUPLIS but not used elsewhere:
REAL(KIND=JPRH) :: Z_DLPNMS(0:KNSMIN,0:KNSMIN),Z_DLAS(0:KNSMIN),Z_DLIS(0:KNSMIN)
REAL(KIND=JPRH) :: Z_DLPNMC(0:KNSMAX,0:KNSMAX),Z_DLAC(0:KNSMAX),Z_DLIC(0:KNSMAX)
! Inout of SUPLIC but not used elsewhere:
REAL(KIND=JPRH) :: Z_DLXS(0:KNSMIN,6),Z_DLYS(0:KNSMIN,0:KNSMIN,3)
REAL(KIND=JPRH) :: Z_DLXC(0:KNSMAX,6),Z_DLYC(0:KNSMAX,0:KNSMAX,3)

! Legendre polynomials:
REAL(KIND=JPRB), ALLOCATABLE :: ZPNMS(:,:) ! PNM for small truncation KNSMIN
REAL(KIND=JPRB), ALLOCATABLE :: ZPNMC(:,:) ! PNM for large truncation KNSMAX
REAL(KIND=JPRB), ALLOCATABLE :: ZPNMS_REG(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPNMC_REG(:,:)

! Output matrices:
REAL(KIND=JPRB),ALLOCATABLE :: ZALPHA(:,:),ZBETA(:,:)

! loop indices:
INTEGER(KIND=JPIM) :: JI, JGL, JM, JML, JREGL, JREGM, JROC

! for LFI software:
INTEGER(KIND=JPIM) :: IERR, INAR, INARI, IRP, IREP

! output logical units:
INTEGER(KIND=JPIM) :: IULOUT,IULDILA,IULCONT,IULPNMS,IULPNMC

! printings:
LOGICAL :: LLP1, LLP1B, LLP2

! miscellaneous:
INTEGER(KIND=JPIM) :: IM, IGLS, IDGL, IST, IOPROC, IPRINTLEV, ISW
INTEGER(KIND=JPIM), PARAMETER :: JPKD=KIND(Z_DLMU)
CHARACTER (LEN = 16) :: CLPNMS,CLPNMC
LOGICAL :: LLF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

INTERFACE
#include "dilat.h"
#include "dilatb.h"
#include "suplis.h"
#include "suplic.h"
END INTERFACE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUDIL_IO',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*        1. Initialisations.
!            ----------------

IF (KPROC > 1) CALL MPL_BARRIER(CDSTRING='SUDIL_IO:')

!*        1.1 Simple initialisations, checkings.

IULOUT=KOUTENV(1)    ! output logical unit
IPRINTLEV=KOUTENV(2) ! levels of printings
IOPROC=KOUTENV(3)    ! IO processor
LLP1 = (KOUTENV(4) == 1)
LLP1B= IPRINTLEV>=1 .AND. (KOUTENV(4) == 1)
LLP2 = IPRINTLEV>=2 .AND. (KOUTENV(4) == 1)
IULDILA=KOUTENV(5)   ! dilatation matrix logical unit
IULCONT=KOUTENV(6)   ! contraction matrix logical unit
IULPNMS=KOUTENV(7)   ! lower truncation PNM logical unit
IULPNMC=KOUTENV(8)   ! upper truncation PNM logical unit

! * Checkings.
IERR=0
IF (KDGLG /= 2*KDGNH) IERR=IERR+1

IF (IERR > 0) THEN
  IF (LLP1) THEN
    WRITE(IULOUT,*) ' SUDIL_IO: in configuration 911, the following'
    WRITE(IULOUT,*) '  conditions must be fulfilled: KDGLG=2*KDGNH'
  ENDIF
  CALL ABOR1(' SUDIL_IO: KDGLG and KDGNH inconsistent')
ENDIF

IF (KPROC > KREG) THEN
  CALL ABOR1(' SUDIL_IO: KPROC must be <= KREG')
ENDIF
IF (KPROC>1 .AND. KPROC<KREG .AND. MOD(KREG,KPROC)/=0) THEN
  CALL ABOR1(' SUDIL_IO: KREG must be a multiple of KREG')
ENDIF

!*        1.2 Split latitudes among regions.

IREGL=1
IDGNH_REG(1:KREG)=0
DO JGL=1,KDGNH
  IREGLT(JGL)=IREGL
  IDGNH_REG(IREGL)=IDGNH_REG(IREGL)+1
  IF (IREGL==KREG) THEN
    IREGL=1
  ELSE
    IREGL=IREGL+1
  ENDIF
ENDDO
IDGNH_REGX=MAXVAL(IDGNH_REG(1:KREG))

DO JREGL=1,KREG
  II=0
  DO JGL=1,KDGNH
    IF (IREGLT(JGL)==JREGL) THEN
      II=II+1
      IGL_REG(II,JREGL)=JGL
      IGL_REG(2*IDGNH_REG(JREGL)+1-II,JREGL)=KDGLG+1-JGL
      IGL_REGI(JGL)=II
    ENDIF
  ENDDO
ENDDO

!*        1.3 Split zonal wavenumbers (m=0 to KNSMIN) among regions,
!             and split regions among processors.

IF (KREG == 1) THEN

  IREGMT(:)=1
  IDM_REG(1)=KNSMIN+1
  IDM_REGX=KNSMIN+1

ELSE

  IREGM=1
  IDM_REG(:)=0
  ISW=1
  DO JM=0,KNSMIN
    IREGMT(JM)=IREGM
    IDM_REG(IREGM)=IDM_REG(IREGM)+1
    IF (IREGM==KREG .AND. ISW==1) THEN
      ISW=0
    ELSEIF (IREGM==KREG .AND. ISW==0) THEN
      ISW=-1
    ELSEIF (IREGM==1 .AND. ISW==-1) THEN
      ISW=0
    ELSEIF (IREGM==1 .AND. ISW==0) THEN
      ISW=1
    ENDIF
    IREGM=IREGM+ISW
  ENDDO
  IDM_REGX=MAXVAL(IDM_REG(1:KREG))

ENDIF

DO JREGM=1,KREG
  II=0
  DO JM=0,KNSMIN
    IF (IREGMT(JM)==JREGM) THEN
      II=II+1
      IM_REG(II,JREGM)=JM
    ENDIF
  ENDDO
ENDDO

! IREGML(jregm) gives the DM-local region numbering for processor which does calculations for region "jregm".
IF (KPROC == KREG) THEN

  DO JREGM=1,KREG
    IPROC(JREGM)=JREGM
  ENDDO

  DO JREGM=1,KREG
    ! there is one DM-local region per processor.
    IREGML(JREGM)=1
  ENDDO

ELSEIF (KPROC == 1) THEN

  IPROC(1:KREG)=1

  DO JREGM=1,KREG
    IREGML(JREGM)=JREGM
  ENDDO

ELSE

  IPROM=1
  ISW=1
  DO JREGM=1,KREG
    IPROC(JREGM)=IPROM
    IF (IPROM==KPROC .AND. ISW==1) THEN
      ISW=0
    ELSEIF (IPROM==KPROC .AND. ISW==0) THEN
      ISW=-1
    ELSEIF (IPROM==1 .AND. ISW==-1) THEN
      ISW=0
    ELSEIF (IPROM==1 .AND. ISW==0) THEN
      ISW=1
    ENDIF
    IPROM=IPROM+ISW
    if (IPROM < 1 .OR. IPROM > KPROC) CALL ABOR1(' SUDIL_IO: IPROM out of bounds')
  ENDDO

  DO JROC=1,KPROC
    IREGM=1
    DO JREGM=1,KREG
      IF (IPROC(JREGM)==JROC) THEN
        IREGML(JREGM)=IREGM
        IREGM=IREGM+1
      ENDIF
    ENDDO
  ENDDO

ENDIF

!         1.4 IRDEBS, IRLENS, IRENDS, IRDEBC, IRLENC, IRENDC, IPNMS, IPNMC,
!             IDIM_PNMS_REG, IDIM_PNMC_REG:

DO JREGM=1,KREG
  INDEXS=1
  INDEXC=1
  IDIM_PNMS_REG(JREGM)=0
  IDIM_PNMC_REG(JREGM)=0
  DO JML=1,IDM_REG(JREGM)
    IM=IM_REG(JML,JREGM)
    IRDEBS(IM)=INDEXS
    IRDEBC(IM)=INDEXC
    INDEXS=INDEXS+(KNSMIN+1-IM)
    IDIM_PNMS_REG(JREGM)=IDIM_PNMS_REG(JREGM)+(KNSMIN+1-IM)
    INDEXC=INDEXC+(KNSMAX+1-IM)
    IDIM_PNMC_REG(JREGM)=IDIM_PNMC_REG(JREGM)+(KNSMAX+1-IM)
  ENDDO
ENDDO
IPNMC=(KNSMIN+1)*(KNSMIN+2)/2+(KNSMAX-KNSMIN)*(KNSMIN+1)
IPNMS=(KNSMIN+1)*(KNSMIN+2)/2

DO JM=0,KNSMIN
  IRLENS(JM)=(KNSMIN+1-JM)
  IRENDS(JM)=IRDEBS(JM)+IRLENS(JM)-1
  IRLENC(JM)=(KNSMAX+1-JM)
  IRENDC(JM)=IRDEBC(JM)+IRLENC(JM)-1
ENDDO

!         1.5 ISDEBS, ISENDS, ISDEBC, ISENDC.

INDEXS=1
INDEXC=1
DO JM=0,KNSMIN
  ISDEBS(JM)=INDEXS
  ISENDS(JM)=INDEXS+IRLENS(JM)-1
  ISDEBC(JM)=INDEXC
  ISENDC(JM)=INDEXC+IRLENC(JM)-1
  INDEXS=INDEXS+IRLENS(JM)
  INDEXC=INDEXC+IRLENC(JM)
ENDDO
IF (MAXVAL(ISENDS(:)) /= IPNMS) CALL ABOR1(' SUDIL_IO: ISENDS and IPNMS not consistent!')
IF (MAXVAL(ISENDC(:)) /= IPNMC) CALL ABOR1(' SUDIL_IO: ISENDC and IPNMC not consistent!')

!         1.6 Z_DLSINTA, Z_DLMU and ZW.

Z_DLTAN=(1.0_JPRB-REAL(PSTRET,JPKD)**2)/(1.0_JPRB+REAL(PSTRET,JPKD)**2)
DO JGL=1,KDGNH
  Z_DLMU(IGL_REGI(JGL),IREGLT(JGL))=P_DLMU(JGL)
  ZW(IGL_REGI(JGL),IREGLT(JGL))=PW(JGL)
  Z_DLSINTA(IGL_REGI(JGL),IREGLT(JGL))=(Z_DLTAN+P_DLMU(JGL))/(1.0_JPRB+Z_DLTAN*P_DLMU(JGL))
ENDDO
DO JGL=1,KDGNH
  IDGL=2*IDGNH_REG(IREGLT(JGL))
  IGLS=2*KDGNH-JGL+1
  Z_DLMU(IDGL+1-IGL_REGI(JGL),IREGLT(JGL))=P_DLMU(IGLS)
  ZW(IDGL+1-IGL_REGI(JGL),IREGLT(JGL))=PW(IGLS)
  Z_DLSINTA(IDGL+1-IGL_REGI(JGL),IREGLT(JGL))=(Z_DLTAN+P_DLMU(IGLS))/(1.0_JPRB+Z_DLTAN*P_DLMU(IGLS))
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

IF (KPROC > 1) CALL MPL_BARRIER(CDSTRING='SUDIL_IO:')

IF (LLP2) THEN
  WRITE(IULOUT,*) '' 
  WRITE(IULOUT,*) 'SUDIL_IO: part 1 complete'
  WRITE(IULOUT,*) '' 
  CALL FLUSH(IULOUT)
ENDIF

!     ------------------------------------------------------------------

!*        2. Open LFI files for PNM.
!            -----------------------

IF ((KPROC == 1) .OR. (KPROC > 1 .AND. KMYPROC == IOPROC)) THEN
  IRP=0
  INARI=0
  INAR=KREG*KREG
  CALL LFIAFM(IRP,IULPNMS,1)
  CALL LFIOUV(IRP,IULPNMS,.TRUE.,'FILPNMS','NEW',.TRUE.,LDIMST,KNIMES,INAR,INARI)  
  CALL LFIAFM(IRP,IULPNMC,1)
  CALL LFIOUV(IRP,IULPNMC,.TRUE.,'FILPNMC','NEW',.TRUE.,LDIMST,KNIMES,INAR,INARI)  

  ! Auto-documentation :
  CALL LFIINTECR(IRP,IULPNMS,'NSMIN',KNSMIN,1)
  CALL LFIINTECR(IRP,IULPNMS,'NDGLG',KDGLG,1)
  CALL LFIINTECR(IRP,IULPNMC,'NSMAX',KNSMAX,1)
  CALL LFIINTECR(IRP,IULPNMC,'NDGLG',KDGLG,1)
ENDIF

IF (KPROC > 1) CALL MPL_BARRIER(CDSTRING='SUDIL_IO:')

IF (LLP2) THEN
  WRITE(IULOUT,*) '' 
  WRITE(IULOUT,*) 'SUDIL_IO: part 2 complete (LFI files for PNM are open) '
  WRITE(IULOUT,*) '' 
  CALL FLUSH(IULOUT)
ENDIF

!     ------------------------------------------------------------------

!*        3. Computes Legendre polynomials.
!            ------------------------------

IF ((KPROC == 1) .OR. (KPROC > 1 .AND. KMYPROC == IOPROC)) THEN

  DO JREGL=1,KREG

    IF (LLP1B) THEN
      WRITE(IULOUT,*) '' 
      WRITE(IULOUT,'(A,I3)') 'SUDIL_IO: start computation of PNM: treatment of region number ', JREGL
      WRITE(IULOUT,*) ''
      CALL FLUSH(IULOUT)
    ENDIF

    LLF=(JREGL == 1)

    !       3.1 Computation of Legendre polynomials for truncation KNSMIN.

    IDGL=2*IDGNH_REG(JREGL)
    ALLOCATE(ZPNMS(IDGL,IPNMS))
    IF (LDOPT_PNM) THEN
      CALL SUPLIC(KNSMIN,KNSMIN,IDGL,LLF,Z_DLSINTA(:,JREGL),Z_DLXS,Z_DLYS,ZPNMS)
    ELSE
      CALL SUPLIS(KNSMIN,KNSMIN,IDGL,Z_DLSINTA(:,JREGL),ZPNMS,Z_DLPNMS,Z_DLAS,Z_DLIS)
    ENDIF

    ! * for each "m" region, transfer ZPNMS into ZPNMS_REG and write ZPNMS_REG on FILPNMS.
    DO JREGM=1,KREG
      ALLOCATE(ZPNMS_REG(IDGL,IDIM_PNMS_REG(JREGM)))
      IST=1
      DO JML=1,IDM_REG(JREGM)
        IM=IM_REG(JML,JREGM)
        ZPNMS_REG(1:IDGL,IST:IST+IRLENS(IM)-1)=ZPNMS(1:IDGL,ISDEBS(IM):ISENDS(IM))
        IST=IST+IRLENS(IM)
      ENDDO
      WRITE (CLPNMS,'(A3,I5.4,A3,I5.4)') 'RGL',JREGL,'RGM',JREGM
      IREP=0
      CALL LFIECR(IREP,IULPNMS,CLPNMS,ZPNMS_REG,IDGL*IDIM_PNMS_REG(JREGM))
      DEALLOCATE(ZPNMS_REG)
    ENDDO
    DEALLOCATE(ZPNMS)

    !       3.2 Computation of Legendre polynomials for truncation KNSMAX,
    !           then multiplication by Gauss weights.

    IDGL=IDGNH_REG(JREGL)
    ALLOCATE(ZPNMC(IDGL,IPNMC))
    IF (LDOPT_PNM) THEN
      CALL SUPLIC(KNSMIN,KNSMAX,IDGL,LLF,Z_DLMU(:,JREGL),Z_DLXC,Z_DLYC,ZPNMC)
    ELSE
      CALL SUPLIS(KNSMIN,KNSMAX,IDGL,Z_DLMU(:,JREGL),ZPNMC,Z_DLPNMC,Z_DLAC,Z_DLIC)
    ENDIF

    DO JI=1,IPNMC
      ZPNMC(1:IDGL,JI)=ZPNMC(1:IDGL,JI)*ZW(1:IDGL,JREGL)
    ENDDO

    ! * for each "m" region, transfer ZPNMC into ZPNMC_REG and write ZPNMC_REG on FILPNMC.
    DO JREGM=1,KREG
      ALLOCATE(ZPNMC_REG(IDGL,IDIM_PNMC_REG(JREGM)))
      IST=1
      DO JML=1,IDM_REG(JREGM)
        IM=IM_REG(JML,JREGM)
        ZPNMC_REG(1:IDGL,IST:IST+IRLENC(IM)-1)=ZPNMC(1:IDGL,ISDEBC(IM):ISENDC(IM))
        IST=IST+IRLENC(IM)
      ENDDO
      WRITE (CLPNMC,'(A3,I5.4,A3,I5.4)') 'RGL',JREGL,'RGM',JREGM
      IREP=0
      CALL LFIECR(IREP,IULPNMC,CLPNMC,ZPNMC_REG,IDGL*IDIM_PNMC_REG(JREGM))
      DEALLOCATE(ZPNMC_REG)
    ENDDO
    DEALLOCATE(ZPNMC)

  ENDDO

  !       3.3 Close PNM file.

  IF (KPROC > 1 .AND. KMYPROC == IOPROC) THEN
    CALL LFIFER(IRP,IULPNMS,'KEEP')
    CALL LFIFER(IRP,IULPNMC,'KEEP')
  ENDIF

ENDIF

IF (KPROC > 1) CALL MPL_BARRIER(CDSTRING='SUDIL_IO:')

IF (LLP2) THEN
  WRITE(IULOUT,*) ''
  WRITE(IULOUT,*) 'SUDIL_IO: part 3 complete (PNM have been computed and written) '
  WRITE(IULOUT,*) ''
  CALL FLUSH(IULOUT)
ENDIF

!     ------------------------------------------------------------------

!*        4. Open LFI files for matrices (and PNM too if KPROC>1).
!            -----------------------------------------------------

!         4.1 Open LFI files for matrices.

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

!         4.2 Re-open LFI files for PNM if necessary.

IF (KPROC > 1) THEN
  IRP=0
  INARI=0
  INAR=KREG*KREG
  CALL LFIAFM(IRP,IULPNMS,1)
  CALL LFIOUV(IRP,IULPNMS,.TRUE.,'FILPNMS','OLD',.TRUE.,LDIMST,KNIMES,INAR,INARI)  
  CALL LFIAFM(IRP,IULPNMC,1)
  CALL LFIOUV(IRP,IULPNMC,.TRUE.,'FILPNMC','OLD',.TRUE.,LDIMST,KNIMES,INAR,INARI)  
ENDIF

IF (KPROC > 1) CALL MPL_BARRIER(CDSTRING='SUDIL_IO:')

IF (LLP2) THEN
  WRITE(IULOUT,*) ''
  WRITE(IULOUT,*) 'SUDIL_IO: part 4 complete (LFI files for dil/cont matrices are open) '
  WRITE(IULOUT,*) ''
  CALL FLUSH(IULOUT)
ENDIF

!     ------------------------------------------------------------------

!*        5. Computes matrix.
!            ----------------

IF (KPROC == 1) THEN

  DO JREGM=1,KREG

    IF (LLP1B) THEN
      WRITE(IULOUT,*) ''
      WRITE(IULOUT,'(A,I3)') 'SUDIL_IO: start computation of matrices: treatment of region number ', JREGM
      WRITE(IULOUT,*) ''
      CALL FLUSH(IULOUT)
    ENDIF

    !       5.1mono Get Legendre polynomials for truncation KNSMIN.

    ALLOCATE(ZPNMS(KDGLG,IDIM_PNMS_REG(JREGM)))

    ! * for each "jgl" region, read ZPNMS_REG on FILPNMS, and transfer ZPNMS_REG into ZPNMS.
    DO JREGL=1,KREG
      IDGL=2*IDGNH_REG(JREGL)
      ALLOCATE(ZPNMS_REG(IDGL,IDIM_PNMS_REG(JREGM)))
      WRITE (CLPNMS,'(A3,I5.4,A3,I5.4)') 'RGL',JREGL,'RGM',JREGM
      IREP=0
      CALL LFILEC(IREP,IULPNMS,CLPNMS,ZPNMS_REG,IDGL*IDIM_PNMS_REG(JREGM))
      DO JGL=1,IDGL
        ZPNMS(IGL_REG(JGL,JREGL),1:IDIM_PNMS_REG(JREGM))=ZPNMS_REG(JGL,1:IDIM_PNMS_REG(JREGM))
      ENDDO
      DEALLOCATE(ZPNMS_REG)
    ENDDO

    !       5.2mono Get Legendre polynomials for truncation KNSMAX.

    ALLOCATE(ZPNMC(KDGNH,IDIM_PNMC_REG(JREGM)))

    ! * for each "jgl" region, read ZPNMC_REG on FILPNMC, and transfer ZPNMC_REG into ZPNMC.
    DO JREGL=1,KREG
      IDGL=IDGNH_REG(JREGL)
      ALLOCATE(ZPNMC_REG(IDGL,IDIM_PNMC_REG(JREGM)))
      WRITE (CLPNMC,'(A3,I5.4,A3,I5.4)') 'RGL',JREGL,'RGM',JREGM
      IREP=0
      CALL LFILEC(IREP,IULPNMC,CLPNMC,ZPNMC_REG,IDGL*IDIM_PNMC_REG(JREGM))
      DO JGL=1,IDGL
        ZPNMC(IGL_REG(JGL,JREGL),1:IDIM_PNMC_REG(JREGM))=ZPNMC_REG(JGL,1:IDIM_PNMC_REG(JREGM))
      ENDDO
      DEALLOCATE(ZPNMC_REG)
    ENDDO

    !       5.3mono Compute dilatation/contraction matrices, and write them on LFI files.

    DO JM=0,KNSMIN
      IF (IREGMT(JM)==JREGM) THEN
        ALLOCATE(ZALPHA(KNSMAX-JM+1,KNSMIN-JM+1))
        ALLOCATE(ZBETA(KNSMAX-JM+1,KNSMIN-JM+1))
        CALL DILAT(JM,KNSMAX,KNSMIN,KDGNH,&
         & ZPNMS(1:KDGLG,IRDEBS(JM):IRENDS(JM)),ZMAPP,ZPNMC(1:KDGNH,IRDEBC(JM):IRENDC(JM)),&
         & ZALPHA,ZBETA)
        CALL DILATB(JM,KNSMAX,KNSMIN,KNSLIM,&
         & IULDILA,IULCONT,IULOUT,KTEST,LDOPT_NSLIM,ZALPHA,ZBETA)
        DEALLOCATE(ZALPHA)
        DEALLOCATE(ZBETA)
      ENDIF
    ENDDO

    !       5.4mono Deallocate the PNM arrays.

    DEALLOCATE(ZPNMS)
    DEALLOCATE(ZPNMC)

  ENDDO ! JREGM

ELSEIF (KPROC == KREG) THEN

  DO JREGM=KMYPROC,KMYPROC

    ! It is assumed that region "jregm" is treated by processor number "jregm" only.

    IF (LLP1B) THEN
      WRITE(IULOUT,*) ''
      WRITE(IULOUT,'(A,I3)') 'SUDIL_IO: start computation of matrices: treatment of region number ', JREGM
      WRITE(IULOUT,'(A,I3)') 'SUDIL_IO: this region is treated by processor number ',IPROC(JREGM)
      WRITE(IULOUT,*) ''
      CALL FLUSH(IULOUT)
    ENDIF

    !       5.1multi Get Legendre polynomials for truncation KNSMIN.

    ALLOCATE(ZPNMS(KDGLG,IDIM_PNMS_REG(JREGM)))

    ! * for each "jgl" region, read ZPNMS_REG on FILPNMS, and transfer ZPNMS_REG into ZPNMS.
    DO JREGL=1,KREG
      IDGL=2*IDGNH_REG(JREGL)
      ALLOCATE(ZPNMS_REG(IDGL,IDIM_PNMS_REG(JREGM)))
      WRITE (CLPNMS,'(A3,I5.4,A3,I5.4)') 'RGL',JREGL,'RGM',JREGM
      IREP=0
      CALL LFILEC(IREP,IULPNMS,CLPNMS,ZPNMS_REG,IDGL*IDIM_PNMS_REG(JREGM))
      DO JGL=1,IDGL
        ZPNMS(IGL_REG(JGL,JREGL),1:IDIM_PNMS_REG(JREGM))=ZPNMS_REG(JGL,1:IDIM_PNMS_REG(JREGM))
      ENDDO
      DEALLOCATE(ZPNMS_REG)
    ENDDO

    !       5.2multi Get Legendre polynomials for truncation KNSMAX.

    ALLOCATE(ZPNMC(KDGNH,IDIM_PNMC_REG(JREGM)))

    ! * for each "jgl" region, read ZPNMC_REG on FILPNMC, and transfer ZPNMC_REG into ZPNMC.
    DO JREGL=1,KREG
      IDGL=IDGNH_REG(JREGL)
      ALLOCATE(ZPNMC_REG(IDGL,IDIM_PNMC_REG(JREGM)))
      WRITE (CLPNMC,'(A3,I5.4,A3,I5.4)') 'RGL',JREGL,'RGM',JREGM
      IREP=0
      CALL LFILEC(IREP,IULPNMC,CLPNMC,ZPNMC_REG,IDGL*IDIM_PNMC_REG(JREGM))
      DO JGL=1,IDGL
        ZPNMC(IGL_REG(JGL,JREGL),1:IDIM_PNMC_REG(JREGM))=ZPNMC_REG(JGL,1:IDIM_PNMC_REG(JREGM))
      ENDDO
      DEALLOCATE(ZPNMC_REG)
    ENDDO

    !       5.3multi Compute dilatation/contraction matrices, and write them on LFI files.

    DO JM=0,KNSMIN
      IF (IREGMT(JM)==JREGM .AND. KMYPROC==IOPROC) THEN
        ALLOCATE(ZALPHA(KNSMAX-JM+1,KNSMIN-JM+1))
        ALLOCATE(ZBETA(KNSMAX-JM+1,KNSMIN-JM+1))
        CALL DILAT(JM,KNSMAX,KNSMIN,KDGNH,&
         & ZPNMS(1:KDGLG,IRDEBS(JM):IRENDS(JM)),ZMAPP,ZPNMC(1:KDGNH,IRDEBC(JM):IRENDC(JM)),&
         & ZALPHA,ZBETA)
        CALL DILATB(JM,KNSMAX,KNSMIN,KNSLIM,&
         & IULDILA,IULCONT,IULOUT,KTEST,LDOPT_NSLIM,ZALPHA,ZBETA)
        DEALLOCATE(ZALPHA)
        DEALLOCATE(ZBETA)
      ELSEIF (IREGMT(JM)==JREGM .AND. KMYPROC/=IOPROC) THEN
        ALLOCATE(ZALPHA(KNSMAX-JM+1,KNSMIN-JM+1))
        ALLOCATE(ZBETA(KNSMAX-JM+1,KNSMIN-JM+1))
        CALL DILAT(JM,KNSMAX,KNSMIN,KDGNH,&
         & ZPNMS(1:KDGLG,IRDEBS(JM):IRENDS(JM)),ZMAPP,ZPNMC(1:KDGNH,IRDEBC(JM):IRENDC(JM)),&
         & ZALPHA,ZBETA)
        CALL MPL_SEND(ZALPHA(1:KNSMAX-JM+1,1:KNSMIN-JM+1),KDEST=IOPROC,&
         & KTAG=KTAG+2*(JM+1),CDSTRING='SUDIL_IO:')
        CALL MPL_SEND(ZBETA(1:KNSMAX-JM+1,1:KNSMIN-JM+1),KDEST=IOPROC,&
         & KTAG=KTAG+2*(JM+1)-1,CDSTRING='SUDIL_IO:')
        DEALLOCATE(ZALPHA)
        DEALLOCATE(ZBETA)
      ELSEIF (IREGMT(JM)/=JREGM .AND. KMYPROC==IOPROC) THEN
        ALLOCATE(ZALPHA(KNSMAX-JM+1,KNSMIN-JM+1))
        ALLOCATE(ZBETA(KNSMAX-JM+1,KNSMIN-JM+1))
        CALL MPL_RECV(ZALPHA(1:KNSMAX-JM+1,1:KNSMIN-JM+1),KSOURCE=IPROC(IREGMT(JM)),&
         & KTAG=KTAG+2*(JM+1),CDSTRING='SUDIL_IO:')
        CALL MPL_RECV(ZBETA(1:KNSMAX-JM+1,1:KNSMIN-JM+1),KSOURCE=IPROC(IREGMT(JM)),&
         & KTAG=KTAG+2*(JM+1)-1,CDSTRING='SUDIL_IO:')
        CALL DILATB(JM,KNSMAX,KNSMIN,KNSLIM,&
         & IULDILA,IULCONT,IULOUT,KTEST,LDOPT_NSLIM,ZALPHA,ZBETA)
        DEALLOCATE(ZALPHA)
        DEALLOCATE(ZBETA)
      ENDIF
      IF (MOD(JM,KPROC)==0) CALL MPL_BARRIER(CDSTRING='SUDIL_IO:')
    ENDDO

    !       5.4multi Deallocate the PNM arrays.

    IF (ALLOCATED(ZPNMS)) DEALLOCATE(ZPNMS)
    IF (ALLOCATED(ZPNMC)) DEALLOCATE(ZPNMC)

  ENDDO ! JREGM

ELSEIF (KPROC>1 .AND. KPROC<KREG .AND. MOD(KREG,KPROC)==0) THEN

  DO JREGM=1,KREG

    IF (KMYPROC == IPROC(JREGM)) THEN

      ! It is assumed that each region is treated by one processor only.
      ! Each processor treats kreg/kproc regions.

      IF (LLP1B) THEN
        WRITE(IULOUT,*) ''
        WRITE(IULOUT,'(A,I3)') 'SUDIL_IO: start computation of matrices: treatment of region number ', JREGM
        WRITE(IULOUT,'(A,I3)') 'SUDIL_IO: this region is treated by processor number ',IPROC(JREGM)
        WRITE(IULOUT,*) ''
        CALL FLUSH(IULOUT)
      ENDIF

      !       5.1multi Get Legendre polynomials for truncation KNSMIN.
 
      ALLOCATE(ZPNMS(KDGLG,IDIM_PNMS_REG(JREGM)))

      ! * for each "jgl" region, read ZPNMS_REG on FILPNMS, and transfer ZPNMS_REG into ZPNMS.
      DO JREGL=1,KREG
        IDGL=2*IDGNH_REG(JREGL)
        ALLOCATE(ZPNMS_REG(IDGL,IDIM_PNMS_REG(JREGM)))
        WRITE (CLPNMS,'(A3,I5.4,A3,I5.4)') 'RGL',JREGL,'RGM',JREGM
        IREP=0
        CALL LFILEC(IREP,IULPNMS,CLPNMS,ZPNMS_REG,IDGL*IDIM_PNMS_REG(JREGM))
        DO JGL=1,IDGL
          ZPNMS(IGL_REG(JGL,JREGL),1:IDIM_PNMS_REG(JREGM))=ZPNMS_REG(JGL,1:IDIM_PNMS_REG(JREGM))
        ENDDO
        DEALLOCATE(ZPNMS_REG)
      ENDDO

      !       5.2multi Get Legendre polynomials for truncation KNSMAX.

      ALLOCATE(ZPNMC(KDGNH,IDIM_PNMC_REG(JREGM)))

      ! * for each "jgl" region, read ZPNMC_REG on FILPNMC, and transfer ZPNMC_REG into ZPNMC.
      DO JREGL=1,KREG
        IDGL=IDGNH_REG(JREGL)
        ALLOCATE(ZPNMC_REG(IDGL,IDIM_PNMC_REG(JREGM)))
        WRITE (CLPNMC,'(A3,I5.4,A3,I5.4)') 'RGL',JREGL,'RGM',JREGM
        IREP=0
        CALL LFILEC(IREP,IULPNMC,CLPNMC,ZPNMC_REG,IDGL*IDIM_PNMC_REG(JREGM))
        DO JGL=1,IDGL
          ZPNMC(IGL_REG(JGL,JREGL),1:IDIM_PNMC_REG(JREGM))=ZPNMC_REG(JGL,1:IDIM_PNMC_REG(JREGM))
        ENDDO
        DEALLOCATE(ZPNMC_REG)
      ENDDO

      !       5.3multi Compute dilatation/contraction matrices, and write them on LFI files.

      DO JM=0,KNSMIN
        IF (IREGMT(JM)==JREGM .AND. KMYPROC==IOPROC) THEN
          ALLOCATE(ZALPHA(KNSMAX-JM+1,KNSMIN-JM+1))
          ALLOCATE(ZBETA(KNSMAX-JM+1,KNSMIN-JM+1))
          CALL DILAT(JM,KNSMAX,KNSMIN,KDGNH,&
           & ZPNMS(1:KDGLG,IRDEBS(JM):IRENDS(JM)),ZMAPP,ZPNMC(1:KDGNH,IRDEBC(JM):IRENDC(JM)),&
           & ZALPHA,ZBETA)
          CALL DILATB(JM,KNSMAX,KNSMIN,KNSLIM,&
           & IULDILA,IULCONT,IULOUT,KTEST,LDOPT_NSLIM,ZALPHA,ZBETA)
          DEALLOCATE(ZALPHA)
          DEALLOCATE(ZBETA)
        ELSEIF (IREGMT(JM)==JREGM .AND. KMYPROC/=IOPROC) THEN
          ALLOCATE(ZALPHA(KNSMAX-JM+1,KNSMIN-JM+1))
          ALLOCATE(ZBETA(KNSMAX-JM+1,KNSMIN-JM+1))
          CALL DILAT(JM,KNSMAX,KNSMIN,KDGNH,&
           & ZPNMS(1:KDGLG,IRDEBS(JM):IRENDS(JM)),ZMAPP,ZPNMC(1:KDGNH,IRDEBC(JM):IRENDC(JM)),&
           & ZALPHA,ZBETA)
          CALL MPL_SEND(ZALPHA(1:KNSMAX-JM+1,1:KNSMIN-JM+1),KDEST=IOPROC,&
           & KTAG=KTAG+2*(JM+1),CDSTRING='SUDIL_IO:')
          CALL MPL_SEND(ZBETA(1:KNSMAX-JM+1,1:KNSMIN-JM+1),KDEST=IOPROC,&
           & KTAG=KTAG+2*(JM+1)-1,CDSTRING='SUDIL_IO:')
          DEALLOCATE(ZALPHA)
          DEALLOCATE(ZBETA)
        ELSEIF (IREGMT(JM)/=JREGM .AND. IREGML(JREGM)==IREGML(IREGMT(JM)) &
         & .AND. KMYPROC==IOPROC .AND. IPROC(IREGMT(JM))/=IOPROC) THEN
          ALLOCATE(ZALPHA(KNSMAX-JM+1,KNSMIN-JM+1))
          ALLOCATE(ZBETA(KNSMAX-JM+1,KNSMIN-JM+1))
          CALL MPL_RECV(ZALPHA(1:KNSMAX-JM+1,1:KNSMIN-JM+1),KSOURCE=IPROC(IREGMT(JM)),&
           & KTAG=KTAG+2*(JM+1),CDSTRING='SUDIL_IO:')
          CALL MPL_RECV(ZBETA(1:KNSMAX-JM+1,1:KNSMIN-JM+1),KSOURCE=IPROC(IREGMT(JM)),&
           & KTAG=KTAG+2*(JM+1)-1,CDSTRING='SUDIL_IO:')
          CALL DILATB(JM,KNSMAX,KNSMIN,KNSLIM,&
           & IULDILA,IULCONT,IULOUT,KTEST,LDOPT_NSLIM,ZALPHA,ZBETA)
          DEALLOCATE(ZALPHA)
          DEALLOCATE(ZBETA)
        ENDIF
      ENDDO

      !       5.4multi Deallocate the PNM arrays.

      IF (ALLOCATED(ZPNMS)) DEALLOCATE(ZPNMS)
      IF (ALLOCATED(ZPNMC)) DEALLOCATE(ZPNMC)

      CALL MPL_BARRIER(CDSTRING='SUDIL_IO:')

    ENDIF ! KMYPROC

  ENDDO ! JREGM

ELSE

  ! Case too difficult to code; not coded.
  CALL ABOR1(' SUDIL_IO: Case not coded')

ENDIF ! KPROC

IF (KPROC > 1) CALL MPL_BARRIER(CDSTRING='SUDIL_IO:')

IF (LLP2) THEN
  WRITE(IULOUT,*) ''
  WRITE(IULOUT,*) 'SUDIL_IO: part 5 complete (dil/cont matrices have been computed and written) '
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
CALL LFIFER(IRP,IULPNMS,'KEEP')
CALL LFIFER(IRP,IULPNMC,'KEEP')

IF (KPROC > 1) CALL MPL_BARRIER(CDSTRING='SUDIL_IO:')

IF (LLP2) THEN
  WRITE(IULOUT,*) ''
  WRITE(IULOUT,*) 'SUDIL_IO: part 6 complete (LFI files have been closed) '
  WRITE(IULOUT,*) ''
  CALL FLUSH(IULOUT)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUDIL_IO',1,ZHOOK_HANDLE)
END SUBROUTINE SUDIL_IO

