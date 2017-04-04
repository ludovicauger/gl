SUBROUTINE SUFPF(YDFPUSERGEO,YDFPFIELDS,PSTRET_MDL,KRESOL)

!**** *SUFPF*  - SET UP POST-PROCESSING SPECTRAL FILTER

!     PURPOSE.
!     --------
!        To initialize the profile of the spectral post-processing filter

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPF*

!        EXPLICIT ARGUMENTS
!        --------------------
!          PSTRET_MDL : stretching factor of the model
!          KRESOL : resolution indicator for the model spectral transforms 

!       IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!     R. El Khatib : 01-04-09 : enable filtering for ECMWF and for spectra + cleanings
!     R. El Khatib : 01-08-07 Pruning options
!     R. El Khatib : 03-04-17 Fullpos improvments
!     R. El Khatib : 03-08-26 LFPMAT (bugfix)
!     M.Hamrud     : 01-Oct-2003 CY28 Cleaning
!     R. El Khatib : 04-03-25 LFPWRFIL ,LFPRDFIL
!     F. Taillefer : 06-04-01 prepare ALADIN filters
!     R. El Khatib : 03-Feb-2009 Bugfix Filters in Arpege applied only if the
!                    target geometry is coarser than the model one.
!     K. Yessad    : Nov 2010 new treatment for stretched geometry.
!    R. El Khatib : 19-Jul-2012 NSPFIL*
!    R. El Khatib : 08-Aug-2012 Move the setup of gaussian filters to sposgf
!                               + replace model variables by transforms variables
!    R. El Khatib : 22-Aug-2012 LFPFIL switched off via the computation of NFMAX
!                   if spectral outputs because then the role of low-pass filter
!                   should be played by the target truncations. Anyway this
!                   filter can be re-activated by setting NFMAX in namelist
!    R. El Khatib : 12-Apr-2012 NFPREADALL
!    R. El Khatib : 27-May-2013 Compute matrixes here
!      R. El Khatib 17-Jul-2013 FABEC post-processing
!    R. El Khatib : 09-Aug-2013 Protection against useless matrix usage
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMCT0   , ONLY : NFPOS
USE PARFPOS  , ONLY : JPOSDYN
USE YOMFPC   , ONLY : CFPFMT   ,NFPDOM   ,LTRACEFP ,CFPDOM
USE TYPE_FPFIELDS, ONLY : TFPFIELDS
USE YOMFPD   , ONLY : RLATN, RLATS, RLONW, RLONE
USE TYPE_FPUSERGEO, ONLY : TFPUSERGEO
USE YOMFPG   , ONLY : NFPMAX
USE YOMFPF   , ONLY : NFMAX    ,RFPBED   ,RFPLTF   ,LFPFIL   ,NFPCMAX  ,&
 & LFPBED  ,LFPMAT   ,LFPWRFIL ,LFPRDFIL ,NFPGLFI  ,NFPREADALL,RFPMAXDEV,&
 & NSPFILP  ,NSPFILT  ,NSPFILV  ,NSPFILI  ,NSPFILH  ,NSPFILS ,NSPFILF  ,&
 & CFPDILA  ,CFPCONT  ,CFPMATRD ,CFPMATWR ,RFPSEL
USE YOMAFN   , ONLY : TFP_P      ,TFP_T     ,TFP_PV   ,TFP_TH, TFP_DYNDS
USE YOMFP_SERV, ONLY : FP_SERV_C001

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE (TFPUSERGEO),  INTENT(IN) :: YDFPUSERGEO(:)
TYPE (TFPFIELDS), INTENT(IN)   :: YDFPFIELDS
REAL(KIND=JPRB),    INTENT(IN) :: PSTRET_MDL
INTEGER(KIND=JPIM), INTENT(IN) :: KRESOL

LOGICAL :: LLETRANS
LOGICAL :: LLFILTER_ACTIVE
INTEGER(KIND=JPIM) :: J, ISPFILMAX, ISMAX, IMSMAX, ISPEC2, IERR, JFLD
INTEGER(KIND=JPIM) :: ICMAX(NFPDOM) ! what is actually get from matrixes files

REAL(KIND=JPRB) :: Z1, Z2, ZEPS, ZNFMAX

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "trans_inq.h"
#include "etrans_inq.h"

#include "posnam.intfb.h"
#include "updtrans.intfb.h"
#include "cpfpfilter.intfb.h"
#include "wrfpfilter.intfb.h"
#include "rdfpfilter.intfb.h"
#include "fpfilter.intfb.h"

#include "abor1.intfb.h"

#include "namfpf.nam.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFPF',0,ZHOOK_HANDLE)
ASSOCIATE(NFP3P=>YDFPFIELDS%NFP3P, NFP3H=>YDFPFIELDS%NFP3H, NFP3I=>YDFPFIELDS%NFP3I, NFP3F=>YDFPFIELDS%NFP3F, &
 & NFP3TH=>YDFPFIELDS%NFP3TH, NFP3PV=>YDFPFIELDS%NFP3PV, NFP3S=>YDFPFIELDS%NFP3S, CFP2DF=>YDFPFIELDS%CFP2DF, &
 & CFP3DF=>YDFPFIELDS%CFP3DF, NFP2DF=>YDFPFIELDS%NFP2DF, NFP3DF=>YDFPFIELDS%NFP3DF, &
 & NLAT=>YDFPUSERGEO%NLAT, NLON=>YDFPUSERGEO%NLON, CFPGRID=>YDFPUSERGEO%CFPGRID, FPSTRET=>YDFPUSERGEO%FPSTRET)
!     ------------------------------------------------------------------

CALL UPDTRANS(KRESOL,LLETRANS)
IF (LLETRANS) THEN
  CALL ETRANS_INQ(KRESOL=KRESOL,KSMAX=ISMAX,KSPEC2=ISPEC2,KMSMAX=IMSMAX)
ELSE
  CALL TRANS_INQ(KRESOL=KRESOL,KSMAX=ISMAX,KSPEC2=ISPEC2)
ENDIF

ZEPS=1.E-10_JPRB

!*       1.    SET DEFAULT VALUES
!              ------------------

IF (CFPFMT=='MODEL') THEN
  NSPFILP=1
  NSPFILT=1
  NSPFILV=1
  NSPFILI=1
  NSPFILH=1
  NSPFILF=1
  NSPFILS=1
ELSE
  NSPFILP=TFP_P%ISF
  NSPFILT=TFP_TH%ISF
  NSPFILV=TFP_PV%ISF
  NSPFILI=TFP_T%ISF
  NSPFILH=1
  NSPFILF=1
  NSPFILS=1
ENDIF

LFPBED=.TRUE.
NFPGLFI=12

LFPWRFIL=.FALSE.
LFPRDFIL=.FALSE.

RFPSEL(:)=1.0_JPRB

IF (LLETRANS) THEN
  RFPBED=0.0_JPRB
  RFPLTF=6._JPRB
ELSE
! Default value of RFPBED for continuity with the previous formulation ;
! gives roughly RFPBED = 3.08
  RFPBED=-LOG(LOG(9._JPRB)/48._JPRB)
  RFPLTF=4._JPRB
ENDIF

NFMAX(:)=0
IF (NFPOS==1) THEN
  DO J=1,NFPDOM
    IF (CFPGRID(J) == 'GAUSS') THEN
      NFMAX(J)=NINT(REAL(NFPMAX(J),JPRB)*FPSTRET(J))
    ELSE
      Z1=(360._JPRB*REAL(NLON(J),JPRB)/MAX(RLONE(J)-RLONW(J),ZEPS)-1.0_JPRB) &
       & /3._JPRB
      Z2=(360._JPRB*REAL(NLAT(J),JPRB)/MAX(RLATN(J)-RLATS(J),ZEPS)-1.0_JPRB) &
       & /3._JPRB
      ZNFMAX=MIN(Z1,Z2)
      NFMAX(J)=INT(ZNFMAX)
    ENDIF
  ENDDO
ENDIF

NFPCMAX=0
RFPMAXDEV=1.E-10_JPRB

NFPREADALL=1

CFPDILA='MATDILA'
CFPCONT='MATCONT'

DO J=1,NFPDOM
  CFPMATRD(J)='matrix.fil.'//CFPDOM(J)
  CFPMATWR(J)='matrix.fil.'//CFPDOM(J)
ENDDO

!*       2.    READ NAMELIST
!              -------------

CALL POSNAM(NULNAM,'NAMFPF')
READ(NULNAM,NAMFPF)

!*       3.    CHECK NAMELIST VALUES
!              ---------------------

! NSPFIL* validity
IF (CFPFMT=='MODEL') THEN
  ISPFILMAX=2
ELSE
  ISPFILMAX=3
ENDIF
NSPFILP=MIN(ISPFILMAX,MAX(1,NSPFILP))
NSPFILT=MIN(ISPFILMAX,MAX(1,NSPFILT))
NSPFILV=MIN(ISPFILMAX,MAX(1,NSPFILV))
NSPFILI=MIN(ISPFILMAX,MAX(1,NSPFILI))
NSPFILH=MIN(ISPFILMAX,MAX(1,NSPFILH))
NSPFILF=MIN(ISPFILMAX,MAX(1,NSPFILF))
NSPFILS=MIN(ISPFILMAX,MAX(1,NSPFILS))

NFPREADALL=MIN(1,MAX(0,NFPREADALL))

IF (LLETRANS) THEN
  LFPWRFIL=.FALSE.
  LFPRDFIL=.FALSE.
ENDIF

IERR=0
IF (LFPWRFIL .AND. LFPRDFIL) THEN
  DO J=1,NFPDOM
    IF (TRIM(CFPMATRD(J))==TRIM(CFPMATWR(J))) THEN
      IERR=IERR+1
      WRITE(NULOUT,*) 'CFPMATRD(',J,')=',TRIM(CFPMATRD(J))
      WRITE(NULOUT,*) 'CFPMATWR(',J,')=',TRIM(CFPMATWR(J))
    ENDIF
  ENDDO
  IF (IERR > 0) THEN
    CALL ABOR1('SUFPF : FILTERING MATRIXES SHOULD NOT BE OVERWRITTEN')
  ENDIF
ENDIF

!*       4.    COMPUTE FILTER
!              --------------

ALLOCATE(LFPFIL(NFPDOM))
LFPFIL(:)=.FALSE.

IF (LLETRANS) THEN
  NFPCMAX=ISMAX
  DO J=1,NFPDOM
    LFPFIL(J)=(NFMAX(J) > 0)
  ENDDO
  CALL FPFILTER(NFPDOM,KRESOL,ISMAX)
  IF (.NOT.ANY(LFPFIL)) THEN
    WRITE(NULOUT,'(2A)') ' GAUSSIAN FILTER ON DERIVATIVES HAS BEEN DISABLED', &
     & ' BY NEGATIVE OR NULL TRUNCATIONS IN NAMELIST'
  ENDIF
ELSE
  NFPCMAX=MAX(NFPCMAX,NINT(REAL(ISMAX,KIND=JPRB)*PSTRET_MDL))
  DO J=1,NFPDOM
    LFPFIL(J)=(NFMAX(J) > 0 .AND. NFMAX(J) < NFPCMAX)
  ENDDO
  IF (NFPCMAX <= ISMAX) THEN
    CALL FPFILTER(NFPDOM,KRESOL,ISMAX)
  ENDIF
  IF (ANY(LFPFIL)) THEN
    LLFILTER_ACTIVE=.FALSE.
    LLFILTER_ACTIVE=LLFILTER_ACTIVE .OR. (NSPFILP == 3 .AND. NFP3P > 0)
    LLFILTER_ACTIVE=LLFILTER_ACTIVE .OR. (NSPFILT == 3 .AND. NFP3TH > 0)
    LLFILTER_ACTIVE=LLFILTER_ACTIVE .OR. (NSPFILV == 3 .AND. NFP3PV > 0)
    LLFILTER_ACTIVE=LLFILTER_ACTIVE .OR. (NSPFILI == 3 .AND. NFP3I > 0)
    LLFILTER_ACTIVE=LLFILTER_ACTIVE .OR. (NSPFILF == 3 .AND. NFP3F > 0)
    LLFILTER_ACTIVE=LLFILTER_ACTIVE .OR. (NSPFILH == 3 .AND. NFP3H > 0)
    LLFILTER_ACTIVE=LLFILTER_ACTIVE .OR. (NSPFILS == 3 .AND. NFP3S > 0)
    IF (.NOT.LLFILTER_ACTIVE) THEN
      DO JFLD=1,NFP3DF
        DO J=1,JPOSDYN
          IF (CFP3DF(JFLD) == TFP_DYNDS(J)%CLNAME(1:12)) EXIT
        ENDDO
        IF (J <= JPOSDYN) THEN
          IF (TFP_DYNDS(J)%ISF == 3) THEN
            LLFILTER_ACTIVE=.TRUE.
            EXIT
          ENDIF
        ENDIF
      ENDDO
      IF (.NOT.LLFILTER_ACTIVE) THEN
        DO JFLD=1,NFP2DF
          DO J=1,JPOSDYN
            IF (CFP2DF(JFLD) == TFP_DYNDS(J)%CLNAME(1:16)) EXIT
          ENDDO
          IF (J <= JPOSDYN) THEN
            IF (TFP_DYNDS(J)%ISF == 3) THEN
              LLFILTER_ACTIVE=.TRUE.
              EXIT
            ENDIF
          ENDIF
        ENDDO
      ENDIF
    ENDIF
    IF (LLFILTER_ACTIVE) THEN
      IF (LFPRDFIL) THEN
        CALL RDFPFILTER(NFPDOM,KRESOL,NFPCMAX,ICMAX)
      ELSE
        IF (NFPCMAX > ISMAX) THEN
          IF ((.NOT. FP_SERV_C001%LFP_SERVER) .OR. &
            & (.NOT. FP_SERV_C001%LFP_SERVER_FPMTS)) &
            & CALL CPFPFILTER(NFPDOM,KRESOL,NFPCMAX,ICMAX,PSTRET_MDL,RFPMAXDEV)
        ENDIF
      ENDIF
      IF (LFPWRFIL) THEN
!       Use ICMAX instead of NFPCMAX (normally they are equal) to avoid 
!       any risk of changing the matrixes if they are re-written (read+write)
        CALL WRFPFILTER(NFPDOM,KRESOL,ICMAX)
      ENDIF
    ELSE
      WRITE(NULOUT,'(2A)') ' THE POST-PROCESSING REQUEST IS SUCH THAT', &
       & ' THE STRETCHED FILTERS ARE INACTIVE'  
      LFPFIL(:)=.FALSE.
    ENDIF
  ELSE
    WRITE(NULOUT,'(2A)') ' THE POST-PROCESSING RESOLUTION IS NEVER COARSER', &
     & ' THAN THE MODEL RESOLUTION'  
  ENDIF
ENDIF

LFPMAT=(NFPCMAX > ISMAX)

!*       5.    PRINT OUT FINAL VALUES
!              ----------------------

IF(LTRACEFP) THEN
  WRITE(UNIT=NULOUT,FMT='('' MODULE YOMFPF'')')
  WRITE(UNIT=NULOUT,FMT='('' NSPFILP = '',I2,'' NSPFILT = '',I2,'' NSPFILV = '', &
   & I2,'' NSPFILI = '',I2,'' NSPFILH = '',I2, '' NSPFILS = '',I2, &
   & '' NSPFILF = '',I2)') NSPFILP, NSPFILT, NSPFILV,NSPFILI, NSPFILH, NSPFILS, NSPFILF
  WRITE(UNIT=NULOUT,FMT='('' LFPMAT = '',L2,'' LFPBED = '',L2,'' RFPBED = '', &
   & E14.7,'' RFPLTF = '',E14.7,'' NFPCMAX = '',I5,'' RFPMAXDEV = '',E14.7)') &
   & LFPMAT, LFPBED, RFPBED, RFPLTF, NFPCMAX, RFPMAXDEV
  WRITE(UNIT=NULOUT,FMT='('' LFPWRFIL = '',L2,'' LFPRDFIL = '',L2, &
   & '' NFPGLFI = '',I3, '' NFPREADALL = '',I2)') LFPWRFIL, LFPRDFIL, NFPGLFI, NFPREADALL
  IF (NFPDOM > 0) THEN
    WRITE(UNIT=NULOUT,FMT='('' (J, NFMAX, LFPFIL, RFPSEL) '')')
    DO J=1,NFPDOM
      WRITE(UNIT=NULOUT,FMT='(10('' ('',I2,1X,I5,1X,L2,1X,E20.14'')''))') &
       & J,NFMAX(J),LFPFIL(J),RFPSEL(J)  
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUFPF',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPF
