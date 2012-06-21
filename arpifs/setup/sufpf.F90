SUBROUTINE SUFPF


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
USE YOMDIM   , ONLY : NCMAX
USE YOMCT0   , ONLY : LELAM
USE YOMCT0B  , ONLY : LECMWF
USE YOMGEM   , ONLY : RSTRET
USE YOMFPC   , ONLY : CFPFMT   ,NFPDOM   ,LFPSPEC  ,LTRACEFP
USE YOMFPD   , ONLY : NLAT     ,NLON     ,RLATN    ,RLATS    ,RLONW    ,RLONE
USE YOMFPG   , ONLY : NFPMAX   ,FPSTRET
USE YOMFPF   , ONLY : NFMAX    ,RFPFIL   ,NFPWID   ,RFPEPS   ,&
            &RFPBEL   ,RFPBEG   ,RFPBET   ,RFPBEP   ,RFPBEH   ,&
            &RFPBED   ,LFPFIL   ,LFPBEL   ,LFPBEG   ,LFPBET   ,&
            &LFPBEP   ,LFPBEH   ,LFPBED   ,LFPBE

#ifdef DOC

!**** *SUFPF*  - SET UP POST-PROCESSING SPECTRAL FILTER

!     PURPOSE.
!     --------
!        To initialize the profile of the spectral post-processing filter

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPF*

!        EXPLICIT ARGUMENTS
!        --------------------
!           None.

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
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!     g. radnoti 95-01-30: no filter in ALADIN
!     R. EL KHATIB : 97-07-25 : safer computation of NFMAX in ALADIN
!     ------------------------------------------------------------------

#endif


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, J, JDOM, JN

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFIL

!     LOCAL REAL SCALARS
REAL_B :: Z0, Z1, Z2, ZEPS, ZK, ZNFMAX

#include "namfpf.h"



!     ------------------------------------------------------------------

!*       1.    SET DEFAULT VALUES
!              ------------------


RFPEPS=0.1_JPRB
IF (NCMAX <= 24) THEN
  NFPWID=12
ELSEIF (NCMAX <= 48) THEN
  NFPWID=24
ELSE
  NFPWID=48
ENDIF
IF (.NOT.LELAM) THEN
  RFPBEL=4._JPRB
  RFPBEG=4._JPRB
  RFPBET=4._JPRB
  RFPBEP=4._JPRB
  RFPBEH=4._JPRB
  RFPBED=4._JPRB
ELSE
  RFPBEL=6._JPRB
  RFPBEG=6._JPRB
  RFPBET=6._JPRB
  RFPBEP=6._JPRB
  RFPBEH=6._JPRB
  RFPBED=6._JPRB
ENDIF
IF (LFPSPEC.OR.LECMWF) THEN
  LFPBEL=.FALSE.
  LFPBEG=.FALSE.
  LFPBET=.FALSE.
  LFPBEP=.FALSE.
  LFPBEH=.FALSE.
  LFPBED=.FALSE.
  LFPFIL=.FALSE.
ELSE
  LFPBEL=.FALSE.
  LFPBEG=.TRUE.
  LFPBET=.TRUE.
  LFPBEP=.TRUE.
  LFPBEH=.TRUE.
  IF (.NOT.LELAM) THEN
    LFPBED=.FALSE.
    LFPFIL=.TRUE.
  ELSE
    LFPBED=.TRUE.
    LFPFIL=.FALSE.
  ENDIF
ENDIF
ZEPS=1.E-10_JPRB
DO J=1,NFPDOM
  IF (CFPFMT == 'GAUSS'.OR.CFPFMT == 'MODEL') THEN
    NFMAX(J)=NINT(REAL(NFPMAX(J),JPRB)*FPSTRET)
  ELSE
    Z1=(360._JPRB*REAL(NLON(J),JPRB)/MAX(RLONE(J)-RLONW(J),ZEPS)-_ONE_)/ &
     &3._JPRB
    Z2=(360._JPRB*REAL(NLAT(J),JPRB)/MAX(RLATN(J)-RLATS(J),ZEPS)-_ONE_)/ &
     &3._JPRB
    ZNFMAX=MIN(Z1,Z2)
    NFMAX(J)=INT(ZNFMAX)
  ENDIF
ENDDO


!*       2.    READ NAMELIST
!              -------------

CALL POSNAM(NULNAM,'NAMFPF')
READ(NULNAM,NAMFPF)


!*       3.    CHECK NAMELIST VALUES AND COMPUTE FILTER
!              ----------------------------------------


!     Control filter parameters
IERR=0
Z0=1.E-12_JPRB
Z1=_ONE_-1.E-12_JPRB
IF (RFPEPS <= Z0.OR.RFPEPS >= Z1) THEN
  WRITE(NULERR,*) 'ILLEGAL VALUE RFPEPS'
  IERR=IERR+1
ENDIF
IF (NFPWID <= 0) THEN
  WRITE(NULERR,*) 'ILLEGAL VALUE NFPWID'
  IERR=IERR+1
ENDIF
IF (IERR /= 0) THEN
  CALL ABOR1('SUFPF: ABOR1 CALLED')
ENDIF
ZK=LOG((_ONE_-RFPEPS)/RFPEPS)/REAL(NFPWID,JPRB)
!     No filter in ALADIN

IF (LELAM) LFPFIL=.FALSE.

!     No filtering if the output resolution is never coarser than the model
IF (LFPFIL) THEN
  IF ((CFPFMT == 'GAUSS'.OR.CFPFMT == 'MODEL').AND.&
   &(ABS(FPSTRET-RSTRET) <= 1.E-12_JPRB)) THEN
    LFPFIL=.FALSE.
  ELSE
    LLFIL=.FALSE.
    DO JDOM=1,NFPDOM
      IF (NFMAX(JDOM) < NCMAX) THEN
        LLFIL=.TRUE.
        DO JN=0,NCMAX
          RFPFIL(JN,JDOM)=_HALF_*(_ONE_-TANH(ZK*REAL(JN-NFMAX(JDOM),JPRB)))
        ENDDO
      ENDIF
    ENDDO
    LFPFIL=LLFIL
  ENDIF
ENDIF

LFPBE=LFPBEL.OR.LFPBEG.OR.LFPBEP.OR.LFPBET.OR.LFPBEH.OR.LFPBED

!*       4.    PRINT OUT FINAL VALUES
!              ----------------------

IF(LTRACEFP) THEN
  WRITE(UNIT=NULOUT,FMT='('' COMMON YOMFPF'')')
  WRITE(UNIT=NULOUT,FMT='('' LFPFIL = '',L2,'' RFPEPS = '',E13.7,&
      &'' NFPWID = '',I4,'' LFPBEL = '',L2,&
      &'' RFPBEL = '',E13.7)') LFPFIL,RFPEPS,NFPWID,LFPBEL, RFPBEL
  WRITE(UNIT=NULOUT,FMT='(&
      &'' LFPBEG = '',L2,'' RFPBEG = '',E13.7,&
      &'' LFPBET = '',L2,'' RFPBET = '',E13.7,&
      &'' LFPBEP = '',L2,'' RFPBEP = '',E13.7,&
      &'' LFPBEH = '',L2,'' RFPBEH = '',E13.7,&
      &'' LFPBED = '',L2,'' RFPBED = '',E13.7 &
     &)') LFPBEG,RFPBEG,LFPBET,RFPBET,LFPBEP,RFPBEP,&
         &LFPBEH,RFPBEH,LFPBED,RFPBED
  IF (NFPDOM > 0) THEN
    WRITE(UNIT=NULOUT,FMT='('' (J, NFMAX) '')')
    WRITE(UNIT=NULOUT,FMT='(10('' ('',I2,I5,'')''))')(J,NFMAX(J), J=1,NFPDOM)
  ENDIF
ENDIF


RETURN
END SUBROUTINE SUFPF
