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
USE YOMFPF   , ONLY : NFMAX    ,RFPFIL   ,LFPBE    ,RFPBEG   ,RFPBET   ,&
           &RFPBEP   ,RFPBEH   ,RFPBED   ,LFPFIL   ,LFPBEG   ,LFPBET   ,&
           &LFPBEP   ,LFPBEH   ,LFPBED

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
!     R. El Khatib : 01-04-09 : enable filtering for ECMWF and for spectra + cleanings
!     R. El Khatib : 01-08-07 Pruning options
!     ------------------------------------------------------------------

#endif


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: J, JDOM, JN

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFIL

!     LOCAL REAL SCALARS
REAL_B :: Z1, Z2, ZEPS, ZK, ZNFMAX

#include "namfpf.h"



!     ------------------------------------------------------------------

!*       1.    SET DEFAULT VALUES
!              ------------------

IF (.NOT.LELAM) THEN
  RFPBEG=4._JPRB
  RFPBET=4._JPRB
  RFPBEP=4._JPRB
  RFPBEH=4._JPRB
! Default value of RFPBED for continuity with the previous formulation ;
! gives roughly RFPBED = 3.08
  RFPBED=-LOG(LOG(9._JPRB)/48._JPRB)
ELSE
  RFPBEG=6._JPRB
  RFPBET=6._JPRB
  RFPBEP=6._JPRB
  RFPBEH=6._JPRB
  RFPBED=6._JPRB
ENDIF
IF (LECMWF) THEN
  LFPBEG=.FALSE.
  LFPBET=.FALSE.
  LFPBEP=.FALSE.
  LFPBEH=.FALSE.
  LFPBED=.FALSE.
ELSE
  IF (LFPSPEC) THEN
    LFPBEG=.FALSE.
    LFPBET=.FALSE.
    LFPBEP=.FALSE.
    LFPBEH=.FALSE.
    LFPBED=.FALSE.
  ELSE
    LFPBEG=.TRUE.
    LFPBET=.TRUE.
    LFPBEP=.TRUE.
    LFPBEH=.TRUE.
    LFPBED=.TRUE.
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

IF (LFPSPEC) THEN
  LFPBEG=.FALSE.
  LFPBET=.FALSE.
  LFPBEP=.FALSE.
  LFPBEH=.FALSE.
  LFPBED=.FALSE.
ENDIF

! "THX" filters only in arp/ifs and if the output resolution is coarser than the model one :
IF (LFPBED.AND..NOT.LELAM) THEN
  LLFIL=.FALSE.
  ZK=EXP(-RFPBED)
  DO JDOM=1,NFPDOM
    IF (NFMAX(JDOM) < NCMAX) THEN
      LLFIL=.TRUE.
      DO JN=0,NCMAX
        RFPFIL(JN,JDOM)=_HALF_*(_ONE_-TANH(ZK*REAL(JN-NFMAX(JDOM),JPRB)))
      ENDDO
    ENDIF
  ENDDO
  IF (.NOT.LLFIL) THEN
    WRITE(NULOUT,'(2A)') ' THE POST-PROCESSING RESOLUTION IS NEVER COARSER', &
     & ' THAN THE MODEL RESOLUTION'
    WRITE(NULOUT,'(A)') ' => RESET LFPBED TO .FALSE.'
    LFPBED=.FALSE.
  ENDIF
  LFPFIL=LFPBED
ELSE
  LFPFIL=.FALSE.
ENDIF

LFPBE=LFPBEG.OR.LFPBEP.OR.LFPBET.OR.LFPBEH.OR.LFPBED

!*       4.    PRINT OUT FINAL VALUES
!              ----------------------

IF(LTRACEFP) THEN
  WRITE(UNIT=NULOUT,FMT='('' COMMON YOMFPF'')')
  WRITE(UNIT=NULOUT,FMT='('' LFPFIL = '',L2)') LFPFIL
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
