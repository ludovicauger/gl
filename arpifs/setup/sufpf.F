      SUBROUTINE SUFPF


      USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
      USE YOMDIM   , ONLY : NCMAX
      USE YOMCT0   , ONLY : LELAM
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMGEM   , ONLY : RSTRET
      USE YOMFPC   , ONLY : CFPFMT   ,NFPDOM   ,LFPSPEC
      USE YOMFPD   , ONLY : NLAT     ,NLON     ,RLATN    ,RLATS    ,
     &            RLONW    ,RLONE
      USE YOMFPG   , ONLY : NFPMAX   ,FPSTRET
      USE YOMFPF   , ONLY : NFMAX    ,RFPFIL   ,NFPWID   ,RFPEPS   ,
     &            RFPBEL   ,RFPBEG   ,RFPBET   ,RFPBEP   ,RFPBEH   ,
     &            RFPBED   ,LFPFIL   ,LFPBEL   ,LFPBEG   ,LFPBET   ,
     &            LFPBEP   ,LFPBEH   ,LFPBED   ,LFPBE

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

      IMPLICIT LOGICAL(L)
#include "namfpf.h"



!     ------------------------------------------------------------------

!*       1.    SET DEFAULT VALUES
!              ------------------


      RFPEPS=0.1
      IF (NCMAX.LE.24) THEN
        NFPWID=12
      ELSEIF (NCMAX.LE.48) THEN
        NFPWID=24
      ELSE
        NFPWID=48
      ENDIF
      IF (.NOT.LELAM) THEN
        RFPBEL=4.
        RFPBEG=4.
        RFPBET=4.
        RFPBEP=4.
        RFPBEH=4.
        RFPBED=4.
      ELSE
        RFPBEL=6.
        RFPBEG=6.
        RFPBET=6.
        RFPBEP=6.
        RFPBEH=6.
        RFPBED=6.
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
      ZEPS=1.E-10
      DO J=1,NFPDOM
        IF (CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'MODEL') THEN
          NFMAX(J)=NINT(REAL(NFPMAX(J))*FPSTRET)
        ELSE
          Z1=(360.*REAL(NLON(J))/MAX(RLONE(J)-RLONW(J),ZEPS)-1.)/3.
          Z2=(360.*REAL(NLAT(J))/MAX(RLATN(J)-RLATS(J),ZEPS)-1.)/3.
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
      Z0=1.E-12
      Z1=1.-1.E-12
      IF (RFPEPS.LE.Z0.OR.RFPEPS.GE.Z1) THEN
        WRITE(NULERR,*) 'ILLEGAL VALUE RFPEPS'
        IERR=IERR+1
      ENDIF
      IF (NFPWID.LE.0) THEN
        WRITE(NULERR,*) 'ILLEGAL VALUE NFPWID'
        IERR=IERR+1
      ENDIF
      IF (IERR.NE.0) THEN
        CALL ABOR1('SUFPF: ABOR1 CALLED')
      ENDIF
      ZK=LOG((1.-RFPEPS)/RFPEPS)/REAL(NFPWID)
!     No filter in ALADIN

      IF (LELAM) LFPFIL=.FALSE.

!     No filtering if the output resolution is never coarser than the model
      IF (LFPFIL) THEN
        IF ((CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'MODEL').AND.
     &   (ABS(FPSTRET-RSTRET).LE.1.E-12)) THEN
          LFPFIL=.FALSE.
        ELSE
          LLFIL=.FALSE.
          DO JDOM=1,NFPDOM
            IF (NFMAX(JDOM).LT.NCMAX) THEN
              LLFIL=.TRUE.
              DO JN=0,NCMAX
                RFPFIL(JN,JDOM)=0.5*(1.-TANH(ZK*REAL(JN-NFMAX(JDOM))))
              ENDDO
            ENDIF
          ENDDO
          LFPFIL=LLFIL
        ENDIF
      ENDIF

      LFPBE=LFPBEL.OR.LFPBEG.OR.LFPBEP.OR.LFPBET.OR.LFPBEH.OR.LFPBED

!*       4.    PRINT OUT FINAL VALUES
!              ----------------------

      WRITE(UNIT=NULOUT,FMT='('' COMMON YOMFPF'')')
      WRITE(UNIT=NULOUT,FMT='('' LFPFIL = '',L2,'' RFPEPS = '',E13.7,
     &      '' NFPWID = '',I4,'' LFPBEL = '',L2,
     &      '' RFPBEL = '',E13.7)') LFPFIL,RFPEPS,NFPWID,LFPBEL, RFPBEL
      WRITE(UNIT=NULOUT,FMT='(
     &      '' LFPBEG = '',L2,'' RFPBEG = '',E13.7,
     &      '' LFPBET = '',L2,'' RFPBET = '',E13.7,
     &      '' LFPBEP = '',L2,'' RFPBEP = '',E13.7,
     &      '' LFPBEH = '',L2,'' RFPBEH = '',E13.7,
     &      '' LFPBED = '',L2,'' RFPBED = '',E13.7
     &     )') LFPBEG,RFPBEG,LFPBET,RFPBET,LFPBEP,RFPBEP,
     &         LFPBEH,RFPBEH,LFPBED,RFPBED
      IF (NFPDOM.GT.0) THEN
        WRITE(UNIT=NULOUT,FMT='('' (J, NFMAX) '')')
        WRITE(UNIT=NULOUT,FMT='(10('' ('',I2,I5,'')''))')
     &   (J,NFMAX(J), J=1,NFPDOM)
      ENDIF


      RETURN
      END SUBROUTINE SUFPF
