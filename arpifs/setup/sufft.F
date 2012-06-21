      SUBROUTINE SUFFT

!**** *SUFFT * - Routine to set up constants used for FFT transforms

!     Purpose.
!     --------
!           Initialization of YOMFFT
!**   Interface.
!     ----------
!        *CALL* *SUFFT*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :   Common YOMDIM
!        --------------------   Common YOMFFT

!     Method.
!     -------
!         Calls SET99 to set up TRIGS and IFAX.

!     Externals.
!     ----------
!           SET99 in ECLIB.
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!      ECLIB documntation.

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-18
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCT0   , ONLY : NFFTCR   ,NPRINTLEV,LRPOLE   ,LMESSP   ,
     &            LALLOPR
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMDIM   , ONLY : NDGLL    ,NDGSUR   ,NDLON
      USE YOMFFT   , ONLY : TRIGS    ,NFAX     ,NFFTW    ,NMAIMU   ,
     &            NMADMU
      USE YOMGEM   , ONLY : NLOEN

      IMPLICIT LOGICAL(L)
#include "namfft.h"

!     ------------------------------------------------------------------

!*       1.    INITIALIZE FFT.
!              ---------------

!     1.1 Set implicit default values

      NMAIMU=5
      NMADMU=8
      NFFTW=64

!     1.2 Modify default values according to LECMWF

      IF (LECMWF) THEN
      ELSE
        NMAIMU=8
        NMADMU=8
        NFFTW=640
      ENDIF

!     1.3 Allocate FAX and TRIGS to cover local latitude range

      IF ((.NOT.LMESSP).AND.LRPOLE.AND.(NDGSUR.GT.0)) THEN
        INCR=1
      ELSE
        INCR=0
      ENDIF

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      ALLOCATE(TRIGS(NDLON*NFFTCR,1-INCR:NDGLL+INCR))
      IF(LLP)WRITE(NULOUT,9) 'TRIGS    ',SIZE(TRIGS),SHAPE(TRIGS)
      ALLOCATE(NFAX(19,1-INCR:NDGLL+INCR))
      IF(LLP)WRITE(NULOUT,9) 'NFAX     ',SIZE(NFAX),SHAPE(NFAX)

      CALL POSNAM(NULNAM,'NAMFFT')
      READ(NULNAM,NAMFFT)
      NFFTW=MAX(64,NFFTW)
      WRITE(UNIT=NULOUT,FMT='('' NFFTW = '',I6,
     &  '' NMAIMU = '',I6,'' NMADMU = '',I6)')NFFTW,NMAIMU,NMADMU

      IF(NFFTCR.EQ.1) THEN
        DO JGL=1-INCR,NDGLL+INCR
          CALL SET99(TRIGS(1,JGL),NFAX(1,JGL),NLOEN(JGL))
        ENDDO
      ELSEIF(NFFTCR.EQ.2)THEN
        DO JGL=1-INCR,NDGLL+INCR
          CALL FFTFAX(NLOEN(JGL),NFAX(1,JGL),TRIGS(1,JGL))
        ENDDO
      ELSE
        CALL ABOR1('ERROR NFFTCR')
      ENDIF

!     ------------------------------------------------------------------

 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END SUBROUTINE SUFFT
