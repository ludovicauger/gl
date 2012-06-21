      SUBROUTINE ELDIRH(CDCONF)

!**** *ELDIRH* - Caller for  direct meridian FFT in the LAM case

!     Purpose.
!     --------
!        Prepare for calling direct meridian FFT by setting
!        up IO-scheme etc. Call ELDIRM - multi-tasking interface
!        to direct meridian FFT.

!**   Interface.
!     ----------
!        *CALL* *ELDIRH(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   ELDIRM  - Perform meridian FFT
!     ----------   BUFUSER - Multi tasking trace history (Cray libs)
!                  MIOBUFR - MIO routine (see doc)
!                  MIOSREC - MIO routine (see doc)
!                  MIOCREC - MIO routine (see doc)
!                  MIOPRTAB- MIO routine (see doc)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Sylvie Malardel   *aladin*

!     Modifications.
!     --------------
!        Original : 93-04-27
!        Modified  : 95-06-06  F90-LD
!        Modified  : 96-05-20  Patrick Le Moigne: rewrite transforms 
!                              according to Arpege.
!        C. FISCHER: 97-11-26  add CDCONF=P and DEALLOCATE(GT0BUF)
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NG2D1    ,NG3D1N   ,NSMAX    ,
     &            NLED1    ,NLED2    ,NLED3    ,NLED4    ,NLED5
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMCT0   , ONLY : NTASKS   ,NFFTCR   ,NPROCA   ,LMLTSK   ,
     &            LIOLPOL  ,LIOFOU1  ,LMLTTH   ,LMESSP
      USE YOMMUL   , ONLY : NTSKCA   ,M
      USE YOMFFT   , ONLY : NFFTW
      USE YOMIOS   , ONLY : LTRACEIO ,NVBFDTCA ,NVBFDTCB ,NVBFDTCC ,
     &            NVBFDTCP ,NIOLPOL  ,NBLIOLP  ,NIOBFLP  ,NIOFOU1  ,
     &            NRECDTC  ,NBLFOU   ,NIOBFDT  ,NRECDTCA ,NRECDTCB ,
     &            NRECDTCC ,NRECDTCP ,NUBLDTCA ,NUBLDTCB ,NUBLDTCC ,
     &            NUBLDTCP ,NDSTRFOU ,NBLMIO
      USE YOMMP    , ONLY : MYSETB   ,NUMLL    ,NPSP
      USE YOMMPAUX , ONLY : TIMCOM
      USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M
      USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT1B ,NLTSGTB  ,
     &            NLTSFTB
      USE YOMFP4   , ONLY : NGT1FP

      IMPLICIT LOGICAL(L)

      INTERFACE
#include "user_clock.h"
      END INTERFACE


      CHARACTER*1 CDCONF
      CHARACTER*8 CLINFO
      INTEGER IVBUFR(NRECDTC)
      REAL ZMIOBUF(NBLMIO)
      EXTERNAL ELDIRM

      INTERFACE
#include "trltom.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    CALL DIRECT MERIDIAN FFT
!              -----------------



      IIWORK=NDGLSUR*NFFTW*NFFTCR
      M=0

!*       1.1   INITIALIZE IO-SCHEME.

      IPTR=1
      IF(LIOLPOL) THEN
        IMAXRECS=NSMAX+1
        CALL MIOBUFR(NIOLPOL,NIOBFLP,ZMIOBUF,ZMIOBUF,NBLIOLP)
        CALL MIOSREC(NIOLPOL,-1,0,IMAXRECS,0,0)
        IPTR=IPTR+NIOBFLP*NBLIOLP
      ENDIF
      IF(LIOFOU1) THEN
        IMAXRECS=NSMAX+1
        IBUFLEN=NBLFOU*NDGL
        CALL MIOBUFR(NIOFOU1,NIOBFDT,ZMIOBUF(IPTR),ZMIOBUF(IPTR),
     &   IBUFLEN)
        IF (CDCONF.EQ.'A' .OR. CDCONF.EQ.'T'.OR.CDCONF.EQ.'G') THEN
          DO J=1,NRECDTCA
            IVBUFR(J)=NVBFDTCA(J)
          ENDDO
          CALL MIOCREC(NIOFOU1,IVBUFR,0,NRECDTCA,NDGL,NDSTRFOU,
     &     NBLFOU,NBLFOU,0)
        ELSEIF(CDCONF.EQ.'B') THEN
          DO J=1,NRECDTCB
            IVBUFR(J)=NVBFDTCB(J)
          ENDDO
          CALL MIOCREC(NIOFOU1,IVBUFR,0,NRECDTCB,NDGL,NDSTRFOU,
     &     NBLFOU,NBLFOU,0)
        ELSEIF (CDCONF.EQ.'C') THEN
          DO J=1,NRECDTCC
            IVBUFR(J)=NVBFDTCC(J)
          ENDDO
          CALL MIOCREC(NIOFOU1,IVBUFR,0,NRECDTCC,NDGL,NDSTRFOU,
     &     NBLFOU,NBLFOU,0)
        ELSEIF (CDCONF.EQ.'P') THEN
          DO J=1,NRECDTCP
            IVBUFR(J)=NVBFDTCP(J)
          ENDDO
          CALL MIOCREC(NIOFOU1,IVBUFR,0,NRECDTCP,NDGL,NDSTRFOU,
     &     NBLFOU,NBLFOU,0)
        ENDIF
      ENDIF
      IF (CDCONF.EQ.'A' .OR. CDCONF.EQ.'T' .OR. CDCONF.EQ.'G') THEN
        ILENB=NUBLDTCA
      ELSEIF (CDCONF.EQ.'B') THEN
        ILENB=NUBLDTCB
      ELSEIF (CDCONF.EQ.'C') THEN
        ILENB=NUBLDTCC
      ELSEIF (CDCONF.EQ.'P') THEN
        ILENB=NUBLDTCP
      ENDIF
      IF(LTRACEIO.AND.(LIOLPOL.OR.LIOFOU1)) THEN
        CALL MIOPRTAB(0,0)
      ENDIF

!*       1.2  TRANSPOSITION OF DATA BETWEEN FOURIER AND LEGENDRE SPACE

      IF (NPROCA.GT.1) THEN

!       Determine number of fields to transpose
!       (same number of fields as output by TRGTOL in ltinvh)

        IF (CDCONF.EQ.'A'.OR.CDCONF.EQ.'T'.OR.CDCONF.EQ.'G')THEN
          ILATFLDS=NUMLL(MYSETB)*NG3D1N+NG2D1*NPSP
        ELSEIF( CDCONF.EQ.'B' )THEN
          ILATFLDS=NUMLL(MYSETB)*NG3D1P+NG2D1*NPSP
        ELSEIF( CDCONF.EQ.'C' )THEN
          ILATFLDS=NUMLL(MYSETB)*NG3D1M+NG2D1*NPSP
        ELSEIF( CDCONF.EQ.'P' )THEN
          ILATFLDS=NGT1FP
        ELSE
          CALL ABOR1(' eldirh : invalid cdconf config')
        ENDIF
        IFLDSGT1=2*ILATFLDS
        CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)
        CALL TRLTOM(GT0BUF,NLENGT0B,NLTSGTB,NLTSFTB,NSTAGT1B,IFLDSGT1)
        CALL USER_CLOCK(PELAPSED_TIME_SINCE=ZCLOCK)
        TIMCOM(3) = TIMCOM(3) + ZCLOCK
      ENDIF

!*       1.3   MULTI-TASKING.


      IF (LMLTTH) THEN
        CALL USER_CLOCK(PTOTAL_CP=ZSEC)
        ISEC=ZSEC*1000
        WRITE(CLINFO,'(I8.8)') ISEC
        CALL BUFUSER(68,CLINFO)
      ENDIF
      IF(LMLTSK) THEN
        DO JROC=1,NTASKS-1
          NTSKCA(3,JROC)=JROC
          IISTLEN=NLED4*(NLED2+NLED5)+(NLED1+1)*(NLED3+2*NLED2)+
     &     ILENB*NDGL+10000
          NTSKCA(5,JROC)=IISTLEN
          NTSKCA(7,JROC)=0
#ifdef SX4
           CALL PTFORK(NTSKCA(2,JROC),NTSKCA(3,JROC),
     &           ELDIRM,CDCONF,ZMIOBUF,ILENB)
#else
          CALL TSKSTART(NTSKCA(1,JROC),ELDIRM,CDCONF,ZMIOBUF,ILENB)
#endif
        ENDDO

        CALL ELDIRM(CDCONF,ZMIOBUF,ILENB,IIWORK)

        DO JROC=1,NTASKS-1
          CALL TSKWAIT(NTSKCA(1,JROC))
        ENDDO
      ELSE
        CALL ELDIRM(CDCONF,ZMIOBUF,ILENB,IIWORK)
      ENDIF
      
!*    1.4   DEALLOCATE FOURIER COEFFICIENT BUFFER (LMESSP=.T. CASE)
!*            IT HAS BEEN ALLOCATED IN ELINVH

      IF (LMESSP.AND.ALLOCATED(GT0BUF)) DEALLOCATE(GT0BUF)

!*    1.5   MULTI-TASKING/IO DIAGNOSTICS

      IF(LTRACEIO.AND.(LIOLPOL.OR.LIOFOU1)) THEN
        CALL MIOPRTAB(0,0)
      ENDIF
      IF(LMLTTH) THEN
        CALL USER_CLOCK(PTOTAL_CP=ZSEC)
        ISEC=ZSEC*1000
        WRITE(CLINFO,'(I8.8)') ISEC
        CALL BUFUSER(69,CLINFO)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ELDIRH
