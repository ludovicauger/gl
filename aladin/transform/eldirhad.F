      SUBROUTINE ELDIRHAD(CDCONF)


      USE YOMDIM   , ONLY : NDGL     ,NG2D1    ,NG3D1N   ,NSMAX    ,
     &            NLED1    ,NLED2    ,NLED3    ,NLED4    ,NLED5
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMCT0   , ONLY : NTASKS   ,NFFTCR   ,NPRTRW   ,LMLTSK   ,
     &            LIOLPOL  ,LIOFOU1
      USE YOMMUL   , ONLY : NTSKCA   ,M
      USE YOMFFT   , ONLY : NFFTW
      USE YOMIOS   , ONLY : LTRACEIO ,NVBFDTCA ,NVBFDTCB ,NVBFDTCC ,
     &            NVBFDTCP ,NIOLPOL  ,NBLIOLP  ,NIOBFLP  ,NIOFOU1  ,
     &            NRECDTC  ,NBLFOU   ,NIOBFDT  ,NRECDTCA ,NRECDTCB ,
     &            NRECDTCC ,NRECDTCP ,NUBLDTCA ,NUBLDTCB ,NUBLDTCC ,
     &            NUBLDTCP ,NDSTRFOU ,NBLMIO
      USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT1B ,NLTSGTB  ,
     &            NLTSFTB
      USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M
      USE YOMMP    , ONLY : MYSETV   ,NUMLL    ,NPSP

#ifdef DOC

!**** *ELDIRHAD* - Caller for direct meridional FFT - adjoint

!     Purpose.
!     --------
!        Prepare for calling direct Legendre transform by setting
!        up IO-scheme etc. Call ELDIRMAD - multi-tasking interface
!        to Direct Legendre trasforms.

!**   Interface.
!     ----------
!        *CALL* *ELDIRHAD(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   ELDIRMAD  - Perform direct meridonal FFT (adjoiint)
!     ----------   MIOBUFR - MIO routine (see doc)
!                  MIOSREC - MIO routine (see doc)
!                  MIOCREC - MIO routine (see doc)
!                  MIOPRTAB- MIO routine (see doc)


!     Reference.
!     ----------
!        ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!        Modified : 96-08-12 A. Horanyi: rewrite transforms 
!                            according to ARPEGE (based on ELDIRH)
!                   98-12-04 L. Gerard: NPRTRW, MYSETV

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)


      CHARACTER*1 CDCONF
      INTEGER IVBUFR(NRECDTC)
      REAL ZMIOBUF(NBLMIO)
      EXTERNAL ELDIRMAD

      INTERFACE            
#include "trmtol.h"
      END INTERFACE            
!     ------------------------------------------------------------------

!*       1.    CALL DIRECT MERIDIONAL FFT (ADJOINT)
!              ------------------------------------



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

!*       1.2   MULTI-TASKING.

      CALL GSTATS(31,0)
      IF(LMLTSK) THEN
        DO JROC=1,NTASKS-1
          NTSKCA(3,JROC)=JROC
          IISTLEN=NLED4*(NLED2+NLED5)+(NLED1+1)*(NLED3+2*NLED2)+
     &     ILENB*NDGL+10000
          NTSKCA(5,JROC)=IISTLEN
          NTSKCA(7,JROC)=0
#ifdef SX4
           CALL PTFORK(NTSKCA(2,JROC),NTSKCA(3,JROC),
     &           ELDIRMAD,CDCONF,ZMIOBUF,ILENB)
#else
          CALL TSKSTART(NTSKCA(1,JROC),ELDIRMAD,CDCONF,ZMIOBUF,ILENB)   
#endif
        ENDDO

        CALL ELDIRMAD(CDCONF,ZMIOBUF,ILENB,IIWORK)

        DO JROC=1,NTASKS-1
          CALL TSKWAIT(NTSKCA(1,JROC))
        ENDDO
      ELSE
        CALL ELDIRMAD(CDCONF,ZMIOBUF,ILENB,IIWORK)
      ENDIF
      CALL GSTATS(31,1)

!*       1.2.1 TRANSPOSITION OF DATA BETWEEN FOURIER AND SPECTRAL SPACE

      IF (NPRTRW.GT.1) THEN

!       Determine number of fields to transpose
!       (same number of fields as output by TRGTOL in elinvh)

        IF (CDCONF.EQ.'A'.OR.CDCONF.EQ.'T'.OR.CDCONF.EQ.'G')THEN
          ILATFLDS=NUMLL(MYSETV)*NG3D1N+NG2D1*NPSP
        ELSEIF( CDCONF.EQ.'B' )THEN
          ILATFLDS=NUMLL(MYSETV)*NG3D1P+NG2D1*NPSP
        ELSEIF( CDCONF.EQ.'C' )THEN
          ILATFLDS=NUMLL(MYSETV)*NG3D1M+NG2D1*NPSP
        ELSE
          CALL ABOR1(' eldirhad : invalid cdconf config')
        ENDIF
        IFLDSGT1=2*ILATFLDS
        CALL GSTATS(81,0)
        CALL TRMTOL(GT0BUF,NLENGT0B,
     &              NLTSGTB,NLTSFTB,NSTAGT1B,IFLDSGT1)
        CALL GSTATS(81,1)
      ENDIF

!*    1.3   MULTI-TASKING/IO DIAGNOSTICS

      IF(LTRACEIO.AND.(LIOLPOL.OR.LIOFOU1)) THEN
        CALL MIOPRTAB(0,0)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ELDIRHAD
