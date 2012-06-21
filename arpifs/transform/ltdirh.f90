      SUBROUTINE LTDIRH(CDCONF)

!**** *LTDIRH* - Caller for direct Legendre transform

!     Purpose.
!     --------
!        Prepare for calling direct Legendre transform by setting
!        up IO-scheme etc. Call LTDIRM - multi-tasking interface
!        to Direct Legendre trasforms.

!**   Interface.
!     ----------
!        *CALL* *LTDIRH(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  see #include below.
!        --------------------

!     Method.
!     -------

!     Externals.   LTDIRM  - Perform inverse Legendre tranform step
!     ----------   BUFUSER - Multi tasking trace history (Cray libs)
!                  MIOBUFR - MIO routine (see doc)
!                  MIOSREC - MIO routine (see doc)
!                  MIOCREC - MIO routine (see doc)
!                  MIOPRTAB- MIO routine (see doc)
!                  TRLTOM  - Transposition routine.
!                  Is called by STEPO.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about spectral transforms.

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original  : 93-03-01
!        D. Giard  : 93-04-19 CDCONF='T'
!        M. Hamrud : 93-11-18 Use only one Fourier buffer
!        R. EL Khatib : 94-04-05 Full-POS implementation
!        M.Hamrud  : 94-11-01 New conf 'G' - vor,div->vor,div
!                    instead of u,v->vor,div
!        L.Isaksen : 95-06-06 Reordering of spectral arrays
!        MPP Group : 95-10-01 Adapted for Message Passing
!        M.Janiskova : 97-04-05 Transform for radiation coeff.
!        K. YESSAD : 97-06-10 A-level parallelisation of FULL-POS spectral fit.
!        D.Dent    : 97-10-06 replace SECOND by USER_CLOCK
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NG2D1    ,NG3D1N   ,NSMAX    ,
     &            NLED1    ,NLED2    ,NLED3    ,NLED4    ,NLED5
      USE YOMCT0   , ONLY : NTASKS   ,NPRTRW   ,LMLTSK   ,LIOLPOL  ,
     &            LIOFOU1  ,LMESSP   ,LWRTC
      USE YOMMUL   , ONLY : NTSKCA   ,M
      USE YOMIOS   , ONLY : LTRACEIO ,NVBFDTCA ,NVBFDTCB ,NVBFDTCC ,
     &            NVBFDTCP ,NIOLPOL  ,NBLIOLP  ,NIOBFLP  ,NIOFOU1  ,
     &            NRECDTC  ,NBLFOU   ,NIOBFDT  ,NRECDTCA ,NRECDTCB ,
     &            NRECDTCC ,NRECDTCP ,NUBLDTCA ,NUBLDTCB ,NUBLDTCC ,
     &            NUBLDTCP ,NDSTRFOU ,NBLMIO   ,NUBLDTTC
      USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT1B ,NLTSGTB  ,
     &            NLTSFTB
      USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M
      USE YOMMP    , ONLY : MYSETV   ,NUMLL    ,NPSP
      USE YOMFP4   , ONLY : NGT1FP

      IMPLICIT LOGICAL(L)



!     DUMMY:
      CHARACTER*1,INTENT(IN) :: CDCONF

!     LOCAL:
      INTEGER IVBUFR(NRECDTC)
      REAL ZMIOBUF(NBLMIO)
      EXTERNAL LTDIRM

      INTERFACE
#include "trltom.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    CALL DIRECT LEGENDRE TRANSFORM.
!              -------------------------------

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
     &               IBUFLEN)
        IF (CDCONF.EQ.'A' .OR. CDCONF.EQ.'T'.OR.CDCONF.EQ.'G') THEN
          DO J=1,NRECDTCA
            IVBUFR(J)=NVBFDTCA(J)
          ENDDO
          CALL MIOCREC(NIOFOU1,IVBUFR,0,NRECDTCA,NDGL,NDSTRFOU,NBLFOU,
     &                 NBLFOU,0)
        ELSEIF(CDCONF.EQ.'B') THEN
          DO J=1,NRECDTCB
            IVBUFR(J)=NVBFDTCB(J)
          ENDDO
          CALL MIOCREC(NIOFOU1,IVBUFR,0,NRECDTCB,NDGL,NDSTRFOU,NBLFOU,
     &                 NBLFOU,0)
        ELSEIF(CDCONF.EQ.'C') THEN
          DO J=1,NRECDTCC
            IVBUFR(J)=NVBFDTCC(J)
          ENDDO
          CALL MIOCREC(NIOFOU1,IVBUFR,0,NRECDTCC,NDGL,NDSTRFOU,NBLFOU,
     &                 NBLFOU,0)
        ELSEIF(CDCONF.EQ.'P') THEN
          DO J=1,NRECDTCP
            IVBUFR(J)=NVBFDTCP(J)
          ENDDO
          CALL MIOCREC(NIOFOU1,IVBUFR,0,NRECDTCP,NDGL,NDSTRFOU,NBLFOU,
     &                 NBLFOU,0)
        ENDIF
      ENDIF
      IF (CDCONF.EQ.'A' .OR. CDCONF.EQ.'T'.OR.CDCONF.EQ.'G') THEN
        ILENB=NUBLDTCA
      ELSEIF(CDCONF.EQ.'B') THEN
        ILENB=NUBLDTCB
      ELSEIF(CDCONF.EQ.'C') THEN
        ILENB=NUBLDTCC
      ELSEIF(CDCONF.EQ.'P') THEN
        ILENB=NUBLDTCP
      ENDIF
      IF (LWRTC) THEN
        ILENTCB=NUBLDTTC
      ENDIF
      IF(LTRACEIO.AND.(LIOLPOL.OR.LIOFOU1)) THEN
        CALL MIOPRTAB(0,0)
      ENDIF


!*       1.2  TRANSPOSITION OF DATA BETWEEN FOURIER AND LEGENDRE SPACE

      IF (NPRTRW.GT.1) THEN

!       Determine number of fields to transpose
!       (same number of fields as output by TRGTOL in ltinvh)

        IF (CDCONF.EQ.'A'.OR.CDCONF.EQ.'T'.OR.CDCONF.EQ.'G') THEN
          ILATFLDS=NUMLL(MYSETV)*NG3D1N+NG2D1*NPSP
        ELSEIF( CDCONF.EQ.'B' )THEN
          ILATFLDS=NUMLL(MYSETV)*NG3D1P+NG2D1*NPSP
        ELSEIF( CDCONF.EQ.'C' )THEN
          ILATFLDS=NUMLL(MYSETV)*NG3D1M+NG2D1*NPSP
        ELSEIF( CDCONF.EQ.'P' )THEN
          ILATFLDS=NGT1FP
        ELSE
          CALL ABOR1(' ltdirh : invalid cdconf config')
        ENDIF
        IF (LWRTC) THEN
          CALL ABOR1(' ltdirh : not implemented for rad.coef.')
        ENDIF
        IFLDSGT1=2*ILATFLDS
        CALL GSTATS(53,0)
        CALL TRLTOM(GT0BUF,NLENGT0B,NLTSGTB,NLTSFTB,NSTAGT1B,IFLDSGT1)
        CALL GSTATS(53,1)
      ENDIF

!*       1.3   MULTI-TASKING.

      CALL GSTATS(3,0)
      IF(LMLTSK) THEN
        DO JROC=1,NTASKS-1
          NTSKCA(3,JROC)=JROC
          IISTLEN=NLED4*(NLED2+NLED5)+(NLED1+1)*(NLED3+2*NLED2)+
     &            ILENB*NDGL+10000
          NTSKCA(5,JROC)=IISTLEN
          NTSKCA(7,JROC)=0
          CALL TSKSTART(NTSKCA(1,JROC),LTDIRM,CDCONF,ZMIOBUF,ILENB
     &                 ,ILENTCB)
        ENDDO

        CALL LTDIRM(CDCONF,ZMIOBUF,ILENB,ILENTCB)

        DO JROC=1,NTASKS-1
          CALL TSKWAIT(NTSKCA(1,JROC))
        ENDDO
      ELSE
        CALL LTDIRM(CDCONF,ZMIOBUF,ILENB,ILENTCB)
      ENDIF
      CALL GSTATS(3,1)

!*    1.4   DEALLOCATE FOURIER COEFFICIENT BUFFER (LMESSP=.T. CASE)
!*            IT HAS BEEN ALLOCATED IN LTINVH

      IF (LMESSP.AND.ALLOCATED(GT0BUF)) DEALLOCATE(GT0BUF)

!*    1.5   IO DIAGNOSTICS

      IF(LTRACEIO.AND.(LIOLPOL.OR.LIOFOU1)) THEN
        CALL MIOPRTAB(0,0)
      ENDIF


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LTDIRH
