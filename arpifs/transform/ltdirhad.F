      SUBROUTINE LTDIRHAD(CDCONF)


      USE YOMDIM   , ONLY : NDGL     ,NG2D1    ,NG3D1N   ,NSMAX    ,
     &            NLED1    ,NLED2    ,NLED3    ,NLED4    ,NLED5
      USE YOMCT0   , ONLY : NTASKS   ,NPROCA   ,NPRINTLEV,LMLTSK   ,
     &            LIOLPOL  ,LIOFOU1  ,LMLTTH   ,LMESSP   ,LALLOPR
      USE YOMGEM   , ONLY : NMEN
      USE YOMMUL   , ONLY : NTSKCA   ,M
      USE YOMIOS   , ONLY : LTRACEIO ,NVBFDTCA ,NVBFDTCB ,NVBFDTCC ,
     &            NIOLPOL  ,NBLIOLP  ,NIOBFLP  ,NIOFOU1  ,NBLFOU   ,
     &            NIOBFDT  ,NRECDTCA ,NRECDTCB ,NRECDTCC ,NUBLDTCA ,
     &            NUBLDTCB ,NUBLDTCC ,NDSTRFOU ,NBLMIO
      USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT1B ,NLTSGTB  ,
     &            NLTSFTB
      USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M
      USE YOMMP    , ONLY : MYSETB   ,NUMLL    ,NPSP
      USE YOMMPAUX , ONLY : TIMCOM
      USE YOMLUN   , ONLY : NULOUT

#ifdef DOC

!**** *LTDIRHAD* - Caller for direct Legendre transform - adjoint

!     Purpose.
!     --------
!        Prepare for calling direct Legendre transform by setting
!        up IO-scheme etc. Call LTDIRMAD - multi-tasking interface
!        to Direct Legendre trasforms.

!**   Interface.
!     ----------
!        *CALL* *LTDIRHAD(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   LTDIRMAD  - Perform inverse Legendre tranform step
!     ----------   BUFUSER - Multi tasking trace history (Cray libs)
!                  MIOBUFR - MIO routine (see doc)
!                  MIOSREC - MIO routine (see doc)
!                  MIOCREC - MIO routine (see doc)
!                  MIOBLDIN- MIO routine (see doc)
!                  MIOPRTAB- MIO routine (see doc)
!                  USER_CLOCK - timing

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-01
!        D. Giard : 93-05-14 CDCONF='T'
!        Modified : 93-06-01 M.Hamrud (call to MIOBLDIN)
!        Modified : 93-11-18 M.Hamrud (only one Fourier workfile)
!        M.Hamrud : 94-11-01 New conf 'G' - vor,div->vor,div
!                    instead of u,v->vor,div
!       L.Isaksen : 95-06-06 Reordering of spectral arrays
!       L.Isaksen : 96-02-20 Adapted for Message Passing
!        D.Dent    : 97-10-06 replace SECOND by USER_CLOCK
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)


      INTERFACE
#include "user_clock.h"
      END INTERFACE

      CHARACTER*1 CDCONF
      CHARACTER*8 CLINFO
      INTEGER IVBUFR(NRECDTCB)
      INTEGER IADDRESS(NDGL),IRECLEN(NDGL)
      REAL ZMIOBUF(NBLMIO)
      EXTERNAL LTDIRMAD

      INTERFACE
#include "trmtol.h"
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
          DO JREC=1,NDGL
            IADDRESS(JREC)=(JREC-1)*NDSTRFOU
            ILEN=(NMEN(JREC)+1)*NUBLDTCA
            IBLKS=(ILEN-1)/512+1
            ILEN=IBLKS*512
            IRECLEN (JREC)=ILEN
          ENDDO
          CALL MIOBLDIN(NIOFOU1,IADDRESS,IRECLEN,NDGL,.TRUE.)
        ELSEIF (CDCONF.EQ.'B') THEN
          DO J=1,NRECDTCB
            IVBUFR(J)=NVBFDTCB(J)
          ENDDO
          CALL MIOCREC(NIOFOU1,IVBUFR,0,NRECDTCB,NDGL,NDSTRFOU,NBLFOU,
     &                 NBLFOU,0)
          DO JREC=1,NDGL
            IADDRESS(JREC)=(JREC-1)*NDSTRFOU
            IRECLEN (JREC)=(NMEN(JREC)+1)*NUBLDTCB
          ENDDO
          CALL MIOBLDIN(NIOFOU1,IADDRESS,IRECLEN,NDGL,.TRUE.)
        ELSEIF (CDCONF.EQ.'C') THEN
          DO J=1,NRECDTCC
            IVBUFR(J)=NVBFDTCC(J)
          ENDDO
          CALL MIOCREC(NIOFOU1,IVBUFR,0,NRECDTCC,NDGL,NDSTRFOU,NBLFOU,
     &                 NBLFOU,0)
          DO JREC=1,NDGL
            IADDRESS(JREC)=(JREC-1)*NDSTRFOU
            IRECLEN (JREC)=(NMEN(JREC)+1)*NUBLDTCC
          ENDDO
          CALL MIOBLDIN(NIOFOU1,IADDRESS,IRECLEN,NDGL,.TRUE.)
        ENDIF
      ENDIF
      IF (CDCONF.EQ.'A' .OR. CDCONF.EQ.'T'.OR.CDCONF.EQ.'G') THEN
        ILENB=NUBLDTCA
      ELSEIF (CDCONF.EQ.'B') THEN
        ILENB=NUBLDTCB
      ELSEIF (CDCONF.EQ.'C') THEN
        ILENB=NUBLDTCC
      ENDIF
      IF(LTRACEIO.AND.(LIOLPOL.OR.LIOFOU1)) THEN
        CALL MIOPRTAB(0,0)
      ENDIF

!*    1.4   ALLOCATE FOURIER COEFFICIENT BUFFER  (LMESSP=.T. CASE)
!*          IT IS DEALLOCATED IN FTDIRHAD

      IF (LMESSP) THEN
        LLP=NPRINTLEV.GE.1.OR.LALLOPR
        ALLOCATE(GT0BUF(NLENGT0B))
        IF(LLP)WRITE(NULOUT,9) 'GT0BUF   ',SIZE(GT0BUF),SHAPE(GT0BUF)
      ENDIF

!*    1.3   MULTI-TASKING.

      IF(LMLTTH) THEN
        CALL USER_CLOCK(PTOTAL_CP=ZSEC)
        ISEC=ZSEC*1000
        WRITE(CLINFO,'(I8.8)') ISEC
        CALL BUFUSER(84,CLINFO)
      ENDIF
      IF(LMLTSK) THEN
        DO JROC=1,NTASKS-1
          NTSKCA(3,JROC)=JROC
          IISTLEN=NLED4*(NLED2+NLED5)+(NLED1+1)*(NLED3+2*NLED2)+
     &            ILENB*NDGL+10000
          NTSKCA(5,JROC)=IISTLEN
          NTSKCA(7,JROC)=0
          CALL TSKSTART(NTSKCA(1,JROC),LTDIRMAD,CDCONF,ZMIOBUF,ILENB)
        ENDDO

        CALL LTDIRMAD(CDCONF,ZMIOBUF,ILENB)

        DO JROC=1,NTASKS-1
          CALL TSKWAIT(NTSKCA(1,JROC))
        ENDDO
      ELSE
        CALL LTDIRMAD(CDCONF,ZMIOBUF,ILENB)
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
        ELSE
          CALL ABOR1(' ltdirhad : invalid cdconf config')
        ENDIF
        IFLDSGT1=2*ILATFLDS
        CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)
        CALL TRMTOL(GT0BUF,NLENGT0B,
     &              NLTSGTB,NLTSFTB,NSTAGT1B,IFLDSGT1)
        CALL USER_CLOCK(PELAPSED_TIME_SINCE=ZCLOCK)
        TIMCOM(3) = TIMCOM(3) + ZCLOCK
      ENDIF

!*    1.4   MULTI-TASKING/IO DIAGNOSTICS

      IF(LTRACEIO.AND.(LIOLPOL.OR.LIOFOU1)) THEN
        CALL MIOPRTAB(0,0)
      ENDIF
      IF(LMLTTH) THEN
        CALL USER_CLOCK(PTOTAL_CP=ZSEC)
        ISEC=ZSEC*1000
        WRITE(CLINFO,'(I8.8)') ISEC
        CALL BUFUSER(85,CLINFO)
      ENDIF

!     ------------------------------------------------------------------

 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END SUBROUTINE LTDIRHAD
