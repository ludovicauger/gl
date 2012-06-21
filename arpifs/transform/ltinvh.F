      SUBROUTINE LTINVH(CDCONF)

!**** *LTINVH* - Caller for inverse Legendre transform

!     Purpose.
!     --------
!        Prepare for calling inverse legendre transform by setting
!        up IO-scheme etc. Call LTINVM - multi-tasking interface
!        to Inverse Legendre trasforms.

!**   Interface.
!     ----------
!        *CALL* *LTINVH(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  Spectral arrays.
!        --------------------

!     Method.
!     -------

!     Externals.   LTINVM  - Perform inverse Legendre tranform step
!     ----------   MIOBUFR - MIO routine (see doc)
!                  MIOSREC - MIO routine (see doc)
!                  MIOCREC - MIO routine (see doc)
!                  MIOPRTAB- MIO routine (see doc)
!                  MIOBLDIN- MIO routine (see doc)
!                  TRMTOL  - Transposition routine.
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
!        Original : 93-03-01
!        Modified : 93-06-01 M.Hamrud (call to MIOBLDIN)
!        Modified : 93-11-18 M.Hamrud (only one Fourier file)
!        Modified : 94-04-06 R. El Khatib (Full-POS implementation)
!        Modified : 95-06-06 L.Isaksen - Reordering of spectral arrays
!        Modified : 95-10-01 MPP Group - Adapted for Message Passing
!        Modified : 97-04-05 M.Janiskova-Transform for radiation coeff.
!        Modified : 97-01-29 M.Hamrud - cleaning/F90
!        Modified : 97-06-10 K.Yessad 
!                   A-level parallelisation of FULL-POS spectral fit.
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NSMAX    ,NLEI1    ,NLEI2    ,
     &            NLEI3    ,NLEI4
      USE YOMCT0   , ONLY : NTASKS   ,NPROCA   ,NPRINTLEV,LMLTSK   ,
     &            LIOLPOL  ,LIOFOU1  ,LIOFOU15 ,LMESSP   ,LALLOPR  ,
     &            LRETC
      USE YOMMUL   , ONLY : NTSKCA   ,M
      USE YOMIOS   , ONLY : JPLWFIO  ,LTRACEIO ,NVBFITB  ,NVBFITD  ,
     &            NVBFITB5 ,NVBFITD5 ,NVBFITP  ,NIOLPOL  ,NBLIOLP  ,
     &            NIOBFLP  ,NIOFOU1  ,NIOBFIT  ,NRECITB  ,NRECITD  ,
     &            NRECITP  ,NRECIT   ,NBLFOU   ,NUBLITB  ,NUBLITD  ,
     &            NUBLITP  ,NIOFOU15 ,NIOBFIT5 ,NRECITB5 ,NRECITD5 ,
     &            NUBLITB5 ,NUBLITD5 ,NDSTRFOU5,NUBLDTCA ,NDSTRFOU ,
     &            NBLMIO   ,NUBLITTC
      USE YOMGEM   , ONLY : NMEN
      USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B ,NLTSGTB  ,
     &            NLTSFTB
      USE YOMGT5B  , ONLY : NLENGT5B ,GT5BUF   ,NSTAGT5B
      USE YOMLUN   , ONLY : NULOUT
      USE YOMMPAUX , ONLY : TIMCOM
      USE YOMFP4   , ONLY : NGT0FPB

      IMPLICIT LOGICAL(L)


      INTERFACE
#include "user_clock.h"
      END INTERFACE

!     DUMMY:
      CHARACTER*1,INTENT(IN) :: CDCONF

!     LOCAL
      CHARACTER*8 CLINFO
      INTEGER IVBUFR(NRECIT)
      INTEGER IADDRESS(NDGL),IRECLEN(NDGL)
      REAL ZMIOBUF(NBLMIO)
      EXTERNAL LTINVM

      INTERFACE
#include "trmtol.h"
      END INTERFACE

!     ------------------------------------------------------------------

!  CDCONF Definition for INVERSE LEGENDRE TRANSFORM 

!                      Spectral data 
!                  SPA3    SPA5    SPA7
!                 ------------------------
!   Derivatives  |Yes No |Yes No |Yes No | 
! ----------------------------------------
!                |       |       |       |
!    F       T0  | A  G  | B  H  | C  I  |
!    o D         |       |       |       |
!    u a         |-----------------------|
!    r t         |       |       |       |
!    i a     T5  | D  J  | E  K  | F  L  |
!    e           |       |       |       |
!    r           |-----------------------|


!*       1.    CALL INVERSE LEGENDRE TRANSFORM.
!              --------------------------------

      IF (CDCONF.NE.'0')THEN
        M = 0

!*       1.1   INITIALIZE IO-SCHEME.

        IPTR = 1
        IF (LIOLPOL) THEN
          IMAXRECS = NSMAX+1
          CALL MIOBUFR(NIOLPOL,NIOBFLP,ZMIOBUF(IPTR),ZMIOBUF(IPTR)
     &                ,NBLIOLP)
          CALL MIOSREC(NIOLPOL,-1,0,IMAXRECS,0,0)
          IPTR = IPTR+NIOBFLP*NBLIOLP
        ENDIF

        LLABC = CDCONF.EQ.'A'.OR.CDCONF.EQ.'B'.OR.CDCONF.EQ.'C'
        LLDEF = CDCONF.EQ.'D'.OR.CDCONF.EQ.'E'.OR.CDCONF.EQ.'F'
        LLGHI = CDCONF.EQ.'G'.OR.CDCONF.EQ.'H'.OR.CDCONF.EQ.'I'
        LLJKL = CDCONF.EQ.'J'.OR.CDCONF.EQ.'K'.OR.CDCONF.EQ.'L'
        LLDERR = LLE(CDCONF,'F')
        IF ((LLABC.OR.LLGHI).AND.LIOFOU1) THEN
          IMAXRECS = NSMAX+1
          IBUFLEN = NBLFOU*NDGL
          CALL MIOBUFR(NIOFOU1,NIOBFIT,ZMIOBUF(IPTR),ZMIOBUF(IPTR),
     &                 IBUFLEN)
          IF (LLDERR) THEN
            DO J=1,NRECITD
              IVBUFR(J) = NVBFITD(J)
            ENDDO
            CALL MIOCREC(NIOFOU1,IVBUFR,0,NRECITD,NDGL,NDSTRFOU,
     &                      NBLFOU,NBLFOU,0)
            ILENB = NUBLITD
            DO JREC=1,NDGL
              IADDRESS(JREC) = (JREC-1)*NDSTRFOU
              ILEN = (NMEN(JREC)+1)*NUBLITD
              IBLKS = (ILEN-1)/JPLWFIO+1
              ILEN = IBLKS*JPLWFIO
              IRECLEN (JREC) = ILEN
            ENDDO
            CALL MIOBLDIN(NIOFOU1,IADDRESS,IRECLEN,NDGL,.TRUE.)
          ELSE
            DO J=1,NRECITB
              IVBUFR(J) = NVBFITB(J)
            ENDDO
            CALL MIOCREC(NIOFOU1,IVBUFR,0,NRECITB,NDGL,NDSTRFOU,
     &                   NBLFOU,NBLFOU,0)
            ILENB = NUBLITB
            DO JREC=1,NDGL
              IADDRESS(JREC) = (JREC-1)*NDSTRFOU
              ILEN = (NMEN(JREC)+1)*NUBLITB
              IBLKS = (ILEN-1)/JPLWFIO+1
              ILEN = IBLKS*JPLWFIO
              IRECLEN (JREC) = ILEN
            ENDDO
            CALL MIOBLDIN(NIOFOU1,IADDRESS,IRECLEN,NDGL,.TRUE.)
          ENDIF
        ELSEIF ((LLDEF.OR.LLJKL).AND.LIOFOU15) THEN
          IMAXRECS = NSMAX+1
          IBUFLEN = NBLFOU*NDGL
          CALL MIOBUFR(NIOFOU15,NIOBFIT5,ZMIOBUF(IPTR),ZMIOBUF(IPTR),
     &                 IBUFLEN)
          IF (LLDERR) THEN
            DO J=1,NRECITD5
              IVBUFR(J) = NVBFITD5(J)
            ENDDO
            CALL MIOCREC(NIOFOU15,IVBUFR,0,NRECITD5,NDGL,NDSTRFOU5,
     &                      NBLFOU,NBLFOU,0)
            ILENB = NUBLITD5
            DO JREC=1,NDGL
              IADDRESS(JREC) = (JREC-1)*NDSTRFOU5
              ILEN = (NMEN(JREC)+1)*NUBLITD5
              IBLKS = (ILEN-1)/JPLWFIO+1
              ILEN = IBLKS*JPLWFIO
              IRECLEN (JREC) = ILEN
            ENDDO
            CALL MIOBLDIN(NIOFOU15,IADDRESS,IRECLEN,NDGL,.TRUE.)
          ELSE
            DO J=1,NRECITB5
              IVBUFR(J) = NVBFITB5(J)
            ENDDO
            CALL MIOCREC(NIOFOU15,IVBUFR,0,NRECITB5,NDGL,NDSTRFOU5,
     &                   NBLFOU,NBLFOU,0)
            ILENB = NUBLITB5
            DO JREC=1,NDGL
              IADDRESS(JREC) = (JREC-1)*NDSTRFOU5
              ILEN = (NMEN(JREC)+1)*NUBLITB5
              IBLKS = (ILEN-1)/JPLWFIO+1
              ILEN = IBLKS*JPLWFIO
              IRECLEN (JREC) = ILEN
            ENDDO
            CALL MIOBLDIN(NIOFOU15,IADDRESS,IRECLEN,NDGL,.TRUE.)
          ENDIF
        ELSEIF ((CDCONF.EQ.'P').AND.LIOFOU1) THEN
          IMAXRECS=NSMAX+1
          IBUFLEN=NBLFOU*NDGL
          CALL MIOBUFR(NIOFOU1,NIOBFIT,ZMIOBUF(IPTR),ZMIOBUF(IPTR),
     &                 IBUFLEN)
          DO J=1,NRECITP
            IVBUFR(J)=NVBFITP(J)
          ENDDO
          CALL MIOCREC(NIOFOU1,IVBUFR,0,NRECITP,NDGL,NDSTRFOU,
     &                 NBLFOU,NBLFOU,0)
          ILENB=NUBLITP
          DO JREC=1,NDGL
            IADDRESS(JREC)=(JREC-1)*NDSTRFOU
            ILEN=(NMEN(JREC)+1)*NUBLITP
            IBLKS=(ILEN-1)/JPLWFIO+1
            ILEN=IBLKS*JPLWFIO
            IRECLEN (JREC)=ILEN
          ENDDO
          CALL MIOBLDIN(NIOFOU1,IADDRESS,IRECLEN,NDGL,.TRUE.)
        ENDIF

        IF(LLABC.OR.LLGHI) THEN
          IF(LLDERR) THEN
            ILENB=NUBLITD
            IFLDSGT0=NUBLITD
          ELSE
            ILENB=NUBLITB
            IFLDSGT0=NUBLITB
          ENDIF
        ELSEIF(LLDEF.OR.LLJKL) THEN
          IF(LLDERR) THEN
            ILENB=NUBLITD5
            IFLDSGT5=NUBLITD5
          ELSE
            ILENB=NUBLITB5
            IFLDSGT5=NUBLITB5
          ENDIF
        ELSEIF(CDCONF.EQ.'M') THEN
          ILENB=NUBLDTCA
          IFLDSGT0=NUBLDTCA
        ELSEIF(CDCONF.EQ.'P') THEN
          ILENB=NUBLITP
          IFLDSGT0=2*NGT0FPB
        ENDIF
        IF (LRETC) THEN
          ILENTCB=NUBLITTC
        ENDIF

!*       1.2   ALLOCATE FOURIER COEFFICIENT BUFFER  (LMESSP=.T. CASE)
!*             IT IS DEALLOCATED IN FTINVH

        IF (LMESSP.AND.(LLABC.OR.LLGHI.OR.CDCONF.EQ.'P'.OR.
     &                                    CDCONF.EQ.'M'    )) THEN
          LLP=NPRINTLEV.GE.1.OR.LALLOPR
          ALLOCATE(GT0BUF(NLENGT0B))
          IF(LLP)WRITE(NULOUT,9)'GT0BUF   ',SIZE(GT0BUF),SHAPE(GT0BUF)
        ENDIF

!*       1.3   MULTI-TASKING.

        IF (LMLTSK) THEN
          DO JROC=1,NTASKS-1
            NTSKCA(3,JROC)=JROC
            IISTLEN=NLEI1*NLEI2+(NLEI3+1)*(NLEI4+2*NLEI2)+
     &       ILENB*NDGL+10000
            NTSKCA(5,JROC)=IISTLEN
            NTSKCA(7,JROC)=0
            CALL TSKSTART(NTSKCA(1,JROC),LTINVM,CDCONF,ZMIOBUF,ILENB
     &                   ,ILENTCB)
          ENDDO

          CALL LTINVM(CDCONF,ZMIOBUF,ILENB,ILENTCB)

          DO JROC=1,NTASKS-1
            CALL TSKWAIT(NTSKCA(1,JROC))
          ENDDO
        ELSE
          CALL LTINVM(CDCONF,ZMIOBUF,ILENB,ILENTCB)
        ENDIF

        IF (NPROCA.GT.1) THEN
          CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)
          IF (LLABC.OR.LLGHI) THEN
            CALL TRMTOL(GT0BUF,NLENGT0B,
     &       NLTSGTB,NLTSFTB,NSTAGT0B,IFLDSGT0)
          ELSEIF (LLDEF.OR.LLJKL) THEN
            CALL TRMTOL(GT5BUF,NLENGT5B,
     &       NLTSGTB,NLTSFTB,NSTAGT5B,IFLDSGT5)
          ELSEIF (CDCONF.EQ.'P'.OR.CDCONF.EQ.'M') THEN
            CALL TRMTOL(GT0BUF,NLENGT0B,
     &       NLTSGTB,NLTSFTB,NSTAGT0B,IFLDSGT0)
          ELSE
            CALL ABOR1(
     &       'LTINVH: CONFIG. NOT SUPPORTED FOR MESSAGE PASSING')
          ENDIF
          IF (LRETC) THEN
            CALL ABOR1('LTINVH: not implemented for.rad.coeff.')
          ENDIF
          CALL USER_CLOCK(PELAPSED_TIME_SINCE=ZCLOCK)
          TIMCOM(2)=TIMCOM(2)+ZCLOCK
        ENDIF

!*       1.4   MULTI-TASKING/IO DIAGNOSTICS

        IF (LTRACEIO.AND.(LIOLPOL.OR.LIOFOU1)) THEN
          CALL MIOPRTAB(0,0)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
      RETURN
      END SUBROUTINE LTINVH

