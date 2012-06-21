SUBROUTINE LTINVHAD(CDCONF)

!**** *LTINVHAD* - Caller for inverse Legendre transform - adjoint

!     Purpose.
!     --------
!        Prepare for calling inverse legendre transform by setting
!        up IO-scheme etc. Call LTINVMADAD - multi-tasking interface
!        to Inverse Legendre trasforms.

!**   Interface.
!     ----------
!        *CALL* *LTINVHAD(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  Spectral arrays.
!        --------------------

!     Method.
!     -------

!     Externals.   LTINVMADAD- Perform inverse Legendre tranform step
!     ----------   MIOBUFR - MIO routine (see doc)
!                  MIOSREC - MIO routine (see doc)
!                  MIOCREC - MIO routine (see doc)
!                  MIOPRTAB- MIO routine (see doc)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-01
!        Modified : 93-11-18 M.Hamrud (only one Fourier file)
!        Modified : 95-06-06 L.Isaksen - Reordering of spectral arrays
!        Modified : 97-01-29 M.Hamrud - cleaning/F90
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NG2D1    ,NG2D5    ,NG3D5    ,&
            &NG3D1N   ,NFLILT0  ,NSMAX    ,NLEI1    ,NLEI2    ,&
            &NLEI3    ,NLEI4
USE YOMCT0   , ONLY : NTASKS   ,NPRTRW   ,LMLTSK   ,LIOLPOL  ,&
            &LIOFOU1  ,LIOFOU15 ,LMESSP
USE YOMMUL   , ONLY : NTSKCA   ,M
USE YOMIOS   , ONLY : LTRACEIO ,NVBFITB  ,NVBFITD  ,NVBFITB5 ,&
            &NVBFITD5 ,NIOLPOL  ,NBLIOLP  ,NIOBFLP  ,NIOFOU1  ,&
            &NIOBFIT  ,NRECITB  ,NRECITD  ,NBLFOU   ,NUBLITB  ,&
            &NUBLITD  ,NIOFOU15 ,NIOBFIT5 ,NRECITB5 ,NRECITD5 ,&
            &NUBLITB5 ,NUBLITD5 ,NDSTRFOU5,NDSTRFOU ,NBLMIO
USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT1B ,NLTSGTB  ,NLTSFTB
USE YOMGTXB  , ONLY : GTXBUF   
USE YOMGT5B  , ONLY : NLENGT5B ,GT5BUF   ,NSTAGT5B
USE YOMMP    , ONLY : MYSETV   ,NUMLL    ,NPSP
USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M


IMPLICIT NONE




CHARACTER*1 CDCONF
INTEGER_M :: IVBUFR(NRECITD)
REAL_B :: ZMIOBUF(NBLMIO)
EXTERNAL LTINVMAD

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUFLEN, IFLDSGT1, IFLDSGT5, IISTLEN, ILATFLDS,&
             &ILENB, IMAXRECS, IPTR, J, JROC

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLABC, LLDEF, LLDERR, LLGHI, LLJKL


INTERFACE
#include "trltom.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    CALL INVERSE LEGENDRE TRANSFORM.
!              --------------------------------

IF (CDCONF /= '0')THEN
  M = 0

!*       1.1   INITIALIZE IO-SCHEME.

  IPTR = 1
  IF (LIOLPOL) THEN
    IMAXRECS = NSMAX+1
    CALL MIOBUFR(NIOLPOL,NIOBFLP,ZMIOBUF(IPTR),ZMIOBUF(IPTR),NBLIOLP)
    CALL MIOSREC(NIOLPOL,-1,0,IMAXRECS,0,0)
    IPTR=IPTR+NIOBFLP*NBLIOLP
  ENDIF

  LLABC = CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'C'
  LLDEF = CDCONF == 'D'.OR.CDCONF == 'E'.OR.CDCONF == 'F'
  LLGHI = CDCONF == 'G'.OR.CDCONF == 'H'.OR.CDCONF == 'I'
  LLJKL = CDCONF == 'J'.OR.CDCONF == 'K'.OR.CDCONF == 'L'
  LLDERR = LLE(CDCONF,'F')
  IF ((LLABC.OR.LLGHI).AND.LIOFOU1) THEN
    IMAXRECS = NSMAX+1
    IBUFLEN = NBLFOU*NDGL
    CALL MIOBUFR(NIOFOU1,NIOBFIT,ZMIOBUF(IPTR),ZMIOBUF(IPTR),IBUFLEN)
    IF (LLDERR) THEN
      DO J=1,NRECITD
        IVBUFR(J)=NVBFITD(J)
      ENDDO
      CALL MIOCREC(NIOFOU1,IVBUFR,0,NRECITD,NDGL,NDSTRFOU,NBLFOU,NBLFOU,0)
      ILENB = NUBLITD
    ELSE
      DO J=1,NRECITB
        IVBUFR(J) = NVBFITB(J)
      ENDDO
      CALL MIOCREC(NIOFOU1,IVBUFR,0,NRECITB,NDGL,NDSTRFOU,NBLFOU,NBLFOU,0)
      ILENB = NUBLITB
    ENDIF
  ELSEIF ((LLDEF.OR.LLJKL).AND.LIOFOU15) THEN
    IMAXRECS = NSMAX+1
    IBUFLEN = NBLFOU*NDGL
    CALL MIOBUFR(NIOFOU15,NIOBFIT5,ZMIOBUF(IPTR),ZMIOBUF(IPTR),IBUFLEN)
    IF (LLDERR) THEN
      DO J=1,NRECITD5
        IVBUFR(J)=NVBFITD5(J)
      ENDDO
      CALL MIOCREC(NIOFOU15,IVBUFR,0,NRECITD5,NDGL,NDSTRFOU5,NBLFOU,NBLFOU,0)
      ILENB = NUBLITD5
    ELSE
      DO J=1,NRECITB5
        IVBUFR(J) = NVBFITB5(J)
      ENDDO
      CALL MIOCREC(NIOFOU15,IVBUFR,0,NRECITB5,NDGL,NDSTRFOU5,NBLFOU,NBLFOU,0)
      ILENB = NUBLITB5
    ENDIF
  ENDIF

  IF (LLABC.OR.LLGHI) THEN
    IF (LLDERR) THEN
      ILENB = NUBLITD
    ELSE
      ILENB = NUBLITB
    ENDIF
  ELSEIF (LLDEF.OR.LLJKL) THEN
    IF (LLDERR) THEN
      ILENB = NUBLITD5
    ELSE
      ILENB = NUBLITB5
    ENDIF
  ENDIF

  IF (NPRTRW > 1) THEN
    CALL GSTATS(80,0)
    IF (CDCONF == 'C'.OR.CDCONF == 'D'.OR.CDCONF == 'E') THEN
      IFLDSGT5 = 2*(NUMLL(MYSETV)*NG3D5+NG2D5*NPSP)
      CALL TRLTOM(GTXBUF,GT5BUF,NLENGT5B,NLTSGTB,NLTSFTB,NSTAGT5B,IFLDSGT5)
    ELSE
      IF ( CDCONF == 'A'.OR.CDCONF == 'T' )THEN
        ILATFLDS = NFLILT0
      ELSEIF ( CDCONF == 'G' )THEN
        ILATFLDS = NUMLL(MYSETV)*NG3D1N+NG2D1*NPSP
      ELSEIF ( CDCONF == 'B' )THEN
        ILATFLDS = NUMLL(MYSETV)*NG3D1P+NG2D1*NPSP
      ELSEIF ( CDCONF == 'C' )THEN
        ILATFLDS = NUMLL(MYSETV)*NG3D1M+NG2D1*NPSP
      ELSE
        CALL ABOR1(' ltinvhad : invalid cdconf config')
      ENDIF
      IFLDSGT1 = 2*ILATFLDS
      CALL TRLTOM(GTXBUF,GT0BUF,NLENGT0B,NLTSGTB,NLTSFTB,NSTAGT1B,IFLDSGT1)
    ENDIF
    CALL GSTATS(80,1)
  ENDIF

!*       1.2   MULTI-TASKING.

  CALL GSTATS(30,0)
  IF(LMLTSK) THEN
    DO JROC=1,NTASKS-1
      NTSKCA(3,JROC) = JROC
      IISTLEN = NLEI1*NLEI2+(NLEI3+1)*(NLEI4+2*NLEI2)+ILENB*NDGL+10000
      NTSKCA(5,JROC) = IISTLEN
      NTSKCA(7,JROC)=10000
#ifdef SX4
      CALL PTFORK(NTSKCA(2,JROC),NTSKCA(3,JROC),LTINVMAD,CDCONF,ZMIOBUF,ILENB)
#else
      CALL TSKSTART(NTSKCA(1,JROC),LTINVMAD,CDCONF,ZMIOBUF,ILENB)
#endif
    ENDDO

    CALL LTINVMAD(CDCONF,ZMIOBUF,ILENB)

    DO JROC=1,NTASKS-1
      CALL TSKWAIT(NTSKCA(1,JROC))
    ENDDO
  ELSE
    CALL LTINVMAD(CDCONF,ZMIOBUF,ILENB)
  ENDIF
  CALL GSTATS(30,1)

!*      1.3   DEALLOCATE FOURIER COEFFICIENT BUFFER (LMESS=.T. CASE)
!*            IT HAS BEEN ALLOCATED IN FTINVHAD

  IF (LMESSP.AND.ALLOCATED(GT0BUF)) DEALLOCATE(GT0BUF)
  IF (LMESSP.AND.ALLOCATED(GTXBUF)) DEALLOCATE(GTXBUF)


!*      1.4   MULTI-TASKING/IO DIAGNOSTICS

  IF(LTRACEIO.AND.(LIOLPOL.OR.LIOFOU1)) THEN
    CALL MIOPRTAB(0,0)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LTINVHAD



