SUBROUTINE ELINVHAD(CDCONF)

!**** *ELINVHAD* - Caller for inverse meridional FFT - adjoint

!     Purpose.
!     --------
!        Prepare for calling inverse FFT transform by setting
!        up IO-scheme etc. Call ELINVMAD - multi-tasking interface
!        to Inverse FFT transforms.

!**   Interface.
!     ----------
!        *CALL* *ELINVHAD(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  Spectral arrays.
!        --------------------

!     Method.
!     -------

!     Externals.   ELINVMAD- Perform inverse FFT tranform step - adjoint
!     ----------

!     Reference.
!     ----------
!        ALADIN documentation about TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!        Modified : 96-08-12 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on ELINVH)
!        Modified : 97-06-10 R. Bubnova: phasing with CY16T1
!                   98-12-04 L. Gerard: NPRTRW MYSETV
!        Modified : 99-04-22 C. Fischer: clean and deallocate gt0buf for M.P.
!        Modified : 99-11-12 H. HADDOUCH: rewrite transforms
!                            according to ARPEGE 
!        Modified : 00-01-11 R.Mladek: removal of Cray IO-scheme 
!                                      (phasing with CY23T1)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGLG    ,NG2D1    ,NG2D5    ,&
            &NG3D5    ,NG3D1N   ,NFLILT0  ,NSMAX    ,NLEI1    ,&
            &NLEI2    ,NLEI3    ,NLEI4
USE YEMDIM   , ONLY : NDGLSUR
USE YOMCT0   , ONLY : NTASKS   ,NFFTCR   ,NPRTRW   ,LMLTSK   ,&
            &LMESSP
USE YOMMUL   , ONLY : NTSKCA   ,M
USE YOMGEM   , ONLY : NMEN
USE YOMFFT   , ONLY : NFFTW
USE YOMIOS   , ONLY : NBLIOLP   ,NBLMIO   ,&
            &NUBLITB  ,NUBLITD  ,NUBLITP  ,&
            &NUBLITB5 ,NUBLITD5 ,NUBLDTCA
USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M
USE YOMMP    , ONLY : MYSETV   ,NUMLL    ,NPSP
USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT1B
USE YOMGTXB  , ONLY : GTXBUF   
USE YOMGT5B  , ONLY : NLENGT5B ,GT5BUF   ,NSTAGT5B


IMPLICIT NONE



CHARACTER*1 CDCONF
REAL_B :: ZMIOBUF(NBLMIO)
EXTERNAL ELINVMAD

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLKS, IBUFLEN, IFLDSGT1, IFLDSGT5, IISTLEN,&
             &IIWORK, ILATFLDS, ILEN, ILENB, IMAXRECS, &
             &IPTR, J, JREC, JROC

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLABC, LLDEF, LLDERR, LLGHI, LLJKL


INTERFACE
#include "trltom.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    Call Inverse Meridional FFT
!              ---------------------------


IF(CDCONF /= '0')THEN
  IIWORK=NDGLSUR*NFFTW*NFFTCR
  M=0

!*       1.1   INITIALIZE IO-SCHEME.
  IPTR=1

  LLABC=CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'C'
  LLDEF=CDCONF == 'D'.OR.CDCONF == 'E'.OR.CDCONF == 'F'
  LLGHI=CDCONF == 'G'.OR.CDCONF == 'H'.OR.CDCONF == 'I'
  LLJKL=CDCONF == 'J'.OR.CDCONF == 'K'.OR.CDCONF == 'L'
  LLDERR=LLE(CDCONF,'F')

  IF(LLABC.OR.LLGHI) THEN
    IF(LLDERR) THEN
      ILENB=NUBLITD
    ELSE
      ILENB=NUBLITB
    ENDIF
  ELSEIF(LLDEF.OR.LLJKL) THEN
    IF(LLDERR) THEN
      ILENB=NUBLITD5
    ELSE
      ILENB=NUBLITB5
    ENDIF
  ELSEIF(CDCONF == 'M' .OR. CDCONF == '1') THEN
    ILENB=NUBLDTCA
  ELSEIF(CDCONF == 'P') THEN
    ILENB=NUBLITP
  ENDIF

  IF (NPRTRW > 1) THEN
    CALL GSTATS(80,0)
    IF (CDCONF == 'C'.OR.CDCONF == 'D'.OR.CDCONF == 'E') THEN
      IFLDSGT5=2*(NUMLL(MYSETV)*NG3D5+NG2D5*NPSP)
      CALL TRLTOM(GTXBUF,GT5BUF,NLENGT5B,NSTAGT5B,IFLDSGT5)
    ELSE
      IF ( CDCONF == 'A'.OR.CDCONF == 'T' )THEN
        ILATFLDS=NFLILT0
      ELSEIF (CDCONF == 'G') THEN
        ILATFLDS=NUMLL(MYSETV)*NG3D1N+NG2D1*NPSP
      ELSEIF (CDCONF == 'B') THEN
        ILATFLDS=NUMLL(MYSETV)*NG3D1P+NG2D1*NPSP
      ELSEIF (CDCONF == 'C') THEN
        ILATFLDS=NUMLL(MYSETV)*NG3D1M+NG2D1*NPSP
      ELSE
        CALL ABOR1(' elinvhad : invalid cdconf config')
      ENDIF
      IFLDSGT1=2*ILATFLDS
      CALL TRLTOM(GTXBUF,GT0BUF,NLENGT0B,NSTAGT1B,IFLDSGT1)
    ENDIF
    CALL GSTATS(80,1)
  ENDIF

!*       1.3   MULTI-TASKING.

  CALL GSTATS(30,0)
  IF(LMLTSK) THEN
    DO JROC=1,NTASKS-1
      NTSKCA(3,JROC)=JROC
      IISTLEN=NLEI1*NLEI2+(NLEI3+1)*(NLEI4+2*NLEI2)+ILENB*NDGLG+10000
      NTSKCA(5,JROC)=IISTLEN
      NTSKCA(7,JROC)=0
#ifdef SX4
      CALL PTFORK(NTSKCA(2,JROC),NTSKCA(3,JROC),ELINVMAD,CDCONF,&
        &ZMIOBUF,ILENB)
#else
      CALL TSKSTART(NTSKCA(1,JROC),ELINVMAD,CDCONF,ZMIOBUF,ILENB)
#endif
    ENDDO

    CALL ELINVMAD(CDCONF,ZMIOBUF,ILENB,IIWORK)

    DO JROC=1,NTASKS-1
      CALL TSKWAIT(NTSKCA(1,JROC))
    ENDDO
  ELSE
    CALL ELINVMAD(CDCONF,ZMIOBUF,ILENB,IIWORK)
  ENDIF
  CALL GSTATS(30,1)

!*    1.2   DEALLOCATE FOURIER COEFFICIENT BUFFER (LMESSP=.T. CASE)
!*            IT HAS BEEN ALLOCATED IN ELDIRHAD

  IF (LMESSP.AND.ALLOCATED(GT0BUF)) DEALLOCATE(GT0BUF)
  IF (LMESSP.AND.ALLOCATED(GTXBUF)) DEALLOCATE(GTXBUF)

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ELINVHAD
