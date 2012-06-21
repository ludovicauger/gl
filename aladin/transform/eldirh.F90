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
!     ----------   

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
!        L. Gerard: 98-12-04  NPRTRW, MYSETV
!        H. HADDOUCH: 99-11-15  Optimise trltom/trmtol 
!        Modified : 00-01-11 R.Mladek: removal of Cray IO-scheme 
!                                      (phasing with CY23T1)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NG2D1    ,NG3D1N   ,NSMAX    ,&
            &NLED1    ,NLED2    ,NLED3    ,NLED4    ,NLED5
USE YEMDIM   , ONLY : NDGLSUR
USE YOMCT0   , ONLY : NTASKS   ,NFFTCR   ,NPRTRW   ,LMLTSK   ,&
            &LMESSP
USE YOMMUL   , ONLY : NTSKCA   ,M
USE YOMFFT   , ONLY : NFFTW
USE YOMIOS   , ONLY : NUBLDTCA ,NUBLDTCB ,NUBLDTCC ,&
            &NUBLDTCP ,NBLMIO
USE YOMMP    , ONLY : MYSETV   ,NUMLL    ,NPSP
USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M
USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT1B
USE YOMGTXB  , ONLY : GTXBUF
USE YOMFP4   , ONLY : NGT1FP
USE YOMOMPDIST , ONLY : LOMPDIST


IMPLICIT NONE



CHARACTER*1 CDCONF
REAL_B :: ZMIOBUF(NBLMIO)
EXTERNAL ELDIRM

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUFLEN, IFLDSGT1, IISTLEN, IIWORK, ILATFLDS,&
             &ILENB, IMAXRECS, IPTR, J, JROC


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

IF (CDCONF == 'A' .OR. CDCONF == 'T' .OR. CDCONF == 'G') THEN
  ILENB=NUBLDTCA
ELSEIF (CDCONF == 'B') THEN
  ILENB=NUBLDTCB
ELSEIF (CDCONF == 'C') THEN
  ILENB=NUBLDTCC
ELSEIF (CDCONF == 'P') THEN
  ILENB=NUBLDTCP
ENDIF

!*       1.2  TRANSPOSITION OF DATA BETWEEN FOURIER AND LEGENDRE SPACE

IF (NPRTRW > 1) THEN

!       Determine number of fields to transpose
!       (same number of fields as output by TRGTOL in ltinvh)

  IF (CDCONF == 'A'.OR.CDCONF == 'T'.OR.CDCONF == 'G')THEN
    ILATFLDS=NUMLL(MYSETV)*NG3D1N+NG2D1*NPSP
  ELSEIF( CDCONF == 'B' )THEN
    ILATFLDS=NUMLL(MYSETV)*NG3D1P+NG2D1*NPSP
  ELSEIF( CDCONF == 'C' )THEN
    ILATFLDS=NUMLL(MYSETV)*NG3D1M+NG2D1*NPSP
  ELSEIF( CDCONF == 'P' )THEN
    ILATFLDS=NGT1FP
  ELSE
    CALL ABOR1(' eldirh : invalid cdconf config')
  ENDIF
  IFLDSGT1=2*ILATFLDS
  CALL GSTATS(53,0)
  CALL TRLTOM(GTXBUF,GT0BUF,NLENGT0B,NSTAGT1B,IFLDSGT1)
  CALL GSTATS(53,1)
ENDIF

!*       1.3   MULTI-TASKING.


CALL GSTATS(3,0)
IF(LMLTSK) THEN
  DO JROC=1,NTASKS-1
    NTSKCA(3,JROC)=JROC
    IISTLEN=NLED4*(NLED2+NLED5)+(NLED1+1)*(NLED3+2*NLED2)+ILENB*NDGL+10000
    NTSKCA(5,JROC)=IISTLEN
    NTSKCA(7,JROC)=0
#ifdef SX4
    CALL PTFORK(NTSKCA(2,JROC),NTSKCA(3,JROC),ELDIRM,CDCONF,ZMIOBUF,ILENB,IIWORK)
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
CALL GSTATS(3,1)

!*    1.4   DEALLOCATE FOURIER COEFFICIENT BUFFER (LMESSP=.T. CASE)
!*            IT HAS BEEN ALLOCATED IN ELINVH

IF (LMESSP.AND.ALLOCATED(GT0BUF).AND..NOT.LOMPDIST) DEALLOCATE(GT0BUF)
IF (LMESSP.AND.ALLOCATED(GTXBUF).AND..NOT.LOMPDIST) DEALLOCATE(GTXBUF)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ELDIRH
