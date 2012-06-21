SUBROUTINE ELDIRHAD(CDCONF)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NG2D1    ,NG3D1N   ,NSMAX    ,&
            &NLED1    ,NLED2    ,NLED3    ,NLED4    ,NLED5
USE YEMDIM   , ONLY : NDGLSUR
USE YOMCT0   , ONLY : NTASKS   ,NFFTCR   ,NPRTRW   ,LMLTSK   ,&
            &LMESSP   ,&
            &NPRINTLEV,LALLOPR
USE YOMMUL   , ONLY : NTSKCA   ,M
USE YOMFFT   , ONLY : NFFTW
USE YOMIOS   , ONLY : NBLIOLP  ,&
            &NUBLDTCA ,NUBLDTCB ,NUBLDTCC ,&
            &NUBLDTCP ,NBLMIO
USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT1B 
USE YOMGTXB  , ONLY : GTXBUF
USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M
USE YOMMP    , ONLY : MYSETV   ,NUMLL    ,NPSP
USE YOMLUN   , ONLY : NULOUT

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
!        Modified : 99-04-21 C. Fischer clean and allocate gt0buf for M.P.
!        Modified : 99-11-15 H. HADDOUCH: rewrite transforms
!                            according to ARPEGE 
!        Modified : 00-01-11 R.Mladek: removal of Cray IO-scheme 
!                                      (phasing with CY23T1)
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE



CHARACTER*1 CDCONF
REAL_B :: ZMIOBUF(NBLMIO)
EXTERNAL ELDIRMAD

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUFLEN, IFLDSGT1, IISTLEN, IIWORK, ILATFLDS,&
             &ILENB, IMAXRECS, IPTR, J, JROC

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLABC, LLDEF, LLDERR, LLGHI, LLJKL, LLP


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

LLABC=CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'C'
LLDEF=CDCONF == 'D'.OR.CDCONF == 'E'.OR.CDCONF == 'F'
LLGHI=CDCONF == 'G'.OR.CDCONF == 'H'.OR.CDCONF == 'I'
LLJKL=CDCONF == 'J'.OR.CDCONF == 'K'.OR.CDCONF == 'L'
LLDERR=LLE(CDCONF,'F')

IF (CDCONF == 'A' .OR. CDCONF == 'T' .OR. CDCONF == 'G') THEN
  ILENB=NUBLDTCA
ELSEIF (CDCONF == 'B') THEN
  ILENB=NUBLDTCB
ELSEIF (CDCONF == 'C') THEN
  ILENB=NUBLDTCC
ELSEIF (CDCONF == 'P') THEN
  ILENB=NUBLDTCP
ENDIF

!*       1.4   ALLOCATE FOURIER COEFFICIENT BUFFER  (LMESSP=.T. CASE)
!*             IT IS DEALLOCATED IN ELINVHAD

IF (LMESSP.AND.(LLABC.OR.LLGHI.OR.(CDCONF == 'P').OR.&
               &(CDCONF == 'M').OR.(CDCONF == '1'))) THEN
  LLP=NPRINTLEV >= 1.OR.LALLOPR
  ALLOCATE(GT0BUF(NLENGT0B))
  IF(LLP)WRITE(NULOUT,9)'GT0BUF   ',SIZE(GT0BUF),SHAPE(GT0BUF)
  IF(ALLOCATED(GTXBUF))DEALLOCATE(GTXBUF)
    ALLOCATE(GTXBUF(NLENGT0B))
    IF(LLP)WRITE(NULOUT,9) 'GTXBUF   ',SIZE(GTXBUF),SHAPE(GTXBUF)
ENDIF

!*       1.3   MULTI-TASKING.

CALL GSTATS(31,0)
IF(LMLTSK) THEN
  DO JROC=1,NTASKS-1
    NTSKCA(3,JROC)=JROC
    IISTLEN=NLED4*(NLED2+NLED5)+(NLED1+1)*(NLED3+2*NLED2)+ILENB*NDGL+10000
    NTSKCA(5,JROC)=IISTLEN
    NTSKCA(7,JROC)=0
#ifdef SX4
    CALL PTFORK(NTSKCA(2,JROC),NTSKCA(3,JROC),ELDIRMAD,CDCONF,ZMIOBUF,ILENB)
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

!*       1.2  TRANSPOSITION OF DATA BETWEEN FOURIER AND SPECTRAL SPACE

IF (NPRTRW > 1) THEN

!       Determine number of fields to transpose
!       (same number of fields as output by TRGTOL in elinvh)

  IF (CDCONF == 'A'.OR.CDCONF == 'T'.OR.CDCONF == 'G')THEN
    ILATFLDS=NUMLL(MYSETV)*NG3D1N+NG2D1*NPSP
  ELSEIF( CDCONF == 'B' )THEN
    ILATFLDS=NUMLL(MYSETV)*NG3D1P+NG2D1*NPSP
  ELSEIF( CDCONF == 'C' )THEN
    ILATFLDS=NUMLL(MYSETV)*NG3D1M+NG2D1*NPSP
  ELSE
    CALL ABOR1(' eldirhad : invalid cdconf config')
  ENDIF
  IFLDSGT1=2*ILATFLDS
  CALL GSTATS(81,0)
  CALL TRMTOL(GT0BUF,GTXBUF,NLENGT0B,NSTAGT1B,IFLDSGT1)
  CALL GSTATS(81,1)
ENDIF

!     ------------------------------------------------------------------

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
RETURN
END SUBROUTINE ELDIRHAD
