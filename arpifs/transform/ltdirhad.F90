SUBROUTINE LTDIRHAD(CDCONF)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NG2D1    ,NG3D1N   ,NSMAX    ,&
            &NLED1    ,NLED2    ,NLED3    ,NLED4    ,NLED5
USE YOMCT0   , ONLY : NTASKS   ,NPRINTLEV,NPRTRW   ,LMLTSK   ,&
            &LMESSP   ,LALLOPR
USE YOMGEM   , ONLY : NMEN
USE YOMMUL   , ONLY : NTSKCA   ,M
USE YOMIOS   , ONLY : NBLIOLP  ,&
            &NUBLDTCA ,&
            &NUBLDTCB ,NUBLDTCC ,NBLMIO
USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT1B
USE YOMGTXB  , ONLY : GTXBUF 
USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M
USE YOMMP    , ONLY : MYSETV   ,NUMLL    ,NPSP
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
!     ----------  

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
!        D.Salmond : 99-05-28 Optimise trltom/trmtol
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE



CHARACTER*1 CDCONF
INTEGER_M :: IADDRESS(NDGL),IRECLEN(NDGL)
REAL_B :: ZMIOBUF(1)
EXTERNAL LTDIRMAD

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLKS, IBUFLEN, IFLDSGT1, IISTLEN, ILATFLDS,&
             &ILEN, ILENB, IMAXRECS, IPTR, J, JREC, JROC

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLP


INTERFACE
#include "trmtol.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    CALL DIRECT LEGENDRE TRANSFORM.
!              -------------------------------

M=0

!*       1.1   INITIALIZE IO-SCHEME.

IPTR=1
IF (CDCONF == 'A' .OR. CDCONF == 'T'.OR.CDCONF == 'G') THEN
  ILENB=NUBLDTCA
ELSEIF (CDCONF == 'B') THEN
  ILENB=NUBLDTCB
ELSEIF (CDCONF == 'C') THEN
  ILENB=NUBLDTCC
ENDIF

!*    1.4   ALLOCATE FOURIER COEFFICIENT BUFFER  (LMESSP=.T. CASE)
!*          IT IS DEALLOCATED IN FTDIRHAD

IF (LMESSP) THEN
  LLP=NPRINTLEV >= 1.OR.LALLOPR
  ALLOCATE(GT0BUF(NLENGT0B))
  IF(LLP)WRITE(NULOUT,9) 'GT0BUF   ',SIZE(GT0BUF),SHAPE(GT0BUF)
  IF(ALLOCATED(GTXBUF))DEALLOCATE(GTXBUF)
  ALLOCATE(GTXBUF(NLENGT0B))
  IF(LLP)WRITE(NULOUT,9) 'GTXBUF   ',SIZE(GTXBUF),SHAPE(GTXBUF)
ENDIF

!*    1.3   MULTI-TASKING.
CALL GSTATS(31,0)
IF(LMLTSK) THEN
  DO JROC=1,NTASKS-1
    NTSKCA(3,JROC)=JROC
    IISTLEN=NLED4*(NLED2+NLED5)+(NLED1+1)*(NLED3+2*NLED2)+ILENB*NDGL+10000
    NTSKCA(5,JROC)=IISTLEN
    NTSKCA(7,JROC)=0
#ifdef SX4
    CALL PTFORK(NTSKCA(2,JROC),NTSKCA(3,JROC),LTDIRMAD,CDCONF,ZMIOBUF,ILENB)
#else
    CALL TSKSTART(NTSKCA(1,JROC),LTDIRMAD,CDCONF,ZMIOBUF,ILENB)
#endif
  ENDDO

  CALL LTDIRMAD(CDCONF,ZMIOBUF,ILENB)

  DO JROC=1,NTASKS-1
    CALL TSKWAIT(NTSKCA(1,JROC))
  ENDDO
ELSE
  CALL LTDIRMAD(CDCONF,ZMIOBUF,ILENB)
ENDIF
CALL GSTATS(31,1)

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
  ELSE
    CALL ABOR1(' ltdirhad : invalid cdconf config')
  ENDIF
  IFLDSGT1=2*ILATFLDS
  CALL GSTATS(81,0)
  CALL TRMTOL(GT0BUF,GTXBUF,NLENGT0B,NSTAGT1B,IFLDSGT1)
  CALL GSTATS(81,1)
ENDIF

!     ------------------------------------------------------------------

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE LTDIRHAD
