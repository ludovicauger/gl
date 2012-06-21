SUBROUTINE ELINVH(CDCONF)

!**** *ELINVH* - Caller for inverse meridional FFT

!     Purpose.
!     --------
!        Prepare for calling inverse meridional FFT by setting
!        up IO-scheme etc. Call ELINVM - multi-tasking interface
!        to Inverse meridional FFT.

!**   Interface.
!     ----------
!        *CALL* *ELINVH(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  Spectral arrays.
!        --------------------

!     Method.
!     -------

!     Externals.   ELINVM  - Perform inverse meridional FFT
!     ----------   MIOBUFR - MIO routine (see doc)
!                  MIOSREC - MIO routine (see doc)
!                  MIOCREC - MIO routine (see doc)
!                  MIOPRTAB- MIO routine (see doc)
!                  MIOBLDIN- MIO routine (see doc)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-01
!        Modified : 95-06-06  F90-LD
!        Modified  : 96-05-20  Patrick Le Moigne: rewrite transforms
!                              according to Arpege.
!        Modified  : 96-12-20  R. Ajjaji for implementing canari case
!        Modified  : 97-06-10  R. Bubnova for phasing with CY16T1
!        C. FISCHER: 97-11-26  allocate GT0BUF and call TRMTOL for fullpos
!        L. Gerard:  98-12-04 NPRTRW instead of NPROCA
!        H. HADDOUCH:  99-11-12 rewrite transforms
!                              according to Arpege.
!        Modified : 00-01-11 R.Mladek: removal of Cray IO-scheme 
!                                      (phasing with CY23T1)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGLG    ,NSMAX    ,NLEI1    ,&
            &NLEI2    ,NLEI3    ,NLEI4
USE YEMDIM   , ONLY : NDGLSUR
USE YOMCT0   , ONLY : NTASKS   ,NFFTCR   ,NPRTRW   ,LMLTSK   ,&
            &LMESSP   ,&
            &NPRINTLEV,LALLOPR
USE YOMMUL   , ONLY : NTSKCA   ,M
USE YOMGEM   , ONLY : NMEN
USE YOMFFT   , ONLY : NFFTW
USE YOMIOS   , ONLY : JPLWFIO  ,&
            &NBLIOLP  ,&
            &NUBLITB  ,NUBLITD  ,&
            &NUBLITP  ,&
            &NUBLITB5 ,NUBLITD5 ,NUBLDTCA ,&
            &NBLMIO
USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B
USE YOMGTXB  , ONLY : GTXBUF
USE YOMGT5B  , ONLY : NLENGT5B ,GT5BUF   ,NSTAGT5B
USE YOMLUN   , ONLY : NULOUT
USE YOMFP4   , ONLY : NGT0FPB


IMPLICIT NONE



CHARACTER*1 CDCONF
INTEGER_M :: IADDRESS(NDGL),IRECLEN(NDGL)
REAL_B :: ZMIOBUF(NBLMIO)
EXTERNAL ELINVM

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLKS, IBUFLEN, IFLDSGT0, IFLDSGT5, IISTLEN,&
             &IIWORK, ILEN, ILENB, IMAXRECS, IPTR, J, JREC, &
             &JROC

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLABC, LLDEF, LLDERR, LLGHI, LLJKL, LLP


INTERFACE
#include "trmtol.h"
END INTERFACE

!     ------------------------------------------------------------------

!  CDCONF Definition for INVERSE FOURIER TRANSFORM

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
  ELSEIF(CDCONF == 'M' .OR. CDCONF == '1') THEN
    ILENB=NUBLDTCA
    IFLDSGT0=NUBLDTCA
  ELSEIF(CDCONF == 'P') THEN
    ILENB=NUBLITP
    IFLDSGT0=2*NGT0FPB
  ENDIF

!*       1.2   ALLOCATE FOURIER COEFFICIENT BUFFER  (LMESSP=.T. CASE)
!*             IT IS DEALLOCATED IN ELDIRH
  LLP=NPRINTLEV >= 1.OR.LALLOPR

    IF (LMESSP.AND.(LLDEF.OR.LLJKL)) THEN
      IF (ALLOCATED(GTXBUF)) THEN
        IF (SIZE(GTXBUF) /= NLENGT5B) DEALLOCATE(GTXBUF)
      ENDIF
      IF (.NOT.ALLOCATED(GTXBUF)) THEN
        ALLOCATE(GTXBUF(NLENGT5B))
        IF(LLP)WRITE(NULOUT,9)'GTXBUF   ',SIZE(GTXBUF),SHAPE(GTXBUF)
      ENDIF
    ENDIF

  IF (LMESSP.AND.(LLABC.OR.LLGHI.OR.CDCONF == 'P'.OR.CDCONF == 'M'.OR.&
      &CDCONF == '1'    )) THEN
    LLP=NPRINTLEV >= 1.OR.LALLOPR
    IF (ALLOCATED(GT0BUF)) THEN
      IF (SIZE(GT0BUF) /= NLENGT0B) DEALLOCATE(GT0BUF)
    ENDIF
    IF (.NOT.ALLOCATED(GT0BUF)) THEN
      ALLOCATE(GT0BUF(NLENGT0B))
      IF(LLP)WRITE(NULOUT,9)'GT0BUF   ',SIZE(GT0BUF),SHAPE(GT0BUF)
    ENDIF
    IF (ALLOCATED(GTXBUF)) THEN
      IF (SIZE(GTXBUF) /= NLENGT0B) DEALLOCATE(GTXBUF)
    ENDIF
    IF (.NOT.ALLOCATED(GTXBUF)) THEN
      ALLOCATE(GTXBUF(NLENGT0B))
      IF(LLP)WRITE(NULOUT,9)'GTXBUF   ',SIZE(GTXBUF),SHAPE(GTXBUF)
    ENDIF
  ENDIF

!*       1.3   MULTI-TASKING.

  CALL GSTATS(2,0)
  IF(LMLTSK) THEN
    DO JROC=1,NTASKS-1
      NTSKCA(3,JROC)=JROC
      IISTLEN=NLEI1*NLEI2+(NLEI3+1)*(NLEI4+2*NLEI2)+ILENB*NDGLG+10000
      NTSKCA(5,JROC)=IISTLEN
      NTSKCA(7,JROC)=0
#ifdef SX4
      CALL PTFORK(NTSKCA(2,JROC),NTSKCA(3,JROC),ELINVM,CDCONF,ZMIOBUF,ILENB,IIWORK)
#else
      CALL TSKSTART(NTSKCA(1,JROC),ELINVM,CDCONF,ZMIOBUF,ILENB)
#endif
    ENDDO

    CALL ELINVM(CDCONF,ZMIOBUF,ILENB,IIWORK)

    DO JROC=1,NTASKS-1
      CALL TSKWAIT(NTSKCA(1,JROC))
    ENDDO
  ELSE
    CALL ELINVM(CDCONF,ZMIOBUF,ILENB,IIWORK)
  ENDIF
  CALL GSTATS(2,1)

  IF (NPRTRW > 1) THEN
    CALL GSTATS(52,0)
    IF (LLABC.OR.LLGHI) THEN
      CALL TRMTOL(GT0BUF,GTXBUF,NLENGT0B,NSTAGT0B,IFLDSGT0)
    ELSEIF (LLDEF.OR.LLJKL) THEN
      CALL TRMTOL(GT5BUF,GTXBUF,NLENGT5B,NSTAGT5B,IFLDSGT5)
    ELSEIF (CDCONF == 'P' .OR. CDCONF == 'M'.OR. CDCONF == '1') THEN
      CALL TRMTOL(GT0BUF,GTXBUF,NLENGT0B,NSTAGT0B,IFLDSGT0)
    ELSE
      CALL ABOR1('ELINVH: CDCONF NOT SUPPORTED WITH LMESSP')
    ENDIF
    CALL GSTATS(52,1)
  ENDIF

ENDIF

!     ------------------------------------------------------------------

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
RETURN
END SUBROUTINE ELINVH
