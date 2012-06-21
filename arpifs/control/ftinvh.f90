SUBROUTINE FTINVH (CDCONF,KMLAT,LDERR,LDRETC,&
                   &PWORK,KWORK,PGT,PGTTC,&
                   &KSTROW,KENDROW,KFFIELDS,KGPFIELDS,KBLOCKS)
!****-------------------------------------------------------------------
!**** *FTINVH* - Control routine for inverse Fourier Transform
!****-------------------------------------------------------------------
!     Purpose. - Control routine for inverse Fourier Transform

!**   Interface.
!     ----------
!        *CALL* *FTINVH (..)

!        Explicit arguments :  CDCONF    - configuration of work (see doc.)
!        ------------------    KMLAT     -
!                              LDERR     -
!                              PWORK     -
!                              KWORK     -
!                              PGT       -
!                              KSTROW    -
!                              KENDROW   -
!                              KFFIELDS  -
!                              KGPFIELDS -
!                              KBLOCKS   -

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!         MPP Group *ECMWF*

!     Modifications.
!     --------------
!       Original   : 95-10-01
!       L. Isaksen : 96-02-20  Trajectory handling for Message Passing
!                  : 97-04-04  Spectral transforms for rad.coefficients
!       E. Holm    : 97-12-18  Call to SC2CGAP changed (incl. ozone)
!       Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of LRPOLE in YOMCT0 and code under LRPOLE.
!        - removal of useless YOMPOLE.
!        - removal of calls to SC2GTP.
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSAL   ,NDGENL   ,NDLON    ,&
            &NDLSUR   ,NFLEVL   ,NFLEVG   ,NPROMA   ,NPROMAG  ,&
            &NFGPUA   ,NGTC     ,NG2D0    ,NG3D0    ,NGT0     ,&
            &LADER
USE YOMCT0   , ONLY : NCONF    ,NFFTCR   ,NMESSP   ,NPRTRV   ,&
            &LIOFOU1  ,LIOFOU15 ,LMESSP   ,LOUTPUT
USE YOMIOS   , ONLY : NIOFOU1  ,NUBLITB  ,NUBLITD  ,NUBLITP  ,&
            &NBLIOIFB ,NBLIOIFD ,NIOFOU15 ,NBLIOIFB5,NBLIOIFD5,&
            &NBLIODFA ,NBLIODFP ,NUBLITTC
USE YOMGEM   , ONLY : NLOENG   ,NMENTC   ,NGPTOTMX
USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NSLBR
USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B
USE YOMGT5B  , ONLY : NLENGT5B ,GT5BUF
USE YOMFP4   , ONLY : NGT0FPB
USE YOMVPOS  , ONLY : NLEVUMOM ,LFIT3
USE YOMLUN   , ONLY : NULOUT
USE YOMFFT   , ONLY : TRIGS    ,NFAX     ,NFFTW
USE YOMMP    , ONLY : NPSP     ,NFRSTLOFF
USE YOMGTCB  , ONLY : NLENGTCB ,GTCBUF   ,NSTAGTCB


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBLOCKS
INTEGER_M :: KENDROW
INTEGER_M :: KFFIELDS
INTEGER_M :: KGPFIELDS
INTEGER_M :: KMLAT
INTEGER_M :: KSTROW
INTEGER_M :: KWORK

!     DUMMY LOGICAL SCALARS
LOGICAL LDERR
LOGICAL LDRETC




CHARACTER*1 CDCONF
REAL_B :: PWORK(NDLSUR*NFFTW*NFFTCR)
REAL_B :: PGT(NPROMA,KGPFIELDS,KBLOCKS)
REAL_B :: PGTTC(NPROMA,NGTC,KBLOCKS)

REAL_B :: ZGTF(NPROMAG,KFFIELDS)
REAL_B :: ZGTC(NPROMAG,NGTC)

INTEGER_M :: ITABLE0(2*NMESSP,NG3D0+NG2D0,NPRTRV)
INTEGER_M :: IVAR0(NPRTRV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAC, IAT, IBUFLEN, ICOR, IDIMTRIGS, IDIVT,&
             &IEVT, IFLDS, IFLDSFLT, IFLDSFLTTC, IFLDSGT, &
             &IFLDSGTC, IFLDSGTMX, IFLEN0, IGLN, IHVT, &
             &IHVTL, IHVTM, IIT, IITL, IITM, ILENB, ILENBTC, &
             &ILT, ILTL, ILTM, INUL, IO3T, IO3TL, IO3TM, &
             &IOFOUTC, IQT, IQTL, IQTM, IRAB3C, IRAB3N, &
             &IRAB4C, IRAB4N, IRAB6C, IRAB6N, IRAT1C, IRAT1N, &
             &IRAT2C, IRAT2N, IRAT3C, IRAT3N, IRAT4C, IRAT4N, &
             &IRAT5C, IRAT5N, ISPD, ISPDL, ISPDM, ISPT, &
             &ISPTL, ISPTM, ISTRIDE, ISVD, ISVDL, ISVDM, &
             &ISVT, ISVTL, ISVTM, ITT, ITTL, ITTM, IUPP, &
             &IUT, IUTL, IVORT, IVPP, IVT, IVTL, JB, JJ

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFIRST, LLIO


INTERFACE
#include "sc2rdf.h"
END INTERFACE

DATA LLFIRST /.TRUE./

!     ------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!              --------------------------------

!*       1.1 INITIAL SETUP

ZGTF(:,:)=_ZERO_
IF (LMESSP) THEN
  IFLDS=NGT0+NFGPUA

  IFLEN0=NG3D0+NG2D0
  IF (CDCONF == 'P') THEN
    CALL SUFPTRINV(IFLEN0,IVAR0,ITABLE0)
  ELSE
    CALL SUTRINV(CDCONF,IVAR0,ITABLE0,IFLEN0,LDERR,.FALSE.)
  ENDIF

  IF( LOUTPUT.AND.LLFIRST )THEN
    LLFIRST=.FALSE.
    DO JB=1,NPRTRV
      WRITE(UNIT=NULOUT,FMT='('' FTINVH: ITABLE0 FOR B-SET'',I4)')JB
      WRITE(UNIT=NULOUT,FMT='(20(1X,I4))')(ITABLE0(1,JJ,JB),JJ=1,IFLEN0)
      WRITE(UNIT=NULOUT,FMT='(20(1X,I4))')(ITABLE0(2,JJ,JB),JJ=1,IFLEN0)
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*       1.    READ IN FOURIER DATA.
!              --------------------

IF (KMLAT <= NSLBR) THEN
  CALL GSTATS(7,0)

!*       1.1    COMPUTE ADRESSES

  IF (NSLBCT(3,KMLAT)  ==  1) THEN
    IF (CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'C'.OR.&
     &CDCONF == 'D'.OR.CDCONF == '1'.OR.CDCONF == '2') THEN
      CALL SC2CGAP(IVORT,IDIVT,IUT,IVT,IUTL,IVTL &
       &,IHVT,ITT,IQT,IO3T,ILT,IIT,ISPD,ISVD &
       &,IHVTL,ITTL,IQTL,IO3TL,ILTL,IITL,ISPDL,ISVDL &
       &,IHVTM,ITTM,IQTM,IO3TM,ILTM,IITM,ISPDM,ISVDM &
       &,ISVT,ISVTL,ISVTM,ISPT,ISPTL,ISPTM,IEVT,IAT &
       &,INUL,INUL,INUL,IFLDSGT,IFLDSFLT,LDERR,.FALSE.&
       &,.FALSE.,NPSP,NFLEVL)
    ELSEIF (CDCONF  ==  'P') THEN
      IFLDSGT=NGT0FPB
      IFLDSFLT=NGT0FPB
    ENDIF
    IF(LDRETC)THEN
      CALL SC2CGAPTC(IRAB3C,IRAB4C,IRAB6C,IRAB3N,IRAB4N,IRAB6N &
       &,IRAT1C,IRAT2C,IRAT3C,IRAT4C,IRAT5C &
       &,IRAT1N,IRAT2N,IRAT3N,IRAT4N,IRAT5N &
       &,ICOR,IAC &
       &,IFLDSGTC)
      IFLDSFLTTC=IFLDSGTC
    ENDIF
  ENDIF

!*       1.2   READ IN FOURIER DATA

  IF (NSLBCT(4,KMLAT)  ==  1) THEN
    KSTROW=MAX(1,NSLBCT(1,KMLAT))
    KENDROW=MIN(NDGL,NSLBCT(2,KMLAT))
    IF (CDCONF == 'A'.OR.CDCONF == 'B') THEN
      IF (CDCONF == 'A') THEN
        ILENB=NBLIOIFD
      ELSE
        ILENB=NBLIOIFB
      ENDIF
      IF(LADER.AND.LDERR) THEN
        ISTRIDE=NUBLITD
      ELSE
        ISTRIDE=NUBLITB
      ENDIF
      CALL SC2RDF(LIOFOU1,KSTROW,KENDROW,IFLDSFLT,NSTAGT0B &
       &,ILENB,NIOFOU1,GT0BUF,NLENGT0B,ZGTF,ISTRIDE)
    ELSEIF (CDCONF == 'C'.OR.CDCONF == 'D') THEN
      IF (CDCONF == 'C') THEN
        ILENB=NBLIOIFD5
      ELSE
        ILENB=NBLIOIFB5
      ENDIF
      IF(LADER.AND.LDERR) THEN
        ISTRIDE=NUBLITD
      ELSE
        ISTRIDE=NUBLITB
      ENDIF
      CALL SC2RDF(LIOFOU15,KSTROW,KENDROW,IFLDSFLT,NSTAGT0B &
       &,ILENB,NIOFOU15,GT5BUF,NLENGT5B,ZGTF,ISTRIDE)
    ELSEIF (CDCONF == '1'.OR.CDCONF == '2') THEN
      ILENB=NBLIODFA
      IF(LADER.AND.LDERR) THEN
        ISTRIDE=NUBLITD
      ELSE
        ISTRIDE=NUBLITB
      ENDIF
      CALL SC2RDF(LIOFOU1,KSTROW,KENDROW,IFLDSFLT,NSTAGT0B &
       &,ILENB,NIOFOU1,GT0BUF,NLENGT0B,ZGTF,ISTRIDE)
    ELSEIF (CDCONF == 'P') THEN
      ILENB=NBLIODFP
      ISTRIDE=NUBLITP
      CALL SC2RDF(LIOFOU1,KSTROW,KENDROW,IFLDSFLT,NSTAGT0B &
       &,ILENB,NIOFOU1,GT0BUF,NLENGT0B,ZGTF,ISTRIDE)
    ENDIF

!*        1.3   DEALLOCATE FOURIER COEFFICIENT BUFFER (LMESS=.T. CASE)
!*              IT HAS BEEN ALLOCATED IN LTINVH

    IF (LMESSP.AND.(CDCONF == 'A'.OR.CDCONF == 'B'.OR.&
     &CDCONF == '1'.OR.CDCONF == '2'.OR.CDCONF == 'P')) THEN
      IF (ALLOCATED(GT0BUF)) DEALLOCATE(GT0BUF)
    ENDIF

    IF (LDRETC) THEN
!           -----------------------
!           IO scheme not yet coded
      LLIO=.FALSE.
      IOFOUTC=NIOFOU1
      ILENBTC=0
!           -----------------------
      ISTRIDE=NUBLITTC
      CALL SC2RDFTC(LLIO,KSTROW,KENDROW,IFLDSFLTTC,ISTRIDE &
       &,NLENGTCB,ILENBTC &
       &,IOFOUTC,NSTAGTCB,GTCBUF,ZGTC)
    ENDIF
  ENDIF

ENDIF

!     ------------------------------------------------------------------
!*       2.   FOURIER SPACE COMPUTATIONS, INVERSE FOURIER TRANSFORM.
!             -----------------------------------------------------

IF (KMLAT <= NSLBR) THEN

!*       2.1   FOURIER SPACE COMPUTATIONS

  IF (NSLBCT(4,KMLAT)  ==  1) THEN
    KSTROW=MAX(1,NSLBCT(1,KMLAT))
    KENDROW=MIN(NDGL,NSLBCT(2,KMLAT))
    IF (CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'C'.OR.&
     &CDCONF == 'D'.OR.CDCONF == '1'.OR.CDCONF == '2') THEN
      CALL SC2FSC(KSTROW,KENDROW,LDERR &
       &,ZGTF(1,IUT),ZGTF(1,IVT),ZGTF(1,IHVT),ZGTF(1,ISVT)&
       &,ZGTF(1,ISPT),ZGTF(1,IHVTM),ZGTF(1,ISVTM),ZGTF(1,ISPTM)&
       &,ZGTF(1,IUTL),ZGTF(1,IVTL),ZGTF(1,IHVTL),ZGTF(1,ISVTL)&
       &,ZGTF(1,ISPTL))
    ELSEIF (CDCONF == 'P') THEN
      IF (NLEVUMOM > 0.AND.LFIT3) THEN
        IUPP=1
        IVPP=NLEVUMOM+1
        CALL SC2FPFSC(KSTROW,KENDROW,ZGTF(1,IUPP),ZGTF(1,IVPP),NLEVUMOM)
      ENDIF
    ENDIF
  ENDIF

!*       2.2   INVERSE FOURIER TRANSFORM

  IF (NSLBCT(3,KMLAT)  ==  1) THEN
    KSTROW=MAX(1,NSLBCT(1,KMLAT))
    KENDROW=MIN(NDGL,NSLBCT(2,KMLAT))
    IF (CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'C'.OR.&
     &CDCONF == 'D'.OR.CDCONF == 'P'.OR.CDCONF == '1'&
     &.OR.CDCONF == '2') THEN
      IF (IFLDSGT > KFFIELDS) CALL ABOR1('FTINVH : IFLDSGT TOO BIG ')
      CALL FTINV(KSTROW,KENDROW,ZGTF,PWORK,KWORK,IFLDSGT)
    ENDIF
    IF (LDRETC) THEN
      IDIMTRIGS=NDLON*NFFTCR
      IGLN=NDGSAL+NFRSTLOFF
      CALL FTTCINV(KSTROW,KENDROW,NDGSAL,NDGENL,NPROMA &
       &,IFLDSGTC,KWORK,LMESSP,IDIMTRIGS,NMENTC(IGLN)&
       &,NLOENG(IGLN),NSTABUF(IGLN),NCIST(IGLN)&
       &,NFAX(1,IGLN),TRIGS(1,IGLN),ZGTC,PWORK)
    ENDIF
  ENDIF
  CALL GSTATS(7,1)

  IF (NSLBCT(3,KMLAT) == 1.AND.CDCONF /= '0') THEN
    IF (LMESSP) THEN

!       Transpose the longitudinal FFT data structures to grid columns

      IF (CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'C'.OR.&
       &CDCONF == 'D'.OR.CDCONF == 'P'.OR.CDCONF == '1') THEN
        IF (CDCONF == 'P') THEN
          IFLDSGTMX=IFLDSGT
        ELSE
          IFLDSGTMX = NG3D0*((NFLEVG-1)/NPRTRV+1)+NG2D0
        ENDIF
        IBUFLEN=NGPTOTMX*IFLDSGTMX
        CALL GSTATS(57,0)
        CALL TRLTOG(ZGTF,PGT,IFLDSGT,KGPFIELDS,IBUFLEN,IVAR0,ITABLE0,IFLEN0)
        CALL GSTATS(57,1)
      ELSEIF (CDCONF == '2') THEN
        CALL ABOR1('FTINVH : CDCONF=1 NOT IMPLEMENTED FOR MP')
      ENDIF
      IF (LDRETC) THEN
        CALL ABOR1('FTINV : not implemented for transm.coef.')
      ENDIF
    ELSE

!       For the shared memory version only a plain copy is required

      IF (CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'C'.OR.&
       &CDCONF == 'D'.OR.CDCONF == 'P'.OR.CDCONF == '1'.OR.&
       &CDCONF == '2') THEN
        PGT(:,1:IFLDSGT,1)=ZGTF(:,1:IFLDSGT)
      ENDIF
      IF (LDRETC) THEN
        PGTTC(:,1:IFLDSGTC,1)=ZGTC(:,1:IFLDSGTC)
      ENDIF
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE FTINVH
