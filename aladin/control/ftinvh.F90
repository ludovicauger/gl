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
!        =99-03-29= Deborah Salmond  JUMP in FTINV changed to 1
!        Modified : 99-05-28  D.Salmond - Optimise copies in trltom/trmtol. 
!        Modified : 99-08     D.Salmond - Remove NSLBCT fro LMESSP=.TRUE.
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSAL   ,NDGENL   ,NDLON    ,&
            &NDLSUR   ,NFLEVL   ,NFLEVG   ,NPROMA   ,NPROMAG  ,&
            &NFGPUA   ,NGTC     ,NG2D0    ,NG3D0    ,NGT0     ,&
            &LADER    ,NDLUXL
USE YEMDIM   , ONLY : NGALEF   ,LECOBI
USE YOMCT0   , ONLY : NCONF    ,NFFTCR   ,NMESSP   ,NPRTRV   ,&
            &LIOFOU1  ,LIOFOU15 ,LMESSP   ,LOUTPUT  ,&
            &LELAM    ,LRUBC
USE YEMCT0   , ONLY : NECRIPL
USE YOMIOS   , ONLY : NIOFOU1  ,NUBLITB  ,NUBLITD  ,NUBLITP  ,&
            &NBLIOIFB ,NBLIOIFD ,NIOFOU15 ,NBLIOIFB5,NBLIOIFD5,&
            &NBLIODFA ,NBLIODFP ,NUBLITTC
USE YOMGEM   , ONLY : NLOENG   ,NMENTC   ,NGPTOTMX ,NSTAGP
USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NSLBR    ,NCIEND
USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B
USE YOMGTXB  , ONLY : GTXBUF   
USE YOMGT5B  , ONLY : NLENGT5B ,GT5BUF
USE YOMFP4   , ONLY : NGT0FPB
USE YOMVPOS  , ONLY : NLEVUMOM ,LFIT3
USE YOMLUN   , ONLY : NULOUT
USE YOMFFT   , ONLY : TRIGS    ,NFAX     ,NFFTW
USE YOMMP    , ONLY : NPSP     ,NFRSTLOFF,MYSETB   ,NONL     ,NPTRFLOFF  ,&
            &NULTPP  ,MYSETW
USE YOMGTCB  , ONLY : NLENGTCB ,GTCBUF   ,NSTAGTCB
USE YOMOMPDIST , ONLY : LOMPDIST, GTF
USE YEMBICU  , ONLY : EALFA    ,NFALFA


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

REAL_B :: ZGTC(NPROMAG,NGTC)
REAL_B :: ZGT(NDLON,KFFIELDS)
REAL_B, ALLOCATABLE ::ZALFA(:,:)

INTEGER_M :: ITABLE0(2*NMESSP,NG3D0+NG2D0,NPRTRV)
INTEGER_M :: IVAR0(NPRTRV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAC, IALF, IAT, IBUFLEN, ICOR, IDIMTRIGS,&
             &IDIVT, IEND, IEND1, IEND2, IENDV, IEVT, IFLDS, &
             &IFLDSFLT, IFLDSFLTTC, IFLDSGT, IFLDSGTC, &
             &IFLDSGTMX, IFLEN0, IGLN, IHVT, IHVTL, IHVTM, &
             &IIT, IITL, IITM, ILENB, ILENBTC, ILT, ILTL, &
             &ILTM, INUL, IO3T, IO3TL, IO3TM, IOFOUTC, &
             &IQT, IQTL, IQTM, IRAB3C, IRAB3N, IRAB4C, &
             &IRAB4N, IRAB6C, IRAB6N, IRAT1C, IRAT1N, IRAT2C, &
             &IRAT2N, IRAT3C, IRAT3N, IRAT4C, IRAT4N, IRAT5C, &
             &IRAT5N, ISPD, ISPDL, ISPDM, ISPT, ISPTL, &
             &ISPTM, IST, IST2, ISTRIDE, ISTV, ISVD, ISVDL, &
             &ISVDM, ISVT, ISVTL, ISVTM, ITT, ITTL, ITTM, &
             &IUPP, IUT, IUTL, IVORT, IVPP, IVT, IVTL, &
             &JB, JGL, JJ, JROF, JI

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFIRST, LLIO

!     LOCAL REAL SCALARS
REAL_B :: ZDUM


INTERFACE
#include "sc2rdf.h"
END INTERFACE

DATA LLFIRST /.TRUE./
SAVE LLFIRST

!     ------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!              --------------------------------

!*       1.1 INITIAL SETUP

IF (ALLOCATED(GTF)) THEN
  IF (SIZE(GTF) /= KFFIELDS*NPROMAG) DEALLOCATE(GTF)
ENDIF
IF(.NOT.ALLOCATED(GTF)) ALLOCATE(GTF(KFFIELDS,NPROMAG))
!$OMP PARALLEL DO PRIVATE(JJ,JI)
DO JJ=1,NPROMAG
  DO JI=1,KFFIELDS
    GTF(JI,JJ)=_ZERO_
  ENDDO
ENDDO
!$OMP END PARALLEL DO

IF (LELAM) THEN
  ALLOCATE(ZALFA(NDLON,NGALEF))
  ZALFA(:,:)=_ZERO_
ENDIF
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
!*       2.    READ IN FOURIER DATA.
!              --------------------

IF (KMLAT <= NSLBR) THEN
  CALL GSTATS(7,0)

!*       2.1   COMPUTE ADRESSES

  IF (LMESSP.OR.NSLBCT(3,KMLAT)  ==  1) THEN
    IF (CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'C'.OR.&
     &CDCONF == 'D'.OR.CDCONF == '1'.OR.CDCONF == '2') THEN
      CALL SC2CGAP(IVORT,IDIVT,IUT,IVT,IUTL,IVTL &
       &,IHVT,ITT,IQT,IO3T,ILT,IIT,ISPD,ISVD &
       &,IHVTL,ITTL,IQTL,IO3TL,ILTL,IITL,ISPDL,ISVDL &
       &,IHVTM,ITTM,IQTM,IO3TM,ILTM,IITM,ISPDM,ISVDM &
       &,ISVT,ISVTL,ISVTM,ISPT,ISPTL,ISPTM,IEVT,IAT &
       &,INUL,INUL,INUL,IFLDSGT,IFLDSFLT,LDERR,.FALSE.&
       &,LRUBC,NPSP,NFLEVL)
    ELSEIF (CDCONF  ==  'P') THEN
      IFLDSGT=NGT0FPB
      IFLDSFLT=NGT0FPB
    ENDIF
    IF(LDRETC)THEN
      CALL SC2CGAPTC(.FALSE.,.FALSE.,LDRETC,.FALSE.,.FALSE.,.FALSE. &
       &,IRAB3C,IRAB4C,IRAB6C,IRAB3N,IRAB4N,IRAB6N &
       &,IRAT1C,IRAT2C,IRAT3C,IRAT4C,IRAT5C &
       &,IRAT1N,IRAT2N,IRAT3N,IRAT4N,IRAT5N &
       &,ICOR,IAC &
       &,IFLDSGTC)
      IFLDSFLTTC=IFLDSGTC
    ENDIF
  ENDIF

!*       2.2   READ IN FOURIER DATA

  IF (LMESSP.OR.NSLBCT(4,KMLAT)  ==  1) THEN
    IF(.NOT.LMESSP)THEN
      KSTROW=MAX(1,NSLBCT(1,KMLAT))
      KENDROW=MIN(NDGL,NSLBCT(2,KMLAT))
    ELSE
      KSTROW=1
      KENDROW=MIN(NDGL,NULTPP(MYSETW))
    ENDIF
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
       &,ILENB,NIOFOU1,GT0BUF,NLENGT0B,GTF,ISTRIDE,KFFIELDS)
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
       &,ILENB,NIOFOU15,GT5BUF,NLENGT5B,GTF,ISTRIDE,KFFIELDS)
    ELSEIF (CDCONF == '1'.OR.CDCONF == '2') THEN
      ILENB=NBLIODFA
      IF(LADER.AND.LDERR) THEN
        ISTRIDE=NUBLITD
      ELSE
        ISTRIDE=NUBLITB
      ENDIF
      CALL SC2RDF(LIOFOU1,KSTROW,KENDROW,IFLDSFLT,NSTAGT0B &
       &,ILENB,NIOFOU1,GT0BUF,NLENGT0B,GTF,ISTRIDE,KFFIELDS)
    ELSEIF (CDCONF == 'P') THEN
      ILENB=NBLIODFP
      ISTRIDE=NUBLITP
      CALL SC2RDF(LIOFOU1,KSTROW,KENDROW,IFLDSFLT,NSTAGT0B &
       &,ILENB,NIOFOU1,GT0BUF,NLENGT0B,GTF,ISTRIDE,KFFIELDS)
    ENDIF

!*       2.3   DEALLOCATE FOURIER COEFFICIENT BUFFER (LMESS=.T. CASE)
!*              IT HAS BEEN ALLOCATED IN LTINVH

    IF (LMESSP.AND.(CDCONF == 'A'.OR.CDCONF == 'B'.OR.&
     &CDCONF == '1'.OR.CDCONF == '2'.OR.CDCONF == 'P')) THEN
      IF (ALLOCATED(GT0BUF).AND..NOT.LOMPDIST) DEALLOCATE(GT0BUF)
      IF (ALLOCATED(GTXBUF).AND..NOT.LOMPDIST) DEALLOCATE(GTXBUF)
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
!*       3.   FOURIER SPACE COMPUTATIONS, INVERSE FOURIER TRANSFORM.
!             -----------------------------------------------------

IF (KMLAT <= NSLBR) THEN

!*       3.1   FOURIER SPACE COMPUTATIONS

  IF (LMESSP.OR.NSLBCT(4,KMLAT)  ==  1) THEN
    IF (.NOT.LMESSP)THEN
      KSTROW=MAX(1,NSLBCT(1,KMLAT))
      KENDROW=MIN(NDGL,NSLBCT(2,KMLAT))
    ELSE
      KSTROW=1
      KENDROW=MIN(NDGL,NULTPP(MYSETW))
    ENDIF
    IF (CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'C'.OR.&
     &CDCONF == 'D'.OR.CDCONF == '1'.OR.CDCONF == '2') THEN
      IF (LELAM) THEN
        IF (CDCONF == '1' .OR. CDCONF == '2') THEN
          CALL ESC2XD(KSTROW,KENDROW,LDERR &
           &,GTF(IUT,1)  ,GTF(IVT,1)  ,GTF(IHVT,1)&
           &,ZDUM, GTF(ISPT,1)&
           &,ZDUM, ZDUM, ZDUM, ZDUM, ZDUM,KFFIELDS)
        ELSE
          CALL ESC2XD(KSTROW,KENDROW,LDERR &
           &,GTF(IUT,1)  ,GTF(IVT,1)  ,GTF(IHVT,1)&
           &,GTF(ISVT,1) ,GTF(ISPT,1) ,GTF(IUTL,1)&
           &,GTF(IVTL,1) ,GTF(IHVTL,1),GTF(ISVTL,1)&
           &,GTF(ISPTL,1),KFFIELDS)
        ENDIF
      ELSE
        CALL SC2FSC(KSTROW,KENDROW,LDERR &
         &,GTF(IUT,1),GTF(IVT,1),GTF(IHVT,1),GTF(ISVT,1)&
         &,GTF(ISPT,1),GTF(IHVTM,1),GTF(ISVTM,1),GTF(ISPTM,1)&
         &,GTF(IUTL,1),GTF(IVTL,1),GTF(IHVTL,1),GTF(ISVTL,1)&
         &,GTF(ISPTL,1),KFFIELDS)
      ENDIF
    ELSEIF (CDCONF == 'P') THEN
      IF (NLEVUMOM > 0.AND.LFIT3) THEN
        IUPP=1
        IVPP=NLEVUMOM+1
        IF (.NOT. LELAM) THEN
          CALL SC2FPFSC(KSTROW,KENDROW,GTF(IUPP,1),GTF(IVPP,1),NLEVUMOM &
           &,KFFIELDS)
        ENDIF
      ENDIF
    ENDIF
  ENDIF

!*       3.2   INVERSE FOURIER TRANSFORM

  IF (LMESSP.OR.NSLBCT(3,KMLAT)  ==  1) THEN
    IF(.NOT.LMESSP)THEN
      KSTROW=MAX(1,NSLBCT(1,KMLAT))
      KENDROW=MIN(NDGL,NSLBCT(2,KMLAT))
    ELSE
      KSTROW=1
      KENDROW=MIN(NDGL,NULTPP(MYSETW))
    ENDIF
    IF (CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'C'.OR.&
     &CDCONF == 'D'.OR.CDCONF == 'P'.OR.CDCONF == '1'&
     &.OR.CDCONF == '2') THEN
      IF (IFLDSGT > KFFIELDS) CALL ABOR1('FTINVH : IFLDSGT TOO BIG ')
      CALL FTINV(KSTROW,KENDROW,GTF,PWORK,KWORK,IFLDSGT,KFFIELDS)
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

!*       3.3  T0-COUPLING ("CANARI ONLY")

! the code should be properly cleaned :
! the condition (CDCONF.NE.'P'.AND.LRUBC) stands for a fix, but it should be
! replaced by a specific configuration letter, unless "A"+LRUBC is tolerated
! the condition (LELAM.AND.LECOBI.AND.NECRIPL.EQ.0) .OR.
! (LELAM.AND.LECOBI.AND.LRUBC) seems "too much" : a choice of configuration letters
! should be enough ('2' + ?)
  IF (KMLAT <= NSLBR) THEN
    IF((LELAM.AND.LECOBI.AND.NECRIPL == 0).OR.&
     &(LELAM.AND.LECOBI.AND.LRUBC))  THEN
      IF (NSLBCT(3,KMLAT)  ==  1) THEN
        KSTROW=MAX(1,NSLBCT(1,KMLAT))
        KENDROW=MIN(NDGL,NSLBCT(2,KMLAT))
        IF (CDCONF == '2'.OR.(CDCONF /= 'P'.AND.LRUBC)) THEN
          DO JGL=KSTROW,KENDROW
            IF (LMESSP) THEN
              ISTV=(JGL-1)*NONL(NPTRFLOFF+JGL,MYSETB)+1
              IENDV=ISTV+NONL(NPTRFLOFF+JGL,MYSETB)-1
              IST =NCIST(JGL)
              IEND1=IST+NDLUXL(NPTRFLOFF+JGL,MYSETB)-1
              IEND=NCIEND(JGL)
              IST2=1
              IEND2=NONL(NPTRFLOFF+JGL,MYSETB)
            ELSE
!jfe               ISTV =NSTAGP(JGL)+1
              ISTV =NSTAGP(NSLBCT(1,KMLAT))+1
              IENDV=ISTV+NDLON-1
!jfe               IST =NDIST(JGL)
!jfe               IEND1=NDIEND(JGL)
              IST =NCIST(JGL)
              IEND1=NCIEND(JGL)
              IEND=NCIEND(JGL)
              IST2=1
              IEND2=NCIEND(JGL)-NCIST(JGL)+1
            ENDIF
            ZGT=_ZERO_
            ZALFA(1:IENDV-ISTV+1,:)=EALFA(ISTV:IENDV,:)
            IF (CDCONF == '2') THEN
              DO JJ=1,KFFIELDS
                DO JI=IST,IEND1
                  ZGT(JI-IST+1,JJ)=GTF(JJ,JI)
                ENDDO
              ENDDO
              CALL ELSCO(JGL,ZALFA &
               &,ZGT(1,IUT),ZGT(1,IVT),ZGT(1,ITT)&
               &,ZGT(1,IQT),ZGT(1,ILT),ZGT(1,IIT)&
               &,ZGT(1,ISPD),ZGT(1,ISVD),ZGT(1,ISVT)&
               &,ZGT(1,ISPT))
              DO JJ=1,KFFIELDS
                DO JI=IST,IEND
                  GTF(JJ,JI)=ZGT(JI-IST+1,JJ)
                ENDDO
              ENDDO
            ELSEIF (CDCONF /= 'P'.AND.LRUBC) THEN
              IALF = MIN(NFALFA(2),NGALEF)
              DO JI=IST,IEND
                ZGT(JI-IST+1,IEVT)=GTF(IEVT,JI)
              ENDDO
              DO JROF = IST2, IEND2
                ZGT(JROF,IEVT)=(_ONE_-ZALFA(JROF,IALF))*ZGT(JROF,IEVT)
              ENDDO
              DO JI=IST,IEND
                GTF(IEVT,JI)=ZGT(JI-IST+1,IEVT)
              ENDDO
            ENDIF
          ENDDO
        ENDIF
      ENDIF
    ENDIF
  ENDIF

  IF (LMESSP.OR.NSLBCT(3,KMLAT) == 1.AND.CDCONF /= '0') THEN
    IF (LMESSP) THEN

!       Transpose the longitudinal FFT data structures to grid columns

      IF (CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'C'.OR.&
       &CDCONF == 'D'.OR.CDCONF == 'P'.OR.CDCONF == '1'.OR.&
       &CDCONF == '2') THEN
        IF (CDCONF == 'P') THEN
          IFLDSGTMX=IFLDSGT
        ELSE
          IFLDSGTMX = NG3D0*((NFLEVG-1)/NPRTRV+1)+NG2D0
        ENDIF
        IBUFLEN=NGPTOTMX*IFLDSGTMX
        CALL GSTATS(57,0)
        CALL TRLTOG(GTF,PGT,IFLDSGT,KGPFIELDS,IBUFLEN,IVAR0,ITABLE0,&
       &  IFLEN0,KFFIELDS)
        CALL GSTATS(57,1)
      ELSE
        CALL ABOR1('FTINVH : CDCONF NOT IMPLEMENTED FOR MP')
      ENDIF
      IF (LDRETC) THEN
        CALL ABOR1('FTINV : not implemented for transm.coef.')
      ENDIF
    ELSE

!       For the shared memory version only a plain copy is required

      IF (CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'C'.OR.&
       &CDCONF == 'D'.OR.CDCONF == 'P'.OR.CDCONF == '1'.OR.&
       &CDCONF == '2') THEN

        DO JJ=1,IFLDSGT
          DO JI=1,NPROMAG
            PGT(JI,JJ,1)=GTF(JJ,JI)
          ENDDO
        ENDDO

      ENDIF
      IF (LDRETC) THEN
        PGTTC(:,1:IFLDSGTC,1)=ZGTC(:,1:IFLDSGTC)
      ENDIF
    ENDIF
  ENDIF
ENDIF

IF (LELAM) THEN
  DEALLOCATE(ZALFA)
ENDIF

IF (ALLOCATED(GTF).AND..NOT.LOMPDIST) DEALLOCATE(GTF)

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE FTINVH
