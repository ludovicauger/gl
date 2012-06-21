      SUBROUTINE FTINVH (CDCONF,KMLAT,LDERR,LDRETC,
     &                   PWORK,KWORK,PGT,PGTTC,
     &                   KSTROW,KENDROW,KFFIELDS,KGPFIELDS,KBLOCKS)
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
!       P. LeMoigne: 98-06-08  Phasing with CY19 of Arpege/Ifs
!       E. Holm    : 97-12-18  Call to SC2CGAP changed (incl. ozone)
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGL     ,NDGSAL   ,NDGENL   ,NDLON    ,
     &            NDLSUR   ,NFLEVL   ,NFLEVG   ,NPROMA   ,NPROMAG  ,
     &            NFGPUA   ,NGTC     ,NG2D0    ,NG3D0    ,NGT0     ,
     &            LADER    ,NDLUXL
      USE YEMDIM   , ONLY : NGALEF   ,LECOBI
      USE YOMCT0   , ONLY : NCONF    ,NFFTCR   ,NPROCB   ,NMESSP   ,
     &            LIOFOU1  ,LIOFOU15 ,LRPOLE   ,LMESSP   ,LOUTPUT  ,
     &            LELAM    ,LRUBC
      USE YEMCT0   , ONLY : NECRIPL
      USE YOMIOS   , ONLY : NIOFOU1  ,NUBLITB  ,NUBLITD  ,NUBLITP  ,
     &            NBLIOIFB ,NBLIOIFD ,NIOFOU15 ,NBLIOIFB5,NBLIOIFD5,
     &            NBLIODFA ,NBLIODFP ,NUBLITTC
      USE YOMGEM   , ONLY : NLOENG   ,NMENTC   ,NGPTOTMX ,NSTAGP
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NSLBR    ,
     &                      NCIEND
      USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B
      USE YOMGT5B  , ONLY : NLENGT5B ,GT5BUF
      USE YOMPOLE  , ONLY : RPOLE0   ,RPOLE1   ,RPOLE2   ,RPOLE05  ,
     &            RPOLE15  ,RPOLE25
      USE YOMFP4   , ONLY : NGT0FPB
      USE YOMVPOS  , ONLY : NLEVUMOM ,LFIT3
      USE YOMLUN   , ONLY : NULOUT
      USE YOMFFT   , ONLY : TRIGS    ,NFAX     ,NFFTW
      USE YOMMP    , ONLY : NPSP     ,NFRSTLOFF,MYSETB   ,NONL     ,
     &                      NPTRFLOFF
      USE YOMMPAUX , ONLY : TIMARI
      USE YOMGTCB  , ONLY : NLENGTCB ,GTCBUF   ,NSTAGTCB
      USE YEMBICU  , ONLY : EALFA

      IMPLICIT LOGICAL (L)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      CHARACTER*1 CDCONF
      REAL PWORK(NDLSUR*NFFTW*NFFTCR)
      REAL PGT(NPROMA,KGPFIELDS,KBLOCKS)
      REAL PGTTC(NPROMA,NGTC,KBLOCKS)

      REAL ZGTF(NPROMAG,KFFIELDS)
      REAL ZGTC(NPROMAG,NGTC)
      REAL ZGT(NDLON,KFFIELDS)
      REAL, ALLOCATABLE ::ZALFA(:,:)

      INTEGER ITABLE0(2*NMESSP,NG3D0+NG2D0,NPROCB)
      INTEGER IVAR0(NPROCB)

      INTERFACE
#include "sc2rdf.h"
      END INTERFACE

      DATA LLFIRST /.TRUE./

!     ------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!              --------------------------------

!*       1.1 INITIAL SETUP

      ZGTF(:,:)=0.
      IF (LELAM) THEN
        ALLOCATE(ZALFA(NDLON,NGALEF))
        ZALFA(:,:)=0.
      ENDIF
      IF (LMESSP) THEN
        IFLDS=NGT0+NFGPUA

        IFLEN0=NG3D0+NG2D0
        IF (CDCONF.EQ.'P') THEN
          CALL SUFPTRINV(IFLEN0,IVAR0,ITABLE0)
        ELSE
          CALL SUTRINV(CDCONF,IVAR0,ITABLE0,IFLEN0,LDERR,.FALSE.)
        ENDIF

        IF( LOUTPUT.AND.LLFIRST )THEN
          LLFIRST=.FALSE.
          DO JB=1,NPROCB
            WRITE(UNIT=NULOUT,FMT='('' FTINVH: ITABLE0 FOR B-SET'',I4)')
     &         JB
            WRITE(UNIT=NULOUT,FMT='(20(1X,I4))')(ITABLE0(1,JJ,JB),
     &         JJ=1,IFLEN0)
            WRITE(UNIT=NULOUT,FMT='(20(1X,I4))')(ITABLE0(2,JJ,JB),
     &         JJ=1,IFLEN0)
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
!*       2.    READ IN FOURIER DATA.
!              --------------------

      IF (KMLAT.LE.NSLBR) THEN

!*       2.1   COMPUTE ADRESSES

        IF (NSLBCT(3,KMLAT) .EQ. 1) THEN
          IF (CDCONF.EQ.'A'.OR.CDCONF.EQ.'B'.OR.CDCONF.EQ.'C'.OR.
     &        CDCONF.EQ.'D'.OR.CDCONF.EQ.'1'.OR.CDCONF.EQ.'2') THEN
            CALL SC2CGAP(IVORT,IDIVT,IUT,IVT,IUTL,IVTL 
     &            ,IHVT,ITT,IQT,IO3T,ILT,IIT,ISPD,ISVD
     &            ,IHVTL,ITTL,IQTL,IO3TL,ILTL,IITL,ISPDL,ISVDL
     &            ,IHVTM,ITTM,IQTM,IO3TM,ILTM,IITM,ISPDM,ISVDM
     &            ,ISVT,ISVTL,ISVTM,ISPT,ISPTL,ISPTM,IEVT,IAT 
     &            ,INUL,INUL,INUL,IFLDSGT,IFLDSFLT,LDERR,.FALSE.
     &            ,LRUBC,NPSP,NFLEVL)
          ELSEIF (CDCONF .EQ. 'P') THEN
            IFLDSGT=NGT0FPB
            IFLDSFLT=NGT0FPB
          ENDIF
          IF(LDRETC)THEN
            CALL SC2CGAPTC(IRAB3C,IRAB4C,IRAB6C,IRAB3N,IRAB4N,IRAB6N
     &                    ,IRAT1C,IRAT2C,IRAT3C,IRAT4C,IRAT5C
     &                    ,IRAT1N,IRAT2N,IRAT3N,IRAT4N,IRAT5N
     &                    ,ICOR,IAC
     &                    ,IFLDSGTC)
            IFLDSFLTTC=IFLDSGTC
          ENDIF
        ENDIF

!*       2.2   READ IN FOURIER DATA

        IF (NSLBCT(4,KMLAT) .EQ. 1) THEN
          KSTROW=MAX(1,NSLBCT(1,KMLAT))
          KENDROW=MIN(NDGL,NSLBCT(2,KMLAT))
          IF (CDCONF.EQ.'A'.OR.CDCONF.EQ.'B') THEN
            IF (CDCONF.EQ.'A') THEN
              ILENB=NBLIOIFD
            ELSE
              ILENB=NBLIOIFB
            ENDIF
            IF(LADER.AND.LDERR) THEN
              ISTRIDE=NUBLITD
            ELSE
              ISTRIDE=NUBLITB
            ENDIF
            CALL SC2RDF(LIOFOU1,KSTROW,KENDROW,IFLDSFLT,NSTAGT0B
     &                 ,ILENB,NIOFOU1,GT0BUF,NLENGT0B,ZGTF,ISTRIDE)
          ELSEIF (CDCONF.EQ.'C'.OR.CDCONF.EQ.'D') THEN
            IF (CDCONF.EQ.'C') THEN
              ILENB=NBLIOIFD5
            ELSE
              ILENB=NBLIOIFB5
            ENDIF
            IF(LADER.AND.LDERR) THEN
              ISTRIDE=NUBLITD
            ELSE
              ISTRIDE=NUBLITB
            ENDIF
            CALL SC2RDF(LIOFOU15,KSTROW,KENDROW,IFLDSFLT,NSTAGT0B
     &                 ,ILENB,NIOFOU15,GT5BUF,NLENGT5B,ZGTF,ISTRIDE)
          ELSEIF (CDCONF.EQ.'1'.OR.CDCONF.EQ.'2') THEN
            ILENB=NBLIODFA
            IF(LADER.AND.LDERR) THEN
              ISTRIDE=NUBLITD
            ELSE
              ISTRIDE=NUBLITB
            ENDIF
            CALL SC2RDF(LIOFOU1,KSTROW,KENDROW,IFLDSFLT,NSTAGT0B
     &                 ,ILENB,NIOFOU1,GT0BUF,NLENGT0B,ZGTF,ISTRIDE)
          ELSEIF (CDCONF.EQ.'P') THEN
            ILENB=NBLIODFP
            ISTRIDE=NUBLITP
            CALL SC2RDF(LIOFOU1,KSTROW,KENDROW,IFLDSFLT,NSTAGT0B
     &                 ,ILENB,NIOFOU1,GT0BUF,NLENGT0B,ZGTF,ISTRIDE)
          ENDIF

!*       2.3   DEALLOCATE FOURIER COEFFICIENT BUFFER (LMESS=.T. CASE)
!*              IT HAS BEEN ALLOCATED IN LTINVH

          IF (LMESSP.AND.(CDCONF.EQ.'A'.OR.CDCONF.EQ.'B'.OR.
     &                    CDCONF.EQ.'1'.OR.CDCONF.EQ.'2'.OR.
     &                    CDCONF.EQ.'P')) THEN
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
            CALL SC2RDFTC(LLIO,KSTROW,KENDROW,IFLDSFLTTC,ISTRIDE
     &                   ,NLENGTCB,ILENBTC
     &                   ,IOFOUTC,NSTAGTCB,GTCBUF,ZGTC)
          ENDIF
        ENDIF

!*       2.4   GET POLE VALUES

        IF (NSLBCT(3,KMLAT).EQ.1.AND.LRPOLE.AND.NCONF/100.NE.5) THEN
          KSTROW=MAX(0,NSLBCT(1,KMLAT))
          KENDROW=MIN(NDGL+1,NSLBCT(2,KMLAT))
          IF (CDCONF.EQ.'A'.OR.CDCONF.EQ.'B') THEN
            CALL SC2GTP(KSTROW,KENDROW,IFLDSGT,RPOLE0,RPOLE1,RPOLE2
     &       ,ZGTF,ZGTF(1,IVORT),ZGTF(1,IDIVT),ZGTF(1,IUT),ZGTF(1,IVT)
     &       ,ZGTF(1,IHVT),ZGTF(1,ISVT),ZGTF(1,ISPT),ZGTF(1,IUTL)
     &       ,ZGTF(1,IVTL),ZGTF(1,IHVTL),ZGTF(1,ISVTL),ZGTF(1,ISPTL)
     &       ,ZGTF(1,IHVTM),ZGTF(1,ISVTM),ZGTF(1,ISPTM),LDERR)
          ELSEIF (CDCONF.EQ.'C'.OR.CDCONF.EQ.'D') THEN
            CALL SC2GTP(KSTROW,KENDROW,IFLDSGT,RPOLE05,RPOLE15,RPOLE25
     &       ,ZGTF,ZGTF(1,IVORT),ZGTF(1,IDIVT),ZGTF(1,IUT),ZGTF(1,IVT)
     &       ,ZGTF(1,IHVT),ZGTF(1,ISVT),ZGTF(1,ISPT),ZGTF(1,IUTL)
     &       ,ZGTF(1,IVTL),ZGTF(1,IHVTL),ZGTF(1,ISVTL),ZGTF(1,ISPTL)
     &       ,ZGTF(1,IHVTM),ZGTF(1,ISVTM),ZGTF(1,ISPTM),LDERR)
          ELSEIF (CDCONF.EQ.'1'.OR.CDCONF.EQ.'2') THEN
            CALL ABOR1(' **SCAN2M** configuration not validated')
          ENDIF
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
!*       3.   FOURIER SPACE COMPUTATIONS, INVERSE FOURIER TRANSFORM.
!             -----------------------------------------------------

      IF (KMLAT.LE.NSLBR) THEN

!*       3.1   FOURIER SPACE COMPUTATIONS (NOT POLE ROWS)

        IF (NSLBCT(4,KMLAT) .EQ. 1) THEN
          KSTROW=MAX(1,NSLBCT(1,KMLAT))
          KENDROW=MIN(NDGL,NSLBCT(2,KMLAT))
          IF (CDCONF.EQ.'A'.OR.CDCONF.EQ.'B'.OR.CDCONF.EQ.'C'.OR.
     &        CDCONF.EQ.'D'.OR.CDCONF.EQ.'1'.OR.CDCONF.EQ.'2') THEN
            IF (LELAM) THEN
              IF (CDCONF.EQ.'1' .OR. CDCONF.EQ.'2') THEN
                CALL ESC2XD(KSTROW,KENDROW,LDERR
     &                     ,ZGTF(1,IUT)  ,ZGTF(1,IVT)  ,ZGTF(1,IHVT)
     &                     ,ZDUM, ZGTF(1,ISPT)
     &                     ,ZDUM, ZDUM, ZDUM, ZDUM, ZDUM)
              ELSE
                CALL ESC2XD(KSTROW,KENDROW,LDERR
     &                     ,ZGTF(1,IUT)  ,ZGTF(1,IVT)  ,ZGTF(1,IHVT)
     &                     ,ZGTF(1,ISVT) ,ZGTF(1,ISPT) ,ZGTF(1,IUTL)
     &                     ,ZGTF(1,IVTL) ,ZGTF(1,IHVTL),ZGTF(1,ISVTL)
     &                     ,ZGTF(1,ISPTL))
              ENDIF
            ELSE
              CALL SC2FSC(KSTROW,KENDROW,LDERR
     &         ,ZGTF(1,IUT),ZGTF(1,IVT),ZGTF(1,IHVT),ZGTF(1,ISVT)
     &         ,ZGTF(1,ISPT),ZGTF(1,IHVTM),ZGTF(1,ISVTM),ZGTF(1,ISPTM)
     &         ,ZGTF(1,IUTL),ZGTF(1,IVTL),ZGTF(1,IHVTL),ZGTF(1,ISVTL)
     &         ,ZGTF(1,ISPTL))
            ENDIF
          ELSEIF (CDCONF.EQ.'P') THEN
            IF (NLEVUMOM.GT.0.AND.LFIT3) THEN
              IUPP=1
              IVPP=NLEVUMOM+1
              IF (.NOT. LELAM) THEN
                CALL SC2FPFSC(KSTROW,KENDROW,ZGTF(1,IUPP),ZGTF(1,IVPP)
     &                       ,NLEVUMOM)
              ENDIF
            ENDIF
          ENDIF
        ENDIF

!*       3.2   INVERSE FOURIER TRANSFORM

        IF (NSLBCT(3,KMLAT) .EQ. 1) THEN
          IF (LRPOLE) THEN
            KSTROW=MAX(0,NSLBCT(1,KMLAT))
            KENDROW=MIN(NDGL+1,NSLBCT(2,KMLAT))
          ELSE
            KSTROW=MAX(1,NSLBCT(1,KMLAT))
            KENDROW=MIN(NDGL,NSLBCT(2,KMLAT))
          ENDIF
          CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)
          IF (CDCONF.EQ.'A'.OR.CDCONF.EQ.'B'.OR.CDCONF.EQ.'C'.OR.
     &        CDCONF.EQ.'D'.OR.CDCONF.EQ.'P'.OR.CDCONF.EQ.'1'
     &        .OR.CDCONF.EQ.'2') THEN
            IF (IFLDSGT.GT.KFFIELDS) CALL ABOR1(
     &                      'FTINVH : IFLDSGT TOO BIG ')
            CALL FTINV(KSTROW,KENDROW,ZGTF,PWORK,KWORK,IFLDSGT)
          ENDIF
          IF (LDRETC) THEN
            IDIMTRIGS=NDLON*NFFTCR
            IGLN=NDGSAL+NFRSTLOFF
            CALL FTTCINV(KSTROW,KENDROW,NDGSAL,NDGENL,NPROMA
     &                  ,IFLDSGTC,KWORK,LMESSP,IDIMTRIGS,NMENTC(IGLN)
     &                  ,NLOENG(IGLN),NSTABUF(IGLN),NCIST(IGLN)
     &                  ,NFAX(1,IGLN),TRIGS(1,IGLN),ZGTC,PWORK)
          ENDIF
          CALL USER_CLOCK(PELAPSED_TIME_SINCE=ZCLOCK)
          TIMARI(6)=TIMARI(6)+ZCLOCK
        ENDIF

!*       3.3  T0-COUPLING ("CANARI ONLY")

        IF (KMLAT.LE.NSLBR) THEN
          IF(LELAM.AND.LECOBI.AND.NECRIPL.EQ.0) THEN
            IF (NSLBCT(3,KMLAT) .EQ. 1) THEN
              KSTROW=MAX(1,NSLBCT(1,KMLAT))
              KENDROW=MIN(NDGL,NSLBCT(2,KMLAT))
              IF(CDCONF.EQ.'2') THEN
                DO JGL=KSTROW,KENDROW
                  IF (LMESSP) THEN
                    ISTV=(JGL-1)*NONL(NPTRFLOFF+JGL,MYSETB)+1
                    IENDV=ISTV+NONL(NPTRFLOFF+JGL,MYSETB)-1
                    IST =NCIST(JGL)
                    IEND1=IST+NDLUXL(NPTRFLOFF+JGL,MYSETB)-1
                    IEND=NCIEND(JGL)
                  ELSE
!jfe               ISTV =NSTAGP(JGL)+1
                    ISTV =NSTAGP(NSLBCT(1,KMLAT))+1
                    IENDV=ISTV+NDLON-1
!jfe               IST =NDIST(JGL)
!jfe               IEND1=NDIEND(JGL)
                    IST =NCIST(JGL)
                    IEND1=NCIEND(JGL)
                    IEND=NCIEND(JGL)
                  ENDIF
                  ZGT=0.
                  ZALFA(1:IENDV-ISTV+1,:)=EALFA(ISTV:IENDV,:)
                  ZGT(1:IEND1-IST+1,:)=ZGTF(IST:IEND1,:)
                  CALL ELSCO(JGL,ZALFA
     &                      ,ZGT(1,IUT),ZGT(1,IVT),ZGT(1,ITT)
     &                      ,ZGT(1,IQT),ZGT(1,ILT),ZGT(1,IIT)
     &                      ,ZGT(1,ISPD),ZGT(1,ISVD),ZGT(1,ISVT)
     &                      ,ZGT(1,ISPT))
                  ZGTF(IST:IEND,:)=ZGT(1:IEND-IST+1,:)
                ENDDO
              ENDIF
            ENDIF
          ENDIF
        ENDIF

        IF (NSLBCT(3,KMLAT).EQ.1.AND.CDCONF.NE.'0') THEN
          IF (LMESSP) THEN

!       Transpose the longitudinal FFT data structures to grid columns

            IF (CDCONF.EQ.'A'.OR.CDCONF.EQ.'B'.OR.CDCONF.EQ.'C'.OR.
     &          CDCONF.EQ.'D'.OR.CDCONF.EQ.'P'.OR.CDCONF.EQ.'1'.OR.
     &          CDCONF.EQ.'2') THEN
              IF (CDCONF.EQ.'P') THEN
                IFLDSGTMX=IFLDSGT
              ELSE
                IFLDSGTMX = NG3D0*((NFLEVG-1)/NPROCB+1)+NG2D0
              ENDIF
              IF (NPROCB.EQ.1) THEN
                IBUFLEN=NDLON*IFLDSGTMX
              ELSE
                IBUFLEN=NGPTOTMX*IFLDSGTMX
              ENDIF
              CALL TRLTOG(ZGTF,PGT,IFLDSGT,KGPFIELDS,IBUFLEN,
     &                    IVAR0,ITABLE0,IFLEN0)
            ELSE
              CALL ABOR1('FTINVH : CDCONF NOT IMPLEMENTED FOR MP')
            ENDIF
            IF (LDRETC) THEN
              CALL ABOR1('FTINV : not implemented for transm.coef.')
            ENDIF
          ELSE

!       For the shared memory version only a plain copy is required

            IF (CDCONF.EQ.'A'.OR.CDCONF.EQ.'B'.OR.CDCONF.EQ.'C'.OR.
     &          CDCONF.EQ.'D'.OR.CDCONF.EQ.'P'.OR.CDCONF.EQ.'1'.OR.
     &          CDCONF.EQ.'2') THEN
              PGT(:,1:IFLDSGT,1)=ZGTF(:,1:IFLDSGT)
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

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE FTINVH
