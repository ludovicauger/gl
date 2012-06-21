      SUBROUTINE FTDIRH(CDCONF,KMLATLAG,LDWRTC0,KSTROWL,KENDROWL,
     &                  KFLDSGT1,KFLDSGTC,KFLDSFLTTC,
     &                  KGPFIELDS,KBLOCKS,KWORK,PGT1,PGTTC)
!****-------------------------------------------------------------------
!**** *FTDIRH* - Control routine for direct Fourier Transform

!     Purpose.   Control routine for direct Fourier Transform
!     --------
!**   Interface.
!     ----------
!        *CALL* *FTDIRH ()

!        Explicit arguments :  CDCONF   - configuration of work (see doc.)
!        --------------------  KMLATLAG -
!                              LDWRTC0  -
!                              KSTROWL  -
!                              KENDROWL -
!                              KFLDSGT1 -
!                              KFLDSGTC -
!                              KFLDSFLTTC -
!                              KGPFIELDS -
!                              KBLOCKS  -
!                              KWORK    -
!                              PGT1     -
!                              PGTTC    -

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!                 : 97-04-04 Transform for radiation coefficients
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGSA    ,NDGSAL   ,NDGENL   ,NDLON    ,
     &            NDLSUR   ,NFLEVL   ,NFLEVG   ,NPROMA   ,NPROMAG  ,
     &            NG2D1    ,NG3D1    ,NG3D1N
      USE YOMCT0   , ONLY : NFFTCR   ,NPROCB   ,NMESSP   ,NPRINTLEV,
     &            NPRTRV   ,LIOFOU1  ,LMESSP   ,LOUTPUT  ,LALLOPR
      USE YOMIOS   , ONLY : NIOFOU1  ,NBLIODFA ,NBLIODFB ,NBLIODFC ,
     &            NBLIODFP ,NUBLDTTC
      USE YOMGEM   , ONLY : NLOENG   ,NMENTC   ,NGPTOTMX
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NSLBR
      USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B
      USE YOMFP4   , ONLY : NGT1FP
      USE YOMFFT   , ONLY : TRIGS    ,NFAX     ,NFFTW
      USE YOMLUN   , ONLY : NULOUT
      USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M
      USE YOMMP    , ONLY : NPSP     ,NFRSTLOFF
      USE YOMMPAUX , ONLY : TIMARI
      USE YOMGTCB  , ONLY : NLENGTCB ,GTCBUF   ,NSTAGTCB

      IMPLICIT LOGICAL (L)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      CHARACTER*9 CDCONF
      REAL ZWORK(NDLSUR*NFFTW*NFFTCR)
      REAL PGT1(NPROMA,KGPFIELDS,KBLOCKS)
      REAL PGTTC(NPROMA,KFLDSGTC,KBLOCKS)

!*    Grid point arrays at time t and t+dt
      REAL ZGT1F(NPROMAG,KFLDSGT1)
      REAL ZGTC(NPROMAG,KFLDSGTC)

      INTEGER ITABLE1(2*NMESSP,NG3D1+NG2D1,NPRTRV)
      INTEGER IVAR1(NPRTRV)

      INTERFACE
#include "sc2wrf.h"
      END INTERFACE

      DATA LLFIRST /.TRUE./

!     ------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!              ---------------------------------

      IF(LMESSP) THEN

        IFLEN1=NG3D1+NG2D1
        IF (CDCONF(7:7).EQ.'P') THEN
          CALL SUFPTRDIR(IFLEN1,IVAR1,ITABLE1)
        ELSE
          CALL SUTRDIR(CDCONF(7:7),IVAR1,ITABLE1,IFLEN1)
        ENDIF

        IF( LOUTPUT.AND.LLFIRST )THEN
          LLFIRST=.FALSE.
          DO JB=1,NPRTRV
            WRITE(UNIT=NULOUT,FMT='('' FTDIRH: ITABLE1 FOR B-SET'',I4)')
     &         JB
            WRITE(UNIT=NULOUT,FMT='(20(1X,I4))')(ITABLE1(1,JJ,JB),
     &         JJ=1,IFLEN1)
            WRITE(UNIT=NULOUT,FMT='(20(1X,I4))')(ITABLE1(2,JJ,JB),
     &         JJ=1,IFLEN1)
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       7.    DIRECT FOURIER TRANSFORMS.
!              --------------------------

      IF (KMLATLAG.GE.NDGSA .AND. KMLATLAG.LE.NSLBR) THEN
        IF (NSLBCT(4,KMLATLAG) .EQ. 1) THEN

!  Transpose grid column data to longitudinal data for the FFT

          IF (LMESSP) THEN
            IF    ( CDCONF(7:7).EQ.'A'.OR.CDCONF(7:7).EQ.'T' )THEN
              IG3FLDS=NG3D1N
            ELSEIF( CDCONF(7:7).EQ.'B' )THEN
              IG3FLDS=NG3D1P
            ELSEIF( CDCONF(7:7).EQ.'C' )THEN
              IG3FLDS=NG3D1M
            ELSEIF( CDCONF(7:7).EQ.'P' )THEN
            ELSE
              CALL ABOR1(' FTDIRH : invalid CDCONF(7:7) config')
            ENDIF
            IF ( CDCONF(7:7).NE.'P' )THEN
              ILATFLDS=IG3FLDS*NFLEVL+NG2D1*NPSP
              ICOLFLDS=IG3FLDS*NFLEVG+NG2D1
              ILATFLDSMX=IG3FLDS*((NFLEVG-1)/NPROCB+1)+NG2D1
            ELSE
              ILATFLDS=NGT1FP
              ICOLFLDS=NGT1FP
              ILATFLDSMX=NGT1FP
            ENDIF
            IF( KFLDSGT1.NE.ICOLFLDS )THEN
              CALL ABOR1(' FTDIRH : KFLDSGT1.NE.ICOLFLDS')
            ENDIF
            IF (NPROCB.EQ.1) THEN
              IBUFLEN=NDLON*ILATFLDSMX
            ELSE
              IBUFLEN=NGPTOTMX*ILATFLDSMX
            ENDIF

            CALL TRGTOL(ZGT1F,PGT1,ILATFLDS,KGPFIELDS,IBUFLEN,
     &       IVAR1,ITABLE1,IFLEN1)

! Be careful : We have transposed, so now nflev=nflevl
            KFLDSGT1=ILATFLDS
            IF (LDWRTC0) THEN
              CALL ABOR1(' FTDIRH : not implemented for rad.coef.')
            ENDIF
          ELSE
            ZGT1F(:,1:KFLDSGT1)=PGT1(:,1:KFLDSGT1,1)
            IF (LDWRTC0) THEN
              ZGTC(:,1:KFLDSGTC)=PGTTC(:,1:KFLDSGTC,1)
            ENDIF
          ENDIF
          CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)
          CALL FTDIR(KSTROWL,KENDROWL,ZGT1F,ZWORK,KWORK,KFLDSGT1)
          IF (LDWRTC0) THEN
            IDIMTRIGS=NDLON*NFFTCR
            IGLN=NDGSAL+NFRSTLOFF
            CALL FTTCDIR(KSTROWL,KENDROWL,NDGSAL,NDGENL,NPROMA
     &       ,KFLDSGTC,KWORK,IDIMTRIGS,NMENTC(IGLN)
     &       ,NLOENG(IGLN),NSTABUF(IGLN),NCIST(IGLN)
     &       ,NFAX(1,IGLN),TRIGS(1,IGLN),ZGTC,ZWORK)
          ENDIF
          CALL USER_CLOCK(PELAPSED_TIME_SINCE=ZCLOCK)
          TIMARI(6)=TIMARI(6)+ZCLOCK
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       8.    WRITE OUT FOURIER DATA
!              ----------------------

      IF (KMLATLAG.GE.NDGSA .AND. KMLATLAG.LE.NSLBR) THEN
        IF (NSLBCT(4,KMLATLAG) .EQ. 1) THEN

!*        8.1   ALLOCATE FOURIER COEFFICIENT BUFFER  (LMESSP=.T. CASE)
!*              IT IS DEALLOCATED IN LTDIRH

          IF (LMESSP) THEN
            LLP=NPRINTLEV.GE.1.OR.LALLOPR
            ALLOCATE(GT0BUF(NLENGT0B))
            IF(LLP)WRITE(NULOUT,9)'GT0BUF   ',SIZE(GT0BUF),SHAPE(GT0BUF)
          ENDIF

!*        8.2   WRITE OUT FOURIER DATA

          IF (CDCONF(8:8).EQ.'A' .OR. CDCONF(8:8).EQ.'T' .OR.
     &        CDCONF(8:8).EQ.'G' ) THEN
            ILENB = NBLIODFA
          ELSEIF (CDCONF(8:8).EQ.'B') THEN
            ILENB = NBLIODFB
          ELSEIF (CDCONF(8:8).EQ.'C') THEN
            ILENB = NBLIODFC
          ELSEIF (CDCONF(8:8).EQ.'P') THEN
            ILENB = NBLIODFP
          ENDIF
          CALL SC2WRF(LIOFOU1,CDCONF(7:7),KSTROWL,KENDROWL,NSTAGT0B
     &               ,ILENB,KFLDSGT1,ZGT1F,GT0BUF,NLENGT0B)

          IF (LDWRTC0) THEN
!            -----------------------
!            IO scheme not yet coded
            LLIO=.FALSE.
            IOFOUTC=NIOFOU1
            ILENBTC=0
!            -----------------------
            ISTRIDE=NUBLDTTC
            CALL SC2WRFTC(LLIO,KSTROWL,KENDROWL,KFLDSFLTTC,ISTRIDE
     &       ,NLENGTCB,ILENBTC
     &       ,IOFOUTC,NSTAGTCB,ZGTC,GTCBUF)
          ENDIF
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END SUBROUTINE FTDIRH
