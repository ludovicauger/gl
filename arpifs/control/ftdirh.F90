SUBROUTINE FTDIRH(CDCONF,KMLATLAG,LDWRTC0,KSTROWL,KENDROWL,&
                  &KFLDSGT1,KFLDSGTC,KFLDSFLTTC,&
                  &KGPFIELDS,KBLOCKS,KWORK,PGT1,PGTTC)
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
!        =99-03-29= Deborah Salmond JUMP in FTDIR changed to 1
!        Modified : 99-05-28  D.Salmond - Optimise copies in trltom/trmtol. 
!        Modified : 99-08     D.Salmond - Remove NSLBCT for LMESSP=.TRUE.
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSA    ,NDGSAL   ,NDGENL   ,NDLON    ,&
            &NDLSUR   ,NFLEVL   ,NFLEVG   ,NPROMA   ,NPROMAG  ,&
            &NG2D1    ,NG3D1    ,NG3D1N   ,NGPBLKS
USE YOMCT0   , ONLY : NFFTCR   ,NPRGPEW  ,NMESSP   ,NPRINTLEV,&
            &NPRTRV   ,LIOFOU1  ,LMESSP   ,LOUTPUT  ,LALLOPR
USE YOMIOS   , ONLY : NIOFOU1  ,NBLIODFA ,NBLIODFB ,NBLIODFC ,&
            &NBLIODFP ,NUBLDTTC
USE YOMGEM   , ONLY : NLOENG   ,NMENTC   ,NGPTOTMX
USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NSLBR
USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B
USE YOMGTXB  , ONLY : GTXBUF
USE YOMFP4   , ONLY : NGT1FP
USE YOMFFT   , ONLY : TRIGS    ,NFAX     ,NFFTW
USE YOMLUN   , ONLY : NULOUT
USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M
USE YOMMP    , ONLY : NPSP     ,NFRSTLOFF
USE YOMGTCB  , ONLY : NLENGTCB ,GTCBUF   ,NSTAGTCB
USE YOMOMPDIST , ONLY : LOMPDIST, GT1F


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBLOCKS
INTEGER_M :: KENDROWL
INTEGER_M :: KFLDSFLTTC
INTEGER_M :: KFLDSGT1
INTEGER_M :: KFLDSGTC
INTEGER_M :: KGPFIELDS
INTEGER_M :: KMLATLAG
INTEGER_M :: KSTROWL
INTEGER_M :: KWORK

!     DUMMY LOGICAL SCALARS
LOGICAL LDWRTC0




CHARACTER*9 CDCONF
REAL_B :: ZWORK(NDLSUR*NFFTW*NFFTCR)
REAL_B :: PGT1(NPROMA,KGPFIELDS,KBLOCKS)
REAL_B :: PGTTC(NPROMA,KFLDSGTC,KBLOCKS)

!*    Grid point arrays at time t and t+dt
REAL_B :: ZGTC(NPROMAG,KFLDSGTC)

INTEGER_M :: ITABLE1(2*NMESSP,NG3D1+NG2D1,NPRTRV)
INTEGER_M :: IVAR1(NPRTRV)
INTEGER_M :: IFFIELDS

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUFLEN, ICOLFLDS, IDIMTRIGS, IFLEN1, IG3FLDS,&
             &IGLN, ILATFLDS, ILENB, ILENBTC, IOFOUTC, &
             &ISTRIDE, JB, JJ, JI

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFIRST, LLIO, LLP


INTERFACE
#include "sc2wrf.h"
END INTERFACE

DATA LLFIRST /.TRUE./

!     ------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!              ---------------------------------

IFFIELDS=KFLDSGT1

IF (ALLOCATED(GT1F)) THEN
  IF (SIZE(GT1F) /= KFLDSGT1*NPROMAG) DEALLOCATE(GT1F)
ENDIF
IF(.NOT.ALLOCATED(GT1F)) ALLOCATE(GT1F(KFLDSGT1,NPROMAG))

IF(LMESSP) THEN

  IFLEN1=NG3D1+NG2D1
  IF (CDCONF(7:7) == 'P') THEN
    CALL SUFPTRDIR(IFLEN1,IVAR1,ITABLE1)
  ELSE
    CALL SUTRDIR(CDCONF(7:7),IVAR1,ITABLE1,IFLEN1)
  ENDIF

  IF( LOUTPUT.AND.LLFIRST )THEN
    LLFIRST=.FALSE.
    DO JB=1,NPRTRV
      WRITE(UNIT=NULOUT,FMT='('' FTDIRH: ITABLE1 FOR B-SET'',I4)')JB
      WRITE(UNIT=NULOUT,FMT='(20(1X,I4))')(ITABLE1(1,JJ,JB),JJ=1,IFLEN1)
      WRITE(UNIT=NULOUT,FMT='(20(1X,I4))')(ITABLE1(2,JJ,JB),JJ=1,IFLEN1)
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       7.    DIRECT FOURIER TRANSFORMS.
!              --------------------------

IF (KMLATLAG >= NDGSA .AND. KMLATLAG <= NSLBR) THEN
  IF (LMESSP.OR.NSLBCT(4,KMLATLAG)  ==  1) THEN

!  Transpose grid column data to longitudinal data for the FFT

    IF (LMESSP) THEN
      IF    ( CDCONF(7:7) == 'A'.OR.CDCONF(7:7) == 'T' )THEN
        IG3FLDS=NG3D1N
      ELSEIF( CDCONF(7:7) == 'B' )THEN
        IG3FLDS=NG3D1P
      ELSEIF( CDCONF(7:7) == 'C' )THEN
        IG3FLDS=NG3D1M
      ELSEIF( CDCONF(7:7) == 'P' )THEN
      ELSE
        CALL ABOR1(' FTDIRH : invalid CDCONF(7:7) config')
      ENDIF
      IF ( CDCONF(7:7) /= 'P' )THEN
        ILATFLDS=IG3FLDS*NFLEVL+NG2D1*NPSP
        ICOLFLDS=IG3FLDS*NFLEVG+NG2D1
      ELSE
        ILATFLDS=NGT1FP
        ICOLFLDS=NGT1FP
      ENDIF
      IF( KFLDSGT1 /= ICOLFLDS )THEN
        CALL ABOR1(' FTDIRH : KFLDSGT1 /= ICOLFLDS')
      ENDIF
      IBUFLEN=MAX(NPROMAG*ILATFLDS,NPROMA*ILATFLDS*NGPBLKS)

      CALL GSTATS(58,0)
      CALL TRGTOL(GT1F,PGT1,ILATFLDS,KGPFIELDS,IBUFLEN,IVAR1,ITABLE1,IFLEN1,&
      &   IFFIELDS)
      CALL GSTATS(58,1)

! Be careful : We have transposed, so now nflev=nflevl
      KFLDSGT1=ILATFLDS
      IF (LDWRTC0) THEN
        CALL ABOR1(' FTDIRH : not implemented for rad.coef.')
      ENDIF
    ELSE

      DO JJ=1,KFLDSGT1
        DO JI=1,NPROMAG
          GT1F(JJ,JI)=PGT1(JI,JJ,1)
        ENDDO
      ENDDO

      IF (LDWRTC0) THEN
        ZGTC(:,1:KFLDSGTC)=PGTTC(:,1:KFLDSGTC,1)
      ENDIF
    ENDIF
    CALL GSTATS(6,0)
    CALL FTDIR(KSTROWL,KENDROWL,GT1F,ZWORK,KWORK,KFLDSGT1,IFFIELDS)
    IF (LDWRTC0) THEN
      IDIMTRIGS=NDLON*NFFTCR
      IGLN=NDGSAL+NFRSTLOFF
      CALL FTTCDIR(KSTROWL,KENDROWL,NDGSAL,NDGENL,NPROMA &
       &,KFLDSGTC,KWORK,IDIMTRIGS,NMENTC(IGLN)&
       &,NLOENG(IGLN),NSTABUF(IGLN),NCIST(IGLN)&
       &,NFAX(1,IGLN),TRIGS(1,IGLN),ZGTC,ZWORK)
    ENDIF

!     ------------------------------------------------------------------

!*       8.    WRITE OUT FOURIER DATA
!              ----------------------


!*        8.1   ALLOCATE FOURIER COEFFICIENT BUFFER  (LMESSP=.T. CASE)
!*              IT IS DEALLOCATED IN LTDIRH

    IF (LMESSP) THEN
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

!*        8.2   WRITE OUT FOURIER DATA

    IF (CDCONF(8:8) == 'A' .OR. CDCONF(8:8) == 'T' .OR.&
     &CDCONF(8:8) == 'G' ) THEN
      ILENB = NBLIODFA
    ELSEIF (CDCONF(8:8) == 'B') THEN
      ILENB = NBLIODFB
    ELSEIF (CDCONF(8:8) == 'C') THEN
      ILENB = NBLIODFC
    ELSEIF (CDCONF(8:8) == 'P') THEN
      ILENB = NBLIODFP
    ENDIF
    CALL SC2WRF(LIOFOU1,CDCONF(7:7),KSTROWL,KENDROWL,NSTAGT0B &
     &,ILENB,KFLDSGT1,GT1F,GT0BUF,NLENGT0B,IFFIELDS)
   
    IF (LDWRTC0) THEN
!            -----------------------
!            IO scheme not yet coded
      LLIO=.FALSE.
      IOFOUTC=NIOFOU1
      ILENBTC=0
!            -----------------------
      ISTRIDE=NUBLDTTC
      CALL SC2WRFTC(LLIO,KSTROWL,KENDROWL,KFLDSFLTTC,ISTRIDE &
       &,NLENGTCB,ILENBTC &
       &,IOFOUTC,NSTAGTCB,ZGTC,GTCBUF)
    ENDIF
    CALL GSTATS(6,1)
  ENDIF
ENDIF

IF (ALLOCATED(GT1F).AND..NOT.LOMPDIST) DEALLOCATE(GT1F)

!     ------------------------------------------------------------------

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE FTDIRH
