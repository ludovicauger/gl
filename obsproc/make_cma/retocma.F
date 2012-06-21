      SUBROUTINE RETOCMA(KREPORT,PREPORT)

!**** SUBROUTINE RETOCMA - OLD CMA REPORT RETRIEVAL

!        D. VASILJEVIC    ECMWF    17/10/1984

!     PURPOSE
!     -------

!        RETRIEVAL OF OLD CMA REPORT

!**   INTERFACE
!     ---------

!        CALL RETOCMA(KREPORT,PREPORT,KCMALEN,KCMREPR)
!     WHERE:
!           KREPORT= REPORT
!           PREPORT= REPORT
!           KCMALEN= REPORT LEN
!           KCMREPR= ACC. ARRAY

!        RETOCMA IS CALLED BY SUBROUTINES

!     METHOD
!     ------

!        RETRIEVAL OF OLD CMA REPORT.

!     EXTERNALS
!     ---------


!-----------------------------------------------------------------------


      USE YOMOCMA  , ONLY : NMXOCMRL
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC

#include "implic.h"
      REAL
     & PREPORT(NMXOCMRL)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT(NMXOCMRL)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        1.        OLD CMA
!                  -------

#ifdef CRAY

!*          1.1    CHECK REQUEST ON OBS./CODE TYPE

      IAX=KREPORT(NOCMITY) / 1000
      ICDTYP=KREPORT(NOCMITY) - IAX*1000

!     IF(KOBNMB.EQ.KREPORT(NOCMONM))                    GO TO 120
      IF(NOCTRQ.EQ.   999)                              GO TO 111
      IF(NOCTRQ.EQ.KREPORT(NOCMOTP))                    GO TO 111
      IF(NOCTRQ.NE.ICDTYP)                              GO TO 2

!*          1.1.1  CHECK REQUEST ON AREA

 111  CONTINUE
      ZLAT    =    PREPORT(NOCMLAT) * RDEGREE
      ZLON    =    PREPORT(NOCMLON) * RDEGREE
      IF(ZLAT  .LT.RDISLAT)                             GO TO 2
      IF(ZLAT  .GT.RDINLAT)                             GO TO 2
      IF(RDIWLON.LT.RDIELON)         THEN
        IF (ZLON  .LT.RDIWLON. OR.ZLON  .GT.RDIELON)   GO TO 2 
      ELSE
        IF (ZLON  .LT.RDIWLON.AND.ZLON  .GT.RDIELON)   GO TO 2
      ENDIF

!*          1.2    POSITIVE CHECK

 120  CONTINUE

!*          1.2.1  CMA HEADER

      WRITE(NOUT,'(''0*************************OLD CMA REPORT*********''
     &             ''*************'')')
!     IAX1=KREPORT(NOCMITY)/1000
!     IAX2=IAX1/1000
!     INSTCD=IAX1 - IAX2*1000
!     IAX3=IAX2/ 100
!     IRETYP=IAX2 - IAX3* 100
!     IAX4=IAX3/ 100
!     IAREA =IAX3 - IAX4* 100
!     IAX5=IAX4/ 100
!     ICELL =IAX4 - IAX5* 100
      INSTCD = ( KREPORT(NOCMITY)/   1000) - 
     &         ((KREPORT(NOCMITY)/1000000)*1000)
      IRETYP = ( KREPORT(NOCMITY)/  1000000) -
     &         ((KREPORT(NOCMITY)/100000000)*100)
      IAREA  = ( KREPORT(NOCMITY)/  100000000) -
     &         ((KREPORT(NOCMITY)/10000000000)*100)
      ICELL  = ( KREPORT(NOCMITY)/10000000000)
      WRITE(NOUT,'(''0'',9(I10,1X))') (KREPORT(JP),JP=1,NOCMOTP)
     &,                              ICDTYP,INSTCD,IRETYP,IAREA,ICELL
      WRITE(NOUT,'('' '',4(F10.2,1X),2(I10,1X),2X,A8,1X,F10.2,1X,I10)')
     &            (PREPORT(JP)*RDEGREE,JP=NOCMLAT,NOCMLON),
     &            (PREPORT(JP)        ,JP=NOCMTLA,NOCMTLO),
     &            (KREPORT(JP)        ,JP=NOCMDAT,NOCMETM),
     &            (KREPORT(JP)        ,JP=NOCMSID,NOCMSID),
     &            (PREPORT(JP)        ,JP=NOCMALT,NOCMALT),
     &            (KREPORT(JP)        ,JP=NOCMNLV,NOCMNLV)
      WRITE(NOUT,'('' '',I10,1X,2(O22,1X))')
     &            (KREPORT(JP)        ,JP=NOCMOEC,NOCMOEC),
     &            (KREPORT(JP)        ,JP=NOCMOFL,NOCMST1)

!*          1.2.2  UNPACK CMA BODY

      IEND  =KREPORT(NOCMRLN)
      ICMAPO=NOHEACM
      DO J=NOHEACM+1,IEND,NOCMBLN
        ZMUL = 1.
        IF(KREPORT(ICMAPO+NOCMVNM).EQ.NVNUMB(63))  ZMUL = 100000.
        IF(KREPORT(ICMAPO+NOCMVNM).EQ.NVNUMB( 5))  ZMUL =    100.
        WRITE(NOUT,'(''0'')')
        ZVAR = PREPORT(ICMAPO+NOCMVAR)
        IF(ZVAR.NE.RMDIOCM) ZVAR = ZVAR * ZMUL
        WRITE(NOUT,'('' '',I10,1X,2(F10.2,1X),O22,1X,F10.2)')
     &   KREPORT(ICMAPO+NOCMVNM)
     &   ,        PREPORT(ICMAPO+NOCMPPP)
     &   ,        PREPORT(ICMAPO+NOCMPRL)
     &   ,        KREPORT(ICMAPO+NOCMPOB)
     &   ,        ZVAR

        ZOMF = PREPORT(ICMAPO+NOCMOMF)
        ZOMA = PREPORT(ICMAPO+NOCMOMA)
        ZOMI = PREPORT(ICMAPO+NOCMOMI)
        ZOMN = PREPORT(ICMAPO+NOCMOMN)
        IF(ZOMF.NE.RMDIOCM) ZOMF = ZOMF * ZMUL
        IF(ZOMA.NE.RMDIOCM) ZOMA = ZOMA * ZMUL
        IF(ZOMI.NE.RMDIOCM) ZOMI = ZOMI * ZMUL
        IF(ZOMN.NE.RMDIOCM) ZOMN = ZOMN * ZMUL
        WRITE(NOUT,'('' '',4(F10.2,1X))')
     &   ZOMF
     &   ,        ZOMA
     &   ,        ZOMI
     &   ,        ZOMN

        ZOER = PREPORT(ICMAPO+NOCMOER)
        ZRER = PREPORT(ICMAPO+NOCMRER)
        ZFGE = PREPORT(ICMAPO+NOCMFGE)
        ZPER = PREPORT(ICMAPO+NOCMPER)
        IFLG = KREPORT(ICMAPO+NOCMFLG)
        IF(ZOER.NE.RMDIOCM)   ZOER = ZOER * ZMUL
        IF(ZRER.NE.RMDIOCM)   ZRER = ZRER * ZMUL
        IF(ZFGE.NE.RMDIOCM)   ZFGE = ZFGE * ZMUL
        IF(ZPER.NE.RMDIOCM)   ZPER = ZPER * ZMUL
        WRITE(NOUT,'('' '',4(F10.2,1X),O22)')
     &   ZOER
     &   ,        ZRER
     &   ,        ZFGE
     &   ,        ZPER
     &   ,        IFLG

        IF(LINCREM)   THEN
          DO JUADD = 1 , NRESUPD  
            ZIOM0 = PREPORT(ICMAPO+NOCMIOM0(JUADD))
            ZIFC1 = PREPORT(ICMAPO+NOCMIFC1(JUADD))
            ZIFC2 = PREPORT(ICMAPO+NOCMIFC2(JUADD))
            ZIOMN = PREPORT(ICMAPO+NOCMIOMN(JUADD))
            IF(ZIOM0.NE.RMDIOCM)  ZIOM0 = ZIOM0 * ZMUL
            IF(ZIFC1.NE.RMDIOCM)  ZIFC1 = ZIFC1 * ZMUL
            IF(ZIFC2.NE.RMDIOCM)  ZIFC2 = ZIFC2 * ZMUL
            IF(ZIOMN.NE.RMDIOCM)  ZIOMN = ZIOMN * ZMUL
            WRITE(NOUT,'('' '','' UPDATE: '',I5)') JUADD
            WRITE(NOUT,'('' '',4(F10.2,1X))')
     &       ZIOM0,
     &       ZIFC1,
     &       ZIFC2,
     &       ZIOMN
            IF(NODEPT.GT.0)      THEN
              DO JDEP1 = 1 , NODEPT , 7
                WRITE(NOUT,'('' '')')
                DO JDEP2 = JDEP1 , JDEP1 + 7-1
                  IF(JDEP2.LE.NODEPT)    THEN
                    ZDEP = PREPORT(ICMAPO+NOCMIOMI(JDEP2,JUADD))
                    IF(ZDEP.NE.RMDIOCM)  ZDEP = ZDEP * ZMUL
                    WRITE(NOUT,'(''+'',F10.2,1X)') ZDEP
                  ENDIF
                ENDDO
              ENDDO
            ENDIF
          ENDDO
        ELSE
          IF(NODEPT.GT.0)      THEN
            DO JDEP1 = 1 , NODEPT , 7
              WRITE(NOUT,'('' '')')
              DO JDEP2 = JDEP1 , JDEP1 + 7-1
                IF(JDEP2.LE.NODEPT)    THEN
                  ZDEP = PREPORT(ICMAPO+NOCMOMIN(JDEP2       ))
                  IF(ZDEP.NE.RMDIOCM)  ZDEP = ZDEP * ZMUL
                  WRITE(NOUT,'(''+'',F10.2,1X)') ZDEP
                ENDIF
              ENDDO
            ENDDO
          ENDIF
        ENDIF

        ICMAPO=ICMAPO+NOCMBLN
      ENDDO
#endif
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

 2    CONTINUE
      RETURN
      END SUBROUTINE RETOCMA
