      SUBROUTINE OCMRAOUT(LDTAKEN,KCOBTYP,KCCDTYP,PREPORT,KREPORT,
     &                    POCMREP,KOCMREP                         )

!**** SUBROUTINE OCMRAOUT - PROCESS OUTPUT OLD CMA RADIANCES

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        PROCESS OUTPUT OLD CMA RADIANCES

!**   INTERFACE
!     ---------

!        CALL OCMRAOUT(LDTAKEN,KCOBTYP,KCCDTYP,PREPORT,KREPORT,
!                      POCMREP,KOCMREP                         )
!     WHERE:
!            LDTAKEN = OLD CMA REPORT CREATED SWITCH
!            KCOBTYP = CMA OBS. TYPE
!            KCCDTYP = CMA CODE TYPE
!            PREPORT = CMA REPORT
!            KREPORT = CMA REPORT
!            POCMREP = OLD CMA REPORT
!            KOCMREP = OLD CMA REPORT

!        OCMRAOUT IS CALLED BY SUBROUTINE SCANCMA1

!     METHOD
!     ------

!        THE OLD CMA RADIANCES RECORD IS BUILT UP FROM THE INPUT NEW CMA 
!     NEW CMA RADIANCES ARRAY.


!     EXTERNALS
!     ---------


!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXCRL   ,NODEPT   ,NRESUPD
      USE YOMOCMA  , ONLY : NMXOCMRL
      USE YOMOCMAF , ONLY : NOHEACM  ,NOCMRLN  ,NOCMONM  ,NOCMBOX  ,
     &            NOCMOTP  ,NOCMITY  ,NOCMLAT  ,NOCMLON  ,NOCMDAT  ,
     &            NOCMETM  ,NOCMSID  ,NOCMALT  ,NOCMNLV  ,NOCMOEC  ,
     &            NOCMOFL  ,NOCMST1  ,NOCMTLA  ,NOCMTLO  ,NOCMBLN  ,
     &            NOCMVNM  ,NOCMPPP  ,NOCMPRL  ,NOCMPOB  ,NOCMVAR  ,
     &            NOCMOMF  ,NOCMOMA  ,NOCMOMI  ,NOCMOMN  ,NOCMOER  ,
     &            NOCMRER  ,NOCMFGE  ,NOCMPER  ,NOCMFLG  ,NOCMOMIN ,
     &            NOCMIOM0 ,NOCMIOMN ,NOCMIFC1 ,NOCMIFC2 ,NOCMIOMI
      USE YOMNUMC  , ONLY : NMDI     ,NMDIOCM  ,RADIANS  ,RDEGREE  ,
     &            RTT      ,R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,RTWAT    ,RTICE    ,RMDI     ,RMDIOCM  ,
     &            EPSMAC   ,RNLATLIM ,RSLATLIM ,RWLONLIM ,RELONLIM
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMOTP   ,
     &            NCMOCH   ,NCMDAT   ,NCMETM   ,NCMNLV   ,NCMSID   ,
     &            NCMSID2  ,NCMSID3  ,NCMSID4  ,NCMSID5  ,NCMSID6  ,
     &            NCMSID7  ,NCMSID8  ,NCMLAT   ,NCMLON   ,NCMALT   ,
     &            NCDTBP   ,NCDTOC
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMVNM   ,NCMPPP   ,NCMPRL   ,
     &            NCMVAR   ,NCMOMN   ,NCMFOE   ,NCMRER   ,NCMPER   ,
     &            NCMFGE   ,NCMIOM0  ,NCMIFC1  ,NCMIFC2  ,NCMIOMN  ,
     &            NCMIOMSN
      USE YOMGLP   , ONLY : LINCREM
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & POCMREP(NMXOCMRL)

     & ,PREPORT(NMXCRL  )

!-----------------------------------------------------------------------

      INTEGER
     & KOCMREP(NMXOCMRL)

     & ,KREPORT(NMXCRL  )

!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        0.             PRESET
!                       ------

      LLMESAGE = .FALSE.

!*
!-----------------------------------------------------------------------

!        1.             GENERAL OBSERVATION INFO.
!                       -------------------------


!*          1.1         GET OBS. PARAMETERS FROM "HEADER"

      ZLAT   = RMDIOCM
      ZLON   = RMDIOCM
      ZALT   = RMDIOCM
      IYEAR  = NMDIOCM
      IMONTH = NMDIOCM
      IDAY   = NMDIOCM
      IHOUR  = NMDIOCM
      IMIN   = NMDIOCM
      ISEC   = NMDIOCM
      CLSTID = '        '
      ISTID  = 0

      IF(PREPORT(NCMLAT).NE.RMDI)      THEN
        ZLAT   = PREPORT(NCMLAT) * RDEGREE
      ENDIF
      IF(PREPORT(NCMLON).NE.RMDI)      THEN
        ZLON   = PREPORT(NCMLON) * RDEGREE
      ENDIF

      IF(PREPORT(NCMALT).NE.RMDI)      THEN
        ZALT   = PREPORT(NCMALT)
      ENDIF

      IF(KREPORT(NCMDAT).NE.NMDI)      THEN
        IYEAR  =  KREPORT(NCMDAT) / 10000
        IYEAR  =  MOD(IYEAR,100)
        IMONTH =  (KREPORT(NCMDAT)/  100)  -
     &   (KREPORT(NCMDAT)/10000)*100
        IDAY   =  KREPORT(NCMDAT)         -
     &   (KREPORT(NCMDAT)/  100)*100
      ENDIF
      IF(KREPORT(NCMETM).NE.NMDI)      THEN
        ITIME  = KREPORT(NCMETM) / 100
        IHOUR  = ITIME / 100
        IMIN   = ITIME - (ITIME/100)*100
      ENDIF

      IF(KREPORT(NCMSID ).NE.NMDI.AND.
     &   KREPORT(NCMSID2).NE.NMDI.AND.
     &   KREPORT(NCMSID3).NE.NMDI.AND.
     &   KREPORT(NCMSID4).NE.NMDI.AND.
     &   KREPORT(NCMSID5).NE.NMDI.AND.
     &   KREPORT(NCMSID6).NE.NMDI.AND.
     &   KREPORT(NCMSID7).NE.NMDI.AND.
     &   KREPORT(NCMSID8).NE.NMDI     )           THEN
        CALL INT2CHAR(CLSTID,KREPORT(NCMSID ),1,8,8)
        READ(CLSTID(1:8),'(A8)') ISTID
      ENDIF

!*          1.1.1       CHECK IF POSITION PRESENT/WITHIN LIMITS

      IF(ZLAT  .EQ.RMDIOCM.OR.
     &   ZLON  .EQ.RMDIOCM    )                 THEN
        WRITE(NOUT,'(''0OCMRAOUT; LAT. OR LON. MISSING;'',
     &   '' HENCE REPORT NOT CREATED'')')
        LLMESAGE = .TRUE.
        GO TO 6
      ENDIF

      IF(ZLAT.GT.RNLATLIM.OR.
     &   ZLAT.LT.RSLATLIM    )               THEN
        WRITE(NOUT,'(''0OCMRAOUT; LAT. VALUE OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' N. LAT. LIM. :'',F10.2)') RNLATLIM
        WRITE(NOUT,'('' S. LAT. LIM. :'',F10.2)') RSLATLIM
        LLMESAGE = .TRUE.
        GO TO 6
      ENDIF

      IF(ZLON.LT.RWLONLIM.OR.
     &   ZLON.GT.RELONLIM    )               THEN
        WRITE(NOUT,'(''0OCMRAOUT; LON. VALUE OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' W. LON. LIM. :'',F10.2)') RWLONLIM
        WRITE(NOUT,'('' E. LON. LIM. :'',F10.2)') RELONLIM
        LLMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.1.2       CHECK IF DATE/TIME PRESENT AND WITHIN LIMITS

      IF(IYEAR .EQ.NMDIOCM.OR.
     &   IMONTH.EQ.NMDIOCM.OR.
     &   IDAY  .EQ.NMDIOCM.OR.
     &   IHOUR .EQ.NMDIOCM.OR.
     &   IMIN  .EQ.NMDIOCM    )                 THEN
        WRITE(NOUT,'(''0OCMRAOUT; DATE OR TIME MISSING;'',
     &   '' HENCE REPORT NOT CREATED'')')
        LLMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.1.3       SYNOPTIC DATE/TIME AND EXACT TIME

      IYYMMDD = IYEAR*100000000+IMONTH*1000000+IDAY*10000
      IHHMM   = IHOUR*100+IMIN

!*          1.1.6       GET PHASE OF AIRCRAFT FLIGHT

      IPHOAF = 0

!*          1.2         REPORT FLAGS (ON LAT/LON/DATE/TIME/ALT)

      IDTFLG = 0
      ITMFLG = 0
      ILTFLG = 0
      ILNFLG = 0
      IALFLG = 0
!*
!-----------------------------------------------------------------------

!        2.             CREATE OLD CMA HEADER
!                       ---------------------


!*          2.0         CHECK IF ENOUGH SPACE

      IF(NOHEACM.GT.NMXOCMRL)       THEN
        WRITE(NOUT,'(''0OCMRAOUT; OLD CMA REP. ARRAY TOO SMALL'')')
        WRITE(NOUT,'('' NOHEACM ='',I10)') NOHEACM
        WRITE(NOUT,'('' NMXOCMRL='',I10)') NMXOCMRL
        CALL ENDRUN
      ENDIF

!*          2.1         REPORT LEN.

      KOCMREP(NOCMRLN) = NOHEACM

!*          2.2         OBS. NO.

      KOCMREP(NOCMONM) = NMDIOCM

!*          2.3         BOX. NO.

      IBOX  = NMDIOCM
      CALL CALBOX(ZLAT,ZLON,IBOX)
      KOCMREP(NOCMBOX) = IBOX

!*          2.4         OBS. TYPE

      KOCMREP(NOCMOTP) = KREPORT(NCMOTP )

!*          2.5         CODE (INST.) TYPE

      ICDTYP = IBITS(KREPORT(NCMOCH),NCDTBP ,NCDTOC )
      KOCMREP(NOCMITY) = ICDTYP

!*          2.6         LAT.

      POCMREP(NOCMLAT) = ZLAT * RADIANS

!*          2.7         LON.

      POCMREP(NOCMLON) = ZLON * RADIANS

!*          2.8         DATE

      KOCMREP(NOCMDAT) = IYYMMDD + IHHMM

!*          2.9         EXACT TIME

      KOCMREP(NOCMETM) = IHHMM

!*          2.10        ST. ID.

      KOCMREP(NOCMSID) = ISTID

!*          2.11        ALTITUDE

      POCMREP(NOCMALT) = ZALT

!*          2.12        NO. OF ENTRIES

      KOCMREP(NOCMNLV) = KREPORT(NCMNLV )

!*          2.13        ?

      KOCMREP(NOCMOEC) = 0

!*          2.14        FLAGS

      KOCMREP(NOCMOFL) = 0

!*          2.15        STATUS

      KOCMREP(NOCMST1) = 0

!*          2.16        TRANS. LAT.

      POCMREP(NOCMTLA) = RMDIOCM

!*          2.17        TRANS. LON.

      POCMREP(NOCMTLO) = RMDIOCM
!*
!-----------------------------------------------------------------------

!        3.             OBSERVATION BODY (OTPUT TO TO OLD CMA)
!                       --------------------------------------

      IOCMOFF = NOHEACM - NOCMBLN
      ICMAPO  = KREPORT(NCMHLN) - KREPORT(NCMBLN)

!*          3.1         LOOP OVER CMA REPORT'S BODY

      ISTART = KREPORT(NCMHLN)
      IEND   = KREPORT(NCMRLN) - 1
      ISKIP  = MAX(1,KREPORT(NCMBLN))
      DO J = ISTART,IEND,ISKIP
        IOCMOFF = IOCMOFF + NOCMBLN
        ICMAPO  = ICMAPO  + KREPORT(NCMBLN)

!*          3.1.1       CHECK IF ENOUGH SPACE

        ILEN    = KOCMREP(NOCMRLN)+NOCMBLN
        IF(ILEN.GT.NMXOCMRL)       THEN
          WRITE(NOUT,'(''0OCMRAOUT; OLD CMA REP. ARRAY TOO SMALL'')')
          WRITE(NOUT,'('' ILEN    ='',I10)') ILEN
          WRITE(NOUT,'('' NMXOCMRL='',I10)') NMXOCMRL
          CALL ENDRUN
        ENDIF

!*          3.2         VARIABLE NO.

        KOCMREP(IOCMOFF+NOCMVNM) = KREPORT(ICMAPO+NCMVNM )

!*          3.3         PRESSURE

        POCMREP(IOCMOFF+NOCMPPP) = PREPORT(ICMAPO+NCMPPP )

!*          3.4         REF. LEVEL PRESSURE

        POCMREP(IOCMOFF+NOCMPRL) = PREPORT(ICMAPO+NCMPRL )

!*          3.5         ORIG. PRESSURE/FLAG

        KOCMREP(IOCMOFF+NOCMPOB) = NMDIOCM

!*          3.6         OBSERVED VALUE

        POCMREP(IOCMOFF+NOCMVAR) = PREPORT(ICMAPO+NCMVAR )

!*          3.7         OBSERVED MINUS FG

        POCMREP(IOCMOFF+NOCMOMF) = RMDIOCM

!*          3.8         OBSERVED MINUS AN

        POCMREP(IOCMOFF+NOCMOMA) = RMDIOCM

!*          3.9         OBSERVED MINUS IA

        POCMREP(IOCMOFF+NOCMOMI) = RMDIOCM

!*          3.10        OBSERVED MINUS FINAL

        IF(PREPORT(ICMAPO+NCMOMN).NE.RMDI)       THEN  
          POCMREP(IOCMOFF+NOCMOMN) = PREPORT(ICMAPO+NCMOMN)
        ELSE
          POCMREP(IOCMOFF+NOCMOMN) = RMDIOCM
        ENDIF

!*          3.11        OBS. ERROR
!                       (TO BE COMPATIBLE WITH OLD CMA THE FINAL
!                        OBSERVATION ERROR FROM THE NEW CMA SHOUD BE
!                        STORED HERE)

!     IF(PREPORT(ICMAPO+NCMOER).NE.RMDI)      THEN
!        POCMREP(IOCMOFF+NOCMOER) = PREPORT(ICMAPO+NCMOER)
!     ELSE
!        POCMREP(IOCMOFF+NOCMOER) = RMDIOCM
!     ENDIF
        IF(PREPORT(ICMAPO+NCMFOE).NE.RMDI)      THEN
          POCMREP(IOCMOFF+NOCMOER) = PREPORT(ICMAPO+NCMFOE)
        ELSE
          POCMREP(IOCMOFF+NOCMOER) = RMDIOCM
        ENDIF

!*          3.12        REPRESENTATIVNES ERROR

        POCMREP(IOCMOFF+NOCMRER) = RMDIOCM
        IF(PREPORT(ICMAPO+NCMRER).NE.RMDI)      THEN
          POCMREP(IOCMOFF+NOCMRER) = PREPORT(ICMAPO+NCMRER)
        ELSE
          POCMREP(IOCMOFF+NOCMRER) = RMDIOCM
        ENDIF

!*          3.13        FG ERROR

        POCMREP(IOCMOFF+NOCMFGE) = RMDIOCM
        IF(PREPORT(ICMAPO+NCMFGE).NE.RMDI)      THEN
          POCMREP(IOCMOFF+NOCMFGE) = PREPORT(ICMAPO+NCMFGE)
        ELSE
          POCMREP(IOCMOFF+NOCMFGE) = RMDIOCM
        ENDIF

!*          3.14        PERSISTENCE ERROR

        POCMREP(IOCMOFF+NOCMPER) = RMDIOCM
        IF(PREPORT(ICMAPO+NCMPER).NE.RMDI)      THEN
          POCMREP(IOCMOFF+NOCMPER) = PREPORT(ICMAPO+NCMPER)
        ELSE
          POCMREP(IOCMOFF+NOCMPER) = RMDIOCM
        ENDIF

!*          3.15        FLAGS

        KOCMREP(IOCMOFF+NOCMFLG) = 0

!*          3.16        INCREMENTAL RUN

        IF(LINCREM)       THEN
          ICMARPO = ICMAPO + NCMFBL
          DO JUADD = 1 , NRESUPD

!*          3.16.1      INITIAL DEP.

            IADD1 = IOCMOFF+NOCMIOM0(JUADD)
            IADD2 = ICMARPO+NCMIOM0 (JUADD)
            IF(PREPORT(IADD2).NE.RMDI)        THEN
              POCMREP(IADD1) = PREPORT(IADD2)
            ELSE
              POCMREP(IADD1) = RMDIOCM
            ENDIF

!*          3.16.2      HI RES DEP.

            IADD1 = IOCMOFF+NOCMIFC1(JUADD)
            IADD2 = ICMARPO+NCMIFC1 (JUADD)
            IF(PREPORT(IADD2).NE.RMDI)        THEN
              POCMREP(IADD1) = PREPORT(IADD2)
            ELSE
              POCMREP(IADD1) = RMDIOCM
            ENDIF

!*          3.16.3      LOW (INIT.) RES DEP.

            IADD1 = IOCMOFF+NOCMIFC2(JUADD)
            IADD2 = ICMARPO+NCMIFC2 (JUADD)
            IF(PREPORT(IADD2).NE.RMDI)        THEN
              POCMREP(IADD1) = PREPORT(IADD2)
            ELSE
              POCMREP(IADD1) = RMDIOCM
            ENDIF

!*          3.16.4      LOW (fin.) RES DEP.

            IADD1 = IOCMOFF+NOCMIOMN(JUADD)
            IADD2 = ICMARPO+NCMIOMN (JUADD)
            IF(PREPORT(IADD2).NE.RMDI)        THEN
              POCMREP(IADD1) = PREPORT(IADD2)
            ELSE
              POCMREP(IADD1) = RMDIOCM
            ENDIF

!*          3.16.5      ADDITIONAL DEPS.

            IF(NODEPT.GT.0)      THEN
              DO JDEP = 1 , NODEPT
                IADD1 = IOCMOFF+NOCMIOMI(JDEP,JUADD)
                IADD2 = ICMARPO+NCMIOMSN(JDEP,JUADD)
                IF(PREPORT(IADD2).NE.RMDI)        THEN
                  POCMREP(IADD1) = PREPORT(IADD2)
                ELSE
                  POCMREP(IADD1) = RMDIOCM
                ENDIF
              ENDDO
            ENDIF

!*          3.16.6      CLOSE UPDATE LOOP

          ENDDO

!*          3.17        STANDARD

        ELSE

!*          3.17.1      ADDITIONAL DEPS.

          IF(NODEPT.GT.0)      THEN
            DO JDEP = 1 , NODEPT
              IADD1 = IOCMOFF+NOCMOMIN(JDEP     )
              IADD2 = ICMARPO+NCMIOMSN(JDEP,   1)
              IF(PREPORT(IADD2).NE.RMDI)        THEN
                POCMREP(IADD1) = PREPORT(IADD2)
              ELSE
                POCMREP(IADD1) = RMDIOCM
              ENDIF
            ENDDO
          ENDIF
        ENDIF

!*          3.18        UPDATE REP. LEN

        KOCMREP(NOCMRLN) = KOCMREP(NOCMRLN) + NOCMBLN

!*          3.19        CLOSE THE LOOP

      ENDDO
!*
!-----------------------------------------------------------------------

!        5.             FINISH OFF OLD CMA REPORT CREATION
!                       ----------------------------------

      LDTAKEN = .TRUE.
!*
!-----------------------------------------------------------------------

!        6.             IF OUTPUT MESSAGE; PRINT LAT/LON
!                       --------------------------------

 6    CONTINUE
!*
!-----------------------------------------------------------------------

!        7.             RETURN
!                       ------

      RETURN
      END SUBROUTINE OCMRAOUT
