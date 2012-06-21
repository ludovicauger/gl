      SUBROUTINE OCMSBIN(KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &                   POCMREP,KOCMREP,
     &                   LDMESAGE,LDTAKEN,
     &                   PREPORT,KREPORT,KREPLEN,KREPSQN,
     &                   PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &                   PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &                                                     KBODYETL )

!**** SUBROUTINE OCMSBIN - PROCESS INPUT OLD CMA SATOBS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        PROCESS INPUT OLD CMA SATOBS

!**   INTERFACE
!     ---------

!        CALL OCMSBIN(KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
!                     POCMREP,KOCMREP,
!                     LDMESAGE,LDTAKEN,
!                     PREPORT,KREPORT,KREPLEN,KREPSQN,
!                     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
!                     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
!                                                       KBODYETL )
!     WHERE:
!            KCOBTYP = CMA OBS. TYPE
!            KCCDTYP = CMA CODE TYPE
!            KCOTSQNO= CMA OBS. TYPE SQ. NO.
!            KCCDSQNO= CMA CODE TYPE SQ. NO.
!            POCMREP = OLD CMA REPORT
!            KOCMREP = OLD CMA REPORT
!            LDMESAGE= OUTPUT MESSAGE SWITCH  
!            LDTAKEN = OLD CMA OBS. TAKEN (CMA REPORT CREATED) SWITCH  
!            PREPORT = CMA REPORT
!            KREPORT = CMA REPORT
!            KREPLEN = CMA REPORT LENGTH
!            KREPSQN = CMA REPORT SEQUENCE NO.
!            PHEADER = CMA REPORT HEADER
!            KHEADER = CMA REPORT HEADER
!            KHEADERL= CMA HEADER LENGTH
!            KHEADFL = CMA HEADER FIXED PART LENGTH
!            KHEADOL = CMA HEADER OPTIONAL PART LENGTH
!            PBODYE  = CMA REPORT BODY ENTRY
!            KBODYE  = CMA REPORT BODY ENTRY
!            KBODYEL = CMA BODY ENTRY LENGTH
!            KBODYEFL= CMA BODY ENTRY FIXED PART LENGTH
!            KBODYERL= CMA BODY ENTRY RUN DEPAENDENT PART LENGTH
!            KBODYETL= CMA BODY ENTRY TYPE DEPAENDENT PART LENGTH

!        OCMSBIN IS CALLED BY SUBROUTINE SCANOCMA

!     METHOD
!     ------

!        THE CMA SATOB RECORD IS BUILT UP FROM THE INPUT OLD CMA 
!     SATOB ARRAY.


!     EXTERNALS
!     ---------

!        CHAR2INT - STORE CHARACTER INTO INTEGER
!        GETHEAD  - GET CMA OBS. HEADER OPENED-UP
!        OBSCHAR  - CREATE CMA OBS. CHARACTERISTICS WORD
!        OBINSSP  - CREATE CMA OBS. INSTRUMENT SPEC. WORD
!        OBSDTTM  - FORM CMA OBS. SYNOPTIC DATE/TIME AND EXACT TIME
!        OBSFLG   - FORM CMA OBS. (REPORT) FLAG WORD
!        FILFHDR  - FILL FIXED PART OF THE CMA HEADER
!        SATOBOHD - OPTIONAL PART OF THE HEADER
!        ADDHEAD  - ADD CMA REPORT HEADER TO THE REPORT
!        SATOBBE  - CREATE A CMA SATOB REPORT BODY ENTRY

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXBEL   ,NMXHEL   ,NMXCRL   ,NODEPT   ,
     &            NRESUPD
      USE YOMOCMA  , ONLY : NMXOCMRL
      USE YOMOCMAF , ONLY : NOHEACM  ,NOCMRLN  ,NOCMLAT  ,NOCMLON  ,
     &            NOCMDAT  ,NOCMETM  ,NOCMSID  ,NOCMALT  ,NOCMBLN  ,
     &            NOCMVNM  ,NOCMPPP  ,NOCMPRL  ,NOCMVAR  ,NOCMOMN  ,
     &            NOCMOER  ,NOCMRER  ,NOCMPER  ,NOCMOMIN ,NOCMIOM0 ,
     &            NOCMIOMN ,NOCMIFC1 ,NOCMIFC2 ,NOCMIOMI
      USE YOMNUMC  , ONLY : NMDI     ,NMDIOCM  ,RADIANS  ,RDEGREE  ,
     &            RTT      ,R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,RTWAT    ,RTICE    ,RMDI     ,RMDIOCM  ,
     &            EPSMAC   ,RNLATLIM ,RSLATLIM ,RWLONLIM ,RELONLIM ,
     &            RTIMDIFL
      USE YOMNMCOD , ONLY : NPRESVC
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMRLN   ,NCMIRLN  ,NCMHLN   ,
     &            NCMIHLN  ,NCMHFLN  ,NCMFHILN ,NCMFHCLN ,NCMOHILN ,
     &            NCMBLN   ,NCMBILN  ,NCMBFL   ,NCMBFIL  ,NCMBRL   ,
     &            NCMBRIL  ,NCMBTL   ,NCMBTIL  ,NCMONM   ,NCMOTP   ,
     &            NCMOCH   ,NCMDAT   ,NCMETM   ,NCMNLV   ,NCMRFL   ,
     &            NCMRST   ,NCMREV1  ,NCMBOX   ,NCMSID   ,NCMSID2  ,
     &            NCMSID3  ,NCMSID4  ,NCMSID5  ,NCMSID6  ,NCMSID7  ,
     &            NCMSID8  ,NCMLAT   ,NCMLON   ,NCMALT   ,NCMMOR   ,
     &            NCMTLA   ,NCMTLO   ,NCMREV2
      USE YOMCMBDY , ONLY : NCMOMN   ,NCMIOM0  ,NCMIFC1  ,NCMIFC2  ,
     &            NCMIOMN  ,NCMIOMSN
      USE YOMGLP   , ONLY : L3DVAR   ,L3DFGAT  ,LINCREM  ,LCANARI
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & POCMREP(NMXOCMRL   )

     & ,PREPORT(NMXCRL     ) , PHEADER(NMXHEL     ) , PBODYE(NMXBEL)

!-----------------------------------------------------------------------

      INTEGER
     & KOCMREP(NMXOCMRL   )

     & ,KREPORT(NMXCRL     ) , KHEADER(NMXHEL     ) , KBODYE(NMXBEL)

     & ,ISTIDST(          8)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        0.             PRESET
!                       ------


!*
!-----------------------------------------------------------------------

!        1.             GENERAL OBSERVATION INFO.
!                       -------------------------


!*          1.1         GET OBS. PARAMETERS FROM "HEADER"

      ZLAT   = RMDI
      ZLON   = RMDI
      ZALT   = RMDI
      IYEAR  = NMDI
      IMONTH = NMDI
      IDAY   = NMDI
      IHOUR  = NMDI
      IMIN   = NMDI
      ISEC   = NMDI
      CLSTID = '        '
      ISTID  = 0

      IF(POCMREP(NOCMLAT).NE.RMDIOCM)      THEN
        ZLAT   = POCMREP(NOCMLAT) * RDEGREE
      ENDIF
      IF(POCMREP(NOCMLON).NE.RMDIOCM)      THEN
        ZLON   = POCMREP(NOCMLON) * RDEGREE
      ENDIF

      IF(POCMREP(NOCMALT).NE.RMDIOCM)      THEN
        ZALT   = POCMREP(NOCMALT)
      ENDIF

      IF(KOCMREP(NOCMDAT).NE.NMDIOCM)      THEN
        IYEAR  =  KOCMREP(NOCMDAT) / 100000000
        IMONTH =  (KOCMREP(NOCMDAT)/1000000)  -
     &   (KOCMREP(NOCMDAT)/100000000)*100
        IDAY   =  (KOCMREP(NOCMDAT)/10000)    -
     &   (KOCMREP(NOCMDAT)/  1000000)*100
      ENDIF
      ITIME     = NMDIOCM
      ISYNTIM   = KOCMREP(NOCMDAT) -
     &            (KOCMREP(NOCMDAT)/10000)*10000
      IF(KOCMREP(NOCMETM).NE.NMDIOCM)      THEN
        ITIME  = KOCMREP(NOCMETM)
      ELSE
        ITIME  = ISYNTIM
      ENDIF
      IHOUR  = ITIME / 100
      IMIN   = ITIME - (ITIME/100)*100
      ISEC   = 0

      IF(KOCMREP(NOCMSID).NE.NMDIOCM)      THEN
        ISTID  = KOCMREP(NOCMSID)
        WRITE(CLSTID,'(A8)') ISTID
        READ (CLSTID,'(I8)') ISTID
      ENDIF

!*          1.1.1       CHECK IF POSITION PRESENT/WITHIN LIMITS

      IF(ZLAT  .EQ.RMDI.OR.
     &   ZLON  .EQ.RMDI    )                 THEN
        WRITE(NOUT,'(''0OCMSBIN; LAT. OR LON. MISSING;'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

      IF(ZLAT.GT.RNLATLIM.OR.
     &   ZLAT.LT.RSLATLIM    )               THEN
        WRITE(NOUT,'(''0OCMSBIN; LAT. VALUE OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' N. LAT. LIM. :'',F10.2)') RNLATLIM
        WRITE(NOUT,'('' S. LAT. LIM. :'',F10.2)') RSLATLIM
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

      IF(ZLON.LT.RWLONLIM.OR.
     &   ZLON.GT.RELONLIM    )               THEN
        WRITE(NOUT,'(''0OCMSBIN; LON. VALUE OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' W. LON. LIM. :'',F10.2)') RWLONLIM
        WRITE(NOUT,'('' E. LON. LIM. :'',F10.2)') RELONLIM
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.1.2       CHECK IF DATE/TIME PRESENT AND WITHIN LIMITS

      IF(IYEAR .EQ.NMDI.OR.
     &   IMONTH.EQ.NMDI.OR.
     &   IDAY  .EQ.NMDI.OR.
     &   IHOUR .EQ.NMDI.OR.
     &   IMIN  .EQ.NMDI    )                 THEN
        WRITE(NOUT,'(''0OCMSBIN; DATE OR TIME MISSING;'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.1.3       SYNOPTIC DATE/TIME AND EXACT TIME

      IOBDATE = 0
      IOBTIME = 0
      CALL OBSDTTM(IYEAR,IMONTH,IDAY,IHOUR,IMIN,ISEC,
     &             IOBDATE,IOBTIME)

!*          1.1.4       TIME DIFFERENCE; IF 3D VAR CHECK IF TIME
!                       DIFFERENCE WITHIN DATA TIME WINDOW
!                       (USE SYNOPTIC TIME FOR NOW)

      IPASSTM = 1
 1141 CONTINUE
      ITMO100 = IOBTIME / 100
      ZTIMDIF = 0.
      CALL TIMDIF(IOBDATE,ITMO100,ZTIMDIF)

      IF(LCANARI.OR.L3DVAR.OR.L3DFGAT)  THEN
        IF(ABS(ZTIMDIF).GT.RTIMDIFL)      THEN
          IF(IPASSTM.EQ.1)                  THEN
            ZTIMDIF1 = 0.
            CALL TIMDIF(IOBDATE,ISYNTIM,ZTIMDIF1)
            IF(ABS(ZTIMDIF1).GT.RTIMDIFL)     THEN
              WRITE(NOUT,'(''0OCMSBIN; TIME OUT OF RANGE;'',
     &         '' HENCE REPORT NOT CREATED'')')
              WRITE(NOUT,'('' TIME DIFF.  : '',F10.2)') ZTIMDIF
              LDMESAGE = .TRUE.
              GO TO 6
            ELSE
              IPASSTM= IPASSTM + 1
              IRET   = 0
              ICNDAY = IYMD2CD(IOBDATE,IRET)
              IF(IRET.NE.0)     THEN
                WRITE(NOUT,'(''0OCMSBIN; ERROR: '',I10,
     &                       '' IN IYMD2CD'')') IRET
                CALL ENDRUN
              ENDIF
              ICNDAY = ICNDAY - 1
              IRET   = 0
              IOBDATE= ICD2YMD(ICNDAY,IRET)
              IF(IRET.NE.0)     THEN
                WRITE(NOUT,'(''0OCMSBIN; ERROR: '',I10,
     &                       '' IN ICD2YMD'')') IRET
                CALL ENDRUN
              ENDIF
              GO TO 1141
            ENDIF
          ELSE
            WRITE(NOUT,'(''0OCMSBIN; TIME OUT OF RANGE;'',
     &       '' EVEN AFTER CHANGING DATE;'',
     &       '' HENCE REPORT NOT CREATED'')')
            WRITE(NOUT,'('' TIME DIFF.  : '',F10.2)') ZTIMDIF
            LDMESAGE = .TRUE.
            GO TO 6
          ENDIF
        ENDIF
      ENDIF

!*          1.1.5       CONVERT STATION ID.

      CALL CHAR2INT(CLSTID,ISTIDST,1,8,8)

!*          1.1.6       GET PHASE OF AIRCRAFT FLIGHT

      IPHOAF = 0

!*          1.1.7       SET:
!                       1. CLOUD MOTION COMP. METHOD
!                       2. INS. DATA USED IN PROC.
!                       3. DATA PROC. TECHNIQUE USED

      ZCLMCM = RMDI
      ZIDUIP = RMDI
      ZDPTU  = RMDI

!*          1.2         REPORT FLAGS (ON LAT/LON/DATE/TIME/ALT)

      IDTFLG = 0
      ITMFLG = 0
      ILTFLG = 0
      ILNFLG = 0
      IALFLG = 0
!*
!-----------------------------------------------------------------------

!        2.             OBSERVATION VARIABLES AND THEIR FLAGS
!                       -------------------------------------

!*
!-----------------------------------------------------------------------

!        3.             CMA OBSERVATION HEADER
!                       ----------------------


!*          3.0         STATISTICS

      KREPSQN = KREPSQN + 1

!*          3.1         GET THE REPORT'S HEADER WITH DEFAULT VALUES

      CALL GETHEAD(KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &             KHEADER,PHEADER,KHEADFL ,KHEADOL ,KHEADERL)

!*          3.2         DEFINE FIXED HEADER PART PARAMETERS
!                       (AS FAR AS POSSIBLE)


!*          3.2.1       SET OBSERVATION CHARACTERISTICS
!                       (OBSERVATION CODE TYPE)

      IOBCHAR = 0
      CALL OBSCHAR('CODE TYP',
     &             KCOBTYP,KCCDTYP,ZLAT,ZLON,
     &             IOBCHAR,KCCDTYP)

!*          3.2.2       SET OBSERVATION CHARACTERISTICS
!                       (INSTRUMENT TYPE)


!*          3.2.2.1     SET INSTRUMENT SPECIFICATION AND FIND OUT
!                       INSTRUMENT TYPE

      INSSPEC = 0
      INSTYP  = 0
      ISCHAN  = NMDI
      ISINS   = NMDI
      ISDPT   = NMDI
      IBOBTYP = NMDI
      IBCDTYP = NMDI
      IBOTSQNO= NMDI
      IBCDSQNO= NMDI
      CALL OBINSSP(ZLAT,ZLON,
     &             KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &             IBOBTYP,IBCDTYP,IBOTSQNO,IBCDSQNO,
     &             ISTID,IPHOAF,ISCHAN,ISINS,ISDPT,
     &             INSSPEC,INSTYP)

!*          3.2.2.2     SET INSTRUMENT TYPE IN OBSERVATION
!                       CHARACTERISTICS 

      CALL OBSCHAR('INST TYP',
     &             KCOBTYP,KCCDTYP,ZLAT,ZLON,
     &             IOBCHAR,INSTYP)

!*          3.2.3       SET REPORT'S (RDB) FLAGS

      IOBSFL = 0
      CALL OBSFLG(ILTFLG,ILNFLG,IDTFLG,ITMFLG,IALFLG,
     &            IOBSFL                             )

!*          3.2.4       LAT/LON CONVERTION TO RADIANCE

      ZLATCM = ZLAT * RADIANS
      ZLONCM = ZLON * RADIANS

!*          3.3         FILL UP FIXED HEADER PART WITH AVAILABLE
!                       INFORMATIONS

      CALL FILFHDR(KHEADER          ,PHEADER          ,KHEADERL        ,
     &             KHEADER(NCMRLN  ),KHEADER(NCMIRLN ),
     &             KHEADER(NCMHLN  ),KHEADER(NCMIHLN ),
     &             KHEADER(NCMHFLN ),KHEADER(NCMFHILN),
     &             KHEADER(NCMFHCLN),KHEADER(NCMOHILN),
     &             KHEADER(NCMBLN  ),KHEADER(NCMBILN ),
     &             KHEADER(NCMBFL  ),KHEADER(NCMBFIL ),
     &             KHEADER(NCMBRL  ),KHEADER(NCMBRIL ),
     &             KHEADER(NCMBTL  ),KHEADER(NCMBTIL ),
     &             KREPSQN          ,KCOBTYP          ,IOBCHAR         ,
     &             ZLATCM           ,ZLONCM           ,ZALT            ,
     &             IOBDATE          ,IOBTIME          ,
     &             ISTIDST(       1),ISTIDST(       2),ISTIDST(      3),
     &             ISTIDST(       4),ISTIDST(       5),ISTIDST(      6),
     &             ISTIDST(       7),ISTIDST(       8),
     &             KHEADER(NCMNLV  ),
     &             IOBSFL           ,KHEADER(NCMRST  ),KHEADER(NCMREV1),
     &             PHEADER(NCMMOR  ),
     &             KHEADER(NCMBOX  ),
     &             PHEADER(NCMTLA  ),PHEADER(NCMTLO  )                 )

!*          3.4         DEFINE OPTIONAL PART HEADER PARAMETERS
!                       (AS FAR AS POSSIBLE)


!*          3.4.1       IN CASE OF SATOB ONLY OPTIONAL INFO.
!                       IS INSTRUMENT SPECIFICATION (ALREADY FOUND)


!*          3.5         FILL UP OPTIONAL HEADER PART

      IEV2WR = NCMFHL + NCMREV2(KCCDSQNO,KCOBSQNO)
      CALL SATOBOHD(KCOBTYP ,KCCDTYP         ,KCOBSQNO,KCCDSQNO,
     &              KHEADER ,PHEADER         ,KHEADERL,
     &              INSSPEC ,KHEADER(IEV2WR ),
     &              ZCLMCM  ,ZIDUIP          ,ZDPTU             )

!*          3.6         STORE HEADER INTO THE REPORT'S ARRAY

      IREPLEN = KHEADERL
      CALL ADDHEAD(PREPORT,KREPORT,IREPLEN,PHEADER,KHEADER,KHEADERL)
!*
!-----------------------------------------------------------------------

!        4.             OBSERVATION BODY (OTPUT TO CMA)
!                       -------------------------------

      INOBDYE = 0
      ZWEIGHT = 1.
      ZPREFL  = RMDI

!*          4.0         LOOP OVER BODY ENTRIES

      DO JBD = NOHEACM,KOCMREP(NOCMRLN)-1,NOCMBLN

!*          4.1         EXTRACT NECESSARY PARAMETERS FOR OLD CMA BODY


!*          4.1.1       VARIBALE NO.

        IVNM   = KOCMREP(JBD+NOCMVNM)

!*          4.1.2       PRESSURE

        ZPRES  = POCMREP(JBD+NOCMPPP)
        IF(ZPRES.EQ.RMDIOCM)     THEN
          ZPRES  = RMDI
        ENDIF

!*          4.1.3       REF. LEVEL PRESSURE

        ZPRESRL= POCMREP(JBD+NOCMPRL)
        IF(ZPRESRL.EQ.RMDIOCM)     THEN
          ZPRESRL  = RMDI
        ENDIF

!*          4.1.4       OBSERVED VALUE

        ZVAR   = POCMREP(JBD+NOCMVAR)
        IF(ZVAR .EQ.RMDIOCM)     THEN
          ZVAR   = RMDI
        ENDIF

!*          4.1.5       OBS. ERROR

        ZOERR  = POCMREP(JBD+NOCMOER)
        IF(ZOERR.EQ.RMDIOCM)     THEN
          ZOERR  = RMDI
        ENDIF

!*          4.1.6       RREPRESENTATIVNES ERROR

        ZRERR  = POCMREP(JBD+NOCMRER)
        IF(ZRERR.EQ.RMDIOCM)     THEN
          ZRERR  = RMDI
        ENDIF

!*          4.1.7       PERSISTENCE ERROR

        ZPERR  = POCMREP(JBD+NOCMPER)
        IF(ZPERR.EQ.RMDIOCM)     THEN
          ZPERR  = RMDI
        ENDIF

!*          4.1.8       CORRECT OBSERVATION ERROR

        IF(ZPERR.NE.RMDI)      THEN
          IF(ZOERR.NE.RMDI)      THEN
            ZOERR = SQRT(ZOERR**2-ZPERR**2)
          ENDIF
        ENDIF

!*          4.1.9       FINAL DEPARTURE

        ZFDEP  = POCMREP(JBD+NOCMOMN)
        IF(ZFDEP.EQ.RMDIOCM)     THEN
          ZFDEP  = RMDI
        ENDIF

!*          4.2         CREATE NECESSARY PARAMETERS FOR NEW CMA BODY


!*          4.2.1       VERTICAL COORDINATE

        IVERCO = NPRESVC

!*          4.2.2       PRESSURE FLAG

        IPFLG  = 0

!*          4.2.3       VARIABLE FLAG

        IVFLG  = 0

!*          4.2.4       DATUM EVENTS (PART 2)

        IDATEV2 = 0

!*          4.2.5       FINAL OBSERVATION ERROR

        ZFERR  = RMDI
        CALL FINOERR(ZPERR,ZOERR,ZFERR)

!*          4.3         CREATE BODY ENTRY

        CALL SATOBBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,IVERCO  ,ZPRES   ,ZPRESRL ,ZVAR    ,
     &   ZOERR   ,ZPERR   ,ZFERR   ,IPFLG   ,IVFLG   ,
     &   IDATEV2                                      )

!*          4.3.1       ADD ADDITIONAL INFO. WHICH ARE KNOWN


!*          4.3.1.0     UNDO ADDED BODY ENTRY

        INOBDYE = INOBDYE - 1
        IREPLEN = IREPLEN - KBODYEL

!*          4.3.1.1     FINAL DEPARTURE

        PBODYE (NCMOMN) = ZFDEP

!*          4.3.1.2     UPDATE/ADDITIONAL DEPARTERS

        IF(LINCREM)       THEN
          DO JUADD = 1 , NRESUPD

            IADD1 = JBD      + NOCMIOM0(JUADD)
            IADD2 = KBODYEFL + NCMIOM0 (JUADD)
            IF(POCMREP(IADD1).NE.RMDIOCM)        THEN
              PBODYE (IADD2) = POCMREP(IADD1)
            ENDIF

            IADD1 = JBD      + NOCMIFC1(JUADD)
            IADD2 = KBODYEFL + NCMIFC1 (JUADD)
            IF(POCMREP(IADD1).NE.RMDIOCM)        THEN
              PBODYE (IADD2) = POCMREP(IADD1)
            ENDIF

            IADD1 = JBD      + NOCMIFC2(JUADD)
            IADD2 = KBODYEFL + NCMIFC2 (JUADD)
            IF(POCMREP(IADD1).NE.RMDIOCM)        THEN
              PBODYE (IADD2) = POCMREP(IADD1)
            ENDIF

            IADD1 = JBD      + NOCMIOMN(JUADD)
            IADD2 = KBODYEFL + NCMIOMN (JUADD)
            IF(POCMREP(IADD1).NE.RMDIOCM)        THEN
              PBODYE (IADD2) = POCMREP(IADD1)
            ENDIF

            IF(NODEPT.GT.0)      THEN
              DO JDEP = 1 , NODEPT
                IADD1 = JBD      + NOCMIOMI(JDEP,JUADD)
                IADD2 = KBODYEFL + NCMIOMSN(JDEP,JUADD)
                IF(POCMREP(IADD1).NE.RMDIOCM)        THEN
                  PBODYE (IADD2) = POCMREP(IADD1)
                ENDIF
              ENDDO
            ENDIF
          ENDDO

!*          4.3.1.3     ADDITIONAL DEPARTERS

        ELSE
          IF(NODEPT.GT.0)      THEN
            DO JDEP = 1 , NODEPT
              IADD1 = JBD      + NOCMOMIN(JDEP     )
              IADD2 = KBODYEFL + NCMIOMSN(JDEP,   1)
              IF(POCMREP(IADD1).NE.RMDIOCM)        THEN
                PBODYE (IADD2) = POCMREP(IADD1)
              ENDIF
            ENDDO
          ENDIF
        ENDIF

!*          4.3.1.4     ADD BODY ENTRY TO THE REPORTS ARRAY AND
!                       ACCOUNT FOR A NEW BODY ENTRY

        CALL ADDBODY(PREPORT,KREPORT,IREPLEN,PBODYE,KBODYE,KBODYEL)
        CALL BODYST (INOBDYE,IREPLEN,KBODYEL)

!*          4.4         CLOSE THE BODY LOOP

      ENDDO
!*
!-----------------------------------------------------------------------

!        5.             FINISH OFF CMA REPORT CREATION
!                       -------------------------------


!*          5.1         UPDATE A FEW HEADER PARAMETERS (FIXED PART)


!*          5.1.1       LEN. OF REPRT'S INTEGER PART

      IREPILE = KHEADER(NCMIRLN ) + INOBDYE*KHEADER(NCMBILN)

!*          5.1.2       REDO HEADER (FIXED PART)

      CALL FILFHDR(KHEADER          ,PHEADER          ,KHEADERL        ,
     &             IREPLEN          ,IREPILE          ,
     &             KHEADER(NCMHLN  ),KHEADER(NCMIHLN ),
     &             KHEADER(NCMHFLN ),KHEADER(NCMFHILN),
     &             KHEADER(NCMFHCLN),KHEADER(NCMOHILN),
     &             KHEADER(NCMBLN  ),KHEADER(NCMBILN ),
     &             KHEADER(NCMBFL  ),KHEADER(NCMBFIL ),
     &             KHEADER(NCMBRL  ),KHEADER(NCMBRIL ),
     &             KHEADER(NCMBTL  ),KHEADER(NCMBTIL ),
     &             KHEADER(NCMONM  ),KHEADER(NCMOTP  ),KHEADER(NCMOCH ),
     &             PHEADER(NCMLAT  ),PHEADER(NCMLON  ),PHEADER(NCMALT ),
     &             KHEADER(NCMDAT  ),KHEADER(NCMETM  ),
     &             KHEADER(NCMSID  ),KHEADER(NCMSID2 ),KHEADER(NCMSID3),
     &             KHEADER(NCMSID4 ),KHEADER(NCMSID5 ),KHEADER(NCMSID6),
     &             KHEADER(NCMSID7 ),KHEADER(NCMSID8 ),
     &             INOBDYE          ,
     &             KHEADER(NCMRFL  ),KHEADER(NCMRST  ),KHEADER(NCMREV1),
     &             PHEADER(NCMMOR  ),
     &             KHEADER(NCMBOX  ),
     &             PHEADER(NCMTLA  ),PHEADER(NCMTLO  )                 )

!*          5.2         RE-STORE HEADER INTO THE REPORT'S ARRAY

      CALL ADDHEAD(PREPORT,KREPORT,IREPLEN,PHEADER,KHEADER,KHEADERL)

!*          5.3         OUTPUT CMA REPORT LENGTH

      KREPLEN = IREPLEN

!*          5.4         CMA REPORT CREATED SWITCH

      LDTAKEN = .TRUE.
!*
!-----------------------------------------------------------------------

!        6.             IF OUTPUT MESSAGE; PRINT LAT/LON
!                       --------------------------------

 6    CONTINUE
      IF(LDMESAGE)           THEN
        WRITE(NOUT,'('' LAT.     :'',F10.2)') ZLAT
        WRITE(NOUT,'('' LON.     :'',F10.2)') ZLON
      ENDIF
!*
!-----------------------------------------------------------------------

!        7.             RETURN
!                       ------

      RETURN
      END SUBROUTINE OCMSBIN
