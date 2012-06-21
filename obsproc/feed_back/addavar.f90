      SUBROUTINE ADDAVAR(CDTYPE,PCMAREP,KCMAREP,LDPSPRE,
     &                   KTDLSTO,KTDLSTOL,KTDLENO,KTDEXP,KTDEXL,
     &                   PVALO,KVALOL,KVLENO,
     &                   KPOS,KPOSLN,KPPOS,
     &                   KAVAR,
     &                   PCENTRE,PAPLIC)

!**** SUBROUTINE ADDAVAR - ADD ANALYSIS VARIABLE SECTION TO BUFR
!                          FEEDBACK REPORT FOR SINGLE LEVEL REPORTS

!        D. VASILJEVIC    ECMWF     02/02/93

!     PURPOSE
!     -------

!        ADD ANALYSIS VARIABLE SECTION TO BUFR FEEDBACK REPORT FOR
!     SINGLE LEVEL REPORTS (SYNOP, AIREP, SATOB, DRIBU AND PAOB)

!**   INTERFACE
!     ---------

!        CALL ADDAVAR(CDTYPE,PCMAREP,KCMAREP,LDPSPRE,
!                     KTDLSTO,KTDLSTOL,KTDLENO,KTDEXP,KTDEXL,
!                     PVALO,KVALOL,KVLENO,
!                     KPOS,KPOSLN,KPPOS,
!                     KAVAR,
!                     PCENTRE,PAPLIC)
!     WHERE: 
!            CDTYPE  = OBS. TYPE (SYNOP, AIREP ...)
!            PCMAREP = CMA REPORT
!            KCMAREP = CMA REPORT
!            LDPSPRE = Ps ANALYSIS VARIABLE
!            KTDLSTOL= LEN. OF KTDLSTO
!            KTDLENO = CURRENT POSITION IN KTDLSTO
!            PVALO   = BUFR VALUES
!            KVALOL  = LEN. OF PVALO
!            KVLENO  = CURRENT POSITION IN PVALO
!            KPOS    = ARRAY OF VAR. POSITIONS
!            KPOSLN  = KPOS LEN.
!            KPPOS   = PRESSURE POSITION (P VERTICAL COORDINATE)
!            KAVAR   = NO. OF ANALYSED VARIABLES
!            PCENTRE = ORIGINATING CENTRE
!            PAPLIC  = APPLICATION

!        ADDAVAR IS CALLED BY SUBROUTINES SYNOPOUT, ETC.

!     METHOD
!     ------


!     EXTERNALS
!     ---------

!        ENDRUN - TERMINATE RUN

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXCRL
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMVCO   ,NCMPPP   ,NCMVAR
      USE YOMNUMC  , ONLY : NMDX     ,RG       ,RMDB     ,RMDI
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNMCOD , ONLY : NHEIGVC
      USE YOMIOD   , ONLY : NOUT
      USE YOMCMHDR , ONLY : NCMOCH   ,NCDTBP   ,NCDTOC
      USE YOMCOCTP , ONLY : NSTB87

#include "implic.h"
      CHARACTER*(*)
     & CDTYPE

!-----------------------------------------------------------------------

      REAL
     & PVALO   (KVALOL  )

     & ,PCMAREP (NMXCRL  )

!-----------------------------------------------------------------------

      INTEGER
     & KTDLSTO (KTDLSTOL)  ,  KTDEXP(KTDEXL) 

     & ,KPOS    (KPOSLN  )

     & ,KCMAREP (NMXCRL  )

     & ,KCCDTYP
!*
!-----------------------------------------------------------------------

!        1.             ADD ANAL. VARIABLES
!                       -------------------

      LLSETZ = .FALSE.

!*          1.0         GET CMA CODE TYPE

      KCCDTYP = IBITS(KCMAREP(NCMOCH),NCDTBP ,NCDTOC )

!*          1.1         ADD BUFR DESCRIPTORS


!*          1.1.0       INCREASE NO. OF ANALYSIS VARS BY ONE (DUE TO P)

      IAVAR = KAVAR + 1

!*          1.1.1       FIRST THREE ENTRIES ARE THE SAME FOR ALL TYPES

      KTDLSTO(KTDLENO+1)=235000
      KTDLSTO(KTDLENO+2)=001031
      KTDLSTO(KTDLENO+3)=001032

!*          1.1.2       4TH ENTRY FOR AIREP, SYNOP AND DRIBU

      IF(CDTYPE.EQ.'AIREP'.OR.
     &   CDTYPE.EQ.'SYNOP' .OR.
     &   CDTYPE.EQ.'DRIBU'     )       THEN
        KTDLSTO(KTDLENO+4)=007004

!*          1.1.3       4TH ENTRY FOR SATOB

      ELSEIF(CDTYPE.EQ.'SATOB')      THEN
        KTDLSTO(KTDLENO+4)=008003

!*          1.1.4       4TH ENTRY FOR PAOB

      ELSEIF(CDTYPE.EQ.'PAOB')       THEN
        KTDLSTO(KTDLENO+4)=010051
      ENDIF

!*          1.1.6       5,6,7,8 AND (9) ENTRY FOR SYNOP AND BUOY

      IF(CDTYPE.EQ.'SYNOP'.OR.
     &   CDTYPE.EQ.'DRIBU'    )      THEN
        KTDLSTO(KTDLENO+5)=011192
        KTDLSTO(KTDLENO+6)=011193
        KTDLSTO(KTDLENO+7)=010195
        KTDLSTO(KTDLENO+8)=012004
        IF(CDTYPE.EQ.'SYNOP')          THEN
          KTDLSTO(KTDLENO+9)=013192
        ENDIF
        KTDLENO=KTDLENO+IAVAR+3

!*          1.1.7       5,6,7 AND 8 ENTRY FOR AIREP

      ELSEIF(CDTYPE.EQ.'AIREP')          THEN
        KTDLSTO(KTDLENO+5)=011003
        KTDLSTO(KTDLENO+6)=011004
        KTDLSTO(KTDLENO+7)=010195
        KTDLSTO(KTDLENO+8)=012001
        KTDLENO=KTDLENO+IAVAR+3

!*          1.1.8       5,6 AND 7 ENTRY FOR SATOB

      ELSEIF(CDTYPE.EQ.'SATOB')      THEN
        KTDLSTO(KTDLENO+5)=010004
        KTDLSTO(KTDLENO+6)=011003
        KTDLSTO(KTDLENO+7)=011004
        KTDLENO=KTDLENO+IAVAR+4

!*          1.1.9       5TH ENTRY FOR PAOB

      ELSEIF(CDTYPE.EQ.'PAOB')      THEN
        KTDLSTO(KTDLENO+5)=010195
        KTDLENO=KTDLENO+IAVAR+3
      ENDIF

!*          1.2         CANCEL BACKWARD DATA REFERENCE, GENERATING
!                       CENTRE AND APPLICATION

      PVALO(KVLENO+1)=RMDB
      PVALO(KVLENO+2)=PCENTRE
      PVALO(KVLENO+3)=PAPLIC

!*          1.3         IF SATOB:
!                       GET VERTICAL SOUNDING SIGNIFICANCE FROM INPUT
!                       BUFR
!                       SET TO VALUE (2) FOR NSTB87 

      IVSS=0
      IF(CDTYPE.EQ.'SATOB')         THEN
        DO J=1,KTDEXL
          IF(KTDEXP(J).EQ.008003)      THEN
            IVSS=J
            GOTO 1302
          ENDIF
        ENDDO

        IF(KCCDTYP .NE. NSTB87)      THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE ADDAVAR'')')
          WRITE(NOUT,'('' VERTICAL SOUNDING SIGNIFICANCE'',
     &               '' NOT FOUND BUT EXPECTED'',
     &               '' FOR CMA CODE TYPE'',I10)') KCCDTYP
          WRITE(NOUT,'('' KTDEXP'')')
          WRITE(NOUT,'(1X,5(I10,1X))') (KTDEXP(J),J=1,KTDEXL)
          WRITE(NOUT,'('' VALUES'')')
          WRITE(NOUT,'(1X,5(F15.5,1X))') (PVALO(J),J=1,KVLENO)
          CALL ENDRUN
        ELSE
          PVALO(KVLENO+4)=2
          GOTO 1303
        ENDIF

 1302   CONTINUE
        IF(KCCDTYP .EQ. NSTB87)      THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE ADDAVAR'')')
          WRITE(NOUT,'('' VERTICAL SOUNDING SIGNIFICANCE'',
     &               '' FOUND BUT NOT EXPECTED'',
     &               '' FOR CMA CODE TYPE'',I10)') KCCDTYP
          WRITE(NOUT,'('' KTDEXP'')')
          WRITE(NOUT,'(1X,5(I10,1X))') (KTDEXP(J),J=1,KTDEXL)
          WRITE(NOUT,'('' VALUES'')')
          WRITE(NOUT,'(1X,5(F15.5,1X))') (PVALO(J),J=1,KVLENO)
          CALL ENDRUN
        ENDIF

        PVALO(KVLENO+4)=PVALO(IVSS)

 1303    CONTINUE
      ENDIF

!*          1.4         PRESSURE, U, V, HEIGHT, TEMPERATURE, RH

      IOFFSET    = 4
      IF(CDTYPE.EQ.'SATOB')        THEN
        IOFFSET = 5
      ENDIF

!*          1.4.1       PRESSURE
!                       IF P IS A VARIABLE THEN IT MAY BE PRESENT IN THE
!                       VARIABLE WORD, ALSO ADD Z VARIABLE AT THIS STAGE

      IF(LDPSPRE)             THEN
        IF(KPPOS.NE.0)          THEN
          PVALO(KVLENO+IOFFSET  ) = PCMAREP(KPPOS+NCMVAR)
          ZHEIG                   = PCMAREP(KPPOS+NCMPPP)
          IF(ZHEIG.NE.RMDI)      THEN
            ZHEIG = ZHEIG / RG
          ENDIF
          PVALO(KVLENO+IOFFSET+3) = ZHEIG
        ELSE
          PVALO(KVLENO+IOFFSET  ) = RMDB
          PVALO(KVLENO+IOFFSET+3) = RMDB
        ENDIF
      ELSE
        IF(KPPOS.NE.0)           THEN
          ZPRESAU = PCMAREP(KPPOS+NCMPPP)
          IF(ZPRESAU.EQ.RMDI)             THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE ADDAVAR'')')
            WRITE(NOUT,'('' PRESSURE (VERTICAL REFERENCE NOT'',
     &       '' AVAILABLE'')')
            CALL ENDRUN
          ENDIF
!!!!!! FUDGE IT FOR HEIGHT AS VERTICAL COORDINATE (FOR NOW)
          IF(KCMAREP(KPPOS+NCMVCO).EQ.NHEIGVC)   THEN
            ZHEAUX = PCMAREP(KPPOS+NCMPPP)
            CALL Z2PICAO(ZHEAUX,ZPRESAU)  
            ZPRESAU = ZPRESAU * 100.  
            PVALO(KVLENO+IOFFSET+3) = ZHEAUX
            KPOS(3) = NMDX
            LLSETZ = .TRUE.
          ENDIF
          PVALO(KVLENO+IOFFSET  ) = ZPRESAU
        ELSE
          PVALO(KVLENO+IOFFSET  ) = RMDB
        ENDIF
      ENDIF

!*          1.4.2       U (JVAR=1),
!                       V (     2),
!                       Z (     3),
!                       T (     4),
!                       RH(     5)

      DO JVAR=1,KAVAR
        IF(KPOS(JVAR).NE.0) THEN
          IF(JVAR.EQ.3.AND.LLSETZ)     GO TO 1421
          ZVALO = PCMAREP(KPOS(JVAR)+NCMVAR)
          IF(KCMAREP(KPOS(JVAR)+NCMVNM).EQ.NVNUMB(  3)) THEN
            IF(ZVALO.NE.RMDI)                                    THEN
              ZVALO = ZVALO / RG
            ENDIF
          ENDIF
          PVALO(KVLENO+IOFFSET+JVAR) = ZVALO
        ELSE
          PVALO(KVLENO+IOFFSET+JVAR) = RMDB
        ENDIF
 1421   continue
      ENDDO


!*          1.4.3       UPDATE LEVEL NO.

      KVLENO=KVLENO+KAVAR+IOFFSET
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE ADDAVAR

