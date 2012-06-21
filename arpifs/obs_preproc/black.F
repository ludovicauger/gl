      SUBROUTINE BLACK(KSET)

!**** SUBROUTINE BLACK - INTERFACE TO PERFORM BLACKLISTING

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        INTERFACE TO PERFORM BLACKLISTING

!**   INTERFACE
!     ---------

!     ***CALL BLACK(KSET)
!     WHERE KOBS = NUMBER OF THE OBSERVATION SET

!        BLACK IS CALLED BY SUBROUTINE DECIS

!*    METHOD
!     ------

!        IFS PROVIDES AN INTERFACE TO THE BLACKLIST. THE EXPRESSIONS
!     OF THE BLACKLIST FILE ARE EVALUATED OUTSIDE IFS.  DECISIONS BASED
!     ON BLACKLIST ARE FEEDBACK TO THE CMA.

!*    EXTERNALS
!     ---------

!        GEREVE   - GET REPORT EVENTS
!        BLACKBOX - IFS INTERFACE TO BLACKLIST
!        CHRSTA   - CHANGE REPORT STATUS
!        FEBLRE   - FEEDBACK BLACKLIST INFORMATION OF THE REPORT
!        GEDEVE   - GET DATUM EVENTS
!        CHDSTA   - CHANGE DATUM  STATUS
!        FEBLDA   - FEEDBACK BLACKLIST INFORMATION OF THE DATUM

!**   MODIFICATIONS
!     -------------
!     96/10/15  H. Jarvinen: Introduce tovs into data selection
!     97/02/15  H. Jarvinen: Introduce satob data proecessing technique
!     97/06/16  S. Saarinen: Runtime M.D.I. testing under a flag
!     97/12/19  M. Rohn    : Introduce 3 QI's for SATOB AMV 
!     ------------------------------------------------------------------


      USE YOMMVO   , ONLY : GOSP     ,GOSTS    ,GSSP     ,GSSTS    ,
     &            GSCPS    ,GSCTS
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMRLN   ,NCMHLN   ,NCMBLN   ,
     &            NCMOTP   ,NCMOCH   ,NCMDAT   ,NCMETM   ,NCMNLV   ,
     &            NCMSID   ,NCMLAT   ,NCMLON   ,NCMALT   ,NCMMOR   ,
     &            NCDTBP   ,NCDTOC   ,NINSTBP  ,NINSTOC  ,NCMSBCMM ,
     &            NCMDPT   ,NCMSBQI1 ,NCMSBQI2 ,NCMSBQI3 ,NCMSLC
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMVNM   ,NCMVCO   ,NCMESQN  ,
     &            NCMPPP   ,NCMPRL   ,NCMVAR   ,NCMOMF   ,NCMFOE   ,
     &            NCMFGE   ,NCMRBLN  ,NCMSYPC
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RG
      USE YOMSTA   , ONLY : STPRE
      USE YOMOBSET , ONLY : MLNSET   ,MABNOB
      USE YOMCOCTP , ONLY : NSYNOP   ,NSATOB   ,NSTB87   ,NTEMP    ,
     &            NPILOT   ,NSATEM   ,NSCATT
      USE YOMANCS  , ONLY : NMDI     ,RMDI     ,RDEGREES
      USE YOMALIM  , ONLY : NFLLIM
      USE YOMCTOBS , ONLY : ECLSMA
      USE YOMTHLIM , ONLY : NSCIND1  ,NSCIND2
      USE YOMBLINIT, ONLY : NBHEAD   ,NBBODY   ,NBDATA   ,NFEEDBACK

      IMPLICIT LOGICAL(L)


      CHARACTER*8 CLSTID
      REAL ZDATA(NBDATA)
      INTEGER IFEEDBACK(0:NFEEDBACK-1)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.0   INFORM

      IF(KSET.EQ.1)
     &WRITE(NULOUT,'('' *** BLACKLISTING '')')

!*          1.1   HEADER AND BODY INDICATORS

      IHEADER = 1
      IBODY   = 2

!*          1.2   ENABLE/DISABLE DEBUG PRINTING

      IPRINT_HEAD = 0
      IPRINT_BODY = 0

!*          1.3   ENABLE/DISABLE RUNTIME DYNAMIC MISSING DATA IND. TESTS

      I_NMDI_HEAD = 0
      I_NMDI_BODY = 0
!*
!     ------------------------------------------------------------------

!        2.       LOOP OVER ALL THE REPORTS IN THE SET
!                 ------------------------------------

      REPORT_LOOP: DO JOBS = 1,MLNSET(KSET)

!*          2.1   INITIALIZE INPUT DATA

        DO JDATA = 1, NBDATA
          ZDATA(JDATA) = RMDI
        ENDDO

!*          2.2   FIND OUT OBSERVATION POINTER

        IABNOB = MABNOB(JOBS,KSET)
        ICURPO = MOBPNT(IABNOB)
        IRLN   = INTREA(ROBSAR(ICURPO+NCMRLN))
!*
!     ------------------------------------------------------------------

!        3.       FILL THE INPUT VECTOR WITH HEADER & MODEL INFORMATION
!                 -----------------------------------------------------

!           3.1   OBSERVATION TYPE

        IOBTYP = INTREA(ROBSAR(ICURPO+NCMOTP))
        ZDATA( 1) = IOBTYP

!           3.2   STATION ID

        CALL RTOC(ROBSAR(ICURPO+NCMSID),CLSTID,8)
        READ(CLSTID,'(A8)') ZDATA( 2)

!           3.3   CODE TYPE

        ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
        ICDTYP = IBITS(ICMOCH,NCDTBP,NCDTOC)
        ZDATA( 3) = ICDTYP

!           3.4   INSTRUMENT TYPE


        INSTYP = IBITS(ICMOCH, NINSTBP, NINSTOC)
        ZDATA( 4) = INSTYP

!           3.5   OBSERVATION DATE

        IODATE = INTREA(ROBSAR(ICURPO+NCMDAT))
        ZDATA( 5) = IODATE

!           3.6   OBSERVATION TIME


        IOTIME = INTREA(ROBSAR(ICURPO+NCMETM))
        ZDATA( 6) = IOTIME

!           3.7   LATITUDE (IN DEGREES)

        ZLATIT = ROBSAR(ICURPO+NCMLAT)*RDEGREES
        ZDATA( 7) = ZLATIT

!           3.8   LONGITUDE (IN DEGREES)

        ZLONGI = ROBSAR(ICURPO+NCMLON)*RDEGREES
        ZDATA( 8) = ZLONGI

!           3.9   STATION ALTITUDE

        ZSTALT = ROBSAR(ICURPO+NCMALT)
        ZDATA( 9) = ZSTALT
!*
!             3.9.1   CHECK FOR SYNOP/TEMP/PILOT REPORTS

        IF(ZSTALT.EQ.RMDI) THEN
          IF(IOBTYP.EQ.NSYNOP .OR.
     &       IOBTYP.EQ.NTEMP  .OR.
     &       IOBTYP.EQ.NPILOT     ) THEN
            CYCLE REPORT_LOOP
          ENDIF
        ENDIF

!           3.10  SCANNING POSITION (FOR TOVS REPORTS)
!                 (1,2,.. = LIMB; 9,10 = NADIR; ..17,18 = LIMB)

        IF(IOBTYP.EQ.NSATEM) THEN
          ISLC = INTREA(ROBSAR(ICURPO+NCMFHL+NCMSLC))
CGM The following code is wrong (Tony McNally investigating)
          I1   = NSCIND1(MOD(ISLC,1000)/10)
          I2   = NSCIND2(MOD(ISLC,10))
          ISCA = (I1-1)*3 + I2
        ELSE
          ISCA = NMDI
        ENDIF
        ZDATA(10) = ISCA

!           3.11  RETRIEVAL TYPE (FOR SATOB/TOVS REPORTS)

        IF(IOBTYP.EQ.NSATOB) THEN
          IRETRT = INTREA(ROBSAR(ICURPO+NCMFHL+NCMSBCMM))
        ELSEIF(IOBTYP.EQ.NSATEM) THEN
          IRETRT = INTREA(ROBSAR(ICURPO+NCMFHL+NCMDPT))
        ELSE
          IRETRT = NMDI
        ENDIF
        ZDATA(11) = IRETRT

        IF(IOBTYP.EQ.NSATOB .AND.
     &     ICDTYP.EQ.NSTB87       ) THEN

!           3.12  SATOB AMV QUALITY INDICATOR 1

          IQI1 = INTREA(ROBSAR(ICURPO+NCMFHL+NCMSBQI1))

!           3.13  SATOB AMV QUALITY INDICATOR 2

          IQI2 = INTREA(ROBSAR(ICURPO+NCMFHL+NCMSBQI2))

!           3.14  SATOB AMV QUALITY INDICATOR 3

          IQI3 = INTREA(ROBSAR(ICURPO+NCMFHL+NCMSBQI3))

        ELSE
          IQI1 = NMDI
          IQI2 = NMDI
          IQI3 = NMDI
        ENDIF

        ZDATA(12) = IQI1
        ZDATA(13) = IQI2
        ZDATA(14) = IQI3

!           3.15  MODEL OROGRAPHY

        ZMODOR = ROBSAR(ICURPO+NCMMOR)
        ZDATA(15) = ZMODOR

!           3.16  LAND/SEA MASK (INTEGER)

        ILSMSK = NINT(ECLSMA(IABNOB))
        ZDATA(16) = ILSMSK

!           3.17  LAND/SEA MASK (REAL)

        ZDATA(17) = ECLSMA(IABNOB)

!           3.18  MODEL SURFACE PRESSURE (IN HECTOPASCALS)

        IF(IOBTYP.EQ.NSATEM) THEN
          ZMODPS = 0.01D0*EXP(GSSP(MAPOMM(IABNOB)))
        ELSEIF(IOBTYP.EQ.NSCATT) THEN
          ZMODPS = 0.01D0*EXP(GSCPS(MAPOMM(IABNOB)))
        ELSE
          ZMODPS = 0.01D0*EXP(GOSP(MAPOMM(IABNOB)))
        ENDIF
        ZDATA(18) = ZMODPS

!           3.19  MODEL SURFACE TEMPERATURE

        IF(IOBTYP.EQ.NSATEM) THEN
          ZMODTS = GSSTS(MAPOMM(IABNOB))
        ELSEIF(IOBTYP.EQ.NSCATT) THEN
          ZMODTS = GSCTS(MAPOMM(IABNOB))
        ELSE
          ZMODTS = GOSTS(MAPOMM(IABNOB))
        ENDIF
        ZDATA(19) = ZMODTS

!           3.20  MODEL 2 METRE TEMPERATURE

        ZDATA(20) = RMDI

!           3.21  MODEL TOP LEVEL PRESSURE (IN HECTOPASCALS)

        ZDATA(21) = 0.01D0*STPRE(1)

!*          3.22  PERFORM BLACKLISTING FOR OBSERVATION HEADER

        CALL BLACKBOX(NULOUT,IHEADER,IPRINT_HEAD
     &               ,I_NMDI_HEAD
     &               ,ICMBLI,ZCMCCC,IFEEDBACK,NFEEDBACK
     &               ,ZDATA,NBHEAD)

!           3.23  FEEDBACK THE BLACKLIST INFORMATION TO THE REPORT HEADER

        IF(ICMBLI.NE.0) THEN

!              3.23.1  CHANGE REPORT STATUS

          CALL CHRSTA(ROBSAR(ICURPO+1),IRLN,'BLACKLST')

!              3.23.2  FEEDBACK BLACKLIST EVENTS (REPORT)

!-HJ      CALL FEBLRE(ICURPO,IHEADER,ICMBLI,IFEEDBACK,NFEEDBACK)
          CYCLE REPORT_LOOP
        ENDIF
!*
!     ------------------------------------------------------------------

!        4.       LOOP OVER ALL VARIABLES IN THE REPORT
!                 -------------------------------------

!*          4.1   INITIALIZE LOOP PARAMETERS

        INLV = INTREA(ROBSAR(ICURPO+NCMNLV))
        IPOS = ICURPO + INTREA(ROBSAR(ICURPO+NCMHLN))
        IBLN = INTREA(ROBSAR(ICURPO+NCMBLN))

!*          4.2   START LOOP

        DATUM_LOOP: DO JNLV = 1, INLV
          ILEV = IPOS+(JNLV-1)*IBLN
          ISQN = INTREA(ROBSAR(ILEV+NCMESQN))
!*
!     ------------------------------------------------------------------

!        5.       FILL THE INPUT VECTOR WITH BODY ENTRY INFORMATION
!                 -------------------------------------------------

!           5.1   VARIABLE NAME

          ICMVNM = INTREA(ROBSAR(ILEV+NCMVNM))
          ZDATA(NBHEAD+ 1) = ICMVNM

!           5.2   TYPE OF VERTICAL COORDINATE

          ICMVCO = INTREA(ROBSAR(ILEV+NCMVCO))
          ZDATA(NBHEAD+ 2) = ICMVCO

!           5.3   PRESSURE (IN HECTOPASCALS/METRES)

          ZCMPPP = ROBSAR(ILEV+NCMPPP)
          IF(ICMVCO.EQ.1) ZCMPPP = 0.01D0*ZCMPPP
          IF(ICMVCO.EQ.2) THEN
            IF(ZCMPPP.NE.0) ZCMPPP = ZCMPPP/RG
          ENDIF
          ZDATA(NBHEAD+ 3) = ZCMPPP

!           5.4   REFERENCE LEVEL PRESSURE (IN HECTOPASCALS/METRES)

          ZCMPRL = ROBSAR(ILEV+NCMPRL)
          IF(ICMVCO.EQ.1) ZCMPRL = 0.01D0*ZCMPRL
          IF(ICMVCO.EQ.2) THEN
            IF(ZCMPRL.NE.0) ZCMPRL = ZCMPRL/RG
          ENDIF
          ZDATA(NBHEAD+ 4) = ZCMPRL

!           5.5   SYNOP PRESSURE CODE

          IF(IOBTYP.EQ.NSYNOP) THEN
            ISYPCD = INTREA(ROBSAR(ILEV+NCMFBL+NCMRBLN+NCMSYPC))
          ELSE
            ISYPCD = NMDI
          ENDIF
          ZDATA(NBHEAD+ 5) = ISYPCD

!           5.6   OBSERVED VALUE

          ZCMVAR = ROBSAR(ILEV+NCMVAR)
          ZDATA(NBHEAD+ 6) = ZCMVAR

!           5.7   FIRST GUESS DEPARTURE

          ZCMOMF = ROBSAR(ILEV+NCMOMF)
          ZDATA(NBHEAD+ 7) = ZCMOMF

!           5.8   FINAL OBSERVATION ERROR

          ZCMFOE = ROBSAR(ILEV+NCMFOE)
          ZDATA(NBHEAD+ 8) = ZCMFOE

!           5.9   FIRST GUESS ERROR

          ZCMFGE = ROBSAR(ILEV+NCMFGE)
          ZDATA(NBHEAD+ 9) = ZCMFGE

!*          5.10  PERFORM BLACKLISTING FOR OBSERVATION BODY ENTRY

          CALL BLACKBOX(NULOUT,IBODY,IPRINT_BODY
     &                 ,I_NMDI_BODY
     &                 ,ICMBLI,ZCMCCC,IFEEDBACK,NFEEDBACK
     &                 ,ZDATA,NBHEAD+NBBODY)

!           5.11  FEEDBACK BLACKLIST INFORMATION OF THE BODY ENTRY

          IF(ICMBLI.NE.0) THEN

!              5.11.1  CHANGE DATUM STATUS

            CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,ISQN,'BLACKLST')

!              5.11.2  SET FLAG

            IFL = 0
            IF(ZCMCCC.NE.0) IFL = AINT(ZCMCCC/0.25)
            IFLAG = MAX(MIN(IFL,NFLLIM(3)),NFLLIM(0))
            CALL FLGDSE(ROBSAR(ICURPO+1),IRLN,ISQN,'BLACK',IFLAG)

!              5.11.3  FEEDBACK BLACKLIST EVENTS (DATUM)

!-HJ        CALL FEBLDA(ILEV,IBODY,ICMBLI,IFEEDBACK,NFEEDBACK)
          ENDIF
!*
!     ------------------------------------------------------------------

!        6.       CLOSE THE LOOP OVER THE ...
!                 ---------------------------

!           6.1   ... DATUM

        ENDDO DATUM_LOOP

!           6.1   ... REPORT

      ENDDO REPORT_LOOP
!*
!     ------------------------------------------------------------------

!        7.       RETURN
!                 ------
      RETURN
      END SUBROUTINE BLACK
