      MODULE YOMOCMAF

      IMPLICIT NONE

!*     YOMOCMAF - OLD CMA FORMAT

!        D. VASILJEVIC     ECMWF   15/03/1991


!     DDRs
!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     FIRST DDR
!     INTEGER SECTION
!         1       NOCM1LN     I    LENGTH OF FIRST CMA DDR
!         2       NOCM1IL     I    LENGTH OF INTEGER SECTION
!         3       NOCM1NL     I    LENGTH OF NEXT CMA DDR
!         4       NOCM1NI     I    NO. OF NON-INTEGER SECTIONS
!         5       NOCM1TY     I    TYPE OF NON-INTEGER SECTION
!         6       NOCM1P1     I    WORD NUMBER OF FIRST WORD OF NEXT
!                                  SECTION
!         7       NOCM1CT     I    CREATION TIME OF DDR (HHMMSS)
!         8       NOCM1CM     I    CREATION DATE OF DDR (YYMMDD)
!         9       NOCM1OT     I    OBSERVATION TIME (TIME OF MIDDLE OF
!                                  OBSERVATION PERIOD)
!        10       NOCM1OD     I    OBSERVATION DATE (DATE OF MIDDLE OF
!                                  OBSERVATION PERIOD)
!        11       NOCM1NS     I    NO. OF SECONDS PER OBSERVATION TIME
!                                  UNIT (MINUTE)
!        12       NOCM1OP     I    LENGTH OF OBS. PERIOD IN TIME UNITS
!        13       NOCM1FT     I    ANALYSIS/FIRST GUESS TIME (HHMMSS)
!        14       NOCM1FD     I    ANALYSIS/FIRST GUESS DATE (YYMMDD)
!        15       NOCM101     I    NO. OF ADDITIONAL DEPARTURE WORDS
!        16       NOCM1ND     I    NO. OF DDRS
!        17       NOCM1DR     I    NO. OF DATA RECORDS
!        18       NOCM1LD     I    MAX. LENGTH OF DDR
!        19       NOCM1MR     I    MAX. LENGTH OF DATA RECORD
!        20       NOCM1RM     I    MAX. LENGTH CMA REPORT
!        21       NCM1NR      I    MAX. NO. OF DATA RECORDS
!        22       NOCM1SL     I    NEXT FREE SLOT NUMBER FOR BACKGROUND
!                                  FIELD DEPARTURE VALUE
!        23       NOCM1SQ     I    CMA FILE SEQUENCE NO.
!        24       NOCM1NF     I    TOTAL N0. OF CMA FILES
!        25       NOCM1TM     I    ACTUAL NO. OF TIME SLOTS
!        26       NOCM1TO     I    TOTAL NO. OF OBSERVATIONS
!        27       NOCM1NT     I    TOTAL NO. OF NON-TOVS OBS.
!        28       NOCM1AL     I    TOTAL LENGTH OF CMA
!        29       NOCM1NC     I    LEN. OF CMA HEADER
!        30       NOCM1SC     I    TOTAL NO. OF SCAT. DATA
!     CHARACTER SECTION
!         1       NOCM1PV     I    PREOB VERSION NO.
!         2       NOCM1EN1    I    EXP. NAME (FIRST PART)
!         3       NOCM1EN2    I    EXP. NAME (SECOND PART)
!         4       NOCM1NUP    I    NO. OF UPDATES
!         5       NOCM1CON    I    CONFIGURATION NO.
!         6       NOCM1NST    I    NO. OF STEPS
!         7       NOCM1VAT    I    VARIATIONAL JOB TYPE

!     SECOND DDR 

!         1       NOCM2LN      I    LENGTH OF SECOND CMA DDR
!         2       NOCM2IL      I    LENGTH OF INTEGER SECTION
!         3       NOCM2NL      I    LENGTH OF NEXT DDR
!         4       NOCM2NI      I    NO. OF NON-INTEGER SECTIONS
!         5       NOCM2T1      I    TYPE OF FIRST NON-INTEGER SECTION
!         6       NOCM2T2      I    TYPE OF SECOND NON-INTEGER SECTION
!         7       NOCM2P1      I    FIRST WORD OF FIRST NON INTEGER SEC.
!         8       NOCM2P2      I    FIRST WORD OF SECOND NON INTEGER SEC.
!         9       NOCM2TB      I    FIRST WORD OF TABLE GIVING THE DATA
!                                  RECORD LENGTHS
!        10       NOCM2TL      I    NO. OF CLEAR SATEM THICKNESS LAYERS
!        11       NOCM2TY      I    NO. OF CLOUDY SATEM THICKNESS LAYERS
!        12       NOCM2TM      I    NO. OF MICROWAVE SATEM THICKNESS
!                                  LAYERS
!        13       NOCM2NS      I    NO. OF SIMULATIONS PERFORMED
!        14       NOCM2SD      I    NO. OF WORDS FOR STORING LIST OF SIMUL.
!        15       NOCM2FB      I    FIRST WORD OF THE BIT TABLE
!        25       NOCM225      I    NOT DEFINED
!        26       NOCM210      I    NO. OF NOAA 10'S
!        27       NOCM211      I    NO. OF NOAA 11'S
!        28       NOCM212      I    NO. OF NOAA 12'S
!        29       NOCM2BL      I    BODY LEN. (NO ADD. DEPARTURES)
!        30       NOCM2DT      I    COF DATE AND TIME (YYMMDDHHMMSS)
!     NOCM2TB                  I    TABLE OF CMA RECORD LENGTHS
!    -NOCM2TB+NLATM
!     NOCM2P1        NOT
!    -NOMXDCL      DEFINED

!     HEADER
!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     SELF-DEF. NOHEACM      I     HEADER LEN.
!         1     NOCMRLN      I     RECORD (REPORT) LEN.
!         2     NOCMONM      I     OBSERVATION NUMBER AND MODEL BOX
!         3     NOCMBOX      I     MODEL BOX
!         4     NOCMOTP      I     OBSERVATION TYPE
!         5     NOCMITY      IC    CODE,INSTRUMENT SPEC CODE AND
!                                  RETRIEVAL TYPE
!                                  (CODE TYPE+1000*INSTRUMENT COFE+
!                                   1000000*RET. TYPE+100000000*AREA+
!                                   100000000*CELL)
!         6     NOCMLAT      R     OBSERVATION LAT. IN RADIANS (NORTH
!                                  POSITIVE)
!         7     NOCMLON      R     OBSERVATION LON. IN RADIANS (EAST
!                                  POSITIVE)
!         8     NOCMDAT      IC    DATE AND TIME OF OBSERVATION
!                                  (YYMMDDHHMM)
!         9     NOCMETM      IC    EXACT TIME OF OBSERVATION (HHMM)
!        10     NOCMSID      I     STATION IDENTIFIER (HOLLERITH STRING)
!        11     NOCMALT      R     STATION ALTITUDE
!        12     NOCMNLV      I     NUMBER OF DATA (VARIABLES AND LEVELS)
!        13     NOCMOEC      I     ERROR CORRELATION TYPE
!        14     NOCMOFL      I     REPORT STATUS, EVENTS FOR
!        14     NOCMOFL      IP    REPORT FLAGS (RDB) (PACKED)
!                                  (SITE DEPENDENT)
!        15     NOCMST1      IP    REPORT STATUS      (PACKED)
!                                  (SITE DEPENDENT)
!        16     NOCMTLA      R     TRANSFORMED LAT.
!        17     NOCMTLO      R     TRANSFORMED LON.

!     BODY (REPETED FOR EACH ENTRY)
!     WORD NO. / VARIABLE / TYPE /                MEANING              /
!     --------   --------   ----                  -------
!     SELF-DEF.   NOCMBLN     I     BODY ENTRY LENGTH
!         1       NOCMVNM     I     VARIABLE NUMBER
!         2       NOCMPPP     I     PRESSURE
!         3       NOCMPRL     I     REFERENCE LEVEL PRESSURE
!         4       NOCMPOB     IP    ORIGINAL REPORTED PRESS./GEOP. AND
!                                   ITS FLAGS
!         5       NOCMVAR     R     VALUE OF VARIABLE
!         6       NOCMOMF     R     OBSERVED VALUE - FIRST GUESS VALUE
!         7       NOCMOMA     R     OBSERVED VALUE - ANALYSED VALUE
!         8       NOCMOMI     R     OBSERVED VALUE - INITIALISED VALUE
!         9       NOCMOMN     R     OBSERVED VALUE - FINAL MINIMISATION
!        10       NOCMOER     R     OBSERVATION ERROR STANDARD DEVIATION
!        11       NOCMRER     R     REPRESENTATIVENESS ERROR STANDARD
!                                   DEVIATION
!        12       NOCMFGE     R     FIRST GUESS ERROR STANDARD DEVIATION
!        13       NOCMPER     R     PERSISTENCE ERROR STANDARD DEVIATION
!        14       NOCMFLG     IP    FLAGS (PRESS., LEV. IND., VARIAB.)
!        15       NOCMFC1     I     OBSERVATION - FC1
!        16       NOCMFC2     I     OBSERVATION - FC2
!  WORDS DEPENDING ON THE NUMBER OF ADDITIONAL DEPARTURES
!          NOCMOMIN (DNO    ) I     OBS. MINUS ITER. 1,...N
!  WORDS DEPENDING ON THE NUMBER OF UPDATES/ADDITIONAL DEPARTURES
!          NOCMIOM0 (    UNO) I     INITIAL DEPARTURE
!          NOCMIFC1 (    UNO) I     FC VALUE 1
!          NOCMIFC2 (    UNO) I     FC VALUE 2
!          NOCMIOMN (    UNO) I     FINAL DEPARTURE
!          NOCMIOMI (DNO,UNO) I     OBS. MINUS ITER. 1,...N

      INTEGER NOCM1LN 
      INTEGER NOCM1IL 
      INTEGER NOCM1NL 
      INTEGER NOCM1NI 
      INTEGER NOCM1TY 
      INTEGER NOCM1P1 
      INTEGER NOCM1CT 
      INTEGER NOCM1CD 
      INTEGER NOCM1OT 
      INTEGER NOCM1OD 
      INTEGER NOCM1NS 
      INTEGER NOCM1OP 
      INTEGER NOCM1FT 
      INTEGER NOCM1FD 
      INTEGER NOCM101 
      INTEGER NOCM1ND 
      INTEGER NOCM1DR 
      INTEGER NOCM1LD 
      INTEGER NOCM1MR 
      INTEGER NOCM1RM 
      INTEGER NOCM1NR 
      INTEGER NOCM1SL 
      INTEGER NOCM1SQ 
      INTEGER NOCM1NF 
      INTEGER NOCM1TM 
      INTEGER NOCM1TO 
      INTEGER NOCM1NT 
      INTEGER NOCM1AL 
      INTEGER NOCM1NC 
      INTEGER NOCM1SC 
      INTEGER NOCM1PV 
      INTEGER NOCM1EN1 
      INTEGER NOCM1EN2 
      INTEGER NOCM1NUP 
      INTEGER NOCM1CON 
      INTEGER NOCM1NST 
      INTEGER NOCM1VAT 
      INTEGER NOCM2LN 
      INTEGER NOCM2IL 
      INTEGER NOCM2NL 
      INTEGER NOCM2NI 
      INTEGER NOCM2T1 
      INTEGER NOCM2T2 
      INTEGER NOCM2P1 
      INTEGER NOCM2P2 
      INTEGER NOCM2TB 
      INTEGER NOCM2TL 
      INTEGER NOCM2TY 
      INTEGER NOCM2TM 
      INTEGER NOCM2NS 
      INTEGER NOCM2SD 
      INTEGER NOCM2FB 
      INTEGER NOCM225 
      INTEGER NOCM210 
      INTEGER NOCM211 
      INTEGER NOCM212 
      INTEGER NOCM2BL 
      INTEGER NOCM2DT 


      INTEGER NOHEACM 
      INTEGER NOCMRLN 
      INTEGER NOCMONM 
      INTEGER NOCMBOX 
      INTEGER NOCMOTP 
      INTEGER NOCMITY 
      INTEGER NOCMLAT 
      INTEGER NOCMLON 
      INTEGER NOCMDAT 
      INTEGER NOCMETM 
      INTEGER NOCMSID 
      INTEGER NOCMALT 
      INTEGER NOCMNLV 
      INTEGER NOCMOEC 
      INTEGER NOCMOFL 
      INTEGER NOCMST1 
      INTEGER NOCMTLA 
      INTEGER NOCMTLO 

      INTEGER NOCMBLN 
      INTEGER NOCMVNM 
      INTEGER NOCMPPP 
      INTEGER NOCMPRL 
      INTEGER NOCMPOB 
      INTEGER NOCMVAR 
      INTEGER NOCMOMF 
      INTEGER NOCMOMA 
      INTEGER NOCMOMI 
      INTEGER NOCMOMN 
      INTEGER NOCMOER 
      INTEGER NOCMRER 
      INTEGER NOCMFGE 
      INTEGER NOCMPER 
      INTEGER NOCMFLG 
      INTEGER NOCMOMIN(100) 
      INTEGER NOCMFC1 
      INTEGER NOCMFC2 
      INTEGER NOCMIOM0(100) 
      INTEGER NOCMIOMN(100) 
      INTEGER NOCMIFC1(100) 
      INTEGER NOCMIFC2(100) 
      INTEGER NOCMIOMI(100,100) 

!-----------------------------------------------------------------------

      END MODULE YOMOCMAF
