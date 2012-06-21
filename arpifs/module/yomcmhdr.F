      MODULE YOMCMHDR

      USE PARCMA

      IMPLICIT NONE
      SAVE


!*    COMDECK YOMCMHDR - CMA HEADER FORMAT

!        D. VASILJEVIC     ECMWF   08/09/1994


!*     YOMCMHF - FIXED PART CMA HEADER FORMAT

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     SELF-DEF. NCMFHL       I     FIXED HEADER PART LENGTH (TOTAL)
!         "     NCMFIHL      I     FIXED HEADER PART LENGTH (INT.)
!         "     NCMFCHL      I     FIXED HEADER PART LENGTH (CHA.)
!         "     NCMFRHL      I     FIXED HEADER PART LENGTH (REAL) 

!         1     NCMRLN       I     TOTAL REPORT LENGTH (INTEGERS+REALS)
!         2     NCMIRLN      I     INTEGER REPORT LENGTH (FIX.+OPT.)

!         3     NCMHLN       I     TOTAL HEADER LENGTH (INTEGERS+REALS)
!         4     NCMIHLN      I     INTEGER HEADER LENGTH (FIX.+OPT.)
!         5     NCMHFLN      I     FIXED HEADER PART LEN. (INT.+REAL)
!         6     NCMFHILN     I     FIXED HEADER PART LEN. (INTEGER)
!         7     NCMFHCLN     I     FIXED HEADER PART LEN. (CHARACT)
!         8     NCMOHILN     I     OPT. HEADER PART LEN. (INTEGER)

!         9     NCMBLN       I     TOTAL BODY ENTRY LEN. (INT.+REAL)
!        10     NCMBILN      I     BODY ENTRY LENGTH (INTEGER)
!        11     NCMBFL       I     TOTAL FIXED BODY ENTRY PART LENGTH
!        12     NCMBFIL      I     INTEGER F. BODY ENTRY PART LENGTH
!        13     NCMBRL       I     TOTAL RUN DEP. BODY ENTRY PART LEN.
!        14     NCMBRIL      I     INTEGER  R. D. BODY ENTRY PART LEN.
!        15     NCMBTL       I     TOTAL T. DEP. BODY ENTRY PART LEN.
!        16     NCMBTIL      I     INTEGER T. D. BODY ENTRY PART LEN.

!        17     NCMONM       I     OBSERVATION SEQUENCE
!        18     NCMOTP       I     OBSERVATION TYPE
!        19     NCMOCH       IP    OBSERVATION CHARACTERISTICS
!        20     NCMDAT       IP    OBS. DATE
!        21     NCMETM       IP    OBS. EXACT TIME
!        22     NCMNLV       I     NO. OF BODY ENTRIES
!        23     NCMRFL       IP    REPORT'S FLAGS
!        24     NCMRST       IP    REPORT'S STATUS
!        25     NCMREV1      IP    REPORT'S EVENTS (PART 1)
!        26     NCMRBLE      IP    REPORT'S BLACKLIST EVENTS
!        27     NCMBOX       I     SORTING BOX
!        28     NCMSTD       I     site dependant

!        29     NCMSID       I     STATION ID (CHARACTER NO. 1)
!        30     NCMSID2      I     STATION ID (CHARACTER NO. 2)
!        31     NCMSID3      I     STATION ID (CHARACTER NO. 3)
!        32     NCMSID4      I     STATION ID (CHARACTER NO. 4)
!        33     NCMSID5      I     STATION ID (CHARACTER NO. 5)
!        34     NCMSID6      I     STATION ID (CHARACTER NO. 6)
!        35     NCMSID7      I     STATION ID (CHARACTER NO. 7)
!        36     NCMSID8      I     STATION ID (CHARACTER NO. 8)

!        37     NCMLAT       R     LATITUDE
!        38     NCMLON       R     LONGITUDE
!        39     NCMALT       R     ALTITUDE
!        40     NCMMOR       R     MODEL'S OROGRAPHY
!        41     NCMTLA       R     TRANSFORMED LAT.
!        42     NCMTLO       R     TRANSFORMED LON.

      INTEGER NCMFHL 
      INTEGER NCMFIHL 
      INTEGER NCMFCHL 
      INTEGER NCMFRHL 
      INTEGER NCMRLN 
      INTEGER NCMIRLN 
      INTEGER NCMHLN 
      INTEGER NCMIHLN 
      INTEGER NCMHFLN 
      INTEGER NCMFHILN 
      INTEGER NCMFHCLN 
      INTEGER NCMOHILN 
      INTEGER NCMBLN 
      INTEGER NCMBILN 
      INTEGER NCMBFL 
      INTEGER NCMBFIL 
      INTEGER NCMBRL 
      INTEGER NCMBRIL 
      INTEGER NCMBTL 
      INTEGER NCMBTIL 
      INTEGER NCMONM 
      INTEGER NCMOTP 
      INTEGER NCMOCH 
      INTEGER NCMDAT 
      INTEGER NCMETM 
      INTEGER NCMNLV 
      INTEGER NCMRFL 
      INTEGER NCMRST 
      INTEGER NCMREV1 
      INTEGER NCMRBLE 
      INTEGER NCMBOX 
      INTEGER NCMSTD 
      INTEGER NCMSID 
      INTEGER NCMSID2 
      INTEGER NCMSID3 
      INTEGER NCMSID4 
      INTEGER NCMSID5 
      INTEGER NCMSID6 
      INTEGER NCMSID7 
      INTEGER NCMSID8 
      INTEGER NCMLAT 
      INTEGER NCMLON 
      INTEGER NCMALT 
      INTEGER NCMMOR 
      INTEGER NCMTLA 
      INTEGER NCMTLO 







!-----------------------------------------------------------------------


!*     YOMCMHFP - CMA FIXED PART HEADER PACKED INFO. FORMAT


!        OBSERVATION CHARACTERISTICS:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMOCH    NCDTBP       I     OBS. CODE TYPE BIT POS.
!               NCDTOC       I     OBS. CODE TYPE NO. OF BITS OCC.
!               NINSTBP      I     INS. TYPE BIT POS.
!               NINSTOC      I     INS. TYPE NO. OF BITS OCC.
!               NRETTBP      I     RETRIEVAL TYPE BIT POS.
!               NRETTOC      I     RETRIEVAL TYPE NO. OF BITS OCC.
!               NARETBP      I     GEOGRAPHICAL AREA BIT POS.
!               NARETOC      I     GEOGRAPHICAL AREA NO. OF BITS OCC.

!        DATE:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMDAT    NYYOFF       I     YEAR OFFSET
!               NMMOFF       I     MONTH OFFSET
!               NDDOFF       I     DAY OFFSET

!        EXACT TIME:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMETM    NHHOFF       I     HOUR OFFSET  
!               NMIOFF       I     MINUTE OFFSET
!               NSSOFF       I     SECONDE OFFSET

!        REPORT'S (RDB) FLAGS: 


!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMRFL    NLTFLBP      I     LATITUDE FLAGS BIT POS.
!               NLTFLOC      I     LATITUDE FLAGS NO. OF BITS OCC.
!               NLNFLBP      I     LONGITUDE FLAGS BIT POS.
!               NLNFLOC      I     LONGITUDE FLAGS NO. OF BITS OCC.
!               NDTFLBP      I     DATE FLAGS BIT POS.
!               NDTFLOC      I     DATE FLAGS NO. OF BITS OCC.
!               NTMFLBP      I     TIME FLAGS BIT POS.
!               NTMFLOC      I     TIME FLAGS NO. OF BITS OCC.
!               NALFLBP      I     ALTITUDE FLAGS BIT POS.
!               NALFLOC      I     ALTITUDE FLAGS NO. OF BITS OCC.  

!         FOR EACH PARAMETER (LAT, LON, DATE, TIME AND ALT.) THE 
!         FLAG PATTERN HAS (THE SAME) FOLLOWING STRUCTURE: 

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------

!               NHMSBP       I     HUMAN MONITOR SUB. BIT POS.
!               NHMSOC       I     HUMAN MONITOR SUB. BITS OCC.
!               NQCSBP       I     Q/C SUB. BIT POS.
!               NQCSOC       I     Q/C SUB. BITS OCC.
!               NORFBP       I     OVER-RIDE FLAG BIT POS.
!               NORFOC       I     OVER-RIDE FLAG BITS OCC.
!               NFLGBP       I     PARAM FLAG BIT POS.
!               NFLGOC       I     PARAM FLAG BITS OCC.
!               NHFSBP       I     PARAM FLAG SET BY H/QC BIT POS.
!               NHFSOC       I     PARAM FLAG SET BY H/QC BITS OCC.

!        REPORT'S STATUS:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMRST    NCMRACBP     I     ACTIVE REPORT BIT POS.
!               NCMRACOC     I     ACTIVE REPORT BITS OCC.
!               NCMRPABP     I     PASSIVE REPORT BIT POS.
!               NCMRPAOC     I     PASSIVE REPORT BITS OCC.
!               NCMRREBP     I     REJECTED REPORT BIT POS.
!               NCMRREOC     I     REJECTED REPORT BITS OCC.
!               NCMRBLBP     I     BLACKLISTED REPORT BIT POS.
!               NCMRBLOC     I     BLACKLISTED REPORT BITS OCC.

!        REPORT'S EVENTS (PART 1):

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMREV1

!        REPORT'S BLACKLIST EVENTS:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMREV1

      INTEGER NCDTBP 
      INTEGER NCDTOC 
      INTEGER NINSTBP 
      INTEGER NINSTOC 
      INTEGER NRETTBP 
      INTEGER NRETTOC 
      INTEGER NARETBP 
      INTEGER NARETOC 
      INTEGER NYYOFF 
      INTEGER NMMOFF 
      INTEGER NDDOFF 
      INTEGER NHHOFF 
      INTEGER NMIOFF 
      INTEGER NSSOFF 
      INTEGER NLTFLBP 
      INTEGER NLTFLOC 
      INTEGER NLNFLBP 
      INTEGER NLNFLOC 
      INTEGER NDTFLBP 
      INTEGER NDTFLOC 
      INTEGER NTMFLBP 
      INTEGER NTMFLOC 
      INTEGER NALFLBP 
      INTEGER NALFLOC 
      INTEGER NHMSBP 
      INTEGER NHMSOC 
      INTEGER NQCSBP 
      INTEGER NQCSOC 
      INTEGER NORFBP 
      INTEGER NORFOC 
      INTEGER NFLGBP 
      INTEGER NFLGOC 
      INTEGER NHFSBP 
      INTEGER NHFSOC 
      INTEGER NCMRACBP 
      INTEGER NCMRACOC 
      INTEGER NCMRPABP 
      INTEGER NCMRPAOC 
      INTEGER NCMRREBP 
      INTEGER NCMRREOC 
      INTEGER NCMRBLBP 
      INTEGER NCMRBLOC 

!-----------------------------------------------------------------------


!     OPTIONAL (OBS./CODE TYPE DEPENDENT) PART:

!     SYNOP/AIREP/DRIBU/SATOB/TEMP/PILOT/SATEM/PAOB/SCATT./R.RAD.

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     SELF-DEF. NCMOHL       I     OPTIONAL PART HEADER LENGTHS (TOTAL)
!         "     NCMOHIL      I     OPTIONAL PART HEADER LENGTHS (INT.)
!         "     NCMINS       I     INST. SPEC. WORD POSITIONS
!         "     NCMREV2      I     REPORT EVENTS (PART 2) WORD POS.
!         "     NCMMOPR      I     BEGINNIG OF MODEL PROFILE SECT.

!     SATOB:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NCMSBCMM     I     CLOUD MOTION COMP. METHOD
!               NCMSBIUP     I     INS. DATA USED IN PROC.
!               NCMSBDPT     I     DATA PROC. TECHNIQUE USED
!               NCMSBQI1     I     QUALITY INDICATOR 1
!               NCMSBQI2     I     QUALITY INDICATOR 2
!               NCMSBQI3     I     QUALITY INDICATOR 3

!     SATEM (TOVS RADIANCES)

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NCMSOE       I     SOLAR ELEVATION
!               NCMCHU       I     SAT. CHANNEL(S) USED IN COMPUTATION
!               NCMDPT       I     SAT. DATA PROCESSING TECHNIQUE USED
!               NCMSLC       I     SATELLITE LOCATION COUNTER
!               NCMVS1       I     VERTICAL SIGNIFICANCE 1
!               NCMOZO       I     OZON
!               NCMVS2       I     VERTICAL SIGNIFICANCE 2
!               NCMPP1       I     PRESSURE 1
!               NCMCLC       I     CLOUD COVER
!               NCMVS3       I     VERTICAL SIGNIFICANCE 3
!               NCMLSQ       I     LAND/SEA QUALIFIER
!               NCMHLS       I     HEIGHT OF LAND SURFACE
!               NCMSKT       I     SKIN TEMPERATURE
!               NCMPP2       I     PRESSURE 2
!               NCMVS4       I     VERTICAL SIGNIFICANCE 4
!               NCM1DIT      I     1D VAR ITERATION NUMBER
!               NCM1DER      I     1D VAR ERROR(S)
!               NCM1DCU      I     1D VAR SATELLITE CHANNEL(S) USED  
!               NCM1DCU1     I     1D VAR SATELLITE CHANNEL(S) USED  
!               NCM1DPF      I     PRESAT SUMMARY FLAGS
!               NCM11DIN     I     1D VAR NO. OF ITER. FOR CONVERGENCE
!               NCM11DFI     I     1D VAR FAILURE INDICATOR

!             1D VAR SINGLE LEVEL VARIABLES
!               NCM11DS      I     BEGINNING OF 1D VAR SIN. LEVEL SEC.
!               NCM1DBP      I     BACKGROUND SURFACE PRESSURE
!               NCM1DAP      I     1D VAR ADJUSTED SURFACE PRESSURE
!               NCM1DBST     I     BACKGROUND SKIN TEMPERATURE
!               NCM1DAST     I     1D VAR ADJUSTED SKIN TEMPERATURE
!               NCM1DB2T     I     BACKGROUND 2M TEMPERATURE
!               NCM1DA2T     I     1D VAR ADJUSTED 2M TEMPERATURE
!               NCM1DB2Q     I     BACKGROUND 2M SPECIFIC HUMIDITY
!               NCM1DA2Q     I     1D VAR ADJUSTED 2M SPECIFIC HUMIDITY
!               NCM1DBME     I     BACKGROUND MICROWAVE SUR. EMISS.
!               NCM1DAME     I     1D VAR ADJUSTED MICROWAVE SUR. EMISS.
!               NCM1DBTO     I     BACKGROUND TOTAL COLUMN OZONE
!               NCM1DATO     I     1D VAR ADJUSTED TOTAL COLUMN OZONE
!               NCM1DBCP     I     BACKGROUND CLOUD TOP PRESSURE
!               NCM1DACP     I     1D VAR ADJUSTED CLOUD TOP PRESSURE
!               NCM1DBCA     I     BACKGROUND CLOUD AMOUNT
!               NCM1DACA     I     1D VAR ADJUSTED CLOUD AMOUNT

!             REPEATED FOR 1D VAR LEVELS
!               NCM11DL      I     BEGINNING OF 1D VAR RET VAR. SECT.
!               NCM1DVP      I     1D VAR PRESSURE
!               NCM1DVT1     I     1D VAR TEMPERATURE
!               NCM1DVT2     I     1D VAR TEMPERATURE
!               NCM1DVQ1     I     1D VAR SPECIFIC HUMIDITY
!               NCM1DVQ2     I     1D VAR SPECIFIC HUMIDITY

!             BIAS CORRECTION SECTION
!               NCM1BCP1     I     PREDICTOR 1
!               NCM1BCP2     I     PREDICTOR 2
!               NCM1BCP3     I     PREDICTOR 3
!               NCM1BCP4     I     PREDICTOR 4
!               NCM1BCP5     I     PREDICTOR 5
!               NCM1BCP6     I     PREDICTOR 6
!               NCM1BCP7     I     PREDICTOR 7
!               NCM1BCP8     I     PREDICTOR 8

!     SATEM (ATOVS RADIANCES)

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NCMSOEA      I     SOLAR ELEVATION
!               NCMCHUA      I     SAT. CHANNEL(S) USED IN COMPUTATION
!               NCMDPTA      I     SAT. DATA PROCESSING TECHNIQUE USED
!               NCMSLCA      I     SATELLITE LOCATION COUNTER
!               NCMVS1A      I     VERTICAL SIGNIFICANCE 1
!               NCMOZOA      I     OZON
!               NCMVS2A      I     VERTICAL SIGNIFICANCE 2
!               NCMPP1A      I     PRESSURE 1
!               NCMCLCA      I     CLOUD COVER
!               NCMVS3A      I     VERTICAL SIGNIFICANCE 3
!               NCMLSQA      I     LAND/SEA QUALIFIER
!               NCMHLSA      I     HEIGHT OF LAND SURFACE
!               NCMSKTA      I     SKIN TEMPERATURE
!               NCMPP2A      I     PRESSURE 2
!               NCMVS4A      I     VERTICAL SIGNIFICANCE 4
!               NCM1DITA     I     1D VAR ITERATION NUMBER
!               NCM1DERA     I     1D VAR ERROR(S)
!               NCM1DCUA     I     1D VAR SATELLITE CHANNEL(S) USED  
!               NCM1DCU1A    I     1D VAR SATELLITE CHANNEL(S) USED  
!               NCM1DPFA     I     PRESAT SUMMARY FLAGS
!               NCM11DINA    I     1D VAR NO. OF ITER. FOR CONVERGENCE
!               NCM11DFIA    I     1D VAR FAILURE INDICATOR

!             1D VAR SINGLE LEVEL VARIABLES
!               NCM11DSA     I     BEGINNING OF 1D VAR SIN. LEVEL SEC.
!               NCM1DBPA     I     BACKGROUND SURFACE PRESSURE
!               NCM1DAPA     I     1D VAR ADJUSTED SURFACE PRESSURE
!               NCM1DBSTA    I     BACKGROUND SKIN TEMPERATURE
!               NCM1DASTA    I     1D VAR ADJUSTED SKIN TEMPERATURE
!               NCM1DB2TA    I     BACKGROUND 2M TEMPERATURE
!               NCM1DA2TA    I     1D VAR ADJUSTED 2M TEMPERATURE
!               NCM1DB2QA    I     BACKGROUND 2M SPECIFIC HUMIDITY
!               NCM1DA2QA    I     1D VAR ADJUSTED 2M SPECIFIC HUMIDITY
!               NCM1DBMEA    I     BACKGROUND MICROWAVE SUR. EMISS.
!               NCM1DAMEA    I     1D VAR ADJUSTED MICROWAVE SUR. EMISS.
!               NCM1DBTOA    I     BACKGROUND TOTAL COLUMN OZONE
!               NCM1DATOA    I     1D VAR ADJUSTED TOTAL COLUMN OZONE
!               NCM1DBCPA    I     BACKGROUND CLOUD TOP PRESSURE
!               NCM1DACPA    I     1D VAR ADJUSTED CLOUD TOP PRESSURE
!               NCM1DBCAA    I     BACKGROUND CLOUD AMOUNT
!               NCM1DACAA    I     1D VAR ADJUSTED CLOUD AMOUNT

!             REPEATED FOR 1D VAR LEVELS
!               NCM11DLA     I     BEGINNING OF 1D VAR RET VAR. SECT.
!               NCM1DVPA     I     1D VAR PRESSURE
!               NCM1DVT1A    I     1D VAR TEMPERATURE
!               NCM1DVT2A    I     1D VAR TEMPERATURE
!               NCM1DVQ1A    I     1D VAR SPECIFIC HUMIDITY
!               NCM1DVQ2A    I     1D VAR SPECIFIC HUMIDITY
!               NCM1DVO1A    I     1D VAR OZONE
!               NCM1DVO2A    I     1D VAR OZONE

!             BIAS CORRECTION SECTION
!               NCM1BCP1A    I     PREDICTOR 1
!               NCM1BCP2A    I     PREDICTOR 2
!               NCM1BCP3A    I     PREDICTOR 3
!               NCM1BCP4A    I     PREDICTOR 4
!               NCM1BCP5A    I     PREDICTOR 5
!               NCM1BCP6A    I     PREDICTOR 6
!               NCM1BCP7A    I     PREDICTOR 7
!               NCM1BCP8A    I     PREDICTOR 8

!     SATEM (SSMI)

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NCMORNO      I     ORBIT NO.
!               NCMSLNO      I     SCAN LINE NO.
!               NCMPNAS      I     POSITION NUMBER ALONG SCAN
!               NCMTOS       I     TYPE OF SURFACE
!               NCMVSG       I     VERTICAL SIGNIFICANCE
!               NCME1LA      I     FIRST EXTRA POINT LAT
!               NCME1LO      I     FIRST EXTRA POINT LON
!               NCME1TS      I     FIRST EXTRA POINT TYPE OF SURFACE
!               NCME1VS      I     FIRST EXTRA POINT VERTICAL SIG.
!               NCME1BT1     I     FIRST EXTRA POINT TEMPERATURE 1
!               NCME1BT2     I     FIRST EXTRA POINT TEMPERATURE 2
!               NCME2LA      I     SECOND EXTRA POINT LAT
!               NCME2LO      I     SECOND EXTRA POINT LON
!               NCME2TS      I     SECOND EXTRA POINT TYPE OF SURFACE
!               NCME2VS      I     SECOND EXTRA POINT VERTICAL SIG.
!               NCME2BT1     I     SECOND EXTRA POINT TEMPERATURE 1
!               NCME2BT2     I     SECOND EXTRA POINT TEMPERATURE 2
!               NCME3LA      I     THIRD EXTRA POINT LAT
!               NCME3LO      I     THIRD EXTRA POINT LON
!               NCME3TS      I     THIRD EXTRA POINT TYPE OF SURFACE
!               NCME3VS      I     THIRD EXTRA POINT VERTICAL SIG.
!               NCME3BT1     I     THIRD EXTRA POINT TEMPERATURE 1
!               NCME3BT2     I     THIRD EXTRA POINT TEMPERATURE 2
!               NCME1TQ      I     FIRST EXTRA TIME QUOLIFIER
!               NCME1DA      I     FIRST EXTRA DATE
!               NCME1TI      I     FIRST EXTRA TIME
!               NCME2TQ      I     SECOND EXTRA TIME QUOLIFIER
!               NCME2DA      I     SECOND EXTRA DATE
!               NCME2TI      I     SECOND EXTRA TIME
!               NCME3TQ      I     THIRD EXTRA TIME QUOLIFIER
!               NCME3DA      I     THIRD EXTRA DATE
!               NCME3TI      I     THIRD EXTRA TIME

!             1D VAR/SSMI RELATED VARIABLES
!               NCMSSMST     I     SSMI SURFACE TYPE   
!               NCM1DSTQ     I     SURFACE TYPE QC
!               NCM1DNIT     I     NO. OF ITERATIONS FOR CONVERGENCE
!               NCM1DFIN     I     FAILURE INDICATOR
!               NCMIES       I     1D VAR ESTIMATE OF SCATTERING
!               NCMSSISI     I     SSMI INDEPENDENT SCATTERING INDEX
!               NCM1DERR     I     1D VAR ESTIMATE OF RAIN RATE (MM/H)
!               NCMSSERR     I     SSMI INDEPENDENT ESTIMATE OF RAIN
!                                  RATE
!               NCM1DREP     I     1D VAR RETRIEVED ERROR FOR TPW
!               NCM1DREW     I     1D VAR RETRIEVED ERROR FOR WIND SPEED
!               NCM1DREC     I     1D VAR RETRIEVED ERROR FOR CLOUD
!                                  LIQUIED WATER PATH
!               NCMIEREP     I     INDEPENDENT ESTIMATE OF ERROR FOR TPW
!               NCMIEREW     I     INDEPENDENT ESTIMATE OF ERROR FOR
!                                  WIND SPEED
!               NCMIEREC     I     INDEPENDENT ESTIMATE OF ERROR FOR
!                                  CLOUD LIQUIED WATER PATH

!             1D VAR SINGLE LEVEL VARIABLES
!               NCM11DSS     I     BEGINNING OF 1D VAR SIN. LEVEL SEC.
!               NCM1BPS      I     BACKGROUND SURFACE PRESSURE
!               NCM1BSTS     I     BACKGROUND SKIN TEMPERATURE
!               NCM1B2TS     I     BACKGROUND 2M TEMPERATURE
!               NCM1B2QS     I     BACKGROUND 2M SPECIFIC HUMIDITY  
!               NCM1BPWS     I     BACKGROUND PWC
!               NCM1BCLS     I     BACKGROUND CLOUD LIQUIED WATER
!               NCM1BSUS     I     BACKGROUND 10M U COMPONENT
!               NCM1BSVS     I     BACKGROUND 10M V COMPONENT
!               NCM1A2QS     I     1D VAR ADJUSTED 2M SPECIFIC HUMIDITY  
!               NCM1APWS     I     1D VAR ADJUSTED PWC
!               NCM1ACLS     I     1D VAR ADJUSTED CLOUD LIQUIED WATER
!               NCM1ASWS     I     1D VAR ADJUSTED 10M WIND SPEED
!               NCMSIPWS     I     IND. EST. OF PWC
!               NCMSICLS     I     IND. EST. OF CLOUD LIQUIED WATER
!               NCMSISWS     I     IND. EST. OF 10M WIND SPEED

!             REPEATED FOR 1D VAR LEVELS
!               NCM11DLS     I     BEGINNING OF 1D VAR RET VAR. SECT.
!               NCM1DVPS     I     PRESSURE
!               NCM1DVBT     I     BACKGROUND TEMPERATURE
!               NCM1DVAT     I     1D VAR ADJUSTED TEMPERATURE
!               NCM1DVBQ     I     BACKGROUND SPECIFIC HUMIDITIE
!               NCM1DVAQ     I     1D VAR ADJUSTED SPECIFIC HUMIDITIE
!               NCM1DVBC     I     BACKGROUND CLOUD LIQUIED WATER
!               NCM1DVAC     I     1D VAR ADJUSTED CLOUD LIQUIED WATER

!     SCATT.:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NCMSCSAT     I     SATELLITE TRACK
!               NCMSCCNO     I     CELL NO.
!               NCMSCPFL     I     PRODUCT FLAG

      INTEGER NCMOHL(JPMXOCT,JPMXOTP) 
      INTEGER NCMOHIL(JPMXOCT,JPMXOTP) 
      INTEGER NCMINS(JPMXOCT,JPMXOTP) 
      INTEGER NCMREV2(JPMXOCT,JPMXOTP) 
      INTEGER NCMMOPR(JPMXOCT,JPMXOTP) 
      INTEGER NCMSBCMM 
      INTEGER NCMSBIUP 
      INTEGER NCMSBDPT 
      INTEGER NCMSBQI1 
      INTEGER NCMSBQI2 
      INTEGER NCMSBQI3 
      INTEGER NCMSOE 
      INTEGER NCMCHU 
      INTEGER NCMDPT 
      INTEGER NCMSLC 
      INTEGER NCMVS1 
      INTEGER NCMOZO 
      INTEGER NCMVS2 
      INTEGER NCMPP1 
      INTEGER NCMCLC 
      INTEGER NCMVS3 
      INTEGER NCMLSQ 
      INTEGER NCMHLS 
      INTEGER NCMSKT 
      INTEGER NCMPP2 
      INTEGER NCMVS4 
      INTEGER NCM1DIT 
      INTEGER NCM1DER 
      INTEGER NCM1DCU 
      INTEGER NCM1DCU1 
      INTEGER NCM1DPF 
      INTEGER NCM11DIN 
      INTEGER NCM11DFI 
      INTEGER NCM11DS 
      INTEGER NCM1DBP 
      INTEGER NCM1DAP 
      INTEGER NCM1DBST 
      INTEGER NCM1DAST 
      INTEGER NCM1DB2T 
      INTEGER NCM1DA2T 
      INTEGER NCM1DB2Q 
      INTEGER NCM1DA2Q 
      INTEGER NCM1DBME 
      INTEGER NCM1DAME 
      INTEGER NCM1DBTO 
      INTEGER NCM1DATO 
      INTEGER NCM1DBCP 
      INTEGER NCM1DACP 
      INTEGER NCM1DBCA 
      INTEGER NCM1DACA 
      INTEGER NCM11DL 
      INTEGER NCM1DVP 
      INTEGER NCM1DVT1 
      INTEGER NCM1DVT2 
      INTEGER NCM1DVQ1 
      INTEGER NCM1DVQ2 
      INTEGER NCM1DVO1 
      INTEGER NCM1DVO2 
      INTEGER NCM1BCP1 
      INTEGER NCM1BCP2 
      INTEGER NCM1BCP3 
      INTEGER NCM1BCP4 
      INTEGER NCM1BCP5 
      INTEGER NCM1BCP6 
      INTEGER NCM1BCP7 
      INTEGER NCM1BCP8 
      INTEGER NCMSOEA 
      INTEGER NCMCHUA 
      INTEGER NCMDPTA 
      INTEGER NCMSLCA 
      INTEGER NCMVS1A 
      INTEGER NCMOZOA 
      INTEGER NCMVS2A 
      INTEGER NCMPP1A 
      INTEGER NCMCLCA 
      INTEGER NCMVS3A 
      INTEGER NCMLSQA 
      INTEGER NCMHLSA 
      INTEGER NCMSKTA 
      INTEGER NCMPP2A 
      INTEGER NCMVS4A 
      INTEGER NCM1DITA 
      INTEGER NCM1DERA 
      INTEGER NCM1DCUA 
      INTEGER NCM1DCU1A 
      INTEGER NCM1DPFA 
      INTEGER NCM11DINA 
      INTEGER NCM11DFIA 
      INTEGER NCM11DSA 
      INTEGER NCM1DBPA 
      INTEGER NCM1DAPA 
      INTEGER NCM1DBSTA 
      INTEGER NCM1DASTA 
      INTEGER NCM1DB2TA 
      INTEGER NCM1DA2TA 
      INTEGER NCM1DB2QA 
      INTEGER NCM1DA2QA 
      INTEGER NCM1DBMEA 
      INTEGER NCM1DAMEA 
      INTEGER NCM1DBTOA 
      INTEGER NCM1DATOA 
      INTEGER NCM1DBCPA 
      INTEGER NCM1DACPA 
      INTEGER NCM1DBCAA 
      INTEGER NCM1DACAA 
      INTEGER NCM11DLA 
      INTEGER NCM1DVPA 
      INTEGER NCM1DVT1A 
      INTEGER NCM1DVT2A 
      INTEGER NCM1DVQ1A 
      INTEGER NCM1DVQ2A 
      INTEGER NCM1DVO1A 
      INTEGER NCM1DVO2A 
      INTEGER NCM1BCP1A 
      INTEGER NCM1BCP2A 
      INTEGER NCM1BCP3A 
      INTEGER NCM1BCP4A 
      INTEGER NCM1BCP5A 
      INTEGER NCM1BCP6A 
      INTEGER NCM1BCP7A 
      INTEGER NCM1BCP8A 
      INTEGER NCMSCSAT 
      INTEGER NCMSCCNO 
      INTEGER NCMSCPFL 








      INTEGER NCMORNO 
      INTEGER NCMSLNO 
      INTEGER NCMPNAS 
      INTEGER NCMTOS 
      INTEGER NCMVSG 
      INTEGER NCME1LA 
      INTEGER NCME1LO 
      INTEGER NCME1TQ 
      INTEGER NCME1DA 
      INTEGER NCME1TI 
      INTEGER NCME1TS 
      INTEGER NCME1VS 
      INTEGER NCME1BT1 
      INTEGER NCME1BT2 
      INTEGER NCME2LA 
      INTEGER NCME2LO 
      INTEGER NCME2TQ 
      INTEGER NCME2DA 
      INTEGER NCME2TI 
      INTEGER NCME2TS 
      INTEGER NCME2VS 
      INTEGER NCME2BT1 
      INTEGER NCME2BT2 
      INTEGER NCME3LA 
      INTEGER NCME3LO 
      INTEGER NCME3TQ 
      INTEGER NCME3DA 
      INTEGER NCME3TI 
      INTEGER NCME3TS 
      INTEGER NCME3VS 
      INTEGER NCME3BT1 
      INTEGER NCME3BT2 
      INTEGER NCM11DSS 
      INTEGER NCM11DLS 
      INTEGER NCMSSMST 
      INTEGER NCM1DSTQ 
      INTEGER NCM1DNIT 
      INTEGER NCM1DFIN 
      INTEGER NCMIES 
      INTEGER NCMSSISI 
      INTEGER NCM1DERR 
      INTEGER NCMSSERR 
      INTEGER NCM1DREP 
      INTEGER NCM1DREW 
      INTEGER NCM1DREC 
      INTEGER NCMIEREP 
      INTEGER NCMIEREW 
      INTEGER NCMIEREC 
      INTEGER NCM1BPS 
      INTEGER NCM1BSTS 
      INTEGER NCM1B2TS 
      INTEGER NCM1B2QS 
      INTEGER NCM1BPWS 
      INTEGER NCM1BCLS 
      INTEGER NCM1BSUS 
      INTEGER NCM1BSVS 
      INTEGER NCM1A2QS 
      INTEGER NCM1APWS 
      INTEGER NCM1ACLS 
      INTEGER NCM1ASWS 
      INTEGER NCMSIPWS 
      INTEGER NCMSICLS 
      INTEGER NCMSISWS 
      INTEGER NCM1DVPS 
      INTEGER NCM1DVBT 
      INTEGER NCM1DVAT 
      INTEGER NCM1DVBQ 
      INTEGER NCM1DVAQ 
      INTEGER NCM1DVBC 
      INTEGER NCM1DVAC 

!-----------------------------------------------------------------------

!     OPTIONAL (OBS./CODE TYPE DEPENDENT) PART PACKED INFO FORMAT:

!     SYNOP/AIREP/SATOB/DRIBU/TEMP/PILOT/SATEM/PAOB/SCATT./R.RADIANCE

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NECINS    NCMITBP      I     INST. TYPE BIT POS.
!               NCMITOC      I     INST. TYPE BITS OCC.

!     AIREP

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NECINS    NPHFLBP      I     FLIGHT PHASE BIT POS.
!               NPHFLOC      I     FLIGHT PHASE BITS OCC.

!     SATOB

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NECINS    NSBI1BP      I     I1 PARM. BIT POS.
!               NSBI1OC      I     I1 PARM. BITS OCC.
!               NSBI2BP      I     I2 PARM. BIT POS.
!               NSBI2OC      I     I2 PARM. BITS OCC.

!     DRIBU

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NECINS    NDK2BP       I     K2 PARM. BIT POS.
!               NDK2OC       I     K2 PARM. BITS OCC.
!               NDK3BP       I     K3 PARM. BIT POS.
!               NDK3OC       I     K3 PARM. BITS OCC.
!               NDK4BP       I     K4 PARM. BIT POS.
!               NDK4OC       I     K4 PARM. BITS OCC.

!     PILOT

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NECINS    NPIA4BP      I     A4 PARM. BIT POS.
!               NPIA4OC      I     A4 PARM. BITS OCC.

!     SATEM

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NECINS    NSMI3BP      I     I3 PARM. BIT POS.
!               NSMI3OC      I     I3 PARM. BITS OCC.
!               NSMI2BP      I     I2I2 PARM. BIT POS.
!               NSMI2OC      I     I2I2 PARM. BITS OCC.
!               NSMI4BP      I     I4 PARM. BIT POS.
!               NSMI4OC      I     I4 PARM. BITS OCC.
!               NSMI1BP      I     I1 PARM. BIT POS.
!               NSMI1OC      I     I1 PARM. BITS OCC.
!               NTOAABP      I     A PARM. BIT POS.
!               NTOAAOC      I     A PARM. BITS OCC.
!               NTOBBBP      I     B PARM. BIT POS.
!               NTOBBOC      I     B PARM. BITS OCC.
!               NTOCCBP      I     C PARM. BIT POS.
!               NTOCCOC      I     C PARM. BITS OCC.
!               NTOVVBP      I     V PARM. BIT POS.
!               NTOVVOC      I     V PARM. BITS OCC.
!               NTOWWBP      I     W PARM. BIT POS.
!               NTOWWOC      I     W PARM. BITS OCC.
!               NTOXXBP      I     X PARM. BIT POS.
!               NTOXXOC      I     X PARM. BITS OCC.
!               NTOYYBP      I     Y PARM. BIT POS.
!               NTOYYOC      I     Y PARM. BITS OCC.
!               NTOZZBP      I     Z PARM. BIT POS.
!               NTOZZOC      I     Z PARM. BITS OCC.

      INTEGER NCMITBP(JPMXOCT,JPMXOTP) 
      INTEGER NCMITOC(JPMXOCT,JPMXOTP) 
      INTEGER NPHFLBP(JPMXOCT) 
      INTEGER NPHFLOC(JPMXOCT) 
      INTEGER NSBI1BP(JPMXOCT) 
      INTEGER NSBI1OC(JPMXOCT) 
      INTEGER NSBI2BP(JPMXOCT) 
      INTEGER NSBI2OC(JPMXOCT) 
      INTEGER NDK2BP(JPMXOCT) 
      INTEGER NDK2OC(JPMXOCT) 
      INTEGER NDK3BP(JPMXOCT) 
      INTEGER NDK3OC(JPMXOCT) 
      INTEGER NDK4BP(JPMXOCT) 
      INTEGER NDK4OC(JPMXOCT) 
      INTEGER NPIA4BP(JPMXOCT) 
      INTEGER NPIA4OC(JPMXOCT) 
      INTEGER NSMI3BP(JPMXOCT) 
      INTEGER NSMI3OC(JPMXOCT) 
      INTEGER NSMI2BP(JPMXOCT) 
      INTEGER NSMI2OC(JPMXOCT) 
      INTEGER NSMI4BP(JPMXOCT) 
      INTEGER NSMI4OC(JPMXOCT) 
      INTEGER NSMI1BP(JPMXOCT) 
      INTEGER NSMI1OC(JPMXOCT) 
      INTEGER NTOAABP(JPMXOCT) 
      INTEGER NTOAAOC(JPMXOCT) 
      INTEGER NTOBBBP(JPMXOCT) 
      INTEGER NTOBBOC(JPMXOCT) 
      INTEGER NTOCCBP(JPMXOCT) 
      INTEGER NTOCCOC(JPMXOCT) 
      INTEGER NTOVVBP(JPMXOCT) 
      INTEGER NTOVVOC(JPMXOCT) 
      INTEGER NTOWWBP(JPMXOCT) 
      INTEGER NTOWWOC(JPMXOCT) 
      INTEGER NTOXXBP(JPMXOCT) 
      INTEGER NTOXXOC(JPMXOCT) 
      INTEGER NTOYYBP(JPMXOCT) 
      INTEGER NTOYYOC(JPMXOCT) 
      INTEGER NTOZZBP(JPMXOCT) 
      INTEGER NTOZZOC(JPMXOCT) 











!-----------------------------------------------------------------------

      END MODULE YOMCMHDR
