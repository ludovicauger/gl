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

      INTEGER NCMFHL            ! L
      INTEGER NCMFIHL           ! L
      INTEGER NCMFCHL           ! L
      INTEGER NCMFRHL           ! L
      INTEGER NCMRLN            ! L
      INTEGER NCMIRLN           ! L
      INTEGER NCMHLN            ! L
      INTEGER NCMIHLN           ! L
      INTEGER NCMHFLN           ! L
      INTEGER NCMFHILN          ! L
      INTEGER NCMFHCLN          ! L
      INTEGER NCMOHILN          ! L
      INTEGER NCMBLN            ! L
      INTEGER NCMBILN           ! L
      INTEGER NCMBFL            ! L
      INTEGER NCMBFIL           ! L
      INTEGER NCMBRL            ! L
      INTEGER NCMBRIL           ! L
      INTEGER NCMBTL            ! L
      INTEGER NCMBTIL           ! L
      INTEGER NCMONM            ! I
      INTEGER NCMOTP            ! I
      INTEGER NCMOCH            ! B
      INTEGER NCMDAT            ! I
      INTEGER NCMETM            ! I
      INTEGER NCMNLV            ! I
      INTEGER NCMRFL            ! B
      INTEGER NCMRST            ! B
      INTEGER NCMREV1           ! B
      INTEGER NCMRBLE           ! B
      INTEGER NCMBOX            ! I
      INTEGER NCMSTD            ! I
      INTEGER NCMSID            ! C
      INTEGER NCMSID2           ! C
      INTEGER NCMSID3           ! C
      INTEGER NCMSID4           ! C
      INTEGER NCMSID5           ! C
      INTEGER NCMSID6           ! C
      INTEGER NCMSID7           ! C
      INTEGER NCMSID8           ! C
      INTEGER NCMLAT            ! R
      INTEGER NCMLON            ! R
      INTEGER NCMALT            ! R
      INTEGER NCMMOR            ! R
      INTEGER NCMTLA            ! R
      INTEGER NCMTLO            ! R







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
!               NCM1BCP9     I     PREDICTOR 9
!               NCM1BCP10    I     PREDICTOR 10
!               NCM1BCP11    I     PREDICTOR 11
!               NCM1BCP12    I     PREDICTOR 12
!               NCM1BCP13    I     PREDICTOR 13
!               NCM1BCP14    I     PREDICTOR 14
!               NCM1BCP15    I     PREDICTOR 15
!               NCM1BCP16    I     PREDICTOR 16

!     SATEM (LEVEL-1C RADIANCES)

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NCMSSIA      I     SATELLITE SENSOR INDICATOR
!               NCMSCLA      I     SCAN LINE NUMBER                   
!               NCMFOVA      I     FIELD OF VIEW NUMBER               
!               NCMSTHA      I     HEIGHT OF STATION         
!               NCMSAZA      I     SATELLITE ZENITH ANGLE 
!               NCMSABA      I     BEARING OR AZIMUTH
!               NCMSOZA      I     SOLAR ZENITH ANGLE     
!               NCMSOBA      I     SOLAR AZIMUTH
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
!               NCM1BCP9A    I     PREDICTOR 9
!               NCM1BCP10A    I     PREDICTOR 10
!               NCM1BCP11A    I     PREDICTOR 11
!               NCM1BCP12A    I     PREDICTOR 12
!               NCM1BCP13A    I     PREDICTOR 13
!               NCM1BCP14A    I     PREDICTOR 14
!               NCM1BCP15A    I     PREDICTOR 15
!               NCM1BCP16A    I     PREDICTOR 16

!     SATEM (SSMI/TRMM)

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NCMORNO      I     ORBIT NO.
!               NCMSLNO      I     SCAN LINE NO.
!               NCMPNAS      I     POSITION NUMBER ALONG SCAN
!               NCMTOS       I     TYPE OF SURFACE
!               NCMVSG       I     VERTICAL SIGNIFICANCE
!               NCMZAN       I     ZENITH ANGLE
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

!             1D VAR SSMI/TRMM RELATED VARIABLES
!               NCMSSMST     I     SSMI/TRMM SURFACE TYPE   
!               NCM1DSTQ     I     SURFACE TYPE QC
!               NCM1DNIT     I     NO. OF ITERATIONS FOR CONVERGENCE
!               NCM1DFIN     I     FAILURE INDICATOR
!               NCMIES       I     1D VAR ESTIMATE OF SCATTERING
!               NCMSSISI     I     SSMI/TRMM INDEPENDENT SCATTERING INDEX
!               NCM1DERR     I     1D VAR ESTIMATE OF RAIN RATE (MM/H)
!               NCMSSERR     I     SSMI/TRMM INDEPENDENT ESTIMATE OF RAIN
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

      INTEGER NCMOHL(JPMXOCT,JPMXOTP)  ! L
      INTEGER NCMOHIL(JPMXOCT,JPMXOTP) ! L
      INTEGER NCMINS(JPMXOCT,JPMXOTP)  ! I
      INTEGER NCMREV2(JPMXOCT,JPMXOTP) ! B
      INTEGER NCMMOPR(JPMXOCT,JPMXOTP) ! I
      INTEGER NCMSBCMM          ! R
      INTEGER NCMSBIUP          ! R
      INTEGER NCMSBDPT          ! R
      INTEGER NCMSBQI1          ! R
      INTEGER NCMSBQI2          ! R
      INTEGER NCMSBQI3          ! R
      INTEGER NCMSOE            ! R
      INTEGER NCMCHU            ! R
      INTEGER NCMDPT            ! R
      INTEGER NCMSLC            ! R
      INTEGER NCMVS1            ! R
      INTEGER NCMOZO            ! R
      INTEGER NCMVS2            ! R
      INTEGER NCMPP1            ! R
      INTEGER NCMCLC            ! R
      INTEGER NCMVS3            ! R
      INTEGER NCMLSQ            ! R
      INTEGER NCMHLS            ! R
      INTEGER NCMSKT            ! R
      INTEGER NCMPP2            ! R
      INTEGER NCMVS4            ! R
      INTEGER NCM1DIT           ! R
      INTEGER NCM1DER           ! R
      INTEGER NCM1DCU           ! R
      INTEGER NCM1DCU1          ! R
      INTEGER NCM1DPF           ! R
      INTEGER NCM11DIN          ! R
      INTEGER NCM11DFI          ! R
      INTEGER NCM11DS           ! R
      INTEGER NCM1DBP           ! R
      INTEGER NCM1DAP           ! R
      INTEGER NCM1DBST          ! R
      INTEGER NCM1DAST          ! R
      INTEGER NCM1DB2T          ! R
      INTEGER NCM1DA2T          ! R
      INTEGER NCM1DB2Q          ! R
      INTEGER NCM1DA2Q          ! R
      INTEGER NCM1DBME          ! R
      INTEGER NCM1DAME          ! R
      INTEGER NCM1DBTO          ! R
      INTEGER NCM1DATO          ! R
      INTEGER NCM1DBCP          ! R
      INTEGER NCM1DACP          ! R
      INTEGER NCM1DBCA          ! R
      INTEGER NCM1DACA          ! R
      INTEGER NCM11DL           ! R
      INTEGER NCM1DVP           ! R
      INTEGER NCM1DVT1          ! R
      INTEGER NCM1DVT2          ! R
      INTEGER NCM1DVQ1          ! R
      INTEGER NCM1DVQ2          ! R
      INTEGER NCM1DVO1          ! R
      INTEGER NCM1DVO2          ! R
      INTEGER NCM1BCP1          ! R
      INTEGER NCM1BCP2          ! R
      INTEGER NCM1BCP3          ! R
      INTEGER NCM1BCP4          ! R
      INTEGER NCM1BCP5          ! R
      INTEGER NCM1BCP6          ! R
      INTEGER NCM1BCP7          ! R
      INTEGER NCM1BCP8          ! R
      INTEGER NCM1BCP9          ! R
      INTEGER NCM1BCP10         ! R
      INTEGER NCM1BCP11         ! R
      INTEGER NCM1BCP12         ! R
      INTEGER NCM1BCP13         ! R
      INTEGER NCM1BCP14         ! R
      INTEGER NCM1BCP15         ! R
      INTEGER NCM1BCP16         ! R
      INTEGER NCMSSIA           ! R
      INTEGER NCMSCLA           ! R
      INTEGER NCMFOVA           ! R
      INTEGER NCMSTHA           ! R
      INTEGER NCMSAZA           ! R
      INTEGER NCMSABA           ! R
      INTEGER NCMSOZA           ! R
      INTEGER NCMSOBA           ! R
      INTEGER NCMCLCA           ! R
      INTEGER NCMVS3A           ! R
      INTEGER NCMLSQA           ! R
      INTEGER NCMHLSA           ! R
      INTEGER NCMSKTA           ! R
      INTEGER NCMPP2A           ! R
      INTEGER NCMVS4A           ! R
      INTEGER NCM1DITA          ! R
      INTEGER NCM1DERA          ! R
      INTEGER NCM1DCUA          ! R
      INTEGER NCM1DCU1A         ! R
      INTEGER NCM1DPFA          ! R
      INTEGER NCM11DINA         ! R
      INTEGER NCM11DFIA         ! R
      INTEGER NCM11DSA          ! R
      INTEGER NCM1DBPA          ! R
      INTEGER NCM1DAPA          ! R
      INTEGER NCM1DBSTA         ! R
      INTEGER NCM1DASTA         ! R
      INTEGER NCM1DB2TA         ! R
      INTEGER NCM1DA2TA         ! R
      INTEGER NCM1DB2QA         ! R
      INTEGER NCM1DA2QA         ! R
      INTEGER NCM1DBMEA         ! R
      INTEGER NCM1DAMEA         ! R
      INTEGER NCM1DBTOA         ! R
      INTEGER NCM1DATOA         ! R
      INTEGER NCM1DBCPA         ! R
      INTEGER NCM1DACPA         ! R
      INTEGER NCM1DBCAA         ! R
      INTEGER NCM1DACAA         ! R
      INTEGER NCM11DLA          ! R
      INTEGER NCM1DVPA          ! R
      INTEGER NCM1DVT1A         ! R
      INTEGER NCM1DVT2A         ! R
      INTEGER NCM1DVQ1A         ! R
      INTEGER NCM1DVQ2A         ! R
      INTEGER NCM1DVO1A         ! R
      INTEGER NCM1DVO2A         ! R
      INTEGER NCM1BCP1A         ! R
      INTEGER NCM1BCP2A         ! R
      INTEGER NCM1BCP3A         ! R
      INTEGER NCM1BCP4A         ! R
      INTEGER NCM1BCP5A         ! R
      INTEGER NCM1BCP6A         ! R
      INTEGER NCM1BCP7A         ! R
      INTEGER NCM1BCP8A         ! R
      INTEGER NCM1BCP9A         ! R
      INTEGER NCM1BCP10A        ! R
      INTEGER NCM1BCP11A        ! R
      INTEGER NCM1BCP12A        ! R
      INTEGER NCM1BCP13A        ! R
      INTEGER NCM1BCP14A        ! R
      INTEGER NCM1BCP15A        ! R
      INTEGER NCM1BCP16A        ! R
      INTEGER NCMSCSAT          ! R
      INTEGER NCMSCCNO          ! I
      INTEGER NCMSCPFL          ! B








      INTEGER NCMORNO           ! R
      INTEGER NCMSLNO           ! R
      INTEGER NCMPNAS           ! R
      INTEGER NCMTOS            ! R
      INTEGER NCMVSG            ! R
      INTEGER NCMZAN            ! R
      INTEGER NCME1LA           ! R
      INTEGER NCME1LO           ! R
      INTEGER NCME1TQ           ! R
      INTEGER NCME1DA           ! R
      INTEGER NCME1TI           ! R
      INTEGER NCME1TS           ! R
      INTEGER NCME1VS           ! R
      INTEGER NCME1BT1          ! R
      INTEGER NCME1BT2          ! R
      INTEGER NCME2LA           ! R
      INTEGER NCME2LO           ! R
      INTEGER NCME2TQ           ! R
      INTEGER NCME2DA           ! R
      INTEGER NCME2TI           ! R
      INTEGER NCME2TS           ! R
      INTEGER NCME2VS           ! R
      INTEGER NCME2BT1          ! R
      INTEGER NCME2BT2          ! R
      INTEGER NCME3LA           ! R
      INTEGER NCME3LO           ! R
      INTEGER NCME3TQ           ! R
      INTEGER NCME3DA           ! R
      INTEGER NCME3TI           ! R
      INTEGER NCME3TS           ! R
      INTEGER NCME3VS           ! R
      INTEGER NCME3BT1          ! R
      INTEGER NCME3BT2          ! R
      INTEGER NCM11DSS          ! R
      INTEGER NCM11DLS          ! R
      INTEGER NCMSSMST          ! R
      INTEGER NCM1DSTQ          ! R
      INTEGER NCM1DNIT          ! R
      INTEGER NCM1DFIN          ! R
      INTEGER NCMIES            ! R
      INTEGER NCMSSISI          ! R
      INTEGER NCM1DERR          ! R
      INTEGER NCMSSERR          ! R
      INTEGER NCM1DREP          ! R
      INTEGER NCM1DREW          ! R
      INTEGER NCM1DREC          ! R
      INTEGER NCMIEREP          ! R
      INTEGER NCMIEREW          ! R
      INTEGER NCMIEREC          ! R
      INTEGER NCM1BPS           ! R
      INTEGER NCM1BSTS          ! R
      INTEGER NCM1B2TS          ! R
      INTEGER NCM1B2QS          ! R
      INTEGER NCM1BPWS          ! R
      INTEGER NCM1BCLS          ! R
      INTEGER NCM1BSUS          ! R
      INTEGER NCM1BSVS          ! R
      INTEGER NCM1A2QS          ! R
      INTEGER NCM1APWS          ! R
      INTEGER NCM1ACLS          ! R
      INTEGER NCM1ASWS          ! R
      INTEGER NCMSIPWS          ! R
      INTEGER NCMSICLS          ! R
      INTEGER NCMSISWS          ! R
      INTEGER NCM1DVPS          ! R
      INTEGER NCM1DVBT          ! R
      INTEGER NCM1DVAT          ! R
      INTEGER NCM1DVBQ          ! R
      INTEGER NCM1DVAQ          ! R
      INTEGER NCM1DVBC          ! R
      INTEGER NCM1DVAC          ! R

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
