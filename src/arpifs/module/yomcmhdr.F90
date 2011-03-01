MODULE YOMCMHDR

USE PARKIND1 , ONLY : JPIM
USE PARCMA   , ONLY : JPMXOCT, JPMXOTP

IMPLICIT NONE

SAVE

!*    COMDECK YOMCMHDR - CMA HEADER FORMAT

!        D. VASILJEVIC     ECMWF   08/09/1994

!**   MODIFICATIONS
!     -------------
!     Niels Bormann        22/06/2001 : Added coldest cluster temp for satob
!     Lueder v. Bremen     01/05/2003 : Added channel frequencies and zenith
!                                       angle for satob

!*     YOMCMHF - FIXED PART CMA HEADER FORMAT

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     SELF-DEF. 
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
!        24     NCMRST       IP    REPORT'S STATUS
!        25     NCMREV1      IP    REPORT'S EVENTS (PART 1)

!        30     NCMSID       I     STATION ID (CHARACTER NO. 1)

!        38     NCMLAT       R     LATITUDE
!        39     NCMLON       R     LONGITUDE
!        40     NCMALT       R     ALTITUDE

INTEGER(KIND=JPIM) :: NCMRLN            ! LENGTH ignore:this@please
INTEGER(KIND=JPIM) :: NCMIRLN           ! LENGTH ignore:this@please
INTEGER(KIND=JPIM) :: NCMHLN            ! LENGTH ignore:this@please
INTEGER(KIND=JPIM) :: NCMIHLN           ! LENGTH ignore:this@please
INTEGER(KIND=JPIM) :: NCMHFLN           ! LENGTH ignore:this@please
INTEGER(KIND=JPIM) :: NCMFHILN          ! LENGTH ignore:this@please
INTEGER(KIND=JPIM) :: NCMFHCLN          ! LENGTH ignore:this@please
INTEGER(KIND=JPIM) :: NCMOHILN          ! LENGTH ignore:this@please
INTEGER(KIND=JPIM) :: NCMBLN            ! LENGTH ignore:this@please
INTEGER(KIND=JPIM) :: NCMBILN           ! LENGTH ignore:this@please
INTEGER(KIND=JPIM) :: NCMBFL            ! LENGTH ignore:this@please
INTEGER(KIND=JPIM) :: NCMBFIL           ! LENGTH ignore:this@please
INTEGER(KIND=JPIM) :: NCMBRL            ! LENGTH ignore:this@please
INTEGER(KIND=JPIM) :: NCMBRIL           ! LENGTH ignore:this@please
INTEGER(KIND=JPIM) :: NCMBTL            ! LENGTH ignore:this@please
INTEGER(KIND=JPIM) :: NCMBTIL           ! LENGTH ignore:this@please
INTEGER(KIND=JPIM) :: NCMONM            ! ROBHDR int:seqno@hdr
INTEGER(KIND=JPIM) :: NCMOTP            ! ROBHDR pk5int:obstype@hdr
INTEGER(KIND=JPIM) :: NCMOCH            ! ROBHDR OBSCHAR_t:obschar@hdr
INTEGER(KIND=JPIM) :: NCMDAT            ! ROBHDR YYYYMMDD:date@hdr
INTEGER(KIND=JPIM) :: NCMETM            ! ROBHDR HHMMSS:time@hdr
INTEGER(KIND=JPIM) :: NCMNLV            ! OMIT_MOBHDR pk5int:nlev@hdr
INTEGER(KIND=JPIM) :: NCMRST            ! ROBHDR STATUS_t:status@hdr
INTEGER(KIND=JPIM) :: NCMREV1           ! ROBHDR REPORT_EVENT1_t:event1@hdr
INTEGER(KIND=JPIM) :: NCMSID            ! ROBHDR string:statid@hdr
INTEGER(KIND=JPIM) :: NCMLAT            ! ROBHDR real8:lat@hdr
INTEGER(KIND=JPIM) :: NCMLON            ! ROBHDR real8:lon@hdr
INTEGER(KIND=JPIM) :: NCMALT            ! ROBHDR pk9real:stalt@hdr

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

INTEGER(KIND=JPIM) :: NCDTBP
INTEGER(KIND=JPIM) :: NCDTOC ! BITMAP bit9:codetype@OBSCHAR_t
INTEGER(KIND=JPIM) :: NINSTBP
INTEGER(KIND=JPIM) :: NINSTOC ! BITMAP bit10:instype@OBSCHAR_t
INTEGER(KIND=JPIM) :: NRETTBP
INTEGER(KIND=JPIM) :: NRETTOC ! BITMAP bit6:retrtype@OBSCHAR_t
INTEGER(KIND=JPIM) :: NARETBP
INTEGER(KIND=JPIM) :: NARETOC ! BITMAP bit6:geoarea@OBSCHAR_t
INTEGER(KIND=JPIM) :: NYYOFF
INTEGER(KIND=JPIM) :: NMMOFF
INTEGER(KIND=JPIM) :: NDDOFF
INTEGER(KIND=JPIM) :: NHHOFF
INTEGER(KIND=JPIM) :: NMIOFF
INTEGER(KIND=JPIM) :: NSSOFF
INTEGER(KIND=JPIM) :: NLTFLBP
INTEGER(KIND=JPIM) :: NLTFLOC ! BITMAP bit6:lat@REPORT_RDBFLAG_t
INTEGER(KIND=JPIM) :: NLNFLBP
INTEGER(KIND=JPIM) :: NLNFLOC ! BITMAP bit6:lon@REPORT_RDBFLAG_t
INTEGER(KIND=JPIM) :: NDTFLBP
INTEGER(KIND=JPIM) :: NDTFLOC ! BITMAP bit6:date@REPORT_RDBFLAG_t
INTEGER(KIND=JPIM) :: NTMFLBP
INTEGER(KIND=JPIM) :: NTMFLOC ! BITMAP bit6:time@REPORT_RDBFLAG_t
INTEGER(KIND=JPIM) :: NALFLBP
INTEGER(KIND=JPIM) :: NALFLOC ! BITMAP bit6:stalt@REPORT_RDBFLAG_t
INTEGER(KIND=JPIM) :: NHMSBP
INTEGER(KIND=JPIM) :: NHMSOC ! BITMAP merge_bit1:humon@REPORT_RDBFLAG_t
INTEGER(KIND=JPIM) :: NQCSBP
INTEGER(KIND=JPIM) :: NQCSOC ! BITMAP merge_bit1:QCsub@REPORT_RDBFLAG_t
INTEGER(KIND=JPIM) :: NORFBP
INTEGER(KIND=JPIM) :: NORFOC ! BITMAP merge_bit1:override@REPORT_RDBFLAG_t
INTEGER(KIND=JPIM) :: NFLGBP
INTEGER(KIND=JPIM) :: NFLGOC ! BITMAP merge_bit2:flag@REPORT_RDBFLAG_t
INTEGER(KIND=JPIM) :: NHFSBP
INTEGER(KIND=JPIM) :: NHFSOC ! BITMAP merge_bit1:HQC_flag@REPORT_RDBFLAG_t
INTEGER(KIND=JPIM) :: NCMRACBP
INTEGER(KIND=JPIM) :: NCMRACOC ! BITMAP bit1:active@STATUS_t
INTEGER(KIND=JPIM) :: NCMRPABP
INTEGER(KIND=JPIM) :: NCMRPAOC ! BITMAP bit1:passive@STATUS_t
INTEGER(KIND=JPIM) :: NCMRREBP
INTEGER(KIND=JPIM) :: NCMRREOC ! BITMAP bit1:rejected@STATUS_t
INTEGER(KIND=JPIM) :: NCMRBLBP
INTEGER(KIND=JPIM) :: NCMRBLOC ! BITMAP bit1:blacklisted@STATUS_t

!-----------------------------------------------------------------------

!     OPTIONAL (OBS./CODE TYPE DEPENDENT) PART:

!     SYNOP/AIREP/DRIBU/SATOB/TEMP/PILOT/SATEM/PAOB/SCATT./R.RAD.

!     SATEM (TOVS RADIANCES)

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------

!             1D VAR SINGLE LEVEL VARIABLES
!               NCM11DS      I     BEGINNING OF 1D VAR SIN. LEVEL SEC.

!             REPEATED FOR 1D VAR LEVELS
!               NCM11DL      I     BEGINNING OF 1D VAR RET VAR. SECT.

INTEGER(KIND=JPIM) :: NCM11DS           ! LENGTH ignore:this@please
INTEGER(KIND=JPIM) :: NCM11DL           ! LENGTH ignore:this@please

!-----------------------------------------------------------------------

!     OPTIONAL (OBS./CODE TYPE DEPENDENT) PART PACKED INFO FORMAT:

!     SYNOP/AIREP/SATOB/DRIBU/TEMP/PILOT/SATEM/PAOB/SCATT./R.RADIANCE

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMINS    NCMITBP      I     INST. TYPE BIT POS.
!               NCMITOC      I     INST. TYPE BITS OCC.

!     AIREP

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMINS    NPHFLBP      I     FLIGHT PHASE BIT POS.
!               NPHFLOC      I     FLIGHT PHASE BITS OCC.

!     SATOB

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMINS    NSBI1BP      I     I1 PARM. BIT POS.
!               NSBI1OC      I     I1 PARM. BITS OCC.
!               NSBI2BP      I     I2 PARM. BIT POS.
!               NSBI2OC      I     I2 PARM. BITS OCC.

!     DRIBU

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMINS    NDK2BP       I     K2 PARM. BIT POS.
!               NDK2OC       I     K2 PARM. BITS OCC.
!               NDK3BP       I     K3 PARM. BIT POS.
!               NDK3OC       I     K3 PARM. BITS OCC.
!               NDK4BP       I     K4 PARM. BIT POS.
!               NDK4OC       I     K4 PARM. BITS OCC.

!     PILOT

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMINS    NPIA4BP      I     A4 PARM. BIT POS.
!               NPIA4OC      I     A4 PARM. BITS OCC.

!     SATEM

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMINS    NSMI3BP      I     I3 PARM. BIT POS.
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

INTEGER(KIND=JPIM) :: NCMITBP(JPMXOCT,JPMXOTP)
INTEGER(KIND=JPIM) :: NCMITOC(JPMXOCT,JPMXOTP) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NPHFLBP(JPMXOCT)
INTEGER(KIND=JPIM) :: NPHFLOC(JPMXOCT) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NSBI1BP(JPMXOCT)
INTEGER(KIND=JPIM) :: NSBI1OC(JPMXOCT) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NSBI2BP(JPMXOCT)
INTEGER(KIND=JPIM) :: NSBI2OC(JPMXOCT) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NDK2BP(JPMXOCT)
INTEGER(KIND=JPIM) :: NDK2OC(JPMXOCT) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NDK3BP(JPMXOCT)
INTEGER(KIND=JPIM) :: NDK3OC(JPMXOCT) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NDK4BP(JPMXOCT)
INTEGER(KIND=JPIM) :: NDK4OC(JPMXOCT) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NPIA4BP(JPMXOCT)
INTEGER(KIND=JPIM) :: NPIA4OC(JPMXOCT) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NSMI3BP(JPMXOCT)
INTEGER(KIND=JPIM) :: NSMI3OC(JPMXOCT) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NSMI2BP(JPMXOCT)
INTEGER(KIND=JPIM) :: NSMI2OC(JPMXOCT) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NSMI4BP(JPMXOCT)
INTEGER(KIND=JPIM) :: NSMI4OC(JPMXOCT) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NSMI1BP(JPMXOCT)
INTEGER(KIND=JPIM) :: NSMI1OC(JPMXOCT) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NTOAABP(JPMXOCT)
INTEGER(KIND=JPIM) :: NTOAAOC(JPMXOCT) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NTOBBBP(JPMXOCT)
INTEGER(KIND=JPIM) :: NTOBBOC(JPMXOCT) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NTOCCBP(JPMXOCT)
INTEGER(KIND=JPIM) :: NTOCCOC(JPMXOCT) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NTOVVBP(JPMXOCT)
INTEGER(KIND=JPIM) :: NTOVVOC(JPMXOCT) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NTOWWBP(JPMXOCT)
INTEGER(KIND=JPIM) :: NTOWWOC(JPMXOCT) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NTOXXBP(JPMXOCT)
INTEGER(KIND=JPIM) :: NTOXXOC(JPMXOCT) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NTOYYBP(JPMXOCT)
INTEGER(KIND=JPIM) :: NTOYYOC(JPMXOCT) ! BITMAP bit:@
INTEGER(KIND=JPIM) :: NTOZZBP(JPMXOCT)
INTEGER(KIND=JPIM) :: NTOZZOC(JPMXOCT) ! BITMAP bit:@

!ODB pk9int:procid@index AS ROBHDR
!ODB pk9int:target@index AS ROBHDR
!ODB pk9int:kset@index AS ROBHDR
!ODB pk9int:tslot@index AS ROBHDR
!ODB pk9int:abnob@index AS ROBHDR

!ODB LINK index TO hdr
!ODB LINK hdr TO body
!ODB LINK hdr TO update
!ODB LINK hdr TO errstat

!ODB LINK hdr TO sat
!----ODB string:satid@sat AS SATHDR

!ODB LINK sat TO atovs
!ODB LINK sat TO rtovs
!ODB LINK sat TO ssmi
!ODB LINK sat TO scatt
!ODB LINK sat TO satob

!----ODB LINK sat TO atovs_pred IN CCMA

!---ODB LINK atovs TO atovs_body
!ODB LINK atovs TO atovs_pred

!ODB LINK rtovs TO rtovs_slev
!ODB LINK rtovs TO rtovs_mlev
!ODB LINK rtovs TO rtovs_pred
!ODB LINK rtovs TO rtovs_body

!ODB LINK ssmi TO ssmi_slev
!ODB LINK ssmi TO ssmi_mlev
!ODB LINK ssmi TO ssmi_body

!ODB LINK scatt TO scatt_body

!-----------------------------------------------------------------------

END MODULE YOMCMHDR
