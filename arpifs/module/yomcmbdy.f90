      MODULE YOMCMBDY

      USE PARCMA

      IMPLICIT NONE
      SAVE


!*    COMDECK YOMCMBDY - CMA BODY ENTRY FORMAT

!        D. VASILJEVIC     ECMWF   08/09/1994


!*     YOMCMBF - CMA FIXED PART BODY ENTRY FORMAT

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     SELF-DEF. NCMFBL       I     FIXED PART OF BODY ENTRY LENGTH
!         "     NCMFIBL      I     FIXED PART BODY ENTRY INT. SEC. LEN.
!         "     NCMFRBL      I     FIXED PART BODY ENTRY REAL SEC. LEN.

!         1     NCMVNM       I     VARIABLE NUMBER
!         2     NCMVCO       I     VERTICAL COORDINATE TYPE
!         3     NCMRDFL      IP    OBSERVATION FLAGS (RDB)
!         4     NCMFLG       IP    OBSERVATION FLAGS
!         5     NCMDSTA      IP    OBSERVATION STATUS
!         6     NCMDEV1      IP    OBSERVATION EVENTS (PART 1)
!         7     NCMDBLE      IP    OBSERVATION BLACKLIST EVENTS
!         8     NCMESQN      I     ENTRY SQ. NO. 
!         9     NCMPPP       R     VERTICAL COORDINATE REFERENCE 1
!        10     NCMPRL       R     VERTICAL COORDINATE REFERENCE 2
!        11     NCMVAR       R     OBSERVED VARIABLE
!        12     NCMOMN       R     OBSERVED MINUS ANALYSED VALUE
!        13     NCMOMF       R     OBSERVED MINUS FIRST GUESS VALUE
!        14     NCMFOE       R     FINAL OBSERVATION ERROR
!        15     NCMOER       R     OBSERVATION ERROR
!        16     NCMRER       R     REPRESENTATIVENESS ERROR
!        17     NCMPER       R     PERSISTENCE ERROR
!        18     NCMFGE       R     FIRST GUESS ERROR
!        19     NCMFGC1      R     FIRST GUESS CHECK CONSTANT 1
!        20     NCMFGC2      I     FIRST GUESS CHECK CONSTANT 2

      INTEGER NCMFBL            ! L
      INTEGER NCMFIBL           ! L
      INTEGER NCMFRBL           ! L
      INTEGER NCMVNM            ! I
      INTEGER NCMVCO            ! I
      INTEGER NCMRDFL           ! B
      INTEGER NCMFLG            ! B
      INTEGER NCMDSTA           ! B
      INTEGER NCMDEV1           ! B
      INTEGER NCMDBLE           ! B
      INTEGER NCMESQN           ! I
      INTEGER NCMPPP            ! R
      INTEGER NCMPRL            ! R
      INTEGER NCMVAR            ! R
      INTEGER NCMOMN            ! R
      INTEGER NCMOMF            ! R
      INTEGER NCMFOE            ! R
      INTEGER NCMOER            ! R
      INTEGER NCMRER            ! R
      INTEGER NCMPER            ! R
      INTEGER NCMFGE            ! R
      INTEGER NCMFGC1           ! R
      INTEGER NCMFGC2           ! R



!-----------------------------------------------------------------------


!*     YOMCMBFP - CMA FIXED BODY ENTRY PACKED INFO. FORMAT


!     PRESSURE AND VARIABLE (RDB) FLAGS:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMRDFL   NCMBPFBP     I     PRESSURE FLAG BIT POS.
!               NCMBPFOC     I     PRESSURE FLAG BITS OCC.
!               NCMBVFBP     I     VARIABLE FLAG BIT POS.
!               NCMBVFOC     I     VARIABLE FLAG BITS OCC.

!        BOTH PRESSURE AND VARIABLE FLAGS HAVE THE SAME STRUCTURE:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------

!               NCMBHSBP     I     HUMAN MONITOR SUBS. BIT POS.
!               NCMBHSOC     I     HUMAN MONITOR SUBS. BITS OCC.
!               NCMBQSBP     I     Q/C SUBS. BIT POS.
!               NCMBQSOC     I     Q/C SUBS. BITS OCC.
!               NCMBORBP     I     OVER-RIDE FLAG BIT POS.
!               NCMBOROC     I     OVER-RIDE FLAG BITS OCC.
!               NCMBFLBP     I     PARAM. FLAG BIT POS. 
!               NCMBFLOC     I     PARAM. FLAG BITS OCC.
!               NCMBSHBP     I     PARAM. FLAG SET BY H/QC BIT POS.
!               NCMBSHOC     I     PARAM. FLAG SET BY H/QC BITS OCC.
!               NCMBPABP     I     PAR. JUDGED BY PREV. ANAL. BIT POS.
!               NCMBPAOC     I     PAR. JUDGED BY PREV. ANAL. BITS OCC.
!               NCMBUABP     I     PARAM. USED BY PREV. ANAL. BIT POS.
!               NCMBUAOC     I     PARAM. USED BY PREV. ANAL. BITS OCC.

!     ANALYSIS VARIABLE FLAGS:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMFLG    NCMAFFBP     I     FINAL FLAG BIT POS.
!               NCMAFFOC     I     FINAL FLAG BITS OCC.
!               NCMAGFBP     I     FIRST GUESS FLAG BIT POS.
!               NCMAGFOC     I     FIRST GUESS FLAG BITS OCC.
!               NCMADFBP     I     DEPARTURE FLAG BIT POS.
!               NCMADFOC     I     DEPARTURE FLAG BITS OCC.
!               NCMAVFBP     I     VARIATIONAL QUALITY FLAG BIT POS.
!               NCMAVFOC     I     VARIATIONAL QUALITY FLAG BITS OCC.
!               NCMABFBP     I     BLACKLIST FLAG BIT POS.
!               NCMABFOC     I     BLACKLIST FLAG BITS OCC.

!        BOTH PRESSURE AND VARIABLE FLAGS HAVE THE SAME STRUCTURE

!     DATUM STATUS:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMDSTA   NCMDACBP     I     ACTIVE DATUM BIT POS.
!               NCMDACOC     I     ACTIVE DATUM BITS OCC.
!               NCMDPABP     I     PASSIVE DATUM BIT POS.
!               NCMDPAOC     I     PASSIVE DATUM BITS OCC.
!               NCMDREBP     I     REJECTED DATUM BIT POS.
!               NCMDREOC     I     REJECTED DATUM BITS OCC.
!               NCMDBLBP     I     BLACKLISTED DATUM BIT POS.
!               NCMDBLOC     I     BLACKLISTED DATUM BITS OCC.

!     DATUM EVENTS (PART 1):

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMDEV1

!     DATUM BLACKLIST EVENTS:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMDBLE

      INTEGER NCMBPFBP 
      INTEGER NCMBPFOC 
      INTEGER NCMBVFBP 
      INTEGER NCMBVFOC 
      INTEGER NCMBHSBP 
      INTEGER NCMBHSOC 
      INTEGER NCMBQSBP 
      INTEGER NCMBQSOC 
      INTEGER NCMBORBP 
      INTEGER NCMBOROC 
      INTEGER NCMBFLBP 
      INTEGER NCMBFLOC 
      INTEGER NCMBSHBP 
      INTEGER NCMBSHOC 
      INTEGER NCMBPABP 
      INTEGER NCMBPAOC 
      INTEGER NCMBUABP 
      INTEGER NCMBUAOC 
      INTEGER NCMAFFBP 
      INTEGER NCMAFFOC 
      INTEGER NCMAGFBP 
      INTEGER NCMAGFOC 
      INTEGER NCMADFBP 
      INTEGER NCMADFOC 
      INTEGER NCMAVFBP 
      INTEGER NCMAVFOC 
      INTEGER NCMABFBP 
      INTEGER NCMABFOC 
      INTEGER NCMDACBP 
      INTEGER NCMDACOC 
      INTEGER NCMDPABP 
      INTEGER NCMDPAOC 
      INTEGER NCMDREBP 
      INTEGER NCMDREOC 
      INTEGER NCMDBLBP 
      INTEGER NCMDBLOC 





!-----------------------------------------------------------------------


!*     YOMCMBR - CMA RUN DEPENDENT PART BODY ENTRY FORMAT

!     INCREMENTAL RUN (REPEATED FOR NO. OF UPDATES):

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     SELF-DEF. NCMRBLN      I     RUN DEPENDENT PART BODY ENTRY LEN.
!         "     NCMRBIN      I     R. D. BODY ENTRY PART INT. SEC. LEN.
!         "     NCMRBRN      I     R. D. BODY ENTRY PART REAL SEC. LEN.

!               NCMIOM0      R     OBS. MINUS UPD. U INITIAL VALUE
!               NCMIFC1      R     OBS. MINUS UPD. U HIGH RES. VALUE
!               NCMIFC2      R     OBS. MINUS UPD. U LOW RES. VALUE
!               NCMIOMN      R     OBS. MINUS UPD. U FINAL VALUE
!               NCMIOMSN     R     OBS. MINUS UPD. U SIMULATION N VALUE

!     NON-INCREMENTAL RUN:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NCMIOMSN     R     OBS. MINUS UPD. U SIMULATION N VALUE

!     CANARI RUN (french OI):

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NCMRBVC      I     vertical coordonate type
!               NCMRBPIO     R     pressure used in CANARI (Log P)
!               NCMRBOE      R     obs. std dev at bottom layer

      INTEGER NCMRBLN           ! L
      INTEGER NCMRBIN           ! L
      INTEGER NCMRBRN           ! L
      INTEGER NCMIOM0(JPMXUP)   ! R
      INTEGER NCMIFC1(JPMXUP)   ! R
      INTEGER NCMIFC2(JPMXUP)   ! R
      INTEGER NCMIOMN(JPMXUP)   ! R
      INTEGER NCMIOMSN(JPMXAD,JPMXUP) ! R
      INTEGER NCMRBVC           ! I
      INTEGER NCMRBPIO          ! R
      INTEGER NCMRBOE           ! R

!-----------------------------------------------------------------------


!*     YOMCMBRP- CMA RUN DEPENDENT PART PACKED INFO BODY ENTRY
!                      FORMAT

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------

!                            /YOMCMBRP/

!-----------------------------------------------------------------------


!*     YOMCMBT - CMA OPTIONAL (OBS./CODE TYPE DEPENDENT) DEPENDENT
!                      PART BODY ENTRY FORMAT

!     SYNOP/AIREP/DRIBU/SATOB/TEMP/PILOT/SATEM/PAOB/SCATT./R.RAD.

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     SELF-DEF. NCMTBLN      I     OPTIONAL PART BODY ENTRY LENGTHS
!         "     NCMTBLNI     I     OPT. PART BODY ENTRY INT. SEC. LEN.

!               NCMDEV2      I     DATUM EVENTS (PART 2) WORD POS.

!     SYNOP:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NCMSYPC      I     PRESSURE CODE

!     TEMP:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NCMTELID     I     TEMP LEVEL ID.
!               NCMTETII     R     TEMP TIME INCREMENT
!               NCMTELTI     R     TEMP LATITUDE INCREMENT
!               NCMTELNI     R     TEMP LONGITUDE INCREMENT

!     PILOT:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NCMPILID     I     PILOT LEVEL ID.
!               NCMPITII     R     PILOT TIME INCREMENT
!               NCMPILTI     R     PILOT LATITUDE INCREMENT
!               NCMPILNI     R     PILOT LONGITUDE INCREMENT

!     SATEM (TOVS RADIANCE):

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NCMTORB      R     RADIANCE BIAS CORRECTION
!               NCM1DVC      R     1D VAR RADIANCE COST 
!               NCMTORDE     R     RADIANCE DEPARTURE

!     SATEM (ATOVS RADIANCE):

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NCMTORBA     R     RADIANCE BIAS CORRECTION
!               NCM1DVCA     R     1D VAR RADIANCE COST 
!               NCMTORDEA    R     RADIANCE DEPARTURE

!     SATEM (SSMI/TRMM):

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NCMSSRB      R     RADIANCE BIAS CORRECTION
!               NCMS1DVC     R     1D VAR RADIANCE COST 
!               NCMSSRDE     R     RADIANCE DEPARTURE
!               NCMSSCCF     R     CHANNEL CENTRE FREQUENCY
!               NCMSSCBW     R     CHANNEL BAND WIDTH
!               NCMSSANP     R     ANTENNA POLARISATION

!     SCATT.:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NCMSCBAA     R     BEAM AZIMUTH ANGLE
!               NCMSCBIA     R     BEAM INCIDENCE ANGLE
!               NCMSCKP      R     Kp (INSTRUMENT NOISE)
!               NCMSCIRF     R     INVERSION RESID. OF FIRST SOLUTION
!               NCMSCIRS     R     INVERSION RESID. OF SECOND SOLUTION
!               NCMSCDIS     R     DIRECTIONAL SKILL  

      INTEGER NCMTBLN(JPMXOCT,JPMXOTP)  ! L
      INTEGER NCMTBLNI(JPMXOCT,JPMXOTP) ! L
      INTEGER NCMDEV2(JPMXOCT,JPMXOTP)  ! B
      INTEGER NCMSYPC           ! I
      INTEGER NCMTELID          ! I
      INTEGER NCMTETII          ! R
      INTEGER NCMTELTI          ! R
      INTEGER NCMTELNI          ! R
      INTEGER NCMPILID          ! I
      INTEGER NCMPITII          ! R
      INTEGER NCMPILTI          ! R
      INTEGER NCMPILNI          ! R
      INTEGER NCMTORB           ! R
      INTEGER NCM1DVC           ! R
      INTEGER NCMTORDE          ! R
      INTEGER NCMTORBA          ! R
      INTEGER NCM1DVCA          ! R
      INTEGER NCMTORDEA         ! R
      INTEGER NCMSSRB           ! R
      INTEGER NCMS1DVC          ! R
      INTEGER NCMSSRDE          ! R
      INTEGER NCMSSCCF          ! R
      INTEGER NCMSSCBW          ! R
      INTEGER NCMSSANP          ! R
      INTEGER NCMSCBAA          ! R
      INTEGER NCMSCBIA          ! R
      INTEGER NCMSCKP           ! R
      INTEGER NCMSCIRF          ! R
      INTEGER NCMSCIRS          ! R
      INTEGER NCMSCDIS          ! R

!-----------------------------------------------------------------------


!*     YOMCMBTP- CMA OPTIONAL (OBS./CODE TYPE DEPENDENT) DEPENDENT
!                      PART BODY ENTRY PACKED INFO. FORMAT

!     SYNOP/AIREP/SATOB/DRIBU/TEMP/PILOT/SATEM/PAOB/SCATT./R.RADIANCE

!     DATUM EVENTS (PART 2):

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMDEV2

!     TEMP:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMTELID  NTLIDBP      I     TEMP LEV. ID. BIT POS.
!               NTLIDOC      I     TEMP LEV. ID. BITS OCC.

!       STRUCTURE OF THE LEVEL ID IS:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NTMWLBP      I     MAX WIND LEVEL BIT POS.
!               NTMWLOC      I     MAX WIND LEVEL BITS OCC.
!               NTTROBP      I     TROPOPAUSE BIT POS.
!               NTTROOC      I     TROPOPAUSE BITS OCC. 
!               NTDPABP      I     D PART BIT POS.
!               NTDPAOC      I     D PART BITS OCC.
!               NTCPABP      I     C PART BIT POS.
!               NTCPAOC      I     C PART BITS OCC.
!               NTBPABP      I     B PART BIT POS. 
!               NTBPAOC      I     B PART BITS OCC.
!               NTAPABP      I     A PART BIT POS.
!               NTAPAOC      I     A PART BITS OCC.
!               NTSURBP      I     SURFACE LEVEL BIT POS.
!               NTSUROC      I     SURFACE LEVEL BITS OCC.
!               NTSWLBP      I     SIGNIFICANT WIND LEVEL BIT POS.
!               NTSWLOC      I     SIGNIFICANT WIND LEVEL BITS OCC.
!               NTSTLBP      I     SIGNIFICANT TEMPR. LEVEL BIT POS.
!               NTSTLOC      I     SIGNIFICANT TEMPR. LEVEL BITS OCC.

!     PILOT:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NCMPILID  NPLIDBP      I     PILOT LEV. ID. BIT POS.
!               NPLIDOC      I     PILOT LEV. ID. BITS OCC.

!       STRUCTURE OF THE LEVEL ID IS:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NPMWLBP      I     MAX WIND LEVEL BIT POS.
!               NPMWLOC      I     MAX WIND LEVEL BITS OCC.
!               NPTROBP      I     TROPOPAUSE BIT POS.
!               NPTROOC      I     TROPOPAUSE BITS OCC. 
!               NPDPABP      I     D PART BIT POS.
!               NPDPAOC      I     D PART BITS OCC.
!               NPCPABP      I     C PART BIT POS.
!               NPCPAOC      I     C PART BITS OCC.
!               NPBPABP      I     B PART BIT POS. 
!               NPBPAOC      I     B PART BITS OCC.
!               NPAPABP      I     A PART BIT POS.
!               NPAPAOC      I     A PART BITS OCC.
!               NPSURBP      I     SURFACE LEVEL BIT POS.
!               NPSUROC      I     SURFACE LEVEL BITS OCC.
!               NPSWLBP      I     SIGNIFICANT WIND LEVEL BIT POS.
!               NPSWLOC      I     SIGNIFICANT WIND LEVEL BITS OCC.
!               NPSTLBP      I     SIGNIFICANT TEMPR. LEVEL BIT POS.
!               NPSTLOC      I     SIGNIFICANT TEMPR. LEVEL BITS OCC.

      INTEGER NTLIDBP 
      INTEGER NTLIDOC 
      INTEGER NTMWLBP 
      INTEGER NTMWLOC 
      INTEGER NTTROBP 
      INTEGER NTTROOC 
      INTEGER NTDPABP 
      INTEGER NTDPAOC 
      INTEGER NTCPABP 
      INTEGER NTCPAOC 
      INTEGER NTBPABP 
      INTEGER NTBPAOC 
      INTEGER NTAPABP 
      INTEGER NTAPAOC 
      INTEGER NTSURBP 
      INTEGER NTSUROC 
      INTEGER NTSWLBP 
      INTEGER NTSWLOC 
      INTEGER NTSTLBP 
      INTEGER NTSTLOC 
      INTEGER NPLIDBP 
      INTEGER NPLIDOC 
      INTEGER NPMWLBP 
      INTEGER NPMWLOC 
      INTEGER NPTROBP 
      INTEGER NPTROOC 
      INTEGER NPDPABP 
      INTEGER NPDPAOC 
      INTEGER NPCPABP 
      INTEGER NPCPAOC 
      INTEGER NPBPABP 
      INTEGER NPBPAOC 
      INTEGER NPAPABP 
      INTEGER NPAPAOC 
      INTEGER NPSURBP 
      INTEGER NPSUROC 
      INTEGER NPSWLBP 
      INTEGER NPSWLOC 
      INTEGER NPSTLBP 
      INTEGER NPSTLOC 



!-----------------------------------------------------------------------

      END MODULE YOMCMBDY
