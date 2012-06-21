MODULE YOMCMBDY

#include "tsmbkind.h"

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

INTEGER_M :: NCMFBL            ! L
INTEGER_M :: NCMFIBL           ! L
INTEGER_M :: NCMFRBL           ! L
INTEGER_M :: NCMVNM            ! I
INTEGER_M :: NCMVCO            ! I
INTEGER_M :: NCMRDFL           ! B
INTEGER_M :: NCMFLG            ! B
INTEGER_M :: NCMDSTA           ! B
INTEGER_M :: NCMDEV1           ! B
INTEGER_M :: NCMDBLE           ! B
INTEGER_M :: NCMESQN           ! I
INTEGER_M :: NCMPPP            ! R
INTEGER_M :: NCMPRL            ! R
INTEGER_M :: NCMVAR            ! R
INTEGER_M :: NCMOMN            ! R
INTEGER_M :: NCMOMF            ! R
INTEGER_M :: NCMFOE            ! R
INTEGER_M :: NCMOER            ! R
INTEGER_M :: NCMRER            ! R
INTEGER_M :: NCMPER            ! R
INTEGER_M :: NCMFGE            ! R
INTEGER_M :: NCMFGC1           ! R
INTEGER_M :: NCMFGC2           ! R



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

INTEGER_M :: NCMBPFBP
INTEGER_M :: NCMBPFOC
INTEGER_M :: NCMBVFBP
INTEGER_M :: NCMBVFOC
INTEGER_M :: NCMBHSBP
INTEGER_M :: NCMBHSOC
INTEGER_M :: NCMBQSBP
INTEGER_M :: NCMBQSOC
INTEGER_M :: NCMBORBP
INTEGER_M :: NCMBOROC
INTEGER_M :: NCMBFLBP
INTEGER_M :: NCMBFLOC
INTEGER_M :: NCMBSHBP
INTEGER_M :: NCMBSHOC
INTEGER_M :: NCMBPABP
INTEGER_M :: NCMBPAOC
INTEGER_M :: NCMBUABP
INTEGER_M :: NCMBUAOC
INTEGER_M :: NCMAFFBP
INTEGER_M :: NCMAFFOC
INTEGER_M :: NCMAGFBP
INTEGER_M :: NCMAGFOC
INTEGER_M :: NCMADFBP
INTEGER_M :: NCMADFOC
INTEGER_M :: NCMAVFBP
INTEGER_M :: NCMAVFOC
INTEGER_M :: NCMABFBP
INTEGER_M :: NCMABFOC
INTEGER_M :: NCMDACBP
INTEGER_M :: NCMDACOC
INTEGER_M :: NCMDPABP
INTEGER_M :: NCMDPAOC
INTEGER_M :: NCMDREBP
INTEGER_M :: NCMDREOC
INTEGER_M :: NCMDBLBP
INTEGER_M :: NCMDBLOC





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

INTEGER_M :: NCMRBLN           ! L
INTEGER_M :: NCMRBIN           ! L
INTEGER_M :: NCMRBRN           ! L
INTEGER_M :: NCMIOM0(JPMXUP)   ! R
INTEGER_M :: NCMIFC1(JPMXUP)   ! R
INTEGER_M :: NCMIFC2(JPMXUP)   ! R
INTEGER_M :: NCMIOMN(JPMXUP)   ! R
INTEGER_M :: NCMIOMSN(JPMXAD,JPMXUP) ! R
INTEGER_M :: NCMRBVC           ! I
INTEGER_M :: NCMRBPIO          ! R
INTEGER_M :: NCMRBOE           ! R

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

!     SATEM (ATOVS; LEVEL 1C/GEOS RADIANCE):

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

INTEGER_M :: NCMTBLN(JPMXOCT,JPMXOTP)  ! L
INTEGER_M :: NCMTBLNI(JPMXOCT,JPMXOTP) ! L
INTEGER_M :: NCMDEV2(JPMXOCT,JPMXOTP)  ! B
INTEGER_M :: NCMSYPC           ! I
INTEGER_M :: NCMTELID          ! I
INTEGER_M :: NCMTETII          ! R
INTEGER_M :: NCMTELTI          ! R
INTEGER_M :: NCMTELNI          ! R
INTEGER_M :: NCMPILID          ! I
INTEGER_M :: NCMPITII          ! R
INTEGER_M :: NCMPILTI          ! R
INTEGER_M :: NCMPILNI          ! R
INTEGER_M :: NCMTORB           ! R
INTEGER_M :: NCM1DVC           ! R
INTEGER_M :: NCMTORDE          ! R
INTEGER_M :: NCMTORBA          ! R
INTEGER_M :: NCM1DVCA          ! R
INTEGER_M :: NCMTORDEA         ! R
INTEGER_M :: NCMSSRB           ! R
INTEGER_M :: NCMS1DVC          ! R
INTEGER_M :: NCMSSRDE          ! R
INTEGER_M :: NCMSSCCF          ! R
INTEGER_M :: NCMSSCBW          ! R
INTEGER_M :: NCMSSANP          ! R
INTEGER_M :: NCMSCBAA          ! R
INTEGER_M :: NCMSCBIA          ! R
INTEGER_M :: NCMSCKP           ! R
INTEGER_M :: NCMSCIRF          ! R
INTEGER_M :: NCMSCIRS          ! R
INTEGER_M :: NCMSCDIS          ! R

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

INTEGER_M :: NTLIDBP
INTEGER_M :: NTLIDOC
INTEGER_M :: NTMWLBP
INTEGER_M :: NTMWLOC
INTEGER_M :: NTTROBP
INTEGER_M :: NTTROOC
INTEGER_M :: NTDPABP
INTEGER_M :: NTDPAOC
INTEGER_M :: NTCPABP
INTEGER_M :: NTCPAOC
INTEGER_M :: NTBPABP
INTEGER_M :: NTBPAOC
INTEGER_M :: NTAPABP
INTEGER_M :: NTAPAOC
INTEGER_M :: NTSURBP
INTEGER_M :: NTSUROC
INTEGER_M :: NTSWLBP
INTEGER_M :: NTSWLOC
INTEGER_M :: NTSTLBP
INTEGER_M :: NTSTLOC
INTEGER_M :: NPLIDBP
INTEGER_M :: NPLIDOC
INTEGER_M :: NPMWLBP
INTEGER_M :: NPMWLOC
INTEGER_M :: NPTROBP
INTEGER_M :: NPTROOC
INTEGER_M :: NPDPABP
INTEGER_M :: NPDPAOC
INTEGER_M :: NPCPABP
INTEGER_M :: NPCPAOC
INTEGER_M :: NPBPABP
INTEGER_M :: NPBPAOC
INTEGER_M :: NPAPABP
INTEGER_M :: NPAPAOC
INTEGER_M :: NPSURBP
INTEGER_M :: NPSUROC
INTEGER_M :: NPSWLBP
INTEGER_M :: NPSWLOC
INTEGER_M :: NPSTLBP
INTEGER_M :: NPSTLOC



!-----------------------------------------------------------------------

END MODULE YOMCMBDY
