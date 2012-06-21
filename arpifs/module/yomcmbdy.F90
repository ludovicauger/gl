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

INTEGER_M :: NCMFBL            ! LENGTH ignore:this@please
INTEGER_M :: NCMFIBL           ! LENGTH ignore:this@please
INTEGER_M :: NCMFRBL           ! LENGTH ignore:this@please
INTEGER_M :: NCMVNM            ! MOBODY pk5int:varno@body
INTEGER_M :: NCMVCO            ! MOBODY pk5int:vertco_type@body
INTEGER_M :: NCMRDFL           ! MOBODY DATUM_RDBFLAG_t:rdbflag@body
INTEGER_M :: NCMFLG            ! MOBODY DATUM_FLAG_t:anflag@body
INTEGER_M :: NCMDSTA           ! MOBODY STATUS_t:status@body
INTEGER_M :: NCMDEV1           ! MOBODY DATUM_EVENT1_t:event1@body
INTEGER_M :: NCMDBLE           ! MOBODY DATUM_BLACKLIST_t:blacklist@body
INTEGER_M :: NCMESQN           ! MOBODY pk5int:entryno@body
INTEGER_M :: NCMPPP            ! ROBODY pk9real:press@body
INTEGER_M :: NCMPRL            ! ROBODY pk9real:press_rl@body
INTEGER_M :: NCMVAR            ! ROBODY real8:obsvalue@body
!ODB pk9real:aux1@body AS ROBODY
INTEGER_M :: NCMOMN            ! ROBODY pk9real:an_depar@update
INTEGER_M :: NCMOMF            ! ROBODY pk9real:fg_depar@update
INTEGER_M :: NCMFOE            ! ROBODY pk9real:final_obs_error@errstat
INTEGER_M :: NCMOER            ! ROBODY pk9real:obs_error@errstat
INTEGER_M :: NCMRER            ! ROBODY pk9real:repres_error@errstat
INTEGER_M :: NCMPER            ! ROBODY pk9real:pers_error@errstat
INTEGER_M :: NCMFGE            ! ROBODY pk9real:fg_error@errstat
INTEGER_M :: NCMFGC1           ! ROBODY pk9real:fg_check_1@update
INTEGER_M :: NCMFGC2           ! ROBODY pk9real:fg_check_2@update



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
INTEGER_M :: NCMBPFOC ! BITMAP bit15:press@DATUM_RDBFLAG_t
INTEGER_M :: NCMBVFBP
INTEGER_M :: NCMBVFOC ! BITMAP bit15:varno@DATUM_RDBFLAG_t
INTEGER_M :: NCMBHSBP
INTEGER_M :: NCMBHSOC ! BITMAP merge_bit1:humon@DATUM_RDBFLAG_t
INTEGER_M :: NCMBQSBP
INTEGER_M :: NCMBQSOC ! BITMAP merge_bit1:QCsub@DATUM_RDBFLAG_t
INTEGER_M :: NCMBORBP
INTEGER_M :: NCMBOROC ! BITMAP merge_bit1:override@DATUM_RDBFLAG_t
INTEGER_M :: NCMBFLBP
INTEGER_M :: NCMBFLOC ! BITMAP merge_bit2:flag@DATUM_RDBFLAG_t
INTEGER_M :: NCMBSHBP
INTEGER_M :: NCMBSHOC ! BITMAP merge_bit1:HQC_flag@DATUM_RDBFLAG_t
INTEGER_M :: NCMBPABP
INTEGER_M :: NCMBPAOC ! BITMAP merge_bit2:judged_prev_an@DATUM_RDBFLAG_t
INTEGER_M :: NCMBUABP
INTEGER_M :: NCMBUAOC ! BITMAP merge_bit1:used_prev_an@DATUM_RDBFLAG_t
INTEGER_M :: NCMAFFBP
INTEGER_M :: NCMAFFOC ! BITMAP bit4:final@DATUM_FLAG_t
INTEGER_M :: NCMAGFBP
INTEGER_M :: NCMAGFOC ! BITMAP bit4:fg@DATUM_FLAG_t
INTEGER_M :: NCMADFBP
INTEGER_M :: NCMADFOC ! BITMAP bit4:depar@DATUM_FLAG_t
INTEGER_M :: NCMAVFBP
INTEGER_M :: NCMAVFOC ! BITMAP bit4:varQC@DATUM_FLAG_t
INTEGER_M :: NCMABFBP
INTEGER_M :: NCMABFOC ! BITMAP bit4:blacklist@DATUM_FLAG_t
INTEGER_M :: NCMDACBP
INTEGER_M :: NCMDACOC ! BITMAP bit1:active@STATUS_t
INTEGER_M :: NCMDPABP
INTEGER_M :: NCMDPAOC ! BITMAP bit1:passive@STATUS_t
INTEGER_M :: NCMDREBP
INTEGER_M :: NCMDREOC ! BITMAP bit1:rejected@STATUS_t
INTEGER_M :: NCMDBLBP
INTEGER_M :: NCMDBLOC ! BITMAP bit1:blacklisted@STATUS_t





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

INTEGER_M :: NCMRBLN           ! LENGTH ignore:this@please
INTEGER_M :: NCMRBIN           ! LENGTH ignore:this@please
INTEGER_M :: NCMRBRN           ! LENGTH ignore:this@please
INTEGER_M :: NCMIOM0(JPMXUP)   ! ROBODY pk9real:initial[$NMXUPD]@update
INTEGER_M :: NCMIFC1(JPMXUP)   ! ROBODY pk9real:hires[$NMXUPD]@update
INTEGER_M :: NCMIFC2(JPMXUP)   ! ROBODY pk9real:lores[$NMXUPD]@update
INTEGER_M :: NCMIOMN(JPMXUP)   ! ROBODY pk9real:final[$NMXUPD]@update
INTEGER_M :: NCMIOMSN(JPMXAD,JPMXUP) ! OMIT_ROBSIM pk9real:value[$JPMXAD*$NMXUPD]@simul
INTEGER_M :: NCMRBVC           ! MOBODY pk9int:mf_vertco_type@update
INTEGER_M :: NCMRBPIO          ! ROBODY pk9real:mf_log_p@update
INTEGER_M :: NCMRBOE           ! ROBODY pk9real:mf_stddev@update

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

!     SATEM (RETRIEVED OZONE LAYERS):

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NCMRO3HEI    R     (TANGENT) HEIGHT

!     SCATT.:

!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!               NCMSCBAA     R     BEAM AZIMUTH ANGLE
!               NCMSCBIA     R     BEAM INCIDENCE ANGLE
!               NCMSCKP      R     Kp (INSTRUMENT NOISE)
!               NCMSCIRF     R     INVERSION RESID. OF FIRST SOLUTION
!               NCMSCIRS     R     INVERSION RESID. OF SECOND SOLUTION
!               NCMSCDIS     R     DIRECTIONAL SKILL  

INTEGER_M :: NCMTBLN(JPMXOCT,JPMXOTP)  ! LENGTH ignore:this@please
INTEGER_M :: NCMTBLNI(JPMXOCT,JPMXOTP) ! LENGTH ignore:this@please
INTEGER_M :: NCMDEV2            &! MOBODY DATUM_EVENT2_t:event2@body     
  &(JPMXOCT,JPMXOTP)
INTEGER_M :: NCMSYPC           ! MOBODY pk9int:ppcode@body
INTEGER_M :: NCMTELID          ! MOBODY LEVEL_t:level@body
INTEGER_M :: NCMTETII          ! OMIT_SATBODY pk9real:time_inc@tempilot_body
INTEGER_M :: NCMTELTI          ! OMIT_SATBODY pk9real:lat_inc@tempilot_body
INTEGER_M :: NCMTELNI          ! OMIT_SATBODY pk9real:lon_inc@tempilot_body
INTEGER_M :: NCMPILID          ! MOBODY LEVEL_t:level@body
INTEGER_M :: NCMPITII          ! OMIT_SATBODY pk9real:time_inc@tempilot_body
INTEGER_M :: NCMPILTI          ! OMIT_SATBODY pk9real:lat_inc@tempilot_body
INTEGER_M :: NCMPILNI          ! OMIT_SATBODY pk9real:lon_inc@tempilot_body
INTEGER_M :: NCMTORB           ! ROBODY pk9real:biascorr@body
INTEGER_M :: NCM1DVC           ! SATBODY pk9real:radcost@rtovs_body
INTEGER_M :: NCMTORDE          ! SATBODY pk9real:depar@rtovs_body
INTEGER_M :: NCMTORBA          ! ROBODY pk9real:biascorr@body
INTEGER_M :: NCM1DVCA          ! OMIT_SATBODY pk9real:radcost@atovs_body
INTEGER_M :: NCMTORDEA         ! OMIT_SATBODY pk9real:depar@atovs_body
INTEGER_M :: NCMSSRB           ! ROBODY pk9real:biascorr@body
INTEGER_M :: NCMS1DVC          ! SATBODY pk9real:radcost@ssmi_body
INTEGER_M :: NCMSSRDE          ! SATBODY pk9real:depar@ssmi_body
INTEGER_M :: NCMSSCCF          ! SATBODY pk9real:frequency@ssmi_body
INTEGER_M :: NCMSSCBW          ! SATBODY pk9real:bandwidth@ssmi_body
INTEGER_M :: NCMSSANP          ! SATBODY pk9real:polarisation@ssmi_body
INTEGER_M :: NCMSCBAA          ! SATBODY pk9real:azimuth@scatt_body
INTEGER_M :: NCMSCBIA          ! SATBODY pk9real:incidence@scatt_body
INTEGER_M :: NCMSCKP           ! SATBODY pk9real:Kp@scatt_body
INTEGER_M :: NCMSCIRF          ! SATBODY pk9real:invresid_1@scatt_body
INTEGER_M :: NCMSCIRS          ! SATBODY pk9real:invresid_2@scatt_body
INTEGER_M :: NCMSCDIS          ! SATBODY pk9real:dirskill@scatt_body
INTEGER_M :: NCMRO3HEI         ! ROBODY  pk9real:aux1@body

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
INTEGER_M :: NTLIDOC ! BITMAP bit9:id@LEVEL_t
INTEGER_M :: NTMWLBP
INTEGER_M :: NTMWLOC ! BITMAP bit1:maxwind@LEVEL_t
INTEGER_M :: NTTROBP
INTEGER_M :: NTTROOC ! BITMAP bit1:tropopause@LEVEL_t
INTEGER_M :: NTDPABP
INTEGER_M :: NTDPAOC ! BITMAP bit1:D_part@LEVEL_t
INTEGER_M :: NTCPABP
INTEGER_M :: NTCPAOC ! BITMAP bit1:C_part@LEVEL_t
INTEGER_M :: NTBPABP
INTEGER_M :: NTBPAOC ! BITMAP bit1:B_part@LEVEL_t
INTEGER_M :: NTAPABP
INTEGER_M :: NTAPAOC ! BITMAP bit1:A_part@LEVEL_t
INTEGER_M :: NTSURBP
INTEGER_M :: NTSUROC ! BITMAP bit1:surface@LEVEL_t
INTEGER_M :: NTSWLBP
INTEGER_M :: NTSWLOC ! BITMAP bit1:signwind@LEVEL_t
INTEGER_M :: NTSTLBP
INTEGER_M :: NTSTLOC ! BITMAP bit1:signtemp@LEVEL_t
INTEGER_M :: NPLIDBP
INTEGER_M :: NPLIDOC ! BITMAP bit9:id@LEVEL_t
INTEGER_M :: NPMWLBP
INTEGER_M :: NPMWLOC ! BITMAP bit1:maxwind@LEVEL_t
INTEGER_M :: NPTROBP
INTEGER_M :: NPTROOC ! BITMAP bit1:tropopause@LEVEL_t
INTEGER_M :: NPDPABP
INTEGER_M :: NPDPAOC ! BITMAP bit1:D_part@LEVEL_t
INTEGER_M :: NPCPABP
INTEGER_M :: NPCPAOC ! BITMAP bit1:C_part@LEVEL_t
INTEGER_M :: NPBPABP
INTEGER_M :: NPBPAOC ! BITMAP bit1:B_part@LEVEL_t
INTEGER_M :: NPAPABP
INTEGER_M :: NPAPAOC ! BITMAP bit1:A_part@LEVEL_t
INTEGER_M :: NPSURBP
INTEGER_M :: NPSUROC ! BITMAP bit1:surface@LEVEL_t
INTEGER_M :: NPSWLBP
INTEGER_M :: NPSWLOC ! BITMAP bit1:signwind@LEVEL_t
INTEGER_M :: NPSTLBP
INTEGER_M :: NPSTLOC ! BITMAP bit1:signtemp@LEVEL_t



!-----------------------------------------------------------------------

END MODULE YOMCMBDY
