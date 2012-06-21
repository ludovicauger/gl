MODULE YOMDB
#include "tsmbkind.h"

USE PARCMA, ONLY : JPMXUP
IMPLICIT NONE
SAVE
PUBLIC
LOGICAL :: LODB = .TRUE.
CHARACTER(LEN=*), PARAMETER :: CLEVELDB = '21R5'
INTEGER_M       , PARAMETER :: MDIDB = 2147483647
INTEGER_M       , PARAMETER :: JPMAXTSLDB = 25
INTEGER_M, PRIVATE :: i
!***  Observational arrays
REAL_B   , ALLOCATABLE :: ROBHDR(:,:)
REAL_B   , POINTER :: SATSLEV(:,:)
REAL_B   , POINTER :: SATPRED(:,:)
REAL_B   , ALLOCATABLE :: SATBODY(:,:)
REAL_B   , ALLOCATABLE, TARGET :: SATHDR(:,:)
INTEGER_M, ALLOCATABLE :: MOBODY(:,:)
INTEGER_M, ALLOCATABLE :: MOBHDR(:,:)
REAL_B   , ALLOCATABLE :: SATMLEV(:,:)
REAL_B   , ALLOCATABLE :: ROBODY(:,:)
!***  For OBS-setup retrievals OBS_BOXES, OBATABS, MKGLOBSTAB, SUOBAREA, ECSET, SMTOV
INTEGER_M, ALLOCATABLE :: MOBSU(:,:)
REAL_B,    ALLOCATABLE :: ROBSU(:,:)
!***  Link between header & body
INTEGER_M, ALLOCATABLE :: MLNKH2B(:)
!***  Link between header & satellite multilevel data
INTEGER_M, ALLOCATABLE :: MLNKH2SAT(:)
!***  DDRs
REAL_B, ALLOCATABLE :: ROBDDR(:,:)
!***  Database handles
INTEGER_M,PARAMETER :: JPMAXSIMDB = 5   ! Max. no. of simultaneously opened DBs
INTEGER_M           :: NUMSIMDB  =  0   ! No. of presently opened DBs
INTEGER_M :: NHANDLEDB(JPMAXSIMDB) = (/( 0, i=1,JPMAXSIMDB)/)
INTEGER_M :: NPOOLSDB(JPMAXSIMDB)  = (/( 0, i=1,JPMAXSIMDB)/)
INTEGER_M :: NACTIVEDB = 0 ! Index to NHANDLEDB() for active DB
CHARACTER(LEN= 20) :: COPENDB(JPMAXSIMDB)   = (/(' ', i=1,JPMAXSIMDB)/)
CHARACTER(LEN= 20) :: CSTATUSDB(JPMAXSIMDB) = (/(' ', i=1,JPMAXSIMDB)/)
CHARACTER(LEN= 20) :: CACTIVEDB   = ' ' ! Say 'BUFRBASE', 'ECMA' or 'CCMA'
!***  Miscellaneous
CHARACTER(LEN=128) :: CACTIVERETR = ' ' ! Active retrieval name
LOGICAL :: L_DEBUG   = .FALSE.
LOGICAL :: L_SWAPOUT = .FALSE.
LOGICAL :: L_CANARI  = .FALSE.
LOGICAL :: L_DEGREES = .FALSE.
!*** Dynamic MDB-pointers
INTEGER_M :: MDB_ddrno_AT_ddrs = MDIDB ! pk5int:ddrno@ddrs
INTEGER_M :: MDB_wordno_AT_ddrs = MDIDB ! pk5int:wordno@ddrs
INTEGER_M :: MDB_bulkdata_AT_ddrs = MDIDB ! pk2real:bulkdata@ddrs
INTEGER_M :: MDB_andate_AT_desc = MDIDB ! YYYYMMDD:andate@desc
INTEGER_M :: MDB_antime_AT_desc = MDIDB ! HHMMSS:antime@desc
INTEGER_M :: MLNK_desc2ddrs(2) = (/(MDIDB, i=1,2)/) ! LINK(ddrs)@desc
INTEGER_M :: MLNK_desc2index(2) = (/(MDIDB, i=1,2)/) ! LINK(index)@desc
INTEGER_M ::     MDBONM = MDIDB ! int:seqno@hdr
INTEGER_M ::     MDBOTP = MDIDB ! pk2int:obstype@hdr
INTEGER_M ::     MDBOCH = MDIDB ! OBSCHAR_t:obschar@hdr
INTEGER_M ::     MDBDAT = MDIDB ! YYYYMMDD:date@hdr
INTEGER_M ::     MDBETM = MDIDB ! HHMMSS:time@hdr
INTEGER_M ::     MDBRFL = MDIDB ! REPORT_RDBFLAG_t:rdbflag@hdr
INTEGER_M ::     MDBRST = MDIDB ! STATUS_t:status@hdr
INTEGER_M ::    MDBREV1 = MDIDB ! REPORT_EVENT1_t:event1@hdr
INTEGER_M ::    MDBRBLE = MDIDB ! REPORT_BLACKLIST_t:blacklist@hdr
INTEGER_M ::     MDBBOX = MDIDB ! pk9int:sortbox@hdr
INTEGER_M ::     MDBSTD = MDIDB ! pk9int:sitedep@hdr
INTEGER_M ::     MDBSID = MDIDB ! string:statid@hdr
INTEGER_M ::     MDBLAT = MDIDB ! real8:lat@hdr
INTEGER_M ::     MDBLON = MDIDB ! real8:lon@hdr
INTEGER_M ::     MDBALT = MDIDB ! pk9real:stalt@hdr
INTEGER_M ::     MDBMOR = MDIDB ! pk9real:modoro@hdr
INTEGER_M ::     MDBTLA = MDIDB ! pk9real:trlat@hdr
INTEGER_M ::     MDBTLO = MDIDB ! pk9real:trlon@hdr
INTEGER_M ::     MDBINS = MDIDB ! INSTRM_t:instspec@hdr
INTEGER_M ::    MDBREV2 = MDIDB ! REPORT_EVENT2_t:event2@hdr
INTEGER_M ::   MDBHOANS = MDIDB ! pk9real:anemoht@hdr
INTEGER_M ::   MDBHOAND = MDIDB ! pk9real:anemoht@hdr
INTEGER_M ::   MDBHOANT = MDIDB ! pk9real:anemoht@hdr
INTEGER_M ::   MDBHOANP = MDIDB ! pk9real:anemoht@hdr
INTEGER_M ::   MDBHOBAS = MDIDB ! pk9real:baroht@hdr
INTEGER_M ::   MDBHOBAD = MDIDB ! pk9real:baroht@hdr
INTEGER_M ::   MDBHOBAT = MDIDB ! pk9real:baroht@hdr
INTEGER_M ::   MDBHOBAP = MDIDB ! pk9real:baroht@hdr
INTEGER_M ::   MDBSBCMM = MDIDB ! pk9int:comp_method@satob
INTEGER_M ::   MDBSBIUP = MDIDB ! pk9int:instdata@satob
INTEGER_M ::   MDBSBDPT = MDIDB ! pk9int:dataproc@satob
INTEGER_M ::   MDBSBQI1 = MDIDB ! pk9int:QI_1@satob
INTEGER_M ::   MDBSBQI2 = MDIDB ! pk9int:QI_2@satob
INTEGER_M ::   MDBSBQI3 = MDIDB ! pk9int:QI_3@satob
INTEGER_M ::     MDBSOE = MDIDB ! pk9real:solar_elevation@rtovs
INTEGER_M ::     MDBCHU = MDIDB ! pk9int:numchan@rtovs
INTEGER_M ::     MDBDPT = MDIDB ! pk9int:dataproc@rtovs
INTEGER_M ::     MDBSLC = MDIDB ! pk9int:loc_counter@rtovs
INTEGER_M ::     MDBVS1 = MDIDB ! pk9int:vertsign_1@rtovs
INTEGER_M ::     MDBOZO = MDIDB ! pk9real:ozone@rtovs
INTEGER_M ::     MDBVS2 = MDIDB ! pk9int:vertsign_2@rtovs
INTEGER_M ::     MDBPP1 = MDIDB ! pk9real:press_1@rtovs
INTEGER_M ::     MDBCLC = MDIDB ! pk9int:cloud_cover@rtovs
INTEGER_M ::     MDBVS3 = MDIDB ! pk9int:vertsign_3@rtovs
INTEGER_M ::     MDBLSQ = MDIDB ! pk9int:landsea@rtovs
INTEGER_M ::     MDBHLS = MDIDB ! pk9real:landsurf_height@rtovs
INTEGER_M ::     MDBSKT = MDIDB ! pk9real:skintemp@rtovs
INTEGER_M ::     MDBPP2 = MDIDB ! pk9real:press_2@rtovs
INTEGER_M ::     MDBVS4 = MDIDB ! pk9int:vertsign_4@rtovs
INTEGER_M ::    MDB1DIT = MDIDB ! pk9int:iterno_1dvar@rtovs
INTEGER_M ::    MDB1DER = MDIDB ! pk9int:error_1dvar@rtovs
INTEGER_M ::    MDB1DCU = MDIDB ! pk9int:channel_1dvar_0@rtovs
INTEGER_M ::   MDB1DCU1 = MDIDB ! pk9int:channel_1dvar_1@rtovs
INTEGER_M ::    MDB1DPF = MDIDB ! pk9int:presat_flags@rtovs
INTEGER_M ::   MDB11DIN = MDIDB ! pk9int:iterno_conv_1dvar@rtovs
INTEGER_M ::   MDB11DFI = MDIDB ! pk9int:failure_1dvar@rtovs
INTEGER_M ::    MDB1DBP = MDIDB ! pk9real:surfpress_1@rtovs_slev
INTEGER_M ::    MDB1DAP = MDIDB ! pk9real:surfpress_2@rtovs_slev
INTEGER_M ::   MDB1DBST = MDIDB ! pk9real:skintemp_1@rtovs_slev
INTEGER_M ::   MDB1DAST = MDIDB ! pk9real:skintemp_2@rtovs_slev
INTEGER_M ::   MDB1DB2T = MDIDB ! pk9real:t2m_1@rtovs_slev
INTEGER_M ::   MDB1DA2T = MDIDB ! pk9real:t2m_2@rtovs_slev
INTEGER_M ::   MDB1DB2Q = MDIDB ! pk9real:q2m_1@rtovs_slev
INTEGER_M ::   MDB1DA2Q = MDIDB ! pk9real:q2m_2@rtovs_slev
INTEGER_M ::   MDB1DBME = MDIDB ! pk9real:mwave_surfemiss_1@rtovs_slev
INTEGER_M ::   MDB1DAME = MDIDB ! pk9real:mwave_surfemiss_2@rtovs_slev
INTEGER_M ::   MDB1DBTO = MDIDB ! pk9real:totcol_ozone_1@rtovs_slev
INTEGER_M ::   MDB1DATO = MDIDB ! pk9real:totcol_ozone_2@rtovs_slev
INTEGER_M ::   MDB1DBCP = MDIDB ! pk9real:cloud_top_press_1@rtovs_slev
INTEGER_M ::   MDB1DACP = MDIDB ! pk9real:cloud_top_press_2@rtovs_slev
INTEGER_M ::   MDB1DBCA = MDIDB ! pk9real:cloud_amount_1@rtovs_slev
INTEGER_M ::   MDB1DACA = MDIDB ! pk9real:cloud_amount_2@rtovs_slev
INTEGER_M ::    MDB1DVP = MDIDB ! pk9real:press@rtovs_mlev
INTEGER_M ::   MDB1DVT1 = MDIDB ! pk9real:temp_1@rtovs_mlev
INTEGER_M ::   MDB1DVT2 = MDIDB ! pk9real:temp_2@rtovs_mlev
INTEGER_M ::   MDB1DVQ1 = MDIDB ! pk9real:q_1@rtovs_mlev
INTEGER_M ::   MDB1DVQ2 = MDIDB ! pk9real:q_2@rtovs_mlev
INTEGER_M ::   MDB1DVO1 = MDIDB ! pk9real:ozone_1@rtovs_mlev
INTEGER_M ::   MDB1DVO2 = MDIDB ! pk9real:ozone_2@rtovs_mlev
INTEGER_M ::   MDB1BCP1 = MDIDB ! pk9real:predictor_1@rtovs_pred
INTEGER_M ::   MDB1BCP2 = MDIDB ! pk9real:predictor_2@rtovs_pred
INTEGER_M ::   MDB1BCP3 = MDIDB ! pk9real:predictor_3@rtovs_pred
INTEGER_M ::   MDB1BCP4 = MDIDB ! pk9real:predictor_4@rtovs_pred
INTEGER_M ::   MDB1BCP5 = MDIDB ! pk9real:predictor_5@rtovs_pred
INTEGER_M ::   MDB1BCP6 = MDIDB ! pk9real:predictor_6@rtovs_pred
INTEGER_M ::   MDB1BCP7 = MDIDB ! pk9real:predictor_7@rtovs_pred
INTEGER_M ::   MDB1BCP8 = MDIDB ! pk9real:predictor_8@rtovs_pred
INTEGER_M ::   MDB1BCP9 = MDIDB ! pk9real:predictor_9@rtovs_pred
INTEGER_M ::  MDB1BCP10 = MDIDB ! pk9real:predictor_10@rtovs_pred
INTEGER_M ::  MDB1BCP11 = MDIDB ! pk9real:predictor_11@rtovs_pred
INTEGER_M ::  MDB1BCP12 = MDIDB ! pk9real:predictor_12@rtovs_pred
INTEGER_M ::  MDB1BCP13 = MDIDB ! pk9real:predictor_13@rtovs_pred
INTEGER_M ::  MDB1BCP14 = MDIDB ! pk9real:predictor_14@rtovs_pred
INTEGER_M ::  MDB1BCP15 = MDIDB ! pk9real:predictor_15@rtovs_pred
INTEGER_M ::  MDB1BCP16 = MDIDB ! pk9real:predictor_16@rtovs_pred
INTEGER_M ::    MDBSSIA = MDIDB ! pk9int:sensor@hdr
INTEGER_M ::    MDBSCLA = MDIDB ! pk9int:scanline@atovs
INTEGER_M ::    MDBFOVA = MDIDB ! pk9int:fov@atovs
INTEGER_M ::    MDBSTHA = MDIDB ! pk9real:station_height@atovs
INTEGER_M ::    MDBSAZA = MDIDB ! pk9real:zenith@atovs
INTEGER_M ::    MDBSABA = MDIDB ! pk9real:bearing_azimuth@atovs
INTEGER_M ::    MDBSOZA = MDIDB ! pk9real:solar_zenith@atovs
INTEGER_M ::    MDBSOBA = MDIDB ! pk9real:solar_azimuth@atovs
INTEGER_M ::    MDBVS3A = MDIDB ! pk9int:vertsign_3@atovs
INTEGER_M ::    MDBLSQA = MDIDB ! pk9int:landsea@atovs
INTEGER_M ::    MDBHLSA = MDIDB ! pk9real:landsurf_height@atovs
INTEGER_M ::    MDBSKTA = MDIDB ! pk9real:skintemp@atovs
INTEGER_M ::    MDBPP2A = MDIDB ! pk9real:press_2@atovs
INTEGER_M ::    MDBVS4A = MDIDB ! pk9int:vertsign_4@atovs
INTEGER_M ::   MDB1DITA = MDIDB ! pk9int:iterno_1dvar@atovs
INTEGER_M ::   MDB1DERA = MDIDB ! pk9int:error_1dvar@atovs
INTEGER_M ::   MDB1DCUA = MDIDB ! pk9int:channel_1dvar_0@atovs
INTEGER_M ::  MDB1DCU1A = MDIDB ! pk9int:channel_1dvar_1@atovs
INTEGER_M ::   MDB1DPFA = MDIDB ! pk9int:presat_flags@atovs
INTEGER_M ::  MDB11DINA = MDIDB ! pk9int:iterno_conv_1dvar@atovs
INTEGER_M ::  MDB11DFIA = MDIDB ! pk9int:failure_1dvar@atovs
INTEGER_M ::  MDB1BCP1A = MDIDB ! pk9real:predictor_1@atovs_pred
INTEGER_M ::  MDB1BCP2A = MDIDB ! pk9real:predictor_2@atovs_pred
INTEGER_M ::  MDB1BCP3A = MDIDB ! pk9real:predictor_3@atovs_pred
INTEGER_M ::  MDB1BCP4A = MDIDB ! pk9real:predictor_4@atovs_pred
INTEGER_M ::  MDB1BCP5A = MDIDB ! pk9real:predictor_5@atovs_pred
INTEGER_M ::  MDB1BCP6A = MDIDB ! pk9real:predictor_6@atovs_pred
INTEGER_M ::  MDB1BCP7A = MDIDB ! pk9real:predictor_7@atovs_pred
INTEGER_M ::  MDB1BCP8A = MDIDB ! pk9real:predictor_8@atovs_pred
INTEGER_M ::  MDB1BCP9A = MDIDB ! pk9real:predictor_9@atovs_pred
INTEGER_M :: MDB1BCP10A = MDIDB ! pk9real:predictor_10@atovs_pred
INTEGER_M :: MDB1BCP11A = MDIDB ! pk9real:predictor_11@atovs_pred
INTEGER_M :: MDB1BCP12A = MDIDB ! pk9real:predictor_12@atovs_pred
INTEGER_M :: MDB1BCP13A = MDIDB ! pk9real:predictor_13@atovs_pred
INTEGER_M :: MDB1BCP14A = MDIDB ! pk9real:predictor_14@atovs_pred
INTEGER_M :: MDB1BCP15A = MDIDB ! pk9real:predictor_15@atovs_pred
INTEGER_M :: MDB1BCP16A = MDIDB ! pk9real:predictor_16@atovs_pred
INTEGER_M :: MDB1BCPTS1(JPMXUP) = (/(MDIDB, i=1,JPMXUP)/) ! pk9real:skintemp[$NMXUPD]@atovs_pred
INTEGER_M ::   MDBSCSAT = MDIDB ! pk9int:track@scatt
INTEGER_M ::   MDBSCCNO = MDIDB ! pk9int:cellno@scatt
INTEGER_M ::   MDBSCPFL = MDIDB ! pk9int:prodflag@scatt
INTEGER_M ::    MDBORNO = MDIDB ! pk9int:orbit@ssmi
INTEGER_M ::    MDBSLNO = MDIDB ! pk9int:scanline@ssmi
INTEGER_M ::    MDBPNAS = MDIDB ! pk9int:scanpos@ssmi
INTEGER_M ::     MDBTOS = MDIDB ! pk9int:typesurf@ssmi
INTEGER_M ::     MDBVSG = MDIDB ! pk9int:vertsign@ssmi
INTEGER_M ::     MDBZAN = MDIDB ! pk9real:zenith@ssmi
INTEGER_M ::    MDBE1LA = MDIDB ! pk9real:lat_1@ssmi
INTEGER_M ::    MDBE1LO = MDIDB ! pk9real:lon_1@ssmi
INTEGER_M ::    MDBE1TQ = MDIDB ! pk9real:timequal_1@ssmi
INTEGER_M ::    MDBE1DA = MDIDB ! YYYYMMDD:date_1@ssmi
INTEGER_M ::    MDBE1TI = MDIDB ! HHMMSS:time_1@ssmi
INTEGER_M ::    MDBE1TS = MDIDB ! pk9int:surftype_1@ssmi
INTEGER_M ::    MDBE1VS = MDIDB ! pk9int:vertsign_1@ssmi
INTEGER_M ::   MDBE1BT1 = MDIDB ! pk9real:temp1_1@ssmi
INTEGER_M ::   MDBE1BT2 = MDIDB ! pk9real:temp2_1@ssmi
INTEGER_M ::    MDBE2LA = MDIDB ! pk9real:lat_2@ssmi
INTEGER_M ::    MDBE2LO = MDIDB ! pk9real:lon_2@ssmi
INTEGER_M ::    MDBE2TQ = MDIDB ! pk9real:timequal_2@ssmi
INTEGER_M ::    MDBE2DA = MDIDB ! YYYYMMDD:date_2@ssmi
INTEGER_M ::    MDBE2TI = MDIDB ! HHMMSS:time_2@ssmi
INTEGER_M ::    MDBE2TS = MDIDB ! pk9int:surftype_2@ssmi
INTEGER_M ::    MDBE2VS = MDIDB ! pk9int:vertsign_2@ssmi
INTEGER_M ::   MDBE2BT1 = MDIDB ! pk9real:temp1_2@ssmi
INTEGER_M ::   MDBE2BT2 = MDIDB ! pk9real:temp2_2@ssmi
INTEGER_M ::    MDBE3LA = MDIDB ! pk9real:lat_3@ssmi
INTEGER_M ::    MDBE3LO = MDIDB ! pk9real:lon_3@ssmi
INTEGER_M ::    MDBE3TQ = MDIDB ! pk9real:timequal_3@ssmi
INTEGER_M ::    MDBE3DA = MDIDB ! YYYYMMDD:date_3@ssmi
INTEGER_M ::    MDBE3TI = MDIDB ! HHMMSS:time_3@ssmi
INTEGER_M ::    MDBE3TS = MDIDB ! pk9int:surftype_3@ssmi
INTEGER_M ::    MDBE3VS = MDIDB ! pk9int:vertsign_3@ssmi
INTEGER_M ::   MDBE3BT1 = MDIDB ! pk9real:temp1_3@ssmi
INTEGER_M ::   MDBE3BT2 = MDIDB ! pk9real:temp2_3@ssmi
INTEGER_M ::   MDBSSMST = MDIDB ! pk9int:surftype@ssmi
INTEGER_M ::   MDB1DSTQ = MDIDB ! pk9int:QC_surftype@ssmi
INTEGER_M ::   MDB1DNIT = MDIDB ! pk9int:iterno_conv_1dvar@ssmi
INTEGER_M ::   MDB1DFIN = MDIDB ! pk9int:failure_1dvar@ssmi
INTEGER_M ::     MDBIES = MDIDB ! pk9real:scattering_1dvar@ssmi
INTEGER_M ::   MDBSSISI = MDIDB ! pk9real:scattering_indep@ssmi
INTEGER_M ::   MDB1DERR = MDIDB ! pk9real:rainrate_1dvar@ssmi
INTEGER_M ::   MDBSSERR = MDIDB ! pk9real:rainrate_indep@ssmi
INTEGER_M ::   MDB1DREP = MDIDB ! pk9real:tpw_1dvar@ssmi
INTEGER_M ::   MDB1DREW = MDIDB ! pk9real:wspeed_1dvar@ssmi
INTEGER_M ::   MDB1DREC = MDIDB ! pk9real:clwpath_1dvar@ssmi
INTEGER_M ::   MDBIEREP = MDIDB ! pk9real:tpw_indep@ssmi
INTEGER_M ::   MDBIEREW = MDIDB ! pk9real:wspeed_indep@ssmi
INTEGER_M ::   MDBIEREC = MDIDB ! pk9real:clwpath_indep@ssmi
INTEGER_M ::    MDB1BPS = MDIDB ! pk9real:surfpress_1@ssmi_slev
INTEGER_M ::   MDB1BSTS = MDIDB ! pk9real:skintemp_1@ssmi_slev
INTEGER_M ::   MDB1B2TS = MDIDB ! pk9real:t2m_1@ssmi_slev
INTEGER_M ::   MDB1B2QS = MDIDB ! pk9real:q2m_1@ssmi_slev
INTEGER_M ::   MDB1BPWS = MDIDB ! pk9real:pwc_1@ssmi_slev
INTEGER_M ::   MDB1BCLS = MDIDB ! pk9real:clw_1@ssmi_slev
INTEGER_M ::   MDB1BSUS = MDIDB ! pk9real:u10m_1@ssmi_slev
INTEGER_M ::   MDB1BSVS = MDIDB ! pk9real:v10m_1@ssmi_slev
INTEGER_M ::   MDB1A2QS = MDIDB ! pk9real:q2m_2@ssmi_slev
INTEGER_M ::   MDB1APWS = MDIDB ! pk9real:pwc_2@ssmi_slev
INTEGER_M ::   MDB1ACLS = MDIDB ! pk9real:clw_2@ssmi_slev
INTEGER_M ::   MDB1ASWS = MDIDB ! pk9real:wspeed10m_2@ssmi_slev
INTEGER_M ::   MDBSIPWS = MDIDB ! pk9real:indep_pwc@ssmi_slev
INTEGER_M ::   MDBSICLS = MDIDB ! pk9real:indep_clw@ssmi_slev
INTEGER_M ::   MDBSISWS = MDIDB ! pk9real:indep_wspeed10m@ssmi_slev
INTEGER_M ::   MDB1DVPS = MDIDB ! pk9real:press@ssmi_mlev
INTEGER_M ::   MDB1DVBT = MDIDB ! pk9real:temp_1@ssmi_mlev
INTEGER_M ::   MDB1DVAT = MDIDB ! pk9real:temp_2@ssmi_mlev
INTEGER_M ::   MDB1DVBQ = MDIDB ! pk9real:q_1@ssmi_mlev
INTEGER_M ::   MDB1DVAQ = MDIDB ! pk9real:q_2@ssmi_mlev
INTEGER_M ::   MDB1DVBC = MDIDB ! pk9real:clw_1@ssmi_mlev
INTEGER_M ::   MDB1DVAC = MDIDB ! pk9real:clw_2@ssmi_mlev
INTEGER_M :: MDB_procid_AT_index = MDIDB ! pk9int:procid@index
INTEGER_M :: MDB_target_AT_index = MDIDB ! pk9int:target@index
INTEGER_M :: MDB_kset_AT_index = MDIDB ! pk9int:kset@index
INTEGER_M :: MDB_tslot_AT_index = MDIDB ! pk9int:tslot@index
INTEGER_M :: MDB_abnob_AT_index = MDIDB ! pk9int:abnob@index
INTEGER_M :: MLNK_index2hdr(2) = (/(MDIDB, i=1,2)/) ! LINK(hdr)@index
INTEGER_M :: MLNK_hdr2body(2) = (/(MDIDB, i=1,2)/) ! LINK(body)@hdr
INTEGER_M :: MLNK_hdr2update(2) = (/(MDIDB, i=1,2)/) ! LINK(update)@hdr
INTEGER_M :: MLNK_hdr2errstat(2) = (/(MDIDB, i=1,2)/) ! LINK(errstat)@hdr
INTEGER_M :: MLNK_hdr2sat(2) = (/(MDIDB, i=1,2)/) ! LINK(sat)@hdr
INTEGER_M :: MLNK_sat2atovs(2) = (/(MDIDB, i=1,2)/) ! LINK(atovs)@sat
INTEGER_M :: MLNK_sat2rtovs(2) = (/(MDIDB, i=1,2)/) ! LINK(rtovs)@sat
INTEGER_M :: MLNK_sat2ssmi(2) = (/(MDIDB, i=1,2)/) ! LINK(ssmi)@sat
INTEGER_M :: MLNK_sat2scatt(2) = (/(MDIDB, i=1,2)/) ! LINK(scatt)@sat
INTEGER_M :: MLNK_sat2satob(2) = (/(MDIDB, i=1,2)/) ! LINK(satob)@sat
INTEGER_M :: MLNK_atovs2atovs_pred(2) = (/(MDIDB, i=1,2)/) ! LINK(atovs_pred)@atovs
INTEGER_M :: MLNK_rtovs2rtovs_slev(2) = (/(MDIDB, i=1,2)/) ! LINK(rtovs_slev)@rtovs
INTEGER_M :: MLNK_rtovs2rtovs_mlev(2) = (/(MDIDB, i=1,2)/) ! LINK(rtovs_mlev)@rtovs
INTEGER_M :: MLNK_rtovs2rtovs_pred(2) = (/(MDIDB, i=1,2)/) ! LINK(rtovs_pred)@rtovs
INTEGER_M :: MLNK_rtovs2rtovs_body(2) = (/(MDIDB, i=1,2)/) ! LINK(rtovs_body)@rtovs
INTEGER_M :: MLNK_ssmi2ssmi_slev(2) = (/(MDIDB, i=1,2)/) ! LINK(ssmi_slev)@ssmi
INTEGER_M :: MLNK_ssmi2ssmi_mlev(2) = (/(MDIDB, i=1,2)/) ! LINK(ssmi_mlev)@ssmi
INTEGER_M :: MLNK_ssmi2ssmi_body(2) = (/(MDIDB, i=1,2)/) ! LINK(ssmi_body)@ssmi
INTEGER_M :: MLNK_scatt2scatt_body(2) = (/(MDIDB, i=1,2)/) ! LINK(scatt_body)@scatt
INTEGER_M ::     MDBVNM = MDIDB ! pk5int:varno@body
INTEGER_M ::     MDBVCO = MDIDB ! pk5int:vertco_type@body
INTEGER_M ::    MDBRDFL = MDIDB ! DATUM_RDBFLAG_t:rdbflag@body
INTEGER_M ::     MDBFLG = MDIDB ! DATUM_FLAG_t:anflag@body
INTEGER_M ::    MDBDSTA = MDIDB ! STATUS_t:status@body
INTEGER_M ::    MDBDEV1 = MDIDB ! DATUM_EVENT1_t:event1@body
INTEGER_M ::    MDBDBLE = MDIDB ! DATUM_BLACKLIST_t:blacklist@body
INTEGER_M ::    MDBESQN = MDIDB ! pk5int:entryno@body
INTEGER_M ::     MDBPPP = MDIDB ! pk9real:press@body
INTEGER_M ::     MDBPRL = MDIDB ! pk9real:press_rl@body
INTEGER_M ::     MDBVAR = MDIDB ! real8:obsvalue@body
INTEGER_M :: MDB_aux1_AT_body = MDIDB ! pk9real:aux1@body
INTEGER_M ::     MDBOMN = MDIDB ! pk9real:an_depar@update
INTEGER_M ::     MDBOMF = MDIDB ! pk9real:fg_depar@update
INTEGER_M ::     MDBFOE = MDIDB ! pk9real:final_obs_error@errstat
INTEGER_M ::     MDBOER = MDIDB ! pk9real:obs_error@errstat
INTEGER_M ::     MDBRER = MDIDB ! pk9real:repres_error@errstat
INTEGER_M ::     MDBPER = MDIDB ! pk9real:pers_error@errstat
INTEGER_M ::     MDBFGE = MDIDB ! pk9real:fg_error@errstat
INTEGER_M ::    MDBFGC1 = MDIDB ! pk9real:fg_check_1@update
INTEGER_M ::    MDBFGC2 = MDIDB ! pk9real:fg_check_2@update
INTEGER_M ::    MDBIOM0(JPMXUP) = (/(MDIDB, i=1,JPMXUP)/) ! pk9real:initial[$NMXUPD]@update
INTEGER_M ::    MDBIFC1(JPMXUP) = (/(MDIDB, i=1,JPMXUP)/) ! pk9real:hires[$NMXUPD]@update
INTEGER_M ::    MDBIFC2(JPMXUP) = (/(MDIDB, i=1,JPMXUP)/) ! pk9real:lores[$NMXUPD]@update
INTEGER_M ::    MDBIOMN(JPMXUP) = (/(MDIDB, i=1,JPMXUP)/) ! pk9real:final[$NMXUPD]@update
INTEGER_M ::    MDBRBVC = MDIDB ! pk9int:mf_vertco_type@update
INTEGER_M ::   MDBRBPIO = MDIDB ! pk9real:mf_log_p@update
INTEGER_M ::    MDBRBOE = MDIDB ! pk9real:mf_stddev@update
INTEGER_M ::    MDBDEV2 = MDIDB ! DATUM_EVENT2_t:event2@body
INTEGER_M ::    MDBSYPC = MDIDB ! pk9int:ppcode@body
INTEGER_M ::   MDBTELID = MDIDB ! LEVEL_t:level@body
INTEGER_M ::   MDBPILID = MDIDB ! LEVEL_t:level@body
INTEGER_M ::    MDBTORB = MDIDB ! pk9real:biascorr@body
INTEGER_M ::    MDB1DVC = MDIDB ! pk9real:radcost@rtovs_body
INTEGER_M ::   MDBTORDE = MDIDB ! pk9real:depar@rtovs_body
INTEGER_M ::   MDBTORBA = MDIDB ! pk9real:biascorr@body
INTEGER_M ::    MDBSSRB = MDIDB ! pk9real:biascorr@body
INTEGER_M ::   MDBS1DVC = MDIDB ! pk9real:radcost@ssmi_body
INTEGER_M ::   MDBSSRDE = MDIDB ! pk9real:depar@ssmi_body
INTEGER_M ::   MDBSSCCF = MDIDB ! pk9real:frequency@ssmi_body
INTEGER_M ::   MDBSSCBW = MDIDB ! pk9real:bandwidth@ssmi_body
INTEGER_M ::   MDBSSANP = MDIDB ! pk9real:polarisation@ssmi_body
INTEGER_M ::   MDBSCBAA = MDIDB ! pk9real:azimuth@scatt_body
INTEGER_M ::   MDBSCBIA = MDIDB ! pk9real:incidence@scatt_body
INTEGER_M ::    MDBSCKP = MDIDB ! pk9real:Kp@scatt_body
INTEGER_M ::   MDBSCIRF = MDIDB ! pk9real:invresid_1@scatt_body
INTEGER_M ::   MDBSCIRS = MDIDB ! pk9real:invresid_2@scatt_body
INTEGER_M ::   MDBSCDIS = MDIDB ! pk9real:dirskill@scatt_body
CONTAINS
SUBROUTINE YOMDB_DUMMY_SUB
!-- This is enforce linker (on SGI at least) to complain about 
!   unsatisfied references if module was not present in libifs.a.
!   We namely have seen cases, where SGI linker happily
!   creates executables, without knowing about "yomdb.o".
!   This is possible, since "YOMDB.mod" was available at the time
!   of compilation!
!   This routine should be removed when the ODB/IFS migration is over.
END SUBROUTINE YOMDB_DUMMY_SUB
END MODULE YOMDB
