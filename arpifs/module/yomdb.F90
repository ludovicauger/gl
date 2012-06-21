MODULE YOMDB
#include "tsmbkind.h"

USE PARCMA, ONLY : JPMXUP, JPXTSL
IMPLICIT NONE
SAVE
PUBLIC
LOGICAL :: LODB = .TRUE.
CHARACTER(LEN=*), PARAMETER :: CLEVELDB = '23R4'
INTEGER_M       , PARAMETER :: MDIDB = 2147483647
INTEGER_M       , PARAMETER :: UNDEFDB = -1953789045 ! "ODB_UNDEF" ; same as 0x8B8B8B8B
INTEGER_M       , PARAMETER :: JPMAXTSLDB = JPXTSL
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
INTEGER_M :: MDB_ddrno_AT_ddrs = UNDEFDB ! pk5int:ddrno@ddrs
INTEGER_M :: MDB_wordno_AT_ddrs = UNDEFDB ! pk5int:wordno@ddrs
INTEGER_M :: MDB_bulkdata_AT_ddrs = UNDEFDB ! pk2real:bulkdata@ddrs
INTEGER_M :: MDB_andate_AT_desc = UNDEFDB ! YYYYMMDD:andate@desc
INTEGER_M :: MDB_antime_AT_desc = UNDEFDB ! HHMMSS:antime@desc
INTEGER_M :: MDB_expver_AT_desc = UNDEFDB ! string:expver@desc
INTEGER_M :: MLNK_desc2ddrs(2) = (/(UNDEFDB, i=1,2)/) ! LINK(ddrs)@desc
INTEGER_M :: MLNK_desc2index(2) = (/(UNDEFDB, i=1,2)/) ! LINK(index)@desc
INTEGER_M ::     MDBONM = UNDEFDB ! int:seqno@hdr
INTEGER_M ::     MDBOTP = UNDEFDB ! pk5int:obstype@hdr
INTEGER_M ::     MDBOCH = UNDEFDB ! OBSCHAR_t:obschar@hdr
INTEGER_M ::     MDBDAT = UNDEFDB ! YYYYMMDD:date@hdr
INTEGER_M ::     MDBETM = UNDEFDB ! HHMMSS:time@hdr
INTEGER_M ::     MDBRFL = UNDEFDB ! REPORT_RDBFLAG_t:rdbflag@hdr
INTEGER_M ::     MDBRST = UNDEFDB ! STATUS_t:status@hdr
INTEGER_M ::    MDBREV1 = UNDEFDB ! REPORT_EVENT1_t:event1@hdr
INTEGER_M ::    MDBRBLE = UNDEFDB ! REPORT_BLACKLIST_t:blacklist@hdr
INTEGER_M ::     MDBBOX = UNDEFDB ! pk9int:sortbox@hdr
INTEGER_M ::     MDBSTD = UNDEFDB ! pk9int:sitedep@hdr
INTEGER_M ::     MDBSID = UNDEFDB ! string:statid@hdr
INTEGER_M ::     MDB_ident_AT_hdr = UNDEFDB ! pk5int:ident@hdr
INTEGER_M ::     MDBLAT = UNDEFDB ! real8:lat@hdr
INTEGER_M ::     MDBLON = UNDEFDB ! real8:lon@hdr
INTEGER_M ::     MDBALT = UNDEFDB ! pk9real:stalt@hdr
INTEGER_M ::     MDBMOR = UNDEFDB ! pk9real:modoro@hdr
INTEGER_M ::     MDBTLA = UNDEFDB ! pk9real:trlat@hdr
INTEGER_M ::     MDBTLO = UNDEFDB ! pk9real:trlon@hdr
INTEGER_M ::     MDBINS = UNDEFDB ! INSTRM_t:instspec@hdr
INTEGER_M ::    MDBREV2 = UNDEFDB ! REPORT_EVENT2_t:event2@hdr
INTEGER_M ::   MDBHOANS = UNDEFDB ! pk9real:anemoht@hdr
INTEGER_M ::   MDBHOAND = UNDEFDB ! pk9real:anemoht@hdr
INTEGER_M ::   MDBHOANT = UNDEFDB ! pk9real:anemoht@hdr
INTEGER_M ::   MDBHOANP = UNDEFDB ! pk9real:anemoht@hdr
INTEGER_M ::   MDBHOBAS = UNDEFDB ! pk9real:baroht@hdr
INTEGER_M ::   MDBHOBAD = UNDEFDB ! pk9real:baroht@hdr
INTEGER_M ::   MDBHOBAT = UNDEFDB ! pk9real:baroht@hdr
INTEGER_M ::   MDBHOBAP = UNDEFDB ! pk9real:baroht@hdr
INTEGER_M ::   MDBSBCMM = UNDEFDB ! pk9int:comp_method@satob
INTEGER_M ::   MDBSBIUP = UNDEFDB ! pk9int:instdata@satob
INTEGER_M ::   MDBSBDPT = UNDEFDB ! pk9int:dataproc@satob
INTEGER_M ::   MDBSBQI1 = UNDEFDB ! pk9int:QI_1@satob
INTEGER_M ::   MDBSBQI2 = UNDEFDB ! pk9int:QI_2@satob
INTEGER_M ::   MDBSBQI3 = UNDEFDB ! pk9int:QI_3@satob
INTEGER_M ::     MDBSOE = UNDEFDB ! pk9real:solar_elevation@rtovs
INTEGER_M ::     MDBCHU = UNDEFDB ! pk9int:numchan@rtovs
INTEGER_M ::     MDBDPT = UNDEFDB ! pk9int:dataproc@rtovs
INTEGER_M ::     MDBSLC = UNDEFDB ! pk9int:loc_counter@rtovs
INTEGER_M ::     MDBVS1 = UNDEFDB ! pk9int:vertsign_1@rtovs
INTEGER_M ::     MDBOZO = UNDEFDB ! pk9real:ozone@rtovs
INTEGER_M ::     MDBVS2 = UNDEFDB ! pk9int:vertsign_2@rtovs
INTEGER_M ::     MDBPP1 = UNDEFDB ! pk9real:press_1@rtovs
INTEGER_M ::     MDBCLC = UNDEFDB ! pk9int:cloud_cover@rtovs
INTEGER_M ::     MDBVS3 = UNDEFDB ! pk9int:vertsign_3@rtovs
INTEGER_M ::     MDBLSQ = UNDEFDB ! pk9int:landsea@rtovs
INTEGER_M ::     MDBHLS = UNDEFDB ! pk9real:landsurf_height@rtovs
INTEGER_M ::     MDBSKT = UNDEFDB ! pk9real:skintemp@rtovs
INTEGER_M ::     MDBPP2 = UNDEFDB ! pk9real:press_2@rtovs
INTEGER_M ::     MDBVS4 = UNDEFDB ! pk9int:vertsign_4@rtovs
INTEGER_M ::    MDB1DIT = UNDEFDB ! pk9int:iterno_1dvar@rtovs
INTEGER_M ::    MDB1DER = UNDEFDB ! pk9int:error_1dvar@rtovs
INTEGER_M ::    MDB1DCU = UNDEFDB ! pk9int:channel_1dvar_0@rtovs
INTEGER_M ::   MDB1DCU1 = UNDEFDB ! pk9int:channel_1dvar_1@rtovs
INTEGER_M ::    MDB1DPF = UNDEFDB ! pk9int:presat_flags@rtovs
INTEGER_M ::   MDB11DIN = UNDEFDB ! pk9int:iterno_conv_1dvar@rtovs
INTEGER_M ::   MDB11DFI = UNDEFDB ! pk9int:failure_1dvar@rtovs
INTEGER_M ::    MDB1DBP = UNDEFDB ! pk9real:surfpress_1@rtovs_slev
INTEGER_M ::    MDB1DAP = UNDEFDB ! pk9real:surfpress_2@rtovs_slev
INTEGER_M ::   MDB1DBST = UNDEFDB ! pk9real:skintemp_1@rtovs_slev
INTEGER_M ::   MDB1DAST = UNDEFDB ! pk9real:skintemp_2@rtovs_slev
INTEGER_M ::   MDB1DB2T = UNDEFDB ! pk9real:t2m_1@rtovs_slev
INTEGER_M ::   MDB1DA2T = UNDEFDB ! pk9real:t2m_2@rtovs_slev
INTEGER_M ::   MDB1DB2Q = UNDEFDB ! pk9real:q2m_1@rtovs_slev
INTEGER_M ::   MDB1DA2Q = UNDEFDB ! pk9real:q2m_2@rtovs_slev
INTEGER_M ::   MDB1DBME = UNDEFDB ! pk9real:mwave_surfemiss_1@rtovs_slev
INTEGER_M ::   MDB1DAME = UNDEFDB ! pk9real:mwave_surfemiss_2@rtovs_slev
INTEGER_M ::   MDB1DBTO = UNDEFDB ! pk9real:totcol_ozone_1@rtovs_slev
INTEGER_M ::   MDB1DATO = UNDEFDB ! pk9real:totcol_ozone_2@rtovs_slev
INTEGER_M ::   MDB1DBCP = UNDEFDB ! pk9real:cloud_top_press_1@rtovs_slev
INTEGER_M ::   MDB1DACP = UNDEFDB ! pk9real:cloud_top_press_2@rtovs_slev
INTEGER_M ::   MDB1DBCA = UNDEFDB ! pk9real:cloud_amount_1@rtovs_slev
INTEGER_M ::   MDB1DACA = UNDEFDB ! pk9real:cloud_amount_2@rtovs_slev
INTEGER_M ::    MDB1DVP = UNDEFDB ! pk9real:press@rtovs_mlev
INTEGER_M ::   MDB1DVT1 = UNDEFDB ! pk9real:temp_1@rtovs_mlev
INTEGER_M ::   MDB1DVT2 = UNDEFDB ! pk9real:temp_2@rtovs_mlev
INTEGER_M ::   MDB1DVQ1 = UNDEFDB ! pk9real:q_1@rtovs_mlev
INTEGER_M ::   MDB1DVQ2 = UNDEFDB ! pk9real:q_2@rtovs_mlev
INTEGER_M ::   MDB1DVO1 = UNDEFDB ! pk9real:ozone_1@rtovs_mlev
INTEGER_M ::   MDB1DVO2 = UNDEFDB ! pk9real:ozone_2@rtovs_mlev
INTEGER_M ::   MDB1BCP1 = UNDEFDB ! pk9real:predictor_1@rtovs_pred
INTEGER_M ::   MDB1BCP2 = UNDEFDB ! pk9real:predictor_2@rtovs_pred
INTEGER_M ::   MDB1BCP3 = UNDEFDB ! pk9real:predictor_3@rtovs_pred
INTEGER_M ::   MDB1BCP4 = UNDEFDB ! pk9real:predictor_4@rtovs_pred
INTEGER_M ::   MDB1BCP5 = UNDEFDB ! pk9real:predictor_5@rtovs_pred
INTEGER_M ::   MDB1BCP6 = UNDEFDB ! pk9real:predictor_6@rtovs_pred
INTEGER_M ::   MDB1BCP7 = UNDEFDB ! pk9real:predictor_7@rtovs_pred
INTEGER_M ::   MDB1BCP8 = UNDEFDB ! pk9real:predictor_8@rtovs_pred
INTEGER_M ::   MDB1BCP9 = UNDEFDB ! pk9real:predictor_9@rtovs_pred
INTEGER_M ::  MDB1BCP10 = UNDEFDB ! pk9real:predictor_10@rtovs_pred
INTEGER_M ::  MDB1BCP11 = UNDEFDB ! pk9real:predictor_11@rtovs_pred
INTEGER_M ::  MDB1BCP12 = UNDEFDB ! pk9real:predictor_12@rtovs_pred
INTEGER_M ::  MDB1BCP13 = UNDEFDB ! pk9real:predictor_13@rtovs_pred
INTEGER_M ::  MDB1BCP14 = UNDEFDB ! pk9real:predictor_14@rtovs_pred
INTEGER_M ::  MDB1BCP15 = UNDEFDB ! pk9real:predictor_15@rtovs_pred
INTEGER_M ::  MDB1BCP16 = UNDEFDB ! pk9real:predictor_16@rtovs_pred
INTEGER_M ::    MDBSSIA = UNDEFDB ! pk9int:sensor@hdr
INTEGER_M ::    MDBSCLA = UNDEFDB ! pk9int:scanline@atovs
INTEGER_M ::    MDBFOVA = UNDEFDB ! pk9int:fov@atovs
INTEGER_M ::    MDBSTHA = UNDEFDB ! pk9real:station_height@atovs
INTEGER_M ::    MDBSAZA = UNDEFDB ! pk9real:zenith@atovs
INTEGER_M ::    MDBSABA = UNDEFDB ! pk9real:bearing_azimuth@atovs
INTEGER_M ::    MDBSOZA = UNDEFDB ! pk9real:solar_zenith@atovs
INTEGER_M ::    MDBSOBA = UNDEFDB ! pk9real:solar_azimuth@atovs
INTEGER_M ::    MDBVS3A = UNDEFDB ! pk9int:vertsign_3@atovs
INTEGER_M ::    MDBLSQA = UNDEFDB ! pk9int:landsea@atovs
INTEGER_M ::    MDBHLSA = UNDEFDB ! pk9real:landsurf_height@atovs
INTEGER_M ::    MDBSKTA = UNDEFDB ! pk9real:skintemp@atovs
INTEGER_M ::    MDBPP2A = UNDEFDB ! pk9real:press_2@atovs
INTEGER_M ::    MDBVS4A = UNDEFDB ! pk9int:vertsign_4@atovs
INTEGER_M ::   MDB1DITA = UNDEFDB ! pk9int:iterno_1dvar@atovs
INTEGER_M ::   MDB1DERA = UNDEFDB ! pk9int:error_1dvar@atovs
INTEGER_M ::   MDB1DCUA = UNDEFDB ! pk9int:channel_1dvar_0@atovs
INTEGER_M ::  MDB1DCU1A = UNDEFDB ! pk9int:channel_1dvar_1@atovs
INTEGER_M ::   MDB1DPFA = UNDEFDB ! pk9int:presat_flags@atovs
INTEGER_M ::  MDB11DINA = UNDEFDB ! pk9int:iterno_conv_1dvar@atovs
INTEGER_M ::  MDB11DFIA = UNDEFDB ! pk9int:failure_1dvar@atovs
INTEGER_M ::  MDB1BCP1A = UNDEFDB ! pk9real:predictor_1@atovs_pred
INTEGER_M ::  MDB1BCP2A = UNDEFDB ! pk9real:predictor_2@atovs_pred
INTEGER_M ::  MDB1BCP3A = UNDEFDB ! pk9real:predictor_3@atovs_pred
INTEGER_M ::  MDB1BCP4A = UNDEFDB ! pk9real:predictor_4@atovs_pred
INTEGER_M ::  MDB1BCP5A = UNDEFDB ! pk9real:predictor_5@atovs_pred
INTEGER_M ::  MDB1BCP6A = UNDEFDB ! pk9real:predictor_6@atovs_pred
INTEGER_M ::  MDB1BCP7A = UNDEFDB ! pk9real:predictor_7@atovs_pred
INTEGER_M ::  MDB1BCP8A = UNDEFDB ! pk9real:predictor_8@atovs_pred
INTEGER_M ::  MDB1BCP9A = UNDEFDB ! pk9real:predictor_9@atovs_pred
INTEGER_M :: MDB1BCP10A = UNDEFDB ! pk9real:predictor_10@atovs_pred
INTEGER_M :: MDB1BCP11A = UNDEFDB ! pk9real:predictor_11@atovs_pred
INTEGER_M :: MDB1BCP12A = UNDEFDB ! pk9real:predictor_12@atovs_pred
INTEGER_M :: MDB1BCP13A = UNDEFDB ! pk9real:predictor_13@atovs_pred
INTEGER_M :: MDB1BCP14A = UNDEFDB ! pk9real:predictor_14@atovs_pred
INTEGER_M :: MDB1BCP15A = UNDEFDB ! pk9real:predictor_15@atovs_pred
INTEGER_M :: MDB1BCP16A = UNDEFDB ! pk9real:predictor_16@atovs_pred
INTEGER_M :: MDB1BCPTS1(JPMXUP) = (/(UNDEFDB, i=1,JPMXUP)/) ! pk9real:skintemp[$NMXUPD]@atovs_pred
INTEGER_M ::   MDBSCSAT = UNDEFDB ! pk9int:track@scatt
INTEGER_M ::   MDBSCCNO = UNDEFDB ! pk9int:cellno@scatt
INTEGER_M ::   MDBSCPFL = UNDEFDB ! pk9int:prodflag@scatt
INTEGER_M ::    MDBORNO = UNDEFDB ! pk9int:orbit@ssmi
INTEGER_M ::    MDBSLNO = UNDEFDB ! pk9int:scanline@ssmi
INTEGER_M ::    MDBPNAS = UNDEFDB ! pk9int:scanpos@ssmi
INTEGER_M ::     MDBTOS = UNDEFDB ! pk9int:typesurf@ssmi
INTEGER_M ::     MDBVSG = UNDEFDB ! pk9int:vertsign@ssmi
INTEGER_M ::     MDBZAN = UNDEFDB ! pk9real:zenith@ssmi
INTEGER_M ::    MDBE1LA = UNDEFDB ! pk9real:lat_1@ssmi
INTEGER_M ::    MDBE1LO = UNDEFDB ! pk9real:lon_1@ssmi
INTEGER_M ::    MDBE1TQ = UNDEFDB ! pk9real:timequal_1@ssmi
INTEGER_M ::    MDBE1DA = UNDEFDB ! YYYYMMDD:date_1@ssmi
INTEGER_M ::    MDBE1TI = UNDEFDB ! HHMMSS:time_1@ssmi
INTEGER_M ::    MDBE1TS = UNDEFDB ! pk9int:surftype_1@ssmi
INTEGER_M ::    MDBE1VS = UNDEFDB ! pk9int:vertsign_1@ssmi
INTEGER_M ::   MDBE1BT1 = UNDEFDB ! pk9real:temp1_1@ssmi
INTEGER_M ::   MDBE1BT2 = UNDEFDB ! pk9real:temp2_1@ssmi
INTEGER_M ::    MDBE2LA = UNDEFDB ! pk9real:lat_2@ssmi
INTEGER_M ::    MDBE2LO = UNDEFDB ! pk9real:lon_2@ssmi
INTEGER_M ::    MDBE2TQ = UNDEFDB ! pk9real:timequal_2@ssmi
INTEGER_M ::    MDBE2DA = UNDEFDB ! YYYYMMDD:date_2@ssmi
INTEGER_M ::    MDBE2TI = UNDEFDB ! HHMMSS:time_2@ssmi
INTEGER_M ::    MDBE2TS = UNDEFDB ! pk9int:surftype_2@ssmi
INTEGER_M ::    MDBE2VS = UNDEFDB ! pk9int:vertsign_2@ssmi
INTEGER_M ::   MDBE2BT1 = UNDEFDB ! pk9real:temp1_2@ssmi
INTEGER_M ::   MDBE2BT2 = UNDEFDB ! pk9real:temp2_2@ssmi
INTEGER_M ::    MDBE3LA = UNDEFDB ! pk9real:lat_3@ssmi
INTEGER_M ::    MDBE3LO = UNDEFDB ! pk9real:lon_3@ssmi
INTEGER_M ::    MDBE3TQ = UNDEFDB ! pk9real:timequal_3@ssmi
INTEGER_M ::    MDBE3DA = UNDEFDB ! YYYYMMDD:date_3@ssmi
INTEGER_M ::    MDBE3TI = UNDEFDB ! HHMMSS:time_3@ssmi
INTEGER_M ::    MDBE3TS = UNDEFDB ! pk9int:surftype_3@ssmi
INTEGER_M ::    MDBE3VS = UNDEFDB ! pk9int:vertsign_3@ssmi
INTEGER_M ::   MDBE3BT1 = UNDEFDB ! pk9real:temp1_3@ssmi
INTEGER_M ::   MDBE3BT2 = UNDEFDB ! pk9real:temp2_3@ssmi
INTEGER_M ::   MDBSSMST = UNDEFDB ! pk9int:surftype@ssmi
INTEGER_M ::   MDB1DSTQ = UNDEFDB ! pk9int:QC_surftype@ssmi
INTEGER_M ::   MDB1DNIT = UNDEFDB ! pk9int:iterno_conv_1dvar@ssmi
INTEGER_M ::   MDB1DFIN = UNDEFDB ! pk9int:failure_1dvar@ssmi
INTEGER_M ::     MDBIES = UNDEFDB ! pk9real:scattering_1dvar@ssmi
INTEGER_M ::   MDBSSISI = UNDEFDB ! pk9real:scattering_indep@ssmi
INTEGER_M ::   MDB1DERR = UNDEFDB ! pk9real:rainrate_1dvar@ssmi
INTEGER_M ::   MDBSSERR = UNDEFDB ! pk9real:rainrate_indep@ssmi
INTEGER_M ::   MDB1DREP = UNDEFDB ! pk9real:tpw_1dvar@ssmi
INTEGER_M ::   MDB1DREW = UNDEFDB ! pk9real:wspeed_1dvar@ssmi
INTEGER_M ::   MDB1DREC = UNDEFDB ! pk9real:clwpath_1dvar@ssmi
INTEGER_M ::   MDBIEREP = UNDEFDB ! pk9real:tpw_indep@ssmi
INTEGER_M ::   MDBIEREW = UNDEFDB ! pk9real:wspeed_indep@ssmi
INTEGER_M ::   MDBIEREC = UNDEFDB ! pk9real:clwpath_indep@ssmi
INTEGER_M ::    MDB1BPS = UNDEFDB ! pk9real:surfpress_1@ssmi_slev
INTEGER_M ::   MDB1BSTS = UNDEFDB ! pk9real:skintemp_1@ssmi_slev
INTEGER_M ::   MDB1B2TS = UNDEFDB ! pk9real:t2m_1@ssmi_slev
INTEGER_M ::   MDB1B2QS = UNDEFDB ! pk9real:q2m_1@ssmi_slev
INTEGER_M ::   MDB1BPWS = UNDEFDB ! pk9real:pwc_1@ssmi_slev
INTEGER_M ::   MDB1BCLS = UNDEFDB ! pk9real:clw_1@ssmi_slev
INTEGER_M ::   MDB1BSUS = UNDEFDB ! pk9real:u10m_1@ssmi_slev
INTEGER_M ::   MDB1BSVS = UNDEFDB ! pk9real:v10m_1@ssmi_slev
INTEGER_M ::   MDB1A2QS = UNDEFDB ! pk9real:q2m_2@ssmi_slev
INTEGER_M ::   MDB1APWS = UNDEFDB ! pk9real:pwc_2@ssmi_slev
INTEGER_M ::   MDB1ACLS = UNDEFDB ! pk9real:clw_2@ssmi_slev
INTEGER_M ::   MDB1ASWS = UNDEFDB ! pk9real:wspeed10m_2@ssmi_slev
INTEGER_M ::   MDBSIPWS = UNDEFDB ! pk9real:indep_pwc@ssmi_slev
INTEGER_M ::   MDBSICLS = UNDEFDB ! pk9real:indep_clw@ssmi_slev
INTEGER_M ::   MDBSISWS = UNDEFDB ! pk9real:indep_wspeed10m@ssmi_slev
INTEGER_M ::   MDB1DVPS = UNDEFDB ! pk9real:press@ssmi_mlev
INTEGER_M ::   MDB1DVBT = UNDEFDB ! pk9real:temp_1@ssmi_mlev
INTEGER_M ::   MDB1DVAT = UNDEFDB ! pk9real:temp_2@ssmi_mlev
INTEGER_M ::   MDB1DVBQ = UNDEFDB ! pk9real:q_1@ssmi_mlev
INTEGER_M ::   MDB1DVAQ = UNDEFDB ! pk9real:q_2@ssmi_mlev
INTEGER_M ::   MDB1DVBC = UNDEFDB ! pk9real:clw_1@ssmi_mlev
INTEGER_M ::   MDB1DVAC = UNDEFDB ! pk9real:clw_2@ssmi_mlev
INTEGER_M :: MDB_procid_AT_index = UNDEFDB ! pk9int:procid@index
INTEGER_M :: MDB_target_AT_index = UNDEFDB ! pk9int:target@index
INTEGER_M :: MDB_kset_AT_index = UNDEFDB ! pk9int:kset@index
INTEGER_M :: MDB_tslot_AT_index = UNDEFDB ! pk9int:tslot@index
INTEGER_M :: MDB_abnob_AT_index = UNDEFDB ! pk9int:abnob@index
INTEGER_M :: MLNK_index2hdr(2) = (/(UNDEFDB, i=1,2)/) ! LINK(hdr)@index
INTEGER_M :: MLNK_hdr2body(2) = (/(UNDEFDB, i=1,2)/) ! LINK(body)@hdr
INTEGER_M :: MLNK_hdr2update(2) = (/(UNDEFDB, i=1,2)/) ! LINK(update)@hdr
INTEGER_M :: MLNK_hdr2errstat(2) = (/(UNDEFDB, i=1,2)/) ! LINK(errstat)@hdr
INTEGER_M :: MLNK_hdr2sat(2) = (/(UNDEFDB, i=1,2)/) ! LINK(sat)@hdr
INTEGER_M :: MLNK_sat2atovs(2) = (/(UNDEFDB, i=1,2)/) ! LINK(atovs)@sat
INTEGER_M :: MLNK_sat2rtovs(2) = (/(UNDEFDB, i=1,2)/) ! LINK(rtovs)@sat
INTEGER_M :: MLNK_sat2ssmi(2) = (/(UNDEFDB, i=1,2)/) ! LINK(ssmi)@sat
INTEGER_M :: MLNK_sat2scatt(2) = (/(UNDEFDB, i=1,2)/) ! LINK(scatt)@sat
INTEGER_M :: MLNK_sat2satob(2) = (/(UNDEFDB, i=1,2)/) ! LINK(satob)@sat
INTEGER_M :: MLNK_sat2reo3(2) = (/(UNDEFDB, i=1,2)/) ! LINK(reo3)@sat
INTEGER_M :: MLNK_atovs2atovs_pred(2) = (/(UNDEFDB, i=1,2)/) ! LINK(atovs_pred)@atovs
INTEGER_M :: MLNK_rtovs2rtovs_slev(2) = (/(UNDEFDB, i=1,2)/) ! LINK(rtovs_slev)@rtovs
INTEGER_M :: MLNK_rtovs2rtovs_mlev(2) = (/(UNDEFDB, i=1,2)/) ! LINK(rtovs_mlev)@rtovs
INTEGER_M :: MLNK_rtovs2rtovs_pred(2) = (/(UNDEFDB, i=1,2)/) ! LINK(rtovs_pred)@rtovs
INTEGER_M :: MLNK_rtovs2rtovs_body(2) = (/(UNDEFDB, i=1,2)/) ! LINK(rtovs_body)@rtovs
INTEGER_M :: MLNK_ssmi2ssmi_slev(2) = (/(UNDEFDB, i=1,2)/) ! LINK(ssmi_slev)@ssmi
INTEGER_M :: MLNK_ssmi2ssmi_mlev(2) = (/(UNDEFDB, i=1,2)/) ! LINK(ssmi_mlev)@ssmi
INTEGER_M :: MLNK_ssmi2ssmi_body(2) = (/(UNDEFDB, i=1,2)/) ! LINK(ssmi_body)@ssmi
INTEGER_M :: MLNK_scatt2scatt_body(2) = (/(UNDEFDB, i=1,2)/) ! LINK(scatt_body)@scatt
INTEGER_M ::     MDBVNM = UNDEFDB ! pk5int:varno@body
INTEGER_M ::     MDBVCO = UNDEFDB ! pk5int:vertco_type@body
INTEGER_M ::    MDBRDFL = UNDEFDB ! DATUM_RDBFLAG_t:rdbflag@body
INTEGER_M ::     MDBFLG = UNDEFDB ! DATUM_FLAG_t:anflag@body
INTEGER_M ::    MDBDSTA = UNDEFDB ! STATUS_t:status@body
INTEGER_M ::    MDBDEV1 = UNDEFDB ! DATUM_EVENT1_t:event1@body
INTEGER_M ::    MDBDBLE = UNDEFDB ! DATUM_BLACKLIST_t:blacklist@body
INTEGER_M ::    MDBESQN = UNDEFDB ! pk5int:entryno@body
INTEGER_M ::     MDBPPP = UNDEFDB ! pk9real:press@body
INTEGER_M ::     MDBPRL = UNDEFDB ! pk9real:press_rl@body
INTEGER_M ::     MDBVAR = UNDEFDB ! real8:obsvalue@body
INTEGER_M :: MDB_aux1_AT_body = UNDEFDB ! pk9real:aux1@body
INTEGER_M ::     MDBOMN = UNDEFDB ! pk9real:an_depar@update
INTEGER_M ::     MDBOMF = UNDEFDB ! pk9real:fg_depar@update
INTEGER_M ::     MDBFOE = UNDEFDB ! pk9real:final_obs_error@errstat
INTEGER_M ::     MDBOER = UNDEFDB ! pk9real:obs_error@errstat
INTEGER_M ::     MDBRER = UNDEFDB ! pk9real:repres_error@errstat
INTEGER_M ::     MDBPER = UNDEFDB ! pk9real:pers_error@errstat
INTEGER_M ::     MDBFGE = UNDEFDB ! pk9real:fg_error@errstat
INTEGER_M ::    MDBFGC1 = UNDEFDB ! pk9real:fg_check_1@update
INTEGER_M ::    MDBFGC2 = UNDEFDB ! pk9real:fg_check_2@update
INTEGER_M ::    MDBIOM0(JPMXUP) = (/(UNDEFDB, i=1,JPMXUP)/) ! pk9real:initial[$NMXUPD]@update
INTEGER_M ::    MDBIFC1(JPMXUP) = (/(UNDEFDB, i=1,JPMXUP)/) ! pk9real:hires[$NMXUPD]@update
INTEGER_M ::    MDBIFC2(JPMXUP) = (/(UNDEFDB, i=1,JPMXUP)/) ! pk9real:lores[$NMXUPD]@update
INTEGER_M ::    MDBIOMN(JPMXUP) = (/(UNDEFDB, i=1,JPMXUP)/) ! pk9real:final[$NMXUPD]@update
INTEGER_M ::    MDBRBVC = UNDEFDB ! pk9int:mf_vertco_type@update
INTEGER_M ::   MDBRBPIO = UNDEFDB ! pk9real:mf_log_p@update
INTEGER_M ::    MDBRBOE = UNDEFDB ! pk9real:mf_stddev@update
INTEGER_M ::    MDBDEV2 = UNDEFDB ! DATUM_EVENT2_t:event2@body
INTEGER_M ::    MDBSYPC = UNDEFDB ! pk9int:ppcode@body
INTEGER_M ::   MDBTELID = UNDEFDB ! LEVEL_t:level@body
INTEGER_M ::   MDBPILID = UNDEFDB ! LEVEL_t:level@body
INTEGER_M ::    MDBTORB = UNDEFDB ! pk9real:biascorr@body
INTEGER_M ::    MDB1DVC = UNDEFDB ! pk9real:radcost@rtovs_body
INTEGER_M ::   MDBTORDE = UNDEFDB ! pk9real:depar@rtovs_body
INTEGER_M ::   MDBTORBA = UNDEFDB ! pk9real:biascorr@body
INTEGER_M ::    MDBSSRB = UNDEFDB ! pk9real:biascorr@body
INTEGER_M ::   MDBS1DVC = UNDEFDB ! pk9real:radcost@ssmi_body
INTEGER_M ::   MDBSSRDE = UNDEFDB ! pk9real:depar@ssmi_body
INTEGER_M ::   MDBSSCCF = UNDEFDB ! pk9real:frequency@ssmi_body
INTEGER_M ::   MDBSSCBW = UNDEFDB ! pk9real:bandwidth@ssmi_body
INTEGER_M ::   MDBSSANP = UNDEFDB ! pk9real:polarisation@ssmi_body
INTEGER_M ::   MDBSCBAA = UNDEFDB ! pk9real:azimuth@scatt_body
INTEGER_M ::   MDBSCBIA = UNDEFDB ! pk9real:incidence@scatt_body
INTEGER_M ::    MDBSCKP = UNDEFDB ! pk9real:Kp@scatt_body
INTEGER_M ::   MDBSCIRF = UNDEFDB ! pk9real:invresid_1@scatt_body
INTEGER_M ::   MDBSCIRS = UNDEFDB ! pk9real:invresid_2@scatt_body
INTEGER_M ::   MDBSCDIS = UNDEFDB ! pk9real:dirskill@scatt_body
INTEGER_M ::   MDB_satid_AT_sat = UNDEFDB ! pk5int:satid@sat
INTEGER_M ::   MDBRO3IT = UNDEFDB ! pk9int:instrument_type@reo3
INTEGER_M ::   MDBRO3PT = UNDEFDB ! pk5int:product_type@reo3
INTEGER_M ::  MDBRO3LA1 = UNDEFDB ! pk9real:lat_fovcorner_1@reo3
INTEGER_M ::  MDBRO3LO1 = UNDEFDB ! pk9real:lon_fovcorner_1@reo3
INTEGER_M ::  MDBRO3LA2 = UNDEFDB ! pk9real:lat_fovcorner_2@reo3
INTEGER_M ::  MDBRO3LO2 = UNDEFDB ! pk9real:lon_fovcorner_2@reo3
INTEGER_M ::  MDBRO3LA3 = UNDEFDB ! pk9real:lat_fovcorner_3@reo3
INTEGER_M ::  MDBRO3LO3 = UNDEFDB ! pk9real:lon_fovcorner_3@reo3
INTEGER_M ::  MDBRO3LA4 = UNDEFDB ! pk9real:lat_fovcorner_4@reo3
INTEGER_M ::  MDBRO3LO4 = UNDEFDB ! pk9real:lon_fovcorner_4@reo3
INTEGER_M ::  MDBRO3SOE = UNDEFDB ! pk9real:solar_elevation@reo3
INTEGER_M ::  MDBRO3FOV = UNDEFDB ! pk9int:fov@reo3
INTEGER_M ::  MDBRO3CLC = UNDEFDB ! pk9real:cloud_cover@reo3
INTEGER_M ::   MDBRO3CP = UNDEFDB ! pk9real:cloud_top_press@reo3
INTEGER_M ::   MDBRO3QR = UNDEFDB ! pk5int:quality_retrieval@reo3
INTEGER_M ::   MDBRO3NL = UNDEFDB ! pk9int:number_layers@reo3
INTEGER_M ::   MDB_cldptop1_AT_atovs = UNDEFDB ! pk9real:cldptop1@atovs
INTEGER_M ::   MDB_cldne1_AT_atovs = UNDEFDB   ! pk9real:cldne1@atovs
INTEGER_M ::   MDB_cldptop2_AT_atovs = UNDEFDB ! pk9real:cldptop2@atovs
INTEGER_M ::   MDB_cldne2_AT_atovs = UNDEFDB   ! pk9real:cldne2@atovs
INTEGER_M ::   MDB_cldptop3_AT_atovs = UNDEFDB ! pk9real:cldptop3@atovs
INTEGER_M ::   MDB_cldne3_AT_atovs = UNDEFDB   ! pk9real:cldne3@atovs
!================================================================
!=== The following used to be in YOMDBAUX.F90 prior to CY23R3 ===
!    Unified on 11/10/2000 by SS
!================================================================
! Auxiliary and internal stuff for database hiding layer
INTEGER_M, PARAMETER :: JPMAXSIMVIEWS = 16
!***  Observational array lengths
INTEGER_M :: NROWS_ROBHDR = 0
INTEGER_M :: NCOLS_ROBHDR = 0
INTEGER_M :: NROWS_SATSLEV = 0
INTEGER_M :: NCOLS_SATSLEV = 0
INTEGER_M :: NROWS_SATPRED = 0
INTEGER_M :: NCOLS_SATPRED = 0
INTEGER_M :: NROWS_SATBODY = 0
INTEGER_M :: NCOLS_SATBODY = 0
INTEGER_M :: NROWS_SATHDR = 0
INTEGER_M :: NCOLS_SATHDR = 0
INTEGER_M :: NROWS_MOBODY = 0
INTEGER_M :: NCOLS_MOBODY = 0
INTEGER_M :: NROWS_MOBHDR = 0
INTEGER_M :: NCOLS_MOBHDR = 0
INTEGER_M :: NROWS_SATMLEV = 0
INTEGER_M :: NCOLS_SATMLEV = 0
INTEGER_M :: NROWS_ROBODY = 0
INTEGER_M :: NCOLS_ROBODY = 0
INTEGER_M :: NROWS_MOBSU = 0
INTEGER_M :: NCOLS_MOBSU = 0
INTEGER_M :: NROWS_ROBSU = 0
INTEGER_M :: NCOLS_ROBSU = 0
INTEGER_M :: NROWS_ROBDDR = 0
INTEGER_M :: NCOLS_ROBDDR = 0
!*** Disable UNMAPDB-function
LOGICAL :: LUNMAPDB_DO = .TRUE.
!*** Non-IFS/ARPEGE related dynamic MDB-pointers
!*** PREODB, BUFRBASE and PRESCREEN specific
INTEGER_M, PARAMETER :: JP_MAXDESC = 10
INTEGER_M, PARAMETER :: JP_MAXDUPL = 16
INTEGER_M :: MDB_source_AT_desc   = UNDEFDB
INTEGER_M :: MDB_version_AT_desc  = UNDEFDB
INTEGER_M :: MDB_acl_AT_desc      = UNDEFDB
INTEGER_M :: MDB_creadate_AT_desc = UNDEFDB
INTEGER_M :: MDB_creatime_AT_desc = UNDEFDB
INTEGER_M :: MDB_creaby_AT_desc   = UNDEFDB
INTEGER_M :: MDB_moddate_AT_desc  = UNDEFDB
INTEGER_M :: MDB_modtime_AT_desc  = UNDEFDB
INTEGER_M :: MDB_modby_AT_desc    = UNDEFDB
INTEGER_M :: MDB_fulldesc_AT_desc(JP_MAXDESC) = (/(UNDEFDB, i=1,JP_MAXDESC)/)
INTEGER_M :: MLNK_desc2hdr(2) = (/(UNDEFDB, i=1,2)/)
INTEGER_M :: MLNK_hdr2bufr(2) = (/(UNDEFDB, i=1,2)/)
INTEGER_M :: MDB_subclass_AT_hdr = UNDEFDB
INTEGER_M :: MDB_rdbtype_AT_hdr  = UNDEFDB
INTEGER_M :: MDB_subtype_AT_hdr  = UNDEFDB ! pk5int:subtype@hdr
INTEGER_M :: MDB_bufrtype_AT_hdr = UNDEFDB
INTEGER_M :: MDB_flag_AT_hdr     = UNDEFDB
INTEGER_M :: MDB_numlev_AT_hdr   = UNDEFDB
INTEGER_M :: MDB_duplseqno_AT_hdr(JP_MAXDUPL) = (/(UNDEFDB, i=1,JP_MAXDUPL)/)
INTEGER_M :: MDB_varno_presence_AT_hdr = UNDEFDB ! varno_presence_t:varno_presence@hdr
INTEGER_M :: MDB_msg_AT_bufr     = UNDEFDB
INTEGER_M :: MDB_thinbox_AT_hdr  = UNDEFDB
INTEGER_M :: MDB_msec_AT_hdr     = UNDEFDB
INTEGER_M :: MDB_satid_AT_hdr    = UNDEFDB
INTEGER_M :: MDB_orbit_AT_hdr    = UNDEFDB
INTEGER_M :: MDB_fov_AT_hdr      = UNDEFDB
INTEGER_M :: MDB_scanline_AT_hdr = UNDEFDB
INTEGER_M :: MDB_zenith_AT_hdr   = UNDEFDB
INTEGER_M :: MLNK_hdr2inbufr(2)  = (/(UNDEFDB, i=1,2)/)
INTEGER_M :: MDB_msg_AT_inbufr   = UNDEFDB
INTEGER_M :: MLNK_hdr2outbufr(2) = (/(UNDEFDB, i=1,2)/)
INTEGER_M :: MDB_msg_AT_outbufr  = UNDEFDB
!*** End of PREODB, BUFRBASE and PRESCREEN specific
END MODULE YOMDB
