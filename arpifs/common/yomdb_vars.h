!*** Note: MAKE SURE ALL VARIABLES ARE IN lowercase !!
!    Please make sure that variable lengths do not exceed 31 chars (a F90-std limit) !
!    If you want to know what is what, please look at /cc/rd/odb/cma2odb/initmdb.F90
CHARACTER(LEN=128) :: cactiveretr
logical :: lactiveretr
logical :: allocated_satpred
logical :: allocated_satslev
!***  Observational array lengths
INTEGER_M :: nrows_robhdr
INTEGER_M :: ncols_robhdr
INTEGER_M :: nrows_satslev
INTEGER_M :: ncols_satslev
INTEGER_M :: nrows_satpred
INTEGER_M :: ncols_satpred
INTEGER_M :: nrows_satbody
INTEGER_M :: ncols_satbody
INTEGER_M :: nrows_sathdr
INTEGER_M :: ncols_sathdr
INTEGER_M :: nrows_mobody
INTEGER_M :: ncols_mobody
INTEGER_M :: nrows_mobhdr
INTEGER_M :: ncols_mobhdr
INTEGER_M :: nrows_satmlev
INTEGER_M :: ncols_satmlev
INTEGER_M :: nrows_robody
INTEGER_M :: ncols_robody
INTEGER_M :: nrows_mobsu
INTEGER_M :: ncols_mobsu
INTEGER_M :: nrows_robsu
INTEGER_M :: ncols_robsu
INTEGER_M :: nrows_robddr
INTEGER_M :: ncols_robddr
!***  observational arrays
REAL_B   , pointer :: robhdr(:,:)
REAL_B   , pointer :: satslev(:,:)
REAL_B   , pointer :: satpred(:,:)
REAL_B   , pointer :: satbody(:,:)
REAL_B   , pointer :: sathdr(:,:) ! sometimes TARGET
INTEGER_M, pointer :: mobody(:,:)
INTEGER_M, pointer :: mobhdr(:,:)
REAL_B   , pointer :: satmlev(:,:)
REAL_B   , pointer :: robody(:,:)
!***  for obs-setup retrievals obs_boxes, obatabs, mkglobstab, suobarea, ecset, smtov
INTEGER_M, pointer :: mobsu(:,:)
REAL_B,    pointer :: robsu(:,:)
!***  link between header & body
INTEGER_M, pointer :: mlnkh2b(:)
!***  link between header & satellite multilevel data
INTEGER_M, pointer :: mlnkh2sat(:)
!***  ddrs
REAL_B, pointer :: robddr(:,:)
!*** dynamic mdb-pointers
INTEGER_M :: mdb_ddrno_at_ddrs  ! 'ddrno@ddrs' 
INTEGER_M :: mdb_wordno_at_ddrs  ! 'wordno@ddrs' 
INTEGER_M :: mdb_bulkdata_at_ddrs  ! 'bulkdata@ddrs' 
INTEGER_M :: mdb_andate_at_desc  ! 'andate@desc' 
INTEGER_M :: mdb_antime_at_desc  ! 'antime@desc' 
INTEGER_M :: mdb_expver_at_desc ! 'expver@desc' 
INTEGER_M :: mlnk_desc2ddrs(2) 
INTEGER_M :: mlnk_desc2index(2) 
INTEGER_M :: mdbonm ! 'seqno@hdr'
INTEGER_M :: mdbotp ! 'obstype@hdr'
INTEGER_M :: mdboch ! 'obschar@hdr'
INTEGER_M :: mdbdat ! 'date@hdr'
INTEGER_M :: mdbetm ! 'time@hdr'
INTEGER_M :: mdbrfl ! 'rdbflag@hdr'
INTEGER_M :: mdbrst ! 'status@hdr'
INTEGER_M :: mdbrev1 ! 'event1@hdr'
INTEGER_M :: mdbrble ! 'blacklist@hdr'
INTEGER_M :: mdbbox ! 'sortbox@hdr'
INTEGER_M :: mdbstd ! 'sitedep@hdr'
INTEGER_M :: mdbsid ! 'statid@hdr'
INTEGER_M :: mdblat ! 'lat@hdr'
INTEGER_M :: mdblon ! 'lon@hdr'
INTEGER_M :: mdbalt ! 'stalt@hdr'
INTEGER_M :: mdbmor ! 'modoro@hdr'
INTEGER_M :: mdbtla ! 'trlat@hdr'
INTEGER_M :: mdbtlo ! 'trlon@hdr'
INTEGER_M :: mdbins ! 'instspec@hdr'
INTEGER_M :: mdbrev2 ! 'event2@hdr'
INTEGER_M :: mdbhoans ! 'anemoht@hdr'
INTEGER_M :: mdbhoand ! 'anemoht@hdr'
INTEGER_M :: mdbhoant ! 'anemoht@hdr'
INTEGER_M :: mdbhoanp ! 'anemoht@hdr'
INTEGER_M :: mdbhobas ! 'baroht@hdr'
INTEGER_M :: mdbhobad ! 'baroht@hdr'
INTEGER_M :: mdbhobat ! 'baroht@hdr'
INTEGER_M :: mdbhobap ! 'baroht@hdr'
INTEGER_M :: mdbsbcmm ! 'comp_method@satob'
INTEGER_M :: mdbsbiup ! 'instdata@satob'
INTEGER_M :: mdbsbdpt ! 'dataproc@satob'
INTEGER_M :: mdbsbqi1 ! 'qi_1@satob'
INTEGER_M :: mdbsbqi2 ! 'qi_2@satob'
INTEGER_M :: mdbsbqi3 ! 'qi_3@satob'
INTEGER_M ::   mdb_tb_at_satob ! 'tb@satob' 
INTEGER_M ::   mdb_t_at_satob ! 't@satob' 
INTEGER_M ::   mdb_zenith_at_satob ! 'zenith@satob' 
INTEGER_M ::   mdb_shear_at_satob ! 'shear@satob' 
INTEGER_M ::   mdb_t200_at_satob  ! 't200@satob' 
INTEGER_M ::   mdb_t500_at_satob ! 't500@satob' 
INTEGER_M ::   mdb_top_mean_t_at_satob ! 'top_mean_t@satob' 
INTEGER_M ::   mdb_top_wv_at_satob ! 'top_wv@satob' 
INTEGER_M ::   mdb_dt_by_dp_at_satob ! 'dt_by_dp@satob' 
INTEGER_M ::   mdb_p_best_at_satob ! 'p_best@satob' 
INTEGER_M ::   mdb_u_best_at_satob ! 'u_best@satob' 
INTEGER_M ::   mdb_v_best_at_satob ! 'v_best@satob' 
INTEGER_M ::   mdb_p_old_at_satob ! 'p_old@satob' 
INTEGER_M ::   mdb_u_old_at_satob ! 'u_old@satob' 
INTEGER_M ::   mdb_v_old_at_satob ! 'v_old@satob' 
INTEGER_M ::   mdb_weight_at_satob(jpmx_satob_weight) ! 'weight@satob' 
INTEGER_M :: mdbsoe ! 'solar_elevation@rtovs'
INTEGER_M :: mdbchu ! 'numchan@rtovs'
INTEGER_M :: mdbdpt ! 'dataproc@rtovs'
INTEGER_M :: mdbslc ! 'loc_counter@rtovs'
INTEGER_M :: mdbvs1 ! 'vertsign_1@rtovs'
INTEGER_M :: mdbozo ! 'ozone@rtovs'
INTEGER_M :: mdbvs2 ! 'vertsign_2@rtovs'
INTEGER_M :: mdbpp1 ! 'press_1@rtovs'
INTEGER_M :: mdbclc ! 'cloud_cover@rtovs'
INTEGER_M :: mdbvs3 ! 'vertsign_3@rtovs'
INTEGER_M :: mdblsq ! 'landsea@rtovs'
INTEGER_M :: mdbhls ! 'landsurf_height@rtovs'
INTEGER_M :: mdbskt ! 'skintemp@rtovs'
INTEGER_M :: mdbpp2 ! 'press_2@rtovs'
INTEGER_M :: mdbvs4 ! 'vertsign_4@rtovs'
INTEGER_M :: mdb1dit ! 'iterno_1dvar@rtovs'
INTEGER_M :: mdb1der ! 'error_1dvar@rtovs'
INTEGER_M :: mdb1derr ! 'rainrate_1dvar@ssmi'
INTEGER_M :: mdb1dcu ! 'channel_1dvar_0@rtovs'
INTEGER_M :: mdb1dcu1 ! 'channel_1dvar_1@rtovs'
INTEGER_M :: mdb1dpf ! 'presat_flags@rtovs'
INTEGER_M :: mdb11din ! 'iterno_conv_1dvar@rtovs'
INTEGER_M :: mdb11dfi ! 'failure_1dvar@rtovs'
INTEGER_M :: mdb1dbp ! 'surfpress_1@rtovs_slev'
INTEGER_M :: mdb1dap ! 'surfpress_2@rtovs_slev'
INTEGER_M :: mdb1dbst ! 'skintemp_1@rtovs_slev'
INTEGER_M :: mdb1dast ! 'skintemp_2@rtovs_slev'
INTEGER_M :: mdb1db2t ! 't2m_1@rtovs_slev'
INTEGER_M :: mdb1da2t ! 't2m_2@rtovs_slev'
INTEGER_M :: mdb1db2q ! 'q2m_1@rtovs_slev'
INTEGER_M :: mdb1da2q ! 'q2m_2@rtovs_slev'
INTEGER_M :: mdb1dbme ! 'mwave_surfemiss_1@rtovs_slev'
INTEGER_M :: mdb1dame ! 'mwave_surfemiss_2@rtovs_slev'
INTEGER_M :: mdb1dbto ! 'totcol_ozone_1@rtovs_slev'
INTEGER_M :: mdb1dato ! 'totcol_ozone_2@rtovs_slev'
INTEGER_M :: mdb1dbcp ! 'cloud_top_press_1@rtovs_slev'
INTEGER_M :: mdb1dacp ! 'cloud_top_press_2@rtovs_slev'
INTEGER_M :: mdb1dbca ! 'cloud_amount_1@rtovs_slev'
INTEGER_M :: mdb1daca ! 'cloud_amount_2@rtovs_slev'
INTEGER_M :: mdb1dvp ! 'press@rtovs_mlev'
INTEGER_M :: mdb1dvt1 ! 'temp_1@rtovs_mlev'
INTEGER_M :: mdb1dvt2 ! 'temp_2@rtovs_mlev'
INTEGER_M :: mdb1dvq1 ! 'q_1@rtovs_mlev'
INTEGER_M :: mdb1dvq2 ! 'q_2@rtovs_mlev'
INTEGER_M :: mdb1dvo1 ! 'ozone_1@rtovs_mlev'
INTEGER_M :: mdb1dvo2 ! 'ozone_2@rtovs_mlev'
INTEGER_M :: mdb1bcp1 ! 'predictor_1@rtovs_pred'
INTEGER_M :: mdb1bcp2 ! 'predictor_2@rtovs_pred'
INTEGER_M :: mdb1bcp3 ! 'predictor_3@rtovs_pred'
INTEGER_M :: mdb1bcp4 ! 'predictor_4@rtovs_pred'
INTEGER_M :: mdb1bcp5 ! 'predictor_5@rtovs_pred'
INTEGER_M :: mdb1bcp6 ! 'predictor_6@rtovs_pred'
INTEGER_M :: mdb1bcp7 ! 'predictor_7@rtovs_pred'
INTEGER_M :: mdb1bcp8 ! 'predictor_8@rtovs_pred'
INTEGER_M :: mdb1bcp9 ! 'predictor_9@rtovs_pred'
INTEGER_M :: mdb1bcp10 ! 'predictor_10@rtovs_pred'
INTEGER_M :: mdb1bcp11 ! 'predictor_11@rtovs_pred'
INTEGER_M :: mdb1bcp12 ! 'predictor_12@rtovs_pred'
INTEGER_M :: mdb1bcp13 ! 'predictor_13@rtovs_pred'
INTEGER_M :: mdb1bcp14 ! 'predictor_14@rtovs_pred'
INTEGER_M :: mdb1bcp15 ! 'predictor_15@rtovs_pred'
INTEGER_M :: mdb1bcp16 ! 'predictor_16@rtovs_pred'
INTEGER_M :: mdbssia ! 'sensor@hdr'
INTEGER_M :: mdbscla ! 'scanline@atovs'
INTEGER_M :: mdbfova ! 'fov@atovs'
INTEGER_M :: mdbstha ! 'station_height@atovs'
INTEGER_M :: mdbsaza ! 'zenith@atovs'
INTEGER_M :: mdbsaba ! 'bearing_azimuth@atovs'
INTEGER_M :: mdbsoza ! 'solar_zenith@atovs'
INTEGER_M :: mdbsoba ! 'solar_azimuth@atovs'
INTEGER_M :: mdbvs3a ! 'vertsign_3@atovs'
INTEGER_M :: mdblsqa ! 'landsea@atovs'
INTEGER_M :: mdbhlsa ! 'landsurf_height@atovs'
INTEGER_M :: mdbskta ! 'skintemp@atovs'
INTEGER_M :: mdbpp2a ! 'press_2@atovs'
INTEGER_M :: mdbvs4a ! 'vertsign_4@atovs'
INTEGER_M :: mdb1dita ! 'iterno_1dvar@atovs'
INTEGER_M :: mdb1dera ! 'error_1dvar@atovs'
INTEGER_M :: mdb1dcua ! 'channel_1dvar_0@atovs'
INTEGER_M :: mdb1dcu1a ! 'channel_1dvar_1@atovs'
INTEGER_M :: mdb1dpfa ! 'presat_flags@atovs'
INTEGER_M :: mdb11dina ! 'iterno_conv_1dvar@atovs'
INTEGER_M :: mdb11dfia ! 'failure_1dvar@atovs'
INTEGER_M :: mdb1bcp1a ! 'predictor_1@atovs_pred'
INTEGER_M :: mdb1bcp2a ! 'predictor_2@atovs_pred'
INTEGER_M :: mdb1bcp3a ! 'predictor_3@atovs_pred'
INTEGER_M :: mdb1bcp4a ! 'predictor_4@atovs_pred'
INTEGER_M :: mdb1bcp5a ! 'predictor_5@atovs_pred'
INTEGER_M :: mdb1bcp6a ! 'predictor_6@atovs_pred'
INTEGER_M :: mdb1bcp7a ! 'predictor_7@atovs_pred'
INTEGER_M :: mdb1bcp8a ! 'predictor_8@atovs_pred'
INTEGER_M :: mdb1bcp9a ! 'predictor_9@atovs_pred'
INTEGER_M :: mdb1bcp10a ! 'predictor_10@atovs_pred'
INTEGER_M :: mdb1bcp11a ! 'predictor_11@atovs_pred'
INTEGER_M :: mdb1bcp12a ! 'predictor_12@atovs_pred'
INTEGER_M :: mdb1bcp13a ! 'predictor_13@atovs_pred'
INTEGER_M :: mdb1bcp14a ! 'predictor_14@atovs_pred'
INTEGER_M :: mdb1bcp15a ! 'predictor_15@atovs_pred'
INTEGER_M :: mdb1bcp16a ! 'predictor_16@atovs_pred'
INTEGER_M :: mdb1bcpts1(jpmxup) ! skintemp[$NMXUPD]@atovs_pred
INTEGER_M :: mdbscsat ! 'track@scatt'
INTEGER_M :: mdbsccno ! 'cellno@scatt'
INTEGER_M :: mdbscpfl ! 'prodflag@scatt'
INTEGER_M :: mdborno ! 'orbit@ssmi'
INTEGER_M :: mdbslno ! 'scanline@ssmi'
INTEGER_M :: mdbpnas ! 'scanpos@ssmi'
INTEGER_M :: mdbtos ! 'typesurf@ssmi'
INTEGER_M :: mdbvsg ! 'vertsign@ssmi'
INTEGER_M :: mdbzan ! 'zenith@ssmi'
INTEGER_M :: mdbe1la ! 'lat_1@ssmi'
INTEGER_M :: mdbe1lo ! 'lon_1@ssmi'
INTEGER_M :: mdbe1tq ! 'timequal_1@ssmi'
INTEGER_M :: mdbe1da ! 'date_1@ssmi'
INTEGER_M :: mdbe1ti ! 'time_1@ssmi'
INTEGER_M :: mdbe1ts ! 'surftype_1@ssmi'
INTEGER_M :: mdbe1vs ! 'vertsign_1@ssmi'
INTEGER_M :: mdbe1bt1 ! 'temp1_1@ssmi'
INTEGER_M :: mdbe1bt2 ! 'temp2_1@ssmi'
INTEGER_M :: mdbe2la ! 'lat_2@ssmi'
INTEGER_M :: mdbe2lo ! 'lon_2@ssmi'
INTEGER_M :: mdbe2tq ! 'timequal_2@ssmi'
INTEGER_M :: mdbe2da ! 'date_2@ssmi'
INTEGER_M :: mdbe2ti ! 'time_2@ssmi'
INTEGER_M :: mdbe2ts ! 'surftype_2@ssmi'
INTEGER_M :: mdbe2vs ! 'vertsign_2@ssmi'
INTEGER_M :: mdbe2bt1 ! 'temp1_2@ssmi'
INTEGER_M :: mdbe2bt2 ! 'temp2_2@ssmi'
INTEGER_M :: mdbe3la ! 'lat_3@ssmi'
INTEGER_M :: mdbe3lo ! 'lon_3@ssmi'
INTEGER_M :: mdbe3tq ! 'timequal_3@ssmi'
INTEGER_M :: mdbe3da ! 'date_3@ssmi'
INTEGER_M :: mdbe3ti ! 'time_3@ssmi'
INTEGER_M :: mdbe3ts ! 'surftype_3@ssmi'
INTEGER_M :: mdbe3vs ! 'vertsign_3@ssmi'
INTEGER_M :: mdbe3bt1 ! 'temp1_3@ssmi'
INTEGER_M :: mdbe3bt2 ! 'temp2_3@ssmi'
INTEGER_M :: mdbssmst ! 'surftype@ssmi'
INTEGER_M :: mdb1dstq ! 'qc_surftype@ssmi'
INTEGER_M :: mdb1dnit ! 'iterno_conv_1dvar@ssmi'
INTEGER_M :: mdb1dfin ! 'failure_1dvar@ssmi'
INTEGER_M :: mdbies ! 'scattering_1dvar@ssmi'
INTEGER_M :: mdbssisi ! 'scattering_indep@ssmi'
INTEGER_M :: mdbsserr ! 'rainrate_indep@ssmi'
INTEGER_M :: mdb1drep ! 'tpw_1dvar@ssmi'
INTEGER_M :: mdb1drew ! 'wspeed_1dvar@ssmi'
INTEGER_M :: mdb1drec ! 'clwpath_1dvar@ssmi'
INTEGER_M :: mdbierep ! 'tpw_indep@ssmi'
INTEGER_M :: mdbierew ! 'wspeed_indep@ssmi'
INTEGER_M :: mdbierec ! 'clwpath_indep@ssmi'
INTEGER_M :: mdb1bps ! 'surfpress_1@ssmi_slev'
INTEGER_M :: mdb1bsts ! 'skintemp_1@ssmi_slev'
INTEGER_M :: mdb1b2ts ! 't2m_1@ssmi_slev'
INTEGER_M :: mdb1b2qs ! 'q2m_1@ssmi_slev'
INTEGER_M :: mdb1bpws ! 'pwc_1@ssmi_slev'
INTEGER_M :: mdb1bcls ! 'clw_1@ssmi_slev'
INTEGER_M :: mdb1bsus ! 'u10m_1@ssmi_slev'
INTEGER_M :: mdb1bsvs ! 'v10m_1@ssmi_slev'
INTEGER_M :: mdb1a2qs ! 'q2m_2@ssmi_slev'
INTEGER_M :: mdb1apws ! 'pwc_2@ssmi_slev'
INTEGER_M :: mdb1acls ! 'clw_2@ssmi_slev'
INTEGER_M :: mdb1asws ! 'wspeed10m_2@ssmi_slev'
INTEGER_M :: mdbsipws ! 'indep_pwc@ssmi_slev'
INTEGER_M :: mdbsicls ! 'indep_clw@ssmi_slev'
INTEGER_M :: mdbsisws ! 'indep_wspeed10m@ssmi_slev'
INTEGER_M :: mdb1dvps ! 'press@ssmi_mlev'
INTEGER_M :: mdb1dvbt ! 'temp_1@ssmi_mlev'
INTEGER_M :: mdb1dvat ! 'temp_2@ssmi_mlev'
INTEGER_M :: mdb1dvbq ! 'q_1@ssmi_mlev'
INTEGER_M :: mdb1dvaq ! 'q_2@ssmi_mlev'
INTEGER_M :: mdb1dvbc ! 'clw_1@ssmi_mlev'
INTEGER_M :: mdb1dvac ! 'clw_2@ssmi_mlev'
INTEGER_M :: mdb_procid_at_index  ! 'procid@index' 
INTEGER_M :: mdb_target_at_index  ! 'target@index' 
INTEGER_M :: mdb_kset_at_index  ! 'kset@index' 
INTEGER_M :: mdb_tslot_at_index  ! 'tslot@index' 
INTEGER_M :: mdb_abnob_at_index  ! 'abnob@index' 
INTEGER_M :: mdb_mapomm_at_index ! 'mapomm@index'
INTEGER_M :: mdb_ident_at_hdr ! 'ident@hdr' 
!INTEGER_M :: mdb_thinningkey_at_hdr(3) ! 'thinningkey[3]@hdr' 
INTEGER_M :: mdb_thinningboxkey1_at_hdr ! 'thinningboxkey1@hdr' 
INTEGER_M :: mdb_thinningboxkey2_at_hdr ! 'thinningboxkey2@hdr' 
INTEGER_M :: mdb_thinningboxkey3_at_hdr ! 'thinningboxkey3@hdr' 
INTEGER_M :: mdb_thinningtimekey_at_hdr ! 'thinningtimekey@hdr' 
INTEGER_M :: mlnk_index2hdr(2) 
INTEGER_M :: mlnk_hdr2body(2) 
INTEGER_M :: mlnk_hdr2update(2,jpmxup) 
INTEGER_M :: mlnk_hdr2errstat(2) 
INTEGER_M :: mlnk_hdr2sat(2) 
INTEGER_M :: mlnk_sat2atovs(2) 
INTEGER_M :: mlnk_sat2reo3(2)
INTEGER_M :: mlnk_sat2rtovs(2) 
INTEGER_M :: mlnk_sat2ssmi(2) 
INTEGER_M :: mlnk_sat2scatt(2) 
INTEGER_M :: mlnk_sat2satob(2) 
INTEGER_M :: mlnk_atovs2atovs_pred(2) 
INTEGER_M :: mlnk_rtovs2rtovs_slev(2) 
INTEGER_M :: mlnk_rtovs2rtovs_mlev(2) 
INTEGER_M :: mlnk_rtovs2rtovs_pred(2) 
INTEGER_M :: mlnk_rtovs2rtovs_body(2) 
INTEGER_M :: mlnk_ssmi2ssmi_slev(2) 
INTEGER_M :: mlnk_ssmi2ssmi_mlev(2) 
INTEGER_M :: mlnk_ssmi2ssmi_body(2) 
INTEGER_M :: mlnk_scatt2scatt_body(2) 
INTEGER_M :: mdbvnm ! 'varno@body'
INTEGER_M :: mdbvco ! 'vertco_type@body'
INTEGER_M :: mdbrdfl ! 'rdbflag@body'
INTEGER_M :: mdbflg ! 'anflag@body'
INTEGER_M :: mdbdsta ! 'status@body'
INTEGER_M :: mdbdev1 ! 'event1@body'
INTEGER_M :: mdbdble ! 'blacklist@body'
INTEGER_M :: mdbesqn ! 'entryno@body'
INTEGER_M :: mdbppp ! 'press@body'
INTEGER_M :: mdbprl ! 'press_rl@body'
INTEGER_M :: mdbvar ! 'obsvalue@body'
INTEGER_M :: mdb_aux1_at_body  ! 'aux1@body' 
INTEGER_M :: mdbomn ! 'an_depar@body'
INTEGER_M :: mdbomf ! 'fg_depar@body'
INTEGER_M :: mdbfoe ! 'final_obs_error@errstat'
INTEGER_M :: mdboer ! 'obs_error@errstat'
INTEGER_M :: mdbrer ! 'repres_error@errstat'
INTEGER_M :: mdbper ! 'pers_error@errstat'
INTEGER_M :: mdbfge ! 'fg_error@errstat'
INTEGER_M :: mdbfgc1 ! 'fg_check_1@body'
INTEGER_M :: mdbfgc2 ! 'fg_check_2@body'
INTEGER_M ::    mdbiom0(jpmxup) ! initial@update[$NMXUPD]
INTEGER_M ::    mdbifc1(jpmxup) ! hires@update[$NMXUPD]
INTEGER_M ::    mdbifc2(jpmxup) ! lores@update[$NMXUPD]
INTEGER_M ::    mdbiomn(jpmxup) ! final@update[$NMXUPD]
INTEGER_M :: mdbrbvc ! 'mf_vertco_type@body'
INTEGER_M :: mdbrbpio ! 'mf_log_p@body'
INTEGER_M :: mdbrboe ! 'mf_stddev@body'
INTEGER_M :: mdbdev2 ! 'event2@body'
INTEGER_M :: mdbsypc ! 'ppcode@body'
INTEGER_M :: mdbtelid ! 'level@body'
INTEGER_M :: mdbpilid ! 'level@body'
INTEGER_M :: mdbtorb ! 'biascorr@body'
INTEGER_M :: mdb1dvc ! 'radcost@rtovs_body'
INTEGER_M :: mdbtorde ! 'depar@rtovs_body'
INTEGER_M :: mdbtorba ! 'biascorr@body'
INTEGER_M :: mdbssrb ! 'biascorr@body'
INTEGER_M :: mdbs1dvc ! 'radcost@ssmi_body'
INTEGER_M :: mdbssrde ! 'depar@ssmi_body'
INTEGER_M :: mdbssccf ! 'frequency@ssmi_body'
INTEGER_M :: mdbsscbw ! 'bandwidth@ssmi_body'
INTEGER_M :: mdbssanp ! 'polarisation@ssmi_body'
INTEGER_M :: mdbscbaa ! 'azimuth@scatt_body'
INTEGER_M :: mdbscbia ! 'incidence@scatt_body'
INTEGER_M :: mdbsckp ! 'kp@scatt_body'
INTEGER_M :: mdbscirf ! 'invresid_1@scatt_body'
INTEGER_M :: mdbscirs ! 'invresid_2@scatt_body'
INTEGER_M :: mdbscdis ! 'dirskill@scatt_body'
INTEGER_M ::   mdb_satid_at_sat  ! 'satid@sat' 
INTEGER_M ::   mdb_cldptop1_at_atovs  ! 'cldptop1@atovs' 
INTEGER_M ::   mdb_cldne1_at_atovs  ! 'cldne1@atovs' 
INTEGER_M ::   mdb_cldptop2_at_atovs  ! 'cldptop2@atovs' 
INTEGER_M ::   mdb_cldne2_at_atovs  ! 'cldne2@atovs' 
INTEGER_M ::   mdb_cldptop3_at_atovs  ! 'cldptop3@atovs' 
INTEGER_M ::   mdb_cldne3_at_atovs  ! 'cldne3@atovs' 
INTEGER_M :: mdbro3it ! 'instrument_type@reo3'
INTEGER_M :: mdbro3pt ! 'product_type@reo3'
INTEGER_M :: mdbro3la1 ! 'lat_fovcorner_1@reo3'
INTEGER_M :: mdbro3lo1 ! 'lon_fovcorner_1@reo3'
INTEGER_M :: mdbro3la2 ! 'lat_fovcorner_2@reo3'
INTEGER_M :: mdbro3lo2 ! 'lon_fovcorner_2@reo3'
INTEGER_M :: mdbro3la3 ! 'lat_fovcorner_3@reo3'
INTEGER_M :: mdbro3lo3 ! 'lon_fovcorner_3@reo3'
INTEGER_M :: mdbro3la4 ! 'lat_fovcorner_4@reo3'
INTEGER_M :: mdbro3lo4 ! 'lon_fovcorner_4@reo3'
INTEGER_M :: mdbro3soe ! 'solar_elevation@reo3'
INTEGER_M :: mdbro3fov ! 'fov@reo3'
INTEGER_M :: mdbro3clc ! 'cloud_cover@reo3'
INTEGER_M :: mdbro3cp ! 'cloud_top_press@reo3'
INTEGER_M :: mdbro3qr ! 'quality_retrieval@reo3'
INTEGER_M :: mdbro3nl ! 'number_layers@reo3'
INTEGER_M :: mdb_source_at_desc    ! 'source@desc' 
INTEGER_M :: mdb_version_at_desc   ! 'version@desc' 
INTEGER_M :: mdb_acl_at_desc       ! 'acl@desc' 
INTEGER_M :: mdb_creadate_at_desc  ! 'creadate@desc' 
INTEGER_M :: mdb_creatime_at_desc  ! 'creatime@desc' 
INTEGER_M :: mdb_creaby_at_desc    ! 'creaby@desc' 
INTEGER_M :: mdb_moddate_at_desc   ! 'moddate@desc' 
INTEGER_M :: mdb_modtime_at_desc   ! 'modtime@desc' 
INTEGER_M :: mdb_modby_at_desc     ! 'modby@desc' 
INTEGER_M :: mdb_fulldesc_at_desc(jp_maxdesc)  ! 'fulldesc@desc' 
INTEGER_M :: mlnk_desc2hdr(2) 
INTEGER_M :: mlnk_hdr2bufr(2) 
INTEGER_M :: mdb_subclass_at_hdr  ! 'subclass@hdr' 
INTEGER_M :: mdb_rdbtype_at_hdr   ! 'rdbtype@hdr' 
INTEGER_M :: mdb_subtype_at_hdr   ! 'subtype@hdr' 
INTEGER_M :: mdb_bufrtype_at_hdr  ! 'bufrtype@hdr' 
INTEGER_M :: mdb_flag_at_hdr      ! 'flag@hdr' 
INTEGER_M :: mdb_numlev_at_hdr    ! 'numlev@hdr' 
INTEGER_M :: mdb_numactiveb_at_hdr ! 'numactiveb@hdr'
INTEGER_M :: mdb_duplseqno_at_hdr(jp_maxdupl)  ! 'duplseqno@hdr' 
INTEGER_M :: mdb_msg_at_bufr      ! 'msg@bufr' 
INTEGER_M :: mdb_thinbox_at_hdr   ! 'thinbox@hdr' 
INTEGER_M :: mdb_msec_at_hdr      ! 'msec@hdr' 
INTEGER_M :: mdb_satid_at_hdr     ! 'satid@hdr' 
INTEGER_M :: mdb_orbit_at_hdr     ! 'orbit@hdr' 
INTEGER_M :: mdb_fov_at_hdr       ! 'fov@hdr' 
INTEGER_M :: mdb_scanline_at_hdr  ! 'scanline@hdr' 
INTEGER_M :: mdb_zenith_at_hdr    ! 'zenith@hdr' 
INTEGER_M :: mlnk_hdr2inbufr(2)  
INTEGER_M :: mdb_msg_at_inbufr    ! 'msg@inbufr' 
INTEGER_M :: mlnk_hdr2outbufr(2) 
INTEGER_M :: mdb_msg_at_outbufr   ! 'msg@outbufr' 
INTEGER_M :: mdb_varno_presence_at_hdr ! 'varno_presence@hdr' 
!*** New items added due to direct BUFR2ODB conversion
INTEGER_M :: mdb_station_type_at_hdr ! 'station_type@hdr' 
INTEGER_M :: mdb_sonde_type_at_hdr ! 'sonde_type@hdr' 
INTEGER_M :: mdb_uwi_esa_at_scatt(2) ! 'uwi_esa@scatt' 
INTEGER_M :: mdb_mpc_at_scatt_body ! 'mpc@scatt_body' 
INTEGER_M :: mdb_wvc_qf_at_scatt_body ! 'wvc_qf@scatt_body' 
INTEGER_M :: mdb_nretr_amb_at_scatt_body ! 'nretr_amb@scatt_body' 
INTEGER_M :: mlnk_desc2bufr_tables_desc(2)
INTEGER_M :: mdb_maxsubsetno_at_desc ! 'maxsubsetno@desc' 
INTEGER_M :: mdb_subsetno_at_hdr ! 'subsetno@hdr' 
!*** New items added due to Poolmasking
INTEGER_M :: mlnk_desc2poolmask(2)
INTEGER_M :: mdb_poolno_at_poolmask ! 'poolno@poolmask' 
INTEGER_M :: mdb_obstype_at_poolmask ! 'obstype@poolmask' 
INTEGER_M :: mdb_codetype_at_poolmask ! 'codetype@poolmask' 
INTEGER_M :: mdb_sensor_at_poolmask ! 'sensor@poolmask' 
INTEGER_M :: mdb_tslot_at_poolmask ! 'tslot@poolmask' 
INTEGER_M :: mdb_subtype_at_poolmask ! 'subtype@poolmask' 
INTEGER_M :: mdb_bufrtype_at_poolmask ! 'bufrtype@poolmask' 
INTEGER_M :: mdb_hdr_count_at_poolmask ! 'hdr_count@poolmask' 
INTEGER_M :: mdb_body_count_at_poolmask ! 'body_count@poolmask' 
INTEGER_M :: mdb_max_bodylen_at_poolmask ! 'max_bodylen@poolmask' 
!*** New items added due to introduction of 'timeslot_index'-table
INTEGER_M :: mdb_timeslot_at_timeslot_index ! 'timeslot@timeslot_index' 
INTEGER_M :: mlnk_desc2timeslot_index(2)
INTEGER_M :: mlnk_timeslot_index2index(2)
!*** Commonly needed subwords/members of 'obschar.*@hdr'
INTEGER_M :: mdb_obschar_d_codetype_at_hdr  ! 'obschar.codetype@hdr' ! 'obschar_d_codetype@hdr' 
INTEGER_M :: mdb_obschar_d_instype_at_hdr   ! 'obschar.instype@hdr' ! 'obschar_d_instype@hdr' 
INTEGER_M :: mdb_obschar_d_retrtype_at_hdr  ! 'obschar.retrtype@hdr' ! 'obschar_d_retrtype@hdr' 
INTEGER_M :: mdb_obschar_d_datagroup_at_hdr ! 'obschar.datagroup@hdr' ! 'obschar_d_datagroup@hdr' 
!*** Additional @satob entries requested by Niels Bormann  [20/11/2001]
INTEGER_M :: mdb_segment_size_x_at_satob ! 'segment_size_x@satob' 
INTEGER_M :: mdb_segment_size_y_at_satob ! 'segment_size_y@satob' 
!*** New table @satem (for old SATEM) requested by Drasko Vasiljevic [4/12/2001]
INTEGER_M :: mlnk_sat2satem(2) 
INTEGER_M :: mdb_dataproc_at_satem ! 'dataproc@satem' 
INTEGER_M :: mdb_instdata_at_satem ! 'instdata@satem' 
!*** New item(s)
INTEGER_M :: mdb_zone_at_hdr ! 'zone@hdr'
INTEGER_M :: mdb_satinst_at_hdr      ! 'satinst@hdr' 
INTEGER_M :: mdb_satinst_at_poolmask ! 'satinst@hpoolmask' 
INTEGER_M :: mdb_satname_at_hdr(2)      ! 'satname@hdr' 
!*** New @satob table item suggested by Niels Bormann [7/11/2002]
INTEGER_M :: mdb_chan_freq_at_satob ! 'chan_freq@satob'
!*** New @body & @atovs entries proposed by Christina Koepken [26/11/2002]
INTEGER_M :: mdb_landsea_obs_at_atovs ! 'landsea_obs@atovs'
INTEGER_M :: mdb_cld_fg_depar_at_body ! 'cld_fg_depar@body'
INTEGER_M :: mdb_surfemiss_at_body ! 'surfemiss@body'
INTEGER_M :: mdb_csr_pclear_at_body ! 'csr_pclear@body'
INTEGER_M :: mdb_csr_pcloudy_at_body ! 'csr_pcloudy@body'
!*** New @body entries proposed by Tony McNally [29/11/2002]
INTEGER_M :: mdb_rank_cld_at_body ! 'rank_cld@body'
INTEGER_M :: mdb_rank_an_at_body  ! 'rank_an@body'
!*** New @desc & @hdr entries pushed in by Sami Saarinen [17/02/2004]
INTEGER_M :: mdb_mxup_traj_at_desc ! 'mxup_traj@desc'
INTEGER_M :: mdb_source_at_hdr     ! 'source@hdr'
