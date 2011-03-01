
// Schema for database 'ECMA'
// File created on 20100514 130005

SET $dwdw = 86;
SET $reo3 = 206;
SET $scatff = 125;
SET $gpsro = 250;
SET $rfltnc = 178;
SET $rh2m = 58;
SET $mx_satob_weight = 43;
SET $grg1 = 181;
SET $grg2 = 182;
SET $grg3 = 183;
SET $grg4 = 184;
SET $grg5 = 185;
SET $sdepth = 71;
SET $tsts = 12;
SET $c = 69;
SET $g500hpa = 11;
SET $e = 72;
SET $n = 91;
SET $numthbox = 3;
SET $q = 7;
SET $t = 2;
SET $u = 3;
SET $v = 4;
SET $w = 60;
SET $z = 1;
SET $td2m = 40;
SET $pwpw = 85;
SET $satcl = 121;
SET $numraintbdiag = 16;
SET $rhlay = 19;
SET $trtr = 79;
SET $rawbt = 119;
SET $sfall = 92;
SET $mwhs = 28;
SET $satem = 7;
SET $bt_imaginary = 191;
SET $eses = 77;
SET $tmi = 9;
SET $imp_param = 6;
SET $ptend = 30;
SET $adj = 2;
SET $tcwc = 214;
SET $satem500 = 86;
SET $vsp = 8;
SET $p2000gpm = 6;
SET $gclg = 87;
SET $g1000hpa = 10;
SET $bg = 1;
SET $rtovs = 211;
SET $v10m = 42;
SET $ch = 63;
SET $cl = 65;
SET $cm = 64;
SET $dd = 111;
SET $ds = 83;
SET $du = 5;
SET $dv = 6;
SET $dz = 57;
SET $limb = 10;
SET $psealev = 0;
SET $bt_real = 190;
SET $synop = 1;
SET $auxil = 200;
SET $g925hpa = 12;
SET $lrad = 251;
SET $radar = 13;
SET $u10m = 41;
SET $ff = 112;
SET $numaeoluscalibsteps = 60;
SET $tovs = 212;
SET $mdi = 2147483647;
SET $iasi = 16;
SET $g900hpa = 9;
SET $cod = 175;
SET $numaux = 9;
SET $o3lay = 206;
SET $scatss = 122;
SET $t2m = 39;
SET $cpt = 130;
SET $ssu = 2;
SET $mwri = 18;
SET $satob = 3;
SET $atovs = 210;
SET $is = 78;
SET $cha_wavelength = 8;
SET $jj = 81;
SET $mwts = 27;
SET $scatwd = 126;
SET $paob = 8;
SET $scatws = 127;
SET $mx_ak = 50;
SET $cha_frequency = 9;
SET $apdss = 128;
SET $p3000gpm = 7;
SET $rawra = 120;
SET $tovs_cha = 3;
SET $satem250 = 186;
SET $p1000gpm = 5;
SET $numaeolusspectrom = 20;
SET $aerod = 174;
SET $p500gpm = 4;
SET $nh = 66;
SET $nn = 67;
SET $rhhc = 90;
SET $ns = 70;
SET $pstalev = 1;
SET $od = 177;
SET $soilm = 180;
SET $hwhw = 84;
SET $bend_angle = 162;
SET $nmxupd = 3;
SET $ps = 110;
SET $numraintbp = 3;
SET $gpheight = 2;
SET $scatt = 9;
SET $iras = 26;
SET $ghg1 = 186;
SET $ghg2 = 188;
SET $ghg3 = 189;
SET $g700hpa = 3;
SET $modlevno = 5;
SET $pressure = 1;
SET $rh = 29;
SET $pwc = 9;
SET $dribu = 4;
SET $rr = 80;
SET $rhlc = 88;
SET $rs = 76;
SET $meteosat = 20;
SET $rhmc = 89;
SET $numev = 1;
SET $refl = 192;
SET $temp = 5;
SET $los = 187;
SET $td = 59;
SET $amsre = 17;
SET $ts = 11;
SET $g850hpa = 2;
SET $w2 = 160;
SET $msu = 1;
SET $nsoilm = 179;
SET $tgtg = 73;
SET $p4000gpm = 8;
SET $vs = 82;
SET $vt = 56;
SET $ssmis = 10;
SET $vv = 62;
SET $dopp = 195;
SET $cllqw = 123;
SET $flgt_phase = 201;
SET $amsua = 3;
SET $amsub = 4;
SET $scat_cha = 4;
SET $ww = 61;
SET $mx_radar_niv = 15;
SET $airep = 2;
SET $pilot = 6;
SET $1dvar = 215;
SET $rad1c = 210;
SET $spsp1 = 74;
SET $hirs = 0;
SET $spsp2 = 75;
SET $ssmi = 215;
SET $scatdd = 124;
SET $buyo = 4;
SET $hshs = 68;
SET $cha_number = 7;
SET $mx_limb_tan = 17;
SET $rao = 176;
SET $height = 156;

CREATE TYPE hdr_Bitfield_1_t AS ( // ... with 8 members
  active bit1,
  passive bit1,
  rejected bit1,
  blacklisted bit1,
  monthly bit1,
  constant bit1,
  experimental bit1,
  whitelist bit1,
);

CREATE TYPE hdr_Bitfield_2_t AS ( // ... with 16 members
  no_data bit1,
  all_rejected bit1,
  bad_practice bit1,
  rdb_rejected bit1,
  rdb_activated bit1,
  whitelist_activated bit1,
  horipos_outrange bit1,
  vertpos_outrange bit1,
  time_outrange bit1,
  redundant bit1,
  land bit1,
  sea bit1,
  stalt_missing bit1,
  modsurf_stalt_distance bit1,
  namelist_rejected bit1,
  qc_failed bit1,
);

CREATE TYPE hdr_Bitfield_3_t AS ( // ... with 25 members
  lat_humon bit1,
  lat_qcsub bit1,
  lat_override bit1,
  lat_flag bit2,
  lat_hqc_flag bit1,
  lon_humon bit1,
  lon_qcsub bit1,
  lon_override bit1,
  lon_flag bit2,
  lon_hqc_flag bit1,
  date_humon bit1,
  date_qcsub bit1,
  date_override bit1,
  date_flag bit2,
  date_hqc_flag bit1,
  time_humon bit1,
  time_qcsub bit1,
  time_override bit1,
  time_flag bit2,
  time_hqc_flag bit1,
  stalt_humon bit1,
  stalt_qcsub bit1,
  stalt_override bit1,
  stalt_flag bit2,
  stalt_hqc_flag bit1,
);

CREATE TYPE hdr_Bitfield_4_t AS ( // ... with 27 members
  obstype bit1,
  statid bit1,
  codetype bit1,
  instype bit1,
  date bit1,
  time bit1,
  lat bit1,
  lon bit1,
  stalt bit1,
  scanpos bit1,
  retrtype bit1,
  qi_1 bit1,
  qi_2 bit1,
  qi_3 bit1,
  sea_ice bit1,
  modoro bit1,
  lsmask bit1,
  rlsmask bit1,
  modps bit1,
  modts bit1,
  modt2m bit1,
  modtop bit1,
  sensor bit1,
  fov bit1,
  satza bit1,
  andate bit1,
  antime bit1,
);

CREATE TYPE body_Bitfield_5_t AS ( // ... with 14 members
  final bit4,
  fg bit4,
  depar bit4,
  varqc bit4,
  blacklist bit4,
  ups bit1,
  uvt bit1,
  uhu bit1,
  ut2 bit1,
  uh2 bit1,
  uv1 bit1,
  urr bit1,
  usn bit1,
  usst bit1,
);

CREATE TYPE body_Bitfield_6_t AS ( // ... with 8 members
  active bit1,
  passive bit1,
  rejected bit1,
  blacklisted bit1,
  monthly bit1,
  constant bit1,
  experimental bit1,
  whitelist bit1,
);

CREATE TYPE body_Bitfield_7_t AS ( // ... with 30 members
  vertco_missing bit1,
  obsvalue_missing bit1,
  fg_missing bit1,
  rdb_rejected bit1,
  rdb_activated bit1,
  whitelist_activated bit1,
  bad_practice bit1,
  vertpos_outrange bit1,
  reflevel_outrange bit1,
  fg2big bit1,
  depar2big bit1,
  obs_error2big bit1,
  datum_redundant bit1,
  level_redundant bit1,
  land bit1,
  sea bit1,
  not_analysis_varno bit1,
  duplicate bit1,
  levels2many bit1,
  multilevel_check bit1,
  level_selection bit1,
  vertco_consistency bit1,
  vertco_type_changed bit1,
  namelist_rejected bit1,
  combined_flagging bit1,
  report_rejected bit1,
  varqc_performed bit1,
  obserror_increased bit1,
  contam_cld_flag bit1,
  contam_rain_flag bit1,
);

CREATE TYPE body_Bitfield_8_t AS ( // ... with 15 members
  press_humon bit1,
  press_qcsub bit1,
  press_override bit1,
  press_flag bit2,
  press_hqc_flag bit1,
  press_judged_prev_an bit2,
  press_used_prev_an bit1,
  _press_unused_6 bit6,
  varno_humon bit1,
  varno_qcsub bit1,
  varno_override bit1,
  varno_flag bit2,
  varno_hqc_flag bit1,
  varno_judged_prev_an bit2,
  varno_used_prev_an bit1,
);

CREATE TYPE body_Bitfield_9_t AS ( // ... with 11 members
  varno bit1,
  vertco_type bit1,
  press bit1,
  press_rl bit1,
  ppcode bit1,
  obsvalue bit1,
  fg_depar bit1,
  obs_error bit1,
  fg_error bit1,
  winchan_dep bit1,
  obs_t bit1,
);

CREATE TYPE body_Bitfield_10_t AS ( // ... with 9 members
  maxwind bit1,
  tropopause bit1,
  d_part bit1,
  c_part bit1,
  b_part bit1,
  a_part bit1,
  surface bit1,
  signwind bit1,
  signtemp bit1,
);

CREATE TYPE aeolus_hdr_Bitfield_11_t AS ( // ... with 3 members
  nadir_location bit1,
  orbit_predicted bit1,
  omit_from_ee bit1,
);

CREATE TABLE desc AS (
  expver string,
  class string,
  stream string,
  type string,
  andate yyyymmdd,
  antime hhmmss,
  mxup_traj pk1int,
  timeslot_index @LINK,
  latlon_rad pk1int,
);

CREATE TABLE timeslot_index AS (
  timeslot pk1int,
  index @LINK,
);

CREATE TABLE index AS (
  hdr @LINK,
);

CREATE TABLE hdr AS (
  seqno pk1int,
  groupid pk1int,
  reportype pk1int,
  codetype pk1int,
  date yyyymmdd,
  time hhmmss,
  distribid pk1int,
  gp_dist pk9real,
  gp_number pk1int,
  report_status hdr_Bitfield_1_t,
  report_event1 hdr_Bitfield_2_t,
  lat pk9real,
  lon pk9real,
  modsurf @LINK,
  sat @LINK,
  body @LINK,
  errstat @LINK,
  update_1 @LINK,
  update_2 @LINK,
  update_3 @LINK,
);

CREATE TABLE sat AS (
  satellite_identifier pk1int,
  radiance @LINK,
);

CREATE TABLE modsurf AS (
  lsm pk9real,
);

CREATE TABLE radiance AS (
  allsky @LINK,
);

CREATE TABLE allsky AS (
  fg_rain_rate pk9real,
  fg_snow_rate pk9real,
  fg_tcwv pk9real,
  fg_cwp pk9real,
  fg_iwp pk9real,
  fg_rwp pk9real,
  fg_swp pk9real,
  fg_rttov_cld_fraction pk9real,
  an_rain_rate pk9real,
  an_snow_rate pk9real,
  an_tcwv pk9real,
  an_cwp pk9real,
  an_iwp pk9real,
  an_rwp pk9real,
  an_swp pk9real,
  an_rttov_cld_fraction pk9real,
  gnorm_10mwind pk9real,
  gnorm_skintemp pk9real,
  gnorm_temp pk9real,
  gnorm_q pk9real,
  gnorm_rainflux pk9real,
  gnorm_snowflux pk9real,
  gnorm_clw pk9real,
  gnorm_ciw pk9real,
  gnorm_cc pk9real,
  ob_p19 pk9real,
  fg_p19 pk9real,
  an_p19 pk9real,
  ob_p37 pk9real,
  fg_p37 pk9real,
  an_p37 pk9real,
  report_tbcloud pk1int,
  allsky_body @LINK,
);

CREATE TABLE allsky_body AS (
  tbvalue pk9real,
  tbvaluetl pk9real,
  tbvaluead pk9real,
  datum_tbflag pk1int,
);

CREATE TABLE body AS (
  obsvalue pk9real,
  varno pk1int,
  vertco_type pk1int,
  vertco_reference_1 pk9real,
  datum_status body_Bitfield_6_t,
  datum_event1 body_Bitfield_7_t,
  biascorr pk9real,
  an_depar pk9real,
  fg_depar pk9real,
);

CREATE TABLE errstat AS (
  final_obs_error pk9real,
  obs_error pk9real,
  fg_error pk9real,
);

CREATE TABLE update_1 AS (
  hires pk9real,
  lores pk9real,
);

CREATE TABLE update_2 AS (
  hires pk9real,
  lores pk9real,
);

CREATE TABLE update_3 AS (
  hires pk9real,
  lores pk9real,
);

