!
!  Liste-noire correspondant a blackcln + blacksat + LISTELOC 
!                cycle 30
!
!	 03/10/2005  D. Puech : Premiere version
!
!  Modification:   
!
!	 09/07/2006  A. Trojakova : bf for msg_hr,amsua(chanel 13) and synop rh2m check
!    07/03/2007  P. Poli : added blacklisting capability for GPSRO
!    17/07/2007  P. Poli : blacklisting GPSRO data below 6km in NH
!    18/12/2007  P. Poli : remove blacklisting of GPSRO below 6km in NH
!                              use data up to 25 km altitude
!    19/06/2008  A.Dziedzic & I.Lelatko : added external variable names (index 35-41)
!                                           : and special external variable name (index 13)
!    23/10/2009  C.Payan : Polar Winds (satob case) from NOAAs added
!    20/01/2010  C.Payan : Polar Winds (satob case) from Metops added, Metop-B for scatt added
!    02/04/2010  C.Payan : 36t2 ice-sea QC now handled in blacklist, scattsst limit
!    04/06/2010  N.Saint-Ramond : remove blacklisting of Metop/GRAS instrument, don t use data below 8km (10 km in tropics)
!    07/06/2010  N.Saint-Ramond : modify selection of rh2m : remove ship and coastal stations.
!    20/07/2010  N.Saint-Ramond : extand GPS-RO assimilation upper limit from 25 km to 36 km
!    25/05/2011  N.SAINT-RAMOND : GPSRO monitoring from new satellites removed
!    29/09/2011  C.Payan : scattsst revision
!    03/11/2011  C.Payan : GOES-15 in GOES-W position added (satob)
!    10/05/2012  C.Payan : MET-10 (MSG3) added (satob)
!    31/10/2012  C.Payan : NPP added (satob)
!    05/09/2012  LF.Meunier : Add ATMS
!    05/09/2012  LF.Meunier : Add SSMIS soundinf channels
!    05/09/2012  LF.Meunier : Allow N19/MHS
!    22/01/2013  A.Mary : add External non special variables 46-52 (added by ECMWF in blinit)
!    12/02/2013  C.Payan : Arome team requirement, arometop_thld const introduction
!    21/11/2013  LF.Meunier, P Chambon : Add SAPHIR
!    27/11/2013  LF.Meunier : AMSU-A/B, SSMIS and ATMS window channel check moved away
!    07/05/2014  C.Payan : Himawari-8/9 added (satob)
!    09/09/2014  C.Payan : MET-11 (MSG4) and dual-Metop added (satob)
!    11/09/2014  P.Chambon : enable SAPHIR assimilation
!    11/12/2014  C.Payan : base 40_op2, HSCAT and RSCAT added
!    30/04/2015  LF.Meunier: update for SSMI/S
!    30/08/2015  V. Guidard: Add AHI
!    17/09/2015  P. Chambon: Add GMI
!    12/02/2016  F. Suzat: Add MWHS2, SSMIS F19
!    12/07/2016  C.Payan: SATZA used for satob (instead of lat/lon masks), GOES-16(R) added
!    11/07/2017  C.Payan: ScatSat-1 added, base 43t2
<<<<<<< HEAD
=======
!    05/07/2018  D.Raspaud: blacklisting of FY-3C GPSRO data in the lower troposphere + prepare METOP-C 
!    25/09/2018  F. Suzat, P. Chambon: add AMSR2, NOAA20/ATMS, METOP-C/AMUA and MHS
!    26/09/2018  F. Duruisseau: add bayrad data selection
!    27/09/2018  C.Payan: METOP-C, CFOSAT, OceanSat-3, HY-2B, scatt section, added
!    28/09/2018  C.Payan: GOES-17, METOP-3(C), section satob, added
!    14/11/2018  M. Martet: add Ajaccio radar (07760)
>>>>>>> mf-CY46T1_bf.02

! FAILCODE :
const monthly = 1;
const constant = 2;
const experimental = 3;
const whitelist = 4;

! OBSTYP :
const synop = 1;
const airep = 2;
const satob = 3;
const dribu = 4;
const temp = 5;
const pilot = 6;
const satem = 7;
const paob = 8;
const scatt = 9;
const limb = 10;
const radar = 13;

! CODTYP :
const avion = 141;
const amdar = 145;
const acars = 146;
const satem500 = 86;
const satem250 = 186;
const rad1c = 210;
const rtovs = 211;
const tovs = 212;
const ssmi = 215;
const am_profiler = 34;
const jp_profiler = 131;
const eu_profiler = 134;
const templand = 35;
const tempship = 36;
const dropsonde = 135;
const reo3 = 206;
const metar = 140;
const pgps = 110;
const pgpsro = 250;

! SENSOR :
const hirs = 0;
const msu = 1;
const ssu = 2;
const amsua = 3;
const amsub = 4;
const mhs = 15;
const ssmi_sensor = 6;
const ssmis_sensor = 10;
const vtpr1 = 7;
const vtpr2 = 8;
const airs = 11;
const iasi = 16;
const atms = 19;
const saphir = 34;
const gmi = 71;
const meteosat = 20;
const goesimg  = 22;
const mtsatimg = 24;
const cris = 27;
const envisat  = 60;
const msg = 21;
const msg_hr = 29;
const abi = 44;
const ahi = 56;
const mwhs2 = 73;
const mtvzagy = 76;
const amsr2 = 63;
const mwri = 43;

! INSTRM :
const gome = 170;
const gomos = 172;
const mipas = 161;
const sbuv = 624;
const sciamachy = 175;
const toms = 431;

! VARIAB :
const u = 3;
const v = 4;
const z = 1;
const dz = 57;
const rh = 29;
const q = 7;
const pwc = 9;
const rh2m = 58;
const t = 2;
const td = 59;
const t2m = 39;
const td2m = 40;
const ts = 11;
const ptend = 30;
const w = 60;
const ww = 61;
const vv = 62;
const ch = 63;
const cm = 64;
const cl = 65;
const nh = 66;
const nn = 67;
const hshs = 68;
const c = 69;
const ns = 70;
const s = 71;
const e = 72;
const tgtg = 73;
const spsp1 = 74;
const spsp2 = 75;
const rs = 76;
const eses = 77;
const is = 78;
const trtr = 79;
const rr = 80;
const jj = 81;
const vs = 82;
const ds = 83;
const hwhw = 84;
const pwpw = 85;
const dwdw = 86;
const gclg = 87;
const rhlc = 88;
const rhmc = 89;
const rhhc = 90;
const n = 91;
const snra = 92;
const ps = 110;
const dd = 111;
const ff = 112;
const rawbt = 119;
const rawra = 120;
const satcl = 121;
const scatss = 122;
const du = 5;
const dv = 6;
const u10m = 41;
const v10m = 42;
const rhlay = 19;
const auxil = 200;
const cllqw = 123;
const ambigv = 124;
const ambigu = 125;
const apdss = 128;
const ro_bangl = 162;
const refl = 192;
const rad_wind = 195;
const o3 = 206;

! LSMASK :
const sea = 0;
const land = 1;

! PPCODE :
const psealev = 0;
const pstalev = 1;
const g850hpa = 2;
const g700hpa = 3;
const p500gpm = 4;
const p1000gpm = 5;
const p2000gpm = 6;
const p3000gpm = 7;
const p4000gpm = 8;
const g900hpa = 9;
const g1000hpa = 10;
const g500hpa = 11;

! VERT_CO:
const pressure = 1;
const height = 2;
const tovs_cha = 3;
const scat_cha = 4;

!RLSMASK
const tovsland = 0.01;
const satobland = 0.0;
const scattland = 0.0;

!SATZAMASK
const satobsatza = 62.;
const satobsatza_54 = 56.;

!ICEMASK
const scattsst = 272.15;

!RETR_TYP for TOVS
const cloudy = 8;
const partly_cloudy = 16;
const clear = 32;

!RETR_TYP for Satob
const wvcl = 0;
const ir = 1;
const vis = 2;
const wv = 3;
const comb_spec_channels = 4;
const wvmw = 5;
const wvcl1 = 100;
const wvcl2 = 200;
const wvcl3 = 300;
const ir1 = 101;
const ir2 = 201;
const ir3 = 301;
const vis1 = 102;
const vis2 = 202;
const vis3 = 302;
const wvmw1 = 105;
const wvmw2 = 205;
const wvmw3 = 305;

!SONDE_TYPE for radiosondes
const st_avk_mrz=27;
const st_rs80_usa=52;
const st_rs80=61;
const st_rs90=71;
const st_viz=51;

!MODEL TOP threshold (in hPa)
const arometop_thld=0.5;

! Internal variables
qi=0;

! External variables (non-special, i.e. related to obs. header & model fields)
external obstyp;       !  1) = 'OBSTYP'  ! observation type
external_CHAR statid;  !  2) = 'STATID'  ! station id
external codtyp;       !  3) = 'CODTYP'  ! code type
external instrm;       !  4) = 'INSTRM'  ! instrument type
external date;         !  5) = 'DATE'    ! date
external time;         !  6) = 'TIME'    ! time
external lat;          !  7) = 'LAT'     ! latitude
external lon;          !  8) = 'LON'     ! longitude
external stalt;        !  9) = 'STALT'   ! station altitude
external line_sat;     ! 10) = 'LINE_SAT' ! line position atovs
external retr_typ;     ! 11) = 'RETR_TYP' ! retrieval type
external qi_fc;        ! 12) = 'QI_FC'   ! quality indicator 1
external rff;          ! 13) = 'RFF'     ! quality indicator 2
external qi_nofc;      ! 14) = 'QI_NOFC' ! quality indicator 3
external modoro;       ! 15) = 'MODORO'  ! model orography
external lsmask;       ! 16) = 'LSMASK'  ! land-sea mask
external rlsmask;      ! 17) = 'RLSMASK' ! floating point lsmask
external modps;        ! 18) = 'MODPS'   ! model surface pressure
external modts;        ! 19) = 'MODTS'   ! model surface temperature
external modt2m;       ! 20) = 'MODT2M'  ! model 2 metre temperature
external modtop;       ! 21) = 'MODTOP'  ! model top level pressure (hPa)
external sensor;       ! 22) = 'SENSOR'  ! satellite sensor indicator
external fov;          ! 23) = 'FOV'     ! field of view number       
external satza;        ! 24) = 'SATZA'   ! satellite zenith angle
external nandat;       ! 25) = 'NANDAT'  ! analysis date
external nantim;       ! 26) = 'NANTIM'  ! analysis time
external soe;          ! 27) = 'SOE'     ! solar elevation
external qr;           ! 28) = 'QR'      ! quality of retrieval
external clc;          ! 29) = 'CLC'     ! cloud cover         
external cp;           ! 30) = 'CP'      ! cloud top pressure  
external pt;           ! 31) = 'PT'      ! product type
external sonde_type;   ! 32) = 'SONDE_TYPE' ! sonde type
external specific  ;   ! 33) = 'SPECIFIC' ! amsua=clwp sur mer
external sea_ice   ;   ! 34) = 'SEA_ICE' ! sea-ice fraction
external gen_centre;   ! 35) = 'GEN_CENTRE' ! Generating centre 
external gen_subcentre;! 36) = 'GEN_SUBCENTRE' ! Generating sub-centre
external datastream;   ! 37) = 'DATASTREAM'  ! defined in routine datastream in odb
external ifs_cycle ;   ! 38) = 'IFS_CYCLE'! current IFS-cycle
external retrsource;   ! 39) = 'RETRSOURCE' ! retrieval source
external surftype  ;   ! 40) = 'SURFTYPE' ! surface type indicator
external sza       ;   ! 41) = 'SZA'     ! solar zenith angle
external reportype ;   ! 42) = 'REPORTYPE'
external solar_hour;   ! 43) = 'SOLAR_HOUR'
external station_identifier;! 44) = 'STATION_IDENTIFIER'
external satellite_identifier;! 45) = 'SATELLITE_IDENTIFIER'
external asr_pclear;             ! 46) = 'ASR_PCLEAR'        ! amount segment cloud free ASR GEOS
external asr_pcloudy;            ! 47) = 'ASR_PCLOUDY'       ! cloud amount in segment (low+middle+high)
external asr_pcloudy_low;        ! 48) = 'ASR_PCLOUDY_LOW'   ! cloud amount in segment low-clouds
external asr_pcloudy_middle;     ! 49) = 'ASR_PCLOUDY_MIDDLE'! cloud amount in segment middle-clouds
external asr_pcloudy_high;       ! 50) = 'ASR_PCLOUDY_HIGH'  ! cloud amount in segment high-clouds
external_CHAR source;            ! 51) = 'SOURCE'                ! source@hdr (character)
external collection_identifier;  ! 52) = 'COLLECTION_IDENTIFIER' ! collection identifier@conv (integer) valid for conventional only


! External variables (SPECIAL, i.e. related to obs. body entry only)
external variab is SPECIAL;        ! 1) = 'VARIAB'       ! variable name
external vert_co is SPECIAL;       ! 2) = 'VERT_CO'      ! type of vert. coord.
external press is SPECIAL;         ! 3) = 'PRESS'        ! pressure
external press_rl is SPECIAL;      ! 4) = 'PRESS_RL'     ! ref. level press.
external ppcode is SPECIAL;        ! 5) = 'PPCODE'       ! synop press. code
external obs_value is SPECIAL;     ! 6) = 'OBS_VALUE'    ! observed value
external fg_departure is SPECIAL;  ! 7) = 'FG_DEPARTURE' ! first guess depart.
external obs_error is SPECIAL;     ! 8) = 'OBS_ERROR'    ! observation error
external fg_error is SPECIAL;      ! 9) = 'FG_ERROR'     ! first guess error
external winchan_dep is SPECIAL;   !10) = 'WINCHAN_DEP'  ! window chan dep 
external obs_t is SPECIAL;         !11) = 'OBS_T'        ! Obs temperature at same level, for R/S only.
external elevation is SPECIAL;     !12) = 'ELEVATION'    ! antenna elevation for radar
external winchan_dep2 is SPECIAL;  !13) = 'WINCHAN_DEP2' ! alternative window channel dep
external tausfc is SPECIAL;        !14) = 'TAUSFC'       ! channel surface transmittance
external csr_pclear is SPECIAL;    !15) = 'CSR_PCLEAR'   !
external azimuth is SPECIAL;       !16) = 'AZIMUTH'      ! azimuth for radar

!===========================================================================
!
!        CONSTANT Section:
!	 - selection of analysis variables
!        - 'constant' setup for use of observations
!        - cycle-dependent satellite data blacklisting
!
!----------------------- SYNOP CONSTANT DATA SELECTION ----------------------

if (OBSTYP = synop) then

    if VARIAB in (t2m,rh2m) then
        if (soe < 10.0 ) then fail(CONSTANT); endif;
    endif;

    if VARIAB in (u10m, v10m) then
        if (SPECIFIC > 0.0 ) then
           if (CODTYP in (11, 14, 16, 170)) then fail(CONSTANT); endif;
           if (RLSMASK > 0.) then fail(CONSTANT); endif;
         end if;
        if (STALT >= 0.) and (abs(STALT - MODORO) > 200.0) then fail(CONSTANT); endif;
    endif;

    if VARIAB in (rh, q) then
        if (PRESS <= 300.) then fail(CONSTANT); endif;
    endif;

    if (VARIAB = rh2m) then
	if (CODTYP in (21, 22, 23, 24, 182)) then fail(CONSTANT); endif;
	if (RLSMASK < 0.5) then fail(CONSTANT); endif;
        if (STALT >= 0.) and (abs(STALT - MODORO) > 200.0) then fail(CONSTANT); endif;
    endif;

    if VARIAB in (ps, z) then
        if (STALT >= 500.) then fail(CONSTANT); endif;
    endif;

endif;

!-------------------- DRIBU CONSTANT DATA SELECTION -------------------------

if (OBSTYP = dribu) then

    if VARIAB in (u10m, v10m) then
        if (RLSMASK > 0.) then fail(CONSTANT); endif;
        if (STALT >= 0.) and (abs(STALT - MODORO) > 200.0) then fail(CONSTANT); endif;
    endif;

endif;

!-------------------- AIREP CONSTANT DATA SELECTION -------------------------

if (OBSTYP = airep) then

    if VARIAB notin (u, v, t) then fail(CONSTANT); endif;
    if (PRESS < 50) then fail(CONSTANT); endif;
    if (PRESS > MODPS) then fail(CONSTANT); endif;

    if ( CODTYP in (avion, amdar, acars) ) then
       if (VARIAB = rh) then fail(CONSTANT); endif;
    endif;

endif;

!--------------------- TEMP CONSTANT DATA SELECTION -------------------------

if (OBSTYP = temp) then

    if (PRESS < MODTOP) then fail(CONSTANT); endif; # <=1. dans cln
    if (PRESS notin (1000.,950.,925.,900.,850.,700.,600.,500.,400.,
                      300.,250.,200.,150.,100.,70.,50.,30.,20.,10.)) then
        if (PRESS > MODPS) then fail(CONSTANT); endif;
    else
        if (PRESS > (MODPS*((1.-(.0065*(STALT-MODORO)/288.15))**5.256))+3.5) then
                fail(CONSTANT); endif;
    endif;

    if VARIAB in (u10m, v10m) then
        if (CODTYP in (35,109,135,39)) then fail(CONSTANT); endif;   ! +40 ? tts variables ?
        if (RLSMASK > 0.) then fail(CONSTANT); endif;
        if (STALT >= 0.) and (abs(STALT - MODORO) > 200.0) then fail(CONSTANT); endif;
    endif;

    if VARIAB in (rh, q) then
        if (PRESS <= 300.) then fail(CONSTANT); endif;
    endif;

endif;

!----------------------- PILOT CONSTANT DATA SELECTION -------------------

if (OBSTYP = pilot) then

    if (PRESS < MODTOP) then fail(CONSTANT); endif; # <=1. dans cln
    if PRESS notin (1000.,950.,925.,900.,850.,700.,600.,500.,400.,
                     300.,250.,200.,150.,100.,70.,50.,30.,20.,10.) then
        if (PRESS > MODPS) then fail(CONSTANT); endif;
    else
        if (PRESS > (MODPS*((1.-(.0065*(STALT-MODORO)/288.15))**5.256))+3.5) then
                 fail(CONSTANT); endif;
    endif;

    if VARIAB in (u10m, v10m) then
        if (CODTYP = 32) then fail(CONSTANT); endif;
        if (RLSMASK > 0.) then fail(CONSTANT); endif;
        if (STALT >= 0.) and (abs(STALT - MODORO) > 200.0) then fail(CONSTANT); endif;
    endif;

    if VARIAB in (u, v) then
       if (CODTYP = am_profiler) then
          if (PRESS < 250.) then fail(CONSTANT); endif;
       endif;
       if (CODTYP = eu_profiler) then
          if (PRESS < 250.) or (PRESS > 850.) then fail(CONSTANT); endif;
       endif;
    endif;

endif;

!--------------------- SCAT CONSTANT DATA SELECTION -----------------

if (OBSTYP = scatt) then
!  002 - ERS-2
!  004 - METOP 2(A), 003 - METOP 1(B), 005 - METOP 3(C),
!  281 - QUIKSCAT
<<<<<<< HEAD
!  421 - OCEANSAT-2, 422 - SCATSAT-1
!  502 - HY-2A
!  801 - ISS

    !if STATID notin ("     002","     004","     003" !CP TORM after testing
    !                ,"     281","     421","     502","     801") then fail (CONSTANT); endif;
    if (SATELLITE_IDENTIFIER) notin (2,4,3,281,421,422,502,801) then fail (CONSTANT); endif;
=======
!  421 - OCEANSAT-2, 422 - SCATSAT-1, 423 - OCEANSAT-3
!  502 - HY-2A, 503 -  HY-2B, !to confirm 524 - FY-3E
!  801 - ISS, 802 - CFOSAT 

    if (SATELLITE_IDENTIFIER) notin (2,4,3,5
                                    ,281
                                    ,421,422,423
                                    ,502,503
                                    ,801,802) then fail (CONSTANT); endif;
>>>>>>> mf-CY46T1_bf.02

    if VARIAB notin (ambigv,ambigu) then fail(CONSTANT); endif;

!  land-sea mask
    if (RLSMASK > scattland) then fail(CONSTANT); endif;

!  sea-ice mask
    if (MODTS < scattsst) then fail(CONSTANT); endif;

endif;

!------------- SATELLITES RADIANCES/RETRIEVALS DATA SELECTION -------------

if (OBSTYP = satem) then

   if (VARIAB = rawbt) then
     if (SENSOR = ssmi_sensor) or (SENSOR = ssmis_sensor) then
       if (OBS_VALUE < 50) or (OBS_VALUE > 350) then fail(CONSTANT); endif;
       if (OBS_VALUE-FG_DEPARTURE < 50) or (OBS_VALUE-FG_DEPARTURE > 350) then 
               fail(CONSTANT); endif;
     else
!F Suzat: in low frequency channel there is some time very low value on ocean
       if (OBS_VALUE < 50) or (OBS_VALUE > 350) then fail(CONSTANT); endif;
       if (OBS_VALUE-FG_DEPARTURE < 50) or (OBS_VALUE-FG_DEPARTURE > 350) then 
               fail(CONSTANT); endif;
     endif;
     if (abs(FG_DEPARTURE) > 20) then fail(CONSTANT); endif;
   endif;

!    AMSU-B selection -------------------------------------------------

    if (SENSOR = amsub) or (SENSOR = mhs) then

        if (STATID = "     206") and (PRESS in (3,4,5))  then fail(CONSTANT); endif;
        if (STATID = "     207") and (PRESS in (3,4,5))  then fail(CONSTANT); endif;
        if (STATID = "     208") and (PRESS in (3,4,5))  then fail(CONSTANT); endif;
        if (STATID = "     223") and (PRESS in (3))  then fail(CONSTANT); endif;

        if FOV in (1,2,3,4,5,6,7,8,9,82,83,84,85,86,87,88,89,90)
          then fail(CONSTANT); endif;

        if (PRESS = 1) then fail(CONSTANT); endif;
        if (PRESS = 2) then fail(CONSTANT); endif;

        if (RLSMASK < 0.1) then  ! mer
            if (PRESS in (3,4,5)) and (MODTS < 243.) then
            fail(CONSTANT);endif;
        endif;

        if (RLSMASK >= 0.1) then  ! terre
          if (abs(LAT) > 55.) then
             if (PRESS = 5) then fail(CONSTANT); endif;
             if (PRESS = 4) and (MODORO > 1000 ) then fail(CONSTANT); endif;
             if (PRESS = 3) and (MODORO > 1500 ) then fail(CONSTANT); endif;
          else
            if (PRESS = 5) and (MODORO > 1000 ) then fail(CONSTANT); endif;
            if (PRESS = 4) and (MODORO > 1000 ) then fail(CONSTANT); endif;
            if (PRESS = 3) and (MODORO > 1500 ) then fail(CONSTANT); endif;
          endif;
        endif;

! Passive mode
!       fail(EXPERIMENTAL);

    endif;     ! SENSOR amsub/mhs

!    MWHS2 selection -------------------------------------------------

    if (SENSOR = mwhs2) then

        ! Window channels
        if (PRESS = 1) then fail(CONSTANT); endif;
        if (PRESS = 10) then fail(CONSTANT); endif;


        if (RLSMASK < 0.1) then  ! mer
            if (PRESS in (2,3,4,5,6,7,8,9,11,12,13,14,15)) and (MODTS < 243.) then
            fail(CONSTANT);endif;
        endif;

        if (RLSMASK >= 0.1) then  ! terre
          if (abs(LAT) > 55.) then
            if (PRESS = 15) then fail(CONSTANT); endif;
            if (PRESS = 14) and (MODORO > 1000 ) then fail(CONSTANT); endif;
            if (PRESS = 13) and (MODORO > 1000 ) then fail(CONSTANT); endif;
            if (PRESS = 12) and (MODORO > 1000 ) then fail(CONSTANT); endif;
            if (PRESS = 11) and (MODORO > 1500 ) then fail(CONSTANT); endif;
       	    
   	    if (PRESS = 9) then fail(CONSTANT); endif;
            if (PRESS = 8) then fail(CONSTANT); endif;
            if (PRESS = 7) then fail(CONSTANT); endif;
            if (PRESS = 6) and (MODORO > 1000 ) then fail(CONSTANT); endif;
            if (PRESS = 5) and (MODORO > 1500 ) then fail(CONSTANT); endif;
            if (PRESS = 4) and (MODORO > 1500 ) then fail(CONSTANT); endif;
            if (PRESS = 3) and (MODORO > 1500 ) then fail(CONSTANT); endif;

          else
            if (PRESS = 15) and (MODORO > 1000 ) then fail(CONSTANT); endif;
	    if (PRESS = 14) and (MODORO > 1000 ) then fail(CONSTANT); endif;
            if (PRESS = 13) and (MODORO > 1000 ) then fail(CONSTANT); endif;
	    if (PRESS = 12) and (MODORO > 1000 ) then fail(CONSTANT); endif;
            if (PRESS = 11) and (MODORO > 1500 ) then fail(CONSTANT); endif;
            
            if (PRESS = 9) and (MODORO > 1000 ) then fail(CONSTANT); endif;
    	    if (PRESS = 8) and (MODORO > 1000 ) then fail(CONSTANT); endif;
       	    if (PRESS = 7) and (MODORO > 1000 ) then fail(CONSTANT); endif;
       	    if (PRESS = 6) and (MODORO > 1000 ) then fail(CONSTANT); endif;
            if (PRESS = 5) and (MODORO > 1500 ) then fail(CONSTANT); endif;
            if (PRESS = 4) and (MODORO > 1500 ) then fail(CONSTANT); endif;
	    if (PRESS = 3) and (MODORO > 1500 ) then fail(CONSTANT); endif;
          endif;
        endif;

        if (PRESS in (2,3,4,5,6,7,8,9,13,14)) then fail(EXPERIMENTAL); endif;

    endif;     ! SENSOR mwhs2

!    MTVZAGY selection -------------------------------------------------

    if (SENSOR = mtvzagy) then

      if RLSMASK > 0.01 then ! Land
	fail(CONSTANT);  ! chan25 89ghz is KO -> 37ghz is used for cloud Screening, valid over sea only
        ! Blacklist sounding channels depending on the model orography
        if (PRESS in (15,16,17))  and (MODORO > 500)  then fail(CONSTANT); endif;
        if (PRESS in (18,19))  and (MODORO > 1500) then fail(CONSTANT); endif;
        if (PRESS in (27,28)) and (MODORO > 1000) then fail(CONSTANT); endif;
        if (PRESS in (29))   and (MODORO > 1500) then fail(CONSTANT); endif;

        ! Avoid snow covered lands for near surface H2O sounding channels
        ! and for QC window channels
        if ((abs(LAT) > 55. or MODTS < 278.)) and (PRESS in (1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29))
           then fail(CONSTANT); endif;

        ! Remove coasts
        if (PRESS in (1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29)) and (RLSMASK < 0.5) then fail(CONSTANT); endif;

      else ! Sea and Sea Ice

        ! Avoid sea-ice and cold sea for SSMI like surface channels
        if ((MODTS < 278.) or (abs(LAT) > 55.) ) and (PRESS in (1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29))
           then fail(CONSTANT); endif;

      endif;

      if (PRESS in (1,2,3,4,5,6,7,8,9,10,11,12,13,14)) then fail(CONSTANT); endif;
    !flo disable mtvzagy 
      if (PRESS in (1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29)) then fail(EXPERIMENTAL); endif;
    endif;     ! SENSOR mtvzagy

!    AMSR2 selection -------------------------------------------------

    if (SENSOR = amsr2) then

      if RLSMASK > 0.01 then ! Land
	     fail(CONSTANT);
      else ! Sea and Sea Ice
        ! Avoid sea-ice and cold sea for SSMI like surface channels
        if ((MODTS < 278.) or (abs(LAT) > 55.) ) then 
            fail(CONSTANT);
        else
            fail(EXPERIMENTAL);
        endif;
      endif;
    endif;     ! SENSOR amsr2

!    MWRI selection -------------------------------------------------

    if (SENSOR = mwri) then

      if RLSMASK > 0.01 then ! Land
             fail(CONSTANT);
      else ! Sea and Sea Ice
        ! Avoid sea-ice and cold sea for SSMI like surface channels
        if ((MODTS < 278.) or (abs(LAT) > 55.) ) then
            fail(CONSTANT);
        else
            fail(EXPERIMENTAL);
        endif;
      endif;
    endif;     ! SENSOR mwri

!      SSMI selection ----------------------------------------------------

    if (SENSOR = ssmi_sensor) then

        if (STATID in ("     248")) then fail(CONSTANT); endif;

        if (RLSMASK >= 0.1) then fail(CONSTANT); endif;   ! terre
       
    endif;       ! SENSOR = SSMI
!
!      SSMIS selection ----------------------------------------------------

    if (SENSOR = ssmis_sensor) then

      ! Problem on DMSP17
      if ((STATID = "     285") and (PRESS in (4))) then fail(CONSTANT); endif;
      ! Problem on DMSP18
      if ((STATID = "     286") and (PRESS in (8))) then fail(CONSTANT); endif;

      ! Blacklist mesospheric channels
       if PRESS in (19,20,21,22,23,24)
          then fail(CONSTANT); endif;

      ! Blacklist unused AMSU-like window chanels
      if PRESS in (1)
        then fail(CONSTANT); endif;

      ! Bias correction for QC window channels
      if (PRESS in (2,8)) then fail(EXPERIMENTAL); endif;

      ! Blacklist channels depending on the model level top 
      ! Model top below arometop_thld
      if (MODTOP > arometop_thld) then
        if (PRESS in (3,5,6,7)) then fail(CONSTANT); endif;
      endif;

      if RLSMASK > 0.01 then ! Land

        ! Blacklist SSMI-like window chanels over land
        if PRESS in (12,13,14,15,16,17,18)
          then fail(CONSTANT); endif;

        ! Blacklist sounding channels depending on the model orography
        if (PRESS in (2,3))  and (MODORO > 500)  then fail(CONSTANT); endif;
        if (PRESS in (4,5))  and (MODORO > 1500) then fail(CONSTANT); endif;
        if (PRESS in (8))    and (MODORO > 500)  then fail(CONSTANT); endif;
        if (PRESS in (9,10)) and (MODORO > 1000) then fail(CONSTANT); endif;
        if (PRESS in (11))   and (MODORO > 1500) then fail(CONSTANT); endif;

        ! Avoid snow covered lands for near surface H2O sounding channels
        ! and for QC window channels
        if ((abs(LAT) > 55. or MODTS < 278.)) and (PRESS in (2,8,9))
           then fail(CONSTANT); endif;

        ! Remove coasts
        if (PRESS in (3,4,9)) and (RLSMASK < 0.5) then fail(CONSTANT); endif;

        ! On F-18, Ch8 is broken so we do not have a proper QC for humidity channels
        if (STATID = "     286") and (PRESS in (9,10,11))
            then fail(CONSTANT); endif;

      else ! Sea and Sea Ice

        ! Avoid sea-ice and very cold sea for SSMI like surface channels
        if (MODTS < 278.) and (PRESS in (12,13,14,15,16,17,18))
           then fail(CONSTANT); endif;

        ! Avoid sea-ice for QC window channels
        if (MODTS < 271.45) and (PRESS in (2,8))
            then fail(CONSTANT); endif;

        ! Avoid cold seas for near surface H2O sounding channels
        if (MODTS > 271.45 and MODTS < 278.) and (PRESS in (9))
           then fail(CONSTANT); endif;

        ! On F-18, Ch8 is broken so we cannot retrieve emissivity over sea-ice
        if (MODTS < 271.45) and (STATID = "     286") and (PRESS in (9,10,11))
            then fail(CONSTANT); endif;

      endif;

      ! Channel 6 & 7 only monitored
      ! if (PRESS in (6,7)) then fail(EXPERIMENTAL); endif;

      ! We are not very confident in F-16 sounding channels
      if ((STATID = "     249") and (PRESS in (3,4,5,6,7,9,10,11)))
          then fail(EXPERIMENTAL); endif;
       
      ! For now, just monitor SSMIS...
      ! if PRESS in (1,2,3,4,5,6,7,8,9,10,11) then fail(EXPERIMENTAL); endif;

      ! F19 (down already but may be come back..?)
      if (STATID = "     287") then fail(EXPERIMENTAL); endif;

    endif;   ! sensor = SSMIS


!      AIRS  selection ----------------------------------------------------

    if (SENSOR = airs) then

       if (FOV > 80) then fail(CONSTANT); endif;
       if (FOV < 10) then fail(CONSTANT); endif;

       if (MODTOP > arometop_thld) then
         if (PRESS > 0) then fail(CONSTANT); endif;
       endif;

       if (RLSMASK > 0.1) then ! terre
         if (PRESS notin (1,6,7,15,16,20,21,22,27,28,39,40,51,52,59,68,69,86,92,93,98,99,104,105,110,111,116,117,123,124,128,129,138,139,144,145,150,151,156,157,159,162,165,168,169,170,172,173,174,175,177,179,180,182,185,186))
           then fail(CONSTANT);
         endif;
       else
         if (MODTS < 271.45)  then ! glace de mer
           if (PRESS notin (1,6,7,15,16,20,21,22,27,28,39,40,51,52,59,68,69,86,92,93,98,99,104,105,110,111,116,117,123,124,128,129,138,139,144,145,150,151,156,157,159,162,165,168,169,170,172,173,174,175,177,179,180,182,185,186))
             then fail(CONSTANT);
           endif;
         else ! mer libre
           if (PRESS notin (1,6,7,15,16,20,21,22,27,28,39,40,51,52,59,68,69,86,92,93,98,99,104,105,110,111,116,117,123,124,128,129,138,139,144,145,150,151,156,157,159,162,165,168,169,170,172,173,174,175,177,179,180,182,185,186,190,192,193,198,201,204,207,210,213,215,216,218,224,239,250,251)) then
                 if (SPECIFIC > 0.) then ! we monitor channels
                   fail(EXPERIMENTAL);
                 else ! we reject channels
                   fail(CONSTANT);
                 endif;
           endif;
         endif;
       endif;

    endif;       ! SENSOR = AIRS

!      HIRS selection -----------------------------------------------------

    if (SENSOR = hirs) then
!       Reject any locally received HIRS data
        if ((GEN_CENTRE notin(74)) and (GEN_CENTRE=254 and GEN_SUBCENTRE notin (0))) then
           fail(CONSTANT);
        endif;

        if PRESS in (1,2,3,8,9,10,13) or (PRESS >=16) then fail(CONSTANT); endif;

        if FOV in (1,2,3,54,55,56)   then fail(CONSTANT); endif;                  

        if (MODTOP > arometop_thld) then
          if (PRESS in (4,5,6,7,9,12,15)) then fail(CONSTANT); endif;
        endif;

        if (RLSMASK >= 0.1) then    ! terre
            if (PRESS /= 12) then fail(CONSTANT); endif;
            if (MODORO > 1500) and (PRESS = 12) then fail(CONSTANT); endif;

        else   ! mer
     
            if (PRESS = 7) and ((WINCHAN_DEP < -1.) or (WINCHAN_DEP > 2.)) then fail(CONSTANT); endif;
            if (abs(WINCHAN_DEP) > 4.) and (PRESS = 11) then fail(CONSTANT); endif;

            if (MODTS < 271.45) and PRESS in (4,5,6,7,11,12,14,15) then fail(MONTHLY); endif;

!          AREA1: 90S~60S
            if (-90 <= LAT <= -60) then
                if (PRESS =  4) and (abs(WINCHAN_DEP) > 12.) then fail(MONTHLY); endif;
                if (PRESS =  5) and (abs(WINCHAN_DEP) >  6.) then fail(MONTHLY); endif;
                if (PRESS =  6) and (abs(WINCHAN_DEP) >  4.) then fail(MONTHLY); endif;
                if (PRESS = 14) and (abs(WINCHAN_DEP) >  3.) then fail(MONTHLY); endif;
                if (PRESS = 15) and (abs(WINCHAN_DEP) >  4.) then fail(MONTHLY); endif;
            endif;       ! AREA1

!          AREA2: 60S~30S
            if (-60 < LAT <= -30) then
                if (PRESS =  4) and (abs(WINCHAN_DEP) > 10.) then fail(MONTHLY); endif;
                if (PRESS =  5) and (abs(WINCHAN_DEP) >  4.) then fail(MONTHLY); endif;
                if (PRESS =  6) and (abs(WINCHAN_DEP) >  3.) then fail(MONTHLY); endif;
                if (PRESS = 14) and ((WINCHAN_DEP < -2.5) or (WINCHAN_DEP > 3.)) then 
                    fail(MONTHLY); endif;
                if (PRESS = 15) and (abs(WINCHAN_DEP) >  3.) then fail(MONTHLY); endif;
            endif;        ! AREA2
    
!          AREA3: 30S~30N
            if (-30 < LAT <= 30) then
                if (PRESS =  4) and (abs(WINCHAN_DEP) >  5.) then fail(MONTHLY); endif;
                if (PRESS =  5) and ((WINCHAN_DEP < -2.0) or (WINCHAN_DEP > 3.)) then 
                    fail(MONTHLY); endif;
                if (PRESS =  6) and ((WINCHAN_DEP < -1.5) or (WINCHAN_DEP > 3.)) then 
                    fail(MONTHLY); endif;
                if (PRESS = 14) and ((WINCHAN_DEP < -1.6) or (WINCHAN_DEP > 3.)) then 
                    fail(MONTHLY); endif;
                if (PRESS = 15) and ((WINCHAN_DEP < -2.0) or (WINCHAN_DEP > 3.)) then 
                    fail(MONTHLY); endif;
            endif;       ! AREA3

!          AREA4: 30N~60N
            if (30 < LAT <= 60) then
                if (PRESS =  4) and (abs(WINCHAN_DEP) >  8.) then fail(MONTHLY); endif;
                if (PRESS =  5) and (abs(WINCHAN_DEP) >  4.) then fail(MONTHLY); endif;
                if (PRESS =  6) and (abs(WINCHAN_DEP) >  3.) then fail(MONTHLY); endif;
                if (PRESS = 14) and ((WINCHAN_DEP < -2.) or (WINCHAN_DEP > 3.)) then
                    fail(MONTHLY); endif;
                if (PRESS = 15) and (abs(WINCHAN_DEP) >  3.) then fail(MONTHLY); endif;
            endif;     ! AREA4
            
!          AREA5: 60N~90N
            if (60 < LAT <= 90) then
                if (PRESS =  4) and (abs(WINCHAN_DEP) >  8.) then fail(MONTHLY); endif;
                if (PRESS =  5) and (abs(WINCHAN_DEP) >  4.) then fail(MONTHLY); endif;
                if (PRESS =  6) and (abs(WINCHAN_DEP) >  3.) then fail(MONTHLY); endif;
                if (PRESS = 14) and ((WINCHAN_DEP < -2.5) or (WINCHAN_DEP > 3.)) then 
                    fail(MONTHLY); endif;
                if (PRESS = 15) and (abs(WINCHAN_DEP) >  3.) then fail(MONTHLY); endif;
            endif;      ! AREA5
        endif;
        
        if PRESS in (11,12) and (FG_DEPARTURE < -3.) then fail(CONSTANT); endif;
        if (abs(WINCHAN_DEP) > 10.) and (PRESS = 12) then fail(CONSTANT); endif;

        if  STATID in ("     207","     003") then fail(EXPERIMENTAL); endif;

    endif;       ! SENSOR = HIRS

!       AMSU-A selection -------------------------------------------------------

    if (SENSOR = amsua) then
<<<<<<< HEAD

        if (STATID = "     003") and (PRESS in (7))               then fail(CONSTANT); endif;
        if (STATID = "     004") and (PRESS in (7,8))             then fail(CONSTANT); endif;
=======
               
        if (STATID = "     004") and (PRESS in (7))               then fail(CONSTANT); endif;
>>>>>>> mf-CY46T1_bf.02
        if (STATID = "     206") and (PRESS in (6,11))            then fail(CONSTANT); endif;
        if (STATID = "     207") and (PRESS in (5,6,7,8,9,10,12)) then fail(CONSTANT); endif;
        if (STATID = "     222") and (PRESS in (7))               then fail(CONSTANT); endif;
        if (STATID = "     223") and (PRESS in (7,8))             then fail(CONSTANT); endif;


        if FOV in (1,2,3,28,29,30) then fail(CONSTANT); endif;

        if PRESS in (1,2,3,4,5,10,11,12,13,14,15) then fail(CONSTANT); endif;

        ! Blacklist channels depending on the model level top 
        ! Model top below arometop_thld
        if (MODTOP > arometop_thld) then
          if (PRESS in (10,11,12,13)) then fail(CONSTANT); endif;
        endif;

        if (RLSMASK >= 0.5) then    ! terre
            if (MODORO >  500) and (PRESS = 5) then fail(CONSTANT); endif;
            if (MODORO > 1500) and (PRESS = 6) then fail(CONSTANT); endif;
        else ! ocean and coasts
            if (RLSMASK >= 0.01) and PRESS in (5,6) then fail(CONSTANT); endif;
        endif;

! Passive mode
!        fail(EXPERIMENTAL);

    endif;   ! SENSOR = AMSUA

!      ATMS selection -----------------------------------------------------------
 
    if (SENSOR = atms) then

        ! Remove unused window channels
        if PRESS in (1,2,3,4,16) then fail(CONSTANT); endif;

        ! Bias correction for QC channels
        if ((PRESS in (5) ) and (MODORO > 1500)) then fail(CONSTANT); endif;
        if ((PRESS in (17)) and (MODORO > 1500)) then fail(CONSTANT); endif;
        if (PRESS in (5,17)) then fail(EXPERIMENTAL); endif;

        ! Blacklist channels depending on the model level top 
        ! Model top below arometop_thld
        if (MODTOP > arometop_thld) then
          if (PRESS in (10,11,12,13,14,15)) then fail(CONSTANT); endif;
        endif;

        ! For given channels, remove some data near the edges of the swath
        ! Remove 1 on the right side
        if (PRESS in (8)) and (FOV >= 93) then fail(CONSTANT); endif;
        ! Remove 1 on each side
        if (PRESS in (9,14,15)) and ((FOV <= 4) or (FOV >= 93)) then fail(CONSTANT); endif;
        ! Remove 2 on the right side, 1 on the left side
        if (PRESS in (10)) and ((FOV <= 4) or (FOV >= 89)) then fail(CONSTANT); endif;
        ! Remove 2 on each side
        if (PRESS in (5,11,12,13,17)) and ((FOV <= 8) or (FOV >= 89)) then fail(CONSTANT); endif;

        ! Blacklisting over lands
        if (RLSMASK >= 0.1) then
            ! Elevation check
            if (MODORO >  500) and (PRESS in (6))         then fail(CONSTANT); endif;
            if (MODORO > 1000) and (PRESS in (18,19,20))  then fail(CONSTANT); endif;
            if (MODORO > 1500) and (PRESS in (7,21,22))   then fail(CONSTANT); endif;
            ! No near-surface H2O channels at high lattitudes
            if (abs(LAT) > 55.) and (PRESS in (18)) then fail(CONSTANT); endif;

        ! Blacklisting over sea
        else

            ! Over sea-ice, for low-peaking channels, remove the FOVs located 
            ! near the edge of the swath (problem with the surface assumtion ?)
            if (MODTS < 271.45) and (PRESS in (6,7,18,19,20)) and ((FOV <= 8) or (FOV >=89)) then
                fail(CONSTANT);
            endif;
        
        endif;
     
        ! Monitor upper stratosphere channels
        if PRESS in (15) then fail(EXPERIMENTAL); endif; 
 
    endif;  ! SENSOR = ATMS

!    SAPHIR selection -------------------------------------------------

    if (SENSOR = saphir) then

        if (RLSMASK >= 0.1) then  ! land
          if (PRESS = 6)        and (MODORO > 500  ) then fail(CONSTANT); endif;
	        if (PRESS in (3,4,5)) and (MODORO > 1000 ) then fail(CONSTANT); endif;
          if (PRESS = 2)        and (MODORO > 1500 ) then fail(CONSTANT); endif;
        endif;


    endif;     ! SENSOR saphir

!    GMI selection -------------------------------------------------

    if (SENSOR = gmi) then

        ! Bias correction for QC channels
        if ((PRESS in (7,11) ) and (MODORO > 1500)) then fail(CONSTANT); endif;

        ! Blacklisting over mountains
        if (RLSMASK >= 0.1) then  ! land
          if (PRESS in (5,12,13)) and (MODORO > 1000  ) then fail(CONSTANT); endif;
        endif;

        ! Remove unused window channels
        if PRESS in (1,2,3,4,5,6,7,8,9,10,11) then fail(EXPERIMENTAL); endif;

    endif;     ! SENSOR gmi

!      MTSAT selection -------------------------------------------------------

    if (SENSOR = mtsatimg) then

       if (PRESS in (1,2,4)) then fail(CONSTANT); endif;

    endif;   ! SENSOR = METEOSAT

!      METEOSAT selection -------------------------------------------------------

    if (SENSOR = meteosat) then
      if (STATID) notin ("     054") then

       if (abs(WINCHAN_DEP) > 2.5) then fail(CONSTANT); endif;

      endif;
    endif;   ! SENSOR = METEOSAT

!      SEVIRI selection -------------------------------------------------------

    if (SENSOR = msg_hr) then

        if PRESS in (1,5) then fail(CONSTANT); endif;

        if (RLSMASK >= 0.1) then  ! terre
           if PRESS in (6) then fail(CONSTANT); endif;
           if PRESS in (4,7,8)  and ((MODORO >= 1000) or (RLSMASK<0.8)) then fail(CONSTANT); endif;
        else ! sea
           if (MODTS < 271.45) and PRESS in (4,6,7,8) then fail(CONSTANT); endif;
        endif; 

    endif;  ! SENSOR = MSG_hr

    if (SENSOR = msg) then

        if PRESS in (1) then fail(CONSTANT); endif;

        if (RLSMASK >= 0.1) then  ! terre
           if PRESS in (4,5,6,7,8) then fail(CONSTANT); endif;
        else ! sea
           if (MODTS < 271.45) and PRESS in (4,5,6,7,8) then fail(CONSTANT); endif;
        endif;

        if PRESS in (5,7) then fail(EXPERIMENTAL); endif;

    endif;

    if (SENSOR = ahi) then

        if PRESS in (1,11,12) then fail(CONSTANT); endif;

        if (RLSMASK >= 0.1) then  ! terre
          if PRESS in (5,6,7,8,9,10) then fail(CONSTANT); endif;
        else
          if (MODTS < 271.45) and PRESS in (5,6,7,8,9,10) then fail(CONSTANT); endif;
        endif;

        if PRESS in (5,6,7,9) then fail(EXPERIMENTAL); endif;

    endif;

    if (SENSOR = abi) then

        if PRESS in (1,11,12) then fail(CONSTANT); endif;

        if (RLSMASK >= 0.1) then  ! terre
          if PRESS in (5,6,7,8,9,10) then fail(CONSTANT); endif;
        else
          if (MODTS < 271.45) and PRESS in (5,6,7,8,9,10) then fail(CONSTANT); endif;
        endif;

        if PRESS in (5,6,7,9) then fail(EXPERIMENTAL); endif;

    endif;

    if (SENSOR = goesimg) then
 
        if PRESS in (1) then fail(CONSTANT); endif;
 
        if (RLSMASK >= 0.1) then  ! terre
           if PRESS in (3,4) then fail(CONSTANT); endif;
        else ! sea
           if (MODTS < 271.45) and PRESS in (3,4) then fail(CONSTANT); endif;
        endif;
 
    endif;

endif;

!-------------------- SATOB CONSTANT DATA SELECTION ------------------------

if (OBSTYP = satob) then
    if VARIAB notin (u,v) then fail(CONSTANT); endif;

!  004 - METOP 2(A), 003 - METOP 1(B), 005 - METOP 3(C), 852 - dualMETOP
!  052 - MET 5,      053 - MET 6,      054 - MET 7
!  055 - MET 8,      056 - MET 9,      057 - MET 10,    070 - MET 11
!  171 - MTSAT 1R    172 - MTSAT 2,    173 - Himawari 8 174 - Himawari 9
!  253 - GOES 9,     254 - GOES 10,    255 - GOES 11,   256 - GOES 12,  257 - GOES 13
!  258 - GOES 14,    259 - GOES 15,    270 - GOES 16(R),    271 - GOES 17(S)
!  206 - NOAA 15,    207 - NOAA 16,    208 - NOAA 17,   209 - NOAA 18,  223 - NOAA 19,  224 - NPP
!  783 - MODIS (TERRA, NOAA/NESDIS),   784 - MODIS (AQUA, NOAA/NESDIS),
!  773 - MODIS (TERRA, CIMSS),         774 - MODIS (AQUA, CIMSS)

!  Channels WVCL/IR/VIS/WV/comb_spec_channels/WVMW = 0/1/2/3/4/5 (as ECMWF)
!  For satellites with different channels in the same spectral region
!     RETR_TYP (comp_method@satob) are fixed by satellites in satobfreq_bynam called in bator prg

!  Blacklist by satellites
    if (SATELLITE_IDENTIFIER) notin (4,3,852,53,54,55,56,57,70
                      ,171,172,173,174
                      ,206,207,208,209,223,224
                      ,255,256,257,258,259,270
                      ,783,784
                      )
    then                fail(CONSTANT); endif;

!  Blacklist channels by satellites
    if (SATELLITE_IDENTIFIER =   4) and RETR_TYP notin (ir) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER =   3) and RETR_TYP notin (ir) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER =   5) and RETR_TYP notin (ir) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 852) and RETR_TYP notin (ir) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER =  53) and RETR_TYP notin (wvcl,ir,vis) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER =  54) and RETR_TYP notin (wvcl,ir,vis) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER =  55) and RETR_TYP notin (wvcl1,wvcl2,ir3,vis2,vis3) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER =  56) and RETR_TYP notin (wvcl1,wvcl2,ir3,vis2,vis3) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER =  57) and RETR_TYP notin (wvcl1,wvcl2,ir3,vis2,vis3) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER =  70) and RETR_TYP notin (wvcl1,wvcl2,ir3,vis2,vis3) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 171) and RETR_TYP notin (wvcl,ir,vis) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 172) and RETR_TYP notin (wvcl,ir,vis) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 173) and RETR_TYP notin (wvcl1,wvcl2,wvcl3,ir1,vis1,vis3) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 174) and RETR_TYP notin (wvcl1,wvcl2,wvcl3,ir1,vis1,vis3) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 255) and RETR_TYP notin (wvcl3,ir1,vis1) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 256) and RETR_TYP notin (wvcl3,ir1,vis1) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 257) and RETR_TYP notin (wvcl3,ir1,vis1) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 258) and RETR_TYP notin (wvcl3,ir1,vis1) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 259) and RETR_TYP notin (wvcl3,ir1,vis1) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 270) and RETR_TYP notin (wvcl3,ir1,vis1) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 271) and RETR_TYP notin (wvcl3,ir1,vis1) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 783) and RETR_TYP notin (wvcl,ir,wvmw) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 784) and RETR_TYP notin (wvcl,ir,wvmw) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 206) and RETR_TYP notin (ir) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 207) and RETR_TYP notin (ir) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 208) and RETR_TYP notin (ir) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 209) and RETR_TYP notin (ir) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 223) and RETR_TYP notin (ir) then fail(CONSTANT); endif;
    if (SATELLITE_IDENTIFIER = 224) and RETR_TYP notin (ir) then fail(CONSTANT); endif;

! Others
    if (SATELLITE_IDENTIFIER < 850) then  ! polar or geostationnary winds, single platforms

        if mod(int(SATELLITE_IDENTIFIER*.1),2) = 0 then  ! polar winds

            if (RLSMASK > 0.1) then
                if (PRESS > 700.) then fail(CONSTANT); endif;
            else
                if (RETR_TYP = wvmw) and (PRESS > 700.) then fail(CONSTANT); endif;
                if (RETR_TYP = ir) and (PRESS > 850.) then fail(CONSTANT); endif;
            endif;

        else  !  geostationnary winds

            if (CODTYP = 90) then ! winds in BUFR: QI-blacklist

<<<<<<< HEAD
                if (SATELLITE_IDENTIFIER) in (224,270) then
=======
                if (SATELLITE_IDENTIFIER) in (224,270,271) then
>>>>>>> mf-CY46T1_bf.02
                  if (QI_NOFC>100) then fail(MONTHLY); endif;
                  qi = QI_NOFC - 5;
                else
                  if (QI_FC>100) then fail(MONTHLY); endif;
                  qi = QI_FC;
                endif;

                if (qi<85) then fail(MONTHLY); endif;

                if RETR_TYP IN (vis,vis1,vis2,vis3) and (PRESS <= 700.) then fail(MONTHLY); endif;

                if RETR_TYP IN (wvcl,wvcl1,wvcl2,wvcl3)  then
                    if (PRESS >  400.) then fail(MONTHLY); endif;
                    if (PRESS <= 400.) and (abs(LAT) < 20.) and (qi < 90) then
                        fail(MONTHLY); endif;
                endif;

                if (RLSMASK > satobland) and (PRESS > 700.) then fail(MONTHLY); endif;
                if (abs(LAT) >= 20.) and (PRESS < 800.) and (PRESS >= 350.) then
                    fail(MONTHLY); endif;

            endif;

            ! all formats (BUFR,SATOB(ascii))

            ! Geographical blacklist based on SATZA (geostationnary)
            if (SATZA > satobsatza) then fail(CONSTANT); endif;
            if (SATZA > satobsatza_54) and (SATELLITE_IDENTIFIER =  54) then fail(CONSTANT); endif;

            if (RLSMASK > satobland) and (LAT > 30.) then fail(CONSTANT); endif;

            if (LAT > 30.) and (LON >- 100.) and (LON < -55.) then fail(CONSTANT); endif;

        endif;

    endif;

endif;  ! SATOB

!-------------------- GPSRO CONSTANT DATA SELECTION ------------------------

if (OBSTYP = limb) and (CODTYP = pgpsro) then

   ! flag suspicious observations
   if (RETR_TYP >= 65536) then fail(CONSTANT); endif;

   ! remove departures in excess of 10%
   if (abs(FG_DEPARTURE / OBS_VALUE * 100.) > 10.) then fail(CONSTANT); endif;

   ! blacklist very high measurements
   if (PRESS_RL >= 50000.) then fail(CONSTANT); endif;

   ! blacklist METOP/GRAS measurements, METOP-A and METOP-B, METOP-C 
   if STATID in ("     004","     003","     005") then
      ! remove all data below 8 km
      if (PRESS_RL < 8000.) then fail(CONSTANT); endif;
   endif;

   ! blacklist FY3-C/GNOS measurements 
   if STATID in ("     522") then
      ! in tropics remove data below 10 km
      if (abs(LAT) <= 20.) and (PRESS_RL < 10000.) then fail(CONSTANT); endif;
      ! in extra-tropical regions remove data below 8 km
      if (abs(LAT) > 20.) and (PRESS_RL < 8000.) then fail(CONSTANT); endif;
   endif;


endif;  ! GPSRO

!------------------ IASI  selection ------------------------------------------

if (SENSOR = iasi) then

<<<<<<< HEAD
       if (PRESS >= 0) then
          if (RLSMASK >= 0.1) then ! land
             if PRESS notin (38,   51,   63,   85,  104,  109,  167,  173,  180,  185,
                            193,  199,  205,  207,  212,  224,  230,  236,  239,  242,
                            243,  249,  296,  345,  386,  389,  432, 2701, 2819, 2910,
                           2919, 2991, 2993, 3002, 3098, 3281, 3309, 3442, 3484, 3491,
                           3499, 3506, 3575, 3582, 3658, 4032) then ! not assimilated
                fail(CONSTANT);
             endif;
!             else
!                fail(EXPERIMENTAL);
!             endif;
=======
   ! AROME
   if (MODTOP > arometop_thld) then

      ! channels assimilated whatever the surface type
      if (PRESS notin (2701,2910,2991,2993,3002,3008,3014,3027)) then
         if (RLSMASK >= 0.1) then ! land
            if PRESS notin (327,345,350,356,375,383,386,398,401,404,407,410,414,426,428,432,434,439,445,457,515,1191,1271,2951,2958,3049,3058,3105,5368,5383,5397,5401,5403,5405,5483) then ! not assimilated
               fail(CONSTANT);
            endif;
         else ! sea
            if (MODTS < 271.45) then ! seaice
               fail(CONSTANT);
            else ! open sea
               if PRESS notin (327,345,350,356,375,383,386,398,401,404,407,410,414,426,428,432,434,439,445,457,515,1191,1194,1271,2951,2958,3049,3058,3105,5368,5383,5397,5401,5403,5405,5483) then ! not assimilated
                fail(CONSTANT);
               endif;
            endif;
         endif;
      endif;

   ! ARPEGE / ALADIN
   else

      ! channels assimilated whatever the surface type
       if (PRESS notin (49,51,55,57,59,61,63,66,79,81,83,85,87,104,109,111,113,116,122,125,128,131,133,135,138,141,144,146,148,151,154,157,159,161,163,167,170,173,176,179,180,185,187,193,199,205,207,210,212,214,217,219,222,224,226,230,232,239,242,246,254,260,265,267,269,275,280,282,294,296,299,306,2701,2910,2991,2993,3002,3008,3014,3027)) then
          if (RLSMASK >= 0.1) then ! land
             if PRESS notin (323, 327,329, 345,347, 350,354, 356,360, 366, 373, 375,383,386, 398,401,404,407,410,414, 426, 428,432,434,439,445,457,515, 1191,1271,2951,2958,3049,3058,3105,3577,5368,5383,5397,5401,5403,5405,5483,1479,1587,1626,1643,1652) then ! not assimilated
                fail(CONSTANT);
             endif;
>>>>>>> mf-CY46T1_bf.02
          else ! sea
             if (MODTS < 271.45) then ! seaice
                if PRESS notin (51,  63,   85,   104,  109,  167,  173, 180,  185,  193,
                               199,  205,  207,  212,  224,  239, 2701,2819, 2910, 2991,
                              2993, 3002, 3008,3014) then ! not assimilated
                   fail(CONSTANT);
                endif;
!                else
!                   fail(EXPERIMENTAL);
!                endif;
             else ! open sea
                if PRESS notin (38,   51,   63,   85,  104,  109,  167,  173, 180,  185,
                               193,  199,  205,  207,  212,  224,  230,  236, 239,  242,
                               243,  249,  296,  333,  337,  345,  352,  386, 389,  432,
                              2701, 2819, 2910, 2919, 2991, 2993, 3002, 3008,3014, 3098,
                              3207, 3228, 3281, 3309, 3322, 3438, 3442, 3484,3491, 3499,
                              3506, 3575, 3582, 3658, 4032) then ! not assimilated
                   fail(CONSTANT);
                endif;
!                else
!                   fail(EXPERIMENTAL);
!                endif;
             endif;
          endif;

!          fail(EXPERIMENTAL);

       endif;

endif;       ! SENSOR = IASI

!------------------ CrIS  selection ------------------------------------------

if (SENSOR = cris) then

  if (MODTOP > arometop_thld) then
    if (PRESS > 0) then fail(CONSTANT); endif;
  endif;

  ! channels assimilated whatever the surface type
  if (PRESS notin (1,3,5,7,9,11,13,15,17,19,23,25,27,33,35,37,39,41,43,45,47,49,51,53,55,57,59,61,63,65,67,69,71,73,75,77,79,81,85,89,93,113)) then
    if (RLSMASK >= 0.1) then ! land
      fail(CONSTANT);
    else ! sea
      if (MODTS < 271.45) then ! seaice
        fail(CONSTANT);
      else ! open sea
        ! channels assimilated only over sea
        if (PRESS notin (95,99,111,127,133,145,147,149,153,157,161,165,181,205,225,229,317,321,325,345,357,837,853,865,913,977)) then
          if (SPECIFIC > 0.) then ! we monitor channels
            fail(EXPERIMENTAL);
          else ! we reject channels
            fail(CONSTANT);
          endif;
        endif;
      endif;
    endif;
  endif;

endif;       ! SENSOR = CrIS

 
!-------------------- RADAR DATA SELECTION ------------------------

if (OBSTYP = radar)  then
 
 ! remove reflectivity

    if ( VARIAB = refl ) then
       if (statid ='   07774') and (elevation < 3) then  fail(CONSTANT); endif;
       if (statid ='   07606') and (elevation < 1.5) then  fail(CONSTANT); endif;
       if (statid ='   07180') and (elevation < 1) then  fail(CONSTANT); endif;
       if (statid ='   07637') and (elevation < 1.5) then  fail(CONSTANT); endif;
       if (statid ='   07291') and (elevation < 2.3) then  fail(CONSTANT); endif;
       if (statid ='   07671') and (elevation < 1.5) then  fail(CONSTANT); endif;
       if (statid ='   07645') and (elevation < 1.5) then  fail(CONSTANT); endif;
       if (statid ='   07569') and (elevation < 2.6) then  fail(CONSTANT); endif;
       if (statid ='   07745') and (elevation < 2.8) then  fail(CONSTANT); endif;
       if (statid ='   07629') and (elevation < 2.6) then  fail(CONSTANT); endif;
       if (statid ='   07572') then  fail(CONSTANT); endif;
<<<<<<< HEAD

       if (elevation < 1) then  fail(EXPERIMENTAL); endif;
=======
       if (statid ='   07760') then 
         ! pour elevation 0.4
         if (elevation<=0.6) and ((azimuth>=0) and (azimuth<=134) or (azimuth>=358)) then fail(CONSTANT); endif;
         ! pour elevation 0.8
         if (elevation>0.6) and (elevation<=1.1) and (azimuth>=14) and (azimuth<=113) then fail(CONSTANT); endif;
         ! pour elevation 1.4
         if (elevation>1.1) and (elevation<=1.6) and (azimuth>=18) and (azimuth<=105) then fail(CONSTANT); endif;
       endif; ! fin Ajaccio
>>>>>>> mf-CY46T1_bf.02
    endif;

 ! remove humitity from radar

    if ( VARIAB = rh ) then 
       if (statid ='   07774') and (elevation < 3) then  fail(CONSTANT); endif;
       if (statid ='   07606') and (elevation < 1.5) then  fail(CONSTANT); endif;
       if (statid ='   07180') and (elevation < 1) then  fail(CONSTANT); endif;
       if (statid ='   07637') and (elevation < 1.5) then  fail(CONSTANT); endif;
       if (statid ='   07291') and (elevation < 2.3) then  fail(CONSTANT); endif;
       if (statid ='   07671') and (elevation < 1.5) then  fail(CONSTANT); endif;
       if (statid ='   07645') and (elevation < 1.5) then  fail(CONSTANT); endif;
       if (statid ='   07569') and (elevation < 2.6) then  fail(CONSTANT); endif;
       if (statid ='   07745') and (elevation < 2.8) then  fail(CONSTANT); endif;
       if (statid ='   07629') and (elevation < 2.6) then  fail(CONSTANT); endif;
       if (statid ='   07572') then  fail(CONSTANT); endif;
<<<<<<< HEAD

       if (elevation < 1) then  fail(EXPERIMENTAL); endif;
=======
       if (statid ='   07760') then 
         ! pour elevation 0.4
         if (elevation<=0.6) and ((azimuth>=0) and (azimuth<=134) or (azimuth>=358)) then fail(CONSTANT); endif;
         ! pour elevation 0.8
         if (elevation>0.6) and (elevation<=1.1) and (azimuth>=14) and (azimuth<=113) then fail(CONSTANT); endif;
         ! pour elevation 1.4
         if (elevation>1.1) and (elevation<=1.6) and (azimuth>=18) and (azimuth<=105) then fail(CONSTANT); endif;
       endif; ! fin Ajaccio
>>>>>>> mf-CY46T1_bf.02
    endif;

 ! remove bad stations for doppler wind

   ! Arcis
!   if ( statid = '   07168' ) and ( VARIAB = rad_wind ) then; fail(CONSTANT); endif;
    if (VARIAB = rad_wind ) then
      if (statid ='   07745') and (elevation < 1.2) then fail(CONSTANT); endif; ! Opoul 
!      if (statid ='   07108') then fail(CONSTANT); endif; ! Plabennec
      if (statid ='   07671') and (elevation < 1.2) then fail(CONSTANT); endif; ! Collobriere
      if (statid ='   07774') and (elevation < 1.2) then fail(CONSTANT); endif; ! Aleria
      if (statid ='   07645') and (elevation < 1.2) then fail(CONSTANT); endif; ! Nimes
      if (statid ='   07510') and (elevation < 1.2) then fail(CONSTANT); endif; ! Bordeaux
!      if (statid ='   07436') then fail(CONSTANT); endif; ! Grezes
      if (statid ='   07606') and (elevation < 1.2) then  fail(CONSTANT); endif; ! Momuy
!      if (statid ='   07471') then fail(CONSTANT); endif;
!      if (statid ='   07572') then  fail(CONSTANT); endif;
<<<<<<< HEAD

      if (statid ='   02606') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   02666') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   02588') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   02570') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   02600') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   02451') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   02430') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   02334') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   02200') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   02262') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   02032') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   02092') and (elevation < 1) then  fail(EXPERIMENTAL); endif;

      if (statid ='   01018') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   01042') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   01079') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   01104') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   01136') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   01206') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   01247') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   01405') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   01438') and (elevation < 1) then  fail(EXPERIMENTAL); endif;
      if (statid ='   01498') and (elevation < 1) then  fail(EXPERIMENTAL); endif;

      ! All winds are in passive mode!
      fail(EXPERIMENTAL);
     endif;
=======
       if (statid ='   07760') then 
         ! pour elevation 0.4
         if (elevation<=0.6) and ((azimuth>=0) and (azimuth<=134) or (azimuth>=358)) then fail(CONSTANT); endif;
         ! pour elevation 0.8
         if (elevation>0.6) and (elevation<=1.1) and (azimuth>=14) and (azimuth<=113) then fail(CONSTANT); endif;
         ! pour elevation 1.4
         if (elevation>1.1) and (elevation<=1.6) and (azimuth>=18) and (azimuth<=105) then fail(CONSTANT); endif;
       endif; ! fin Ajaccio
    endif;
>>>>>>> mf-CY46T1_bf.02

!  if ( NANDAT = 20071207 and NANTIM = 210000  )  then
!   if ( VARIAB = rad_wind ) then
!     if ( statid = '   07005') then  fail(CONSTANT); endif;
!     if ( statid = '   07027') and ( elevation < 0.5 ) then
!         ! print statid, elevation;
!             fail(CONSTANT);
!          endif;
!   endif;
!  endif;

endif;  ! RADAR

!-------------------- BAYRAD DATA SELECTION ------------------------
! diseable data exp
if (OBSTYP = satem) then
  if ( VARIAB > 500   ) then fail(CONSTANT); endif; 
endif;  ! BAYRAD

! saphir
if (OBSTYP = satem) and (SENSOR = saphir) and ((VARIAB = 2) or (VARIAB = 7) or (VARIAB = 29)) then
  ! only on sea
  if (RLSMASK >= 0.01) then ! land
    fail(CONSTANT);
  endif;
  if ( abs(LAT) > 30. ) then ! tropics only
    fail(CONSTANT);
  endif;
endif;


! mhs
if (OBSTYP = satem) and (SENSOR = mhs) and ((VARIAB = 2) or (VARIAB = 7) or (VARIAB = 29)) then
  ! only on sea
  if (RLSMASK >= 0.01) then ! land
    fail(CONSTANT);
  endif;
  if ( abs(LAT) > 30. ) then ! tropics only
    fail(CONSTANT);
  endif;
endif;

!===========================================================================




