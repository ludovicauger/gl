! Module used to define some meta data
! the file needs to be updated when new data/paramter are introduced
! If the file is not updated, obstat will use the integer number

! The definitions here are mainly used during the creation of netcdf files

MODULE obstat_def

implicit none

  character(LEN=60), allocatable    :: param_title(:)
  character(LEN=20), allocatable    :: param_name(:)


contains

SUBROUTINE def_sensors(mode,satellite, sensor, csatellite, csensor)
 character (len=40), intent(out) :: csatellite, csensor
 character (len=20), intent(in) :: mode
 integer, intent(in)  :: satellite, sensor
 CHARACTER(LEN=20)    :: &
 csat_num(1000)
 CHARACTER(LEN=20)    :: &
 csens_num(0:3000)


    csat_num=""
! List of satellites
    csat_num(1)="ERS-1"
    csat_num(2)="ERS-2"
    csat_num(3)="METOP-B"
    csat_num(4)="METOP-A"
    csat_num(41)="CHAMP"
    csat_num(42)="TERRA-SAR-X"
    csat_num(43)="TANDEM-X"
    csat_num(47)="CRYOSAT 2"
    csat_num(46)="SMOS"
    csat_num(50)="METEOSAT-3"
    csat_num(51)="METEOSAT-4"
    csat_num(52)="METEOSAT-5"
    csat_num(53)="METEOSAT-6"
    csat_num(54)="METEOSAT-7"
    csat_num(55)="METEOSAT-8"
    csat_num(56)="METEOSAT-9"
    csat_num(57)="METEOSAT-10"
    csat_num(58)="METEOSAT-1"
    csat_num(59)="METEOSAT-2"
    csat_num(60)="ENVISAT"
    csat_num(70)="METEOSAT-11"
    csat_num(101)="GMS"
    csat_num(120)="TOMS"
    csat_num(122)="GCOM-W1"
    csat_num(140)="GOSAT"
    csat_num(150)="GMS-3"
    csat_num(151)="GMS-4"
    csat_num(152)="GMS-5"
    csat_num(153)="GMS-1"
    csat_num(171)="MTSAT-1R"
    csat_num(172)="MTSAT-2"
    csat_num(173)="HIMAWARI-8"
    csat_num(200)="NOAA-8"
    csat_num(201)="NOAA-9"
    csat_num(202)="NOAA-10"
    csat_num(203)="NOAA-11"
    csat_num(204)="NOAA-12"
    csat_num(205)="NOAA-14"
    csat_num(206)="NOAA-15"
    csat_num(207)="NOAA-16"
    csat_num(208)="NOAA-17"
    csat_num(209)="NOAA-18"
    csat_num(222)="AQUA"
    csat_num(223)="NOAA-19"
    csat_num(224)="NPP"
    csat_num(240)="DMSP-7"
    csat_num(241)="DMSP-8"
    csat_num(242)="DMSP-9"
    csat_num(243)="DMSP-10"
    csat_num(244)="DMSP-11"
    csat_num(246)="DMSP-13"
    csat_num(247)="DMSP-14"
    csat_num(248)="DMSP-15"
    csat_num(249)="DMSP-16"
    csat_num(250)="GOES-6"
    csat_num(252)="GOES-8"
    csat_num(253)="GOES-9"
    csat_num(254)="GOES-10"
    csat_num(255)="GEOS-11"
    csat_num(256)="GEOS-12"
    csat_num(257)="GEOS-13"
    csat_num(258)="GEOS-14"
    csat_num(259)="GEOS-15"
    csat_num(260)="JASON-1"
    csat_num(261)="JASON-2"
    csat_num(281)="QUIKSCAT"
    csat_num(282)="TRMM"
    csat_num(283)="CORIOLIS"
    csat_num(285)="DMSP17"
    csat_num(286)="DMSP18"
    csat_num(288)="GPM"
    csat_num(410)="KALPANA-1"
    csat_num(421)="OCEANSAT-2"
    csat_num(440)="MEGATROPIQUE"
    csat_num(441)="SARAL"
    csat_num(471)="INSAT-D"
    csat_num(500)="FY-1C"
    csat_num(501)="FY-1D"
    csat_num(502)="502"
    csat_num(510)="FY-2"
    csat_num(512)="FY-2B"
    csat_num(513)="FY-2C"
    csat_num(514)="FY-2E"
    csat_num(515)="FY-2D"
    csat_num(517)="FY-2G"
    csat_num(520)="FY-3A"
    csat_num(521)="FY-3B"
    csat_num(522)="FY-3C"
    csat_num(767)="NIMBUS 7"
    csat_num(722)="GRACE-A"
    csat_num(723)="GRACE-B"
    csat_num(706)="NOAA-6"
    csat_num(707)="NOAA-7"
    csat_num(708)="TIROS-N"
    csat_num(740)="COSMIC-1"
    csat_num(741)="COSMIC-2"
    csat_num(742)="COSMIC-3"
    csat_num(743)="COSMIC-4"
    csat_num(744)="COSMIC-5"
    csat_num(745)="COSMIC-6"
    csat_num(783)="TERRA"
    csat_num(784)="AQUA"
    csat_num(785)="AURA"
    csat_num(786)="C-NOFS"
    csat_num(801)="ISS"
    csat_num(810)="COMS"
    csat_num(820)="SAC-C"
    csat_num(852)="METOPA/B DUAL WINDS"

    if (csat_num(satellite)=="") then
      write(csatellite, '(I3)') satellite
    else
      csatellite=csat_num(satellite)
    endif

    csens_num=""
! List of instruments
    csens_num(0)="HIRS"
    csens_num(1)="MSU"
    csens_num(2)="SSU"
    csens_num(3)="AMSUA"
    csens_num(4)="AMSUB"
    csens_num(6)="SSM/I"
    csens_num(7)="VTPR1"
    csens_num(8)="VTPR2"
    csens_num(9)="TMI"
    csens_num(10)="SSMI/S"
    csens_num(11)="AIRS"
    csens_num(15)="MHS"
    csens_num(16)="IASI"
    csens_num(17)="AMSRE"
    csens_num(18)="SMOS"
    csens_num(19)="ATMS"
    csens_num(20)="MVIRI"
    csens_num(21)="SEVIRI"
    csens_num(22)="GOES"
    csens_num(24)="MTSAT-1R"
    csens_num(27)="CrIS"
    csens_num(30)="WINDSAT"
    csens_num(33)="SSMT2"
    csens_num(40)="MWTS"
    csens_num(41)="MWHS"
    csens_num(42)="IRAS"
    csens_num(43)="MWRI"
    csens_num(45)="MI"
    csens_num(56)="AHI"
    csens_num(63)="AMSR2"
    csens_num(69)="IRIS"
    csens_num(72)="MWTS2"
    csens_num(71)="GMI"
    csens_num(73)="MWHS2"
    csens_num(90)="MOPITT"
    csens_num(102)="GPSRO"
    csens_num(103)="GPSRO"
    csens_num(170)="GOME"
    csens_num(172)="GOMOS"
    csens_num(174)="MERIS"
    csens_num(175)="SCIAMACHY"
    csens_num(202)="GRAS"
    csens_num(207)="SEVIRI_O3"
    csens_num(220)="GOME-2"
    csens_num(221)="IASI"
    csens_num(314)="RapidScat"
    csens_num(387)="MLS"
    csens_num(389)="MODIS"
    csens_num(394)="OMI"
    csens_num(431)="TOMS"
    csens_num(516)="TANSO"
    csens_num(624)="SBUV-2"
    csens_num(616)="VIIRS"
    csens_num(686)="HSCAT"
    csens_num(947)="OMPS"
    csens_num(2000)="AMV_WV_CLOUDY"
    csens_num(2001)="AMV_IR"
    csens_num(2002)="AMV_VIS"
    csens_num(2003)="AMV_WVMIX"
    csens_num(2005)="AMV_WV_Clear"
    csens_num(2100)="AMV_WV_6.2_cloudy"
    csens_num(2101)="AMV_IR_ch1"
    csens_num(2102)="AMV_VIS_ch1"
    csens_num(2105)="AMV_WV_6.2_clear"
    csens_num(2200)="AMV_WV_7.3_cloudy"
    csens_num(2201)="AMV_IR_ch2"
    csens_num(2202)="AMV_VIS-2"
    csens_num(2205)="AMV_WV_7.3_clear"
    csens_num(2300)="AMV_WV_cloudy_ch3"
    csens_num(2301)="AMV_IR-10"
    csens_num(2305)="AMV_WV_clear_Ch3"
    csens_num(2350)="QUIKSCAT"
    csens_num(2150)="SCAT"
    csens_num(2190)="ASCAT"

    !special case
    if (index(mode,'speed') .ge. 1 .and. satellite .le. 2) csens_num(satellite)="SCAT"
    if (index(mode,'Slm') .ge. 1 .and. (satellite .eq. 3 .or. satellite .eq. 4)) csens_num(satellite)="ASCAT"
    if (index(mode,'speed') .ge. 1 .and. (satellite .eq. 3 .or. satellite .eq. 4)) csens_num(satellite)="ASCAT"
    if (index(mode,'Slm') .ge. 1 .and. satellite .le. 3) csens_num(2002)="ASCAT"
    if (index(mode,'speed') .ge. 1 .and. satellite .le. 2) csens_num(2002)="SCAT"
    if (index(mode,'Slm') .ge. 1 .and. (satellite .eq. 3 .or. satellite .eq. 4)) csens_num(2002)="ASCAT"
    if (index(mode,'Slm') .ge. 1 .and. satellite .le. 3) csens_num(2002)="ASCAT"

    !AMV computation methods
    if (index(mode,'windspeed')  .ge. 1) then
      csens_num(0)="AMV_WV_CLOUDY"
      csens_num(1)="AMV_IR"
      csens_num(2)="AMV_VIS"
      csens_num(3)="AMV_WVMIX"
      csens_num(5)="AMV_WV_Clear"
      csens_num(100)="AMV_WVCloudy_ch1"
      csens_num(101)="AMV_IR_ch1"
      csens_num(102)="AMV_VIS_ch1"
      csens_num(103)="AMV_WVMIX_ch1"
      csens_num(105)="AMV_WVClear_ch1"
      csens_num(200)="AMV_WVcloudy_ch2"
      csens_num(201)="AMV_IR_ch2"
      csens_num(202)="AMV_VIS_ch2"
      csens_num(205)="AMV_WVClear_ch2"
      csens_num(300)="AMV_WVcloudy_ch3"
      csens_num(301)="AMV_IR_ch3"
      csens_num(305)="AMV_WVClear_ch3"
    endif

    if (csens_num(sensor)=="") then
      write(csensor, '(I3)') sensor
    else
      csensor=csens_num(sensor)
    endif
END SUBROUTINE

SUBROUTINE params_def(param, gribparam,param_name,param_title)
 use obsdata
 integer, intent(in) :: param
 integer, intent(out)  :: gribparam
 character(len=20) :: params_name(1000), param_name
 character(len=60) :: params_title(1000), param_title
 integer :: gribparams(1000)

    gribparams=255
    gribparams(6)=300
    gribparams(8)=2
    gribparams(9)=4
    gribparams(10)=6
    gribparams(11)=8
    gribparams(12)=10
    gribparams(13)=12
    gribparams(14)=14
    gribparams(15)=16
    gribparams(18)=18
    gribparams(21)=20
    gribparams(28)=22
    gribparams(29)=24
    gribparams(32)=26
    gribparams(33)=180
    gribparams(35)=28
    gribparams(40)=68
    gribparams(51)=34
    gribparams(52)=30
    gribparams(56)=32
    gribparams(57)=40
    gribparams(58)=42
    gribparams(59)=44
    gribparams(60)=46
    gribparams(61)=48
    gribparams(64)=50
    gribparams(65)=52
    gribparams(66)=54
    gribparams(73)=70
    gribparams(74)=72
    gribparams(76)=74
    gribparams(86)=60
    gribparams(87)=62
    gribparams(88)=64
    gribparams(89)=66
    gribparams(91)=100
    gribparams(92)=102
    gribparams(93)=104
    gribparams(94)=106
    gribparams(95)=90
    gribparams(96)=108
    gribparams(97)=110
    gribparams(98)=112
    gribparams(99)=114
    gribparams(110)=116
    gribparams(111)=118
    gribparams(112)=120
    gribparams(113)=122
    gribparams(114)=124
    gribparams(115)=126
    gribparams(116)=128
    gribparams(117)=130
    gribparams(118)=132
    gribparams(119)=134
    gribparams(120)=136
    gribparams(121)=138
    gribparams(122)=140
    gribparams(130)=140
    gribparams(131)=142
    gribparams(132)=144
    gribparams(133)=146
    gribparams(134)=148
    gribparams(135)=150
    gribparams(136)=152
    gribparams(137)=154
    gribparams(138)=156
    gribparams(139)=158
    gribparams(140)=160
    gribparams(141)=162
    gribparams(142)=164
    gribparams(401)=400
    gribparams(402)=402
    gribparams(501)=500
    gribparams(502)=502
    gribparams(503)=504
    gribparams(504)=506
    gribparams(505)=508
    gribparams(506)=510
    gribparams(507)=512
    gribparams(508)=514
    gribparams(509)=516
    gribparams(510)=518
    gribparams(511)=520
    gribparams(512)=522
    gribparams(513)=524
    gribparams(514)=526
    gribparams(515)=528
    gribparams(516)=530
    gribparams(517)=532
    gribparams(518)=534
    gribparams(519)=536


    gribparam=gribparams(param)

    params_name="NotDefined"
    params_name(6)="top_pressure"
    params_name(8)="obs"
    params_name(9)="fgdep"
    params_name(10)="andep"
    params_name(11)="obs_error"
    params_name(12)="bkg_error"
    params_name(13)="lr_andep1"
    params_name(14)="hr_fgdep2"
    params_name(15)="lr_andep2"
    params_name(18)="bcor"
    params_name(21)="vbcor"
    params_name(28)="fgdep_nbcor"
    params_name(29)="windspeed"
    params_name(31)="bennetts_diag"
    params_name(32)="norm_andep"
    params_name(33)="sqrt(hbh+r)"
    params_name(35)="norm_fgdep"
    params_name(40)="est_bkg_error"
    params_name(51)="anso"
    params_name(52)="fso"
    params_name(56)="norm_obs"
    params_name(57)="fcdep1"
    params_name(58)="fcdep2"
    params_name(59)="norm_fcdep1"
    params_name(60)="norm_fcdep2"
    params_name(61)="selfsens"
    params_name(73)="eda_fg_var"
    params_name(74)="eda_an_var"
    params_name(76)="eda_fgdepvar_m_obsvar"
    params_name(86)="false_alarm"
    params_name(87)="miss"
    params_name(88)="hit"
    params_name(89)="correct_null"
    params_name(91)="fcdep3"
    params_name(92)="fcdep4"
    params_name(93)="fcdep5"
    params_name(94)="fcdep6"
    params_name(95)="coastdist"
    params_name(96)="norm_fcdep3"
    params_name(97)="norm_fcdep4"
    params_name(98)="norm_fcdep5"
    params_name(99)="norm_fcdep5"
    params_name(110)="fcdep7"
    params_name(111)="fcdep8"
    params_name(112)="fcdep9"
    params_name(113)="fcdep10"
    params_name(114)="fcdep11"
    params_name(115)="fcdep12"
    params_name(116)="fcdep13"
    params_name(117)="fcdep14"
    params_name(118)="fcdep15"
    params_name(119)="fcdep16"
    params_name(120)="fcdep17"
    params_name(121)="fcdep18"
    params_name(122)="fcdep19"
    params_name(130)="norm_fcdep7"
    params_name(131)="norm_fcdep8"
    params_name(132)="norm_fcdep9"
    params_name(133)="norm_fcdep10"
    params_name(134)="norm_fcdep11"
    params_name(135)="norm_fcdep12"
    params_name(136)="norm_fcdep13"
    params_name(137)="norm_fcdep14"
    params_name(138)="norm_fcdep15"
    params_name(139)="norm_fcdep16"
    params_name(130)="norm_fcdep17"
    params_name(141)="norm_fcdep18"
    params_name(142)="norm_fcdep19"
    params_name(401)="modorog"
    params_name(402)="satalt"
    params_name(501)="anso_tod"       !analysis obs impact (following R, Todling)
    params_name(502)="fso_24h_tod"    !24h forecast obs impact (following R, Todling)
    params_name(503)="fso_36h_tod"    !36h forecast obs impact (following R, Todling)
    params_name(504)="fso_48h_tod"    !48h forecast obs impact (following R, Todling)
    params_name(505)="fso_60h_tod"    !60h forecast obs impact (following R, Todling)
    params_name(506)="fso_72h_tod"    !72h forecast obs impact (following R, Todling)
    params_name(507)="fso_84h_tod"    !84h forecast obs impact (following R, Todling)
    params_name(508)="fso_96h_tod"       !analysis obs impact (following R, Todling)
    params_name(509)="fso_108h_tod"    !24h forecast obs impact (following R, Todling)
    params_name(510)="fso_120h_tod"    !36h forecast obs impact (following R, Todling)
    params_name(511)="fso_132h_tod"    !48h forecast obs impact (following R, Todling)
    params_name(512)="fso_144h_tod"    !60h forecast obs impact (following R, Todling)
    params_name(513)="fso_156h_tod"    !72h forecast obs impact (following R, Todling)
    params_name(514)="fso_168h_tod"    !84h forecast obs impact (following R, Todling)
    params_name(515)="fso_180h_tod"    !36h forecast obs impact (following R, Todling)
    params_name(516)="fso_192h_tod"    !48h forecast obs impact (following R, Todling)
    params_name(517)="fso_204h_tod"    !60h forecast obs impact (following R, Todling)
    params_name(518)="fso_216h_tod"    !72h forecast obs impact (following R, Todling)
    params_name(519)="fso_228h_tod"    !84h forecast obs impact (following R, Todling)

    if (params_name(param)=="") then
      write(param_name, '(I3)') param
    else
      param_name=params_name(param)
    endif

    params_title="NotDefined"
    params_title(6)="top_pressure"
    params_title(8)="observed value"
    params_title(9)="First guess departure"
    params_title(10)="Analysis departure"
    params_title(11)="observation error"
    params_title(12)="background error"
    params_title(13)="Lo-res ana departure update 1"
    params_title(14)="high-res background departure update 1"
    params_title(15)="Lo-res ana departure update 2"
    params_title(18)="bias correction"
    params_title(21)="'Variational bias correction"
    params_title(28)="uncorrected first guess departure"
    params_title(29)="windspeed"
    params_title(32)="Bennett''s diagnostic"
    params_title(32)="normalised analysis departure"
    params_title(33)="SQRT(HBH+R)"
    params_title(35)="normalised first guess departure"
    params_title(40)="estimated background error"
    params_title(51)="analysis observation sensitivity"
    params_title(52)="forecast observation sensitivity"
    params_title(56)="normalised observed value"
    params_title(57)="forecast departure 24H"
    params_title(58)="forecast departure 36H"
    params_title(59)="normalised forecast departure 24H"
    params_title(60)="normalised forecast departure 36H"
    params_title(61)="Self sensitivity"
    params_title(73)="EDA first guess variance"
    params_title(74)="EDA analysis variance"
    params_title(76)="EDA first guess variance minus obs error variance"
    params_title(86)="false alarm"
    params_title(87)="miss"
    params_title(88)="hit"
    params_title(89)="correct nulls"
    params_title(91)="forecast departure 48H"
    params_title(92)="forecast departure 60H"
    params_title(93)="forecast departure 72H"
    params_title(94)="forecast departure 84H"
    params_title(95)="coast distance"
    params_title(96)="normalised forecast departure 48H"
    params_title(97)="normalised forecast departure 60H"
    params_title(98)="normalised forecast departure 72H"
    params_title(99)="normalised forecast departure 84H"
    params_title(110)="Forecast departure 96H"
    params_title(111)="Forecast departure 108H"
    params_title(112)="Forecast departure 120H"
    params_title(113)="Forecast departure 132H"
    params_title(114)="Forecast departure 144H"
    params_title(115)="Forecast departure 156H"
    params_title(116)="Forecast departure 168H"
    params_title(117)="Forecast departure 180H"
    params_title(118)="Forecast departure 192H"
    params_title(119)="Forecast departure 204H"
    params_title(120)="Forecast departure 216H"
    params_title(121)="Forecast departure 228H"
    params_title(122)="Forecast departure 240H"
    params_title(130)="normalised forecast departure 96H"
    params_title(131)="normalised forecast departure 108H"
    params_title(132)="normalised forecast departure 120H"
    params_title(133)="normalised forecast departure 132H"
    params_title(134)="normalised forecast departure 144H"
    params_title(135)="normalised forecast departure 156H"
    params_title(136)="normalised forecast departure 168H"
    params_title(137)="normalised forecast departure 180H"
    params_title(138)="normalised forecast departure 192H"
    params_title(139)="normalised forecast departure 204H"
    params_title(140)="normalised Forecast departure 216H"
    params_title(141)="normalised forecast departure 228H"
    params_title(142)="normalised forecast departure 240H"
    params_title(401)="Model orography"
    params_title(402)="Station altitude"
    params_title(501)="observation analysis impact (R.tod)="       !analysis obs impact (following R, Todling)
    params_title(502)="observation 24h forecast impact (R.tod)="   !24h forecast obs impact (following R, Todling)
    params_title(503)="observation 36h forecast impact (R.tod)="   !36h forecast obs impact (following R, Todling)
    params_title(504)="observation 48h forecast impact (R.tod)="   !48h forecast obs impact (following R, Todling)
    params_title(505)="observation 60h forecast impact (R.tod)="   !60h forecast obs impact (following R, Todling)
    params_title(506)="observation 72h forecast impact (R.tod)="   !72h forecast obs impact (following R, Todling)
    params_title(507)="observation 84h forecast impact (R.tod)="   !84h forecast obs impact (following R, Todling)
    params_title(508)="observation 96h forecast impact (R.tod)="       !analysis obs impact (following R, Todling)
    params_title(509)="observation 108h forecast impact (R.tod)="   !24h forecast obs impact (following R, Todling)
    params_title(510)="observation 120h forecast impact (R.tod)="   !36h forecast obs impact (following R, Todling)
    params_title(511)="observation 132h forecast impact (R.tod)="   !48h forecast obs impact (following R, Todling)
    params_title(512)="observation 144h forecast impact (R.tod)="   !60h forecast obs impact (following R, Todling)
    params_title(513)="observation 156h forecast impact (R.tod)="   !72h forecast obs impact (following R, Todling)
    params_title(514)="observation 168h forecast impact (R.tod)="   !84h forecast obs impact (following R, Todling)
    params_title(515)="observation 180h forecast impact (R.tod)="       !analysis obs impact (following R, Todling)
    params_title(516)="observation 192h forecast impact (R.tod)="   !24h forecast obs impact (following R, Todling)
    params_title(517)="observation 204h forecast impact (R.tod)="   !36h forecast obs impact (following R, Todling)
    params_title(518)="observation 216h forecast impact (R.tod)="   !48h forecast obs impact (following R, Todling)
    params_title(519)="observation 228h forecast impact (R.tod)="   !60h forecast obs impact (following R, Todling)

    if (any(param==newpar_item)) then       !Userb defined diagnostics
      params_title=trim(cobit(param))
      gribparam=statgribParams(param)
      write(param_name, '(I3)') param
    else
      if (params_title(param)=="") then
        write(param_title, '(I3)') param
      else
        param_title=params_title(param)
      endif
    endif

END SUBROUTINE
SUBROUTINE flags_def(iflag, cflag)
use globvar
integer, intent(in) :: iflag
integer             :: iuser_flag
integer             :: ij
character (len=40), intent(inout)  :: cflag
character (len=40)  :: cflags(200)
character (len=40)  :: cuser_flag, ckey
logical             :: luserflags

    cflags=""
    cflags(1)="Active"
    cflags(2)="All"
    cflags(3)="Non_Active"
    cflags(4)="Best_Active"
    cflags(5)="Used"
    cflags(6)="VarQC_Rej"
    cflags(7)="Blacklisted"
    cflags(8)="Failed"
    cflags(9)="Passed_FgCheck"
    cflags(10)="Non_Rejected"
    cflags(11)="VarBC_Passive"
    cflags(12)="Failed_FG_Non_Black"
    cflags(13)="Failed_FG_VarQC_Rej"
    cflags(20)="QI_LE_20"
    cflags(21)="QI_LE_66"
    cflags(22)="QI_GE_65"
    cflags(23)="QI_GE_80"
    cflags(24)="QI_GE_90"
    cflags(30)="Clear_LE_70%WV_80%IR"
    cflags(31)="Clear_GE_70%WV_80%IR"
    cflags(32)="Clear_100%"
    cflags(33)="Clear_GE_40%WV"
    cflags(34)="Clear_GE_70%WV"
    cflags(35)="Clear_100%WV"
    cflags(40)="Clear"
    cflags(41)="Used Clear"
    cflags(42)="Active clear"
    cflags(43)="All_Cloudy_Rainy"
    cflags(44)="Used_ObsCld_FGClr"
    cflags(45)="Used_ObsClr_FGCld"
    cflags(50)="Good_ozone"
    cflags(51)="Daytime"
    cflags(52)="Nighttime"

    if (iflag .ge. 200) then    !usee defined flags
      luserflags=.false.
      inquire(file="flags",exist=luserflags)
      
      write(cflag, '(I3)') iflag
      print *, luserflags
      if (luserflags) then
        open(unit=iunitflags,FILE="flags",form='formatted')
        ij=1
        do while (ij < 6)
          read(iunitflags,fmt=*,end=100) cuser_flag, iuser_flag, ckey
          if (iuser_flag==iflag) cflag=trim(cuser_flag)
          ij=ij+1
        enddo
100       continue
        close(iunitflags)
      endif
    else
      if (cflags(iflag)=="") then
        write(cflag, '(I3)') iflag
      else
        cflag=cflags(iflag)
      endif
    endif

END SUBROUTINE
SUBROUTINE surfs_def(isurf,csurface)
  integer, intent(in) :: isurf
  character (len=20)  :: csurface
  character (len=20)  :: csurfaces(4)

    csurfaces=""
    csurfaces(1)="Land"
    csurfaces(2)="Sea"
    csurfaces(3)="Sea-ice"
    csurfaces(4)="All_surfaces"

    if (csurfaces(isurf)=="") then
      write(csurface, '(I3)') isurf
    else
      csurface=csurfaces(isurf)
    endif
END SUBROUTINE
END 
