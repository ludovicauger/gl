MODULE meta_data

 IMPLICIT NONE

 SAVE

 INTEGER, PARAMETER :: maxtype   = 300
 INTEGER, PARAMETER :: maxclass  = 200
 INTEGER, PARAMETER :: minstream = 1000
 INTEGER, PARAMETER :: maxstream = 2300

 TYPE mars_list 
   CHARACTER(LEN=10 ) :: abb    = ''
   CHARACTER(LEN=50 ) :: name   = ''
 END TYPE mars_list

 TYPE ( mars_list) ::   type_list(maxtype)
 TYPE ( mars_list) ::  class_list(maxclass)
 TYPE ( mars_list) :: stream_list(minstream:maxstream)

 LOGICAL            :: do_ini_mars   = .TRUE.
 LOGICAL            :: do_set_class  = .TRUE.
 LOGICAL            :: do_set_stream = .TRUE.
 LOGICAL            :: do_set_type   = .TRUE.

 CONTAINS
 !--------------------------------------
 !--------------------------------------
 !--------------------------------------
 SUBROUTINE ini_mars

  IMPLICIT NONE

  CALL set_class
  CALL set_stream
  CALL set_type

  do_ini_mars = .FALSE.

  RETURN

 END SUBROUTINE ini_mars
 !--------------------------------------
 !--------------------------------------
 !--------------------------------------
 SUBROUTINE set_type

  IMPLICIT NONE

  type_list = mars_list('','')

  type_list(5) = mars_list('3v','3d variational analysis ') 
  type_list(7) = mars_list('3g','3d variational gradients ') 
  type_list(33) = mars_list('4i','4D analysis increments ') 
  type_list(6) = mars_list('4v','4d variational analysis ') 
  type_list(8) = mars_list('4g','4d variational gradients ') 
  type_list(63) = mars_list('as','Adjoint singular vector ') 
  type_list(2) = mars_list('an','Analysis ') 
  type_list(260) = mars_list('ab','Analysis Bias ') 
  type_list(259) = mars_list('af','Analysis Feedback ') 
  type_list(258) = mars_list('ai','Analysis Input ') 
  type_list(31) = mars_list('bf','Bias-corrected Forecast ') 
  type_list(65) = mars_list('cv','Calibration/Validation forecast') 
  type_list(22) = mars_list('s3','Climate 30 days simulation ') 
  type_list(21) = mars_list('si','Climate simulation ') 
  type_list(20) = mars_list('cl','Climatology ') 
  type_list(37) = mars_list('ci','Cluster information ') 
  type_list(14) = mars_list('cm','Cluster means ') 
  type_list(15) = mars_list('cs','Cluster std deviations ') 
  type_list(10) = mars_list('cf','Control forecast ') 
  type_list(23) = mars_list('ed','Empirical distribution ') 
  type_list(17) = mars_list('em','Ensemble mean ') 
  type_list(84) = mars_list('emtm','Ensemble mean of temporal mean ') 
  type_list(18) = mars_list('es','Ensemble standard deviation ') 
  type_list(85) = mars_list('estdtm','Ensemble standard deviation of temporal mean ') 
  type_list(13) = mars_list('ea','Errors in analysis ') 
  type_list(12) = mars_list('ef','Errors in first guess ') 
  type_list(30) = mars_list('ep','Event probability ') 
  type_list(27) = mars_list('efi','Extreme forecast index ') 
  type_list(28) = mars_list('efic','Extreme forecast index control ') 
  type_list(257) = mars_list('fb','Feedback ') 
  type_list(1) = mars_list('fg','First guess ') 
  type_list(71) = mars_list('fx','Flux forcing ') 
  type_list(25) = mars_list('ff','Flux forcing realtime ') 
  type_list(9) = mars_list('fc','Forecast ') 
  type_list(19) = mars_list('fa','Forecast accumulation ') 
  type_list(81) = mars_list('fcmax','Forecast maximum ') 
  type_list(80) = mars_list('fcmean','Forecast mean ') 
  type_list(82) = mars_list('fcmin','Forecast minimum ') 
  type_list(16) = mars_list('fp','Forecast probability ') 
  type_list(83) = mars_list('fcstdev','Forecast standard deviation ') 
  type_list(34) = mars_list('go','Gridded observations ') 
  type_list(40) = mars_list('im','Images ') 
  type_list(61) = mars_list('icp','Initial condition perturbation ') 
  type_list(3) = mars_list('ia','Initialised analysis ') 
  type_list(35) = mars_list('me','Model errors ') 
  type_list(256) = mars_list('ob','Observations ') 
  type_list(26) = mars_list('of','Ocean forward ') 
  type_list(70) = mars_list('or','Ocean reanalysis ') 
  type_list(4) = mars_list('oi','Oi analysis ') 
  type_list(60) = mars_list('pa','Perturbed analysis ') 
  type_list(11) = mars_list('pf','Perturbed forecast ') 
  type_list(29) = mars_list('pb','Probability boundaries ') 
  type_list(36) = mars_list('pd','Probability distribution ') 
  type_list(52) = mars_list('sf','Sensitivity forecast ') 
  type_list(50) = mars_list('sg','Sensitivity gradient ') 
  type_list(64) = mars_list('svar','Signal variance ') 
  type_list(42) = mars_list('sim','Simulated images ') 
  type_list(62) = mars_list('sv','Singular vector ') 
  type_list(261) = mars_list('tf','Trajectory Forecast ') 
  type_list(24) = mars_list('tu','Tubes ') 
  type_list(43) = mars_list('wem','Weighted ensemble mean ') 
  type_list(44) = mars_list('wes','Weighted ensemble standard deviation ') 

  do_set_type = .FALSE.

 END SUBROUTINE set_type
 !--------------------------------------
 !--------------------------------------
 !--------------------------------------
 SUBROUTINE set_class

  IMPLICIT NONE

  class_list = mars_list('','')

  class_list(100) = mars_list('at','Austria ') 
  class_list(101) = mars_list('be','Belgium ') 
  class_list(10) = mars_list('co','Cosmo Leps ') 
  class_list(102) = mars_list('hr','Croatia ') 
  class_list(6) = mars_list('dm','DEMETER ') 
  class_list(103) = mars_list('dk','Denmark ') 
  class_list(4) = mars_list('cs','ECSN ') 
  class_list(8) = mars_list('el','ELDAS ') 
  class_list(11) = mars_list('en','ENSEMBLES ') 
  class_list(14) = mars_list('ei','ERA Interim ') 
  class_list(104) = mars_list('fi','Finland ') 
  class_list(105) = mars_list('fr','France ') 
  class_list(106) = mars_list('de','Germany ') 
  class_list(107) = mars_list('gr','Greece ') 
  class_list(108) = mars_list('hu','Hungary ') 
  class_list(109) = mars_list('is','Iceland ') 
  class_list(110) = mars_list('ie','Ireland ') 
  class_list(111) = mars_list('it','Italy ') 
  class_list(121) = mars_list('ms','Member States projects ') 
  class_list(13) = mars_list('me','MERSEA ') 
  class_list(199) = mars_list('ma','Metaps ') 
  class_list(112) = mars_list('nl','Netherlands ') 
  class_list(113) = mars_list('no','Norway ') 
  class_list(1) = mars_list('od','Operational archive ') 
  class_list(114) = mars_list('pt','Portugal ') 
  class_list(7) = mars_list('pv','PROVOST ') 
  class_list(3) = mars_list('er','REANALYSE ') 
  class_list(5) = mars_list('e4','REANALYSE40 ') 
  class_list(2) = mars_list('rd','Research department ') 
  class_list(15) = mars_list('SREPS','Short-Range Ensemble Prediction System ') 
  class_list(115) = mars_list('si','Slovenia ') 
  class_list(116) = mars_list('es','Spain ') 
  class_list(117) = mars_list('se','Sweden ') 
  class_list(118) = mars_list('ch','Switzerland ') 
  class_list(99) = mars_list('te','Test ') 
  class_list(12) = mars_list('ti','TIGGE ') 
  class_list(9) = mars_list('to','TOST ') 
  class_list(119) = mars_list('tr','Turkey ') 
  class_list(120) = mars_list('uk','United Kingdom ') 

  do_set_class = .FALSE.

 END SUBROUTINE set_class
 !--------------------------------------
 !--------------------------------------
 !--------------------------------------
 SUBROUTINE set_stream

  IMPLICIT NONE

  stream_list = mars_list('','')

  stream_list(1038) = mars_list('amap','Analysis for multianalysis project ') 
  stream_list(1202) = mars_list('mnfa','Anomalies ') 
  stream_list(1208) = mars_list('mfam','Anomaly means ') 
  stream_list(1025) = mars_list('oper','Atmospheric model ') 
  stream_list(1028) = mars_list('dcda','Atmospheric model (delayed cutoff) ') 
  stream_list(1026) = mars_list('scda','Atmospheric model (short cutoff) ') 
  stream_list(1050) = mars_list('egrr','Bracknell ') 
  stream_list(1042) = mars_list('cher','Chernobyl ') 
  stream_list(1024) = mars_list('dahc','Daily archive hindcast ') 
  stream_list(1076) = mars_list('dacl','Daily Climatology ') 
  stream_list(1089) = mars_list('dacw','Daily climatology wave ') 
  stream_list(1030) = mars_list('enda','Ensemble Data Assimilation ') 
  stream_list(1039) = mars_list('efhc','Ensemble forecast hindcasts ') 
  stream_list(1034) = mars_list('efov','Ensemble forecast overlap ') 
  stream_list(1035) = mars_list('enfo','Ensemble prediction system ') 
  stream_list(1088) = mars_list('ewda','Ensemble Wave Data Assimilation ') 
  stream_list(1047) = mars_list('fgge','FGGE ') 
  stream_list(1207) = mars_list('mfhm','Hindcast means ') 
  stream_list(1201) = mars_list('mnfh','Hindcasts ') 
  stream_list(2232) = mars_list('mpic','Max Plank Institute ') 
  stream_list(1056) = mars_list('ammc','Melbourne ') 
  stream_list(2231) = mars_list('cnrm','Meteo France climate centre ') 
  stream_list(1093) = mars_list('mofc','Monthly forecast ') 
  stream_list(1204) = mars_list('mfhw','Monthly forecast hindcasts wave ') 
  stream_list(1094) = mars_list('mofm','Monthly forecast means ') 
  stream_list(1043) = mars_list('mnth','Monthly means ') 
  stream_list(1075) = mars_list('mdfa','Monthly means of daily forecast accumulations ') 
  stream_list(1071) = mars_list('moda','Monthly means of Daily means ') 
  stream_list(1072) = mars_list('monr','Monthly means using G. Boer s step function ') 
  stream_list(1070) = mars_list('msdc','Monthly standard deviation and covariance ') 
  stream_list(1074) = mars_list('msda','Monthly standard deviation and covariance of Daily means ') 
  stream_list(1073) = mars_list('mnvr','Monthly variance and covariance data using G. Boer s step function ') 
  stream_list(1055) = mars_list('cwao','Montreal ') 
  stream_list(1037) = mars_list('maed','Multianalysis ensemble data ') 
  stream_list(1083) = mars_list('mawv','Multianalysis wave data ') 
  stream_list(1230) = mars_list('mmaf','Multi-model Multi-annual Forecast ') 
  stream_list(1231) = mars_list('mmam','Multi-model Multi-annual Forecast means ') 
  stream_list(1232) = mars_list('mmaw','Multi-model Multi-annual Forecast wave ') 
  stream_list(1233) = mars_list('mmwm','Multi-model Multi-annual Forecast wave means ') 
  stream_list(1220) = mars_list('mmsf','Multi-model seasonal forecast ') 
  stream_list(1221) = mars_list('msmm','Multi-model seasonal forecast atmospheric monthly means ') 
  stream_list(1224) = mars_list('mmsa','Multi-model seasonal forecast monthly anomalies ') 
  stream_list(1222) = mars_list('wams','Multi-model seasonal forecast wave ') 
  stream_list(1223) = mars_list('mswm','Multi-model Seasonal Forecast wave monthly means ') 
  stream_list(1046) = mars_list('ocea','Ocean ') 
  stream_list(1052) = mars_list('edzw','Offenbach ') 
  stream_list(1200) = mars_list('mnfc','Real-time ') 
  stream_list(1206) = mars_list('mnfm','Real-time means ') 
  stream_list(1090) = mars_list('seas','Seasonal forecast ') 
  stream_list(1091) = mars_list('sfmm','Seasonal forecast atmospheric monthly means ') 
  stream_list(1092) = mars_list('swmm','Seasonal forecast wave monthly means ') 
  stream_list(1097) = mars_list('smma','Seasonal monthly means anomalies ') 
  stream_list(1110) = mars_list('seap','Sensitive area prediction ') 
  stream_list(1036) = mars_list('sens','Sensitivity forecast ') 
  stream_list(1044) = mars_list('supd','Supplementary data ') 
  stream_list(1041) = mars_list('toga','TOGA ') 
  stream_list(1054) = mars_list('rjtd','Tokyo ') 
  stream_list(1053) = mars_list('lfpw','Toulouse') 
  stream_list(2233) = mars_list('ukmo','UKMO climate centre ') 
  stream_list(1051) = mars_list('kwbc','Washington ') 
  stream_list(1205) = mars_list('mfaw','Wave anomalies ') 
  stream_list(1211) = mars_list('mawm','Wave anomaly means ') 
  stream_list(1081) = mars_list('waef','Wave ensemble forecast ') 
  stream_list(1084) = mars_list('ewhc','Wave ensemble forecast hindcast ') 
  stream_list(1086) = mars_list('weov','Wave ensemble forecast overlap ') 
  stream_list(1085) = mars_list('wvhc','Wave hindcast ') 
  stream_list(1210) = mars_list('mhwm','Wave hindcast means ') 
  stream_list(1045) = mars_list('wave','Wave model ') 
  stream_list(1029) = mars_list('dcwv','Wave model (delayed cutoff) ') 
  stream_list(1027) = mars_list('scwv','Wave model (short cutoff) ') 
  stream_list(1087) = mars_list('wavm','Wave model (standalone) ') 
  stream_list(1095) = mars_list('wamf','Wave monthly forecast ') 
  stream_list(1096) = mars_list('wmfm','Wave monthly forecast means ') 
  stream_list(1080) = mars_list('wamo','Wave monthly means ') 
  stream_list(1203) = mars_list('mnfw','Wave real-time ') 
  stream_list(1209) = mars_list('mfwm','Wave real-time means ') 
  stream_list(1082) = mars_list('wasf','Wave seasonal forecast ') 
  stream_list(1032) = mars_list('efho','') 
  stream_list(1033) = mars_list('enfh','  ') 
  stream_list(1079) = mars_list('enwh','  ') 
  stream_list(1078) = mars_list('ewho','  ') 

  do_set_stream = .FALSE.

 END SUBROUTINE set_stream
 !--------------------------------------
 !--------------------------------------
 !--------------------------------------
 SUBROUTINE check_class(cc,ii)

  IMPLICIT NONE

  CHARACTER(LEN=*)  :: cc
  INTEGER           :: ii
  CHARACTER(LEN=10) :: ct

  INTEGER :: i
  
  IF ( ii < 1 .OR. ii > maxclass ) THEN
     DO i = 1,maxclass
        ct = TRIM(class_list(i)%abb)
        IF ( TRIM(cc) == TRIM(ct) ) THEN
           ii = i
           EXIT
        ENDIF
     ENDDO
  ELSE
     cc = TRIM(class_list(ii)%abb)
  ENDIF

  RETURN

 END SUBROUTINE check_class
 !------------------------------
 !------------------------------
 !------------------------------
 SUBROUTINE check_stream(cc,ii)

  IMPLICIT NONE

  CHARACTER(LEN=*) :: cc
  INTEGER          :: ii

  INTEGER :: i
  
  IF ( ii < minstream .OR. ii > maxstream ) THEN
     DO i = minstream,maxstream
        IF ( TRIM(cc) == TRIM(stream_list(i)%abb) ) THEN
           ii = i
           EXIT
        ENDIF
     ENDDO
  ELSE
     cc = TRIM(stream_list(ii)%abb)
  ENDIF

  RETURN

 END SUBROUTINE check_stream
 !--------------------------------------
 !--------------------------------------
 !--------------------------------------
 SUBROUTINE check_type(cc,ii)

  IMPLICIT NONE

  CHARACTER(LEN=*) :: cc
  INTEGER          :: ii

  INTEGER :: i
  
  
  IF ( ii < 1 .OR. ii > maxtype ) THEN
     DO i = 1,maxtype
        IF ( TRIM(cc) == TRIM(type_list(i)%abb) ) THEN
           ii = i
           EXIT
        ENDIF
     ENDDO
  ELSE
     cc = TRIM(type_list(ii)%abb)
  ENDIF

  RETURN

 END SUBROUTINE check_type
 !--------------------------------------
 !--------------------------------------
 !--------------------------------------
 SUBROUTINE u2l(s)

 IMPLICIT NONE

 INTEGER :: i,j
 
 CHARACTER(LEN=* ) :: s
 CHARACTER(LEN=26) :: lc='abcdefghijklmnopqrstuvwxyz'
 CHARACTER(LEN=26) :: uc='ABCDEFGHIJKLMNOPQRSTUVWXYZ'

 DO i=1,LEN(TRIM(s))
   DO j=1,26
       IF ( s(i:i) == uc(j:j) ) THEN
          s(i:i) = lc(j:j)
          exit
       ENDIF
    ENDDO
 ENDDO

 END SUBROUTINE u2l
 !--------------------------------------
 !--------------------------------------
 !--------------------------------------
END MODULE meta_data
