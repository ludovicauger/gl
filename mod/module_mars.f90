MODULE mars

 IMPLICIT NONE

 SAVE

 INTEGER, PARAMETER :: maxclass  = 121
 INTEGER, PARAMETER :: minstream = 1000
 INTEGER, PARAMETER :: maxstream = 2300
 CHARACTER(LEN=10)  :: class(maxclass) = ''
 CHARACTER(LEN=10)  :: stream(minstream:maxstream) = ''
 INTEGER            :: wmoclass(maxclass) = 98

 LOGICAL            :: do_ini_mars  = .TRUE.
 LOGICAL            :: do_set_class  = .TRUE.
 LOGICAL            :: do_set_stream = .TRUE.

 CONTAINS

 !------------------------------
 !------------------------------
 !------------------------------
 SUBROUTINE ini_mars

  IMPLICIT NONE

  CALL set_class
  CALL set_stream

  do_ini_mars = .FALSE.

  RETURN 

 END SUBROUTINE ini_mars
 !------------------------------
 !------------------------------
 !------------------------------
 SUBROUTINE set_class

 IMPLICIT NONE

 INTEGER :: i

  class(1) = 'FG' 
  class(2) = 'AN' 
  class(3) = 'IA' 
  class(4) = 'OI' 
  class(5) = '3V' 
  class(6) = '4V' 
  class(7) = '3G' 
  class(8) = '4G' 
  class(9) = 'FC' 
  class(10) = 'CF' 
  class(11) = 'PF' 
  class(12) = 'EF' 
  class(13) = 'EA' 
  class(14) = 'CM' 
  class(15) = 'CS' 
  class(16) = 'FP' 
  class(17) = 'EM' 
  class(18) = 'ES' 
  class(19) = 'FA' 
  class(20) = 'CL' 
  class(21) = 'SI' 
  class(22) = 'S3' 
  class(23) = 'ED' 
  class(24) = 'TU' 
  class(25) = 'FF' 
  class(26) = 'OF' 
  class(27) = 'EFI' 
  class(28) = 'EFIC' 
  class(29) = 'PB' 
  class(30) = 'EP' 
  class(31) = 'BF' 
  class(32) = '32' 
  class(33) = '4I' 
  class(34) = 'GO' 
  class(35) = 'ME' 
  class(36) = 'PD' 
  class(37) = 'CI' 
  class(38) = '38' 
  class(39) = '39' 
  class(40) = 'IM' 
  class(41) = '41' 
  class(42) = 'SIM' 
  class(43) = 'WEM' 
  class(44) = 'WES' 
  class(45) = '45' 
  class(46) = '46' 
  class(47) = '47' 
  class(48) = '48' 
  class(49) = '49' 
  class(50) = 'SG' 
  class(51) = '51' 
  class(52) = 'SF' 
  class(53) = '53' 
  class(54) = '54' 
  class(55) = '55' 
  class(56) = '56' 
  class(57) = '57' 
  class(58) = '58' 
  class(59) = '59' 
  class(60) = 'PA' 
  class(61) = 'ICP' 
  class(62) = 'SV' 
  class(63) = 'AS' 
  class(64) = 'SVAR' 
  class(65) = 'CV' 
  class(66) = '66' 
  class(67) = '67' 
  class(68) = '68' 
  class(69) = '69' 
  class(70) = 'OR' 
  class(71) = 'FX' 
  class(72) = '72' 
  class(73) = '73' 
  class(74) = '74' 
  class(75) = '75' 
  class(76) = '76' 
  class(77) = '77' 
  class(78) = '78' 
  class(79) = '79' 
  class(80) = 'FCMEAN' 
  class(81) = 'FCMAX' 
  class(82) = 'FCMIN' 
  class(83) = 'FCSTDEV' 
  class(84) = 'EMTM' 
  class(85) = 'ESTDTM' 
  class(86) = '86' 
  class(87) = '87' 
  class(88) = '88' 
  class(89) = '89' 
  class(90) = '90' 
  class(91) = '91' 
  class(92) = '92' 
  class(93) = '93' 
  class(94) = '94' 
  class(95) = '95' 
  class(96) = '96' 
  class(97) = '97' 
  class(98) = '98' 
  class(99) = '99' 
  class(100) = 'AT' 
  class(101) = 'BE' 
  class(102) = 'HR' 
  class(103) = 'DK' 
  class(104) = 'FI' 
  class(105) = 'FR' 
  class(106) = 'DE' 
  class(107) = 'GR' 
  class(108) = 'HU' 
  class(109) = 'IS' 
  class(110) = 'IE' 
  class(111) = 'IT' 
  class(112) = 'NL' 
  class(113) = 'NO' 
  class(114) = 'PT' 
  class(115) = 'SI' 
  class(116) = 'ES' 
  class(117) = 'SE' 
  class(118) = 'CH' 
  class(119) = 'TR' 
  class(120) = 'UK' 
  class(121) = 'MS' 

  DO i = 1,maxclass
     class(i) = TRIM(class(i))
  ENDDO

  wmoclass(103) = 94 ! DMI
  wmoclass(104) = 86 ! FMI
  wmoclass(109) = 213 ! Reykjavik
  wmoclass(113) = 88 ! Met.no
  wmoclass(117) = 82 ! SMHI

  RETURN

  do_set_class = .FALSE.

 END SUBROUTINE set_class
 !------------------------------
 !------------------------------
 !------------------------------
 SUBROUTINE set_stream

  IMPLICIT NONE

  INTEGER :: i

  stream(1024) = 'DAHC'
  stream(1025) = 'DA'
  stream(1026) = 'SCDA'
  stream(1027) = 'SCWV'
  stream(1028) = 'DCDA'
  stream(1029) = 'DCWV'
  stream(1034) = 'EFOV'
  stream(1035) = 'EF'
  stream(1036) = 'SF'
  stream(1037) = 'MAED'
  stream(1038) = 'AMAP'
  stream(1039) = 'EFHC'
  stream(1041) = 'TG'
  stream(1042) = 'CH'
  stream(1043) = 'MO'
  stream(1044) = 'SD'
  stream(1045) = 'WV'
  stream(1046) = 'OCEA'
  stream(1047) = 'FG'
  stream(1050) = 'EGRR'
  stream(1051) = 'KWBC'
  stream(1052) = 'EDZW'
  stream(1053) = 'LFPW'
  stream(1054) = 'RJTD'
  stream(1055) = 'CWAO'
  stream(1056) = 'AMMC'
  stream(1070) = 'MV'
  stream(1071) = 'MODA'
  stream(1072) = 'MOBR'
  stream(1073) = 'MVBR'
  stream(1074) = 'MSDA'
  stream(1075) = 'MDFA'
  stream(1076) = 'DACL'
  stream(1080) = 'WAMO'
  stream(1081) = 'WAEF'
  stream(1082) = 'WASF'
  stream(1083) = 'MAWV'
  stream(1084) = 'EWHC'
  stream(1085) = 'WVHC'
  stream(1086) = 'WEOV'
  stream(1087) = 'WAVM'
  stream(1089) = 'DACW'
  stream(1090) = 'SEAS'
  stream(1091) = 'SFMM'
  stream(1092) = 'SWMM'
  stream(1093) = 'MOFC'
  stream(1094) = 'MOFM'
  stream(1095) = 'WAMF'
  stream(1096) = 'WMFM'
  stream(1097) = 'SMMA'
  stream(1110) = 'SEAP'
  stream(1200) = 'MNFC'
  stream(1201) = 'MNFH'
  stream(1202) = 'MNFA'
  stream(1203) = 'MNFW'
  stream(1204) = 'MFHW'
  stream(1205) = 'MFAW'
  stream(1206) = 'MNFM'
  stream(1207) = 'MFHM'
  stream(1208) = 'MFAM'
  stream(1209) = 'MFWM'
  stream(1210) = 'MHWM'
  stream(1211) = 'MAWM'
  stream(1220) = 'MMSF'
  stream(1221) = 'MSMM'
  stream(1222) = 'WAMS'
  stream(1223) = 'MSWM'
  stream(1224) = 'MMSA'
  stream(1230) = 'MMAF'
  stream(1231) = 'MMAM'
  stream(1232) = 'MMAW'
  stream(1233) = 'MMWM'
  stream(2231) = 'CNRM'
  stream(2232) = 'MPIC'
  stream(2233) = 'UKMO'

  DO i = minstream,maxstream
     stream(i) = TRIM(stream(i))
  ENDDO

  do_set_stream = .FALSE.

 END SUBROUTINE set_stream
 !------------------------------
 !------------------------------
 !------------------------------
 SUBROUTINE check_class(cc,ii)

  IMPLICIT NONE

  CHARACTER(LEN=*)  :: cc
  INTEGER           :: ii
  CHARACTER(LEN=10) :: ct

  INTEGER :: i
  
  IF ( ii == -1 ) THEN
     DO i = 1,maxclass
        ct = TRIM(class(i))
        IF ( TRIM(cc) == TRIM(ct) ) THEN
           ii = i
           EXIT
        ENDIF
     ENDDO
  ELSE
     cc = TRIM(class(ii))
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
  
  IF ( ii == -1 ) THEN
     DO i = minstream,maxstream
        IF ( TRIM(cc) == TRIM(stream(i)) ) THEN
           ii = i
           EXIT
        ENDIF
     ENDDO
  ELSE
     cc = TRIM(stream(ii))
  ENDIF

  RETURN

 END SUBROUTINE check_stream
 !------------------------------
 !------------------------------
 !------------------------------
 SUBROUTINE check_wmo(ii,jj)

  IMPLICIT NONE

  INTEGER          :: ii,jj

  INTEGER :: i
  
  DO i = 1,maxclass
     IF ( wmoclass(i) == ii  ) THEN
        jj = i
        EXIT
     ENDIF
  ENDDO

  RETURN

 END SUBROUTINE check_wmo
 !------------------------------
 !------------------------------
 !------------------------------

END MODULE mars
