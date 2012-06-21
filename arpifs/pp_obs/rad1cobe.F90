SUBROUTINE RAD1COBE(KOBS,KSATGRP,&
 & KDATOB,PLASAT,KSENSOR,KFOV,P_ZBOA,P_ZZEN,&
 & PPSAT,PTSAT,PHUSAT,PTSSAT,PUSSAT,PVSSAT,PRED)   

! ROUTINE.
! --------
!    RAD1COBE

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
!     ESTIMATE BIAS AND SDEV FOR LEVEL-1C RADIANCE OBSERVATIONS AND LOAD
!     INTO ODB FOR LATER USE BY ANALYSIS

! INPUT.
! ------
!    KSERIES/KSATID/KSUBTYPE descriptors                                       
!    PLASAT     - observation lattitude     
!    KSENSOR    - observation sensor indicator                     
!    KFOV       - observation field of view                        
!    ZBOA       - bearing_azimuth                                 
!    ZZEN       - zenith angle                                    
!    PPSAT      - array of model pressure profile (pa)
!    PTSAT      - array of model temperature profile (K)
!    PHUSAT     - array of model humidity profile (Kg/Kg)
!    PTSSAT     - model surface skin temperature (K)
!    PUSSAT     - model 10 m wind speed (u) (m/s)
!    PVSSAT     - model 10 m wind speed (v) (m/s)

! OUTPUT.
! -------
!    NONE

! EXTERNALS.
! ----------
!    NONE

! AUTHOR.
! -------
! Tony McNally (may 98) 
! MODIFICATIONS
! Xu Li          00/05/23 : Add the load of VTPR into ROBODY
! g kelly        01/05/15 : Add bearing_azimuth and zenith angle to getbias
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIMO  , ONLY : NLSAT    ,NPNAV    ,NMXTCH   ,NPNSSV
USE YOMTVRAD , ONLY : SATGRP_TABLE,&
 & MSENSOR_HIRS, MSENSOR_MSU, MSENSOR_SSU,&
 & MSENSOR_AMSUA, MSENSOR_AMSUB, MSENSOR_SSMI,&
 & MSENSOR_AIRS,MSENSOR_MSG_HR,MSENSOR_CHANOFFL,MXSENSOR  
USE YOMCOSJO , ONLY : ROERR_RAD1C
USE YOMANCS  , ONLY : RMDI
USE YOMVNMB  , ONLY : NVNUMB
USE YOMDB

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KOBS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSATGRP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDATOB 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLASAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSENSOR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFOV 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZBOA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZZEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPSAT(NLSAT) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSAT(NLSAT) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHUSAT(NLSAT) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSSAT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSSAT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSSAT 
REAL(KIND=JPRB)                  :: PRED(8,1) ! UNDETERMINED INTENT
REAL(KIND=JPRB) :: Z_PAV(NLSAT,NPNAV,1), Z_PSSV(NPNSSV,1)
REAL(KIND=JPRB) :: Z_PBIAS(NMXTCH),Z_DUMMY1D(132)
REAL(KIND=JPRB) :: Z_PSDEV_AIRS(2378)
REAL(KIND=JPRB) :: Z_BIAS_MSG_HR(8)
INTEGER(KIND=JPIM) :: IAIRSX(2378)
INTEGER(KIND=JPIM) :: I_KCH(NMXTCH)

REAL(KIND=JPRB)    :: Z_PTPWC
INTEGER(KIND=JPIM) :: IC, IFAIL, IFOV, IL, ILSAT, ICHOFF,&
 & IMXCH, ICHAN, JBODY, I_KSCPOS, &
 & IISERIES,IISATID,IISUBTYPE,IMXCHGET  
INTEGER(KIND=JPIM) :: ISENSORCH(0:MXSENSOR)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.h"

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('RAD1COBE',0,ZHOOK_HANDLE)
ISENSORCH=0
!initialised ISENSORCH
ISENSORCH(0)=20
ISENSORCH(1)=4
ISENSORCH(2)=3
ISENSORCH(3)=15
ISENSORCH(4)=5
ISENSORCH(6)=7
ISENSORCH(7)=8
ISENSORCH(8)=8
ISENSORCH(11)=324
ISENSORCH(20)=2
ISENSORCH(21)=8
ISENSORCH(22)=4

!For AIRS? IMXCH=NMXTCH
IF(KSENSOR == MSENSOR_AIRS) THEN
  IMXCH=324
ELSE
  IMXCH=47
ENDIF
DO IC=1,IMXCH
  I_KCH(IC)=IC
ENDDO
ILSAT=NLSAT
Z_PAV  (:,:,:)=0.0_JPRB
Z_PSSV (:,:)  =0.0_JPRB
Z_PBIAS       =0.0_JPRB
PRED (:,:)  =0.0_JPRB

! Temporary (quick) assignment of AIRS BIAS
!sorry!
IF(KSENSOR == MSENSOR_AIRS) THEN
  IAIRSX(   1) =        1
  IAIRSX(   6) =        2
  IAIRSX(   7) =        3
  IAIRSX(  10) =        4
  IAIRSX(  11) =        5
  IAIRSX(  15) =        6
  IAIRSX(  16) =        7
  IAIRSX(  17) =        8
  IAIRSX(  20) =        9
  IAIRSX(  21) =       10
  IAIRSX(  22) =       11
  IAIRSX(  24) =       12
  IAIRSX(  27) =       13
  IAIRSX(  28) =       14
  IAIRSX(  30) =       15
  IAIRSX(  36) =       16
  IAIRSX(  39) =       17
  IAIRSX(  40) =       18
  IAIRSX(  42) =       19
  IAIRSX(  51) =       20
  IAIRSX(  52) =       21
  IAIRSX(  54) =       22
  IAIRSX(  55) =       23
  IAIRSX(  56) =       24
  IAIRSX(  59) =       25
  IAIRSX(  62) =       26
  IAIRSX(  63) =       27
  IAIRSX(  68) =       28
  IAIRSX(  69) =       29
  IAIRSX(  71) =       30
  IAIRSX(  72) =       31
  IAIRSX(  73) =       32
  IAIRSX(  74) =       33
  IAIRSX(  75) =       34
  IAIRSX(  76) =       35
  IAIRSX(  77) =       36
  IAIRSX(  78) =       37
  IAIRSX(  79) =       38
  IAIRSX(  80) =       39
  IAIRSX(  82) =       40
  IAIRSX(  83) =       41
  IAIRSX(  84) =       42
  IAIRSX(  86) =       43
  IAIRSX(  92) =       44
  IAIRSX(  93) =       45
  IAIRSX(  98) =       46
  IAIRSX(  99) =       47
  IAIRSX( 101) =       48
  IAIRSX( 104) =       49
  IAIRSX( 105) =       50
  IAIRSX( 108) =       51
  IAIRSX( 110) =       52
  IAIRSX( 111) =       53
  IAIRSX( 113) =       54
  IAIRSX( 116) =       55
  IAIRSX( 117) =       56
  IAIRSX( 123) =       57
  IAIRSX( 124) =       58
  IAIRSX( 128) =       59
  IAIRSX( 129) =       60
  IAIRSX( 138) =       61
  IAIRSX( 139) =       62
  IAIRSX( 144) =       63
  IAIRSX( 145) =       64
  IAIRSX( 150) =       65
  IAIRSX( 151) =       66
  IAIRSX( 156) =       67
  IAIRSX( 157) =       68
  IAIRSX( 159) =       69
  IAIRSX( 162) =       70
  IAIRSX( 165) =       71
  IAIRSX( 168) =       72
  IAIRSX( 169) =       73
  IAIRSX( 170) =       74
  IAIRSX( 172) =       75
  IAIRSX( 173) =       76
  IAIRSX( 174) =       77
  IAIRSX( 175) =       78
  IAIRSX( 177) =       79
  IAIRSX( 179) =       80
  IAIRSX( 180) =       81
  IAIRSX( 182) =       82
  IAIRSX( 185) =       83
  IAIRSX( 186) =       84
  IAIRSX( 190) =       85
  IAIRSX( 192) =       86
  IAIRSX( 193) =       87
  IAIRSX( 198) =       88
  IAIRSX( 201) =       89
  IAIRSX( 204) =       90
  IAIRSX( 207) =       91
  IAIRSX( 210) =       92
  IAIRSX( 213) =       93
  IAIRSX( 215) =       94
  IAIRSX( 216) =       95
  IAIRSX( 218) =       96
  IAIRSX( 221) =       97
  IAIRSX( 224) =       98
  IAIRSX( 226) =       99
  IAIRSX( 227) =      100
  IAIRSX( 232) =      101
  IAIRSX( 239) =      102
  IAIRSX( 248) =      103
  IAIRSX( 250) =      104
  IAIRSX( 251) =      105
  IAIRSX( 252) =      106
  IAIRSX( 253) =      107
  IAIRSX( 256) =      108
  IAIRSX( 257) =      109
  IAIRSX( 261) =      110
  IAIRSX( 262) =      111
  IAIRSX( 267) =      112
  IAIRSX( 272) =      113
  IAIRSX( 295) =      114
  IAIRSX( 299) =      115
  IAIRSX( 300) =      116
  IAIRSX( 305) =      117
  IAIRSX( 308) =      118
  IAIRSX( 309) =      119
  IAIRSX( 310) =      120
  IAIRSX( 318) =      121
  IAIRSX( 321) =      122
  IAIRSX( 325) =      123
  IAIRSX( 333) =      124
  IAIRSX( 338) =      125
  IAIRSX( 355) =      126
  IAIRSX( 362) =      127
  IAIRSX( 375) =      128
  IAIRSX( 453) =      129
  IAIRSX( 475) =      130
  IAIRSX( 484) =      131
  IAIRSX( 497) =      132
  IAIRSX( 528) =      133
  IAIRSX( 587) =      134
  IAIRSX( 672) =      135
  IAIRSX( 787) =      136
  IAIRSX( 791) =      137
  IAIRSX( 843) =      138
  IAIRSX( 870) =      139
  IAIRSX( 914) =      140
  IAIRSX( 950) =      141
  IAIRSX(1003) =      142
  IAIRSX(1012) =      143
  IAIRSX(1019) =      144
  IAIRSX(1024) =      145
  IAIRSX(1030) =      146
  IAIRSX(1038) =      147
  IAIRSX(1048) =      148
  IAIRSX(1069) =      149
  IAIRSX(1079) =      150
  IAIRSX(1082) =      151
  IAIRSX(1083) =      152
  IAIRSX(1088) =      153
  IAIRSX(1090) =      154
  IAIRSX(1092) =      155
  IAIRSX(1095) =      156
  IAIRSX(1104) =      157
  IAIRSX(1111) =      158
  IAIRSX(1115) =      159
  IAIRSX(1116) =      160
  IAIRSX(1119) =      161
  IAIRSX(1120) =      162
  IAIRSX(1123) =      163
  IAIRSX(1130) =      164
  IAIRSX(1138) =      165
  IAIRSX(1142) =      166
  IAIRSX(1178) =      167
  IAIRSX(1199) =      168
  IAIRSX(1206) =      169
  IAIRSX(1221) =      170
  IAIRSX(1237) =      171
  IAIRSX(1252) =      172
  IAIRSX(1260) =      173
  IAIRSX(1263) =      174
  IAIRSX(1266) =      175
  IAIRSX(1278) =      176
  IAIRSX(1285) =      177
  IAIRSX(1290) =      178
  IAIRSX(1301) =      179
  IAIRSX(1304) =      180
  IAIRSX(1329) =      181
  IAIRSX(1371) =      182
  IAIRSX(1382) =      183
  IAIRSX(1400) =      184
  IAIRSX(1401) =      185
  IAIRSX(1402) =      186
  IAIRSX(1403) =      187
  IAIRSX(1415) =      188
  IAIRSX(1424) =      189
  IAIRSX(1449) =      190
  IAIRSX(1455) =      191
  IAIRSX(1466) =      192
  IAIRSX(1471) =      193
  IAIRSX(1477) =      194
  IAIRSX(1479) =      195
  IAIRSX(1488) =      196
  IAIRSX(1500) =      197
  IAIRSX(1519) =      198
  IAIRSX(1520) =      199
  IAIRSX(1538) =      200
  IAIRSX(1545) =      201
  IAIRSX(1565) =      202
  IAIRSX(1574) =      203
  IAIRSX(1583) =      204
  IAIRSX(1593) =      205
  IAIRSX(1614) =      206
  IAIRSX(1627) =      207
  IAIRSX(1636) =      208
  IAIRSX(1644) =      209
  IAIRSX(1652) =      210
  IAIRSX(1669) =      211
  IAIRSX(1674) =      212
  IAIRSX(1681) =      213
  IAIRSX(1694) =      214
  IAIRSX(1708) =      215
  IAIRSX(1717) =      216
  IAIRSX(1723) =      217
  IAIRSX(1740) =      218
  IAIRSX(1748) =      219
  IAIRSX(1751) =      220
  IAIRSX(1756) =      221
  IAIRSX(1763) =      222
  IAIRSX(1766) =      223
  IAIRSX(1771) =      224
  IAIRSX(1777) =      225
  IAIRSX(1780) =      226
  IAIRSX(1783) =      227
  IAIRSX(1794) =      228
  IAIRSX(1800) =      229
  IAIRSX(1803) =      230
  IAIRSX(1806) =      231
  IAIRSX(1812) =      232
  IAIRSX(1826) =      233
  IAIRSX(1843) =      234
  IAIRSX(1852) =      235
  IAIRSX(1865) =      236
  IAIRSX(1866) =      237
  IAIRSX(1867) =      238
  IAIRSX(1868) =      239
  IAIRSX(1869) =      240
  IAIRSX(1872) =      241
  IAIRSX(1873) =      242
  IAIRSX(1875) =      243
  IAIRSX(1876) =      244
  IAIRSX(1877) =      245
  IAIRSX(1881) =      246
  IAIRSX(1882) =      247
  IAIRSX(1883) =      248
  IAIRSX(1884) =      249
  IAIRSX(1897) =      250
  IAIRSX(1901) =      251
  IAIRSX(1911) =      252
  IAIRSX(1917) =      253
  IAIRSX(1918) =      254
  IAIRSX(1921) =      255
  IAIRSX(1923) =      256
  IAIRSX(1924) =      257
  IAIRSX(1928) =      258
  IAIRSX(1937) =      259
  IAIRSX(1938) =      260
  IAIRSX(1939) =      261
  IAIRSX(1941) =      262
  IAIRSX(1946) =      263
  IAIRSX(1947) =      264
  IAIRSX(1948) =      265
  IAIRSX(1958) =      266
  IAIRSX(1971) =      267
  IAIRSX(1973) =      268
  IAIRSX(1988) =      269
  IAIRSX(1995) =      270
  IAIRSX(2084) =      271
  IAIRSX(2085) =      272
  IAIRSX(2097) =      273
  IAIRSX(2098) =      274
  IAIRSX(2099) =      275
  IAIRSX(2100) =      276
  IAIRSX(2101) =      277
  IAIRSX(2103) =      278
  IAIRSX(2104) =      279
  IAIRSX(2106) =      280
  IAIRSX(2107) =      281
  IAIRSX(2108) =      282
  IAIRSX(2109) =      283
  IAIRSX(2110) =      284
  IAIRSX(2111) =      285
  IAIRSX(2112) =      286
  IAIRSX(2113) =      287
  IAIRSX(2114) =      288
  IAIRSX(2115) =      289
  IAIRSX(2116) =      290
  IAIRSX(2117) =      291
  IAIRSX(2118) =      292
  IAIRSX(2119) =      293
  IAIRSX(2120) =      294
  IAIRSX(2121) =      295
  IAIRSX(2122) =      296
  IAIRSX(2123) =      297
  IAIRSX(2128) =      298
  IAIRSX(2134) =      299
  IAIRSX(2141) =      300
  IAIRSX(2145) =      301
  IAIRSX(2149) =      302
  IAIRSX(2153) =      303
  IAIRSX(2164) =      304
  IAIRSX(2189) =      305
  IAIRSX(2197) =      306
  IAIRSX(2209) =      307
  IAIRSX(2226) =      308
  IAIRSX(2234) =      309
  IAIRSX(2280) =      310
  IAIRSX(2318) =      311
  IAIRSX(2321) =      312
  IAIRSX(2325) =      313
  IAIRSX(2328) =      314
  IAIRSX(2333) =      315
  IAIRSX(2339) =      316
  IAIRSX(2348) =      317
  IAIRSX(2353) =      318
  IAIRSX(2355) =      319
  IAIRSX(2357) =      320
  IAIRSX(2363) =      321
  IAIRSX(2370) =      322
  IAIRSX(2371) =      323
  IAIRSX(2377) =      324

  DO IC=1,100
    Z_PSDEV_AIRS(IC)=1.0_JPRB
  ENDDO
  DO IC=101,300
    Z_PSDEV_AIRS(IC)=0.6_JPRB
  ENDDO
  DO IC=301,1900
    Z_PSDEV_AIRS(IC)=2.0_JPRB
  ENDDO
  DO IC=1865,1928
    Z_PSDEV_AIRS(IC)=0.6_JPRB
  ENDDO
  DO IC=1929,2378
    Z_PSDEV_AIRS(IC)=5.0_JPRB
  ENDDO

ENDIF

!     1.0 Compute bias from model input
!     ---------------------------------
!     (must simulate 1DVAR input to utilize GETBIAS routine)
Z_PTPWC = 0.0_JPRB
DO IL=1,ILSAT
  Z_PAV(IL,1,1)=PTSAT(IL)
  Z_PAV(IL,2,1)=PHUSAT(IL)
  IF (IL > 1) Z_PTPWC = Z_PTPWC + (PHUSAT (IL-1) + PHUSAT (IL  )) * 0.5 &
   & * (PPSAT  (IL  ) - PPSAT  (IL-1)) / 9.81  
ENDDO
Z_PSSV(1,1)=PTSSAT

Z_DUMMY1D(:) = 0

Z_DUMMY1D(2)=KDATOB/10000
Z_DUMMY1D(3)=(KDATOB-nint(Z_DUMMY1D(2))*10000)/100
Z_DUMMY1D(4)=mod( (KDATOB-nint(Z_DUMMY1D(2))*10000) ,nint(Z_DUMMY1D(3)*100) )
Z_DUMMY1D(8)=PLASAT

IF(KSENSOR == MSENSOR_MSU   .OR. KSENSOR == MSENSOR_SSU   .OR. &
   & KSENSOR == MSENSOR_AMSUA .OR. KSENSOR == MSENSOR_AMSUB .OR. KSENSOR == MSENSOR_AIRS) THEN   
  Z_DUMMY1D(131)=P_ZBOA
  Z_DUMMY1D(132)=P_ZZEN
ELSEIF(KSENSOR == MSENSOR_SSMI) THEN 
  IMXCH=7
  Z_DUMMY1D(14)= PPSAT (NLSAT)
  Z_DUMMY1D(15)= PTSSAT
  Z_DUMMY1D(16)= Z_PTPWC
  Z_DUMMY1D(17)= SQRT (PUSSAT * PUSSAT + PVSSAT * PVSSAT)
ENDIF

!-- Special treatment for the DUMMY1D(13)-entry

IF(KSENSOR == MSENSOR_HIRS) THEN !rescale FOV to get HIRS scan correction
  IFOV= MAX(2,KFOV)
  IFOV= MIN(55,IFOV)
  Z_DUMMY1D(13)= 1+(IFOV-2)/3
ELSEIF(KSENSOR == MSENSOR_AMSUB) THEN !rescale FOV to get AMSUB scan correction
  IFOV=NINT(KFOV/3.0_JPRB)
  IFOV=MAX(1,IFOV)
  IFOV=MIN(30,IFOV)
  Z_DUMMY1D(13)= IFOV
ELSEIF(KSENSOR == MSENSOR_AIRS) THEN !rescale FOV to get AIRS scan correction
  IFOV=NINT(KFOV/3.0_JPRB)
  IFOV=MAX(1,IFOV)
  IFOV=MIN(30,IFOV)
  Z_DUMMY1D(13)= IFOV
ELSEIF(KSENSOR == MSENSOR_SSMI) THEN 
  Z_DUMMY1D(13)= KFOV / 5 + 1
ELSE
  Z_DUMMY1D(13)=KFOV
ENDIF

IISERIES  = SATGRP_TABLE(KSATGRP)%rtseries_ix
IISATID   = SATGRP_TABLE(KSATGRP)%rtid_ix
IISUBTYPE = SATGRP_TABLE(KSATGRP)%rtsubtype_ix

!     2.0 Load biases and obs err. into ODB
!     -------------------------------------

IF(KSENSOR == MSENSOR_MSG_HR) THEN
   Z_BIAS_MSG_HR(1:8) = &                      ! RTTOV-6 SEVIRI BIAS
  &  (/0.00_JPRB,-3.10_JPRB,-1.80_JPRB,-1.50_JPRB,0.00_JPRB &
  &  ,-0.90_JPRB,-1.00_JPRB,-0.50_JPRB                     /)

  ICHOFF=MSENSOR_CHANOFFL(KSENSOR)
  CALL GETBIAS(IISERIES,IISATID,IISUBTYPE,&
   & I_KSCPOS,Z_DUMMY1D,Z_PAV,Z_PSSV,IMXCHGET,I_KCH,Z_PBIAS,PRED,IFAIL,ICHOFF)
  DO JBODY= MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1      ! loop body entries (20ir/4mw)
    IF(MOBODY(JBODY,MDBVNM) == NVNUMB(50)) THEN  ! Found radiance datum
       ICHAN = NINT(ROBODY(JBODY,MDBPPP))         ! Chan number from body

       ROBODY(JBODY,MDBOER) = ROERR_RAD1C(KSENSOR,ICHAN)   ! Obs error
       ROBODY(JBODY,MDBFOE) = ROERR_RAD1C(KSENSOR,ICHAN)   ! Final error
       ROBODY(JBODY,MDBTORB)=  Z_BIAS_MSG_HR(ICHAN)           ! Flat Bias estimate
       !ROBODY(JBODY,MDBTORB)= 0.00_JPRB           ! Bias estimate
       !ROBODY(JBODY,MDBTORB)= Z_PBIAS(ICHAN+ICHOFF)         ! Bias estimate
    ENDIF
  ENDDO
ELSEIF(KSENSOR == MSENSOR_AIRS) THEN
  IMXCHGET=ISENSORCH(KSENSOR)
  ICHOFF=MSENSOR_CHANOFFL(KSENSOR)
  CALL GETBIAS(IISERIES,IISATID,IISUBTYPE,&
   & I_KSCPOS,Z_DUMMY1D,Z_PAV,Z_PSSV,IMXCHGET,I_KCH,Z_PBIAS,PRED,IFAIL,ICHOFF)  
  DO JBODY= MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1      ! loop body entries (20ir/4mw)
    IF(MOBODY(JBODY,MDBVNM) == NVNUMB(50)) THEN  ! Found radiance datum
      ICHAN = NINT(ROBODY(JBODY,MDBPPP))         ! Chan number from body

      ROBODY(JBODY,MDBOER) = ROERR_RAD1C(KSENSOR,ICHAN)   ! Obs error
      ROBODY(JBODY,MDBFOE) = Z_PSDEV_AIRS(ICHAN+ICHOFF)          ! Final error      
      ROBODY(JBODY,MDBTORB)= Z_PBIAS(IAIRSX(ICHAN)+ICHOFF)          ! Bias estimate
    ENDIF
  ENDDO
ELSE
  IMXCHGET=ISENSORCH(KSENSOR)
  ICHOFF=MSENSOR_CHANOFFL(KSENSOR)
  CALL GETBIAS(IISERIES,IISATID,IISUBTYPE,&
   & I_KSCPOS,Z_DUMMY1D,Z_PAV,Z_PSSV,IMXCHGET,I_KCH,Z_PBIAS,PRED,IFAIL,ICHOFF)  
  DO JBODY= MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1      ! loop body entries (20ir/4mw)
    IF(MOBODY(JBODY,MDBVNM) == NVNUMB(50)) THEN  ! Found radiance datum
      ICHAN = NINT(ROBODY(JBODY,MDBPPP))         ! Chan number from body

      ROBODY(JBODY,MDBOER) = ROERR_RAD1C(KSENSOR,ICHAN)   ! Obs error
      ROBODY(JBODY,MDBFOE) = ROERR_RAD1C(KSENSOR,ICHAN)   ! Final error
      IF(Z_PBIAS(ICHAN+ICHOFF) <= -998.) THEN               ! Missing bias coef
        ROBODY(JBODY,MDBTORB)= RMDI                       !  leads to rejection
      ELSE
        ROBODY(JBODY,MDBTORB)= Z_PBIAS(ICHAN+ICHOFF)        ! Bias estimate
      ENDIF
    ENDIF
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('RAD1COBE',1,ZHOOK_HANDLE)
END SUBROUTINE RAD1COBE 
