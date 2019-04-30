!-------------------------------------------------------------
! CLNOM  <- caviar.F90, cancer.F90, caapar.F90
! CLTYPO <- caviar.F90, caapar.F90
! CLPRE  <- caviar.F90, caapar.F90
! CLZON  <- caviar.F90
! ZPRESS <- caviar.F90, caapar.F90
!-------------------------------------------------------------
SUBROUTINE CASETUP

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE QAIMPO    ,ONLY : CLNOM, CLTYPO, CLPRE, CLZON, ZPRESS, CLUNIT

IMPLICIT NONE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CASETUP',0,ZHOOK_HANDLE)

! CLNOM(varno)
CLNOM = ' non repertorie                 '; CLUNIT=''
CLNOM(  1) = ' geopotentiel                   '; CLUNIT(  1) = 'm         '
CLNOM(  2) = ' temperature                    '; CLUNIT(  2) = 'deg. C    '
CLNOM(  3) = ' vent zonal                     '; CLUNIT(  3) = 'm/s       '
CLNOM(  4) = ' vent meridien                  '; CLUNIT(  4) = 'm/s       '
CLNOM(  7) = ' humidite specifique            '
CLNOM( 11) = ' temperature de surface         '; CLUNIT( 11) = 'deg. C    '
CLNOM( 19) = ' humidite relative de couche    '
CLNOM( 29) = ' humidite relative (niveau)     '; CLUNIT( 29) = '0 a 1     '
CLNOM( 39) = ' temperature a 2 metres         '; CLUNIT( 39) = 'deg. C    '
CLNOM( 41) = ' vent zonal a 10 metres         '; CLUNIT( 41) = 'm/s       '
CLNOM( 42) = ' vent meridien a 10 metres      '; CLUNIT( 42) = 'm/s       '
CLNOM( 57) = ' epaisseur                      '; CLUNIT( 57) = 'm         '
CLNOM( 58) = ' humidite relative a 2 metres   '; CLUNIT( 58) = '0 a 1     '
CLNOM( 80) = ' taux de precipitations         '
CLNOM( 92) = ' quantite de neige              '; CLUNIT( 92) = 'kg/m**2   '
CLNOM(120) = ' radiance brute                 '
CLNOM(121) = ' fraction nuageuse              '
CLNOM(122) = ' scatterometre                  '

! CLTYPO(obstype)
CLTYPO( 1) = 'SYNOP        '
CLTYPO( 2) = 'AIREP        '
CLTYPO( 3) = 'SATOB        '
CLTYPO( 4) = 'DRIBU        '
CLTYPO( 5) = 'TEMP         '
CLTYPO( 6) = 'PILOT        '
CLTYPO( 7) = 'SATEM/TOVS   '
CLTYPO( 8) = 'PAOB         '
CLTYPO( 9) = 'SCATTEROMETRE'
CLTYPO(10) = 'RADIANCE:GPS '

CLPRE( 1)  = '        superieure a 1000 hPa   :'
CLPRE( 2)  = '       entre 1000 et  850 hPa   :'
CLPRE( 3)  = '       entre  850 et  700 hPa   :'
CLPRE( 4)  = '       entre  700 et  500 hPa   :'
CLPRE( 5)  = '       entre  500 et  400 hPa   :'
CLPRE( 6)  = '       entre  400 et  300 hPa   :'
CLPRE( 7)  = '       entre  300 et  250 hPa   :'
CLPRE( 8)  = '       entre  250 et  200 hPa   :'
CLPRE( 9)  = '       entre  200 et  150 hPa   :'
CLPRE(10)  = '       entre  150 et  100 hPa   :'
CLPRE(11)  = '       entre  100 et   70 hPa   :'
CLPRE(12)  = '       entre   70 et   50 hPa   :'
CLPRE(13)  = '       entre   50 et   30 hPa   :'
CLPRE(14)  = '       entre   30 et   20 hPa   :'
CLPRE(15)  = '       entre   20 et   10 hPa   :'
CLPRE(16)  = '        inferieure a   10 hPa   :'

CLZON( 1) = '            zone  60 / 90 dg    : '
CLZON( 2) = '            zone  20 / 60 dg    : '
CLZON( 3) = '            zone -20 / 20 dg    : '
CLZON( 4) = '            zone -60 / -20 dg   : '
CLZON( 5) = '            zone -90 / -60 dg   : '

ZPRESS( 1) = LOG(100000._JPRB)
ZPRESS( 2) = LOG( 85000._JPRB)
ZPRESS( 3) = LOG( 70000._JPRB)
ZPRESS( 4) = LOG( 50000._JPRB)
ZPRESS( 5) = LOG( 40000._JPRB)
ZPRESS( 6) = LOG( 30000._JPRB)
ZPRESS( 7) = LOG( 25000._JPRB)
ZPRESS( 8) = LOG( 20000._JPRB)
ZPRESS( 9) = LOG( 15000._JPRB)
ZPRESS(10) = LOG( 10000._JPRB)
ZPRESS(11) = LOG(  7000._JPRB)
ZPRESS(12) = LOG(  5000._JPRB)
ZPRESS(13) = LOG(  3000._JPRB)
ZPRESS(14) = LOG(  2000._JPRB)
ZPRESS(15) = LOG(  1000._JPRB)

IF (LHOOK) CALL DR_HOOK('CASETUP',1,ZHOOK_HANDLE)

END SUBROUTINE CASETUP
