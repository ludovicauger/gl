subroutine src_init()
!-- Common ERA40 subroutine to assign source-id number w.r.t. source names
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE str
#ifdef NAG
use f90_unix_env, only: getenv
#endif
implicit none
#include "srcs.h"
character(len=256) srcsfile
character(len=8) chsrc
INTEGER(KIND=JPIM) :: srcid, srcprec, j
src_count(-1:maxsrcs) = 0
src_actual(-1:maxsrcs) = 0
nsrcs = 54            ! Increase this when more sources added; must be <= maxsrcs
srcs(-1:nsrcs) = (/&  ! From -1 to the actual "nsrcs" !
      ' UNKNOWN', & !   -1
      '   mars2', & !    0
!             1           2           3           4           5
      '   coads', 'jmaera15', 'jmaera40', ' jma_gms', 'antrctic', &
!             6           7           8           9          10
      'winantrc', 'ussrsnow', ' cansnow', '    paob', 'bom_ship', &
!            11          12          13          14          15
      'bom_surf', 'bom_temp', ' ncepsfc', ' ncepupa', 'ncepcrft', &
!            16          17          18          19          20
      'ncepacar', ' ncepcmw', ' us_navy', ' subduct', ' taobuoy', &
!            21          22          23          24          25
      ' toga_ds', 'toga_bds', ' toga_rs', '  fgge2b', '    coun', &
!            26          27          28          29          30
      '    usct', '    usaf', '    fran', '    on29', '    on20', &
!            31          32          33          34          35
      '    rusu', '    raob', '    chin', '    misc', '    twer', &
!            36          37          38          39          40
      '    ussr', '    o124', '    afsf', '    auac', '    navy', &
!            41          42          43          44          45
      '    acft', ' <undef>', '    td13', '    td14', ' <undef>', &
!            46          47          48          49          50
      ' <undef>', ' <undef>', ' <undef>', ' <undef>', ' <undef>', &
!            51          52          53          54
      ' <undef>', '    td52', '    td53', '    td54'/)
srcs(nsrcs+1:maxsrcs) = ' <undef>'
sprec(0:nsrcs) = (/&
!      '   mars2', &
               3 , &
!      '   coads', 'jmaera15', 'jmaera40', ' jma_gms', 'antrctic', &
               4 ,         6 ,         6 ,         6 ,         1 , &
!      'winantrc', 'ussrsnow', ' cansnow', '    paob', 'bom_ship', &
               1 ,        -1 ,        -1 ,         7 ,         8 , &
!      'bom_surf', 'bom_temp', ' ncepsfc', ' ncepupa', 'ncepcrft', &
               8 ,         8 ,         5 ,         5 ,         5 , &
!      'ncepacar', ' ncepcmw', ' us_navy', ' subduct', ' taobuoy', &
               5 ,       big ,         9 ,        10 ,        11 , &
!      ' toga_ds', 'toga_bds', ' toga_rs', '  fgge2b', '    coun', &
              12 ,        12 ,        12 ,         2 ,        15 , &
!      '    usct', '    usaf', '    fran', '    on29', '    on20', &
               5 ,         5 ,        -2 ,         5 ,         5 , &
!      '    rusu', '    raob', '    chin', '    misc', '    twer', &
              13 ,         5 ,        -2 ,        14 ,        15 , &
!      '    ussr', '    o124', '    afsf', '    auac', '    navy', &
               5 ,         5 ,         5 ,         5 ,         9 , &
!      '    acft', ' <undef>', '    td13', '    td14', ' <undef>', &
               5 ,       big ,         5 ,         5 ,       big , &
!      ' <undef>', ' <undef>', ' <undef>', ' <undef>', ' <undef>', &
             big ,       big ,       big ,       big ,       big , &
!      ' <undef>', '    td52', '    td53', '    td54'
             big ,         5 ,         5 ,         5 /)
sprec(nsrcs+1:maxsrcs) = big
call getenv("SRCSFILE",srcsfile)
if (srcsfile /= ' ') then
  write(0,*)'***Source entries so far:'
  do j=0,nsrcs
    if (srcs(srcid) /= ' <undef>') then
      write(0,*)'"'//srcs(j)//'" : (id,prec)=',j,sprec(j)
    endif
  enddo

  write(0,*)'Reading additional source defs from file "'// &
            trim(srcsfile)//'" ...'

  open(unit=1,file=trim(srcsfile),status='old',err=998)
100 continue
  read(1,*,end=999,err=999) chsrc, srcid, srcprec
  if (chsrc /= ' ') then
    chsrc = sadjustr(chsrc)
    call tolower(chsrc)
    if (srcid >= 0 .and. srcid <= maxsrcs) then
      if (srcs(srcid) == ' <undef>') then
        srcs(srcid) = chsrc
        sprec(srcid) = srcprec
        nsrcs = max(nsrcs, srcid)
        write(0,*)'***New source entry: "'//srcs(srcid)//'" : (id,prec)=',srcid,sprec(srcid)
      endif
    endif
  endif
  goto 100
999 continue
  close(1)
998 continue
endif
duplis(:,:) = 0
duplismap(:,:,:) = 0
subtypenames(:) = '*** Unrecognized subtype ***'
subtypenames(  1) = "SYNOP LAND"
subtypenames(  2) = "SYNOP LAND RECORD 2"
subtypenames(  3) = "SYNOP LAND (AUTO)"
subtypenames(  4) = "SYNOP LAND (AUTO) 2"
subtypenames(  7) = "SOIL TEMPERATURES"
subtypenames(  9) = "SYNOP SHIP ABBR."
subtypenames( 11) = "SYNOP SHIP"
subtypenames( 12) = "SYNOP SHIP RECORD 2"
subtypenames( 13) = "SYNOP SHIP (AUTO)"
subtypenames( 14) = "SYNOP SHIP (AUTO) 2"
subtypenames( 19) = "SYNOP SHIP REDUCED"
subtypenames( 21) = "SURFACE BUOY"
subtypenames( 22) = "SURFACE BATHY"
subtypenames( 23) = "SURFACE RESAC"
subtypenames( 31) = "TROPICAL STORM"
subtypenames( 51) = "80 KM"
subtypenames( 53) = "RTOVS"
subtypenames( 54) = "TOVS1B"
subtypenames( 55) = "ATOVS"
subtypenames( 56) = "ATOVS PRODUCT (USA)"
subtypenames( 61) = "500 KM LOW LEVEL"
subtypenames( 62) = "500 KM WATER"
subtypenames( 63) = "500 KM HIGH LEVEL"
subtypenames( 71) = "250 KM LOW LEVEL"
subtypenames( 72) = "250 KM WATER"
subtypenames( 73) = "250 KM HIGH LEVEL"
subtypenames( 82) = "SATOB SECTION 2"
subtypenames( 83) = "SATOB SECTION3"
subtypenames( 84) = "SATOB SECTION 4"
subtypenames( 85) = "SATOB SECTION 5"
subtypenames( 86) = "HR WIND"
subtypenames( 87) = "HR WIND + QC"
subtypenames( 88) = "RADIANCES (GEOSTAT)"
subtypenames( 89) = "RADIANCES (GEOSTAT)"
subtypenames( 91) = "PILOT"
subtypenames( 92) = "PILOT SHIP"
subtypenames( 95) = "WIND PROFILER (USA)"
subtypenames( 96) = "WIND PROFILER (EUROPE)"
subtypenames( 97) = "WIND PROFILER (EUROPE)"
subtypenames(101) = "TEMP"
subtypenames(102) = "TEMP SHIP"
subtypenames(103) = "TEMP DROP"
subtypenames(104) = "ROCOB"
subtypenames(105) = "ROCOB SHIP"
subtypenames(106) = "TEMP MOBILE"
subtypenames(107) = "CLIMATE TEMP"
subtypenames(108) = "CLIMAT SYNOP"
subtypenames(116) = "SOIL TEMPERATURES USA"
subtypenames(121) = "UWA"
subtypenames(122) = "UWI"
subtypenames(123) = "URA"
subtypenames(124) = "UAT"
subtypenames(126) = "SSMI (MAPPED)"
subtypenames(127) = "SSBT (SSMI BRIGHTNESS T)"
subtypenames(129) = "TRMM BT"
subtypenames(131) = "DRIBU/BUOY"
subtypenames(132) = "BATHY"
subtypenames(133) = "TESAC"
subtypenames(136) = "NWI (NSQAT)"
subtypenames(137) = "QWI (QSCAT)"
subtypenames(140) = "METAR"
subtypenames(141) = "CODAR"
subtypenames(142) = "AIREP"
subtypenames(143) = "COLBA"
subtypenames(144) = "AMDAR"
subtypenames(145) = "ACAR"
subtypenames(157) = "SURFACE OZONE"
subtypenames(158) = "SURFACE OZONE AVERAGE"
subtypenames(159) = "VERTICAL SOUNDING OZONE"
subtypenames(164) = "PAOB"
sum_subtype_count(:) = 0
subtype_count(:,:) = 0
end subroutine src_init

