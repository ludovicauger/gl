PROGRAM Sourcelist
#include "tsmbnice.h"
implicit none
character(len=255) :: bufrfile
INTEGER_M :: io, iargc, ilen
REAL_B :: source
INTEGER_M, PARAMETER  :: msglen = 200000
INTEGER_M  :: inmsg(msglen)
INTEGER_M, PARAMETER  :: kdlen = msglen
!INTEGER_M outmsg(kdlen)
INTEGER_M truelen, rc, j
INTEGER_M KK, IPOS, ICHAR, I, N, IN
INTEGER_M isrc
#include "srcs.h"
INTEGER_M, PARAMETER  :: kelem = 20000
INTEGER_M, PARAMETER  :: kvals = 80000
INTEGER_M, PARAMETER  :: kwork = 80000
INTEGER_M :: ksup(9), ksec0(3), ksec1(40), ksec2(64), ksec3(4), ksec4(2)
INTEGER_M :: ktdlst(kelem), ktdexp(kelem), kdata(kdlen)
INTEGER_M :: ktdexl, ktdlen, idlen
INTEGER_M :: KEL, ICOMPRESS
CHARACTER(LEN=64)   :: cnames (kelem)
CHARACTER(LEN=24)   :: cunits (kelem)
REAL_M             :: zvalues (kvals), value(kvals)
CHARACTER(LEN=80)   :: cvals (kvals), cval(kvals)
character(len=8) csource
INTEGER_M, save :: isec1_sitedep = 0
INTEGER_M       :: isitedep, isubtype
character(len=2):: cl_sitedep
logical LLsubtypes(0:nsubtypes)
INTEGER_M pos(0:nsubtypes)
character(len=7) matrix(0:nsubtypes)
INTEGER_M maxpos, k, kthis(0:nsubtypes)
character(len=80) posfmt1, posfmt2, posfmt3
INTEGER_M nmsgs, summa

if (iargc() /= 1) then
  write(0,*)'Usage: sourcelist bufrfile'
  call exit(1)
endif

call src_init()

call getarg(1, bufrfile)

CALL pbopen(io, bufrfile, 'r', rc)

isec1_sitedep = 0
j=0
FOREVER: do
CALL pbbufr(io, inmsg, msglen * 4, ilen, rc)
if (rc < 0) exit FOREVER
j=j+1

KSEC1(:) = 0
ilen = ilen/4 + 1
CALL BUS012(ilen, inmsg,&
            KSUP,KSEC0,KSEC1,KSEC2,rc)
if (rc /= 0) then
  write(0,*)'***Error in BUS012: rc=',rc
  call exit(1)
endif

IF (KSEC1(1) > 18) THEN
  if (isec1_sitedep <= 0) then
    CALL getenv('SEC1_SITEDEP',cl_sitedep)
    if (cl_sitedep == ' ') goto 5101
    read(cl_sitedep,*,err=5101,end=5101) isec1_sitedep
    goto 5102
5101  continue
   isec1_sitedep = 21 ! if a correct bufr_ntm
!  isec1_sitedep = 23 ! if an incorrect bufr_ntm
5102  continue
  endif
  isitedep = KSEC1(isec1_sitedep)
  if (isitedep < 0 .or. isitedep > nsrcs) isitedep = -1
ELSE
  isitedep = -1
ENDIF

isrc = isitedep

!write(0,'(i5,2i3,a,7i10)')j,isrc,isec1_sitedep,&
!': KSEC1(1;7;19:23)=',KSEC1(1),KSEC1(7),KSEC1(19:23)
isubtype = ksec1(7)
if (isubtype >= 0 .and. isubtype <= nsubtypes) then
  subtype_count(isubtype,isrc)= subtype_count(isubtype,isrc) + 1
endif

enddo FOREVER
nmsgs = j
CALL pbclose(io, rc)

pos(:) = 0
kthis(:) = 0
k = 0
do isubtype=0,nsubtypes
  if (ANY(subtype_count(isubtype,:) > 0)) then
    LLsubtypes(isubtype) = .TRUE.
    k = k + 1
    pos(isubtype) = k
    kthis(k) = isubtype
  else
    LLsubtypes(isubtype) = .FALSE.
  endif
enddo

maxpos = k
write(posfmt1,'("1x,a12,a7,",i3"i7")') maxpos
write(posfmt2,'("1x,a12,a7,",i3"a7")') maxpos
write(posfmt3,'("1x,i3,1x,a8,1x,i6,",i3"a7")') maxpos

write(*,*)'*** Summary of the extracted obs. from PREODB per source per subtype:'
write(*,*)'File="'//trim(bufrfile)//'" : No. of messages found =',nmsgs
write(*,fmt='('//trim(posfmt1)//')') 'SRC/SUBTYPE>', 'Total',(kthis(k),k=1,maxpos)
write(*,fmt='('//trim(posfmt2)//')') '============', '*****',(' ',k=1,maxpos)
do isrc=-1,nsrcs
  matrix(1:maxpos) = '     --'
  matrix(maxpos+1:) = '       '
  summa = sum(subtype_count(:,isrc))
  if (summa > 0) then
     do isubtype=0,nsubtypes
       if (subtype_count(isubtype,isrc) > 0) then
          k = pos(isubtype)
          write(matrix(k),'(1x,i6)') subtype_count(isubtype,isrc)
       endif
     enddo
  else if (isrc == -1) then
    cycle
!  else
!    write(*,*)'src=',isrc,' : ',summa
  endif
  write(*,fmt='('//trim(posfmt3)//')') isrc, srcs(isrc), summa, (matrix(k),k=1,maxpos)
enddo
write(*,*)'*** Used subtypes by their known names:'
write(*,'((" Subtype=",i3," : ",a))') (kthis(k),subtypenames(kthis(k)),k=1,maxpos)
END PROGRAM Sourcelist

subroutine src_init()
implicit none
#include "srcs.h"
src_count(-1:nsrcs) = 0
src_actual(-1:nsrcs) = 0
srcs(-1:nsrcs) = (/&
      ' UNKNOWN',&
      '   mars2', &
      '   coads', 'jmaera15', 'jmaera40' , ' jma_gms', 'antrctic', &
      'winantrc', 'ussrsnow', ' cansnow' , '    paob', 'bom_ship', &
      'bom_surf', 'bom_temp', ' ncepsfc' , ' ncepupa', 'ncepcrft', &
      'ncepacar', ' ncepcmw', ' us_navy' , ' subduct', ' taobuoy' , &
      ' toga_ds', 'toga_bds', ' toga_rs' , '  fgge2b'/)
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

