PROGRAM Sourcelist
USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPRM
#ifdef NAG
use f90_unix_env,  only: iargc, getarg, getenv
use f90_unix_proc, only: exit
#endif
implicit none
character(len=255) :: bufrfile
INTEGER(KIND=JPIM) :: io, ilen
#ifndef NAG
INTEGER(KIND=JPIM) :: iargc
#endif
REAL(KIND=JPRB) :: source
INTEGER(KIND=JPIM), PARAMETER  :: msglen = 200000
INTEGER(KIND=JPIM)  :: inmsg(msglen)
INTEGER(KIND=JPIM), PARAMETER  :: kdlen = msglen
!INTEGER_M outmsg(kdlen)
INTEGER(KIND=JPIM) truelen, rc, j
INTEGER(KIND=JPIM) KK, IPOS, ICHAR, I, N, IN
INTEGER(KIND=JPIM) isrc
#include "srcs.h"
INTEGER(KIND=JPIM), PARAMETER  :: kelem = 20000
INTEGER(KIND=JPIM), PARAMETER  :: kvals = 80000
INTEGER(KIND=JPIM), PARAMETER  :: kwork = 80000
INTEGER(KIND=JPIM) :: ksup(9), ksec0(3), ksec1(40), ksec2(64), ksec3(4), ksec4(2)
INTEGER(KIND=JPIM) :: ktdlst(kelem), ktdexp(kelem), kdata(kdlen)
INTEGER(KIND=JPIM) :: ktdexl, ktdlen, idlen
INTEGER(KIND=JPIM) :: KEL, ICOMPRESS
CHARACTER(LEN=64)   :: cnames (kelem)
CHARACTER(LEN=24)   :: cunits (kelem)
REAL(KIND=JPRM)             :: zvalues (kvals), value(kvals)
CHARACTER(LEN=80)   :: cvals (kvals), cval(kvals)
character(len=8) csource
INTEGER(KIND=JPIM), save :: isec1_sitedep = 0
INTEGER(KIND=JPIM)       :: isitedep, isubtype, isec1_1
character(len=2):: cl_sitedep
logical LLsubtypes(0:nsubtypes)
INTEGER(KIND=JPIM) pos(0:nsubtypes)
character(len=7) matrix(0:nsubtypes)
INTEGER(KIND=JPIM) maxpos, k, kthis(0:nsubtypes)
character(len=80) posfmt1, posfmt2, posfmt3
INTEGER(KIND=JPIM) nmsgs, summa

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

isec1_1 = ksec1(1)
#ifdef LITTLE
  call swap4bytes(isec1_1, 1) ! from libodb.a
#endif      

IF (isec1_1 > 18) THEN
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
#ifdef LITTLE
  call swap4bytes(isitedep, 1) ! from libodb.a
#endif      
  if (isitedep < 0 .or. isitedep > nsrcs) isitedep = -1
ELSE
  isitedep = -1
ENDIF

isrc = isitedep

!write(0,'(i5,2i3,a,7i10)')j,isrc,isec1_sitedep,&
!': KSEC1(1;7;19:23)=',KSEC1(1),KSEC1(7),KSEC1(19:23)
isubtype = ksec1(7) ! No byte-swapping of this (standard?) item ?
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
write(posfmt1,'("1x,a12,a7,",i3,"i7")') maxpos
write(posfmt2,'("1x,a12,a7,",i3,"a7")') maxpos
write(posfmt3,'("1x,i3,1x,a8,1x,i6,",i3,"a7")') maxpos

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

#include "src_init.h"

