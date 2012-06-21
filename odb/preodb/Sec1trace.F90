program sec1
implicit none
character(len=255) :: bufrfile
integer :: io, iargc, ilen
real(8) :: source
INTEGER, PARAMETER  :: msglen = 200000
integer  :: inmsg(msglen)
INTEGER, PARAMETER  :: kdlen = msglen
!integer outmsg(kdlen)
integer truelen, rc, j
integer KK, IPOS, ICHAR, I, N, IN
integer, save :: isrc = 0
integer, parameter :: nsrcs = 24
character(len=8), save :: srcs(0:nsrcs) = (/&
      '   mars2', &
      '   coads', 'jmaera15', 'jmaera40' , ' jma_gms', 'antrctic', &
      'winantrc', 'ussrsnow', ' cansnow' , '    paob', 'bom_ship', &
      'bom_surf', 'bom_temp', ' ncepsfc' , ' ncepupa', 'ncepcrft', &
      'ncepacar', ' ncepcmw', ' us_navy' , ' subduct', ' taobuoy' , &
      ' toga_ds', 'toga_bds', ' toga_rs' , '  fgge2b'/)
INTEGER, PARAMETER  :: kelem = 20000
INTEGER, PARAMETER  :: kvals = 80000
INTEGER, PARAMETER  :: kwork = 80000
INTEGER :: ksup(9), ksec0(3), ksec1(40), ksec2(64), ksec3(4), ksec4(2)
INTEGER :: ktdlst(kelem), ktdexp(kelem), kdata(kdlen)
INTEGER :: ktdexl, ktdlen, idlen
INTEGER :: KEL, ICOMPRESS
CHARACTER(LEN=64)   :: cnames (kelem)
CHARACTER(LEN=24)   :: cunits (kelem)
REAL(4)             :: zvalues (kvals), value(kvals)
CHARACTER(LEN=80)   :: cvals (kvals), cval(kvals)
character(len=8) csource

!csource = transfer(source, csource)
!if (srcs(isrc) /= csource) then
!  isrc = -1
!  do j=0,nsrcs
!    if (srcs(j) == csource) then
!      isrc = j
!      exit
!    endif
!  enddo
!  if (isrc == -1) write(0,*)'***Warning: Unrecognized source "'//csource//'"'
!endif

!write(0,*)'--> mangle: source="'//csource//'" : isrc=',isrc

if (iargc() .ne. 1) then
  write(0,*)'Usage: sec1 bufrfile'
  call exit(1)
endif

call getarg(1, bufrfile)

CALL pbopen(io, bufrfile, 'r', rc)

j=0
 100  continue
j=j+1
CALL pbbufr(io, inmsg, msglen * 4, ilen, rc)
if (rc < 0) goto 99

KSEC1(:) = 0
ilen = ilen/4 + 1
CALL BUS012(ilen, inmsg,&
            KSUP,KSEC0,KSEC1,KSEC2,rc)
if (rc /= 0) then
  write(0,*)'***Error in BUS012: rc=',rc
  call exit(1)
endif

!if (KSEC1(1) >= 34 .and. KSEC1(21) >= 1 .and. KSEC1(21) <= nsrcs) then
!  write(0,*)j,'source=',srcs(KSEC1(21)),' ',KSEC1(21),', subtype=',KSEC1(7)
!if (KSEC1(7) == 11) then
  write(0,1000) '>>KSEC1(1),KSEC1(7),KSUP(1),KSEC1(18:24)=',&
!                   KSEC1(1),KSEC1(7),KSUP(1),(IAND(KSEC1(i),255),i=18,22)
                    KSEC1(1),KSEC1(7),KSUP(1),(KSEC1(i),i=18,24)
 1000 format(1x,a,3i4,7i11)
!endif
!else
!   write(0,*)j,'no source info found'
!endif

!write(0,'(1x,a,/,(5i12))')'< KSEC1(1:KSEC1(1))=',KSEC1(1:KSEC1(1))
goto 100
 99   continue
end program sec1

