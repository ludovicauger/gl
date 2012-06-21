PROGRAM Bufrsplit2
!
!-- Yet another program to split bufrfile into subtype-by-subtype files
!
!   Usage: Bufrsplit2 bufrfile [particular_subtype]
!
implicit none
integer, parameter :: nbufr = 200000
integer bufrmsg(nbufr)
integer, parameter :: nsubtypes = 255
integer opened(0:nsubtypes), written(0:nsubtypes)
integer, parameter :: maxopen = 10
integer rc, io, nopen, particular_subtype, nargs
integer ilen, ilenbytes, isubtype, j, nmsg
character(len=255) bufrfile
integer, external :: iargc
character(len=255) arg
character(len=5) stfile
character(len=1) mode
INTEGER :: ksup(9), ksec0(3), ksec1(40), ksec2(64)

opened(:) = -1
written(:) = 0
particular_subtype = -1
nopen = 0

nargs = iargc()
if (nargs < 1 .or. nargs > 2) then
  call getarg(0,arg)
  write(0,*)'Usage: '//trim(arg)//' bufrfile [particular_subtype]'
  call exit(1)
endif

if (nargs >= 1) then
  call getarg(1,arg)
  bufrfile = arg
endif

if (nargs >= 2) then
  call getarg(2,arg)
  read(arg,*,end=8888,err=8888) particular_subtype
  goto 8889
 8888 continue
  particular_subtype = -1
 8889 continue
  if (particular_subtype /= -1) then
    if (particular_subtype < 0 .or. &
        particular_subtype > nsubtypes) then
        particular_subtype = -1
    endif
  endif
endif

CALL pbopen(io, trim(bufrfile), 'r', rc)
if (rc /= 0) then
  write(0,*)'***Error: pbopen("'//trim(bufrfile)//'") for read'
  call exit(1)
endif

nmsg = 0
READ_LOOP: do
  CALL pbbufr(io, bufrmsg, nbufr * 4 , ilenbytes, rc)
  if (rc /= 0) then
    if (rc == -1) exit READ_LOOP
    write(0,*)'***Error: pbread() of msg#',nmsg+1
    call exit(1)
  endif
  ilen = ilenbytes/4 + 1
  nmsg = nmsg + 1
  CALL BUS012(ilen, bufrmsg, KSUP,KSEC0,KSEC1,KSEC2,rc)
  isubtype = ksec1(7)
  if (isubtype >= 0 .and. isubtype <= nsubtypes) then
    if (particular_subtype == -1 .or. &
        isubtype == particular_subtype) then
      if (opened(isubtype) == -1) then
        nopen = nopen + 1
        if (nopen > maxopen) then
          do j=0,nsubtypes
            if (opened(j) /= -1) then
              call pbclose(opened(j), rc)
              opened(j) = -1
              nopen = nopen - 1
              exit
            endif
          enddo ! do j=0,nsubtypes
        endif ! if (nopen > maxopen) ...
        mode = 'w'
        if (written(isubtype) > 0) mode = 'a'
        write(stfile,'("st",i3.3)') isubtype
        call pbopen(opened(isubtype), stfile, mode, rc)
        if (rc /= 0) then
          write(0,*)'***Error: pbopen("'//trim(stfile)//'") for mode="'//mode//'"'
          call exit(1)
        endif
      endif ! if (opened(isubtype) == -1) ...
      call pbwrite(opened(isubtype), bufrmsg, ilenbytes, rc)
      if (rc /= ilenbytes) then
        write(0,*)'***Error: pbwrite() of msg#',nmsg,', subtype#',isubtype
        call exit(1)
      endif
      written(isubtype) = written(isubtype) + 1
    endif
  else
    write(0,*)'***Warning: Unrecognized subtype ',isubtype,' in msg#',nmsg 
  endif
ENDDO READ_LOOP

call pbclose(io,rc)

do j=0,nsubtypes
  if (opened(j) /= -1) then
    call pbclose(opened(j), rc)
    opened(j) = -1
    nopen = nopen - 1
  endif
enddo

write(0,*)'*** Statistics ***'
write(0,1000) nmsg           ,' messages read from "'//trim(bufrfile)//'"'
write(0,1000) sum(written(:)),' messages written to files "st???"'
do j=0,nsubtypes
  if (written(j) > 0) then
    write(stfile,'("st",i3.3)') j
    write(0,1000) written(j),' messages written to "'//stfile//'"'
  endif
enddo
write(0,*)'*** End of statistics ***'

 1000 format(1x,i12,a)

END PROGRAM Bufrsplit2
