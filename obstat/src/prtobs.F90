subroutine prtobs(pfbk,knbdata,knbdim,knbfbk)

!  print all the information related to the obs

use globvar
use obsdata
use bufrcodes
implicit none
integer, intent(in) :: knbdim,knbfbk  !dimensions of pfbk
integer, intent(in) :: knbdata         !number of useful lines in zfbk
real pfbk(knbdim,knbfbk)              !feedback data array e.g. zfbk or zfbmess
integer jj,ityp,jk,ipar,iins,jbit,iloc

character*8 cstatid
character*50 cstr

print*,'-----------------------------------------------------------------'
print*,'--------- OBS PRINTOUT ------------------------------------------'

! security: ensure the 2nd dim of pfbk is nbfbk as defined in obsdata.
if (knbfbk/=nbfbk) call abor1('ERROR prtobs: nbitem arg&obsdata inconsistent')

do jj=1,knbdata
  print*,'------------data dump-------------'

  ! Coded items : print the matching explanatory string
  !report type code
  ityp=int(pfbk(jj,irtyp))
  cstr='??? '
  do jk=1,size(isubtypcode,dim=1)
    if (isubtypcode(jk,ndatabase)==ityp) cstr=csubtypname(jk)
  enddo
  print*,cobit(irtyp),' : ',ityp,' ',trim(cstr)

  !datum param code
  ipar=int(pfbk(jj,idtyp))
  cstr='??? '
  do jk=1,size(iparcode,dim=1)
    if (iparcode(jk,ndatabase)==ipar) cstr=cparname(jk)
  enddo
  print*,cobit(idtyp),' : ',ipar,' ',trim(cstr)

  !instrument/sensor code
  iins=int(pfbk(jj,irins))
  cstr='??? '
  do jk=1,size(iinstcode)
    if (iinstcode(jk)==iins) cstr=cinstname(jk)
  enddo
  print*,cobit(irins),' : ',iins,' ',trim(cstr)

  ! station ID
  if (pfbk(jj,istid)/=rindef) then
    cstatid=transfer(pfbk(jj,istid),cstatid)
    print*,cobit(istid),' : ',pfbk(jj,istid),' ',cstatid
    !  print '(b64.64)',pfbk(jj,istid)
  else
    print*,cobit(istid),' : ',pfbk(jj,istid)
  endif

  ! generic real items: just a loop
  do jk=irlat,ipval
    print*,cobit(jk),' : ',pfbk(jj,jk)
  enddo
  jk=ibcor 
  print*,cobit(jk),' : ',pfbk(jj,jk)
  jk=idate
  print*,cobit(jk),' : ',pfbk(jj,jk)

  ! generic bit items: just a loop
  do jk=idsta,idspe
    print '(1x,a,'' : '',b32.32)',cobit(jk),int(pfbk(jj,jk))
  enddo
  if (int(pfbk(jj,irspe))/=0) print*,'   **type-specific report event bit set**'
  if (int(pfbk(jj,idspe))/=0) print*,'   **type-specific datum  event bit set**'

  ! explain data status bits
  do jbit=27,30
    if (btest(int(pfbk(jj,idsta)),31-jbit)) then
      iloc=0
      do jk=1,size(istabit)
        if (istabit(jk)==jbit) iloc=jk
      enddo
      if (iloc/=0) then
        print*,'  data ',cstaname(iloc)
      else
        print*,'data status bit is unknown ??? '
      endif
    endif
  enddo

  ! explain report status bits
  do jbit=27,30
    if (btest(int(pfbk(jj,irsta)),31-jbit)) then
      iloc=0
        do jk=1,size(istabit)
        if (istabit(jk)==jbit) iloc=jk
      enddo
      if (iloc/=0) then
        print*,'  report ',cstaname(iloc)
      else
        print*,'report status bit is unknown ??? '
      endif
    endif
  enddo

  ! explain report event bits
  do jbit=0,31
    if (btest(int(pfbk(jj,irevt)),31-jbit)) then
      iloc=0
       do jk=1,size(irepevbit)
        if (irepevbit(jk)==jbit) iloc=jk
      enddo
      if (iloc/=0) then
        print*,'  event: ',crepevname(iloc)
      else
        print*,'report event bit is unknown ??? '
      endif
    endif
  enddo

  ! explain data flag bits
  do jbit=15,31
    if (btest(int(pfbk(jj,idflg)),31-jbit)) then
      iloc=0
        do jk=1,size(idatflval)
        if (idatflval(jk)==jbit) iloc=jk
      enddo
      if (iloc/=0) then
        print*,'  Datum flag: ',cdatflname(iloc)
      else
        print*,'data flag bit is unknown ??? '
      endif
    endif
  enddo

  ! explain data event bits
  do jbit=4,30
    if (btest(int(pfbk(jj,idevt)),31-jbit)) then
      iloc=0
        do jk=1,size(idatevbit)
        if (idatevbit(jk)==jbit) iloc=jk
      enddo
      if (iloc/=0) then
        print*,'  Datum event: ',cdatevname(iloc)
      else
        print*,'datum event bit is unknown ??? '
      endif
    endif
  enddo

enddo


end

