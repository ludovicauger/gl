subroutine updhard

! update the hard-coded obs statistics

use globvar
use obsdata
use stathard
use bufrcodes

implicit none

integer k1,k2,k3,jj,jk,ii,ityp,ipar,iins,idxtpi,icombi,idatumevent,itim
real ztime,zomb,zoma,zl1,zh1,zl2
real zpre,zlat,zlon,zval
logical llexist,lbestwind,llbufr

character ctyp*50,cpar*50,cins*50

logical llhr,lllr                              ! has hr fbk, has lr fbk
logical lactive,lpassive,lrejected,lbklisted   ! is active,passive,rej,bklisted

! ictrep, ictdata have already been updated in the obs-decoding routine
! rfbk is rfbk(nbdata,nbfbk_real) and contains real data as documented in module obsdata
! mfbk is mfbk(nbdata,nbfbk_real+1:nbfbk_real+nbfbk_int) and contains nteger data as documented in module obsdata

if (iverb>1) print*,'updhard: start'

! start timer
call system_clock(k1,k2,k3)
if (k3/=0) then
  ztime=float(k1)/float(k2)
else
  ztime=0.
endif
ztprev=ztime

llbufr= (cobsformat=='BUFR')

loopdata : do jj=1,nbdata

  ! some data do not have a status !!!
  ! perhaps we should abort then ??? but we do not.
  if (cobsformat=='USER') then
    lactive=(mfbk(jj,idflag_act)==1)
    lpassive=(mfbk(jj,idflag_pas)==1)
    lrejected=(mfbk(jj,idflag_rej)==1)
    lbklisted=(mfbk(jj,idflag_blk)==1)
  elseif (mfbk(jj,idsta)/=nindef) then
    lactive=  btest(mfbk(jj,idsta),31-30)
    lpassive= btest(mfbk(jj,idsta),31-29)
    lrejected=btest(mfbk(jj,idsta),31-28)
    lbklisted=btest(mfbk(jj,idsta),31-27)
  else
    lactive=.false.
    lpassive=.false.
    lrejected=.false.
    lbklisted=.false.
  endif

  if ( irtyp /= nindef ) then
    ityp=mfbk(jj,irtyp)
  elseif ( ireporttype /= nindef ) then
   loopreport: do ii=1, size(iireporttype)
    if ( mfbk(jj,ireporttype) == iireporttype(ii) ) then
      ityp=reporttype_codetype(ii)
      exit loopreport
    endif
   enddo loopreport
  endif

  ipar=int(rfbk(jj,idtyp))
  iins=mfbk(jj,irins)
  zomb=rfbk(jj,ifgdp)
  zoma=rfbk(jj,iandp)
  if (.not.(lslimsql.or.lera40 .or. il1dp==nindef .or. ih1dp==nindef .or. il2dp==nindef)) then
    zl1=rfbk(jj,il1dp)
    zh1=rfbk(jj,ih1dp)
    zl2=rfbk(jj,il2dp)
  else
    zl1=rindef
    zh1=rindef
    zl2=rindef
  endif
  llhr=((zomb/=rindef).and.(zoma/=rindef))
  lllr=llhr.and.((zl1/=rindef).and.(zh1/=rindef).and.(zl2/=rindef))

  ! for scat select the correct ambiguity

  if (llbufr.and.(ityp==122.or.ityp==139.or.ityp==136.or.ityp==137.or.ityp==302).or. &
      .not.llbufr.and.(ityp==122.or.ityp==139.or.ityp==300.or.ityp==301.or.ityp==302)) then 

    if (cobsformat=='USER') then
      lbestwind=(mfbk(jj,idflag_datredu)==1)
      lactive=lactive.and.lbestwind
      lrejected=lrejected.or..not.lbestwind
    elseif (mfbk(jj,idevt)/=nindef) then
      idatumevent=mfbk(jj,idevt)
      lbestwind=.not.btest(idatumevent,31-20)

      lactive=lactive.and.lbestwind
      lrejected=lrejected.or..not.lbestwind
    endif
  endif

  ! count data
  if (lactive)   ictact=ictact+1
  if (lpassive)  ictpas=ictpas+1
  if (lrejected) ictrej=ictrej+1
  if (lbklisted) ictblk=ictblk+1
  if (lactive.and..not.lrejected) ictuse=ictuse+1
  if (lactive.and.lrejected)      ictvqc=ictvqc+1
  if (lrejected.and..not.lbklisted) ictfai=ictfai+1
  if (llhr)      icthr=icthr+1
  if (lllr)      ictlr=ictlr+1

  ! count bit combinations
  icombi=0
  if (lpassive) icombi=icombi+8
  if (lbklisted) icombi=icombi+4
  if (lactive) icombi=icombi+2
  if (lrejected) icombi=icombi+1
  ictstat(icombi)=ictstat(icombi)+1

  ! count all non-indef items in mfbk/rfbk and mask all bits
  do jk=1,nbfbk_real
    if (rfbk(jj,jk)/=rindef) then
      ictitem(jk)=ictitem(jk)+1
      iorall(jk)=ior( iorall(jk),transfer(rfbk(jj,jk),iorall(jk)) )
    endif
  enddo
  ! count all non-indef items in mfbk 
  do jk=nbfbk_real+1,nbfbk_real+nbfbk_int
    if (mfbk(jj,jk)/=nindef) then
      ictitem(jk)=ictitem(jk)+1
      iorall(jk)=ior( iorall(jk),transfer(mfbk(jj,jk),iorall(jk)) )
    endif
  enddo

  ! try to locate tpi triplet
  if ((ityp==nindef).or.(ipar==nindef).or.(iins==nindef)) cycle loopdata
  idxtpi=0
  looptpi : do jk=1,inbtpi
    if ( (itpi(jk,1)/=ityp).or.(itpi(jk,2)/=ipar).or.(itpi(jk,3)/=iins) ) &
                cycle looptpi
    idxtpi=jk
    exit looptpi
  enddo looptpi

  if (iverb>3) print*,'updhard: after TPI search idxtpi=',idxtpi
  ! if not found, allocate it if there is space left
  if (idxtpi==0) then
    inbtpi=inbtpi+1
    if (iverb>3) print*,'updhard: allocating new tpi, index=',inbtpi
    if (iverb>3) print*,'updhard: new tpi triplet=',ityp,ipar,iins
    if (inbtpi>itpimax) call abor1('updhard: dimension itpimax is too small')
    idxtpi=inbtpi
    itpi(idxtpi,idxtyp)=ityp
    itpi(idxtpi,idxpar)=ipar
    itpi(idxtpi,idxins)=iins

    ! Look up tables to find t.p.i clear names - should use hash-tables !
    ctyp='??? ' 
    do jk=1,size(isubtypcode,dim=1)
      if (isubtypcode(jk,ndatabase)==ityp) ctyp=csubtypname(jk)
    enddo
    cpar='??? '
    do jk=1,size(iparcode,dim=1)
      if (iparcode(jk,ndatabase)==ipar) cpar=cparname(jk)
    enddo
    cins='??? '
    do jk=1,size(iinstcode)
      if (iinstcode(jk)==iins) cins=cinstname(jk)
    enddo
    if (iverb>0) print*,'updhard: new t.p.i triplet: ', &
          trim(ctyp),' / ',trim(cpar),' / ',trim(cins)
  endif

  ! update statistics for this tpi class
  if (iverb>3) print*,'updhard: updating TPI index=',idxtpi
  icttpi(idxtpi,1)=icttpi(idxtpi,1)+1
  if (llhr) icttpi(idxtpi,ifbkhr)=icttpi(idxtpi,ifbkhr)+1
  if (lllr) icttpi(idxtpi,ifbklr)=icttpi(idxtpi,ifbklr)+1

  if (lbklisted) then                           
    icttpi(idxtpi,iblk)=icttpi(idxtpi,iblk)+1
    if (llhr) icttpi(idxtpi,iblkhr)=icttpi(idxtpi,iblkhr)+1
  endif

  if (lrejected.and..not.lbklisted) then                           
    icttpi(idxtpi,ifai)=icttpi(idxtpi,ifai)+1
    if (llhr) icttpi(idxtpi,ifaihr)=icttpi(idxtpi,ifaihr)+1
  endif

  if (lpassive) then                           
    icttpi(idxtpi,ipas)=icttpi(idxtpi,ipas)+1
    if (llhr) icttpi(idxtpi,ipashr)=icttpi(idxtpi,ipashr)+1
  endif

  if (lactive.and..not.lrejected) then                           
    icttpi(idxtpi,iuse)=icttpi(idxtpi,iuse)+1
    if (llhr) icttpi(idxtpi,iusehr)=icttpi(idxtpi,iusehr)+1
    if (lllr) icttpi(idxtpi,iuselr)=icttpi(idxtpi,iuselr)+1
  endif

  if (lactive.and.lrejected) then                           
    icttpi(idxtpi,ivqc)=icttpi(idxtpi,ivqc)+1
    if (llhr) icttpi(idxtpi,ivqchr)=icttpi(idxtpi,ivqchr)+1
  endif


  ! statistics of hr omb and oma if existent, for all obs
  if (llhr) then
    ztpista(idxtpi,idxomb,idxmin)=min(ztpista(idxtpi,idxomb,idxmin),zomb)
    ztpista(idxtpi,idxomb,idxmax)=max(ztpista(idxtpi,idxomb,idxmax),zomb)
    ztpista(idxtpi,idxomb,idxavg)=ztpista(idxtpi,idxomb,idxavg)+zomb
    ztpista(idxtpi,idxomb,idxrms)=ztpista(idxtpi,idxomb,idxrms)+zomb**2
    ztpista(idxtpi,idxoma,idxmin)=min(ztpista(idxtpi,idxoma,idxmin),zoma)
    ztpista(idxtpi,idxoma,idxmax)=max(ztpista(idxtpi,idxoma,idxmax),zoma)
    ztpista(idxtpi,idxoma,idxavg)=ztpista(idxtpi,idxoma,idxavg)+zoma
    ztpista(idxtpi,idxoma,idxrms)=ztpista(idxtpi,idxoma,idxrms)+zoma**2
  endif

  if (llhr.and.lactive.and..not.lrejected) then
    ztpistuse(idxtpi,idxomb,idxmin)=min(ztpistuse(idxtpi,idxomb,idxmin),zomb)
    ztpistuse(idxtpi,idxomb,idxmax)=max(ztpistuse(idxtpi,idxomb,idxmax),zomb)
    ztpistuse(idxtpi,idxomb,idxavg)=ztpistuse(idxtpi,idxomb,idxavg)+zomb
    ztpistuse(idxtpi,idxomb,idxrms)=ztpistuse(idxtpi,idxomb,idxrms)+zomb**2
    ztpistuse(idxtpi,idxoma,idxmin)=min(ztpistuse(idxtpi,idxoma,idxmin),zoma)
    ztpistuse(idxtpi,idxoma,idxmax)=max(ztpistuse(idxtpi,idxoma,idxmax),zoma)
    ztpistuse(idxtpi,idxoma,idxavg)=ztpistuse(idxtpi,idxoma,idxavg)+zoma
    ztpistuse(idxtpi,idxoma,idxrms)=ztpistuse(idxtpi,idxoma,idxrms)+zoma**2
  endif

  ! Optional dump of all used data
  if (lasciidump.and.lactive.and..not.lrejected.and.(zomb/=rindef) &
      .and.(rfbk(jj,idval)/=rindef)) then
    if (iverb>3) print*,'updhard: write ascii dump line'
    if (rfbk(jj,idpre)==rindef) then
      zpre=rfbk(jj,idpre)
    else
      zpre=0.
    endif
    if (mfbk(jj,irtim)/=nindef) then
      itim=mfbk(jj,irtim)
    else
      itim=9999
    endif
    zlat=rfbk(jj,irlat)
    zlon=rfbk(jj,irlon)
    ipar=int(rfbk(jj,idtyp))
    zval=rfbk(jj,idval)
    write(iundumpa,'(f6.2,1x,f7.2,1x,i6,'' 19990909 '',i8,1x, &
                   & g11.4,1x,i5,'' | '',i3,1x,g10.2,a10)') &
     int(zlat*100.)/100.,int(zlon*100.)/100.,int(zpre), &
     itim,zval,ipar,ityp,zomb, &
     trim(chstid(jj))
  endif

!-- where did the following inquire come from ???
!-- this takes loooooooots of resources (and can be used maliciously ;-)
!   best regards: Umberto (detected on 24/3/04), Sami & Lars
!-- commented out for now!
!  inquire(file='/tmp/jhgjgjhgjg',exist=llexist)
!  if(llexist) call abor1(' ')

enddo loopdata

! stop timer
call system_clock(k1,k2,k3)
if (k3/=0) then
  ztime=float(k1)/float(k2)
else
  ztime=0.
endif
if (ztime<ztprev) ztime=ztime+float(k3)/float(k2)
timhard=timhard+ztime-ztprev

if (iverb>1) print*,'updhard: return'
end
 
