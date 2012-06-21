subroutine prthard

!   Print obs counter information summary

use globvar
use obsdata
use stathard
use bufrcodes
implicit none
integer jj,ityp,ipar,iins,jk,jl
real zpophr,zpopuse
integer idxtpi(inbtpi)            ! index array used to sort tpi classes
real (kind=8) :: zkeytpi(inbtpi)  ! key value array used to sort tpi classes
integer isql

character cfmt*80,ctyp*50,cpar*50,cins*50,ctit*11

        ! Print global hard statistics

print*,'-----------------------------------------------------------------'
print*,'--------- OBS HARD STATISTICS SUMMARY ---------------------------'
print*,'nb     i/o chunks:',ictchunk
print*,'nb        reports:',ictrep
print*,'nb           data:',ictdata
print*,'nb         active:',ictact
print*,'nb        passive:',ictpas
print*,'nb       rejected:',ictrej
print*,'nb    blacklisted:',ictblk
print*,'nb           used:',ictuse
print*,'nb varQC-rejected:',ictvqc
print*,'nb         failed:',ictfai
print*,'nb with high-resolution feedback:',icthr
print*,'nb with  low-resolution feedback:',ictlr
print*,'nb report parsing failures:',ictnobox

if (ictdata>0) then
  print*,'  Availability of each feedback data item: (except parsing failures)'
  do jj=1,nbfbk_real+nbfbk_int
    isql=isqlloc(jj)
    print '(i9,'' ('',f6.2,''%) '',a)', &
       ictitem(jj),float(ictitem(jj))/float(ictdata)*100., &
           cobit(isql)
  enddo
  print*,' Global binary OR of all bitmaps :'
  do jj=idsta,idevt
    isql=isqlloc(jj)
    print '(a,'' : '',b32.32)',cobit(isql),iorall(jj)
  enddo
  print*,' Occurences of datum status bit combinations : (pas,blk,act,rej)'
  do jj=0,15
    print '(b4.4,'' : '',i9)',jj,ictstat(jj)
  enddo
endif
       ! Sort the t.p.i hard statistics classes before printing
       ! using the insertion sort method to have keys in ascending order.

print*,'----------------------------------------------------------'
print*,'number of (type,param,instrument) classes=',inbtpi
do jj=1,inbtpi
  ityp=itpi(jj,idxtyp)
  ipar=itpi(jj,idxpar)
  if (iins<99999) then
    iins=itpi(jj,idxins)
  else
    iins=0
  endif
  zkeytpi(jj)=float(ityp)*100000.+float(ipar)+float(iins)*.00001
  idxtpi(jj)=jj
enddo

! Sorting loop: for each jj, insert it at the right place in the [1..jj-1] set.
if (inbtpi>1) then
  do jj=2,inbtpi
    do jk=1,jj
      if (zkeytpi(idxtpi(jk))>=zkeytpi(idxtpi(jj))) exit
    enddo
    ! here jk is the index before which to insert item jj
    if (jk<jj) then
      do jl=jj-1,jk,-1                     ! shift set [jk..jj-1]
        idxtpi(jl+1)=idxtpi(jl)
      enddo
      idxtpi(jk)=jj                      ! move jj to jk
    endif
  enddo
endif

       ! Print hard statistics stratified against t.p.i class
       ! First, find the clear names of type, parameter and instrument

print*,'BEGIN TPI STATISTICS'
do jl=1,inbtpi
  jj=idxtpi(jl)
  ityp=itpi(jj,idxtyp)
  ipar=itpi(jj,idxpar)
  iins=itpi(jj,idxins)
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
  print*,'----------------------------------------------------------'
  print *,'Stats for TPI class : ',trim(ctyp),' / ', &
             cpar(1:len_trim(cpar)),' / ',trim(cins)
  print '(''                      codes=('',i4,i8,i11,'')'')',ityp,ipar,iins


        ! Print number of used/failed/blacklisted/passive data
        ! and whether they have high-resol and low-resol feedback data

  print*,'                  total       used    failed  blacklisted  ', &
         'passive  varQC-rej'
  print '(''        total:'',6(1x,i9))',icttpi(jj,inumb), &
      icttpi(jj,iuse),icttpi(jj,ifai),icttpi(jj,iblk),icttpi(jj,ipas), &
      icttpi(jj,ivqc)
  print '(''has hires fbk:'',6(1x,i9))',icttpi(jj,ifbkhr), &
    icttpi(jj,iusehr),icttpi(jj,ifaihr),icttpi(jj,iblkhr),icttpi(jj,ipashr), &
    icttpi(jj,ivqchr)
  print '(''has lores fbk:'',2(1x,i9))',icttpi(jj,ifbklr),icttpi(jj,iuselr)


          ! Print statistics of fg and an departures
          ! First for all obs that have hi-resol feedback,
          ! Then only for the used ones

  if (icttpi(jj,ifbkhr)>0) then
    print*,'departures      min            max            avg            rms'
    do jk=idxomb,idxoma
      if (jk==idxomb) ctit='   all o-b:'
      if (jk==idxoma) ctit='   all o-a:'
      zpophr=float(icttpi(jj,inumb))
      print '(a10,4(g14.3,1x))',ctit,  &
          ztpista(jj,jk,idxmin),            &
          ztpista(jj,jk,idxmax),            &
          ztpista(jj,jk,idxavg)/zpophr,     &
          sqrt(ztpista(jj,jk,idxrms)/zpophr)
    enddo
    if (icttpi(jj,iusehr)>0) then
      do jk=idxomb,idxoma
        if (jk==idxomb) ctit='used o-b:'
        if (jk==idxoma) ctit='used o-a:'
        zpopuse=float(icttpi(jj,iusehr))
        print '(a10,4(g14.3,1x))',ctit,  &
            ztpistuse(jj,jk,idxmin),          &
            ztpistuse(jj,jk,idxmax),          &
            ztpistuse(jj,jk,idxavg)/zpopuse,  &
            sqrt(ztpistuse(jj,jk,idxrms)/zpopuse)
      enddo
    endif
  endif
enddo
print*,'END TPI STATISTICS'

return
end
 
