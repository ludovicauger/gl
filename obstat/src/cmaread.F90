subroutine cmaread(kfbHandle)

!     Read data from preloaded robsar array
!                                F. Bouttier CNRM Nov 2000
!     Global variables
use globvar
use stathard
use obsdata
implicit none

!     Dummy arguments
integer, intent(in) :: kfbHandle

!     Local variables
integer k1,k2,k3,iret,jc,jj,jbod,iadd,idx,ipos,ia
integer ilenrobs,ilenrep,inbrep,inbvar,ilenhead,ilenbody,isatid
real zreptyp,zreplat,zreplon,zreptim,zrepday,zrepflg,zrepsta,zrepevt,zrepblk
real zdtyp,zdpre,zdval,zfgdp,zandp,zober,zfger,zdsta,zdflg,zdevt
real zinst,zretr,zinstrum
real zhhmmss,zsec,zmin,ztime
real :: rpi=3.14159265358979
character(len=8) :: cstatid
real(kind=8) :: zr8,zindef
integer :: inbytes=8   ! bytes per kind-8 reals (assumed)

! start timer
call system_clock(k1,k2,k3)
if (k3/=0) then
  ztime=float(k1)/float(k2)
else
  ztime=0.
endif
ztprev=ztime

! Diagnose file position
if (iverb>1) then
  call pbseek(iunit,0,1,iret)
  if(iret<0) call abor1('cmaread: error pbseek when getting file position')
  print*,'cmaread: initial file position is ',iret/inbytes
  ipos=iret/inbytes
endif

!     Read CMA data into robsar (used as a buffer array)

! Read a chunk of CMA data, ensuring at least one full report is read
loopread : do
  call pbread2(iunit,robsar,inbytes*nrobsdim,iret)
  if (iret<0) call abor1('cmaread: i/o error on CMA read')
  if (iret<inbytes*nrobsdim) then
    print*,'cmaread: chunk read has hit EOF'
    lendfile=.true.
  endif
  ilenrobs=iret/inbytes
  if ((iverb>1).or.lendfile) print*,'cmaread: ',ilenrobs,'words read in buffer'
  ilenrep=robsar(1) ! length of 1st report (ncmrln)
  if (ilenrep<ilenrobs) exit loopread ! ok, here is one full report
  nrobsdim=nrobsdim*2
  print*,'cmaread: enlarging robsar to ',nrobsdim
  deallocate(robsar)
  allocate(robsar(nrobsdim))
enddo loopread
if (iverb>1) then
  call pbseek(iunit,0,1,iret)
  if(iret<0) call abor1('cmaread: error pbseek when getting file position')
  print*,'cmaread: after pbread, file position is ',iret/inbytes
endif

! stop timer
call system_clock(k1,k2,k3)
if (k3/=0) then
  ztime=float(k1)/float(k2)
else
  ztime=0.
endif
if (ztime<ztprev) ztime=ztime+float(k3)/float(k2)
timread=timread+ztime-ztprev
ztprev=ztime

! Scan the chunk to count obs and usable length
inbrep=0
nbdata=0
iadd=0
looprobs : do
  ilenrep=robsar(iadd+1) ! length of report (ncmrln)
  if(iverb>3) print*,'cmaread: scan fileaddress,lenrep=',ipos+iadd,ilenrep
  if((ilenrep<=0).or.(ilenrep>ilenrobs)) &
                   call abor1('cmaread: Error - illegal report length')
  if ((iadd+ilenrep)>ilenrobs) then
    if(lendfile) call abor1('cmaread: error, one report spans EOF.')
    !This report is truncated: rewind file to start of report and stop scanning
    call pbseek(iunit,-(ilenrobs-iadd)*inbytes,1,iret)
    if(iret<0) call abor1('cmaread: error pbseek when backtracking')
    if(iverb>3) print*,'cmaread: new file position is ',iret/inbytes
    exit looprobs
  endif
  ! This report is complete, count it in
  inbrep=inbrep+1
  nbdata=nbdata+robsar(iadd+22)   ! number of body entries  (ncmnlv)
  iadd=iadd+ilenrep
  if (iadd==ilenrobs) exit looprobs  !lucky exit, report is flush with buffer
  if (ictrep+inbrep==ntotrep) exit looprobs  !lucky exit, end of CMA
enddo looprobs
if (iverb>0) print*,'cmaread: buffer contains ',inbrep,' reports and ', &
                                                nbdata,' items'

! Prepare zfbk array
if (.not.allocated(zfbk)) allocate (zfbk(nfbkdim,nbfbk))
if (.not.allocated(zstid)) allocate (zstid(nfbkdim))
zfbk(:,:)=rindef
zstid(:)=' '  ! security
if (nbdata>nfbkdim) then   ! Need to reallocate zfbk
  nfbkdim=nbdata*2
  print*,'cmaread: enlarging zfbk/zstid to ',nfbkdim
  deallocate(zfbk)
  deallocate(zstid)
  allocate(zfbk(nfbkdim,nbfbk))
  allocate(zstid(nfbkdim))
  zfbk(:,:)=rindef
  zstid(:)=' '  ! security
endif

!    Extract valid items from robsar CMA array into zfbk array

iadd=0
idx=0
if(iverb>2) print*,'cmaread: second CMA scan'
do jj=1,inbrep
  ilenrep=robsar(iadd+1)  ! length of report (ncmrln)
  inbvar=robsar(iadd+22)   ! number of body entries  (ncmnlv)
  ilenhead=robsar(iadd+3)  ! length of header  (ncmhln)
  ilenbody=robsar(iadd+9)   ! length of body   (ncmbln)

  ! extract and remember header info
  zreptyp=real(ibits(int(robsar(iadd+19)),0,10)) ! obstype   (ncmoch)
  zinst=real(ibits(int(robsar(iadd+19)),10,10)) ! instrument  table 658
  zretr=real(ibits(int(robsar(iadd+19)),20,6))  ! retrieval type table 659
  zreplat=robsar(iadd+37) ! latitude  (ncmlat)
  zreplon=robsar(iadd+38) ! longitude (ncmlon)
  zhhmmss=robsar(iadd+21) ! hhmmss time (ncmetm)
  zrepday=robsar(iadd+20) ! yyyymmdd day (ncmdat)
  zrepflg=robsar(iadd+23) ! report flags (ncmrfl)
  zrepsta=robsar(iadd+24) ! report status (ncmrst)
  zrepevt=robsar(iadd+25) ! report events (ncmevt)
  zrepblk=robsar(iadd+26) ! report blacklist events (ncmrble)
  if(zreptyp==rindef) call abor1('cmaread: Error, undefined report code type')
  if(zreplat==rindef) call abor1('cmaread: Error, undefined report latitude')
  if(zreplon==rindef) call abor1('cmaread: Error, undefined report longitude')
  if(zhhmmss==rindef) call abor1('cmaread: Error, undefined report time')
  if(zrepday==rindef) call abor1('cmaread: Error, undefined report date')

  ! Extract station ID string
  do jc=1,8
    cstatid(jc:jc)=char(int(robsar(iadd+29+jc-1))) ! station ID (ncmsid1..8)
  enddo
  if(iverb>2) print*,'cmaread: cstatid= #',cstatid,'#'
  ! convert lat/lon into degrees, time into decimal hours
  zreplat=zreplat*180./rpi
  zreplon=zreplon*180./rpi
  zsec=mod(zhhmmss,100.)
  zmin=(mod(zhhmmss,10000.)-zsec)/100.
  zreptim=float(int(zhhmmss/10000.))+zmin/60.+zsec/3600.

  ! Generate composite instrument number
  zinstrum=99999.  ! this value means 'no instrument'
  select case(int(zreptyp))
    case(8)    ! ERS: sat ID
      read(cstatid,fmt='(i8)',err=995) isatid
      zinstrum=float(isatid)
    case(86)    ! SATEM: sat ID
      read(cstatid,fmt='(i8)',err=995) isatid
      zinstrum=float(isatid)
    case(88)    ! SATOB: sat ID and method (1=IR 2=vis 3=VW)
      read(cstatid,fmt='(i8)',err=995) isatid
      zinstrum=float(isatid*10)+zretr
    case(89)    ! SATOBHD: sat ID (1=IR 2=vis 3=VW)
      read(cstatid,fmt='(i8)',err=995) isatid
      zinstrum=float(isatid*10)+zretr
    case(211)   ! RTOVS: sat ID and cloudiness (1=clear 2=part 3=cloudy)
      read(cstatid,fmt='(i8)',err=995) isatid
      zinstrum=float(isatid*10)+zretr
  end select

  if(iverb>2) print*,'cmaread: zreptyp,zreplat,zreplon,zhhmmss,zrepday=', &
                               zreptyp,zreplat,zreplon,zhhmmss,zrepday
  if(iverb>2) print*,'cmaread: zinst,zretr=',zinst,zretr

  do jbod=1,inbvar
    ia=iadd+ilenhead+(jbod-1)*ilenbody
    ! Scan body entries
    zdtyp=robsar(ia+1)   ! parameter code (ncmvnm)
    zdpre=robsar(ia+9)   ! vertical coordinate (ncmppp)
    if(isatid==206) zdpre=robsar(ia+9)-27.   ! special AMSU indexing (28 to 42)
    zdval=robsar(ia+11)   ! observed value (ncmvar)
    zfgdp=robsar(ia+13)   ! obs minus background (ncmomf)
    zandp=robsar(ia+12)   ! obs minus analysis   (ncmomn)
    zober=robsar(ia+15)  ! observation error    (ncmoer)
    zfger=robsar(ia+18)  ! background error     (ncmfge)
    zdsta=robsar(ia+5)   ! datum status (ncmdsta)
    zdflg=robsar(ia+4)   ! datum flags (ncmflg)
    zdevt=robsar(ia+6)   ! datum events (ncmdev1)
    if(iverb>2) print*,'cmaread: zdtyp,zdpre,zdval,zfgdp,zdsta=', &
                                 zdtyp,zdpre,zdval,zfgdp,zdsta
    ! skip undefined variables
    if ((zdtyp==rindef).or.(zdval==rindef)) cycle   

    ! rectify vertical coordinate for some special obstypes
    if(zreptyp==86.) zdpre=jbod  ! satem-7 layers -> layer index
    ! RTOVS= mixture of 4 satem-dz and 27 Tb (correctly indexed by zdpre)
    if((zreptyp==211.).and.(zdtyp==57.)) zdpre=jbod  ! satem-4 layers

    ! Load data into zfbk array
    idx=idx+1
    if (idx>nbdata) call abor1('cmaread: internal zfbk indexing error.')
    zfbk(idx,irtyp)=zreptyp
    zfbk(idx,idtyp)=zdtyp
    zfbk(idx,irins)=zinstrum
    zfbk(idx,irlat)=zreplat
    zfbk(idx,irlon)=zreplon
    zfbk(idx,idpre)=zdpre   ! might be undefined
    zfbk(idx,irtim)=zreptim
    zfbk(idx,idval)=zdval
    zfbk(idx,ifgdp)=zfgdp
    zfbk(idx,iandp)=zandp
    zfbk(idx,iober)=zober
    zfbk(idx,ifger)=zfger
    zfbk(idx,il1dp)=robsar(ia+25) ! might be undefined
    zfbk(idx,ih1dp)=robsar(ia+27) ! might be undefined
    zfbk(idx,il2dp)=robsar(ia+29) ! might be undefined
                                  ! h2dp is 31, l3dp is 33 (not used)
    zfbk(idx,ipbgr)=robsar(ia+19)
    zfbk(idx,ipval)=robsar(ia+20)
    zfbk(idx,idsta)=real(ishft(int(zdsta),1))
    zfbk(idx,irsta)=zrepsta ! ditto
    zfbk(idx,irevt)=zrepevt ! ditto
    zfbk(idx,irspe)=0.  ! not supported yet
    zfbk(idx,idflg)=zdflg
    zfbk(idx,idevt)=zdevt
    zfbk(idx,ibcor)=0.  ! not supported yet
    zfbk(idx,idate)=zrepday
    zstid(idx)=cstatid
  enddo
  iadd=iadd+ilenrep
  if ((iadd<=0).or.(iadd>ilenrobs)) &
    call abor1('cmaread: internal robsar indexing error.')
  if (iverb>1) print*,'cmaread: processed report containing ',inbvar,' items'
enddo

if(iverb>2) print*,'cmaread: final index=',iadd,' size(robsar)=',size(robsar)
if(iverb>2) print*,'cmaread: number of items found=',idx,' expected=',nfbkdim
nbdata=idx

ictchunk=ictchunk+1    ! number of decoded chunks
ictrep=ictrep+inbrep   ! number of decoded chunks
ictdata=ictdata+nbdata ! total number of decoded data
! logfile: iverb=0 -> print rarely.  =1 -> print often.  >1 -> print always
if (iverb==0) then
  if (mod(ictchunk,100)==0) &
    print '(''cmaread:got '',i6,'' data, total data/reports/chunks='',3i9)' &
          ,nbdata,ictdata,ictrep,ictchunk
else
  if ((iverb>1).or.(mod(ictchunk,10)==0)) &
    print '(''cmaread:got '',i6,'' data, total data/reports/chunks='',3i9)' &
          ,nbdata,ictdata,ictrep,ictchunk
endif

! stop timer
call system_clock(k1,k2,k3)
if (k3/=0) then
  ztime=float(k1)/float(k2)
else
  ztime=0.
endif
if (ztime<ztprev) ztime=ztime+float(k3)/float(k2)
timdeco=timdeco+ztime-ztprev

if (ictrep==ntotrep) then
  print*,'cmaread: terminating CMA scan on number of reports=',ictrep
  lendfile=.true.
endif
if(iverb==5) call abor1('cmaread: iverb=5, stopping to avoid huge printout.')

return
995 call abor1('cmaread error: a satellite ID is non-numeric:'//cstatid)
end
