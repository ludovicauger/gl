subroutine buread(ifbHandle)

!     Read data from an already opened BUFR feedback file
!     decode it, parse it and return useful values for processing.
!     If the decoding fails, abort directly (it should never happen !).
!     If the parsing fails (sub buxtract), print diagnostics before aborting.
!     If there is more than one subset some packing needs to be done.

!                                F. Bouttier ECMWF July 1998

!     Global variables
use globvar
use bufrvar
use bufrcodes
use obsdata
use stathard
implicit none

!     Arguments
integer, intent(in) :: ifbHandle   ! feedback file handle
!     Local variables
integer inbytes,inwords,jidx       ! bufr stuff
integer isubtyp   ! obs bufr type/subtype (available before decoding)
integer iret              ! return codes of subroutines
integer k1,k2,k3,jk,iverb_orig
real ztime
character ctyp*50
character*3 cerr          ! string to hold error code

integer, allocatable :: ibuf(:,:)      ! buffer array used to pack subsets
real,    allocatable :: zbuf(:,:)      ! buffer array used to pack subsets
character(len=10), allocatable :: chbufstid(:)
integer nfbkdimold               ! to remember size of zbuf
integer nbset            ! number of subsets
integer idxset            ! set offset or zero

! start timer
if (k3/=0) then
  ztime=float(k1)/float(k2)
else
  ztime=0.
endif
ztprev=ztime

!      Read the BUFR product, increasing buffer size as required

do
  if (.not.allocated(ibufrProduct)) &
    call abor1('ERROR buread: ibufrProduct was not allocated')
  call pbbufr(ifbHandle,ibufrProduct,jbytpw*size(ibufrProduct),inbytes,iret)
  write(cerr,'(a3)') iret
  if (iret==0) exit
  if (iret==-1) then
    lendfile=.true.
    return
  endif
  if (iret==-2) call abor1('buread:Error pbbufr: error in file')
  if (iret==-3) then
    ibufrProdsize=2*ibufrProdsize
    if (ibufrProdsize>jmaxsize) &
         call abor1('buread:Error buread: not enough memory for ibufrProduct')
    print*,'buread:pbbufr: enlarging ibufrProdsize to ',ibufrProdsize
    deallocate(ibufrProduct)
    allocate(ibufrProduct(ibufrProdsize))
    cycle
  endif
  call abor1('Error pbbufr: abnormal error code='//cerr)
enddo
inwords=inbytes/jbytpw+1
if (iverb>2) &
   print*,'read bufr product, size: ',inbytes,' bytes, ',inwords,' words'

!    Decode a set of bufr reports.

call bus012(inwords,ibufrProduct,isecsup,isec0,isec1,isec2,iret)
if (iret/=0) call abor1('Error bus012: nonzero return code')
isubtyp=isec1(7)
ictchunk=ictchunk+1

! Informative printout - would be much better with a hash-table !
if (iverb>1) then
  ctyp='??? '
  do jk=1,size(isubtypcode,dim=1)
    if (isubtypcode(jk,ndatabase)==isubtyp) ctyp=csubtypname(jk)
  enddo
  print '(''buread: subtyp='',i4,2x,a)',isubtyp,trim(ctyp)
endif

ielem=jelem
! previously  if (isecsup(6)>1) ielem=min(jwork/isecsup(6),jelem)    ! ????
if (isecsup(6)>1) ielem=kvals/isecsup(6)
if(ielem > kelem) ielem=kelem
call bufrex(inwords,ibufrProduct,isecsup,isec0,isec1,isec2,isec3,isec4, &
            ielem,cnames,cunits,jvals,values64,cEntries,iret)
write(cerr,'(a3)') iret
if (iret/=0) print*,'buread: bufrex error return code=',iret
if (iret/=0) call abor1('buread:Error bufrex: return code='//cerr) 


call busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)
if (iret/=0) call abor1('Error busel: nonzero return code')
if ((iverb>3).and.(iverb/=7)) call buprtdebug          ! for debugging only

! Prepare for subset packing
nbset=isec3(3)
idxset=0
if (.not.allocated(rfbk)) allocate (rfbk(nfbkdim,nbfbk_real))
if (.not.allocated(mfbk)) allocate (mfbk(nfbkdim,nbfbk_real+1:nbfbk_real+nbfbk_int))
if (.not.allocated(chstid)) allocate (chstid(nfbkdim))
mfbk(:,:)=nindef
rfbk(:,:)=rindef
chstid(:)=' '  ! security

! stop timer
call system_clock(k1,k2,k3)
if (k3/=0) then
  ztime=float(k1)/float(k2)
else
  ztime=0.
endif
ztprev=ztime

if (ztime<ztprev) ztime=ztime+float(k3)/float(k2)
timread=timread+ztime-ztprev

!    Decode items in the set using Box method.

nbdata=0

loopsubsets : do jidx=1,nbset             ! Loop to expand subsets in product

  ! start timer
  call system_clock(k1,k2,k3)
  if (k3/=0) then
    ztime=float(k1)/float(k2)
  else
    ztime=0.
  endif
  ztprev=ztime

  if ((nbset>1).and.(iverb>1)) &
     print*,'buread: subset no.',jidx,' out of ',nbset
  call bubox(jidx,isecsup,ielem,ktdexp,cnames,cunits,jvals,values64, &
             ibox,iapp,ilen,iboxr,vals64,cboxn,cboxu,iret)
  write(cerr,'(a3)') iret
  if (iret/=0) then
    !call abor1('Error bubox: return code='//cerr)
    print*,'buread: WARNING skipping product, bubox failure code=',iret
    if (iret==47) then
      ! no timing in this rare case
      !if (iverb>1) print*,'buread:Using Paddy'' fix pbubox'
      !call pbubox(jidx,isecsup,ielem,ktdexp,cnames,cunits,jvals,values, &
                  !ibox,iapp,ilen,iboxr,vals,0.,120000.,0,1,0.,iret)
      !if (iret/=0) call abor1('buread:Error pbubox failed')
    endif
  else

    vals=vals64

    ! stop timer
    call system_clock(k1,k2,k3)
    if (k3/=0) then
      ztime=float(k1)/float(k2)
    else
      ztime=0.
    endif
    if (ztime<ztprev) ztime=ztime+float(k3)/float(k2)
    timread=timread+ztime-ztprev

     ! Transfer of iboxr/vals to 2-D arrays:
     ! The clean, but expensive way is to reshape iboxr/vals into 2D arrays.
     ! A cheaper, but still too expensive way is to replace the reshape by
     ! explicit transfers in do loops.
     ! The fastest (and ugly) method is to pretend 1-D arrays are 2-D in the  
     ! interface to buxtract, as done below.

!    Parse the box contents and put results into module obsdata.

    if (iverb>3) print*,'buread: call buxtract ilen,iapp,ibox=',ilen,iapp,ibox
    call buxtract(isubtyp,iboxr,vals,ilen,iapp,ibox,iret)
    if ((iverb>4).and.(iverb/=7)) &
         call abor1('buread: abort to avoid huge output (iverb>4)')
    if (iret>0) then
      print*,'buread:buxtract returns informative code=',iret
      iverb_orig=iverb
      iverb=3     ! activate trace and redo the problematic obs
      call buxtract(isubtyp,iboxr,vals,ilen,iapp,ibox,iret)
      iverb=iverb_orig
      call abor1('buread:buxtract requested soft abort, see file prtbox')
    endif
  endif

  ! now the data must be loaded into mfbk/rfbk at lines idxset+1:idxset+nbmess
  if (nbmess>0) then
    if (iverb>1) print*,'buread: got data to pack nb=',nbmess,' idxset=',idxset
    ! Enlarge mfbk/rfbk if necessary
    if (idxset+nbmess>nfbkdim) then
      nfbkdimold=nfbkdim
      nfbkdim=2*(idxset+nbmess)+1
      if (nfbkdim>jmaxsize) &
               call abor1('buread:Error buread: not enough memory for mfbk/rfbk')
      print*,'buread: enlarging mfbk/rfbk to nfbkdim=',nfbkdim
      ! Be careful to save any previous sets, before deallocating mfbk/rfbk
      if (idxset>0) then
        allocate(zbuf(nfbkdimold,nbfbk_real))   ! carbon copy of rfbk
        allocate(ibuf(nfbkdimold,nbfbk_real+1:nbfbk_real+nbfbk_int))  ! carbon copy of mfbk
        allocate(chbufstid(nfbkdimold))                ! carbon copy of chstid
        ibuf(:,:)=nindef
        zbuf(:,:)=rindef
        chbufstid(:)=' '
        zbuf(:,:)=rfbk(:,:)
        ibuf(:,:)=mfbk(:,:)
        chbufstid(:)=chstid(:)
      endif
      if (allocated(rfbk)) deallocate(rfbk)
      if (allocated(mfbk)) deallocate(mfbk)
      if (allocated(chstid)) deallocate(chstid)
      allocate (rfbk(nfbkdim,nbfbk_real))
      allocate (mfbk(nfbkdim,nbfbk_real+1:nbfbk_real+nbfbk_int))
      allocate (chstid(nfbkdim))
      rfbk(:,:)=rindef
      mfbk(:,:)=nindef
      chstid(:)=' '
      ! Restore previous sets if any
      if (idxset>0) then
        rfbk(1:nfbkdimold,:)=zbuf(1:nfbkdimold,:)
        mfbk(1:nfbkdimold,:)=ibuf(1:nfbkdimold,:)
        chstid(1:nfbkdimold)=chbufstid(1:nfbkdimold)
        deallocate(zbuf)                   ! release zbuf now
        deallocate(ibuf)                   ! release ibuf now
        deallocate(chbufstid)
      endif
    endif
    ! Now load the new data
    if (iverb>1)print*,'buread: storing data at indices=',idxset+1,idxset+nbmess
    mfbk(idxset+1:idxset+nbmess,:)=mfbmess(1:nbmess,:)
    rfbk(idxset+1:idxset+nbmess,:)=rfbmess(1:nbmess,:)
    chstid(idxset+1:idxset+nbmess)=chstidmess(1:nbmess)
    idxset=idxset+nbmess
    nbdata=idxset
  endif

enddo loopsubsets

return
end

