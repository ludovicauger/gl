subroutine odbread(ifbHandle)

!     Read data from an already opened ODB
!     return useful values for processing.

!                                F. Bouttier ECMWF Sept 1999

!     Global variables
use globvar
use odb
use bufrcodes
use obsdata
implicit none

!     Arguments
integer, intent(in) :: ifbHandle   ! ODB handle
!     Local variables
integer inbytes,inwords,jidx       ! bufr stuff
integer k1,k2,k3,jj
integer iret              ! return codes of subroutines
integer nrows,ncols,icodtyp,isatid
real(8), allocatable :: odbdata(:,:)
real :: rpi=3.1415926536
real ztime,zhms,zmin,zsec
real zinst,zsensor,zcloud,zmethod,zsatid
character ctyp*50,cstatid*8

print*,'odbread:ifbHandle=',ifbHandle

! start timer
call system_clock(k1,k2,k3)
ztime=0. ; if (k3/=0) ztime=float(k1)/float(k2)
ztprev=ztime

!      Load the ODB data into a big array
iret = ODB_select(ifbHandle,'obstatview', nrows, ncols)
print *,'odbread:nrows=',nrows
allocate(odbdata(nrows,0:ncols))
iret = ODB_get(ifbHandle,'obstatview', odbdata, nrows)
iret = ODB_cancel(ifbHandle,'obstatview')
iret = ODB_close(ifbHandle)

do jj=1,5
  print*,'odbread:',jj,odbdata(jj,1:)
enddo

! check zfbk allocation state
!if (.not.allocated(zfbk)) allocate (zfbk(nfbkdim,nbfbk))
if (allocated(zfbk)) deallocate (zfbk)
allocate(zfbk(nrows,nbfbk))
nfbkdim=nrows
nbdata=nrows

zfbk(:,:)=rindef   ! security

!     Convert ODB extract into zfbk interface array

do jj=1,nbdata

  !convert time from hhmmss to decimal hours
  if (odbdata(jj,7)==rindef) call abor1('odbread error - undefined time')
  zhms=odbdata(jj,7)    !time
  zsec=mod(zhms,100.)
  zmin=(mod(zhms,10000.)-zsec)/100.
  odbdata(jj,7)=float(int(zhms/10000.))+zmin/60.+zsec/3600.

  ! convert lat/lon from radians to degrees
  if (odbdata(jj,4)==rindef) call abor1('odbread error - undefined lat')
  if (odbdata(jj,5)==rindef) call abor1('odbread error - undefined lon')
  odbdata(jj,4:5)=odbdata(jj,4:5)*180./rpi

  !generate the composite intrument code
  icodtyp=int(odbdata(jj,1))
  cstatid=transfer(odbdata(jj,24),cstatid)
  if ((icodtyp==88).or.(icodtyp==122).or.(icodtyp==210).or.(icodtyp==215))then
    read(cstatid,'(i8)') isatid ; zsatid=float(isatid)   ! satellite ID number
    if (icodtyp==212) then  ! for TOVS/RTOVS
      zcloud=0.
      zinst=100.*zsatid+zcloud
    elseif (icodtyp==210) then   ! 1C radiances
      zsensor=99.  ! should be view item 'sensor' with value 0.1.3 or 4
      zinst=100.*zsatid+zsensor
    elseif ((icodtyp==122).or.(icodtyp==215).or.(icodtyp==200)) then
      zinst=zsatid    ! for scat, ssm/i and satem.
    elseif (icodtyp==88) then    ! satobs
      zmethod=9.  ! should be obschar.retrtype with value 1,2,or 3
      zinst=10.*zsatid+zmethod
    endif
    !  print*,'#DBUG# codtyp=',icodtyp,' inst=',zinst
    !print*,'codtyp=',icodtyp,'inst=',odbdata(jj,3), &
    !    'sensor=',transfer(odbdata(jj,21),jj), &
    !    'satid=',isatid
  else
    zinst=99999.  ! Default value means 'no instrument'.
  endif
  odbdata(jj,3)=zinst

enddo


zfbk(1:nbdata,irtyp)=odbdata(1:nbdata,1)    !obschar.codetype
zfbk(1:nbdata,idtyp)=odbdata(1:nbdata,2)   !varno
zfbk(1:nbdata,irins)=odbdata(1:nbdata,3)   !see above
zfbk(1:nbdata,irlat)=odbdata(1:nbdata,4)   !lat (deg)
zfbk(1:nbdata,irlon)=odbdata(1:nbdata,5)   !lon (deg)
zfbk(1:nbdata,idpre)=odbdata(1:nbdata,6)   !press
zfbk(1:nbdata,irtim)=odbdata(1:nbdata,7)   !time in decimal hours
zfbk(1:nbdata,idval)=odbdata(1:nbdata,8)   !obsvalue
zfbk(1:nbdata,ifgdp)=odbdata(1:nbdata,9)   !fg_depar
zfbk(1:nbdata,iandp)=odbdata(1:nbdata,10)   !an_depar
zfbk(1:nbdata,iober)=odbdata(1:nbdata,11)   !obs_error
zfbk(1:nbdata,ifger)=odbdata(1:nbdata,12)   !fg_error
zfbk(1:nbdata,il1dp)=odbdata(1:nbdata,13)   !lores[1]
zfbk(1:nbdata,ih1dp)=odbdata(1:nbdata,14)   !hires[1]
zfbk(1:nbdata,il2dp)=odbdata(1:nbdata,15)   !lores[2]
zfbk(1:nbdata,ipbgr)=odbdata(1:nbdata,16)   !fg_check[1]
zfbk(1:nbdata,ipval)=odbdata(1:nbdata,17)   !fg_check[2]
zfbk(1:nbdata,idsta)=real(ishft(int(odbdata(1:nbdata,18)),1)) !status@body
zfbk(1:nbdata,irsta)=real(ishft(int(odbdata(1:nbdata,19)),1)) !status@hdr
zfbk(1:nbdata,irevt)=real(ishft(int(odbdata(1:nbdata,20)),1)) !event1@hdr
zfbk(1:nbdata,irspe)=0.
zfbk(1:nbdata,idflg)=real(ishft(int(odbdata(1:nbdata,22)),1)) !anflag
zfbk(1:nbdata,idevt)=real(ishft(int(odbdata(1:nbdata,23)),1)) !event1@body
zfbk(1:nbdata,idspe)=0.
zfbk(1:nbdata,ibcor)=odbdata(1:nbdata,25)   !biascorr
deallocate(odbdata)

!call prtobs(zfbk,nbdata,nfbkdim,nbfbk)
!stop

! stop timer
call system_clock(k1,k2,k3)
ztime=0. ; if (k3/=0) ztime=float(k1)/float(k2)
if (ztime<ztprev) ztime=ztime+float(k3)/float(k2)
ztburd=ztburd+ztime-ztprev

return
end
