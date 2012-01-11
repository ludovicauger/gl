!----------------------------------------------------------------------
subroutine bucoord(ireptyp,icode,zval,ilen,iapp,zverco,idxdat,nbmess, &
                   ioffset,iret)

!  Scan the report and try to affect a vertical coordinate to each datum.
!  Delete useless pressure data afterwards.
!  Useful pressure data coordinate is height.
!  Satellite data coordinate is data index i.e. channel number.

!                             F. Bouttier ECMWF July 98

use globvar
implicit none

integer, intent(in)  :: ilen,iapp
integer, intent(in)  :: icode(ilen,iapp)   ! bufr box of codes
real,    intent(in)  ::  zval(ilen,iapp)   ! bufr box of values
integer, intent(in)  :: ireptyp            ! RDB subtype of data
integer, intent(inout) :: idxdat(ilen)     ! index of data
integer, intent(inout) :: nbmess           ! number of data within
real,    intent(out) :: zverco(ilen)       ! vert coordinate of each datum
integer, intent(in) :: ioffset          ! offset of data (for Tb index)
integer, intent(inout) :: iret             ! return code

real zpress,zheight,zpp
integer jj,jk,ico,ipco
integer iTb,iDz,iPwc

zverco(:)=rindef

!        Special case of surface data (synop/dribu/paob)
!        ps and z are vertical coordinate of each other
!        (ps is sometimes used so we do not delete it)

if ( any(ireptyp==(/1,3,9,11,13,19,21,140,164/)) ) then
  zpress=rindef
  zheight=rindef
  do jj=1,nbmess
    ico=icode(idxdat(jj),1)
    if ((ico==7004).or.(ico==10051))  zpress=zval(idxdat(jj),1)
    if (ico==10195) zheight=zval(idxdat(jj),1)
  enddo
  if (zpress==rindef) then
    iret=iret+1
    print*,'bucoord exception: ps missing in synop, dribu or paob'
  endif
  if (iverb>3) print*,'bucoord trace: zpress,zheight=',zpress,zheight
  jj=0
  jk=0
  do
    jj=jj+1
    jk=jk+1
    ico=icode(idxdat(jk),1)
    !!if ((ico==7004).or.(ico==10051)) then
    if ((ico==7004 .and. ireptyp/=140).or.(ico==10051)) then
      if (zheight/=rindef) then
        zverco(jj)=zheight
      else                      ! delete pressure datum if height not known
        jj=jj-1
        cycle
      endif
    else
      zverco(jj)=zpress
    endif
    idxdat(jj)=idxdat(jk)
    if (jk>=nbmess) exit
  enddo
  nbmess=jj

!      Special case of satellite data:
!      Coordinate is set to channel index for radiances
!      Otherwise to zero.

! SCAT data has no coordinate
elseif (any(ireptyp==(/122,136,137,139,302/) )) then
  zverco(:)=0.

! SSM/I or TRMM or ATOVS or GEOS data : 
!                     Tb coordinate is channel index = offset wrt 1st Tb
!                     one-offs (TPW, ql, wind...) coordinate is zero
elseif (any(ireptyp==(/127,255,54,55,57,89,189,240,129,59/) )) then
  do jj=1,nbmess
    ico=icode(idxdat(jj),1)
    if (ico==12062) then
      zverco(jj)=float(idxdat(jj)-ioffset)
    elseif (ico==12063) then
      zverco(jj)=zval(idxdat(jj)-ioffset,1)
    else
      zverco(jj)=0.
    endif
  enddo

! RTOVS/TOVS data : Tb coordinate is channel index = offset wrt 1st Tb
!   1DVar retrieved products (dz,PWC) have data index for coordinate
!        i.e. 1DVar geometry is not known.
!   unknown parameters are skipped.
elseif ((ireptyp==53).or.(ireptyp==51)) then   
  jk=0
  jj=0               ! we copy from index jk to index jj
  iTb=0
  iDz=0
  iPwc=0    ! counters of Dz and PWC
  do
    jk=jk+1              
    ico=icode(idxdat(jk),1)
    if (ico==12062) then
      jj=jj+1
      iTb=iTb+1
      zverco(jj)=float(idxdat(jk)-ioffset)
      idxdat(jj)=idxdat(jk)
    elseif (ico==10195) then
      jj=jj+1
      iDz=iDz+1
      zverco(jj)=float(iDz)
      idxdat(jj)=idxdat(jk)
    elseif (ico==13016) then
      jj=jj+1
      iPwc=iPwc+1
      zverco(jj)=float(iPwc)
      idxdat(jj)=idxdat(jk)
    endif
    if (jk==nbmess) exit
  enddo
  nbmess=jj
  if (jj/=iTb+iDz+iPwc) call abor1('Error - bucoord tovs index mismatch')

! GPSRO data : Vertical coordinate is IMPACT PARAMETER, i.e. distance from
!   centre of Earth in metres
elseif (ireptyp==250) then   

  do jj=1,nbmess
    ico=icode(idxdat(jj),1)
    if (ico==15037) zverco(jj)=zval(idxdat(jj)-ioffset,1)
  enddo


!    General in-situ data:
!    Delete pressure data and use it as coordinate for subsequent data
!    (for layer data, use average of the 2 pressures that follow each other)

else  
  zpress=rindef
  zpp=rindef          ! previous pressure
  ico=nindef          ! previous code
  ipco=nindef         ! previous code
  jj=0
  jk=0
  do 
    jj=jj+1
    jk=jk+1
    ipco=ico
    ico=icode(idxdat(jk),1)
    if ((ico==7004).or.(ico==10004)) then
      zpp=zpress
      zpress=zval(idxdat(jk),1)   ! record pressure
      jj=jj-1                                  ! and delete it from idxdat list
      ! if the previous item was also pressure, this is a thickness
      if ( (zpp/=rindef).and.(zpress/=rindef).and. &
           ((ipco==7004).or.(ipco==10004)) ) zpress=(zpress+zpp)/2.
      cycle
    endif
    zverco(jj)=zpress
    idxdat(jj)=idxdat(jk)
    if (jk>=nbmess) exit
  enddo
  nbmess=jj
endif

! Reset SATEM data to have thickness index (if you comment out this code, it 
! will have the pressure of the layer top, which is cleaner, but the layer
! index is for y-axis labelling in the plotrms routine.)
if (ireptyp==65) then
  do jj=1,nbmess
    select case(nint(zverco(jj)/100.))
      case(850) ;  zverco(jj)=1.
      case(600) ;  zverco(jj)=2.
      case(400) ;  zverco(jj)=3.
      case(200) ;  zverco(jj)=4.
      case( 75) ;  zverco(jj)=5.
      case( 40) ;  zverco(jj)=6.
      case( 20) ;  zverco(jj)=7.
      case default ;  zverco(jj)=8.
    end select
  enddo
endif

if (iverb>3) then
  print*,'bucoord trace: new datum indices=',(idxdat(jj),jj=1,nbmess)
  print*,'bucoord trace: new datum codes=',(icode(idxdat(jj),1),jj=1,nbmess)
  print*,'bucoord trace: vertco=',(zverco(jj),jj=1,nbmess)
endif

return
end
