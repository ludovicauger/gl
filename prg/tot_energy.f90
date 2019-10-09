!HF 17/11 2014.
!Find difference between two ECMWF boundary fields, and compute total energy norm.
!The total energy norm is summed in the vertical, but averaged in the horizontal.

!Henrik Feddersen, 17 Nov 2014; revised 28 Feb 2017.

program tot_energy
use grib_api, only : grib_get,grib_get_size,grib_index_create, &
                     grib_index_get,grib_index_get_size, &
                     grib_index_select,grib_new_from_index,grib_release

implicit none

integer, parameter  :: mlev=200
integer             :: idx1, idx2, igrib1, igrib2, iret, istat, nlon, nlat, npts
integer             :: npv, npv2, nlev, nlev2, n, i, j, k, init, ilev
integer             :: levelsize
integer, dimension(:), allocatable :: levels

real, parameter                    :: cp=1004. !J/(K kg)
real, dimension(0:mlev)            :: ah, bh
real, dimension(2*mlev+2)          :: pv
real, dimension(:), allocatable    :: coslat
real, dimension(:), allocatable    :: z, z1, z2, zlnsp1, zlnsp2, phis, ps, zdiff, psdiff
real, dimension(:,:), allocatable  :: deltap

real  :: firstlat, lastlat, dlat, deg2rad, coslatsum, flat
real  :: phismin, phismax, phisave, zlnsp1min, zlnsp1max, zlnsp1ave
real  :: zlnsp2min, zlnsp2max, zlnsp2ave
real  :: ps1, ps2, psmean, zmean
real  :: deltaepotp, deltaepott, deltaekin, epot, ekin, etot, eref, scalepert

!Read reference norm that the perturbation should aim at
open(4,file='tot_energy_norm.in')
read(4,*)Eref
close(4)

!Create indices for file1 and file2
call grib_index_create(idx1,'file1','shortName,level,levtype')
call grib_index_create(idx2,'file2','shortName,level,levtype')

!Read orography
call grib_index_select(idx1,'shortName','z')
call grib_index_select(idx1,'level',1)
call grib_index_select(idx1,'levtype','ml')
call grib_new_from_index(idx1,igrib1,iret)
call grib_get(igrib1,'Ni',nlon,istat)
call grib_get(igrib1,'Nj',nlat,istat)
npts=nlon*nlat
write(*,903)nlon,nlat
allocate(coslat(nlat))
allocate(z(npts), z1(npts), z2(npts), zdiff(npts))
allocate(zlnsp1(npts), zlnsp2(npts))
allocate(phis(npts))
allocate(ps(npts), psdiff(npts))
allocate(deltap(npts,mlev))
call grib_get(igrib1,'values',phis,istat)
call grib_get(igrib1,'min',phismin)
call grib_get(igrib1,'max',phismax)
call grib_get(igrib1,'average',phisave)
write(*,904)phismin,phisave,phismax
903 format('nlon =',i4,'   nlat =',i4)
904 format('Orography: min/ave/max =',f8.1,' /',f8.1,' /',f8.1)

call grib_get(igrib1,'yFirst',firstlat,istat)
call grib_get(igrib1,'yLast',lastlat,istat)
call grib_get(igrib1,'DyInDegrees',dlat)
if (firstlat>lastlat) then
   dlat=-abs(dlat)
else
   dlat=abs(dlat)
endif
call grib_get_size(igrib1,'pv',npv,istat)
nlev=npv/2-1
print*,'nlev =',nlev
call grib_get(igrib1,'pv',pv)
do n=0,nlev
   ah(n)=pv(n+1)
   bh(n)=pv(n+nlev+2)
enddo
write(*,20)firstlat,lastlat,dlat
write(*,30)
do n=0,nlev
   write(*,31)n,ah(n),bh(n)
enddo
deg2rad=atan(1.)/45.  !=0.017453293
coslatsum=0.
do j=1,nlat
   flat=(firstlat+dlat*real(j-1))*deg2rad
   coslat(j)=cos(flat)
!   print*,'j =',j,'  lat =',flat,'  cos(lat) =',coslat(j)
   coslatsum=coslatsum+coslat(j)
enddo
coslatsum=real(nlon)*coslatsum
!print*,'coslatsum =',coslatsum
call grib_release(igrib1)

!Check nlev
call grib_index_select(idx2,'shortName','z')
call grib_index_select(idx2,'level',1)
call grib_index_select(idx2,'levtype','ml')
call grib_new_from_index(idx2,igrib2,iret)
call grib_get_size(igrib2,'pv',npv2,istat)
nlev2=npv2/2-1
if (nlev2==nlev) then
!   print*,'nlev =',nlev
else
   print*,'nlev1 and nlev2 do not match:  nlev1 =',nlev,'  nlev2 =',nlev2
   stop
endif
call grib_release(igrib2)

!Read surface pressure
call grib_index_select(idx1,'shortName','lnsp')
call grib_index_select(idx1,'level',1)
call grib_index_select(idx1,'levtype','ml')
call grib_new_from_index(idx1,igrib1,iret)
call grib_get(igrib1,'values',zlnsp1,istat)
call grib_get(igrib1,'min',zlnsp1min)
call grib_get(igrib1,'max',zlnsp1max)
call grib_get(igrib1,'average',zlnsp1ave)
call grib_index_select(idx2,'shortName','lnsp')
call grib_index_select(idx2,'level',1)
call grib_index_select(idx2,'levtype','ml')
call grib_new_from_index(idx2,igrib2,iret)
call grib_get(igrib2,'values',zlnsp2,istat)
call grib_get(igrib2,'min',zlnsp2min)
call grib_get(igrib2,'max',zlnsp2max)
call grib_get(igrib2,'average',zlnsp2ave)
do k=1,nlon*nlat
   ps1=exp(zlnsp1(k))
   ps2=exp(zlnsp2(k))
   ps(k)=0.5*(ps1+ps2)
   psdiff(k)=ps2-ps1
enddo
call grib_release(igrib1)
call grib_release(igrib2)
write(*,905)zlnsp1min,zlnsp1ave,zlnsp1max
write(*,905)zlnsp2min,zlnsp2ave,zlnsp2max
write(*,906)exp(zlnsp1min),exp(zlnsp1ave),exp(zlnsp1max)
write(*,906)exp(zlnsp2min),exp(zlnsp2ave),exp(zlnsp2max)
905 format('lnsp: min/ave/max =',f7.3,' /',f7.3,' /',f7.3)
906 format('  ps: min/ave/max =',f7.0,' /',f7.0,' /',f7.0)

psmean=0.
do j=1,nlat
   do i=1,nlon
      k=i+nlon*(j-1)
      psmean=psmean+ps(k)*coslat(j)
   enddo
enddo
psmean=psmean/coslatsum

epot=0.
ekin=0.
deltaepotp=0.
do j=1,nlat
   do i=1,nlon
      k=i+nlon*(j-1)
      do n=1,nlev
         deltap(k,n)=max(0.,(ah(n)-ah(n-1)+(bh(n)-bh(n-1))*ps(k))*coslat(j))
      enddo
      deltaepotp=deltaepotp+coslat(j)*phis(k)/psmean*psdiff(k)**2
   enddo
enddo
epot=epot+deltaepotp
print*,'ps:  psmean =',psmean,'   epot =',epot,'   deltaepot =',deltaepotp

!Model level fields (t, u, v)
call grib_index_select(idx1,'shortName','t')
call grib_index_get_size(idx1,'level',levelsize)
print*,'Number of levels in file1:',levelsize
allocate(levels(levelsize))
call grib_index_get(idx1,'level',levels)
do ilev=1,levelsize
   print*,ilev,levels(ilev)
enddo

init=1
do ilev=1,levelsize
 if (levels(ilev)>0) then
  if (levelsize>nlev .or. (levelsize<nlev .and. levels(ilev)>20)) then
!  Temperature
   call grib_index_select(idx1,'levtype','ml')
   call grib_index_select(idx1,'level',levels(ilev))
   call grib_index_select(idx1,'shortName','t')
!   print*,'call grib_new_from_index(idx1,igrib1,iret),  level =',levels(ilev)
   call grib_new_from_index(idx1,igrib1,iret)
!   print*,'Done'

   call grib_get(igrib1,'values',z1,istat)
!   print*,'z1(1) =',z1(1)

   call grib_index_select(idx2,'levtype','ml')
   call grib_index_select(idx2,'level',levels(ilev))
   call grib_index_select(idx2,'shortName','t')
   call grib_new_from_index(idx2,igrib2,iret)
   call grib_get(igrib2,'values',z2,istat)

   z=0.5*(z1+z2)
   zdiff=z2-z1
   zmean=0.
   do j=1,nlat
      do i=1,nlon
         k=i+nlon*(j-1)
         zmean=zmean+z(k)*coslat(j)
      enddo
   enddo
   zmean=zmean/coslatsum

   deltaepott=0.
   do k=1,nlon*nlat
      deltaepott=deltaepott+0.5*cp*deltap(k,levels(ilev))*zdiff(k)**2/zmean
   enddo
   epot=epot+deltaepott
!   print*,'t:  ilev =',ilev,'  level =',levels(ilev),'  tmean =',zmean,'   epot =',epot,'   deltaepot =',deltaepott

   call grib_release(igrib1)
   call grib_release(igrib2)

!  u-wind
   call grib_index_select(idx1,'levtype','ml')
   call grib_index_select(idx1,'level',levels(ilev))
   call grib_index_select(idx1,'shortName','u')
   call grib_new_from_index(idx1,igrib1,iret)
   call grib_get(igrib1,'values',z1,istat)
   call grib_index_select(idx2,'levtype','ml')
   call grib_index_select(idx2,'level',levels(ilev))
   call grib_index_select(idx2,'shortName','u')
   call grib_new_from_index(idx2,igrib2,iret)
   call grib_get(igrib2,'values',z2,istat)

   zdiff=z2-z1

   deltaekin=0.
   do k=1,nlon*nlat
      deltaekin=deltaekin+0.5*deltap(k,levels(ilev))*zdiff(k)**2
   enddo
   ekin=ekin+deltaekin
!   print*,'u:  ilev =',ilev,'  level =',levels(ilev),'   ekin =',ekin,'   deltaekin =',deltaekin

   call grib_release(igrib1)
   call grib_release(igrib2)

!  v-wind
   call grib_index_select(idx1,'levtype','ml')
   call grib_index_select(idx1,'level',levels(ilev))
   call grib_index_select(idx1,'shortName','v')
   call grib_new_from_index(idx1,igrib1,iret)
   call grib_get(igrib1,'values',z1,istat)
   call grib_index_select(idx2,'levtype','ml')
   call grib_index_select(idx2,'level',levels(ilev))
   call grib_index_select(idx2,'shortName','v')
   call grib_new_from_index(idx2,igrib2,iret)
   call grib_get(igrib2,'values',z2,istat)

   zdiff=z2-z1

   deltaekin=0.
   do k=1,nlon*nlat
      deltaekin=deltaekin+0.5*deltap(k,levels(ilev))*zdiff(k)**2
   enddo
   ekin=ekin+deltaekin
!   print*,'v:  ilev =',ilev,'  level =',levels(ilev),'   ekin =',ekin,'   deltaekin =',deltaekin

   call grib_release(igrib1)
   call grib_release(igrib2)

  endif
 endif
enddo

!10 format('nlon =',i4,'   nlat =',i4,'   nlev =',i3)
20 format('First lat =',f6.2,'   Last lat =',f6.2,'   dlat =',f6.3)
30 format('ilev         a_half             b_half')
31 format(i3,2f18.10)

write(*,40)
40 format('--------------------------------------')

Ekin=Ekin/9.8066/coslatsum
Epot=Epot/9.8066/coslatsum
Etot=Ekin+Epot
print*,'  Kinetic energy norm   =',ekin
print*,'  Potential energy norm =',epot
print*,'  Total energy norm     =',etot

scalepert=sqrt(Eref/Etot)
open(10,file='tot_energy_norm.out')
write(10,*)etot
write(10,*)scalepert
close(10)

end program tot_energy
