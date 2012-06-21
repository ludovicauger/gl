program area
! areas are defined by their upper left corner (alon1,alat1) and
! lower right corner (alon3,alat3) 
!parameter (numrep=$numrep)
integer :: itcdate,numrep,ktctype
integer getopt,iarg
real*8 :: tclat,tclon,areasizex,areasizey
real*8,allocatable :: alat1(:),alon1(:),alat3(:),alon3(:)
character*24 areacoord
CHARACTER*3 CLARG,ynens
CHARACTER CLOPT

iarg=0      
get_loop:do
  clarg='000'
  ioptval=getopt('i:?',clarg)
  clopt=char(ioptval)
  if (ioptval.eq.-1) then
    if(iarg.eq.0) then
      print *,'NO OPTION SUPPLIED ...'
      print *,'USAGE: area -i numreport'
      print *,'more help with "area -\?"'
      stop
    else 
      exit get_loop
    endif
  endif
  if(clopt.eq.'i') then
    iarg=iarg+1
    ynens=clarg(1:3)
    read(ynens,'(i3)') numrep
    write(*,*) numrep
  endif        
  if(clopt.eq.'?') then
    print *,'area determines target areas'
    print *,'USAGE: area -i numreport '
    stop
  endif
enddo get_loop

! initial size target area
areasizey=30.
areasizex=40.

! maximum number of target areas
ntargetmax=4

write(*,*) 'areasizey,areasizex,ntargetmax =',&
&areasizey,areasizex,ntargetmax 

! how many reports
numreports=numrep
if (numrep==1) then
 open(unit=10,file='ts_list')
 read(10,*) numreports
 write(*,*) 'numreports = ',numreports
endif

open(unit=11,file='target_areas')

! check how many suiteble TC's
ntc=0
loop_tc1 : do itc=1,numreports
  read(10,*)
  read(10,*) itcdate
  print*,itcdate


  read(10,*) ktctype
  read(10,*) tclat,tclon
  read(10,*)
  read(10,*)
  write(*,*) 'tclat,tclon',tclat,tclon
  if ((ktctype>=2).and.(abs(tclat)<25.)) then
    ntc=ntc+1
  endif
enddo loop_tc1

print*,'numbers of tropical cyclones:',ntc

! target areas: TC's + Caribbean

allocate(alat1(ntc+1))
allocate(alon1(ntc+1))
allocate(alat3(ntc+1))
allocate(alon3(ntc+1))

jtc=0
if (numrep==1) then
  rewind(10)
  read(10,*) numreports
endif
loop_tc : do itc=1,numreports
  read(10,*)
  read(10,*) 
  read(10,*) ktctype
  read(10,*) tclat,tclon
  read(10,*)
  read(10,*)
  if ((ktctype>=2).and.(abs(tclat)<25.)) then
  jtc=jtc+1

! select the target area lat1/lon1/lat3/lon3
    if (tclon<0.) tclon=tclon+360.
    print*,'select',tclat,tclon
     
    alat1(jtc)=min(tclat+areasizey/2.,25.)
    alon1(jtc)=tclon-areasizex/2.
    if (alon1(jtc)<0.) alon1(jtc)=alon1(jtc)+360.
    alat3(jtc)=max(tclat-areasizey/2.,-25.)
    alon3(jtc)=tclon+areasizex/2.
    if (alon3(jtc)>360.) alon3(jtc)=alon3(jtc)-360.
  endif   ! trc
enddo loop_tc


! possible merging of target areas
  print*,'merging?'

! add Caribbean

alat1(ntc+1)=25.
alon1(ntc+1)=260.
alat3(ntc+1)=0.
alon3(ntc+1)=300.

do jj=1,ntc+1
  write(*,999) jj,alat1(jj),alon1(jj),alat3(jj),alon3(jj)
enddo
999 format(I2,1x,4(F7.2,1x))

call merge(alat1,alon1,alat3,alon3,ntc+1,areasizex,ntargetmax)

do i=1,ntc+1
  if (alat1(i)<9999.) then
    call coord(alat1(i),alon1(i),alat3(i),alon3(i),areacoord)
    write(11,*) areacoord
  endif
enddo

end

subroutine coord(zalat1,zalon1,zalat3,zalon3,zareacoord)
! produces the coordinates of target area
real*8, intent(in) :: zalat1,zalon1,zalat3,zalon3
real*8 x
character*6 zcoord
character*24 zareacoord

do i=1,4
if (i==1) x=abs(zalat1)
if (i==2) x=zalon1
if (i==3) x=abs(zalat3)
if (i==4) x=zalon3

if(x<10.) then
  zcoord(1:3)='+00'
  write(zcoord(4:6),100) x
elseif(x<100.) then
  zcoord(1:2)='+0'
  write(zcoord(3:6),101) x
else
  zcoord(1:1)='+'
  write(zcoord(2:6),102) x
endif

if ((i==1).and.(zalat1<0.)) zcoord(1:1)='-'
if ((i==3).and.(zalat3<0.)) zcoord(1:1)='-'

if (i==1) zareacoord(1:6)=zcoord(1:6)
if (i==2) zareacoord(7:12)=zcoord(1:6)
if (i==3) zareacoord(13:18)=zcoord(1:6)
if (i==4) zareacoord(19:24)=zcoord(1:6)

enddo

100 format(F3.1)
101 format(F4.1)
102 format(F5.1)

end

subroutine merge(alat1,alon1,alat3,alon3,karea,areasizex,ktargetmax)
! merges target areas which intersect/are close
! initial target area is 30 deg x (areadist + 5) deg (lat,lon)
! stops when less than (ktargetmax + 1) target areas remain

integer, intent(in)   :: karea,ktargetmax
integer :: index(karea)
real*8, intent(in)    :: areasizex
real*8, intent(inout) :: alat1(karea),alon1(karea),&
                        &alat3(karea),alon3(karea)
integer :: ntarget
real*8 :: alat1c(karea),alon1c(karea),alat3c(karea),alon3c(karea),&
         &zmin,areadist(0:karea-1),dist

if (karea == 1) return

!simple ordering of karea=ntc+1 longitude coordinates

alon1c(:)=alon1(:)

do i=1,karea
  zmin=alon1c(1)
  do j=1,karea
    if (alon1c(j)<=zmin) then
      zmin=alon1c(j)
      index(i)=j
    endif
  enddo
  alon1c(index(i))=9999.
enddo

!simple ordering of (karea-1) distances

do i=1,karea-1
  areadist(i)=alon1(index(i+1))-alon1(index(i))
enddo

do i=1,karea-1
  zmin=areadist(i)
  do j=i,karea-1
     if (areadist(j)<zmin) then
       zmin=areadist(j)
       jmin=j
     endif
  enddo
  areadist(jmin)=areadist(i)
  areadist(i)=zmin
enddo

! merge areas with overlap > areasizex - areadist(0)
areadist(0)=areasizex/2.
write(*,*) 'area distances'
do i=0,karea-1
  write(*,*) i,areadist(i)
enddo

loop_combine: do imerge=1,karea-1

alat1c(:)=alat1(:)
alon1c(:)=alon1(:)
alat3c(:)=alat3(:)
alon3c(:)=alon3(:)

dist=areadist(imerge-1)
ntarget=karea

if ((imerge>1).and.(ntarget <=ktargetmax)) exit loop_combine

!combine
  do i=1,karea-1
    if( (alon1(index(i+1))-alon1(index(i)))<=dist ) then
!      if((alat3(index(i+1))<=alat1(index(i))).or.&
!        &(alat3(index(i))<=alat1(index(i+1)))) then

!merge 2 target areas i and j
        print*,'merge target areas',index(i),index(i+1),dist
        ntarget=ntarget-1
        alon1c(index(i+1))=alon1c(index(i))
        alat1c(index(i+1))=max(alat1c(index(i)),alat1c(index(i+1)))
        alat3c(index(i+1))=min(alat3c(index(i)),alat3c(index(i+1)))

        alon1c(index(i))=9999.
        alat1c(index(i))=9999.
        alon3c(index(i))=9999.
        alat3c(index(i))=9999. 
      endif
!    endif
  enddo
  print*,'number of target areas and distance is ',ntarget,dist
  if (ntarget <=ktargetmax) exit loop_combine

enddo loop_combine

print* 
print*,'after possible merging'
do i=1,karea
  alat1(i)=alat1c(index(i))
  alon1(i)=alon1c(index(i))
  alat3(i)=alat3c(index(i))
  alon3(i)=alon3c(index(i))
  if(alat1(i)<9999.) &
&write(*,999) i,alat1(i),alon1(i),alat3(i),alon3(i)

enddo
999 format(I2,1x,4(F7.2,1x))
return
end


