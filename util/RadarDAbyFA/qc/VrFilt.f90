      subroutine VrFilt(rdata,qcdata,nbins,nrows,alfaDow,betaDow,iscan)
!
! Vr QC control 
!
! Performs connectivity analysis on Vr valid points
!
! qcdata (QC'd data is returned in physical units (m/s))
!
      use iso_c_binding, only: c_float
      use mod_kons, only : missing, jprb,jpim
      use mod_luio, only : nout
      use mod_radar, only : rdnam, radaractive
      use mod_mpi, only : myproc

      implicit none  

      integer(kind=jpim), intent(in)  :: nbins,nrows,iscan
      real(kind=c_float),  intent(inout)  :: rdata (nbins,nrows)
      real(kind=jprb),  intent(in)  :: alfaDow,betaDow 
      real(kind=jprb),  intent(inout) :: qcdata(nbins,nrows)

      integer, dimension(nbins,nrows)  :: clusters
      logical, dimension(nbins,nrows)  :: lflag

      integer :: i, iret, nclusters

      real(kind=jprb), parameter :: radfreq=5.6E+09
      real(kind=jprb), parameter :: prf1=1200., prf2=900.
      real(kind=jprb), parameter :: c=299792458.
      real(kind=jprb), parameter :: radlamb=c/radfreq
! vru1=16m/s  vru2=12m/s
      real(kind=jprb), parameter :: vru1=radlamb*prf1/4., vru2=radlamb*prf2/4.

!
! initialitation (qcdata comes as missing (-999), reclasify raw zero values as BUFR-missing (255))
!

      qcdata=missing

      lflag=.true.
      where ( rdata(:,:) == 255  .or. rdata(:,:) ==  0 ) lflag=.false.
      where ( .not. lflag ) rdata = 255
      where ( lflag ) qcdata(:,:)  = alfaDow * rdata(:,:)  + betaDow

!
! Perform connectivity analysis on raw image
!
      call Thisconnectivity
!
! Perform group-size filtering (Holleman and Beekhuis)
!
      call clsanal

      CONTAINS 
!
      subroutine Thisconnectivity

      implicit none
!
! locals
!
      integer :: nvps
      integer :: iaz, iro, iy, ix, jj, kk, la, lb, lc
      integer, dimension(:), allocatable :: lista, listb
      integer :: nlist, checksum
      integer, dimension(:), allocatable :: nf 

! inizalitation

      clusters=-1
      nvps=0

      do iaz=1,nrows
      do iro=1,nbins
      if ( rdata(iro,iaz) == 255 ) cycle
      nvps=nvps+1
      clusters(iro,iaz)=nvps       
      enddo
      enddo

      if ( 100.*nvps/real(nrows*nbins) < 10.0 ) then
      radaractive(iscan,2)=0
      write(nout(myproc),'(A,A,I6.6,X,F5.1,A)') &
      'Tconnectivity:'//trim(adjustl(rdnam)),' number_valid_pixels ',nvps,100.*nvps/real(nrows*nbins),' PPI NOT USED '
      else
      write(nout(myproc),'(A,A,I6.6,X,F5.1)') &
      'Tconnectivity:'//trim(adjustl(rdnam)),' number_valid_pixels ',nvps,100.*nvps/real(nrows*nbins)
      endif

      allocate(nf(nvps))

      allocate(lista(2*nvps),listb(2*nvps))

! scan the image and extract 4-connectivity patterns

      nlist=0

      do iaz=1,nrows
      do iro=2,nbins

      if ( clusters(iro,iaz) == -1 ) cycle

      iy=iaz - 1
      if ( iy == 0 ) iy=nrows
      ix=iro - 1

      if      ( clusters(iro,iy) /= -1 .and. clusters(ix,iaz) == -1 ) then
      nlist=nlist+1

      if (nlist > 2*nvps ) then
      write(*,*) 'Error1: nlist > 2*nvps'
      write(*,*) 'iaz ',iaz,' iro ',iro
      call abort 
      endif

      lista(nlist)=clusters(iro,iaz)
      listb(nlist)=clusters(iro, iy)

      else if ( clusters(iro,iy) == -1 .and. clusters(ix,iaz) /= -1 ) then
      nlist=nlist+1

      if (nlist > 2*nvps ) then
      write(*,*) 'Error2: nlist > 2*nvps'
      write(*,*) 'iaz ',iaz,' iro ',iro
      call abort 
      endif

      lista(nlist)=clusters(iro,iaz)
      listb(nlist)=clusters(ix, iaz)

      else if ( clusters(iro,iy) /= -1 .and. clusters(ix,iaz) /= -1 ) then
      nlist=nlist+1

      if (nlist > 2*nvps ) then
      write(*,*) 'Error3: nlist > 2*nvps'
      write(*,*) 'iaz ',iaz,' iro ',iro
      call abort 
      endif

      lista(nlist)=clusters(iro,iaz)
      listb(nlist)=clusters(iro, iy)

      nlist=nlist+1

      if (nlist > 2*nvps ) then
      write(*,*) 'Error4: nlist > 2*nvps'
      write(*,*) 'iaz ',iaz,' iro ',iro
      call abort 
      endif

      lista(nlist)=clusters(iro,iaz)
      listb(nlist)=clusters(ix, iaz)

      endif 

      enddo
      enddo

!      write(*,*) 'Scan finished number of connections ',nlist

! extract equivalence classes (i.e., groups)

      nf=0
      nf=eclass(lista(1:nlist),listb(1:nlist),nvps)

!      write(*,*) 'Eq classes done'

! second pass through the image, replacing each label by the label assigned to its eq. class

      do iaz=1,nrows
      do iro=1,nbins
      if ( clusters(iro,iaz) == -1 ) cycle
      clusters(iro,iaz)=nf(clusters(iro,iaz))
      enddo
      enddo

!      write(*,*) 're-assignment done'

      deallocate(lista,listb,nf)
 
      end subroutine Thisconnectivity

      FUNCTION eclass(lista,listb,n)

      IMPLICIT NONE
      INTEGER, DIMENSION(:), INTENT(IN) :: lista,listb
      INTEGER, INTENT(IN) :: n
      INTEGER, DIMENSION(n) :: eclass
      INTEGER :: j,k,l,m

      if ( size(lista) /= size(listb) ) then
      write(*,*) 'Error: size(lista) /= size(listb)'
      call abort 
      endif

      m=size(lista)

      do j=1,n
      eclass(j)=j
      enddo

      do l=1,m
         j=lista(l)
         do
           if (eclass(j) == j) exit
           j=eclass(j)
         end do
         k=listb(l)
         do
           if (eclass(k) == k) exit
           k=eclass(k)
         end do
         if (j /= k) eclass(j)=k
      end do
      do j=1,n
         do
           if (eclass(j) == eclass(eclass(j))) exit
           eclass(j)=eclass(eclass(j))
         end do
      end do
      END FUNCTION eclass

      subroutine clsanal

      implicit none
!     
! locals
!     
      integer :: ilabel, sizec, nzero, nnout
      integer :: romin, romax, izfirst, izlast, romin0, romax0
      integer :: iaz, iro, iiaz, iiro, iy, ix, ill, nn
      real, dimension(100) :: aux
      real :: median, devs


      nnout=0

      do iaz=1,nrows
      do iro=1,nbins

      if ( qcdata(iro,iaz) == missing ) cycle

      ilabel = clusters(iro,iaz)

      if ( ilabel == -1 ) then
      write(*,*) 'clsanal: Error qcdata(i,j)/=missing but cluster label=-1' 
      call abort 
      endif
    
       do ill=1,5
       nn=0
       aux=-1

       	do iiaz=iaz-ill,iaz+ill
        iy=iiaz
        if ( iy < 1   ) iy=nrows-iy
        if ( iy > nrows ) iy=iy -nrows

       	do iiro=max(iro-ill,1),min(iro+ill,nbins)
        ix=iiro

       	if ( clusters(ix,iy) /= ilabel ) cycle
       	nn=nn+1
       	aux(nn)=qcdata(ix,iy)
       	enddo
       	enddo

       if ( nn >= 9 ) exit
       enddo ! on ill

      if ( nn < 9 ) then
      qcdata(iro,iaz)=missing
      cycle
      endif

      call piksrt(aux(1:nn),median)
      devs=qcdata(iro,iaz)-median

!
!! median-filter
!
      if ( abs(devs) > 0.5*(vru1+vru2) ) then
      qcdata(iro,iaz)=missing
      nnout=nnout+1
      endif
  
      enddo
      enddo

      write(nout(myproc),'(A,I6)') 'clsanal: Number of outliers found ',nnout

      end subroutine clsanal

      subroutine piksrt(arr,med)
      implicit none
      real, dimension(:), intent(inout) :: arr
      real, intent(out) :: med
      integer :: i,j,n
      real  :: a

      n=size(arr)
      do j=2,n
             a=arr(j)
             do i=j-1,1,-1
                  if (arr(i) <= a) exit
                  arr(i+1)=arr(i)
             end do
             arr(i+1)=a
      end do

      med=arr(n/2+1)

      return

      end subroutine piksrt

      end subroutine VrFilt
