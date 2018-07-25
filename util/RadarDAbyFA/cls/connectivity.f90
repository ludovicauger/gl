      subroutine connectivity(mask,nx,ny,vps,ncls,lpx,lpy,lprint)

      use mod_kons, only : jpim
      use mod_luio, only : nout
      use mod_mpi, only : myproc

      implicit none
!
! arguments 
!
      integer(kind=jpim), intent(in) :: nx,ny
      logical, dimension(nx,ny), intent(in)   :: mask
      logical, intent(in) :: lpx, lpy
      logical, optional, intent(in) :: lprint

      integer(kind=jpim), dimension(nx,ny), intent (inout) :: vps
      integer(kind=jpim), intent(inout) :: ncls
!
! locals
!
      integer :: nvps
      integer :: j, i, k, jnb, inb, la, lb, lc
      integer :: nlist, checksum
      integer :: naux
      logical :: lauxarr(nx,ny), lauxarr2(nx,ny)
      logical :: lmess

      integer, dimension(:), allocatable :: lista, listb
      integer, dimension(:), allocatable :: nf 
      integer, dimension(:), allocatable :: num, lab

! initialitation

      lmess=.TRUE.
      if ( present(lprint) ) lmess=lprint

      vps=-1
      nvps=0

      do j=1,ny
      do i=1,nx
      if ( mask(i,j) ) cycle
      nvps=nvps+1
      vps(i,j)=nvps       
      enddo
      enddo

      if ( lmess) write(nout(myproc),'(A34,I6.6,X,F5.1)') 'connectivity: number_valid_points ',&
      nvps,100.*nvps/real(ny*nx)

      if (allocated(nf) .or. allocated(lista) .or. allocated(listb) ) then
      write(*,*) 'allocated ?'
      CALL abort
      endif

      allocate(nf(nvps))

      allocate(lista(2*nvps),listb(2*nvps))

! scan the image and extract 4-connectivity patterns

      nlist=0

      do i=1,nx
      do j=1,ny
 
      if ( vps(i,j) == -1_jpim ) cycle

      jnb=j - 1

      if ( jnb == 0 ) then
       if (.not.lpy) cycle
       jnb=ny
      endif

      inb=i - 1
      if ( inb == 0 ) then
       if (.not.lpx) cycle 
       inb=nx
      endif
     
      if      ( vps(i,jnb) /= -1 .and. vps(inb,j) == -1 ) then
      nlist=nlist+1

      if (nlist > 2*nvps ) then
      write(*,*) 'connectivity: Error1: nlist > 2*nvps'
      write(*,*) 'j ',j,' i ',i
      CALL abort
      endif

      lista(nlist)=vps(i,j)
      listb(nlist)=vps(i,jnb)

      else if ( vps(i,jnb) == -1 .and. vps(inb,j) /= -1 ) then
      nlist=nlist+1

      if (nlist > 2*nvps ) then
      write(*,*) 'connectivity: Error2: nlist > 2*nvps'
      write(*,*) 'j ',j,' i ',i
      CALL abort
      endif

      lista(nlist)=vps(i,j)
      listb(nlist)=vps(inb,j)

      else if ( vps(i,jnb) /= -1 .and. vps(inb,j) /= -1 ) then
      nlist=nlist+1

      if (nlist > 2*nvps ) then
      write(*,*) 'connectivity: Error3: nlist > 2*nvps'
      write(*,*) 'j ',j,' i ',i
      CALL abort
      endif

      lista(nlist)=vps(i,j)
      listb(nlist)=vps(i,jnb)

      nlist=nlist+1

      if (nlist > 2*nvps ) then
      write(*,*) 'connectivity: Error4: nlist > 2*nvps'
      write(*,*) 'j ',j,' i ',i
      CALL abort
      endif

      lista(nlist)=vps(i,j)
      listb(nlist)=vps(inb,j)

      endif 

      enddo
      enddo

      if ( lmess) write(nout(myproc),*) 'connectivity: Scan finished number of connections ',nlist

      if ( nlist == 0 ) then
      write(nout(myproc),*) 'connectivity: WARNING nlist=0 '
      ncls=0
      return
      endif

! extract equivalence classes (i.e., groups)

      nf=0
      nf=eclass(lista(1:nlist),listb(1:nlist),nvps)

      if ( lmess ) write(nout(myproc),*) 'connectivity: Eq classes done'

! second pass through the image, replacing each label by the label assigned to its eq. class

      do j=1,ny
      do i=1,nx
      if ( vps(i,j) == -1 ) cycle
      vps(i,j)=nf(vps(i,j))
      enddo
      enddo

      if ( lmess ) then
      write(nout(myproc),*) 'connectivity: re-assignment done'
      endif

! re-labeling of clusters 

      checksum=0
      ncls=0

      do j=1,nvps
      lauxarr=.FALSE.
      where ( vps == j ) lauxarr=.TRUE. 
      if ( count(lauxarr) == 0 ) cycle
      ncls=ncls+1
      checksum=checksum+count(lauxarr)
      where ( lauxarr ) vps = ncls
      if ( lmess ) write(nout(myproc),'(2(A7,I5.5),X,A3,I6.6,A10,I6.6,A1,I6.6)') 'Cluster ',j,' label ',ncls,' N ',count(lauxarr),&
      & ' checksum ',checksum,' ',nvps
      enddo

! order the clusters by size

      allocate(num(ncls),lab(ncls))

      do j=1,ncls
      lauxarr=.FALSE.
      where ( vps == j ) lauxarr=.TRUE.
      num(j)=count(lauxarr)
      lab(j)=j
      enddo

      do j=1,ncls
        do k=j+1,ncls

        if ( num(k) > num(j) ) then

        naux  =num(j)
        num(j)=num(k)
        num(k)=naux

        lauxarr=.FALSE.
        where ( vps == lab(j) ) lauxarr=.TRUE.
        lauxarr2=.FALSE.
        where ( vps == lab(k) ) lauxarr2=.TRUE.

        where ( lauxarr  ) vps=lab(k)
        where ( lauxarr2 ) vps=lab(j)

        endif

        enddo
      enddo

!
      if ( lmess ) then
      write(nout(myproc),*) 'connectivity: Clusters Ordered by size '

      checksum=0

      do j=1,ncls
      lauxarr=.FALSE.
      where ( vps == j ) lauxarr=.TRUE.
      checksum=checksum+count(lauxarr)
      write(*,'(2(A7,I5.5),X,A3,I6.6,A10,I6.6,A1,I6.6)') 'Cluster ',j,' label ',j,' N ',count(lauxarr),&
      & ' checksum ',checksum,' ',nvps
      enddo
      endif

      deallocate(num,lab,lista,listb,nf)
 
      CONTAINS 

      FUNCTION eclass(lista,listb,n)

      IMPLICIT NONE
      INTEGER, DIMENSION(:), INTENT(IN) :: lista,listb
      INTEGER, INTENT(IN) :: n
      INTEGER, DIMENSION(n) :: eclass
      INTEGER :: j,k,l,m

      if ( size(lista) /= size(listb) ) then
      write(*,*) 'Error: size(lista) /= size(listb)'
      CALL abort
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

      end subroutine connectivity
