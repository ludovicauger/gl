      MODULE mod_radarobop
!
      use glkind, only : jpim,jprb
      use mod_kons, only : missing
      use mod_nml, only: nscans
      use mod_radar, only : idim, jdim, kdim
      use mod_domain, only : nlevmod
     
      implicit none

!
!! do not consider model data higher than this
 
!
      real(kind=jprb), parameter :: altmax=10000., MinWeight=0.13, MinPctgGP1=0.2,  MinPctgGP2=0.1
      integer(kind=jpim), parameter :: WdistL=6
! 12/2013
      integer(kind=jpim), parameter :: iccmin=10
!
! gaussian weight
!
      real(kind=jprb), allocatable :: GAUSSW(:,:), GAUSSW3(:,:), GAUSSW4(:,:)

!
! ( nx,ny,nz,NSCANS)
!
      real(kind=jprb), allocatable :: HRADAROBOP (:,:,:,:), mindist(:,:), maxdist(:,:)

! (nx, ny, nz)
      real(kind=jprb), allocatable :: Wdist(:,:,:) 

! (nz)
      logical, allocatable :: HMASK(:,:), Hlevlist(:)
    
      CONTAINS

      subroutine initialize_gaussw(nl,ns)

      implicit none

      integer(kind=jpim), intent(in) :: nl,ns
      integer(kind=jpim) :: istat

      if ( nl /= nlevmod .or. ns /= nscans ) then
        write (*,*) 'initialize_gaussw: wrong nl and/or ns'
        call abort
      endif


      if ( allocated(GAUSSW) .and. allocated(GAUSSW3) .and. allocated(GAUSSW4) ) then

      GAUSSW=missing
      GAUSSW3=missing
      GAUSSW4=missing

      else
 
      allocate ( GAUSSW(nl,ns), GAUSSW3(nl,ns), GAUSSW4(nl,ns),  stat=istat )

      if ( istat /= 0 ) then
       write (*,*) 'initialize_gaussw: Allocation Error'
       call abort
      endif

      GAUSSW=missing
      GAUSSW3=missing
      GAUSSW4=missing

      endif

      end subroutine initialize_gaussw
!
!!
!
      subroutine initialize_radarobop(dimx,dimy,nl,ns)

      implicit none

      integer(kind=jpim), intent(in) :: dimx,dimy,nl,ns
      integer(kind=jpim) :: istat

      if ( dimx /=idim .or. dimy /=jdim .or. nl /=kdim .or. ns /= nscans ) then
       write (*,*) 'initialize_radarobop: wrong input'
       call abort
      endif
      
      if ( allocated(HRADAROBOP) ) deallocate(HRADAROBOP)
      if ( allocated(HMASK)      ) deallocate(HMASK)
      if ( allocated(mindist)    ) deallocate(mindist)
      if ( allocated(maxdist)    ) deallocate(maxdist)
      if ( allocated(Wdist)      ) deallocate(Wdist)
      if ( allocated(Hlevlist)   ) deallocate(Hlevlist)
 
      allocate ( HRADAROBOP(dimx,dimy,nl,ns),  HMASK(dimx,dimy), mindist(nl,ns), &
                 maxdist(nl,ns), Wdist(dimx,dimy,nl), Hlevlist(nl), stat=istat ) 

      if ( istat /= 0 ) then
       write (*,*) 'initialize_radarobop: HRADAROBOP Allocation Error'
       call abort
      endif

      HRADAROBOP=missing
      HMASK=.FALSE.
      mindist=missing
      maxdist=missing

      Wdist=missing
      Hlevlist=.TRUE.

      end subroutine initialize_radarobop

      END MODULE mod_radarobop
