      subroutine CalQWdist(klev) 
!
      use mod_kons, only : RG, jprb,jpim
      use mod_radar, only : idim, jdim, kmn 
      use mod_radarobop, only : HMASK,  Wdist, WdistL
      use mod_flds, only : PORO, HEIGHT_HL

      implicit none

      integer(kind=jpim), intent(in) :: klev 

      integer(kind=jpim) :: icc, i, j, ii, jj, i1, i2, j1, j2
      real(kind=jprb)    :: dist, deno, nume, dens 

      logical :: llflag

!
!-------------------------------------------------------------------------------

      do i=2,idim-1
      do j=2,jdim-1

       Wdist(i,j,klev)=0.0_JPRB

       llflag=HMASK(i,j)
! smoe orography voids were discarded because < iccmin
       if ( PORO(i,j)/RG >= HEIGHT_HL(klev+kmn-1) .and. .not.llflag ) cycle 

       i1=max(1,i-WdistL)
       i2=min(i+WdistL,idim)
       j1=max(1,j-WdistL)
       j2=min(j+WdistL,jdim)
 
       if ( llflag ) then
       Wdist(i,j,klev)=1.0_JPRB
       cycle

       else 

         deno=0.0
         nume=0.0
         do ii=i1,i2
         do jj=j1,j2
          if ( ii == i .or. jj == j ) cycle
          llflag= HMASK(ii,jj)  
          dens=0.0
          if ( llflag ) dens=1.0
          dist=(ii-i)**2 + (jj-j)**2
          dist=sqrt(dist)
          deno=deno +  1.0/dist
          nume=nume + dens/dist 
         enddo
         enddo

       Wdist(i,j,klev)=nume/deno
       endif 

      enddo
      enddo

      icc=count(Wdist(:,:,klev) < 0 .or. Wdist(:,:,klev) > 1.0 ) 
      if ( icc /= 0 ) then
      write(*,*) 'CalQWdist: Wdist(:,:,,k) < 0  .or. Wdist(:,:,,k) > 1.0 k=',klev,' icc= ',icc
      CALL abort
      endif 

      icc=count(Wdist(:,:,klev) > 0.0 .and. PORO(:,:)/RG > HEIGHT_HL(klev+kmn-1) .and. .not.HMASK(:,:) )
      if ( icc /= 0 ) then
      write(*,*) 'CalQWdist: Wdist(:,:,,k) > 0  .and. oro > heigh_level k=',klev,' icc= ',icc
      CALL abort
      endif
 
      end subroutine CalQWdist
