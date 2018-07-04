      subroutine DataVoidAreas(ctype) 
!
      use mod_kons, only : jpim, jprb 
      use mod_radar, only : idim, jdim
      use mod_radarobop, only : HRADAROBOP, Wdist, HMASK, WdistL, Hlevlist
      use mod_clsver, only : fcls, linemask
      use mod_luio, only : nout
      use mod_mpi, only : myproc

      implicit none

      character(len=3), intent(in) :: ctype
!
!-------------------------------------------------------------------------------
!

      write(nout(myproc),*) 'DataVoidAreas: This is DataVoidAreas running for type '//ctype(1:3)

      if ( .not.allocated(fcls) ) then
      allocate ( fcls(idim,jdim) )
      else if ( size(fcls,1) /= idim .or. size(fcls,2) /= jdim ) then
      deallocate(fcls)
      allocate( fcls(idim,jdim) )
      endif

      Hlevlist=.TRUE.
      Wdist=0.0_jprb
!
!!
!
      SELECT CASE (ctype)

      CASE ('WND')

      if ( .not.allocated(linemask) ) then
      allocate ( linemask(idim,jdim) )
      else if ( size(linemask,1) /= idim .or. size(linemask,2) /= jdim ) then
      deallocate( linemask )
      allocate( linemask(idim,jdim) )
      endif

      CALL DataVoidAreasWND

      CASE ('REF')

      CALL DataVoidAreasREF

      CASE DEFAULT

      write(*,*) 'DataVoidAreas: Wrong ctype '//ctype
      CALL abort

      END SELECT

      end subroutine DataVoidAreas  
