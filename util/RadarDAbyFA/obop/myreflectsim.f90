      SUBROUTINE myreflectsim

      use mod_kons, only : JPIM, JPRB, missing
      use mod_radar, only : kdim, kmn, MODREFSCAN, THREF
      use mod_radarobop, only : HMASK,HRADAROBOP
      use mod_flds, only : REF 
      use mod_nml, only : nscans

      implicit none

      integer :: isc, k, kk, ic1, ic2

      do k=1,kdim
      kk=k+kmn-1
      ic1=count( REF(:,:,kk) == missing )
      ic2=count( HRADAROBOP(:,:,k,:) == missing )

      if ( ic1 > 0 .or. ic2 > 0 ) then
      write(*,*) 'myreflectsim: REF ,HRADAROBOP == missing ?! k=',k,' kk=',kk
      call abort
      endif
      enddo

      do isc=1,nscans

      MODREFSCAN(:,:,isc) = 0.0_JPRB 
      HMASK=.FALSE.
      do k=1,kdim
      where ( HRADAROBOP(:,:,k,isc) > epsilon(missing) ) HMASK=.TRUE.
      enddo

      do k=1,kdim
      kk=k+kmn-1
      MODREFSCAN(:,:,isc) = MODREFSCAN(:,:,isc) + HRADAROBOP(:,:,k,isc) * REF(:,:,kk)
      enddo

      where ( .not.HMASK ) MODREFSCAN(:,:,isc)=missing
 
      enddo ! on scans

      END SUBROUTINE myreflectsim 
