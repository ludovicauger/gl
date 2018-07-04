      SUBROUTINE MyDOPPLSIM2(imode)

      use mod_kons, only : jprb, zd2r, missing
      use mod_domain, only : nlevmod
      use mod_radar, only : kdim, kmn, MODDOWSCAN, cosazim, sinazim, projVR 
      use mod_radarobop, only : HMASK, HRADAROBOP
      use mod_flds, only : VR, PUF5, PVF5 
      use mod_nml, only : nscans

      implicit none

      integer, intent(in) :: imode

      integer :: isc, k, kk, ic1,ic2
      real(kind=jprb) :: elev

!!!!!
! imode = -1 (u,v) -> vr
! imode =  0 (u,v) -> vr -> H(vr)
! imode =  1          vr -> H(vr)  
 
      IF ( imode <= 0 ) THEN

      ic1=count( cosazim == missing )
      ic2=count( sinazim == missing ) 

      if ( ic1 > 0 .or. ic2 > 0 ) then
      write(*,*) 'MyDOPPLSIM2: cosazim,sinazim == missing ?!'
      call abort
      endif

      do k=1,nlevmod

      ic1=count( PUF5(:,:,k) == missing )
      ic2=count( PVF5(:,:,k) == missing )

      if ( ic1 > 0 .or. ic2 > 0 ) then
      write(*,*) 'MyDOPPLSIM2: PUF5,PVF5 == missing ?! k=',k
      call abort
      endif

      VR(:,:,k)= PUF5(:,:,k)*sinazim(:,:) + PVF5(:,:,k)*cosazim(:,:)

! MF sign change, consistent with the change for radar data in rdradar 
      VR(:,:,k)= -1 * VR(:,:,k)

      enddo

      ENDIF

      IF ( imode == -1 ) return

      ic1=count(projVR == missing ) 
      if ( ic1 > 0 ) then
      write(*,*) 'MyDOPPLSIM2: projVR == missing ?!'
      call abort
      endif

      do k=1,kdim
      kk=k+kmn-1
      ic1=count( VR(:,:,kk) == missing )
      ic2=count(HRADAROBOP(:,:,k,:) == missing )

      if ( ic1 > 0 .or. ic2 > 0 ) then
      write(*,*) 'MyDOPPLSIM2: VR,HRADAROBOP == missing ?! k=',k,' kk=',kk
      call abort
      endif
      enddo

      do isc=1,nscans
      MODDOWSCAN(:,:,isc) = 0.0_jprb
      HMASK=.FALSE.
      do k=1,kdim
      where ( HRADAROBOP(:,:,k,isc) > epsilon(missing) ) HMASK=.TRUE.
      enddo

      do k=1,kdim
      kk=k+kmn-1
      MODDOWSCAN(:,:,isc) = MODDOWSCAN(:,:,isc) + HRADAROBOP(:,:,k,isc) * projVR(:,:,isc) * VR(:,:,kk)
      enddo

      where ( .not.HMASK ) MODDOWSCAN(:,:,isc)=missing

      enddo

      END SUBROUTINE MyDOPPLSIM2 
