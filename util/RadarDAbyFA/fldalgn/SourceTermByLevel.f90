      subroutine SourceTermByLevel(ctype,it,k)

      use mod_kons, only : jprb, missing 
      use mod_luio, only : nout
      use mod_radar, only : idim, jdim, kmn, OBSDOWSCAN, MODDOWSCAN,rdnam 
      use mod_radar, only : OBSREFSCAN, MODREFSCAN, projVR, cosazim, sinazim
      use mod_radarobop, only : HRADAROBOP
      use mod_flds, only : PUF5,PVF5,VR,REF
      use mod_fldalgn, only : edata, dobfg, gradx, grady, gradxy, fldalgnvlev, lenf, digfilt, lsmooth_dobfg 
      use mod_nml, only : nscans, verboselev
      use mod_mpi, only : myproc

      implicit none

      character(len=3),   intent(in) :: ctype
      integer, intent(in) :: it, k

      integer  :: iped, n, nx, ny, isc, kk
      integer  :: i1, i2, j1, j2, iok, ioku, iokv 
      real(kind=jprb) :: maxfx, maxfy, minfx, minfy, meanfx, meanfy, stdfx, stdfy
      real(kind=jprb) :: maxfxu, maxfyu, minfxu, minfyu, meanfxu, meanfyu, stdfxu, stdfyu
      real(kind=jprb) :: maxfxv, maxfyv, minfxv, minfyv, meanfxv, meanfyv, stdfxv, stdfyv
!
!!
!
      n=size(edata,dim=1)
      nx=2*idim
      ny=2*jdim
     
      if ( n /= nx .or. n /= ny ) then
      write(*,*) 'SourceTermByLevel: wrong dimnsions n, nx, ny ',n,nx,ny
      CALL abort
      endif 

      
      SELECT CASE (ctype)

      CASE ('WND')

      edata(:,:,:)=0.0_jprb

!!!!! U-component

      kk=k+kmn-1

      edata(1:idim,1:jdim,1) = PUF5(:,:,kk)

      CALL differences_gsl(edata(:,:,1),gradx(:,:,1),grady(:,:,1),gradxy(:,:,1),n,n,.TRUE.)

      dobfg=0.0_jprb

      do isc=1,nscans
! the minus comes from the sign definition for VR
      where ( OBSDOWSCAN(:,:,isc) /= missing ) dobfg(1:idim,1:jdim)= dobfg(1:idim,1:jdim) - &
                                         sinazim(:,:) * projVR(:,:,isc) * HRADAROBOP(:,:,k,isc) *  ( OBSDOWSCAN(:,:,isc) - MODDOWSCAN(:,:,isc) )
      enddo

      if ( lsmooth_dobfg ) then
      edata(:,:,6)=missing
      CALL SmoothFLD(idim,jdim,dobfg(1:idim,1:jdim))
      endif

      do iped=(nx/2)+1,nx
      dobfg(iped,1:ny/2)=dobfg(nx-iped+1,1:ny/2)
      enddo

      do iped=(ny/2)+1,ny
      dobfg(1:nx,iped)=dobfg(1:nx,ny-iped+1)
      enddo

! e(:,:,3) -> Fx(u), e(:,:,4) -> Fy(u)

      edata(:,:,3)=gradx(:,:,1)*dobfg(:,:)
      edata(:,:,4)=grady(:,:,1)*dobfg(:,:)

      CALL Fnorm(edata(1:nx,1:ny,3),nx*ny,maxfxu,minfxu,meanfxu,stdfxu,'FX_U  ',.FALSE.)
      CALL Fnorm(edata(1:nx,1:ny,4),nx*ny,maxfyu,minfyu,meanfyu,stdfyu,'FY_U  ',.FALSE.)

      ioku=1
      if ( abs(maxfxu) < 1.0E-04 .and. abs(minfxu) < 1.0E-04 .and. abs(maxfyu) < 1.0E-04 .and. abs(minfyu) < 1.0E-04 ) then
      edata(:,:,3)=0.0_jprb
      edata(:,:,4)=0.0_jprb
      ioku=0
      write(nout(myproc),'(A,I3.3,A5,I3.3,X,I3.3,5(A,F6.1))') &
      'SourceTerm_ByModelLevel:WARNING (befr norm) '//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter=',it,' lev=',k,kk, &
      ' Fx_Umx=',maxfxu,' Fy_Umx=',maxfyu,' Fx_Umn=',minfxu,' Fy_Umn=',minfyu,' scl ',sqrt(stdfxu**2+stdfyu**2) 
      endif

       if ( fldalgnvlev == 2 .and. ioku /= 0 ) then
       write(*,'(A,I3.3,A5,I3.3,X,I3.3,5(A,F6.1))') &
      'SourceTerm_ByModelLevel (befr norm) '//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter=',it,' lev=',k,kk,&
      ' Fx_Umx=',maxfxu,' Fy_Umx=',maxfyu,' Fx_Umn=',minfxu,' Fy_Umn=',minfyu,' scl ',sqrt(stdfxu**2+stdfyu**2)
       endif

!!!! V- component

      edata(1:idim,1:jdim,2) = PVF5 (:,:,kk)

      CALL differences_gsl(edata(:,:,2),gradx(:,:,2),grady(:,:,2),gradxy(:,:,2),n,n,.TRUE.)

      dobfg = 0.0_jprb

      do isc=1,nscans
! the minus comes from the sign definition for VR
      where ( OBSDOWSCAN(:,:,isc) /= missing ) dobfg(1:idim,1:jdim) = dobfg(1:idim,1:jdim) - &
                                         cosazim(:,:) * projVR(:,:,isc) * HRADAROBOP(:,:,k,isc) * ( OBSDOWSCAN(:,:,isc) - MODDOWSCAN(:,:,isc) )
      enddo

      if ( lsmooth_dobfg ) then
      edata(:,:,6)=missing
      CALL SmoothFLD(idim,jdim,dobfg(1:idim,1:jdim))
      endif

      do iped=(nx/2)+1,nx
      dobfg(iped,1:ny/2)=dobfg(nx-iped+1,1:ny/2)
      enddo

      do iped=(ny/2)+1,ny
      dobfg(1:nx,iped)=dobfg(1:nx,ny-iped+1)
      enddo

! e(:,:,5) -> Fx(v), e(:,:,6) -> Fy(v)

      edata(:,:,5)=gradx(:,:,2)*dobfg(:,:)
      edata(:,:,6)=grady(:,:,2)*dobfg(:,:)

      CALL Fnorm(edata(1:nx,1:ny,5),nx*ny,maxfxv,minfxv,meanfxv,stdfxv,'FX_V  ',.FALSE.)
      CALL Fnorm(edata(1:nx,1:ny,6),nx*ny,maxfyv,minfyv,meanfyv,stdfyv,'FY_V  ',.FALSE.)

      iokv=1
      if ( abs(maxfxv) < 1.0E-04 .and. abs(minfxv) < 1.0E-04 .and. abs(maxfyv) < 1.0E-04 .and. abs(minfyv) < 1.0E-04 ) then
      edata(:,:,5)=0.0_jprb
      edata(:,:,6)=0.0_jprb
      iokv=0
      write(nout(myproc),'(A,I3.3,A5,I3.3,X,I3.3,5(A,F6.1))') &
      'SourceTerm_ByModelLevel:WARNING (befr norm) '//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter=',it,' lev=',k,kk, &
      ' Fx_Vmx=',maxfxv,' Fy_Vmx=',maxfyv,' Fx_Vmn=',minfxv,' Fy_Vmn=',minfyv,' scl ',sqrt(stdfxv**2+stdfyv**2)
      endif

      if ( fldalgnvlev == 2 .and. iokv /= 0 ) then
       write(nout(myproc),'(A,I3.3,A5,I3.3,X,I3.3,5(A,F6.1))') &
      'SourceTerm_ByModelLevel (befr norm) '//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter=',it,' lev=',k,kk, &
      ' Fx_Vmx=',maxfxv,' Fy_Vmx=',maxfyv,' Fx_Vmn=',minfxv,' Fy_Vmn=',minfyv,' scl ',sqrt(stdfxv**2+stdfyv**2)
      endif

      if ( ioku == 0 .and. iokv == 0 ) then
      write(nout(myproc),'(A,I3.3,A5,I3.3,X,I3.3,A)') &
      'SourceTerm_ByModelLevel:WARNING '//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter=',it,' lev=',k,kk,' ioku and iokv = 0 ! '
      return
      endif

! make the scales for u and v equal (consistent q fields!)

      stdfx = 0.5* (stdfxu+stdfxv)
      stdfy = 0.5* (stdfyu+stdfyv)

      edata(:,:,3)=edata(:,:,3)/sqrt(stdfx**2+stdfy**2)
      edata(:,:,4)=edata(:,:,4)/sqrt(stdfx**2+stdfy**2)
      edata(:,:,5)=edata(:,:,5)/sqrt(stdfx**2+stdfy**2)
      edata(:,:,6)=edata(:,:,6)/sqrt(stdfx**2+stdfy**2)

      CALL Fnorm(edata(1:nx,1:ny,3),nx*ny,maxfxu,minfxu,meanfxu,stdfxu,'FX_U  ',.FALSE.)
      CALL Fnorm(edata(1:nx,1:ny,4),nx*ny,maxfyu,minfyu,meanfyu,stdfyu,'FY_U  ',.FALSE.)
      CALL Fnorm(edata(1:nx,1:ny,5),nx*ny,maxfxv,minfxv,meanfxv,stdfxv,'FX_V  ',.FALSE.)
      CALL Fnorm(edata(1:nx,1:ny,6),nx*ny,maxfyv,minfyv,meanfyv,stdfyv,'FY_V  ',.FALSE.)

      if ( fldalgnvlev == 2 ) then
      write(nout(myproc),'(A,I3.3,A5,I3.3,X,I3.3,5(A,F6.1))') &
      'SourceTerm_ByModelLevel (aftr norm) '//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter=',it,' lev=',k,kk, &
      ' Fx_Umx=',maxfxu,' Fy_Umx=',maxfyu,' Fx_Umn=',minfxu,' Fy_Umn=',minfyu,' scl ',sqrt(stdfxu**2+stdfyu**2)
      write(nout(myproc),'(A,I3.3,A5,I3.3,X,I3.3,5(A,F6.1))') &
      'SourceTerm_ByModelLevel (aftr norm) '//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter=',it,' lev=',k,kk, &
      ' Fx_Vmx=',maxfxv,' Fy_Vmx=',maxfyv,' Fx_Vmn=',minfxv,' Fy_Vmn=',minfyv,' scl ',sqrt(stdfxv**2+stdfyv**2)
      endif

!!!!!!!!!!!!!!!!!!!

      CASE ('REF')

      edata(:,:,:)=0.0_jprb

      kk=k+kmn-1

      edata(1:idim,1:jdim,1) = REF(:,:,kk)

      CALL differences_gsl(edata(:,:,1),gradx(:,:,1),grady(:,:,1),gradxy(:,:,1),n,n,.TRUE.)

      dobfg=0.0_jprb

      do isc=1,nscans
      where ( OBSREFSCAN(:,:,isc) /= missing ) dobfg(1:idim,1:jdim)= dobfg(1:idim,1:jdim) + &
                            HRADAROBOP(:,:,k,isc) *  (OBSREFSCAN(:,:,isc) - MODREFSCAN(:,:,isc)) 
      enddo

      if ( lsmooth_dobfg ) then
      edata(:,:,6)=missing
      CALL SmoothFLD(idim,jdim,dobfg(1:idim,1:jdim)) 
      endif

      do iped=(nx/2)+1,nx
      dobfg(iped,1:ny/2)=dobfg(nx-iped+1,1:ny/2)
      enddo

      do iped=(ny/2)+1,ny
      dobfg(1:nx,iped)=dobfg(1:nx,ny-iped+1)
      enddo

      edata(:,:,3)=gradx(:,:,1)*dobfg(:,:)
      edata(:,:,4)=grady(:,:,1)*dobfg(:,:)

      CALL Fnorm(edata(1:nx,1:ny,3),nx*ny,maxfx,minfx,meanfx,stdfx,'FXxxxx',.FALSE.)
      CALL Fnorm(edata(1:nx,1:ny,4),nx*ny,maxfy,minfy,meanfy,stdfy,'FYxxxx',.FALSE.)

      iok=1
      if ( abs(maxfx) < 1.0 .and. abs(minfx) < 1.0 .and. abs(maxfy) < 1.0 .and. abs(minfy) < 1.0 ) then
      edata(:,:,3)=0.0_jprb
      edata(:,:,4)=0.0_jprb 
      iok=0
      write(nout(myproc),'(A,I3.3,A5,I3.3,X,I3.3,5(A,F9.1))') &
      'SourceTerm_ByModelLevel:WARNING (befr norm) '//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter=',it,' lev=',k,kk,&
      ' Fxmx=',maxfx,' Fymx=',maxfy,' Fxmn=',minfx,' Fymn=',minfy,' scl ',sqrt(stdfx**2+stdfy**2)
      return
      endif

      if ( fldalgnvlev == 2 .and. iok /= 0 ) then
      write(nout(myproc),'(A,I3.3,A5,I3.3,X,I3.3,5(A,F9.1))') &
      'SourceTerm_ByModelLevel (befr norm) '//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter=',it,' lev=',k,kk,&
      ' Fxmx=',maxfx,' Fymx=',maxfy,' Fxmn=',minfx,' Fymn=',minfy,' scl ',sqrt(stdfx**2+stdfy**2)
      endif

      edata(:,:,3)=edata(:,:,3)/sqrt(stdfx**2+stdfy**2)
      edata(:,:,4)=edata(:,:,4)/sqrt(stdfx**2+stdfy**2)

      CALL Fnorm(edata(1:nx,1:ny,3),nx*ny,maxfx,minfx,meanfx,stdfx,'FXxxxx',.FALSE.)
      CALL Fnorm(edata(1:nx,1:ny,4),nx*ny,maxfy,minfy,meanfy,stdfy,'FYxxxx',.FALSE.)

      if ( fldalgnvlev == 2 ) then
      write(nout(myproc),'(A,I3.3,A5,I3.3,X,I3.3,5(A,F9.1))') &
      'SourceTerm_ByModelLevel (aftr norm) '//trim(adjustl(rdnam))//' '//ctype(1:3)//' iter=',it,' lev=',k,kk,&
      ' Fxmx=',maxfx,' Fymx=',maxfy,' Fxmn=',minfx,' Fymn=',minfy,' scl ',sqrt(stdfx**2+stdfy**2)
      endif
 
      CASE DEFAULT

      write(*,*) 'SourceTermByLevel: wrong case '//ctype
      CALL abort 

      END SELECT

      end subroutine SourceTermByLevel 
