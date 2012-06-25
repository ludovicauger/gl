SUBROUTINE mpsoft

use msgpass
use statsoft
use globvar, only : zhuge

implicit none

integer j, jdim4
integer nscans, nsurfs, nlevs, nbparams, ntslot, nbflags, nbgrlat, nbgrlon
integer idim1, idim2, idim3, idim4, idim5, idim6

integer, allocatable :: ipop(:,:,:)

real(8) :: default

real(8), allocatable :: pmaxx(:), pmaxy(:), pminx(:), pminy(:), psumx(:)
real(8), allocatable :: psumy(:), psumxx(:), psumyy(:), psumxy(:), psumxy2(:)

logical, allocatable :: mask_undef(:,:)

real(8), allocatable :: stat1DG(:,:), stat2DG(:,:), stat3DG(:,:), stat4DG(:,:), stat3D(:,:,:)


if (nproc == 1) return

!-- collect stat to root PE#1
!   Note: we don't have ODBMP_global for real*4 ;-(

  default=badvalue

  do j=1,insdef
   if (sta(j)%kind==8) then
    nlevs=sta(j)%nbbin
    nsurfs=sta(j)%nbsurf
    ntslot=sta(j)%nbr_tslot
    nbparams=3*sta(j)%nbitm+1
    nbflags=sta(j)%nbflag

!-- collect gridded stats to root PE#1
    if (sta(j)%highresgrib == 'y' .and. sta(j)%lhres) then
      nscans=max(1,sta(j)%nbbin2)
      if (sta(j)%fovgrib == 'y') nscans=1
      if (sta(j)%orbitstat == 'y') nscans=2
      nbgrlat=size(statgridG(j)%StatG(1,1,1,1,1)%stat2D,dim=1)
      nbgrlon=size(statgridG(j)%StatG(1,1,1,1,1)%stat2D,dim=2)
      allocate(stat1DG(nbgrlat,nbgrlon))
      allocate(mask_undef(nbgrlat,nbgrlon))
      mask_undef=.false.
      do idim1=1, ntslot
       do idim2=1, nlevs
        do idim3=1, nscans
         do idim4=1, nbparams
          do idim5=1, nbflags
           stat1DG(:,:)=statgridG(j)%StatG(idim1,idim2,idim3,idim4,idim5)%stat2D(:,:)
           where (stat1DG==default) 
             stat1DG=0.
             mask_undef=.true.
           end where
           call ODBMP_global('SUM', stat1DG, root=1, LDREPROD=.true.)
           if ( idim4 .le. 2*sta(j)%nbitm ) then
             where (stat1DG==0. .and. mask_undef) stat1DG=default
           endif
           if (myproc==1) then
             statgridG(j)%StatG(idim1,idim2,idim3,idim4,idim5)%stat2D(:,:)= &
              & real(stat1DG(:,:),kind=kind(statgridG(j)%StatG(1,1,1,1,1)%stat2D))
           endif
          enddo
         enddo
        enddo
       enddo
      enddo
      deallocate(stat1DG,mask_undef)
    endif
    if ( sta(j)%lowresgrib == 'y' .and. sta(j)%lres ) then
      nscans=max(1,sta(j)%nbbin2)
      if (sta(j)%fovgrib == 'y') nscans=1
      if (sta(j)%orbitstat == 'y') nscans=2
      nbgrlat=size(statgridH(j)%StatH(1,1,1,1,1,1)%stat2D,dim=1)
      nbgrlon=size(statgridH(j)%StatH(1,1,1,1,1,1)%stat2D,dim=2)
      allocate(stat2DG(nbgrlat,nbgrlon))
      allocate(mask_undef(nbgrlat,nbgrlon))
      mask_undef=.false.
      do idim1=1, ntslot
       do idim2=1, nlevs
        do idim3=1, nscans
         do idim4=1, nbparams
          do idim5=1, nbflags
           do idim6=1, nsurfs
             stat2DG(:,:)=statgridH(j)%StatH(idim1,idim2,idim3,idim4,idim5,idim6)%stat2D(:,:)
             where (stat2DG==default) 
               stat2DG=0.
               mask_undef=.true.
             end where
             call ODBMP_global('SUM', stat2DG, root=1, LDREPROD=.true.)
             if ( idim4 .le. 2*sta(j)%nbitm ) then
               where (stat2DG==0. .and. mask_undef) stat2DG=default
             endif
             if (myproc == 1) then
               statgridH(j)%StatH(idim1,idim2,idim3,idim4,idim5,idim6)%stat2D(:,:)= &
                & real(stat2DG(:,:),kind=kind(statgridH(j)%StatH(1,1,1,1,1,1)%stat2D))
             endif
           enddo
          enddo
         enddo
        enddo
       enddo
      enddo
      deallocate(stat2DG,mask_undef)
    endif
    if ( sta(j)%solartimegrib == 'y' .and. sta(j)%lsol ) then
      nscans=max(1,sta(j)%nbbin2)
      if (sta(j)%fovgrib == 'y') nscans=1
      if (sta(j)%orbitstat == 'y') nscans=2
      nbgrlat=size(statgridSOL(j)%StatH(1,1,1,1,1,1)%stat2D,dim=1)
      nbgrlon=size(statgridSOL(j)%StatH(1,1,1,1,1,1)%stat2D,dim=2)
      allocate(stat3DG(nbgrlat,nbgrlon))
      allocate(mask_undef(nbgrlat,nbgrlon))
      mask_undef=.false.
      do idim1=1, ntslot
       do idim2=1, nlevs
        do idim3=1, nscans
         do idim4=1, nbparams
          do idim5=1, nbflags
            stat3DG(:,:)=statgridSOL(j)%StatH(idim1,idim2,idim3,idim4,idim5,1)%stat2D(:,:)
            where (stat3DG==default) 
               stat3DG=0.
               mask_undef=.true.
            end where
            call ODBMP_global('SUM', stat3DG, root=1, LDREPROD=.true.)
            if ( idim4 .le. 2*sta(j)%nbitm ) then
              where (stat3DG==0. .and. mask_undef) stat3DG=default
            endif
            if (myproc==1) then
              statgridSOL(j)%StatH(idim1,idim2,idim3,idim4,idim5,1)%stat2D(:,:)= &
               & real(stat3DG(:,:),kind=kind(statgridSOL(j)%StatH(1,1,1,1,1,1)%stat2D))
            endif
          enddo
         enddo
        enddo
       enddo
      enddo
      deallocate(stat3DG,mask_undef)
    endif
    if ( sta(j)%fovgrib == 'y' .and. sta(j)%lfov ) then
      nscans=max(1,sta(j)%nbbin2)
      nbgrlat=size(statgridFV(j)%StatFV(1,1,1,1,1)%stat2D,dim=1)
      nbgrlon=size(statgridFV(j)%StatFV(1,1,1,1,1)%stat2D,dim=2)
      allocate(stat4DG(nbgrlat,nbgrlon))
      allocate(mask_undef(nbgrlat,nbgrlon))
      mask_undef=.false.
      do idim1=1, ntslot
       do idim2=1, nlevs
        do idim3=1, nscans
         do idim4=1, nbparams
          do idim5=1, nbflags
            stat4DG(:,:)=statgridFV(j)%StatFV(idim1,idim2,idim4,idim5,idim3)%stat2D(:,:)
            where (stat4DG==default) 
              stat4DG=0.
              mask_undef=.true.
            end where
            call ODBMP_global('SUM', stat4DG, root=1, LDREPROD=.true.)
            if ( idim4 .le. 2*sta(j)%nbitm ) then
              where (stat4DG==0. .and. mask_undef) stat4DG=default
            endif
            if (myproc==1) then
              statgridFV(j)%StatFV(idim1,idim2,idim4,idim5,idim3)%stat2D(:,:)= &
               & real(stat4DG(:,:),kind=kind(statgridFV(j)%StatFV(1,1,1,1,1)%stat2D))
            endif
          enddo
         enddo
        enddo
       enddo
      enddo
      deallocate(stat4DG,mask_undef)
    endif
    if ( sta(j)%scatwrite == 'y' .and.  sta(j)%lscat) then
      allocate(pmaxx(nbflags))
      allocate(pmaxy(nbflags))
      allocate(pminx(nbflags))
      allocate(pminy(nbflags))
      allocate(psumx(nbflags))
      allocate(psumy(nbflags))
      allocate(psumxx(nbflags))
      allocate(psumyy(nbflags))
      allocate(psumxy(nbflags))
      allocate(psumxy2(nbflags))

      do idim1=1, sta(j)%nbscatareas
       do idim2=1, sta(j)%nbscateritems
        do idim3=1, nlevs
          allocate(stat3D(nbflags,statscat(j)%ScatG(idim1,idim3,idim2)%nxscat,&
            statscat(j)%ScatG(idim1,idim3,idim2)%nyscat))
          pmaxx(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zmaxx
          pmaxy(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zmaxy
          pminx(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zminx
          pminy(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zminy
          psumx(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zsumx
          psumy(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zsumy
          psumxx(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zsumxx
          psumyy(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zsumyy
          psumxy(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zsumxy
          psumxy2(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zsumxy2
          stat3D(:,:,:)=statscat(j)%ScatG(idim1,idim3,idim2)%scat4D(:,:,:)
          call ODBMP_global('SUM', stat3D, root=1, LDREPROD=.true.)
          call ODBMP_global('SUM', psumx, root=1, LDREPROD=.true.)
          call ODBMP_global('SUM', psumy, root=1, LDREPROD=.true.)
          call ODBMP_global('SUM', psumxx, root=1, LDREPROD=.true.)
          call ODBMP_global('SUM', psumyy, root=1, LDREPROD=.true.)
          call ODBMP_global('SUM', psumxy, root=1, LDREPROD=.true.)
          call ODBMP_global('SUM', psumxy2, root=1, LDREPROD=.true.)
          call ODBMP_global('MAX', pmaxx, root=1, LDREPROD=.true.)
          call ODBMP_global('MAX', pmaxy, root=1, LDREPROD=.true.)
          call ODBMP_global('MIN', pminx, root=1, LDREPROD=.true.)
          call ODBMP_global('MIN', pminy, root=1, LDREPROD=.true.)
          if (myproc==1) then
            statscat(j)%ScatG(idim1,idim3,idim2)%zmaxx(:)=pmaxx(:)
            statscat(j)%ScatG(idim1,idim3,idim2)%zmaxy(:)=pmaxy(:)
            statscat(j)%ScatG(idim1,idim3,idim2)%zminx(:)=pminx(:)
            statscat(j)%ScatG(idim1,idim3,idim2)%zminy(:)=pminy(:)
            statscat(j)%ScatG(idim1,idim3,idim2)%zsumx(:)=psumx(:)
            statscat(j)%ScatG(idim1,idim3,idim2)%zsumy(:)=psumy(:)
            statscat(j)%ScatG(idim1,idim3,idim2)%zsumxx(:)=psumxx(:)
            statscat(j)%ScatG(idim1,idim3,idim2)%zsumyy(:)=psumyy(:)
            statscat(j)%ScatG(idim1,idim3,idim2)%zsumxy(:)=psumxy(:)
            statscat(j)%ScatG(idim1,idim3,idim2)%zsumxy2(:)=psumxy2(:)
            statscat(j)%ScatG(idim1,idim3,idim2)%scat4D(:,:,:)= &
             & real(stat3D(:,:,:),kind(statscat(j)%ScatG(1,1,1)%scat4D))
          endif
          deallocate(stat3D)
        enddo
       enddo
      enddo
      deallocate(pmaxx,pmaxy,pminx,pminy,psumx,psumy,psumxx,psumyy,psumxy,psumxy2)
    endif
   endif
  enddo
  do j=1,insdef
   if ( sta(j)%kind /= 8 ) then
     if (size(sta(j)%stat)<=1) cycle 
     call comm_stat(size(sta(j)%stat,dim=1),&
                 size(sta(j)%stat,dim=2),&
                 size(sta(j)%stat,dim=3),&
                 size(sta(j)%stat,dim=4),&
                 size(sta(j)%stat,dim=5))
   endif
  enddo

!-- collect pop to root PE#1
  do j=1,insdef
   if ( sta(j)%kind /= 8 ) then
     if (allocated(ipop)) deallocate(ipop)
     allocate ( ipop(size(sta(j)%pop,dim=1),size(sta(j)%pop,dim=2), &
        size(sta(j)%pop,dim=3)) )
     do jdim4=1,size(sta(j)%pop,dim=4)
       ipop(:,:,:)=sta(j)%pop(:,:,:,jdim4)
       call ODBMP_global('SUM', ipop, root=1)
       sta(j)%pop(:,:,:,jdim4)=ipop(:,:,:)
     enddo
   endif
  enddo

CONTAINS

SUBROUTINE comm_stat(idim1,idim2,idim3,idim4,idim5)
implicit none
integer, intent(in) :: idim1,idim2,idim3,idim4,idim5
integer :: jdim4
real(8) :: array(idim1,idim2,idim3,idim4)
real(8) :: arrayavg(idim1,idim2,idim3)
real(8) :: arrayrms(idim1,idim2,idim3)
real(8) :: arraymin(idim1,idim2,idim3)
real(8) :: arraymax(idim1,idim2,idim3)
if (idim5/=4) then
  write(0,*) 'mpglobal: Assumes last dimension of 4 for stat array', &
   ' min, max, sum and sum-squared' ,idim4
  call abor1('mpglobal: Assumes last dimension of 4 for stat array')
endif

do jdim4=1,idim4
  arraymin(:,:,:)=sta(j)%stat(:,:,:,jdim4,idxmin)
  arraymax(:,:,:)=sta(j)%stat(:,:,:,jdim4,idxmax)
  arrayavg(:,:,:)=sta(j)%stat(:,:,:,jdim4,idxavg)
  arrayrms(:,:,:)=sta(j)%stat(:,:,:,jdim4,idxrms)
  call ODBMP_global('MIN', arraymin, root=1, LDREPROD=.true.)
  call ODBMP_global('MAX', arraymax, root=1, LDREPROD=.true.)
  call ODBMP_global('SUM', arrayavg, root=1, LDREPROD=.true.)
  call ODBMP_global('SUM', arrayrms, root=1, LDREPROD=.true.)
  if (myproc==1) then
    sta(j)%stat(:,:,:,jdim4,idxmin)=arraymin(:,:,:)
    sta(j)%stat(:,:,:,jdim4,idxmax)=arraymax(:,:,:)
    sta(j)%stat(:,:,:,jdim4,idxavg)=arrayavg(:,:,:)
    sta(j)%stat(:,:,:,jdim4,idxrms)=arrayrms(:,:,:)
  endif
enddo
END SUBROUTINE comm_stat

END SUBROUTINE mpsoft
