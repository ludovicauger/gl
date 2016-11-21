SUBROUTINE mpsoft

! 201009  M. DAHOUI  Add support to gridded statistics

use msgpass
use statsoft
use globvar, only : zhuge, cobsformat, odbfiletype, maxstats

implicit none

integer :: j, jdim4
integer :: nscans, nsurfs, nlevs, nbparams, ntslot, nbflags, nbgrlat, nbgrlon
integer :: idim1, idim2, idim3, idim4, idim5, idim6


integer, allocatable :: ipop(:,:,:)

real(8) :: badvalue

real(8), allocatable :: pmaxx(:), pmaxy(:), pminx(:), pminy(:), psumx(:)
real(8), allocatable :: psumy(:), psumxx(:), psumyy(:), psumxy(:), psumxy2(:)

logical, allocatable :: mask_undef(:,:)

real(8), allocatable :: stat1DG(:,:), stat2DG(:,:), stat3DG(:,:), stat4DG(:,:), stat3D(:,:,:)

real(8) :: zpress, zpress_top, zpress_bot, zprocess, znblevel

if (nproc == 1) return

!-- collect stat to root PE#1
!   Note: we don't have ODBMP_global for real*4 ;-(

  badvalue=grib_missing


  do j=1,insdef

   ! Occasionally for some data types, one or several PEs (include the root PE) may contain no data
   ! this causes ODBMP_global to crash. To deal with this, we test if data is present in one of the PEs
   ! if data are present, we simply allocate the working arrays for PEs with no data. The working arrays are
   ! initialised to 0. ltreat is then set to true to authorise the processing of the stat block
   zpress=0.0
   zprocess=0.0
   if (sta(j)%lres .or. sta(j)%lhres .or. sta(j)%lfov .or. sta(j)%lsol .or. sta(j)%lloc .or. sta(j)%lscat) zprocess=1.
   if (associated(sta(j)%pres_t)) zpress=1.0
   call ODBMP_global('MAX', zprocess)
   call ODBMP_global('MAX', zpress)

   if (zprocess .gt. 0.) then

     sta(j)%lldata=.true.

     if (sta(j)%kind==8) then
      znblevel=sta(j)%nbbin
      call ODBMP_global('MAX', znblevel)
      nlevs=int(znblevel)
      nsurfs=sta(j)%nbsurf
      ntslot=sta(j)%nbr_tslot
      nbparams=3*sta(j)%nbitm+1
      nbflags=sta(j)%nbflag

      if (zpress .gt. 0.) then
       if (.not.associated(sta(j)%pres_t)) then
        allocate(sta(j)%pres_t(nlevs))
        allocate(sta(j)%pres_b(nlevs))
        sta(j)%pres_t=0.0
        sta(j)%pres_b=101325.0
       endif
       do idim2=1, nlevs
         zpress_top=sta(j)%pres_t(idim2)
         zpress_bot=sta(j)%pres_b(idim2)
         call ODBMP_global('MAX', zpress_top)
         call ODBMP_global('MIN', zpress_bot)
         sta(j)%pres_t(idim2)=zpress_top
         sta(j)%pres_b(idim2)=zpress_bot
       enddo
      endif

!-- collect gridded stats to root PE#1
      if (sta(j)%highresgrib == 'y') then
        nscans=max(1,sta(j)%nbbin2)
        if (sta(j)%fovgrib == 'y') nscans=1
        if (sta(j)%orbitstat == 'y') nscans=2
        if (sta(j)%gridtyp=='REGULAR') then
          nbgrlat=int(180/sta(j)%resol)
        else
          nbgrlat=int(sta(j)%resol)+1
        endif
        nbgrlon=2*nbgrlat
        if (.not.sta(j)%lhres) then
          if (.not.allocated(statgridG)) then
            allocate(statgridG(maxstats))
          endif
          allocate(statgridG(j)%StatG(ntslot,nlevs,nscans,nbparams,nbflags))
          do idim1=1, ntslot
           do idim2=1, nlevs
            do idim3=1, nscans
             do idim4=1, nbparams
              do idim5=1, nbflags
                allocate( &
           &     statgridG(j)%StatG(idim1,idim2,idim3,idim4,idim5)%stat2D(nbgrlat,nbgrlon))
                 statgridG(j)%StatG(idim1,idim2,idim3,idim4,idim5)%stat2D(:,:)=0.
              enddo
             enddo
            enddo
           enddo
          enddo
          sta(j)%lhres=.true.
        endif
        allocate(stat1DG(nbgrlat,nbgrlon))
        allocate(mask_undef(nbgrlat,nbgrlon))
        do idim1=1, ntslot
         do idim2=1, nlevs
          do idim3=1, nscans
           do idim4=1, nbparams
            do idim5=1, nbflags
               stat1DG(:,:)=statgridG(j)%StatG(idim1,idim2,idim3,idim4,idim5)%stat2D(:,:)
               mask_undef=.false.
               where (stat1DG==badvalue) 
                 stat1DG=0.
                 mask_undef=.true.
               end where
               call ODBMP_global('SUM', stat1DG, root=1, LDREPROD=.true.)
               if ( idim4 .le. 2*sta(j)%nbitm ) then
                 where (stat1DG==0. .and. mask_undef) stat1DG=badvalue
               endif
               statgridG(j)%StatG(idim1,idim2,idim3,idim4,idim5)%stat2D(:,:)=&
                     real(stat1DG(:,:),kind=kind(statgridG(j)%StatG(1,1,1,1,1)%stat2D))
            enddo
           enddo
          enddo
         enddo
        enddo
        deallocate(stat1DG,mask_undef)
      endif

      if ( sta(j)%lowresgrib == 'y') then
        nscans=max(1,sta(j)%nbbin2)
        if (sta(j)%fovgrib == 'y') nscans=1
        if (sta(j)%orbitstat == 'y') nscans=2
        nbgrlon=int(360/sta(j)%zhlon)
        nbgrlat=int(180/sta(j)%zhlat)
        allocate(stat2DG(nbgrlat,nbgrlon))
        allocate(mask_undef(nbgrlat,nbgrlon))

        if (.not.sta(j)%lres) then
          if (.not.allocated(statgridH))  then
            allocate(statgridH(maxstats))
          endif
          allocate(statgridH(j)%StatH(ntslot,nlevs,nscans,nbparams,nbflags,nsurfs)) 
          do idim1=1, ntslot
           do idim2=1, nlevs
            do idim3=1, nscans
             do idim4=1, nbparams
              do idim5=1, nbflags
               do idim6=1, nsurfs
                 allocate(&
        &        statgridH(j)%StatH(idim1,idim2,idim3,idim4,idim5,idim6)%stat2D(nbgrlat,nbgrlon))
                 statgridH(j)%StatH(idim1,idim2,idim3,idim4,idim5,idim6)%stat2D(:,:)=0.
               enddo
              enddo
             enddo
            enddo
           enddo
          enddo
          sta(j)%lres=.true.
        endif

        do idim1=1, ntslot
         do idim2=1, nlevs
          do idim3=1, nscans
           do idim4=1, nbparams
            do idim5=1, nbflags
             do idim6=1, nsurfs
               stat2DG(:,:)=statgridH(j)%StatH(idim1,idim2,idim3,idim4,idim5,idim6)%stat2D(:,:)
               mask_undef=.false.
               where (stat2DG==badvalue) 
                 stat2DG=0.
                 mask_undef=.true.
               end where
               call ODBMP_global('SUM', stat2DG, root=1, LDREPROD=.true.)
               if ( idim4 .le. 2*sta(j)%nbitm ) then
                 where (stat2DG==0. .and. mask_undef) stat2DG=badvalue
               endif
               statgridH(j)%StatH(idim1,idim2,idim3,idim4,idim5,idim6)%stat2D(:,:)=&
                   real(stat2DG(:,:),kind=kind(statgridH(j)%StatH(1,1,1,1,1,1)%stat2D))
             enddo
            enddo
           enddo
          enddo
         enddo
        enddo
        deallocate(stat2DG,mask_undef)
      endif

      if ( sta(j)%solartimegrib == 'y') then
        nscans=max(1,sta(j)%nbbin2)
        if (sta(j)%fovgrib == 'y') nscans=1
        if (sta(j)%orbitstat == 'y') nscans=2
        allocate(stat3DG(1,1))
        allocate(mask_undef(1,1))
        if (.not.sta(j)%lsol) then
          if (.not.allocated(statgridSOL))  then
            allocate(statgridSOL(maxstats))
          endif
          allocate(statgridSOL(j)%StatH(24,nlevs,nscans,nbparams,nbflags,1))
          do idim1=1, 24
           do idim2=1, nlevs
            do idim3=1, nscans
             do idim4=1, nbparams
              do idim5=1, nbflags
                allocate(statgridSOL(j)%StatH(idim1,idim2,idim3,idim4,idim5,1)%stat2D(1,1))
                statgridSOL(j)%StatH(idim1,idim2,idim3,idim4,idim5,1)%stat2D(1,1)=0.
              enddo
             enddo
            enddo
           enddo
          enddo
          sta(j)%lsol=.true.
        endif
        do idim1=1, 24
         do idim2=1, nlevs
          do idim3=1, nscans
           do idim4=1, nbparams
            do idim5=1, nbflags
              stat3DG(:,:)=statgridSOL(j)%StatH(idim1,idim2,idim3,idim4,idim5,1)%stat2D(:,:)
              mask_undef=.false.
              where (stat3DG==badvalue) 
                 stat3DG=0.
                 mask_undef=.true.
              end where
              call ODBMP_global('SUM', stat3DG, root=1, LDREPROD=.true.)
              if ( idim4 .le. 2*sta(j)%nbitm ) then
                where (stat3DG==0. .and. mask_undef) stat3DG=badvalue
              endif
              statgridSOL(j)%StatH(idim1,idim2,idim3,idim4,idim5,1)%stat2D(:,:)=&
                   real(stat3DG(:,:),kind=kind(statgridSOL(j)%StatH(1,1,1,1,1,1)%stat2D))
            enddo
           enddo
          enddo
         enddo
        enddo
        deallocate(stat3DG,mask_undef)
      endif

      if ( sta(j)%fovgrib == 'y') then
        nscans=max(1,sta(j)%nbbin2)
        nbgrlat=int(180/sta(j)%zhlat)
        nbgrlon=int(360/sta(j)%zhlon)
        allocate(stat4DG(nbgrlat,nbgrlon))
        allocate(mask_undef(nbgrlat,nbgrlon))
        if (.not.sta(j)%lfov) then
          if (.not.allocated(statgridFV))  then
            allocate(statgridFV(maxstats))
          endif
          allocate(statgridFV(j)%StatFV(ntslot,nlevs,nbparams,nbflags,nscans))
          do idim1=1, ntslot
           do idim2=1, nlevs
            do idim3=1, nbparams
             do idim4=1, nbflags
              do idim5=1, nscans
                allocate(&
       &        statgridFV(j)%StatFV(idim1,idim2,idim3,idim4,idim5)%stat2D(nbgrlat,nbgrlon))
                statgridFV(j)%StatFV(idim1,idim2,idim3,idim4,idim5)%stat2D(:,:)=0.
              enddo
             enddo
            enddo
           enddo
          enddo
          sta(j)%lfov=.true.
        endif
        do idim1=1, ntslot
         do idim2=1, nlevs
          do idim3=1, nbparams
           do idim4=1, nbflags
            do idim5=1, nscans
              stat4DG(:,:)=statgridFV(j)%StatFV(idim1,idim2,idim3,idim4,idim5)%stat2D(:,:)
              mask_undef=.false.
              where (stat4DG==badvalue) 
                stat4DG=0.
                mask_undef=.true.
              end where
              call ODBMP_global('SUM', stat4DG, root=1, LDREPROD=.true.)
              if ( idim4 .le. 2*sta(j)%nbitm ) then
                where (stat4DG==0. .and. mask_undef) stat4DG=badvalue
              endif
              statgridFV(j)%StatFV(idim1,idim2,idim3,idim4,idim5)%stat2D(:,:)=&
                   real(stat4DG(:,:),kind=kind(statgridFV(j)%StatFV(1,1,1,1,1)%stat2D))
            enddo
           enddo
          enddo
         enddo
        enddo
        deallocate(stat4DG,mask_undef)
      endif

      if ( sta(j)%locgrib == 'y') then
        nscans=max(1,sta(j)%nbbin2)
        if (sta(j)%fovgrib == 'y') nscans=1
        if (sta(j)%orbitstat == 'y') nscans=2
        nbgrlon=int(360/sta(j)%zloclon)
        nbgrlat=int(180/sta(j)%zloclat)
        allocate(stat2DG(nbgrlat,nbgrlon))
        allocate(mask_undef(nbgrlat,nbgrlon))

        if (.not.sta(j)%lloc) then
          if (.not.allocated(statgridloc))  then
            allocate(statgridloc(maxstats))
          endif
          allocate(statgridloc(j)%StatH(ntslot,nlevs,nscans,nbparams,nbflags,nsurfs))
          do idim1=1, ntslot
           do idim2=1, nlevs
            do idim3=1, nscans
             do idim4=1, nbparams
              do idim5=1, nbflags
               do idim6=1, nsurfs
                 allocate(statgridloc(j)%StatH(idim1,idim2,idim3,idim4,idim5,idim6)%stat2D(nbgrlat,nbgrlon))
                 statgridloc(j)%StatH(idim1,idim2,idim3,idim4,idim5,idim6)%stat2D(:,:)=0.
               enddo
              enddo
             enddo
            enddo
           enddo
          enddo
          sta(j)%lloc=.true.
        endif

        do idim1=1, ntslot
         do idim2=1, nlevs
          do idim3=1, nscans
           do idim4=1, nbparams
            do idim5=1, nbflags
             do idim6=1, nsurfs
               stat2DG(:,:)=statgridloc(j)%StatH(idim1,idim2,idim3,idim4,idim5,idim6)%stat2D(:,:)
               mask_undef=.false.
               where (stat2DG==badvalue)
                 stat2DG=0.
                 mask_undef=.true.
               end where
               call ODBMP_global('SUM', stat2DG, root=1, LDREPROD=.true.)
               if ( idim4 .le. 2*sta(j)%nbitm ) then
                 where (stat2DG==0. .and. mask_undef) stat2DG=badvalue
               endif
               statgridloc(j)%StatH(idim1,idim2,idim3,idim4,idim5,idim6)%stat2D(:,:)=&
                   real(stat2DG(:,:),kind=kind(statgridloc(j)%StatH(1,1,1,1,1,1)%stat2D))
             enddo
            enddo
           enddo
          enddo
         enddo
        enddo
        deallocate(stat2DG,mask_undef)
      endif


      if (sta(j)%scatwrite == 'y' .and. .not.sta(j)%lscat) then
        if (.not.allocated(statscat))  then
          allocate(statscat(maxstats))
          nullify(statscat(j)%ScatG)
        endif
        allocate(statscat(j)%ScatG(sta(j)%nbscatareas,nlevs,sta(j)%nbscateritems))
        allocate(sta(j)%lscatitem(nlevs,sta(j)%nbscateritems))
        call iniscat(j)
        sta(j)%lscat=.true.
      endif

      if (sta(j)%scatwrite == 'y' .and. sta(j)%lscat) then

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
           if (sta(j)%lscatitem(idim3,idim2)) then
            allocate(stat3D(nbflags,statscat(j)%ScatG(idim1,idim3,idim2)%nxscat,&
              statscat(j)%ScatG(idim1,idim3,idim2)%nyscat))
            pmaxx(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zmaxx(:)
            pmaxy(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zmaxy(:)
            pminx(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zminx(:)
            pminy(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zminy(:)
            psumx(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zsumx(:)
            psumy(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zsumy(:)
            psumxx(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zsumxx(:)
            psumyy(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zsumyy(:)
            psumxy(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zsumxy(:)
            psumxy2(:)=statscat(j)%ScatG(idim1,idim3,idim2)%zsumxy2(:)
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
                 &  real(stat3D(:,:,:),kind(statscat(j)%ScatG(1,1,1)%scat4D))
            endif
            deallocate(stat3D)
           endif
          enddo
         enddo
        enddo
        deallocate(pmaxx,pmaxy,pminx,pminy,psumx,psumy,psumxx,psumyy,psumxy,psumxy2)
      endif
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
     if (sum(sta(j)%pop(:,:,:,:)) .gt. 0) sta(j)%lldata=.true.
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
