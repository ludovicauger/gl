SUBROUTINE RunSPsetUp

      use mod_kons, only : jpim
      use mod_luio, only : nout 
      use mod_mpi
      use mod_nml, only : mxnradars
      use mod_domain, only : mgeom ,nsmax ,nmsmax, nlevmod
      use spectral
      use mod_flds, only : iptsparr, iwvnarr, InitializeModelSPFields 

      implicit none 

      integer(kind=jpim) :: i, ic, isp, jn, jm, jj, nn, spdim, jtsk, count, tag, ierror, spdimmx
      logical :: lprint=.FALSE.
     
!!!!!!!!!!!!!!!!!

      IF ( do_spectral ) THEN
      scale_spectral=.TRUE.
      CALL setup_spectral(mgeom)  
      ENDIF

      write(nout(myproc),*) 'RunSPSetUp: mgeom%truncx ',mgeom%truncx,' nmsmax ',nmsmax 
      write(nout(myproc),*) 'RunSPSetUp: mgeom%truncy ',mgeom%truncy,' nsmax ',nsmax 
      write(nout(myproc),*) 'RunSPSetUp: nspec ',nspec

      nn=nspec/4
      if ( mod(nspec,4) /= 0 ) then
      write(nout(myproc),*) 'RunSPsetUp:  mod(nspec,4) /= 0 ?'
      call flush(nout(myproc))
      call abort
      endif

      do i=1,ntasks
      iptsparr(i,1)=(i-1)*(nn/ntasks)+1
      iptsparr(i,2)=i*(nn/ntasks)
      enddo

      iptsparr(ntasks,2)=iptsparr(ntasks,2) + mod(nn,ntasks)
 
! sanity check
      
      if ( iptsparr(ntasks,2) /= nn ) then
      write(nout(myproc),*) 'RunSPsetUp:  Error(1) ',iptsparr(ntasks,2),nn
      call flush(nout(myproc))
      call abort
      endif

      iptsparr(1:ntasks,2)=iptsparr(1:ntasks,2)*4

      do i=2,ntasks
      iptsparr(i,1)=iptsparr(i-1,2)+1
      iptsparr(i,3)=iptsparr(i,2)-iptsparr(i,1)+1      
      enddo
      iptsparr(1,3)=iptsparr(1,2)

      do ic=1,ntasks
      write(nout(myproc),*) 'RunSPSetUp: proc=',ic,' iptsparr=',iptsparr(ic,1),iptsparr(ic,2),iptsparr(ic,3)
      enddo

!!!!!!!!!
      
      spdim=iptsparr(myproc,3)

      call InitializeModelSPFields(spdim)

      ic=0
      do jn=0,truncy
      do jm=0,insmax(jn)
      isp=ndim0g(jm)+4*jn 
      if ( isp < iptsparr(myproc,1) .or. isp > iptsparr(myproc,2) ) cycle 
      do jj=0,3
      ic=ic+1
      if ( ic > spdim .or. (isp+jj)-iptsparr(myproc,1)+1 > spdim ) then
      write(nout(myproc),*) 'RunSPsetUp:  Error(3) ',ic,spdim,(isp+jj)-iptsparr(myproc,1)+1 
      call flush(nout(myproc))
      call abort
      endif
      iwvnarr((isp+jj)-iptsparr(myproc,1)+1,1)=jn
      iwvnarr((isp+jj)-iptsparr(myproc,1)+1,2)=jm
      iwvnarr((isp+jj)-iptsparr(myproc,1)+1,3)=isp+jj
      enddo
      enddo
      enddo

! sanity check
    
      if ( ic /= spdim ) then
      write(nout(myproc),*) 'RunSPsetUp:  Error(4) ',ic,spdim 
      call flush(nout(myproc))
      call abort
      endif

      if ( lprint ) then
      do ic=1,spdim
      write(nout(myproc),*) 'RunSPSetUp: ',ic,iwvnarr(ic,1),iwvnarr(ic,2),iwvnarr(ic,3),' : ',iptsparr(myproc,1),iptsparr(myproc,2) 
      enddo
      endif

      call flush(nout(myproc))

END SUBROUTINE RunSPSetUp
