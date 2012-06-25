PROGRAM obstat_grib_tools
!
!  DESCRIPTION
!  -----------
!     Performs Arithmetic operations on obstat grib files :
!         1- Multiplication/Addition/Substruction of several gribs
!         2- Multiplication of gribs by a factor
!     The arithmetic operations can be done :
!         1- Involving the data counts
!         2- Without condideration of the data counts
!
!  INTERFACE
!  ---------
!     Standalone program using namelist
!
!  EXTERNALS
!  ---------
!     GRIB_API
!
!  MODIFICATIONS
!  -------------
!     M. DAHOUI         ECMWF         2010/04        *Original*
!

use grib_api

implicit none 

integer, parameter  :: iundef=-9999
real, parameter     :: rundef=9999.

integer, parameter  :: &
    maxfields=14      ,&!
    maxflag=5         ,&
    maxscans=90       ,&
    maxhours=24       ,&
    maxchan=366       ,&
    maxsurfs=4         ,&
    maxsteps=1000

integer :: calcmethod, nfiles, outchan

integer :: nrlat, nrlon, nbrpts
integer :: ivar,iflag_gr, ichan_gr, ichan2_gr, isurf_gr
integer :: igrib, igrib2,ifile,ifile_out
integer :: iyymmddhh, itime, idate,ip, count_t, isurf
integer :: i,if,ich,ik,il
integer :: it,ict,iret
integer :: dataDate,dataTime,yy,mm,dd,hh
integer :: yy_end(maxsteps),mm_end(maxsteps),dd_end(maxsteps),hh_end(maxsteps)
integer :: nchans, nflags, nfields, nscans, nsurfs
integer :: ichan, ichan2, iflag, ifield, iscan, istep, iparam
integer :: idx_nbr=-1


integer, allocatable :: times_in(:)
integer, dimension(maxchan) :: ichans=-1
integer, dimension(maxchan) :: ichans2=-1
integer, dimension(maxflag) :: iflags=-1
integer, dimension(maxfields):: ifields=-1
integer, dimension(maxsteps):: itimes=-1
integer, dimension(maxsteps):: idates=-1
integer, dimension(maxscans):: iscans=-1
integer, dimension(maxsurfs):: isurfs=-1
real, dimension(maxchan) :: factors=1


real, allocatable :: &
    array(:,:,:,:,:,:)  ,&
    array2(:),&
    array3(:,:,:,:,:,:)  ,&
    array4(:,:,:,:,:,:)  ,&
    zrms(:,:,:,:)

character (len=240)::file_gr="",&
                     file_gr_out=""

character (len=10) :: add_key

logical :: lct, lpress

logical :: ltime=.false., lchan=.true., lsurf=.false., lflag=.false.

logical :: lnormalized=.true.

integer :: tmpl, icodetype, ivarno, igsat, igsensor,idatastream,ifov
real    :: zgrnorth, zgrsouth, zgrwest, zgreast

integer :: tmpl_1, icodetype_1, ivarno_1, igsat_1, igsensor_1, idatastream_1    ,&
           nbrpts_1, nrlat_1 
real    :: zgrnorth_1, zgrsouth_1, zgrwest_1,&
           zgreast_1
character (len=20) :: cgrid,cgrid_1

 NAMELIST /input/file_gr,nfiles,factors,calcmethod,outchan

!-------------------------------------------------------------------------------
! Begin program sat_geo_plot
!-------------------------------------------------------------------------------

 lpress=.false.
 PRINT*,'BEGIN of add_grib.F90'


 read(*,input)

 if (TRIM(file_gr) == "" ) then
   PRINT*, "No grib file to add. Abort"
   STOP
 endif

!-------------------------------------------------------------------------------
! Section 2b: Read the data
!-------------------------------------------------------------------------------
  allocate(times_in(maxsteps))
  times_in=-1

! First Loop on the grib file to get the list of flags and check consistency
! This avoids memory problems by treating each flag separately

  call grib_open_file(ifile,file_gr,'r')
  call grib_new_from_file(ifile,igrib, iret)

  count_t=1
  ict=1
  lct=.false.
  nflags=1
  nscans=1
  nfields=1
  nchans=1
  nsurfs=1
  DO WHILE (iret /= GRIB_END_OF_FILE)
     call grib_get(igrib,'dataDate',idate)
     call grib_get(igrib,'dataTime',itime)
     iyymmddhh=(idate*100)+itime/100
     call grib_get(igrib,'yearOfEndOfOverallTimeInterval',yy)
     call grib_get(igrib,'monthOfEndOfOverallTimeInterval',mm)
     call grib_get(igrib,'dayOfEndOfOverallTimeInterval',dd)
     call grib_get(igrib,'hourOfEndOfOverallTimeInterval',hh)
     if ( count_t == 1 ) then
        times_in(count_t)=iyymmddhh
        dataDate=idate
        dataTime=itime
        yy_end(count_t)=yy
        mm_end(count_t)=mm
        dd_end(count_t)=dd
        hh_end(count_t)=hh
        idates(count_t)=idate
        itimes(count_t)=itime
        count_t=count_t+1
     else
        lct=.false.
        looptime1: do i=1, count_t-1
          if ( iyymmddhh == times_in(i) ) then
             ict=i
             lct=.true.
            exit looptime1
          endif
        enddo looptime1
        if (.not.lct) then
           times_in(count_t)=iyymmddhh
           ict=count_t
           yy_end(count_t)=yy
           mm_end(count_t)=mm
           dd_end(count_t)=dd
           hh_end(count_t)=hh
           idates(count_t)=idate
           itimes(count_t)=itime
           count_t=count_t+1
        endif
     endif
!   get GRIB keys for use in the consistency checks and define the list of flags
     call grib_get(igrib,'gridType',cgrid)
     call grib_get(igrib,'codeType',icodetype)
     call grib_get(igrib,'varno',ivarno)
     call grib_get(igrib,'platform',igsat)
     call grib_get(igrib,'instrument',igsensor)
     call grib_get(igrib,'dataStream',idatastream)
     call grib_get(igrib,'scanPosition',ifov)
     call grib_get(igrib,'mask',isurf_gr)
     call grib_get(igrib,'productDefinitionTemplateNumber',tmpl)

     call grib_get(igrib,'latitudeOfFirstGridPointInDegrees',zgrnorth)
     call grib_get(igrib,'longitudeOfFirstGridPointInDegrees',zgrwest)
     call grib_get(igrib,'latitudeOfLastGridPointInDegrees',zgrsouth)
     call grib_get(igrib,'longitudeOfLastGridPointInDegrees',zgreast)
     call grib_get(igrib,'numberOfPointsAlongAMeridian',nrlat)
     call grib_get(igrib,'numberOfDataPoints',nbrpts)
     call grib_get(igrib,'dataSelection',iflag_gr)
     call grib_get(igrib,'observationDiagnostic',ivar)
     call grib_get(igrib,'scaledValueOfFirstFixedSurface',ichan_gr)
     call grib_get(igrib,'scaledValueOfSecondFixedSurface',ichan2_gr)
     if ( ichan2_gr /= -1) lpress=.true.

! Checking the consistency of GRIB specifications 
     if (ict==1) then
        icodetype_1=icodetype
        ivarno_1=ivarno
        igsat_1=igsat
        igsensor_1=igsensor
        idatastream_1=idatastream
        tmpl_1=tmpl
        zgrnorth_1=zgrnorth
        zgrwest_1=zgrwest
        zgrsouth_1=zgrsouth
        zgreast_1=zgreast
        nrlat_1=nrlat
        nbrpts_1=nbrpts
        cgrid_1=cgrid
     else
        if (zgrnorth_1.ne.zgrnorth .or. zgrwest_1.ne.zgrwest .or. zgrsouth_1.ne.zgrsouth  &
             .or. zgreast_1.ne.zgreast .or. nrlat_1.ne.nrlat .or. nbrpts_1.ne.nbrpts      &
             .or. trim(cgrid_1).ne.trim(cgrid) .or. icodetype_1.ne.icodetype              &
             .or. ivarno_1.ne.ivarno .or. igsat_1.ne.igsat .or. tmpl_1.ne.tmpl      &
             .or. igsensor_1.ne.igsensor) then
           PRINT*, 'GRIB messages specifications are not homogeneous inside the file. Abort'
           STOP
        endif
     endif

     iflag=-1
     if (nflags == 1) then
       iflags(nflags)=iflag_gr
       iflag=nflags
       nflags=nflags+1
     else
       do i=1, nflags-1
         if (iflags(i)==iflag_gr) iflag=i 
       enddo
       if (iflag==-1) then
         iflags(nflags)=iflag_gr
         iflag=nflags
         nflags=nflags+1
       endif
     endif

     ichan=-1
     if (nchans == 1) then
       ichans(nchans)=ichan_gr
       if (lpress) ichans2(nchans)=ichan2_gr
       ichan=nchans
       nchans=nchans+1
     else
       do i=1, nchans-1
         if (lpress) then
           if (ichans(i)==ichan_gr .and. ichans2(i)==ichan2_gr) ichan=i 
         else
           if (ichans(i)==ichan_gr) ichan=i 
         endif
       enddo
       if (ichan==-1) then
         ichans(nchans)=ichan_gr
         if (lpress) ichans2(nchans)=ichan2_gr
         ichan=nchans
         nchans=nchans+1
       endif
     endif

     iscan=-1
     if (nscans == 1) then
       iscans(nscans)=ifov
       iscan=nscans
       nscans=nscans+1
     else
       do i=1, nscans-1
         if (iscans(i)==ifov) iscan=i 
       enddo
       if (iscan==-1) then
         iscans(nscans)=ifov
         iscan=nscans
         nscans=nscans+1
       endif
     endif

     isurf=-1
     if (nsurfs == 1) then
       isurfs(nsurfs)=isurf_gr
       isurf=nsurfs
       nsurfs=nsurfs+1
     else
       do i=1, nsurfs-1
         if (isurfs(i)==isurf_gr) isurf=i 
       enddo
       if (isurf==-1) then
         isurfs(nsurfs)=isurf_gr
         isurf=nsurfs
         nsurfs=nsurfs+1
       endif
     endif

     ifield=-1
     if ( nfields == 1) then
        ifields(nfields)=ivar
        ifield=nfields
        nfields=nfields+1
     else
       do i=1, nfields-1
         if (ifields(i)==ivar) ifield=i 
       enddo
       if (ifield==-1) then
         ifields(nfields)=ivar
         ifield=nfields
         nfields=nfields+1
       endif
     endif

     call grib_release(igrib)
     call grib_new_from_file(ifile,igrib, iret)
  enddo 
  call grib_close_file(ifile)
  nflags=nflags-1
  nscans=nscans-1
  nchans=nchans-1
  nfields=nfields-1
  count_t=count_t-1
  nsurfs=nsurfs-1

  if (any(ifields==198)) lnormalized=.false.

  write(file_gr_out,'(A,A)') TRIM(file_gr),'_new'
  call grib_open_file(ifile_out,file_gr_out,'w')

  do if=1, nflags
    call grib_open_file(ifile,file_gr,'r')
    call grib_new_from_file(ifile,igrib, iret)

    ichan=-1
    iscan=-1
    istep=-1
    isurf=-1
    Print*, 'Reading data for flag ', iflags(if)
    LOOP: DO WHILE (iret /= GRIB_END_OF_FILE)
  
       call grib_get(igrib,'dataDate',idate)
       call grib_get(igrib,'dataTime',itime)
       iyymmddhh=(idate*100)+itime/100
       call grib_get(igrib,'scanPosition',ifov)
       call grib_get(igrib,'numberOfDataPoints',nbrpts)
       call grib_get(igrib,'dataSelection',iflag_gr)
       call grib_get(igrib,'observationDiagnostic',ivar)
       call grib_get(igrib,'mask',isurf_gr)
       call grib_get(igrib,'scaledValueOfFirstFixedSurface',ichan_gr)
       if (lpress) call grib_get(igrib,'scaledValueOfSecondFixedSurface',ichan2_gr)

       if (iflag_gr.ne.iflags(if)) then
         call grib_release(igrib)
         call grib_new_from_file(ifile,igrib, iret)
         cycle loop
       endif

       do i=1, count_t
          if (times_in(i) == iyymmddhh) istep=i
       enddo
       do i=1, nscans
          if (iscans(i) == ifov) iscan=i
       enddo
       if (iscan == -1 .or. istep == -1) cycle loop

       do i=1, nsurfs
          if (isurfs(i) == isurf_gr) isurf=i
       enddo
       if (isurf == -1 .or. istep == -1) cycle loop

       if (.not.allocated(array)) then
          allocate(array(nfields,nchans,nscans,nsurfs,count_t,nbrpts))
          allocate(array2(nbrpts))
          array2=0.
          array=0.
       endif
  
       do i=1, nchans
         if (lpress) then
           if (ichans(i)==ichan_gr .and. ichans2(i)==ichan2_gr) ichan=i 
         else
           if (ichans(i)==ichan_gr) ichan=i 
         endif
       enddo

       do i=1, nfields
         if (ifields(i)==ivar) ifield=i 
         if (idx_nbr==-1 .and. (ifields(i)== 198 .or. ifields(i)== 197 .or. ifields(i)== 199) ) idx_nbr=i
       enddo

       call grib_get(igrib,'values',array2)

       where (array2 .ne. rundef) array(ifield,ichan,iscan,isurf,istep,:)=array(ifield,ichan,iscan,isurf,istep,:)+array2 
  
       call grib_release(igrib)
       call grib_new_from_file(ifile,igrib, iret)
    end do LOOP
    call grib_close_file(ifile)

    deallocate(array2)

    if (.not.lnormalized) then

     if (calcmethod ==0) then

       if (.not.allocated(array3)) then
         allocate(array3(nfields,1,nscans,nsurfs,count_t,nbrpts))
         array3=0.
       endif

       do i=1, nfields
         do ich=1, nchans
           if ( (i .ne. idx_nbr) .and. mod(ifields(i),2) .eq. 0) then
             array3(i,1,:,:,:,:)=array3(i,1,:,:,:,:)+factors(ich)*array(i,ich,:,:,:,:)
           elseif ( i == idx_nbr ) then
             array3(i,1,:,:,:,:)=array3(i,1,:,:,:,:)+array(i,ich,:,:,:,:)
           else
             array3(i,1,:,:,:,:)=array3(i,1,:,:,:,:)+array(i,ich,:,:,:,:)*(factors(ich)**2)
           endif
         enddo
       enddo

! Adding GRIBs
      Print*, 'Adding data for flag ',iflags(if)
      do i=1, nfields
         if ( (i .ne. idx_nbr) .and. mod(ifields(i),2) .eq. 0) then
           where (array3(idx_nbr,1,:,:,:,:) /= 0 ) 
              array(i,1,:,:,:,:)=array3(i,1,:,:,:,:)/array3(idx_nbr,1,:,:,:,:)
           end where
         elseif (i == idx_nbr) then
           array(i,1,:,:,:,:)=array3(idx_nbr,1,:,:,:,:)
         endif
       enddo

       do i=1, nfields
          if ( (i .ne. idx_nbr) .and. mod(ifields(i),2) .eq. 1) then
            ifield=ifields(i)
            ik=-1
            do il=1, nfields
               if (ifields(il) == ifield-1) ik=il
            enddo
            if (ik==-1)  STOP
              where ( array3(idx_nbr,1,:,:,:,:) /= 0 )
               array(i,1,:,:,:,:)=array3(i,1,:,:,:,:)/array3(idx_nbr,1,:,:,:,:)-&
                     array(ik,1,:,:,:,:)**2
               array(i,1,:,:,:,:)=sqrt(max(0.,array(i,1,:,:,:,:)))
              end where
            endif
       enddo

     else

       if (.not.allocated(array3)) then
         allocate(array3(nfields,nchans,nscans,nsurfs,count_t,nbrpts))
         array3=0.
       endif

       do i=1, nfields
         if ( (i .ne. idx_nbr) .and. mod(ifields(i),2) .eq. 0) then
           where (array(idx_nbr,:,:,:,:,:) /= 0 ) 
              array(i,:,:,:,:,:)=array(i,:,:,:,:,:)/array(idx_nbr,:,:,:,:,:)
           end where
         elseif (i == idx_nbr) then
           array(i,:,:,:,:,:)=array(idx_nbr,:,:,:,:,:)
         endif
       enddo

       do i=1, nfields
          if ( (i .ne. idx_nbr) .and. mod(ifields(i),2) .eq. 1) then
            ifield=ifields(i)
            ik=-1
            do il=1, nfields
               if (ifields(il) == ifield-1) ik=il
            enddo
            if (ik==-1)  STOP
              where ( array(idx_nbr,:,:,:,:,:) /= 0 )
               array(i,:,:,:,:,:)=array(i,:,:,:,:,:)/array(idx_nbr,:,:,:,:,:)-&
                     array(ik,:,:,:,:,:)**2
               array(i,:,:,:,:,:)=sqrt(max(0.,array(i,:,:,:,:,:)))
              end where
          endif
       enddo

      
      where (array(:,1,:,:,:,:)/=rundef) array(:,1,:,:,:,:)=array(:,1,:,:,:,:)*factors(1)
       do ich=2, nchans
          where (array(:,ich,:,:,:,:)/=rundef) array3(:,ich,:,:,:,:)=array(:,ich,:,:,:,:)*factors(ich)
          array(:,1,:,:,:,:)=array(:,1,:,:,:,:)+array3(:,ich,:,:,:,:)
       enddo 
     endif
     if (allocated(array3)) deallocate(array3)

   else

     if (calcmethod == 0 ) then
      Print*, 'Adding data for flag ',iflags(if)
       if (.not.allocated(array3)) then
         allocate(array3(nfields,1,nscans,nsurfs,count_t,nbrpts))
         allocate(array4(nfields,1,nscans,nsurfs,count_t,nbrpts))
         allocate(zrms(nscans,nsurfs,count_t,nbrpts))
         array3=0.
         array4=0.
         zrms(:,:,:,:)=0.
       endif

       do ich=1, nchans
        do i=1, nfields
         if (i==idx_nbr) then
             array3(i,1,:,:,:,:)=array3(i,1,:,:,:,:)+array(i,ich,:,:,:,:)
         elseif (mod(ifields(i),2) .eq. 0) then
           where (array(i,ich,:,:,:,:) /= rundef) &
             array3(i,1,:,:,:,:)=array3(i,1,:,:,:,:)+factors(ich)*array(i,ich,:,:,:,:)*array(idx_nbr,ich,:,:,:,:)
         endif
        enddo
       enddo

       do ich=1, nchans
         do i=1, nfields
            if ( i .ne. idx_nbr .and. mod(ifields(i),2) .eq. 1) then
              ifield=ifields(i)
              ik=-1
              do il=1, nfields
                if (ifields(il) == ifield-1) ik=il
              enddo
              if (ik==-1)  STOP
              where (array(i,ich,:,:,:,:) /= rundef .and. array(ik,ich,:,:,:,:) /= rundef) 
                zrms(:,:,:,:)=((factors(ich)*array(i,ich,:,:,:,:))**2)+((factors(ich)*array(ik,ich,:,:,:,:))**2)
                zrms(:,:,:,:)=zrms(:,:,:,:)*array(idx_nbr,ich,:,:,:,:) 
                array3(i,1,:,:,:,:)=array3(i,1,:,:,:,:)+zrms(:,:,:,:)
                array4(i,1,:,:,:,:)=array4(i,1,:,:,:,:)+(factors(ich)*array(ik,ich,:,:,:,:)*array(idx_nbr,ich,:,:,:,:))
              end where
            endif
         enddo
       enddo

       do i=1, nfields
         if ( i == idx_nbr ) then
           array(i,1,:,:,:,:)=array3(idx_nbr,1,:,:,:,:)
         elseif ( mod(ifields(i),2) .eq. 0 ) then
           where (array3(idx_nbr,1,:,:,:,:)/=0) 
             array(i,1,:,:,:,:)=array3(i,1,:,:,:,:)/array3(idx_nbr,1,:,:,:,:)
           end where
         endif
       enddo


       do i=1, nfields
          if ( i /= idx_nbr .and. mod(ifields(i),2) .eq. 1 ) then
            where (array3(idx_nbr,1,:,:,:,:)/=0.)
              array4(i,1,:,:,:,:)=array4(i,1,:,:,:,:)/array3(idx_nbr,1,:,:,:,:)
              array3(i,1,:,:,:,:)=(array3(i,1,:,:,:,:)/array3(idx_nbr,1,:,:,:,:))-&
               (array4(i,1,:,:,:,:)**2)
              array(i,1,:,:,:,:)=sqrt(max(0.,array3(i,1,:,:,:,:)))
            end where
          endif
       enddo

       if (allocated(array3)) deallocate(array3)
       if (allocated(array4)) deallocate(array4)
       if (allocated(zrms)) deallocate(zrms)

     else

      Print*, 'Adding data for flag ',iflags(if)
       if (.not.allocated(array3)) then
         allocate(array3(nfields,1,nscans,nsurfs,count_t,nbrpts))
         array3=0.
       endif

       do ich=1, nchans
         where (array(:,ich,:,:,:,:) /= rundef) &
             array3(:,1,:,:,:,:)=array3(:,1,:,:,:,:)+factors(ich)*array(:,ich,:,:,:,:)
       enddo

       array(:,1,:,:,:,:)=array3(:,1,:,:,:,:)

       if (allocated(array3)) deallocate(array3)
     endif
   endif

    do i=1, nfields
      if (i .ne. idx_nbr) then
        where(array(i,:,:,:,:,:)==0) array(i,:,:,:,:,:)=rundef
      endif
    enddo

  
! Generation of the resulted grib file

    call grib_open_file(ifile,file_gr,'r')
    call grib_new_from_file(ifile,igrib2, iret)
    call grib_close_file(ifile)

    do istep=1, count_t
      do iscan=1, nscans
        do isurf=1, nsurfs
          do i=1, nfields
             iparam=ifields(i)
             if (i==idx_nbr) iparam=197

             call grib_set(igrib2,"bitsPerValue", 16)
             call grib_set(igrib2,"decimalScaleFactor", 0)

             call grib_set(igrib2,"dataDate", idates(istep))
             call grib_set(igrib2,"dataTime", itimes(istep))
             call grib_set(igrib2,'yearOfEndOfOverallTimeInterval',yy_end(istep))
             call grib_set(igrib2,'monthOfEndOfOverallTimeInterval',mm_end(istep))
             call grib_set(igrib2,'dayOfEndOfOverallTimeInterval',dd_end(istep))
             call grib_set(igrib2,'hourOfEndOfOverallTimeInterval',hh_end(istep))
             call grib_set(igrib2,"observationDiagnostic",iparam)
             call grib_set(igrib2,"scaledValueOfFirstFixedSurface", outchan)
             call grib_set(igrib2,"dataSelection", iflags(if))
             call grib_set(igrib2,"scanPosition", iscans(iscan))
             call grib_set(igrib2,"mask", isurfs(isurf))
             call grib_set(igrib2,'values',array(i,1,iscan,isurf,istep,:))
             call grib_write(igrib2,ifile_out)
          enddo
        enddo
      enddo
    enddo
    call grib_release(igrib2)

    deallocate(array)

enddo

deallocate(times_in)
call grib_close_file(ifile_out)

end
