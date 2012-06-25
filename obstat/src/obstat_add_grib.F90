PROGRAM obstat_add_grib
!
! DESCRIPTION
! -----------
!
! Accumulate non normalised gridded statistics. It updates also the end time
! validity of statistics
! The program input is a single file containing previous non-normalized stats
! concatenated with the statistics to accumulate
! The program starts by browsing the file the know its content (nbr channels, flags, ...)
! Having these info, the program accumulate stats with respect to statistics structure 
! Checks are performed to ensure the consistency of metadata associated to statistics to 
! accumulate
!
! INTERFACE
! ---------
!  Standalone program obstat_add_grib
!
! EXTERNAL
! --------
!  GRIB_API
!
!
! MODIFICATION
! ------------
!
! M. DAHOUI           ECMWF        2009/01       *Original*        
!
use grib_api

implicit none 

integer, parameter  :: iundef=-9999
real, parameter     :: rundef=9999.

integer, parameter  :: &
    maxfields=15      ,&!
    maxflag=5        ,&
    maxscans=90      ,&
    maxphases=2      ,&
    maxhours=24      ,&
    maxchan=366      ,&
    maxsteps=1000

integer :: nrlat, nrlon, nbrpts
integer :: ivar,iflag_gr, ichan_gr, ichan2_gr, iphase_gr
integer :: igrib, igrib2,ifile
integer :: iyymmddhh
integer :: itime, idate,ip, count_t
integer :: i,if,ich,ik,il
integer :: it,ict,iret
integer :: dataDate,dataTime,yy,mm,dd,hh
integer :: yy_end(maxhours),mm_end(maxhours),dd_end(maxhours),hh_end(maxhours)
integer :: nchans, nflags, nfields, nscans, nhours, nphases
integer :: ichan, ichan2, iflag, ifield, iscan, ihour, iphase
integer :: maxch


integer, allocatable :: times_in(:)
integer, dimension(maxchan) :: ichans=-1
integer, dimension(maxchan) :: ichans2=-1
integer, dimension(maxchan) :: ifiles_out=-1
integer, dimension(maxflag) :: iflags=-1
integer, dimension(maxfields):: ifields=-1
integer, dimension(maxhours):: ihours=-1
integer, dimension(maxhours):: idates=-1
integer, dimension(maxscans):: iscans=-1
integer, dimension(maxphases):: iphases=-1


real, allocatable :: &
    array(:,:,:,:,:,:,:)  ,&
    array_num(:,:,:,:,:,:),&
    array2(:)

character (len=240)::file_gr="",&
                     file_gr_o="",&
                     file_gr_out=""

character (len=4)  :: clev="_CH_"

logical :: lct, lpress, lsplit=.true.

integer :: tmpl, icodetype, ivarno, igsat, igsensor,idatastream,ifov
real    :: zgrnorth, zgrsouth, zgrwest, zgreast

integer :: tmpl_1, icodetype_1, ivarno_1, igsat_1, igsensor_1, idatastream_1    ,&
           nbrpts_1, nrlat_1 
real    :: zgrnorth_1, zgrsouth_1, zgrwest_1,&
           zgreast_1
character (len=20) :: cgrid,cgrid_1

!-------------------------------------------------------------------------------
! Begin program sat_geo_plot
!-------------------------------------------------------------------------------

 NAMELIST /input/file_gr,file_gr_o,lsplit

 lpress=.false.
 PRINT*,'BEGIN of obstat_add_grib.F90'


 read(*,input)

 if (file_gr_o=="") file_gr_o=trim(file_gr)

 if (TRIM(file_gr) == "" ) then
   PRINT*, "No grib file to add. Abort"
   STOP
 endif

 maxch=maxchan


!-------------------------------------------------------------------------------
! Section 2b: Read the data
!-------------------------------------------------------------------------------

  allocate(times_in(maxsteps))

! First Loop on the grib file to get the list of flags and check consistency
! This avoids memory problems by treating each flag separately

  call grib_open_file(ifile,file_gr,'r')
  call grib_new_from_file(ifile,igrib, iret)

  count_t=1
  ict=1
  lct=.false.
  nflags=1
  nscans=1
  nphases=1
  nhours=1
  nfields=1
  nchans=1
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
     call grib_get(igrib,'phase',iphase_gr)
     call grib_get(igrib,'productDefinitionTemplateNumber',tmpl)

     if (igsensor == 16) maxch=366
     if (igsensor == 11) maxch=366
  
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

     if (ivar==199) then
        PRINT*, 'Your grib file is already normalized. This program will stop'
        STOP
     endif

! Checking the consistency of GRIB metadata 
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

     ihour=-1
     if ( nhours == 1) then
         ihours(nhours)=itime
         idates(nhours)=idate
         yy_end(nhours)=yy
         mm_end(nhours)=mm
         dd_end(nhours)=dd
         hh_end(nhours)=hh
         ihour=nhours
         nhours=nhours+1
     else
       do i=1, nhours-1
         if (ihours(i)==itime) then
           ihour=i 
           idates(ihour)=min(idates(ihour),idate)
           yy_end(i)=yy
           mm_end(i)=mm
           dd_end(i)=dd
           hh_end(i)=hh
         endif
       enddo
       if (ihour==-1) then
         ihours(nhours)=itime
         idates(nhours)=idate
         ihour=nhours
         nhours=nhours+1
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

     iphase=-1
     if (nphases == 1) then
       iphases(nphases)=iphase_gr
       iphase=nphases
       nphases=nphases+1
     else
       do i=1, nphases-1
         if (iphases(i)==iphase_gr) iphase=i
       enddo
       if (iphase==-1) then
         iphases(nphases)=iphase_gr
         iphase=nphases
         nphases=nphases+1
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
  nhours=nhours-1
  nscans=nscans-1
  nphases=nphases-1
  nchans=nchans-1
  nfields=nfields-1
  count_t=count_t-1

  if (lpress)  clev='_PR_'
  if (.not.lpress) ichans2=ichans

! Define the output file name
  if (lsplit) then
   do ich=1, nchans
     write(file_gr_out,'(A,A4,I6.6,A1,I6.6,A1,I4.4,I2.2)') TRIM(file_gr_o),clev,&
     ichans(ich),'_',ichans2(ich),'.',yy_end(1),mm_end(1)
     call grib_open_file(ifiles_out(ich),file_gr_out,'w')
   enddo
  else
     write(file_gr_out,'(A,A4)') TRIM(file_gr_o),'_new'
     call grib_open_file(ifiles_out(1),file_gr_out,'w')
  endif

  call grib_open_file(ifile,file_gr,'r')
  call grib_new_from_file(ifile,igrib, iret)

  ihour=-1
  ichan=-1
  iscan=-1
  iphase=-1
  iflag=-1
  Print*, 'Reading data'
  LOOP: DO WHILE (iret /= GRIB_END_OF_FILE)
  
       call grib_get(igrib,'dataTime',itime)
       call grib_get(igrib,'scanPosition',ifov)
       call grib_get(igrib,'phase',iphase_gr)
       call grib_get(igrib,'numberOfDataPoints',nbrpts)
       call grib_get(igrib,'dataSelection',iflag_gr)
       call grib_get(igrib,'observationDiagnostic',ivar)
       call grib_get(igrib,'scaledValueOfFirstFixedSurface',ichan_gr)
       if (lpress) call grib_get(igrib,'scaledValueOfSecondFixedSurface',ichan2_gr)

       do i=1, nflags
          if (iflags(i) == iflag_gr) iflag=i
       enddo
       do i=1, nhours
          if (ihours(i) == itime) ihour=i
       enddo
       do i=1, nscans
          if (iscans(i) == ifov) iscan=i
       enddo
       if (iscan == -1 .or. ihour == -1) cycle loop

       do i=1, nphases
          if (iphases(i) == iphase_gr) iphase=i
       enddo
       if (iphase == -1 .or. ihour == -1) cycle loop

       if (.not.allocated(array)) then
          allocate(array(nfields,nchans,nflags,nscans,nphases,nhours,nbrpts))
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
       enddo

       call grib_get(igrib,'values',array2)

       where (array2 .ne. rundef) &
         & array(ifield,ichan,iflag,iscan,iphase,ihour,:)=array(ifield,ichan,iflag,iscan,iphase,ihour,:)+array2 
  
       call grib_release(igrib)
       call grib_new_from_file(ifile,igrib, iret)
    end do LOOP
    call grib_close_file(ifile)

    deallocate(array2)
    allocate(array_num(nchans,nflags,nscans,nphases,nhours,nbrpts))

! Adding GRIBs
    Print*, 'Adding data'
    do i=1, nfields
      if ( ifields(i) .ne. 198 ) then
        where(array(i,:,:,:,:,:,:)==0) array(i,:,:,:,:,:,:)=rundef
      endif
    enddo

  
! Generation of the resulted grib file

    call grib_open_file(ifile,file_gr,'r')
    call grib_new_from_file(ifile,igrib2, iret)
    call grib_close_file(ifile)

    do ihour=1, nhours
       do iscan=1, nscans
        do iphase=1, nphases
         do ich=1, nchans
          do iflag=1, nflags
           do i=1, nfields
             call grib_set(igrib2,"bitsPerValue", 16)
             call grib_set(igrib2,"decimalScaleFactor", 0)

             call grib_set(igrib2,"dataDate", idates(ihour))
             call grib_set(igrib2,"dataTime", ihours(ihour))
             call grib_set(igrib2,'yearOfEndOfOverallTimeInterval',yy_end(ihour))
             call grib_set(igrib2,'monthOfEndOfOverallTimeInterval',mm_end(ihour))
             call grib_set(igrib2,'dayOfEndOfOverallTimeInterval',dd_end(ihour))
             call grib_set(igrib2,'hourOfEndOfOverallTimeInterval',hh_end(ihour))
             call grib_set(igrib2,"observationDiagnostic",ifields(i))
             if (lpress) call grib_set(igrib2,"scaledValueOfSecondFixedSurface", ichans2(ich))
             call grib_set(igrib2,"scaledValueOfFirstFixedSurface", ichans(ich))
             call grib_set(igrib2,"dataSelection", iflags(iflag))
             call grib_set(igrib2,"scanPosition", iscans(iscan))
             call grib_set(igrib2,"phase", iphases(iphase))
             call grib_set(igrib2,'values',array(i,ich,iflag,iscan,iphase,ihour,:))
             if (lsplit) then
               call grib_write(igrib2,ifiles_out(ich))
             else
               call grib_write(igrib2,ifiles_out(1))
             endif
          enddo
         enddo
        enddo
       enddo
      enddo
    enddo
  call grib_release(igrib2)

  deallocate(array_num)
  deallocate(array)

deallocate(times_in)
if (lsplit) then
 do ich=1, nchans
  call grib_close_file(ifiles_out(ich))
 enddo
else
 call grib_close_file(ifiles_out(1))
endif

end
