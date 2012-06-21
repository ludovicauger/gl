       PROGRAM odb2bufr
#include "tsmbkind.h"
!
!
!**** *odb2bufr*
!
!
!     Purpose.
!     --------
!
! 
!
!
!**   Interface.
!     ----------
!
!
!     Method.
!     -------
!
!
!
!
!
!     Externals.
!     ----------
!
!
!
!     Reference.
!     ----------
!
!
!
!     Author.
!     -------
!
!          M. Dragosavac    *ECMWF*       September 2001
!
!
!     Modifications.
!     --------------
!
!          NONE.
!---------------------------------------------------------------------------

 USE odb_module
 USE init_module
 USE odbaccess_module
 USE bufr_module
 USE odb2bufr_varindex_module
 USE getval_module


    implicit none


! Local variables

    INTEGER_M                 :: j
    INTEGER_M                 :: iret
    INTEGER_M                 :: narg
    INTEGER_M                 :: iargc
    INTEGER_M,save            :: iunit1
    INTEGER_M,save            :: iunit2
    INTEGER_M,save            :: iunit3
    INTEGER_M,save            :: iunit4
    INTEGER_M,save            :: ierr
    INTEGER_M                 :: ilen
    INTEGER_M                 :: ioffset

    character(len=256), dimension(100) :: carg
    character(len=10)                 :: copen
    character(len=256)                :: file
    character(len=256)                :: output_file
    character(len=3)                  :: current_no_updates
    character(len=4)                  :: quality
    logical  :: summary, qc, fos, dep

    INTEGER_M, parameter :: nsubtypes = 255
    logical LLtake(nsubtypes)

    INTEGER_M, parameter :: hdrfix_len = 3
    INTEGER_M hdrfix(hdrfix_len), ii_lat, ii_lon, ii_statid
    character(len=64) hdrfix_name(hdrfix_len)
    character(len=8) CLstatid
    REAL_B :: RAD2DEG, RDEGREE, RPI, ZARG
    RAD2DEG(ZARG) = RDEGREE * ZARG

    RPI    =_TWO_*ASIN(_ONE_)
    RDEGREE=180.0_JPRB/RPI

 
!----------------------------------------------------------------------------------------

!   Gete program argiuments


 file=' '
 output_file=' '
 current_no_updates=' '

 narg=iargc()

 if(narg < 2) then
    print*,'Usage -- odb2bufr -o outputfile -l db -u cnu -I include_subtype -E exclude_subtype'
    print*,'      outputfile   -- output file name'
    print*,'      db           -- data base name'
    print*,'      cnu          -- current number of updates'
    stop
 end if

 narg = min(narg,size(carg))
 do  j=1,narg
   call getarg(j,carg(j))
 end do

 copen='UNKNOWN'
 LLtake(:) = .FALSE.
 number_of_updates = 0

 do j=1,narg
   if(carg(j) == '-o') then
      output_file=carg(j+1)
   elseif(carg(j) == '-l') then
      dbname=carg(j+1)
   elseif(carg(j) == '-u') then
      current_no_updates=carg(j+1)
      read(current_no_updates,*) number_of_updates
   elseif(carg(j) == '-I') then
      read(carg(j+1),*) subtype
      if (subtype > 0 .and. subtype <= nsubtypes) then
        LLtake(subtype) = .TRUE.
      else if (subtype == 0) then
        LLtake(:) = .TRUE.
      endif
   elseif(carg(j) == '-E') then
      read(carg(j+1),*) subtype
      if (subtype > 0 .and. subtype <= nsubtypes) LLtake(subtype) = .FALSE.
   else
!      print*,'***Warning: Unrecognized argument="'//trim(carg(j))//'"'
      cycle
   end if
 end do

  print*,'Number of updates =',number_of_updates

  call getenv("SUMMARY",quality)
  if(quality == 'true') then
     summary=.true.
  else
     summary=.false.
  end if
  call getenv("QC",quality)
  if(quality == 'true') then
     qc=.true.
  else
     qc=.false.
  end if
  call getenv("FOS",quality)
  if(quality == 'true') then
     fos=.true.
  else
     fos=.false.
  end if
  call getenv("DEP",quality)
  if(quality == 'true') then
     dep=.true.
  else
     dep=.false.
  end if


! Initialize ODB
! --------------

 rc = ODB_init(myproc=myproc, nproc=nproc, pid=pid)


!  Open output file
!  ----------------

 call append_num(output_file, trim(output_file)//'.', myproc)

 iret=0
 call pbopen(iunit1,trim(output_file)//'.main','w',iret)
 if(iret == -1) then
    print*,'Open failed'
    call bexit(2)
 elseif(iret == -2) then
    print*,'Invalid output file name'
    call bexit(2)
 elseif(iret == -3) then
    print*,'Invalid open mode specified'
    call bexit(2)
 end if
 iret=0
 call pbopen(iunit2,trim(output_file)//'.qc','w',iret)
 if(iret == -1) then
    print*,'Open failed'
    call bexit(2)
 elseif(iret == -2) then
    print*,'Invalid output file name'
    call bexit(2)
 elseif(iret == -3) then
    print*,'Invalid open mode specified'
    call bexit(2)
 end if
 iret=0
 call pbopen(iunit3,trim(output_file)//'.fos','w',iret)
 if(iret == -1) then
    print*,'Open failed'
    call bexit(2)
 elseif(iret == -2) then
    print*,'Invalid output file name'
    call bexit(2)
 elseif(iret == -3) then
    print*,'Invalid open mode specified'
    call bexit(2)
 end if
 call pbopen(iunit4,trim(output_file)//'.dep','w',iret)
 if(iret == -1) then
    print*,'Open failed'
    call bexit(2)
 elseif(iret == -2) then
    print*,'Invalid output file name'
    call bexit(2)
 elseif(iret == -3) then
    print*,'Invalid open mode specified'
    call bexit(2)
 end if


 npools = 0
 h = ODB_open(dbname, 'READONLY', npools, old_npools) ! Readonly access mode

!-- Add views (works for static and dynamic modes)
!   For dynamic mode corresponding *.so files must
!   be found under $ODB_RLDPATH

 rc = ODB_addview(h, 'fb_gettypes') ! unique (subtype,bufrtype)-pairs
 rc = ODB_addview(h, 'fb_getbufr')
 rc = ODB_addview(h, 'fb_gethdr')
 rc = ODB_addview(h, 'fb_getbody')
 rc = ODB_addview(h, 'fb_geterrstat')
 rc = ODB_addview(h, 'fb_getupdate_1')
 rc = ODB_addview(h, 'fb_getupdate_2')
 rc = ODB_addview(h, 'fb_getupdate_3')
 rc = ODB_addview(h, 'fb_getreo3')


!   Get variable indices
!   --------------------

    call get_odb2bufr_varindex(h)

!   Get variable numbers
!   --------------------

    call getval(h)



!-- Get my pools

 allocate(mypools(npools))
 nmypools = ODB_poolinfo(h, mypools)

!-- Loop over pools owned by this processor

 do jpool=1,nmypools

  poolno = mypools(jpool) ! pool number in concern
  print*, myproc,': Processing pool#',poolno

  viewname = 'fb_gettypes'
  rc = ODB_select(h, viewname, nrows_types, ncols_types, nra=nra, poolno=poolno)
  allocate(types(nra,0:ncols_types))
  rc = ODB_get(h, viewname, types, nrows_types, ncols_types, poolno=poolno)
  rc = ODB_cancel(h, viewname, poolno=poolno)


  !-- Sweep over unique (subtype,bufrtype)-pairs

  LOOP: do jtypes=1,nrows_types    !-----------------------------------------------------

    subtype = types(jtypes, 1)  ! Hard coded column#1 ; use ODB_varindex instead !!
    bufrtype = types(jtypes, 2) ! Hard coded column#2 ; use ODB_varindex instead !!
    satinst   = types(jtypes, 3) ! Hard coded column#3 ; use ODB_varindex instead !!

    if (.not.LLtake(subtype)) then
      print*,'Subtype ',subtype, ' will be NOT Processed, since in exclusion list'
      cycle LOOP
    endif

    z(1) = subtype
    z(2) = bufrtype
    z(3) = satinst
 

!-- Get hdr
!---------
    viewname = 'fb_gethdr'
    rc = ODB_select(h, viewname, nrows_hdr, ncols_hdr, nra=nra, poolno=poolno, &
                    setvars=cvar, values=z)


    allocate(hdr(nra,0:ncols_hdr))
    rc = ODB_get(h, viewname, hdr, nrows_hdr, ncols_hdr, poolno=poolno)
    rc = ODB_cancel(h, viewname, poolno=poolno)
    if (nrows_hdr == 0) then
        go to 100 ! No data (unlikely case, since 'fb_gettypes' has been performed)
    end if

!-- Get indices to lat@hdr, lon@hdr, statid@hdr to fix them up
!   Means: convert (lat,lon) from radians to degrees & left adjust station id, 
!          but don't update them to database

    hdrfix(:) = 0

    hdrfix_name(1) = 'lat@hdr'
    hdrfix_name(2) = 'lon@hdr'
    hdrfix_name(3) = 'statid@hdr'

    iret = ODB_varindex(h, viewname, hdrfix_name(1:hdrfix_len), hdrfix(1:hdrfix_len))

    ii_lat = hdrfix(1)
    ii_lon = hdrfix(2)
    ii_statid = hdrfix(3)

    do j=1,nrows_hdr  ! This does not vectorize
      CLstatid = transfer(hdr(j, ii_statid), CLstatid)
      if (CLstatid /= ' ') then
        CLstatid = adjustl(CLstatid)
        hdr(j, ii_statid) = transfer(CLstatid, hdr(j, ii_statid))
      endif
    enddo

    do j=1,nrows_hdr   ! This vectorizes
      hdr(j, ii_lat) = RAD2DEG(hdr(j, ii_lat))
      hdr(j, ii_lon) = RAD2DEG(hdr(j, ii_lon))
      print*,'lon=',hdr(j, ii_lon)
    enddo

    where( hdr(1:nrows_hdr,1:ncols_hdr) == -nvind)
       hdr(1:nrows_hdr,1:ncols_hdr) = rvind
    end where

!-- Get bufr
!-----------

    viewname = 'fb_getbufr'
    rc = ODB_select(h, viewname, nrows_bufr, ncols_bufr, nra=nra, poolno=poolno, &
                    setvars=cvar, values=z)
    allocate(bufr(nra,0:ncols_bufr))
    rc = ODB_get(h, viewname, bufr, nrows_bufr, ncols_bufr, poolno=poolno)

    
    rc = ODB_cancel(h, viewname, poolno=poolno)

    !-- Get the TRUE no. of multisubset BUFR-messages fetched in
    CALL util_numprod_array(BUFR(1,1), nrows_bufr*sizeof_int, 'BUFR', rc) ! from libodb !!
    nbufrmsgs = rc

    !-- Get lengths of each BUFR-messages (initially in BYTES)
    allocate(bufrlen(nbufrmsgs)) ! Note the CORRECTED dimension !!
!   CALL util_prodlength(bufr(1,1), nrows_bufr*sizeof_int, 'BUFR', & ! from libodb !!
!                        bufrlen, size(bufrlen), rc)


!   if (rc /= size(bufrlen)) then
!     write(0,*)'Fatal error#1: rc /= size(bufrlen) ;', rc, size(bufrlen)
!     call bexit(1)
!   endif
    
!   !-- Convert BYTE-lengths into integer word-lengths
!   do jbufr=1,size(bufrlen)
!     bufrlen(jbufr) = bufrlen(jbufr)/sizeof_int
!   enddo

    ioffset=0
    do jbufr=1,size(bufrlen)
      bufrlen(jbufr) = bufr(ioffset+1,2)
      ioffset=ioffset+bufrlen(jbufr)
    end do

    !-- Allocate space for temporary bufr-message
    if (size(bufrlen) > 0) then
      maxbufrlen = maxval(bufrlen)
    else
      maxbufrlen = 0
    endif
    allocate(tmpbufr(maxbufrlen))

    !-- Offset to beginning of each message in bufr(:,:)

    allocate(bufroff(size(bufrlen)))
    bufroff(1) = 0
    do jbufr=2,size(bufrlen)
      bufroff(jbufr) = bufroff(jbufr-1) + bufrlen(jbufr-1)
    enddo

!-- Get body
!-----------

    viewname = 'fb_getbody'
    rc = ODB_select(h, viewname, nrows_body, ncols_body, nra=nra, poolno=poolno, &
                    setvars=cvar, values=z)
    allocate(body(nra,0:ncols_body))
    rc = ODB_get(h, viewname, body, nrows_body, ncols_body, poolno=poolno)
    rc = ODB_cancel(h, viewname, poolno=poolno)

    where( body(1:nrows_body,1:ncols_body) == -nvind)
       body(1:nrows_body,1:ncols_body)= rvind
    end where

!-- Get errstat
!--------------

    viewname = 'fb_geterrstat'
    rc = ODB_select(h, viewname, nrows_errstat, ncols_errstat, nra=nra, poolno=poolno, &
                    setvars=cvar, values=z)
    allocate(errstat(nra,0:ncols_errstat))
    rc = ODB_get(h, viewname, errstat, nrows_errstat, ncols_errstat, poolno=poolno)
    rc = ODB_cancel(h, viewname, poolno=poolno)

    where( errstat(1:nrows_errstat,1:ncols_errstat) == -nvind)
       errstat(1:nrows_errstat,1:ncols_errstat) = rvind
    end where
   

    if (nrows_body /= nrows_errstat) then
      write(0,*)'Fatal error#2: nrows_body /= nrows_errstat', nrows_body , nrows_errstat
      call bexit(2)
    endif

!-- Get update_1
!   ------------

    if (number_of_updates == 1) then
    viewname = 'fb_getupdate_1'
    rc = ODB_select(h, viewname, nrows_update_1,ncols_update_1, nra=nra, poolno=poolno, &
                    setvars=cvar, values=z)
    allocate(update_1(nra,0:ncols_update_1))
    rc = ODB_get(h, viewname, update_1, nrows_update_1,  ncols_update_1,  poolno=poolno)
    rc = ODB_cancel(h, viewname, poolno=poolno)
! rc = ODB_swapout(h, '@update_1', poolno=poolno)

    where( update_1(1:nrows_update_1,1:ncols_update_1)  == -nvind)
        update_1(1:nrows_update_1,1:ncols_update_1) = rvind
    end where
    where( update_1(1:nrows_update_1,1:ncols_update_1)  == nvind)
        update_1(1:nrows_update_1,1:ncols_update_1) = rvind
    end where
    endif ! if (number_of_updates == 1) then

!-- Get update_2
!   ------------

    if (number_of_updates == 2) then
    viewname = 'fb_getupdate_2'
    rc = ODB_select(h, viewname, nrows_update_2,ncols_update_2, nra=nra, poolno=poolno, &
                    setvars=cvar, values=z)
    allocate(update_2(nra,0:ncols_update_2))
    rc = ODB_get(h, viewname, update_2, nrows_update_2,  ncols_update_2,  poolno=poolno)
    rc = ODB_cancel(h, viewname, poolno=poolno)
! rc = ODB_swapout(h, '@update_2', poolno=poolno)

    where( update_2(1:nrows_update_2,1:ncols_update_2)  == -nvind)
        update_2(1:nrows_update_2,1:ncols_update_2) = rvind
    end where
    where( update_2(1:nrows_update_2,1:ncols_update_2)  == nvind)
        update_2(1:nrows_update_2,1:ncols_update_2) = rvind
    end where

    endif ! if (number_of_updates == 2) then

!-- Get update_3
!   ------------

    if (number_of_updates == 3) then
    viewname = 'fb_getupdate_3'
    rc = ODB_select(h, viewname, nrows_update_3,ncols_update_3, nra=nra, poolno=poolno, &
                    setvars=cvar, values=z)
    allocate(update_3(nra,0:ncols_update_3))
    rc = ODB_get(h, viewname, update_3, nrows_update_3,  ncols_update_3,  poolno=poolno)
    rc = ODB_cancel(h, viewname, poolno=poolno)
! rc = ODB_swapout(h, '@update_3', poolno=poolno)

    where( update_3(1:nrows_update_3,1:ncols_update_3)  == -nvind)
        update_3(1:nrows_update_3,1:ncols_update_3) = rvind
    end where
    where( update_3(1:nrows_update_3,1:ncols_update_3)  == nvind)
        update_3(1:nrows_update_3,1:ncols_update_3) = rvind
    end where
    endif ! if (number_of_updates == 3) then

!-- Get reo3
!   --------

    viewname = 'fb_getreo3'
    rc = ODB_select(h, viewname, nrows_reo3,ncols_reo3, nra=nra, poolno=poolno, &
                    setvars=cvar, values=z)
    allocate(reo3(nra,0:ncols_reo3))
    rc = ODB_get(h, viewname, reo3, nrows_reo3, ncols_reo3, poolno=poolno)
    rc = ODB_cancel(h, viewname, poolno=poolno)

    where( reo3(1:nrows_reo3,1:ncols_reo3) == -nvind)
           reo3(1:nrows_reo3,1:ncols_reo3) = rvind
    end where

!   ************* Main task ****************

    select case ( subtype)

           case (  1:19 )

!            Synop and Synop ship
!            --------------------

             print*,'SYNOP processing----------> ',subtype

             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_001(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_001(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_001(iunit4,ierr)
             end if

           case ( 21:23 )

!            Buoy 
!            ----

             print*,'BUOY processing----------> ',subtype

            if(summary) then
               call odb2bufr_summary(iunit1,ierr)
            end if

            if(qc) then
               call odb2bufr_qc_021(iunit2,ierr)
            end if

            if(fos) then
               call odb2bufr_fos_021(iunit3,ierr)
            end if

            if(dep) then
               call odb2bufr_dep_021(iunit4,ierr)
            end if

     
           case ( 142:145 )

!            Airep, amdar, acar
!            ------------------

             print*,'AIREP processing----------> ',subtype

             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_142(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_142(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_142(iunit4,ierr)
             end if

           case ( 164 )

!            Paob
!            ----

             print*,'PAOB processing----------> ',subtype

             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_164(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_164(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_164(iunit4,ierr)
             end if


           case ( 82:83, 87 )

!            Satob
!            -----

             print*,'SATOB processing -------> ',subtype
             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_082(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_082(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_082(iunit4,ierr)
             end if

           case ( 101:106 )

!            Temp
!            ----

             print*,'TEMP processing ---------> ',subtype

            if(summary) then
               call odb2bufr_summary(iunit1,ierr)
            end if

            if(qc) then
               call odb2bufr_qc_101(iunit2,ierr)
            end if

            if(fos) then
               call odb2bufr_fos_101(iunit3,ierr)
            end if

            if(dep) then
               call odb2bufr_dep_101(iunit4,ierr)
            end if

           case ( 91:92, 95:96 )

!            Pilot and wind profiler
!            -----------------------

             print*,'PILOT processing --------> ',subtype

            if(summary) then
               call odb2bufr_summary(iunit1,ierr)
            end if

            if(qc) then
               call odb2bufr_qc_091(iunit2,ierr)
            end if

            if(fos) then
               call odb2bufr_fos_091(iunit3,ierr)
            end if

            if(dep) then
               call odb2bufr_dep_091(iunit4,ierr)
            end if


           case ( 65 )

!            Satem
!            -----

             print*,'SATEM processing ------> ',subtype

             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_065(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_065(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_065(iunit4,ierr)
             end if

           case ( 127 )

!            SSMI BT
!            -------

             print*,'SSBT processing ------> ',subtype

             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_127(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_127(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_127(iunit4,ierr)
             end if

           case ( 206 )

!            REO3 ozone
!            ----------

             print*,'REO3 processing ------> ',subtype

             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_206(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_206(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_206(iunit4,ierr)
             end if

           case(  89 )

!            Geiostationary radiances
!            ------------------------

             print*,'Grad processing ------> ',subtype
             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_089(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_089(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_089(iunit4,ierr)
             end if

           case(  54:55 )

!            rad1C
!            -----

             print*,'Atovs processing ------> ', subtype
             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_054(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_054(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_054(iunit4,ierr)
             end if

           case(  122 )

!            wind scatterometer
!            ------------------

             print*,'Wind scat processing ------> ', subtype
             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_122(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_122(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_122(iunit4,ierr)
             end if


           case(  137 )

!            qscat
!            ------------------

             print*,'QSCA processing ------> ', subtype
             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_137(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_137(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_137(iunit4,ierr)
             end if


           case default

             print*,subtype, ' NOT Processed'



    end select


        
!    ************ End main task ************

100 continue

    !-- deallocate
    if (allocated(hdr)) deallocate(hdr)
    if (allocated(body)) deallocate(body)
    if (allocated(errstat)) deallocate(errstat)
    if (allocated(bufr)) deallocate(bufr)
    if (allocated(tmpbufr)) deallocate(tmpbufr)
    if (allocated(bufrlen)) deallocate(bufrlen)
    if (allocated(bufroff)) deallocate(bufroff)
    if (allocated(update_1)) deallocate(update_1)
    if (allocated(update_2)) deallocate(update_2)
    if (allocated(update_3)) deallocate(update_3)
    if (allocated(reo3)) deallocate(reo3)

  enddo LOOP ! do jtypes=1,nrows_types

  deallocate(types)

  rc = ODB_swapout(h, '*', poolno=poolno)

 enddo ! do jpool=1,nmypools

 call pbclose(iunit1,ierr)
 call pbclose(iunit2,ierr)
 call pbclose(iunit3,ierr)
 call pbclose(iunit4,ierr)
 

 rc = ODB_close(h) ! Doesn't save anything; see ODB_open()

 rc = ODB_end()
 
END PROGRAM odb2bufr
