       PROGRAM odb2bufr
USE PARKIND1  ,ONLY : JPIM     ,JPRB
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
!          (at last one) R. El Khatib 17-Apr-2010 : dynamic allocations for Bufr arrays
!---------------------------------------------------------------------------

 USE odb_module
 USE mpl_module
 USE init_module
 USE odbaccess_module
 USE bufr_module
 USE odb2bufr_varindex_module
 USE getval_module
 USE YOMHOOK, ONLY : LHOOK, DR_HOOK

    implicit none
INTERFACE
#include "append_num.h"
END INTERFACE


! Local variables

    INTEGER(KIND=JPIM)                 :: i
    INTEGER(KIND=JPIM)                 :: j
    INTEGER(KIND=JPIM)                 :: iret
    INTEGER(KIND=JPIM)                 :: narg
    INTEGER(KIND=JPIM),save            :: iunit1
    INTEGER(KIND=JPIM),save            :: iunit2
    INTEGER(KIND=JPIM),save            :: iunit3
    INTEGER(KIND=JPIM),save            :: iunit4
    INTEGER(KIND=JPIM),save            :: ierr
    INTEGER(KIND=JPIM)                 :: ilen
    INTEGER(KIND=JPIM)                 :: ioffset

    character(len=256), dimension(300) :: carg
    character(len=10)                 :: copen
    character(len=256)                :: file
    character(len=256)                :: output_file
    character(len=3)                  :: current_no_updates
    character(len=4)                  :: quality
    character(len=4)                  :: c_up_no
    logical  :: summary, qc, fos, dep
    logical  :: llconv

    INTEGER(KIND=JPIM), parameter :: nsubtypes = 255
    logical LLtake(nsubtypes)
    INTEGER(KIND=JPIM) :: i_twindow, i_refdate, i_reftime, i_refdt(2), i_sign
    logical LL_use_twindow, LL_error
    character(len=10) CL_basedate ! in format YYYYMMDDHH

    INTEGER(KIND=JPIM), parameter :: nfb_views_max = 20
    character(len=32) fb_views(nfb_views_max)
    INTEGER(KIND=JPIM) nfb_views
    REAL(KIND=JPRB), allocatable :: idtfix(:,:)

    REAL(KIND=JPRB), allocatable :: ztypes(:,:)
    REAL(KIND=JPRB), allocatable :: zbufr(:,:)

    REAL(KIND=JPRB)                    :: ZHOOK_HANDLE
    LOGICAL                            :: LL_feedback

    INTEGER(KIND=JPIM), parameter :: hdrfix_len = 3
    INTEGER(KIND=JPIM) hdrfix(hdrfix_len), ii_lat, ii_lon, ii_statid
    character(len=64) hdrfix_name(hdrfix_len)
    character(len=8) CLstatid
    REAL(KIND=JPRB) :: RAD2DEG, RDEGREE, RPI, ZARG
    RAD2DEG(ZARG) = RDEGREE * ZARG

    IF (LHOOK) CALL DR_HOOK('ODB2BUFR',0,ZHOOK_HANDLE)
 
    RPI    =2.0_JPRB*ASIN(1.0_JPRB)
    RDEGREE=180.0_JPRB/RPI
    LL_feedback=.false.

!----------------------------------------------------------------------------------------

! Allocate Bufr arrays

 call bufr_alloc


! Initialize ODB
! --------------

 rc = ODB_init(myproc=myproc, nproc=nproc, pid=pid)


!   Get program arguments


 file=' '
 output_file=' '
 current_no_updates=' '

 narg=MPL_iargc()
 LL_error = (narg < 2)

 narg = min(narg,size(carg))
 do  j=1,narg
   call MPL_getarg(j,carg(j))
 end do

 copen='UNKNOWN'
 LLtake(:) = .FALSE.
 number_of_updates = 0
 LL_use_twindow = .FALSE.
 i_twindow = 6

 j = 1
 do while (j <= narg)
   if(carg(j) == '-o' .AND. j < narg) then
      output_file=carg(j+1)
      j = j + 1
   elseif(carg(j) == '-l' .AND. j < narg) then
      dbname=carg(j+1)
      j = j + 1
   elseif(carg(j) == '-u' .AND. j < narg) then
      current_no_updates=carg(j+1)
      read(current_no_updates,*) number_of_updates
      j = j + 1
   elseif(carg(j) == '-I' .AND. j < narg) then
      read(carg(j+1),*) subtype
      if (subtype > 0 .and. subtype <= nsubtypes) then
        LLtake(subtype) = .TRUE.
      else if (subtype == 0) then ! take ALL
        LLtake(:) = .TRUE.
      endif
      j = j + 1
   elseif(carg(j) == '-E' .AND. j < narg) then
      read(carg(j+1),*) subtype
      if (subtype > 0 .and. subtype <= nsubtypes) LLtake(subtype) = .FALSE.
      j = j + 1
   elseif(carg(j) == '-B' .AND. j < narg) then
      CL_basedate=carg(j+1)
      LL_use_twindow = .TRUE.
      j = j + 1
   elseif(carg(j) == '-T' .AND. j < narg) then
      read(carg(j+1),*) i_twindow
      j = j + 1
   else
      if (myproc == 1) write(0,*) '***Error: Unrecognized arg#',j,' "'//trim(carg(j))//'"'
      LL_error = .TRUE.
   end if
   j = j + 1
 end do ! 

  if (LL_error) then
    CALL usage()
    CALL ODB_abort('odb2bufr', 'Invalid command line args')
  endif

  if (myproc == 1) print*,'Number of updates =',number_of_updates

  call codb_getenv("SUMMARY",quality)
  if(quality == 'true') then
     summary=.true.
  else
     summary=.false.
  end if
  call codb_getenv("QC",quality)
  if(quality == 'true') then
     qc=.true.
  else
     qc=.false.
  end if
  call codb_getenv("FOS",quality)
  if(quality == 'true') then
     fos=.true.
  else
     fos=.false.
  end if
  call codb_getenv("DEP",quality)
  if(quality == 'true') then
     dep=.true.
  else
     dep=.false.
  end if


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

 CALL getmemstat(0, 'ODB2BUFR after ODB_OPEN')

!-- Add views (works for static and dynamic modes)
!   For dynamic mode corresponding *.so files must
!   be found under $ODB_RLDPATH

 fb_views( 1) = 'fb_gettypes' ! unique (subtype,bufrtype,satinst)-triplet
 fb_views( 2) = 'fb_getbufr'
 fb_views( 3) = 'fb_gethdr'
 fb_views( 4) = 'fb_getbody'
 fb_views( 5) = 'fb_geterrstat'
 fb_views( 6) = 'fb_getresat'
 fb_views( 7) = 'fb_getatovs_pred'
 fb_views( 8) = 'fb_getscatt'
 fb_views( 9) = 'fb_getscatt_body'
 fb_views(10) = 'fb_gettypes_sat'
 j=10
 do i=1,number_of_updates
   c_up_no=' '
   write(c_up_no,'(i4)') i
   j=j+1
   fb_views(j)='fb_getupdate_'//trim(adjustl(c_up_no))
 end do
 if(j > nfb_views_max) then
    print*,'Number of updates is bigger than nfb_views_max'
    call bexit(2)
 end if
 nfb_views = j ! Increase this as necessary, up to nfb_views_max

!! do j=1,nfb_views
!!  rc = ODB_addview(h, fb_views(j))
!! enddo

!-- Using time window for data selection in order to construct 6 hourly outputs ?

 if (LL_use_twindow) then
!!   rc = ODB_addview(h, 'fix_date_and_time')
   i_twindow = i_twindow * 3600 ! Now in seconds
   read(CL_basedate, '(i8)') i_refdate ! Reference date (BASEDATE's yyyymmdd)
   read(CL_basedate, '(8x,i2)')  i_reftime
   i_reftime = i_reftime * 10000         ! Reference time (BASEDATE's hhmmss)
   i_refdt(1) = -i_twindow/2 + 60   ! Left delta margin in secs  (- TWINDOW/2 + 1 minute)
   i_refdt(2) = +i_twindow/2 +  0   ! Right delta margin in secs (+ TWINDOW/2 ... exact)
   do j=1,size(i_refdt)
     i_sign = 1
     if (i_refdt(j) < 0) i_sign = -1
     i_refdt(j) = abs(i_refdt(j))
     i_refdt(j) = (i_refdt(j)/3600) * 10000 + &
                   (mod(i_refdt(j),3600)/60) * 100 + mod(i_refdt(j),60)
     i_refdt(j) = i_refdt(j) * i_sign ! Now in hhmmss, + or -
   enddo

   do j=1,nfb_views
     rc = ODB_setval(h, '$refdate', i_refdate, viewname=fb_views(j)) ! in yyyymmdd
     rc = ODB_setval(h, '$reftime', i_reftime, viewname=fb_views(j)) ! in hhmmss
     rc = ODB_setval(h, '$refdt_l', i_refdt(1), viewname=fb_views(j)) ! in +/-hhmmss
     rc = ODB_setval(h, '$refdt_r', i_refdt(2), viewname=fb_views(j)) ! in +/-hhmmss
     rc = ODB_setval(h, '$use_twindow', 1, viewname=fb_views(j))
   enddo

   if (myproc == 1) then
     print '(1x,a,i8.8,1x,i6.6," ",i7.6,a,i8.8,1x,i6.6,"+",i7.6,a)',       &
       'Using time window from [',i_refdate, i_reftime, i_refdt(1),' to ', &
                                  i_refdate, i_reftime, i_refdt(2),']'
   endif
 endif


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

  if (LL_use_twindow) then
    if (ODB_io_method(h) == 5) then

!   New method available Jan'05 (for CY30): 
!   - lets twindow()-function (used in SQL) to allow such errors
!   - no need to call ODB_put and ODB_IO_METHOD=5 becomes thus available

      call codb_allow_time_error(1)

    else ! not I/O-method 5

!   As before: update (to in-memory database) the fixed date & time 
      rc = ODB_select(h,'fix_date_and_time', nrows_hdr, ncols_hdr, nra=nra, poolno=poolno)
      if (nrows_hdr > 0 .and. ncols_hdr == 2) then
        allocate(idtfix(nra,0:ncols_hdr))
        rc = ODB_get(h,'fix_date_and_time', idtfix, nrows_hdr, ncols_hdr, poolno=poolno)
        do j=1,nrows_hdr
          if (idtfix(j,2) >= 60) idtfix(j,2) = 59 ! A quick fix: force seconds to be 59
        enddo
        !-- the following does *NOT* go to disk, but memory, since dbase is READONLY
        rc = ODB_put(h,'fix_date_and_time', idtfix, nrows_hdr, ncols_hdr, poolno=poolno)
        rc = ODB_cancel(h,'fix_date_and_time', poolno=poolno)
        deallocate(idtfix)
      endif

    endif
  endif ! if (LL_use_twindow)

  llconv=.false.
  viewname = 'fb_gettypes_sat'
  rc = ODB_select(h, viewname, nrows_types, ncols_types, nra=nra, poolno=poolno)
  allocate(ztypes(nra,0:ncols_types))
  rc = ODB_get(h, viewname, ztypes, nrows_types, ncols_types, poolno=poolno)
  if (nrows_types <=0) then
    goto 11111
    deallocate(ztypes)
    viewname = 'fb_gettypes'
    rc = ODB_select(h, viewname, nrows_types, ncols_types, nra=nra, poolno=poolno)
    allocate(ztypes(nra,0:ncols_types))
    rc = ODB_get(h, viewname, ztypes, nrows_types, ncols_types, poolno=poolno)
    llconv=.true.
  end if
  rc = ODB_cancel(h, viewname, poolno=poolno)
  allocate(types(nra,ncols_types))
  types(1:nrows_types,1:ncols_types) = ztypes(1:nrows_types,1:ncols_types)
  deallocate(ztypes)

  !-- Sweep over unique (subtype,bufrtype,satinst)-triplet

  LOOP: do jtypes=1,nrows_types    !-----------------------------------------------------

    subtype = types(jtypes, 1)  ! Hard coded column#1 ; use ODB_varindex instead !!
    bufrtype = types(jtypes, 2) ! Hard coded column#2 ; use ODB_varindex instead !!
    if (.not.llconv) &
    satinst   = types(jtypes, 3) ! Hard coded column#3 ; use ODB_varindex instead !!

    if (.not.LLtake(subtype)) then
      print*,'Subtype ',subtype, ' will NOT be Processed, since in exclusion list'
      cycle LOOP
    endif

    z(1) = subtype
    z(2) = bufrtype
    if (llconv) satinst = 0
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
    enddo

    where( hdr(1:nrows_hdr,3:ncols_hdr) == -nvind)
       hdr(1:nrows_hdr,3:ncols_hdr) = rvind
    end where

!-- Get bufr
!-----------

    viewname = 'fb_getbufr'
    rc = ODB_select(h, viewname, nrows_bufr, ncols_bufr, nra=nra, poolno=poolno, &
                    setvars=cvar, values=z)

    allocate(zbufr(nra,0:ncols_bufr))
    rc = ODB_get(h, viewname, zbufr, nrows_bufr, ncols_bufr, poolno=poolno)
    rc = ODB_cancel(h, viewname, poolno=poolno)

    allocate(bufr(nra,ncols_bufr))
    bufr(1:nrows_bufr,1:ncols_bufr) = zbufr(1:nrows_bufr,1:ncols_bufr)
    deallocate(zbufr)

    !-- Get the TRUE no. of multisubset BUFR-messages fetched in
#ifdef LITTLE
    !-- Swap bytes (since BUFR in this case is in INTEGER(4)-array)
    call swap4bytes(BUFR(1,1), nrows_bufr) ! from libodb.a
#endif      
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
    
#ifdef LITTLE
    !-- Revert swapped bytes
    call swap4bytes(BUFR(1,1), nrows_bufr) ! from libodb.a
#endif      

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

    where( body(1:nrows_body,3:ncols_body) == -nvind)
       body(1:nrows_body,3:ncols_body)= rvind
    end where

!-- Get errstat
!--------------

    viewname = 'fb_geterrstat'
    rc = ODB_select(h, viewname, nrows_errstat, ncols_errstat, nra=nra, poolno=poolno, &
                    setvars=cvar, values=z)
    allocate(errstat(nra,0:ncols_errstat))
    rc = ODB_get(h, viewname, errstat, nrows_errstat, ncols_errstat, poolno=poolno)
    rc = ODB_cancel(h, viewname, poolno=poolno)

    where( errstat(1:nrows_errstat,3:ncols_errstat) == -nvind)
       errstat(1:nrows_errstat,3:ncols_errstat) = rvind
    end where
   

    if (nrows_body /= nrows_errstat) then
      write(0,*)'Fatal error#2: nrows_body /= nrows_errstat', nrows_body , nrows_errstat
      call bexit(2)
    endif

!-- Get update
!   ------------

    if(.not.allocated(nrows_update)) allocate(nrows_update(number_of_updates))
    if(.not.allocated(ncols_update)) allocate(ncols_update(number_of_updates))

    do i=1,number_of_updates
       viewname='fb_getupdate_'//char(i+48)
       c_up_no=' '
       write(c_up_no,'(i4)') i
       viewname='fb_getupdate_'//trim(adjustl(c_up_no))
       rc=ODB_select(h,viewname,nrows_update(i),ncols_update(i),nra=nra,poolno=poolno, &
            setvars=cvar,values=z)
       if(.not.allocated(update)) allocate(update(1:nrows_update(i),0:ncols_update(i),number_of_updates))
       rc=ODB_get(h, viewname, update(1:,0:,i), nrows_update(i),ncols_update(i), poolno=poolno)
       rc = ODB_cancel(h, viewname, poolno=poolno)

       where( abs( update(1:nrows_update(i),3:ncols_update(i),i ) )  == nvind)
           update(1:nrows_update(i),3:ncols_update(i),i) = rvind
       end where
    end do

    print*,' done allocation for update-----'
!-- Get resat
!   --------

    viewname = 'fb_getresat'
    rc = ODB_select(h, viewname, nrows_resat,ncols_resat, nra=nra, poolno=poolno, &
                    setvars=cvar, values=z)

    allocate(resat(nra,0:ncols_resat))
    rc = ODB_get(h, viewname, resat, nrows_resat, ncols_resat, poolno=poolno)
    rc = ODB_cancel(h, viewname, poolno=poolno)

    where( resat(1:nrows_resat,3:ncols_resat) == -nvind)
           resat(1:nrows_resat,3:ncols_resat) = rvind
    end where

    if( subtype == 54 .or. subtype == 55 .or. subtype == 57 .or. &
        subtype == 89 .or. subtype == 189 ) then

!-- Get sat
!   -------

!      viewname = 'fb_getsat'
!      rc = ODB_select(h, viewname, nrows_sat,ncols_sat, nra=nra, poolno=poolno, &
!                      setvars=cvar, values=z)
!      allocate(sat(nra,0:ncols_sat))
!      rc = ODB_get(h, viewname, sat, nrows_sat, ncols_sat, poolno=poolno)
!      rc = ODB_cancel(h, viewname, poolno=poolno)

!      where( sat(1:nrows_sat,3:ncols_sat) == -nvind)
!             sat(1:nrows_sat,3:ncols_sat) = rvind
!      end where

!-- Get atovs
!   ---------

!      viewname = 'fb_getatovs'
!      rc = ODB_select(h, viewname, nrows_atovs,ncols_atovs, nra=nra, poolno=poolno, &
!                      setvars=cvar, values=z)
!      allocate(atovs(nra,0:ncols_atovs))
!      rc = ODB_get(h, viewname, atovs, nrows_atovs, ncols_atovs, poolno=poolno)
!      rc = ODB_cancel(h, viewname, poolno=poolno)

!      where( atovs(1:nrows_atovs,3:ncols_atovs) == -nvind)
!             atovs(1:nrows_atovs,3:ncols_atovs) = rvind
!      end where

!-- Get atovs_pred
!   --------------

       viewname = 'fb_getatovs_pred'
       rc = ODB_select(h, viewname, nrows_atovs_pred,ncols_atovs_pred, nra=nra, poolno=poolno, &
                       setvars=cvar, values=z)
       allocate(atovs_pred(nra,0:ncols_atovs_pred))
       rc = ODB_get(h, viewname, atovs_pred, nrows_atovs_pred, ncols_atovs_pred, poolno=poolno)
       rc = ODB_cancel(h, viewname, poolno=poolno)

       where( atovs_pred(1:nrows_atovs_pred,3:ncols_atovs_pred) == -nvind)
              atovs_pred(1:nrows_atovs_pred,3:ncols_atovs_pred) = rvind
       end where

    end if

    if( subtype == 122 .or. subtype == 139 ) then

!-- Get scatt
!   --------------

       viewname = 'fb_getscatt'
       rc = ODB_select(h, viewname, nrows_scatt, ncols_scatt, nra=nra, poolno=poolno, &
                       setvars=cvar, values=z)
       allocate(scatt(nra,0:ncols_scatt))
       rc = ODB_get(h, viewname, scatt, nrows_scatt, ncols_scatt, poolno=poolno)
       rc = ODB_cancel(h, viewname, poolno=poolno)

       where( scatt(1:nrows_scatt,3:ncols_scatt) == -nvind)
              scatt(1:nrows_scatt,3:ncols_scatt) = rvind
       end where

!-- Get scatt_body
!   --------------

       viewname = 'fb_getscatt_body'
       rc = ODB_select(h, viewname, nrows_scatt_body, ncols_scatt_body, nra=nra, poolno=poolno, &
                       setvars=cvar, values=z)
       allocate(scatt_body(nra,0:ncols_scatt_body))
       rc = ODB_get(h, viewname, scatt_body, nrows_scatt_body, ncols_scatt_body, poolno=poolno)
       rc = ODB_cancel(h, viewname, poolno=poolno)

       where( scatt_body(1:nrows_scatt_body,3:ncols_scatt_body) == -nvind)
              scatt_body(1:nrows_scatt_body,3:ncols_scatt_body) = rvind
       end where

    end if

!   ************* Main task ****************

    select case ( subtype)

           case (  1:19,140 )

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

           case ( 110 )

!            PGPS
!            -------

             print*,'PGPS processing ------> ',subtype

             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_110(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_110(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_110(iunit4,ierr)
             end if

           case ( 127 )

!            SSMI BT
!            -------

             print*,'SSBT processing ------> ',subtype
             
             if (LL_feedback) then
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
             endif

           case ( 206 )

!            resat ozone
!            ----------

             print*,'resat processing ------> ',subtype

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

           case(  189 )

!            MSG Geiostationary radiances
!            ------------------------

             print*,'Msg processing ------> ',subtype

             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_189(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_189(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_189(iunit4,ierr)
             end if

           case(   49 )

!            SSMIS
!            -----

             print*,'SSMIS processing ------> ',subtype

             if (LL_feedback) then
             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_049(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_049(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_049(iunit4,ierr)
             end if
             endif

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

           case(  57 )

!            rad1C
!            -----

             print*,'Airs processing ------> ', subtype

             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_057(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_057(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_057(iunit4,ierr)
             end if

          case(  59 )

!            AMSRE
!            -----

             print*,'AMSRE processing ------> ', subtype

             if (LL_feedback) then
             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_059(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_059(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_059(iunit4,ierr)
             end if
             endif

          case( 129 )

!            TMI
!            -----

             print*,'TMI processing ------> ', subtype

             if (LL_feedback) then
             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_129(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_129(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_129(iunit4,ierr)
             end if
             endif

           case(  122 )

!            ERS scatterometer
!            ------------------

             print*,'ERS scat processing ------> ', subtype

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

!            QuikSCAT scatterometer
!            ----------------------

             print*,'QSCAT processing ------> ', subtype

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

           case(  139 )

!            ASCAT scatterometer
!            -------------------

             print*,'ASCAT processing ------> ', subtype

             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_139(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_139(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_139(iunit4,ierr)
             end if

           case(  156 )

!            Windsat
!            -------

             print*,'WINDSAT processing ------> ', subtype

             if (LL_feedback) then
             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_156(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_156(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_156(iunit4,ierr)
             end if
             endif

           case(  240 )

!            iasi
!            ----

             print*,'IASI processing ------> ', subtype

             if(summary) then
                call odb2bufr_summary(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_240(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_240(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_240(iunit4,ierr)
             end if



           case(  250 )

!            radio occultation
!            ------------------

             print*,'RADIO processing ------> ', subtype

             if(summary) then
                call odb2bufr_summary_displaced_data(iunit1,ierr)
             end if

             if(qc) then
                call odb2bufr_qc_250_displaced_data(iunit2,ierr)
             end if

             if(fos) then
                call odb2bufr_fos_250_displaced_data(iunit3,ierr)
             end if

             if(dep) then
                call odb2bufr_dep_250_displaced_data(iunit4,ierr)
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
    if (allocated(update)) deallocate(update)
    if (allocated(resat)) deallocate(resat)
    if( subtype == 54 .or. subtype == 55 .or. subtype == 57 .or. &
        subtype == 89 .or. subtype == 189 ) then
!       if (allocated(sat)) deallocate(sat)
!       if (allocated(atovs)) deallocate(atovs)
        if (allocated(atovs_pred)) deallocate(atovs_pred)
    end if

    if( subtype == 122 .or. subtype == 139 ) then
        if (allocated(scatt)) deallocate(scatt)
        if (allocated(scatt_body)) deallocate(scatt_body)
    end if
  enddo LOOP ! do jtypes=1,nrows_types

  deallocate(types)

!  rc = ODB_swapout(h, '*', poolno=poolno)
  rc = ODB_release(h, poolno=poolno)

 enddo ! do jpool=1,nmypools

 call pbclose(iunit1,ierr)
 call pbclose(iunit2,ierr)
 call pbclose(iunit3,ierr)
 call pbclose(iunit4,ierr)
 
 call getmemstat(0, 'ODB2BUFR before ODB_CLOSE')

11111 continue
 rc = ODB_close(h) ! Doesn't save anything; see ODB_open( ... 'READONLY' ...)

 rc = ODB_end()
 IF (LHOOK) CALL DR_HOOK('ODB2BUFR',1,ZHOOK_HANDLE)
 
CONTAINS

SUBROUTINE usage()
implicit none
if (myproc == 1) then
  write(0,*)'Usage :  odb2bufr -o outputfile -l db -u cnu '
  write(0,*)'                  -I include_subtype -E exclude_subtype'
  write(0,*)'                  -B basetime -T time_window_length'
  write(0,*)'      outputfile   -- output file name'
  write(0,*)'      db           -- data base name'
  write(0,*)'      cnu          -- current number of updates'
  write(0,*)'include_subtype    -- subtypes to be included; 0 == accept ALL subtypes'
  write(0,*)'                      can/should be supplied multiple times'
  write(0,*)'exclude_subtype    -- subtypes NOT to be included'
  write(0,*)'                      can/should be supplied multiple times'
  write(0,*)'basetime           -- basetime for data extraction from ODB; in YYYYMMDDHH'
  write(0,*)'time_window_length -- time window length in hours (by default 6)'
else
  call codb_sleep(20)
endif
END SUBROUTINE usage
 
END PROGRAM odb2bufr
