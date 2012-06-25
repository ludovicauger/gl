       PROGRAM bufr2odb
USE PARKIND1  ,ONLY : JPIM, JPRB
!
!
!**** *bufr2odb*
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
!          M. Dragosavac    *ECMWF*       September 2000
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
 USE bufr_module
 USE varindex_module
 USE getval_module
 USE oml_mod, only : OML_LOCK_KIND, OML_MAX_THREADS, OML_MY_THREAD, &
                  & OML_INIT_LOCK, OML_SET_LOCK, OML_UNSET_LOCK
 USE YOMHOOK, ONLY : LHOOK, DR_HOOK

    implicit none



    character(len=10) :: dbase = 'ECMA'
    INTEGER(KIND=JPIM) rc, h, npools, poolno, old_npools
    REAL(KIND=JPRB) str_real8

!   Local variable


    INTEGER(KIND=JPIM)                 :: iret,ierr
    INTEGER(KIND=JPIM)                 :: iword
    INTEGER(KIND=JPIM)                 :: nbytpw
    INTEGER(KIND=JPIM)                 :: i,j,jj
    INTEGER(KIND=JPIM)                 :: n
    INTEGER(KIND=JPIM)                 :: narg
    INTEGER(KIND=JPIM)                 :: iunit
    INTEGER(KIND=JPIM)                 :: idb_len
    INTEGER(KIND=JPIM)                 :: myproc,nproc,pid
    INTEGER(KIND=JPIM)                 :: thinning
    INTEGER(KIND=JPIM)                 :: excess_pools

    INTEGER(KIND=JPIM)                 :: IBIGVAL1, ISPEEDUP, INEWKEY, IBIGVAL2
    INTEGER(KIND=JPIM)                 :: IDUMMY1, IDUMMY2, IDUMMY3, IDUMMY4

    character(len=1024)                :: carg(0:300)
    character(len=10)                  :: copen
    character(len=256)                 :: file
    character(len=20)                  :: cdigit
    character(len=4)                   :: feedback_input
   
    character(len=3)                   :: update_no

    INTEGER(KIND=JPIM)                 :: no_messages
    character(len=12)                  :: no_mess

    INTEGER(KIND=JPIM), parameter      :: nmax_stype = 255
    logical                            :: lstype(nmax_stype), LL_error, LLrepack
    INTEGER(KIND=JPIM)                 :: istype, istype_prev
    REAL(KIND=JPRB)                    :: ZHOOK_HANDLE
    REAL(KIND=JPRB)                    :: ZHOOK_HANDLE_OMP
    INTEGER(KIND=JPIM)                 :: INDENT, IMODLEV
    INTEGER(KIND=JPIM)                 :: INUMT, IT, number_of_pools_actual, izero
    INTEGER(KIND=JPIM), allocatable    :: pool_list(:)
    INTEGER(KIND=OML_LOCK_KIND), allocatable :: ilock(:)

    IF (LHOOK) CALL DR_HOOK('BUFR2ODB',0,ZHOOK_HANDLE)

!----------------------------------------------------------------------------------
!   Initialize parallel processing

!   myproc ---
!   nproc  --- 
!   pid    ---

    rc=ODB_init(myproc=myproc,nproc=nproc,pid=pid)

!   
    call obsproc_init(0)
!----------------------------------------------------------------------------------
!   Allocate arrays for Bufr
    call bufr_alloc
!----------------------------------------------------------------------------------

!   type of input file ( feedback ?)

    read_channels=.true.
    feedback=.false.

!   call codb_getenv("FEEDBACK_INPUT",feedback_input)
    call codb_getenv("ODB_FROM_FB",feedback_input)
    if(feedback_input=="true" .or. feedback_input=="TRUE") feedback=.true.
    print*,'feedback_input=',feedback_input,feedback

    number_of_updates = 0

    if (feedback) then
      call codb_getenv("MXUP_TRAJ",update_no)
      if (update_no /= ' ') read(update_no,'(i3)') number_of_updates
      number_of_updates = max(0,number_of_updates)
    endif    
    print*,'number_of_updates=',number_of_updates

!   Get program arguments


    imodlev = 0 ! No. of model levels (sensed from $LEVELS)
    call codb_getenv("LEVELS",cdigit)
    if (cdigit /= ' ') read(cdigit,'(i20)') imodlev

    no_messages = -1
    call codb_getenv("NUM_MESS",no_mess)
    if (no_mess /= ' ') read(no_mess,'(i12)') no_messages
    if (no_messages == -1) no_messages = 2147483647
    print*,'no_messages=',no_messages

    file=' '
    input_file=' '

    narg=MPL_iargc()
    LL_error = (narg < 2)

    narg = min(narg,size(carg))
    do  j=0,narg
      call MPL_getarg(j,carg(j))
      if (myproc == 1) print *,'arg#',j,'="'//trim(carg(j))//'"'
    end do

    copen='UNKNOWN'

    thinning=1

  number_of_pools = 1
  j = 1
  do while (j <= narg)
    if(carg(j) == '-i' .AND. j < narg) then
       input_file=carg(j+1)
       j = j + 1
    elseif(carg(j) == '-s' .AND. j < narg) then
       read(carg(j+1),*) number_of_pools  ! Total no. of pools requested for 'NEW' or 'UNKNOWN'
       j = j + 1
    elseif(carg(j) == '-d' .AND. j < narg) then
       read(carg(j+1),*) thinning
       j = j + 1
    elseif(carg(j) == '-n') then
       copen='NEW'
    elseif(carg(j) == '-l' .AND. j < narg) then
       dbase=carg(j+1)
       j = j + 1
    else
      if (myproc == 1) write(0,*) '***Error: Unrecognized arg#',j,' "'//trim(carg(j))//'"'
      LL_error = .TRUE.
    end if
    j = j + 1
  end do ! do while (j <= narg)

  if (LL_error) then
    CALL usage()
    CALL ODB_abort('bufr2odb', 'Invalid command line args')
  endif

!
!-- Open new database for creation (set it to use number_of_pools )
!   ---------------------------------------------------------------

100 continue
    old_npools = 0
    excess_pools = 0
    npools = number_of_pools
    if (copen == 'NEW') then
       h = ODB_open(dbase, 'NEW', npools)
       if (h <= 0) then
          write(0,*) '***Error: Unable to ODB_open, invalid handle=',h
          call ODB_abort('MAIN','Unable to ODB_open',h)
          call bexit(2)
       endif
    else
       h = ODB_open(dbase, 'UNKNOWN', npools, old_npools=old_npools)
       if (h <= 0) then
          write(0,*) '***Warning: Invalid handle=',h,' from ODB_open('//&
               & trim(dbase)//',"'//trim(copen)//'")'
          copen = 'NEW'
          goto 100
       endif
       excess_pools = number_of_pools - old_npools
    endif

    if (excess_pools > 0) npools = ODB_addpools(h, excess_pools)


    call getmemstat(0, 'BUFR2ODB after ODB_OPEN')

    if (myproc == 1) write(0,*) 'Opened database="'//trim(dbase)//'" : npools=',npools
    if (myproc == 1) write(0,*) 'old_npools, excess_pools = ',old_npools, excess_pools 

!-- Do not remember anything from previous messages

!    IBIGVAL1 = 0
!    ISPEEDUP = 0
!    INEWKEY  = 0
!    IBIGVAL2 = 0
!    IDUMMY1  = 0
!    IDUMMY2  = 0
!    IDUMMY3  = 0
!    IDUMMY4  = 0
!    call BUSET(IBIGVAL1,ISPEEDUP,INEWKEY,IBIGVAL2,&
!   &           IDUMMY1 ,IDUMMY2 ,IDUMMY3,IDUMMY4   )

    lstype(:) = .TRUE.
    istype_prev = -1

!   Get variable indices
!   --------------------

    call get_varindex(h)

!   Get variable numbers
!   --------------------

    call getval(h)

    n=0

    allocate(pool_list(number_of_pools))
    pool_list(:) = 0
    number_of_pools_actual = 0

    do jj=1,number_of_pools
      if (jj <= old_npools) cycle
      if (ODBMP_physproc(jj) /= myproc) cycle
      number_of_pools_actual = number_of_pools_actual + 1
      pool_list(number_of_pools_actual) = jj
    enddo

    allocate(ilock(number_of_pools_actual))
    do jj=1,number_of_pools_actual
      CALL OML_INIT_LOCK(ilock(jj))
      CALL OML_SET_LOCK(ilock(jj))
    enddo

   izero = 0
   INUMT = OML_MAX_THREADS()
   LLrepack = .TRUE.

!$OMP PARALLEL FIRSTPRIVATE(izero) PRIVATE(ZHOOK_HANDLE_OMP,rc,IT,jj) IF (INUMT > 1)
   IT = OML_MY_THREAD()
   IF (LHOOK) CALL DR_HOOK('BUFR2ODB:OMP_REGION',0,ZHOOK_HANDLE_OMP)

!$OMP MASTER
  POOL_LOOP: do jj=1,number_of_pools_actual

    pool_number = pool_list(jj)  ! Note: From module/init_module.F90 !! ;-(

    write(cdigit,'(i20)') pool_number - old_npools
    write(file,'(a,".",a)') trim(input_file),trim(adjustl(cdigit))

!-- Read in bufr file 
!   -----------------

!   Open input file

    write(0,*) myproc,it,': Opening BUFR-file "'//trim(file)//'" : pool#',pool_number

    iret=0
    call pbopen(iunit,trim(file),'r',iret)
    if(iret == -1) then
       print*,'Open failed'
       CALL ODB_abort('Open failed', trim(file), iret)
    elseif(iret == -2) then
       print*,'Invalid input file name'
       CALL ODB_abort('Invalid input file name', trim(file), iret)
    elseif(iret == -3) then
       print*,'Invalid open mode specified'
       CALL ODB_abort('Invalid open mode specified', trim(file), iret)
    end if

    iret=0

    do while(iret == 0)


      call pbbufr(iunit,kbuff,jbyte,kbufl,iret)
      if(iret == -1) then
         exit
      elseif(iret == -2) then
         print*,'File handling problem'
         CALL ODB_abort('File handling problem', trim(file), iret)
      elseif(iret == -3) then
         print*,'The size of kbuff is not sufficient for a product'
         CALL ODB_abort('The size of kbuff is not sufficient for a product', &
                         trim(file), iret)
      end if

      n=n+1
!     print*,'-------------------',n
      if(n > no_messages) then
        exit
      end if

      nbytpw=jbpw/8

      ierr=0
      ksec1(7)=0
      iword=kbufl/nbytpw+1
      call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,ierr)
      if(ierr /= 0) then
          print*,'bus012 : ierr=',ierr
          call bexit(2)
      end if

      istype = ksec1(7) ! this is the bufr message subtype
      if (istype /= istype_prev) then
!        write(0,*) myproc,': New subtype=',istype,' found ; previous=',istype_prev
        istype_prev = istype
      endif

      select case (istype)


      case ( 1, 3, 9, 11, 13, 19, 21:23 )

!       Synop land, ship, buoy, bathy and tesac surface
!       -----------------------------------------------

        call bufr2odb_synop(h,n,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_synop'
           call bexit(2)
        end if


#ifdef BOM
! subtype 60 = atovs from UKMO, 61 = local atovs
      case ( 54:55, 60:61 )
#else
      case ( 54:55 )
#endif

!       Atovs, tovs1b
!       -------------

        call bufr2odb_atovs(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_atovs'
           call bexit(2)
        end if

      case (   65 : 75)

!       Satem
!       -----

       call bufr2odb_satem(h,n,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_satem'
           call bexit(2)
        end if


#ifdef BOM
! BOM satob subtype 85 = JMA, 86 = NOAA, 87 = EUMETSAT
      case ( 82:87 )
#else
      case ( 82:83,87 )
#endif

!       Satob winds and HD winds
!       ------------------------

        call bufr2odb_satob(h,n,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_satob'
           call bexit(2)
        end if

      case ( 89 )

!       Geostationary radiances
!       -----------------------

        call bufr2odb_grad(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_grad'
           call bexit(2)
        end if

      case ( 189 )

!     MSG 12 channel radiances
!     ------------------------

      call bufr2odb_msg(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_msg'
           call bexit(2)
        end if

      case ( 153 )

!     FY-3 radiances (MWRI)
!     --------------
          call bufr2odb_mwri_1d(h,n,thinning,ierr)
          if(ierr /= 0) then
             print*,'Error in bufr2odb_ssmis_1d'
             call bexit(2)
          end if

      case ( 154 )

!     FY-3 radiances (VASS - IRAS, MWTS, MWTH)

          call bufr2odb_fy3(h,n,thinning,ierr)
          if(ierr /= 0) then
             print*,'Error in bufr2odb_fy3'
             call bexit(2)
          end if

      case (  95: 96 )

!       Wind profilers
!       --------------

       call bufr2odb_windprofiler(h,n,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_windprofiler'
           call bexit(2)
        end if


      case (91:92, 101:106 )

!       Temp, temp ship, temp drop, temp mobile and Pilot data
!       ------------------------------------------------------

        call bufr2odb_temp(h,n,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_temp'
           call bexit(2)
        end if

       case( 110 )

!      PGPS 
!      ----

       call bufr2odb_pgps(h,n,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_pgps'
           call bexit(2)
        end if


       case ( 212 )

!       MERIS cloud optical thickness and water vapour
!       ---------------------------------------------

        call bufr2odb_meris(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_meris'
           call bexit(2)
        end if

       case ( 122 )

!       SCAT wind scatterometer data ERS
!       --------------------------------

        call bufr2odb_scat(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_scat'
           call bexit(2)
        end if


      case ( 127 )
      
!       SSM/I Brightness Temp 
!       ---------------------

          call bufr2odb_ssmi(h,n,thinning,imodlev,ierr)
          if(ierr /= 0) then
             print*,'Error in bufr2odb_ssmi'
             call bexit(2)
          end if
        
       case( 156 )

!       Brightness temperatures windsat
!       ---------------------------------

          call bufr2odb_windsat(h,n,thinning,ierr)
          if(ierr /= 0) then
             print*,'Error in bufr2odb_windsat'
             call bexit(2)
          end if

       case ( 137 )

!       QSCAT winds
!       -----------

       call bufr2odb_qscat(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_qscat'
           call bexit(2)
        end if

       case( 203 )

!       SMOS data
!       ---------

       call bufr2odb_smos(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_smos'
           call bexit(2)
        end if

       case ( 135 )

!       OCEANSAT-2 winds
!       ----------------

       call bufr2odb_oscat(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_oscat'
           call bexit(2)
        end if

      case ( 205 )

!       SBUV ozone data (206 repacked as 205 for going through GEMS observation operator)
!       ---------------------------------------------------------------------------------

        call bufr2odb_205(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_205'
           call bexit(2)
        end if

       case ( 139 )

!       ASCAT
!       -----

       call bufr2odb_ascat(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_ascat'
           call bexit(2)
        end if


      case ( 206 )

!       SBUV ozone data
!       ---------------

        call bufr2odb_reo3(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_reo3'
           call bexit(2)
        end if

      case ( 207 )

!       MODIS aerosol data
!       ------------------

        call bufr2odb_modisaer(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_modisaer'
           call bexit(2)
        end if

      case ( 208 )

!       GEMS chemicals (integrated mass density) with no averaging kernels
!       ------------------------------------------------------------------

        call bufr2odb_gch1(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_gch1'
           call bexit(2)
        end if

      case ( 209 )

!       GEMS chemicals (integrated mass density) with averaging kernels
!       ---------------------------------------------------------------

        call bufr2odb_gch2(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_gch2'
           call bexit(2)
        end if

      case ( 215 )

!       GEMS volumetric mixing ratio with no averaging kernels
!       ------------------------------------------------------

        call bufr2odb_gch3(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_gch3'
           call bexit(2)
        end if

      case ( 216 )

!       GEMS volumetric mixing ratio with averaging kernels and a priori profile
!       ------------------------------------------------------------------------

        call bufr2odb_gch4(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_gch4'
           call bexit(2)
        end if

      case ( 217 )

!       GEMS integrated mass denisty with averaging kernels and a priori profile
!       ------------------------------------------------------------------------

        call bufr2odb_gch5(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_gch5'
           call bexit(2)
        end if

      case ( 57 )

!       AIRS brightness temperatures for 324 channels

        call bufr2odb_airs(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_airs'
           call bexit(2)
        end if

      case ( 49 )

!       SSMIS brightnes temperatures for 24  channels
          call bufr2odb_ssmis_1d(h,n,thinning,ierr)
          if(ierr /= 0) then
             print*,'Error in bufr2odb_ssmis_1d'
             call bexit(2)
          end if

      case ( 59 )

!       AMSRE brightness temperatures for 12 channels

          call bufr2odb_amsre_1d(h,n,thinning,ierr)
          if(ierr /= 0) then
             print*,'Error in bufr2odb_amsre_1d'
             call bexit(2)
          end if

      case ( 129 )

!       TMI brightness temperatures for 9 channels
           call bufr2odb_tmi_1d(h,n,thinning,ierr)
           if(ierr /= 0) then
              print*,'Error in bufr2odb_tmi_1d'
              call bexit(2)
           end if

      case ( 140 )

!       Metar data
!       ----------

        call bufr2odb_metar(h,n,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_metar'
           call bexit(2)
        end if

      case ( 142:145 )

!       Airep, amdar and acar aircraft data
!       -----------------------------------

        call bufr2odb_aircraft(h,n,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_airep'
           call bexit(2)
        end if

      case ( 164 )

!       PAOB data
!       ---------

        call bufr2odb_paob(h,n,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_paob'
           call bexit(2)
        end if


      case ( 250 )

!       Radio occultation data
!       ----------------------

        call bufr2odb_radio(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_radio'
           call bexit(2)
        end if


      case ( 251 )

!       AEOLUS L1B windprofile data
!       ---------------------------

        ierr = 0
        call bufr2odb_aeolus(h,n,imodlev,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_aeolus'
           call bexit(2)
        end if


      case ( 240 ) 

!        IASI data
!       ----------------------

        call bufr2odb_iasi(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_iasi'
           call bexit(2)
        end if


       case default

         if (istype > 0 .and. istype <= nmax_stype) then
           if (lstype(istype)) then
             write(0,*) myproc,': ***Warning: Unsupported subtype=',istype,' found ; skipped'
             lstype(istype) = .FALSE. ! Prevent multiple prints per processor for this subtype
           endif
         endif

       end select

    end do ! while(iret == 0)

!!    write(0,*) myproc,it,': Releasing lock ',jj,' ...'
    CALL OML_UNSET_LOCK(ilock(jj))

    call pbclose(iunit, iret)

    IF (INUMT == 1 .and. jj < number_of_pools_actual) then
      rc = ODB_swapout(h, '*', poolno=pool_list(jj), save=.TRUE., repack=LLrepack)
    ENDIF
  
  end do POOL_LOOP ! do jj=1,number_of_pools_actual
!$OMP END MASTER

!-- finish with poolno=pool_number (release it also from memory -- after save)
!   Note: Now with openmp, one non-master thread in turn takes care of ODB-saving the PREVIOUS pool,
!   so that the processing of the next pool (by the master) is not held, but can go ahead (see NOWAIT)

  IF (INUMT > 1) THEN
!$OMP DO SCHEDULE(dynamic,1)
    !-- Note: we start from index izero=0 (=do nothing) in order to allocate that for the (possible) thread#1.
    !         All but last pool (since ODB_close() takes care of the last)
    do jj=izero,number_of_pools_actual-1
      if (jj <= 0) cycle
!!      write(0,*) myproc,it,': Acquiring lock ',jj,' ...'
      CALL OML_SET_LOCK(ilock(jj))
      if (myproc == 1) write(0,*) myproc,it,': Calling ODB_swapout() for ',jj
      rc = ODB_swapout(h, '*', poolno=pool_list(jj), save=.TRUE., repack=LLrepack)
      if (myproc == 1) write(0,*) myproc,it,'> ODB_swapout() for ',jj,' done.'
    enddo
!$OMP END DO NOWAIT
  ENDIF
  IF (LHOOK) CALL DR_HOOK('BUFR2ODB:OMP_REGION',1,ZHOOK_HANDLE_OMP)
!$OMP END PARALLEL

    print*,myproc,': Number of bufr messages processed ', n
    if (myproc == 1) print*,'Thinning applied ', thinning

    deallocate(pool_list)
    deallocate(ilock)

!-- Close database with save

    call getmemstat(0, 'BUFR2ODB before ODB_CLOSE')

    rc = ODB_close(h, save=.TRUE.)

    rc = ODB_end()

    IF (LHOOK) CALL DR_HOOK('BUFR2ODB',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE usage()
implicit none
if (myproc == 1) then
  write(0,*)'Usage -- bufr2odb -i inputfile -s number_of_pools'
  write(0,*)'                  -n -d thinning -l db'
  write(0,*)'      inputfile   -- input file name'
  write(0,*)'      number_of_pools -- number of pools default=1'
  write(0,*)'      -n          -- new db created, default=unknown'
  write(0,*)'      db          -- data base name, default=ECMA'
else
  call codb_sleep(20)
endif
END SUBROUTINE usage

 END PROGRAM bufr2odb
