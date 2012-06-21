       PROGRAM bufr2odb
USE PARKIND1  ,ONLY : JPIM     ,JPRB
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
!---------------------------------------------------------------------------

 USE odb_module
 USE init_module
 USE bufr_module
 USE varindex_module
 USE getval_module
 USE YOMHOOK, ONLY : LHOOK, DR_HOOK

#ifdef NAG
 use f90_unix_env,  only: getenv, iargc, getarg
 use f90_unix_proc, only: sleep
#endif
    implicit none



    character(len=10) :: dbase = 'ECMA'
    INTEGER(KIND=JPIM) rc, h, npools, poolno, old_npools
    REAL(KIND=JPRB) str_real8

!   Local variable


    INTEGER(KIND=JPIM)                 :: iret,ierr
    INTEGER(KIND=JPIM)                 :: iword
    INTEGER(KIND=JPIM)                 :: nbytpw
    INTEGER(KIND=JPIM)                 :: i,j 
    INTEGER(KIND=JPIM)                 :: n
    INTEGER(KIND=JPIM)                 :: narg
#ifndef NAG
    INTEGER(KIND=JPIM)                 :: iargc
#endif
    INTEGER(KIND=JPIM)                 :: iunit
    INTEGER(KIND=JPIM)                 :: idb_len
    INTEGER(KIND=JPIM)                 :: pool_size,pool_no
    INTEGER(KIND=JPIM)                 :: myproc,nproc,pid
    INTEGER(KIND=JPIM)                 :: thinning
    INTEGER(KIND=JPIM)                 :: total_pools
    INTEGER(KIND=JPIM)                 :: pool_no_default
    INTEGER(KIND=JPIM)                 :: excess_pools
    INTEGER(KIND=JPIM)                 :: add_pool

    INTEGER(KIND=JPIM)                 :: IBIGVAL1, ISPEEDUP, INEWKEY, IBIGVAL2
    INTEGER(KIND=JPIM)                 :: IDUMMY1, IDUMMY2, IDUMMY3, IDUMMY4

    character(len=256), dimension(300) :: carg
    character(len=10)                 :: copen
    character(len=256)                :: file
    character(len=12)                 :: cdigit
   
    INTEGER(KIND=JPIM)                 :: no_messages
    character(len=6)        :: no_mess

    INTEGER(KIND=JPIM), parameter      :: nmax_stype = 255
    logical                   :: lstype(nmax_stype), LL_error
    INTEGER(KIND=JPIM)                 :: istype, istype_prev
    REAL(KIND=JPRB)                    :: ZHOOK_HANDLE
    INTEGER(KIND=JPIM)                 :: INDENT, IMODLEV

    IF (LHOOK) CALL DR_HOOK('BUFR2ODB',0,ZHOOK_HANDLE)

!----------------------------------------------------------------------------------
!   Initialize parallel processing

!   myproc ---
!   nproc  --- 
!   pid    ---

    rc=ODB_init(myproc=myproc,nproc=nproc,pid=pid)


!----------------------------------------------------------------------------------

!   Get program arguments

    imodlev = 0 ! No. of model levels (sensed from $LEVELS)
    call getenv("LEVELS",cdigit)
    if (cdigit /= ' ') read(cdigit,*) imodlev

    no_messages = -1
    call getenv("NUM_MESS",no_mess)
    if (no_mess /= ' ') then
      read(no_mess,*) no_messages
    endif
    if (no_messages == -1) no_messages = 2147483647

    file=' '
    input_file=' '

    narg=iargc()
    LL_error = (narg < 2)

    narg = min(narg,size(carg))
    do  j=1,narg
      call getarg(j,carg(j))
    end do

    copen='UNKNOWN'

    thinning=1
    total_pools=1

  j = 1
  do while (j <= narg)
    if(carg(j) == '-i' .AND. j < narg) then
       input_file=carg(j+1)
       j = j + 1
    elseif(carg(j) == '-s' .AND. j < narg) then
       read(carg(j+1),*) number_of_pools
       j = j + 1
    elseif(carg(j) == '-p' .AND. j < narg) then
       read(carg(j+1),*) add_pool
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

    npools = 1 !0
    h = ODB_open(dbase, copen,npools, old_npools)
    if(h <= 0) then
      write(0,*) 'Invalid handle=',h,' from ODB_open'

      h = ODB_open(dbase, 'NEW', npools,old_npools)
      if(h <= 0) then
         write(0,*) 'Invalid handle=',h,' from ODB_open'
         call ODB_abort('MAIN','Invalid handle',h)
         call bexit(2)
      end if
    end if

    call getmemstat(0, 'BUFR2ODB after ODB_OPEN')

!   if(copen == 'UNKNOWN') then
!      excess_pools= number_of_pools
!   else
       excess_pools= number_of_pools - ( npools - old_npools)
!   end if

    if(add_pool == 1 ) then
       npools = ODB_addpools(h, excess_pools)
    end if

    pool_number=npools - number_of_pools+1

    if (myproc == 1) write(0,*) 'Opened database="'//trim(dbase)//'" : npools=',npools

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
    pool_no=pool_number

    POOL_LOOP: do pool_no_default=1,number_of_pools

    if (ODBMP_physproc(pool_no_default) /= myproc) cycle POOL_LOOP

    pool_number= pool_no_default  + pool_no - 1

    write(cdigit,'(i12)') pool_no_default
    write(file,'(a,".",a)') trim(input_file),trim(adjustl(cdigit))

!-- Read in bufr file 
!   -----------------


!   Open input file

    write(0,*) myproc,': Opening BUFR-file "'//trim(file)//'" : pool#',pool_number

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


      istype = ksec1(7)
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


      case ( 54:55 )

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


      case ( 82:83,87 )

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


       case ( 122 )

!       SCAT wind scatterometer data ERS
!       --------------------------------

        call bufr2odb_scat(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_scat'
           call bexit(2)
        end if


      case ( 127 )

!       SSBT SSMI/T-1  brightness temperatures
!       ---------------------------------

       call bufr2odb_ssmi(h,n,thinning,imodlev,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_ssmi'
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


      case ( 206 )

!       SBUV ozone data
!       ---------------

        call bufr2odb_reo3(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_reo3'
           call bexit(2)
        end if

      case ( 57 )

!       AIRS brightness temperatures for 324 channels

        call bufr2odb_airs(h,n,thinning,ierr)
        if(ierr /= 0) then
           print*,'Error in bufr2odb_airs'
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


       case default

         if (istype > 0 .and. istype <= nmax_stype) then
           if (lstype(istype)) then
             write(0,*) myproc,': ***Warning: Unsupported subtype=',istype,' found ; skipped'
             lstype(istype) = .FALSE. ! Prevents multiple prints per processor for this subtype
           endif
         endif

       end select

    end do ! while(iret == 0)

    call pbclose(iunit, iret)

!-- finish with poolno=pool_number (release it also from memory -- after save)

    rc = ODB_swapout(h, '*', poolno=pool_number, save=.TRUE.)

    end do POOL_LOOP ! do pool_no_default=1,number_of_pools

    print*,myproc,': Number of bufr messages processed ', n
    if (myproc == 1) print*,'Thinning applied ', thinning

!-- Close database with save

    call getmemstat(0, 'BUFR2ODB before ODB_CLOSE')

    rc = ODB_close(h, save=.TRUE.)

    rc = ODB_end()

!    INDENT = 0
!    IF (MYPROC == 1) CALL C_DRHOOK_PRINT(0,1,2,INDENT)

    IF (LHOOK) CALL DR_HOOK('BUFR2ODB',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE usage()
implicit none
if (myproc == 1) then
  write(0,*)'Usage -- bufr2odb -i inputfile -p add_pool -s number_of_pools'
  write(0,*)'                  -n -d thinning -l db'
  write(0,*)'      inputfile   -- input file name'
  write(0,*)'      add_pool    -- 0 no additional pools; 1 add new pools'
  write(0,*)'      number_of_pools -- number of pools default=1'
  write(0,*)'      -n          -- new db created, default=unknown'
  write(0,*)'      db          -- data base name, default=ECMA'
else
  call sleep(20)
endif
END SUBROUTINE usage

 END PROGRAM bufr2odb
