
      program qscat_filter_bufr25km

!****qscat_filter_bufr25km
!
!     PURPOSE:
!
!        Filter concatenated 25km QuikSCAT BUFR files to
!        remove incomplete and duplicate BUFR messages.
!
!        Additionally filter performs two functions essential
!        for qretrieve program (to be run after this) to work:
!
!         (1) Creates the file qscat_orbit_number.txt
!         (2) Orders BUFR messages by time
!
!     USAGE:
!
!        % qscat_filter -i infile -o outfile [ -n nmess -s nskip ]
!
!          INPUT :
!
!          -i infile
!               Input file name.  Must be a QSCAT 25km BUFR file (rainy or non-rainy).
!
!          -n nmess
!               Number of input BUFR messages to convert.  Default is convert
!               the first max_bufr_msg BUFR messages in the input file.
!
!          -s nskip
!               Number of input BUFR messages to skip before filtering. Default
!               is nskip=0.
!
!          OUTPUT :
!
!          -o outfile
!               Output file to which BUFR messages are written.
!
!
!     METHOD:
!
!     0.  Define constants and defaults
!     1.  Process command line args
!     2.  Read 25 km BUFR file
!     3.  Process orbit/row information and choose which BUFR messages to keep
!     4.  Re-read the file and store BUFR messages to be kept
!     5.  Write out stored messages in orbit/row order
!     6.  Summary prints
!
!
!     EXTERNALS.
!
!          call getarg                  |  system routine
!          call read_qscat25kmbufr      |  from AER
!          call pbopen                  |  from ECMWF
!          call pbbufr                  |  from ECMWF
!          call pbclose                 |  from ECMWF
!          call pbwrite                 |  from ECMWF
!
!
!     LANGUAGE: f90
!
!
!     Reference.
!
!          SeaWinds Processing and Analysis Center (SeaPAC),
!          Level 2A Data Software Interface Specification,
!          QuikSCAT Era.
!
!          Barry Weiss, January 2000, JPL D-16078
!
!          SeaWinds Processing and Analysis Center (SeaPAC),
!          Level 2B Data Software Interface Specification,
!          QuikSCAT Era.
!
!          Barry Weiss, January 2000, JPL D-16079
!
!
!     Author.
!
!          M. Leidner    *ECMWF*       14 Dec 1999
!
!
!     Modifications.
!          M. Leidner  4 March 2000
!              Improved code efficiency by reading file only once
!              (algorithm design by Ross Hoffman, AER)
!
!          F. GUILLAUME METEO FRANCE  11/2009
!              check for memory allocations
!
!     -----------------------------------------------------------------

      USE ecsort_mix   , ONLY : keysort

      implicit none

!     Command line arguments

      character *2 :: switch
      character *6 :: carg
      character *256 :: infile, outfile
      integer :: j, narg, nmess, nskip, iretalloc
      logical :: okargs, lfirst, lrainybufr, lrainybufr_first

!     QSCAT MGDR Data Storage Arrays (25km)
!     NumberWindVectorCells, NumberBeams, MaximumWINDs
      integer, parameter :: nwvc=76
      integer, parameter :: nb=4
      integer, parameter :: mwind=4

      character *24 :: WVC_Row_Time

      real ::       Cross_Track_Res, Along_Track_Res

      real, dimension(nwvc) ::
     &              WVC_Lat, WVC_Lon, Model_Speed, Model_Dir

      real, dimension(mwind,nwvc) ::
     &              Wind_Speed, Wind_Dir,
     &              Wind_Speed_Err, Wind_Dir_Err,
     &              Max_Likelihood_Est

      real, dimension(nb,nwvc) ::
     &              Sigma0_Lat, Sigma0_Lon,
     &              Sigma0_Azimuth, Sigma0_Incidence,
     &              Sigma0, Kp_Alpha, Kp_Beta,
     &              Kp_Gamma, Sigma0_Atten_Value

      real, dimension(nwvc) ::
     $              MP_Rain_Index,
     $              Tb_Mean_H,
     $              Tb_Mean_V,
     $              Tb_StdDev_H,
     $              Tb_StdDev_V,
     $              Tb_Rain_Rate,
     $              Tb_Attenuation

      integer ::    Rev_Number, WVC_Row, Satellite_ID, Instrument_ID,
     &              GMF_ID, Software_ID, time_to_edge

      integer, dimension(nwvc) ::
     &              WVC_Quality_Flag, WVC_Selection,
     &              WVC_Col, Num_Ambigs,
     &              Sigma0_In_Cell, Num_Fore_Inner,
     &              Num_Fore_Outer, Num_Aft_Inner,
     &              Num_Aft_Outer,
     $              NOF_Rain_Index,
     $              Num_Tb_H,
     $              Num_Tb_V

      integer, dimension(nb,nwvc) ::
     &              Sigma0_Surface_Flag,
     &              Sigma0_Qual_Flag,
     &              Sigma0_Mode_Flag,
     &              K_Polar

!     Counters, local variables
!     n               - counter; number of input BUFR messages read
      integer :: n, irow

!     Local variables for filter program
      integer, parameter ::  max_rows=1624

      integer imsg, iorb, iorbit, istore,
     &        jorb,jstore, morbits, nout,
     &        old_Rev_Number
      integer, allocatable :: Rev_Numbers(:)
      integer NONE, NTWO, NINCOMPLETE, NZERO
      logical :: leof, found, ldebug

!     BUFR file input/output variables
     
      integer, parameter :: jbufl=20000
      integer, dimension(jbufl) :: kbufr
      integer return_code, ounit, kbufl, ksize, iret

!     Data structure for BUFR message storage and filtering
      integer, parameter :: for_in=1, for_out=2, aft_in=3, aft_out=4
      integer, parameter :: max_bufr_msg=10000
      type bufr_message
         integer, pointer :: kbufr(:)
         integer :: kbufl, orbit, row, nsig0(0:4), time_to_edge
         character :: row_time*24
      end type bufr_message
      type (bufr_message), dimension(max_bufr_msg) :: messages
      real sortkey(max_bufr_msg,4)
      integer indexsort(max_bufr_msg)
      integer mkey(4), irev_num_sigma, imax_num_sigma0, iact_orbit
      integer iact_row, iact_record

!     -----------------------------------------------------------------
!**   0.  Define constants and defaults

      nskip=0
      istore=0
      lfirst=.true.
      nmess=max_bufr_msg
      morbits=ceiling(real(max_bufr_msg)/real(max_rows))
      allocate(Rev_Numbers(morbits),STAT=iretalloc)
      if (iretalloc /= 0) stop 'Cannot allocate memory for Rev_Numbers'
      old_Rev_Number=-1
      leof=.false.      ! local flag indicating if End Of File has been reached or not
      ldebug=.false.    ! flag to unleash a torrent of debugging prints to fort.444
      iorbit=0          !! new initialization

!     Initialize data structure

      do imsg=1,max_bufr_msg
         messages(imsg)%kbufl        = -1
         messages(imsg)%orbit        =  0
         messages(imsg)%row          = -1
         messages(imsg)%nsig0(:)     =  0
         messages(imsg)%time_to_edge =  0
         messages(imsg)%row_time     = ' '
      enddo

!     -----------------------------------------------------------------
!**   1.  Process command line args

      narg = COMMAND_ARGUMENT_COUNT()
      okargs=narg.ge.4 .and. narg.le.8
      if (okargs) then
         j=1
 100     if (j.le.narg) then
            call getarg(j,switch)
            if(switch.eq.'-i' .and. j.lt.narg) then
               call getarg(j+1,infile)
               j=j+2
            elseif(switch.eq.'-o' .and. j.lt.narg) then
               call getarg(j+1,outfile)
               j=j+2
            elseif(switch.eq.'-n' .and. j.lt.narg) then
               call getarg(j+1,carg)
               read (carg,'(i6)') nmess
               j=j+2
            elseif(switch.eq.'-s' .and. j.lt.narg) then
               call getarg(j+1,carg)
               read (carg,'(i6)') nskip
               j=j+2
            else
               okargs=.false.
               j=narg+1
            endif
            go to 100
         endif
      endif

      if (.not.okargs) then
         write (*,*) 'Usage -- qscat_filter -i infile ',
     &        '-o outfile [ -n nmess -s nskip ]'
         stop 'Improper command line usage.'
      end if


!     -----------------------------------------------------------------
!**   2.  Read 25 km BUFR file

      write(*,*) 'Beginning to read 25 km QuikSCAT BUFR data...'
      nzero=0
      loop_readbufr: do n=1,nskip+nmess

         call read_qscat25kmbufr
     i        ( infile, n, nskip, nmess,
     o        WVC_Row_Time, Rev_Number, WVC_Row,
     o        WVC_Lat, WVC_Lon, WVC_Quality_Flag,
     o        Model_Speed, Model_Dir, Num_Ambigs,
     o        Wind_Speed, Wind_Dir, Wind_Speed_Err, Wind_Dir_Err,
     o        Max_Likelihood_Est, WVC_Selection,
     o        Sigma0_In_Cell, Sigma0_Lat, Sigma0_Lon,
     o        Sigma0_Azimuth, Sigma0_Incidence,
     o        Sigma0, Kp_Alpha, Kp_Beta, Kp_Gamma,
     o        Sigma0_Atten_Value, Sigma0_Qual_Flag,
     o        Sigma0_Mode_Flag, Sigma0_Surface_Flag,
     o     MP_Rain_Index,
     o     NOF_Rain_Index,
     o     Tb_Mean_H,
     o     Tb_Mean_V,
     o     Tb_StdDev_H,
     o     Tb_StdDev_V,
     o     Num_Tb_H,
     o     Num_Tb_V, 
     o     Tb_Rain_Rate,
     o     Tb_Attenuation,
     o        Satellite_ID, Instrument_ID,
     o        Cross_Track_Res, Along_Track_Res,
     o        WVC_Col, GMF_ID, Software_ID,
     o        Num_Fore_Inner, Num_Fore_Outer,
     o        Num_Aft_Inner, Num_Aft_Outer,
     o        K_Polar, Time_to_Edge, lrainybufr, KBUFL, KBUFR, leof )


         if(leof) exit loop_readbufr

         if(lfirst) then
           lrainybufr_first=lrainybufr
         else
           if((lrainybufr .and. .not.lrainybufr_first) .or.
     &       (.not.lrainybufr .and. lrainybufr_first)) then
             stop 'lrainybufr.ne.lrainybufr_first'
           endif
         endif

         if(WVC_Row == 0) then
           nzero=nzero+1
           WRITE(*,*) '     row is ZERO!!!  message=',n
           cycle
         endif

         if (n <= nskip) cycle

         if(n > max_bufr_msg) then
           WRITE(*,*) 'Not enough space.  max_bufr_msg=', max_bufr_msg,
     &      ' and current n=',n
           stop 'Not enough space...increase parameter max_bufr_msg'
         endif

         istore=istore+1

         ksize=ceiling(real(KBUFL)/4.)
!      if (istore <=20)  write(*,*)
!     & ' istore KBUFL ksize KBUFR(1:ksize)=', 
!     &   istore,KBUFL,ksize,KBUFR(1:ksize)

!*    2.1  Store orbit number occurances

         if(Rev_Number /= old_Rev_Number) then

!          Have we already encounterd this Rev_Number?
!          Look through Rev_Numbers already encountered

           found=.false.
           do jorb=1,iorbit
             if(Rev_Number == Rev_Numbers(jorb)) then
               iorb=jorb
               found=.true.
               WRITE(*,*) '     encountered old orbit number: ',
     &          Rev_Number
             endif
           enddo
           if(.not.found) then
             WRITE(*,*) '     encountered new orbit number: ',
     &        Rev_Number
             iorbit=iorbit+1
             if(iorbit>MORBITS) stop 'Not enough space...increase 
     &        parameter MORBITS.'
             Rev_Numbers(iorbit)=Rev_Number
             iorb=iorbit
           endif
           old_Rev_Number=Rev_Number
         endif


!*    2.2.1 Store orbit number, row number, number of sigma-0's and time_to_edge
 
         where (Num_Fore_Inner < 0 )
           Num_Fore_Inner=0
         end where
         where (Num_Fore_Outer < 0 )
           Num_Fore_Outer=0
         end where
         where (Num_Aft_Inner < 0 )
           Num_Fore_Inner=0
         end where
         where (Num_Fore_Outer < 0 )
           Num_Fore_Outer=0
         end where


         allocate(messages(istore)%kbufr(ksize),STAT=iretalloc)
         if (iretalloc /= 0) stop 'cannot allocate memory for messages'
         messages(istore)%kbufr(:)       = KBUFR(1:ksize)
         messages(istore)%kbufl          = KBUFL
         messages(istore)%orbit          = Rev_Number
         messages(istore)%row            = WVC_row
         messages(istore)%nsig0(for_in)  = sum(Num_Fore_Inner)
         messages(istore)%nsig0(for_out) = sum(Num_Fore_Outer)
         messages(istore)%nsig0(aft_in)  = sum(Num_Aft_Inner)
         messages(istore)%nsig0(aft_out) = sum(Num_Aft_Outer)
         messages(istore)%nsig0(0)    = sum(messages(istore)%nsig0(1:4))
         messages(istore)%time_to_edge   = Time_to_Edge
         messages(istore)%row_time       = WVC_Row_Time

!*    2.2.2 Compute sort key and store sort key


         irev_num_sigma = messages(istore)%nsig0(0)
 
         sortkey(istore,1) = Rev_Number
         sortkey(istore,2) = WVC_row
         if (lrainybufr) then
           sortkey(istore,3) = Time_to_Edge
         else
           sortkey(istore,3) = irev_num_sigma
         endif
         sortkey(istore,4) =istore

         if (leof) then
           WRITE(*,*) 'Successful finish of filtering'
           exit
         endif

      enddo loop_readbufr


      if(ldebug) then
      	WRITE(444,*)
      	WRITE(444,*)             '******** OCCURRENCES *********'
      	WRITE(444,'(a)')         '        orbit numbers....'
      	WRITE(444,'(a,15(i10))')  ' row |  ',(Rev_Numbers(jorb), jorb=1,
     & 	iorbit)
      endif

!     -----------------------------------------------------------------
!**   3.  Sort the data according to the key

      mkey(1) = 1
      mkey(2) = 2
      mkey(3) = -3
      mkey(4) = 4

!      write(*,*) 'Before call to KEYSORT:'
!      write(*,*) '            sortkey(1:20,1) = ', sortkey(1:20,1)
!      write(*,*) '            sortkey(1:20,2) = ', sortkey(1:20,2)
!      write(*,*) '            sortkey(1:20,3) = ', sortkey(1:20,3)
!      write(*,*) '            sortkey(1:20,4) = ', sortkey(1:20,4)

!     CALL KEYSORT(iret, sortkey, istore, multikey=mkey, 
!    &   index=indexsort, transposed=.FALSE.)
      CALL KEYSORT(iret, sortkey, istore, multikey=mkey, 
     &   transposed=.FALSE.)

!      write(*,*) 'After call to KEYSORT: iret = ', iret
!      write(*,*) '            sortkey(1:20,1) = ', sortkey(1:20,1)
!      write(*,*) '            sortkey(1:20,2) = ', sortkey(1:20,2)
!      write(*,*) '            sortkey(1:20,3) = ', sortkey(1:20,3)
!      write(*,*) '            sortkey(1:20,4) = ', sortkey(1:20,4)

!      stop 'Testing, testing...'

      write(*,*) 'Finding duplicate/incomplete 25 km QuikSCAT BUFR ',
     & 'data...'

      NONE = 0
      NTWO = 0
      NINCOMPLETE = 0

      nout = NONE+NTWO+NINCOMPLETE

!     -----------------------------------------------------------------
!**   4.  Write out stored messages in orbit/row order

      write(*,*) 'Writing unique 25 km QuikSCAT BUFR data in time ',
     & 'order...'

!*    4.1  Open output BUFR file

      write(*,*)'     opening output BUFR file ',
     & outfile(1:index(outfile,' ')-1)
      return_code=0
      call pbopen(ounit,outfile(1:index(outfile,' ')-1),'w',return_code)
      if (return_code.eq.-1) stop 'Open failed'
      if (return_code.eq.-2) stop 'Invalid input file name'
      if (return_code.eq.-3) stop 'Invalid open mode specified'

!*    4.2  Begin loops over number of stored messages

      iorb=-1
      irow=-1
      imax_num_sigma0=-1

      loop_write: do jstore=1,istore

!*    4.2.1  Find the most complete row and write it to the file

        iact_record=sortkey(jstore,4)
!         print*, ' jstore iact_record =',jstore,iact_record
        iact_orbit=sortkey(jstore,1)
        iact_row=sortkey(jstore,2)

        if (iorb.ne.iact_orbit .or. irow.ne.iact_row) then

          iorb=iact_orbit
          irow=iact_row

!*        # of sigma0 stored in descending order, so the first
!         one is written out

          call pbwrite(ounit,messages(iact_record)%kbufr,
     &                       messages(iact_record)%kbufl,return_code)
              
          if(return_code.lt.0) then
            write(*,*) 'return_code=', return_code
            stop 'Call to pbwrite failed.'
          endif

!          write(*,*) 'wrote out BUFR message jstore=',  jstore
           NONE=NONE + 1
          imax_num_sigma0=messages(iact_record)%nsig0(0)

        else
          if (messages(iact_record)%nsig0(0) > imax_num_sigma0) then
            write(*,*) 'qscat_filter_bufr25km error. For Orbit ',
     &       iact_orbit,' Row ',iact_row,' record found with ' //
     &       'more sigma0 values '
            write(*,*) 'Number of sigma0 for this record ',
     &       messages(iact_record)%nsig0(0), ' expected maximum: ',
     &       imax_num_sigma0
            write(*,*) 'Inconsistency between # of sigma0 and ' // 
     &       'time_to_edge'
          elseif (messages(iact_record)%nsig0(0) ==
     &             imax_num_sigma0) then
               NTWO = NTWO + 1
          elseif (messages(iact_record)%nsig0(0) <
     &             imax_num_sigma0) then
             NINCOMPLETE = NINCOMPLETE + 1
          endif
          NONE=NONE - 1
        endif

!*    4.3  End loop over stored messages

!        if (jstore > 19) goto 12345
      enddo loop_write

!*    4.4  Close output BUFR file
12345 continue
      call pbclose(ounit,iret)

!*    4.6  Write out orbit numbers to text file

      open(unit=88,file='qscat_orbit_numbers.txt',form='formatted',
     & status='unknown') 
      do jorb=1,iorbit
        WRITE(88,'(I5.5)') Rev_Numbers(jorb)
      enddo
      close(88)

!     -----------------------------------------------------------------
!**   5.  Summary prints

      WRITE(*,1999)
      WRITE(*,2000)
      WRITE(*,2001) NONE
      WRITE(*,2002) NTWO
      WRITE(*,2003) NINCOMPLETE
      WRITE(*,2004) 0
      WRITE(*,2005)
      WRITE(*,2006) NONE, NTWO, NINCOMPLETE, NZERO,
     &              NONE + 2*NTWO + 2*NINCOMPLETE + NZERO
      WRITE(*,2007) NONE, NTWO, NINCOMPLETE, NZERO,
     &              NONE +   NTWO +   NINCOMPLETE


 1999 format(/'++ QSCAT FILTER PROCESSING SUMMARY +++++++++++++')
 2000 format('                               ',4X,'OUTPUT')
 2001 format('unique messages               =',I10)
 2002 format('duplicate messages            =',I10)
 2003 format('updated messages              =',I10)
 2004 format('messages with row number ZERO =',I10)
 2005 format('------------------------------------------------')
 2006 format('INPUT :', I10, ' + 2*(', I6, ') + 2*(', I6, ') + ', I10,
     &       ' = ', I10)
 2007 format('OUTPUT:', I10, ' +    ', I6, '  +    ', I6, '  + ', I10,
     &       ' = ', I10/)
      end

