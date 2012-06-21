      program splitbufr
!234567890c234567890c234567890c234567890c234567890c234567890c234567890c234567890
!
!**** SPLITBUFR - programme to split a file of BUFR data.
!
!**   PURPOSE
!     -------
!
!     To split a file of BUFR data accoring to input criteria, 
!     giving a number of output files each containing selected
!     sub-sets of the data.
!
!     INTERFACE
!     ---------
!
!     splitbufr -i infile [-o outfile -o1 outfile1 -s1 st11 ... st1n \
!               -on outfilen -sn stn1 ... stnm ... -n shipfile \
!               -a -wmo -p on -d on]
!
!      where
!
!              infile   - file name od BUFR input data.
!              outfile  - file name of primary ouput data .
!              outfile1 - file name of first secondary output.
!                 ...
!              outfilen - file name of nth secondary output.
!              st11 etc - list of subtypes to be written to
!                         outfile1.
!                 ...
!              stn1 etc - list of subtypes to be written to
!                         outfilen.
!                         (for each outfile any number of subtypes
!                          may be specified; up to 9 outfiles may
!                          be requested; subtypes not listed are
!                          written to the primary outfile).
!              -a       - causes all subtypes to be written to
!                         seperate files with names stxxx, where
!                         xxx is the sub-type number.
!              -n       - if coded, causes all ships with no
!                         name, or name SHIP to be written to
!                         shipfile
!              -wmo     - causes all WMO block numbers to be written
!                         to seperate files with names wmoxx, where
!                         xx is the WMO block number; data with
!                         character id's (eg SHIPs) are written to
!                         wmocc
!              -p on    - turns printing of BUFR on.
!              -d on    - turns debug printing on.
!
!     METHOD
!     ------
!
!     BUFR data are read. the preliminary sections are decoded.
!     They are then checked for sub-type, and written to the required
!     output file.
!
!
!     MODIFICATIONS
!     -------------
!
!     Original version - 26.01.95 - Rex Gibson
!
!
!     ------------------------------------------------------------------
!
      implicit logical(l,o,g), character*8(c,h,y)
!
      parameter(jdata =  9,jsec0=   3,jsec1= 40,jsec2=64 ,jsec3= 4,            &
     &          jsec4=   2,jtdlen=100,        &
     &          jkey=   64,jsubs=255)
      parameter (jvals=40000)
      parameter (j6h = 40 * 366 * 4)
      parameter (maxopen = 10)
      integer opened(maxopen)
      integer curopen
!
      character*80  yname
      character*60  yinfile,     youtfile,      yarg,       yarg2,             &
     &              yshipfile
      character*2   ywmo
      character*10  cdate
!
      dimension youtfile(10)
!
      dimension values(jvals)
!
      dimension ibuf(25000)
      dimension ikey(jkey)
      dimension isup(9)
      dimension iout(10)
      dimension idata(jdata),isec0(jsec0),isec1(jsec1)
      dimension isec2(jsec2),isec3(jsec3),isec4(jsec4)
      dimension isublook(jsubs), isubtot(jsubs), isubobs(jsubs)

      dimension ifiletot(j6h),ifiledate(j6h)
!
!     --------------------------------------------------------------
!
!*        1. Set initial values.
!            -------------------
!
  100 continue
      ibytepw=4
!
!*        1.1 Values per subtype
  110 continue
!
      do 112 j=1,jsubs
      isublook(j)=1
      isubtot(j) =0
      isubobs(j) =0
  112 continue
!
      do 114 j=1,j6h
      ifiletot(j)=-1
      ifiledate(j)=0
  114 continue
!
!
!*        1.2 Other values
!
      intype=0
      insubt=0
      ilastsub=0
      ilast=1
      curopen=0
      opened(:) = 0
!
      itdlen=jtdlen
!
      ifiles=0
      ilen=100000
      ibadship=0
!
      ldebug=.false.
      inum=0
      ibnums=0
      ibreps=0
!
      lsplitall=.false.
      lsplit6h=.false.
      lsplitall=.false.
      lsplitwmo=.false.
      lspopen=.false.
!
      lusual=.true.
      lfirst=.true.
      lshipfile=.false.
      lbadship=.false.
!
      youtfile(1)='splitbufr.out'
      yshipfile='nonames'
!
      zmiss=1.7e38
!
!*        1.3 Get arguments
  130 continue
      iargs=iargc()      
!
      j=1
  132 continue
      call getarg(j,yarg)
      j=j+1
  134 continue
      if (yarg(1:1).eq.'-') then
         if (yarg(2:2).eq.'i') then           ! input file name
             call getarg(j,yarg2)
             j=j+1
             yinfile=yarg2
         elseif (yarg(2:3).eq.'6h') then      ! split into 6hourly datasets
             lsplit6h=.true.
         elseif (yarg(2:2).eq.'a') then       ! split all sub-types
             lsplitall=.true.
         elseif (yarg(2:4).eq.'wmo') then     ! split wmo block numbers
             lsplitwmo=.true.
         elseif (yarg(2:2).eq.'o') then       ! output file names
             call getarg(j,yarg2)
             j=j+1
             ichs=index(yarg,' ')-1
             if (ichs.eq.2) then              ! check     <<<<<<<<<
                youtfile(1)=yarg2
             else
                read(yarg,'(2x,i1)')itemp
                youtfile(itemp+1)=yarg2
             endif
             ifiles=ifiles+1
         elseif (yarg(2:2).eq.'n') then       ! shipfile name
             call getarg(j,yarg2)
             j=j+1
             yshipfile=yarg2
             lshipfile=.true.
         elseif (yarg(2:2).eq.'s') then       ! sub-type options
             read(yarg,'(2x,i1)')itemp
             itemp=itemp+1
  136        continue
             call getarg(j,yarg2)
             j=j+1
             if (yarg2(1:1).eq.'-') then      ! check for new parm
                yarg=yarg2
                go to 134
             else
                itemp2=index(yarg2,' ')-1
                if (itemp2.eq.1) then
                   read(yarg2,'(i1)')itemp3
                elseif (itemp2.eq.2) then
                   read(yarg2,'(i2)')itemp3
                elseif (itemp2.eq.3) then
                   read(yarg2,'(i3)')itemp3
                else
                   write(*,'(a,a)')' impossible sub-type ',yarg2
                   call abort
                endif
                isublook(itemp3)=itemp
                write(*,'(a,i4,a,a)')' sub-type',itemp3,        &
     &               ' to be written to file ',youtfile(itemp)
                if (j.le.iargs) then
                   go to 136
                endif
             endif
         elseif (yarg(2:2).eq.'d') then       ! debug option
             call getarg(j,yarg2)
             write(*,'(i2,1x,a)')j,yarg2
             j=j+1
             ldebug=(yarg2(1:2).eq.'on')      ! print option
         elseif (yarg(2:2).eq.'p') then
             call getarg(j,yarg2)
             write(*,'(i2,1x,a)')j,yarg2
             j=j+1
             lprint=(yarg2(1:2).eq.'on')
         endif
      else
         if (j.eq.2) then
            write(*,'(a)')' ',                                                 &
     &      ' USAGE splitbufr -i infile [-a -o outfile  \ ',                   &
     &      '        -o1 outfile1 -s1 st11 ... st1n ... \ ',                   &
     &      '        -on outfilen -sn stn1 ... stnm ... \ ',                   &
     &      '        -a -p on -d on] ',' ',                                    &
     &      ' where',' ',                                                      &
     &      '   infile   - file name od BUFR input data.',                     &
     &      '   outfile  - file name of primary ouput data ',                  &
     &      '   outfile1 - file name of first secondary output',               &
     &      '      ...',                                                       &
     &      '   outfilen - file name of nth secondary output'
            write(*,'(a)')                                                     &
     &      '   st11 etc - list of subtypes to be written to',                 &
     &      '              outfile1',                                          &
     &      '      ...',                                                       &
     &      '   stn1 etc - list of subtypes to be written to',                 &
     &      '              outfilen',                                          &
     &      '              for each outfile any number of subtypes',           &
     &      '              may be specified; up to 9 outfiles may',            &
     &      '              be requested; subtypes not listed are',             &
     &      '              written to the primary outfile',                    &
     &      '   -n       - if coded, causes all ships with no',                &
     &      '       .      name, or name SHIP to be written to',               &
     &      '        .     shipfile',                                          &
     &      '   -a       - causes all subtypes to be written to',              &
     &      '              separate files with names stxxx, where',            &
     &      '              xxx is the sub-type number'
            call abort
         else
            write(*,'(a,a)')' unexpected argument ignored ',yarg
         endif
      endif
      if (j.le.iargs) then
         go to 132
      endif
!
  138 continue 
!
      if (lsplitall) then
         write(*,'(a,a)')' output files will be stxxx where ',                 &
     &        'xxx is each BUFR sub-type'
      elseif (lsplit6h) then
         write(*,'(a,a)')' output files will be bufryyyymmddhh where ',        &
     &        'yyyymmddhh is the analysis time '
      elseif (lsplitwmo) then
         write(*,'(a,a)')' output files will be wmoxx where ',                 &
     &        'xx is each WMO bloak number'
      else
         write(*,9977)yinfile,(youtfile(j),j=1,ifiles)
 9977    format(' input from file  ',a/        &
     &          ' output  to files ',a/(18x,a/))
      endif
!
      if (lshipfile) then
         write(*,'(a,a)')' unnamed ships will be output to ',                  &
     &       yshipfile
      endif
!
!     --------------------------------------------------------------
!
!*        2. Open files.
!            -----------
!
  200 continue
      call pbopen(in,yinfile,'r',iret)
      if (iret.ne.0) then
         write(*,'(a,i10)')' open error (input); iret =',iret
         call abort
      endif
!
      if (.not.lsplitall.and..not.lsplit6h) then
         do 212 j=1,ifiles
         call pbopen(iout(j),youtfile(j),'w',iret)
         if (iret.ne.0) then
            write(*,'(a,i10)')' open error (output); iret =',iret
            call abort
         endif
  212    continue
!
      endif
!
      if (lshipfile) then
         call pbopen(iship,yshipfile,'w',iret)
         if (iret.ne.0) then
            write(*,'(a,i10)')' open error (shipfile); iret =',iret
            call abort
         endif
      endif
!
      call buivar(ierr)
!
!     --------------------------------------------------------------
!
!*        3. Read and check data.
!            --------------------
!
  300 continue
      iret=0
!
!*        3.1 Read next BUFR.
  310 continue
      if (ldebug) then
         write(*,'(a,i10)')' BUFR read; number =',inum,                        &
     &                     ' ilen =',ilen,                                     &
     &                     ' ilenret =',ilenret
      endif
      call pbbufr(in,ibuf,ilen,ilenret,iret)
!
!*        3.2 Check read.
  320 continue
      if (iret.ne.0) then
         if (iret.eq.-1) then
            go to 900
         else
            write(*,'(a,i10)')' read error; iret =',iret
            if (iret.eq.-3) then
                write(*,'(a)')'      BUFR skipped - too big'
                go to 300
            else 
               call abort
            endif
         endif
      endif
      inum=inum+1
!###
!     if (inum.gt.6) stop
!###
      if (ldebug) then
         write(*,'(a,i10)')' BUFR read; number =',inum,                        &
     &                     ' ilen =',ilen,                                     &
     &                     ' ilenret =',ilenret
      endif
!
      inlen=ilenret
      iwords=ilenret/ibytepw
      if (iwords*ibytepw.lt.ilenret) iwords=iwords+1
      ioutlen=iwords*ibytepw
!
!*        3.3 Check type/subtype, etc.
  330 continue
!
      call bus012(iwords,ibuf,isup,isec0,isec1,isec2,ierr)
      if (ierr.ne.0) then
         write(*,'(a,i10)')' BUS012 error; return code =',ierr
         if (ldebug) then
            write(*,'(3i10)')(isec0(j),isec1(j),isec2(j),j=1,2)
         endif
         kerr1=ierr
         go to 800
      endif
! 
      itype=isec1(6)
      isubt=isec1(7)
      isubtot(isubt)=isubtot(isubt)+1
      isubobs(isubt)=isubobs(isubt)+isup(6)
      if (ldebug) then
         write(*,'(a,i5,a,i5)')' type -',itype,' subtype -',isubt
      endif
      
      
      if (lsplit6h) then
      
         lhas_key = (IAND(isec1(5),128) == 128 .and. isup(2) > 0)
         if (ldebug) then
            if (lhas_key) write(*,*)'==> has key'
         endif

         if (lhas_key) then

           call buukey(isec1,isec2,ikey,isup,ierr)
           if (ierr.ne.0) then
             write(*,'(a,i10)')' BUUKEY error; return code =',ierr
             if (ldebug) then
                write(*,'(3i10)')(isec0(j),isec1(j),ikey(j),j=1,2)
             endif
             kerr1=ierr
             go to 800
           endif

           iiye  = ikey( 4)
           iimo  = ikey( 5)
           iida  = ikey( 6)
           iiho  = ikey( 7)
           iimi  = ikey( 8)

           iihomi = 100*iiho + iimi

           iadd  = 0
           if (iihomi.ge.2101) iadd = 3

           call dates(iiye,iimo,iida,iiho,iadd,iiye1,iimo1,iida1,iiho1)

!           print *, iiye,iimo,iida,iiho,' > ',iiye1,iimo1,iida1,iiho1
!!           write(*,'(i4,3i2.2,a,i4,3i2.2)') &
!!                     iiye,iimo,iida,iiho,' > ',iiye1,iimo1,iida1,iiho1

           if (iihomi.ge.2101.or. iihomi.le. 300) ihour =  0
           if (iihomi.ge. 301.and.iihomi.le. 900) ihour =  6
           if (iihomi.ge. 901.and.iihomi.le.1500) ihour = 12
           if (iihomi.ge.1501.and.iihomi.le.2100) ihour = 18

           irecdate = 1000000*iiye1 + 10000*iimo1 + 100*iida1 + ihour

         else

           iiye  = isec1( 9)
           iimo  = isec1(10)
           iida  = isec1(11)
           iiho  = isec1(12)
           iimi  = isec1(13)
         
           iihomi = 100*iiho + iimi
         
           iadd  = 0
           if (iihomi.ge.2101) iadd = 3
      
           call dates(iiye,iimo,iida,iiho,iadd,iiye1,iimo1,iida1,iiho1)
         
!         print *,iiye,iimo,iida,iiho,3,iiye1,iimo1,iida1,iiho1
      
           if (iihomi.ge.2101.or. iihomi.le. 300) ihour =  0
           if (iihomi.ge. 301.and.iihomi.le. 900) ihour =  6
           if (iihomi.ge. 901.and.iihomi.le.1500) ihour = 12
           if (iihomi.ge.1501.and.iihomi.le.2100) ihour = 18
      
           irecdate = 1000000*iiye1 + 10000*iimo1 + 100*iida1 + ihour
           irecdate = irecdate + 1900000000

         endif
 
         if (curopen == maxopen) then
           if (ldebug) then
              write(*,'(1x,a,i4,/,2(10i6,/),5i12,/,5i12)') &
                         '>curopen,opened,ifiletot,ifiledate=',&
                           curopen,opened(1:curopen),ifiletot(opened(1:curopen)),&
                           ifiledate(opened(1:curopen))
           endif
           j = opened(1)
           call pbclose(ifiletot(j),iret)
           ifiletot(j) = -1
           curopen = curopen - 1
           opened(1:curopen) = opened(2:curopen+1)
           opened(curopen+1) = 0
           if (ldebug) then
              write(*,'(1x,a,i4,/,2(9i6,/),5i12,/,4i12)') &
                         '<curopen,opened,ifiletot,ifiledate=',&
                           curopen,opened(1:curopen),ifiletot(opened(1:curopen)),&
                           ifiledate(opened(1:curopen))
           endif
         endif

         ipo = -1
         do i=1,j6h
            if (ifiledate(i).eq.0) then
                ifiledate(i) = irecdate
                write(cdate,'(i10)') irecdate
                write(*,'(3x,a,i12,4x,a)') ' open file ',irecdate,cdate
                call pbopen(ifiletot(i),'bufr'//cdate,'a',iret)
                curopen = curopen + 1
                opened(curopen) = i
                ipo = i
                goto 370
            elseif (ifiledate(i).eq.irecdate) then
                if (ldebug) then
                   write(*,'(3x,a,i12)') ' reopen file  ',irecdate
                   if (ifiletot(i) == -1) then
                     write(*,'(3x,a,i6,a,)') 'ifiletot(',i,') = -1'
                   endif
                endif
                if (ifiletot(i) == -1) then ! File had already been closed !!
                  write(cdate,'(i10)') irecdate
                  write(*,'(3x,a,i12,4x,a)') ' open file ',irecdate,cdate
                  call pbopen(ifiletot(i),'bufr'//cdate,'a',iret)
                  curopen = curopen + 1
                  opened(curopen) = i
                endif
                ipo = i
                goto 370
            endif
         enddo
 370     continue
         if (ldebug) then
            write(*,*)'ipo,irecdate,cdate,curopen=',ipo,irecdate,cdate,curopen
            if (ipo >= 1 .and. ipo <= j6h) then
               write(*,*)'ifiledate(ipo),ifiletot(ipo)=',&
                          ifiledate(ipo),ifiletot(ipo)
            endif
         endif
         if (ipo == -1) then
           write(*,*)'Too many dates. Increase j6h from ',j6h
           call exit(1) 
         endif
      endif
!
!
!     --------------------------------------------------------------
!
!*        4. Print, if required.
!            -------------------
!
  400 continue
!
      if (lprint) then
         imax=2
         ivals=4000
!
         if (ldebug) then
            write(*,'(a,i10)')' PRTBUFR next; itype =',itype,                  &
     &                        '               isubt =',isubt,                  &
     &                        '               ivals =',ivals
         endif
!
#ifdef PRTBUF2
!-- Don't have prtbuf2 !!
         call prtbuf2(ierr,ibuf,ilen,values,lprint,imax,4*ivals)
         if (ldebug.or.ierr.ne.0) then
            write(*,'(a,2i10)')' type/subtype ',itype,isubt
            write(*,'(a,i10)') ' ivals =      ',ivals
            jj=min(3*ivals,400)
            write(*,'(a/(10f7.2))')' values',(values(j),j=1,jj)
            if (ierr.ne.0) then
              write(*,'(a,i10)')                                               &
     &        ' PRTBUFR error; return code =',ierr
              call abort
            endif
         endif
#endif
      endif
!
!     --------------------------------------------------------------
!
!*       5. Check ship names.
!           ----------------
!
  500 continue
!
!*       5.1 Is it a ship?
  510 continue
      if (lshipfile) then
         lship=isubt.eq. 9.or.isubt.eq.11.or.isubt.eq.13.or.                   &
     &         isubt.eq.14.or.isubt.eq.19.or.isubt.eq.22.or.                   &
     &         isubt.eq.23
!
!*       5.2 Test the name
!
  520    continue
         if (lship) then
            call buukey(isec1,isec2,ikey,isup,ierr)
!
            if (ldebug) then
               write(*,'(a)')' key values (decoded):-'
               write(*,'(5i10)')(ikey(jj),jj=1,46)
            endif
!
            jj=0
!
            do 522 j=16,24
            jj=jj+1
            yship(jj:jj)=char(ikey(j))
  522       continue
!
            lbadship=yship(1:4).eq.'    '.or.yship(1:4).eq.'SHIP'
!
!*       5.3 Write bad ships to special file
!
  530       continue
            if (lbadship) then
               call pbwrite(iship,ibuf,ioutlen,ilenret)
               if (ioutlen.ne.ilenret) then
                  write(*,'(a,i6,a,i6)')                                       &
     &                  ' pbwrite error - input length',                       &
     &                  ioutlen,' length written',ilenret
                  call abort
               endif
               ibadship=ibadship+1
               go to 300
            endif
         endif
!
      endif
!
!     --------------------------------------------------------------
!
!*       6. Check WMO block numbers.
!           ----- --- ----- -------
!
  600 continue
!
!*       6.1 Test the name
  610 continue
      if (lsplitwmo) then
         call buukey(isec1,isec2,ikey,isup,ierr)
!
         istatno=ikey(15)
         if (istatno.gt.0) then
            iwmo=istatno/1000
            write(ywmo,'(i2.2)')iwmo
         else
            ywmo(1:1)=char(ikey(16))
            ywmo(2:2)=char(ikey(17))
            if (ikey(16).lt.48.or.ikey(16).gt.57) ywmo='NN'
            if (ikey(17).lt.48.or.ikey(17).gt.57) ywmo='NN'
         endif
      endif

!     --------------------------------------------------------------
!
!*       7. Write.
!           ------
!
  700 continue
!
!*       7.1 Write for full split.
  710 continue
      if (lsplitall) then
         write(ysubfile,'(a2,i3.3)')'st',isubt
      elseif (lsplitwmo) then
         write(ysubfile,'(a3,a2)')'wmo',ywmo
      endif
      if (lsplitall.or.lsplitwmo) then
         if (ysubfile.ne.youtfile(1)) then
            youtfile(1)=ysubfile
            if (lspopen) then
               call pbclose(iout(1),iret)
            endif
            call pbopen(iout(1),youtfile(1),'a',iret)
            if (iret.ne.0) then
               write(*,'(a,i10)')        &
     &          ' open error (output); iret =',iret
               call abort
            endif
            lspopen=.true.
         endif
!
         if (ldebug) then
            write(*,'(a,i8,a,i8)')' inlen',inlen,                              &
     &          ' ioutlen',ioutlen
         endif
         call pbwrite(iout(1),ibuf,ioutlen,ilenret)
         if (ioutlen.ne.ilenret) then
            write(*,'(a,i6,a,i6)')' pbwrite error - input length',             &
     &            ioutlen,' length written',ilenret
            call abort
         endif
!         print *,' fffffffffffffffffffffffffff '
      elseif (lsplit6h) then
!      call pbbufr(in,ibuf,ilen,ilenret,iret)
         call pbwrite(ifiletot(ipo),ibuf,ioutlen,ilenret)
         
!         print *,' LLLLLLLLLLLLLLLLLLLLLLLLLLL '
      else
!         print *,' ssssssssssssssssssssssssssss '
      
!
!*       7.2 Write for partial split.
!
  720    continue
         j=isublook(isubt)
         call pbwrite(iout(j),ibuf,ioutlen,ilenret)
         if (ioutlen.ne.ilenret) then
            write(*,'(a,i6,a,i6)')' pbwrite error - input length',             &
     &            ioutlen,' length written',ilenret
            call abort
         endif
         ifiletot(j)=ifiletot(j)+1
      endif
!
!     --------------------------------------------------------------
!
!*        8. Get next BUFR.
!            --------------
!
  800 continue
!
      go to 300
!
!     --------------------------------------------------------------
!
!*        9. Epilogue.
!            ---------
!
  900 continue
!
      write(*,'(a,i10)')' total number read =',inum
!
      call pbclose(in,iret)
      if (lsplitall.or.lsplitwmo) then
         ifiles=1
      endif
      if (lsplit6h) then
         do i = ilast,j6h
            if (ifiletot(i).gt.0) call pbclose(ifiletot(i),iret)
         enddo
         stop 'split6h OK'
      endif
!
      do 912 j=1,ifiles
      call pbclose(iout(j),iret)
  912 continue
!
      write(*,'(/a/)')' number of BUFR per sub-type:-'
!
      do 922 j=1,255
      if (isubtot(j).gt.0) then
         write(*,'(a,i3,a,i8,a,i8)')                                           &
     &    ' subtype ',j,' no. of BUFR ',isubtot(j),                            &
     &    ' no. of obs ',isubobs(j)
      endif
  922 continue
!
      if (.not.(lsplitall.or.lsplitwmo)) then
         write(*,'(/a/)')' number of BUFR output to each file:-'
!
         do 924 j=1,10
         if (ifiletot(j).gt.0) then
            write(*,'(1x,a,a,i9)')youtfile(j),' total ',ifiletot(j)
         endif
  924    continue
      endif
!
      if (lshipfile) then
         call pbclose(iship,iret)
         write(*,'(/a,43x,i9)')' number of unnamed ships ',ibadship
      endif
!
      end
      SUBROUTINE DATES(Year,Month,Day,Time,Tdiff,Year1,Month1,Day1,            &
     &                       Time1)
!
!**********************************************************************
!
!  Name        :  Dates
!
!  Purpose     :  Computes a new date(Year,Month,Day and Hour)
!                 from a given date and time-difference in
!                 hours ( Positive or negative>

!  Description :
!
!  Restrictions:
!
!
!  Environment : Type          Name         Comment
!
!                Parameter     Year         In Integer
!                Parameter     Month        In Integer
!                Parameter     Day          In Integer
!                Parameter     Time         In Integer
!                Parameter     Tdiff        In Integer
!                Parameter     Year1        Out Integer
!                Parameter     Month1       Out Integer
!                Parameter     Day1         Out Integer
!                Parameter     Time1        Out Integer
!                Intr. Func.   MOD          Fortran
!                Intr. Func.   IABS         Fortran
!
!  History     : Created   :  Bo Lindgren
!
!                Docum.    :  Karin Kirkland    811102
!                             Bo Strandberg     910830
!
!                Rev.      :
!
!**********************************************************************
!
      IMPLICIT NONE

      INTEGER Year,Month,Day,Time,Tdiff,Year1,Month1,Day1,Time1
      INTEGER Ileap,Idelt,Itil,Iad,Ix,Idmax
      DIMENSION Idmax(12)
      DATA Idmax/31,28,31,30,31,30,31,31,30,31,30,31/

      IF(MOD(Year,4).EQ.0.AND..NOT.MOD(Year,100).EQ.0.OR.MOD(Year,400)         &
     &.EQ.0) GOTO 100
      GOTO 600

  100 IF(Month .NE. 2) GOTO 610
      IF(Day .EQ. 29) GOTO 120
  110 IF(Tdiff) 600,120,120
  120 Ileap = 1
      GOTO 299

  610 IF(Month .NE. 3) GOTO 600
  300 IF(Tdiff) 120,600,600
  600 Ileap= 0
  299 Idelt = Tdiff + Time
      IF(Idelt) 620,130,310
  620 IF(MOD(IABS(Idelt),24) .EQ. 0) GOTO 310
      Itil = 1
      GOTO 111

  310 Itil = 0
  111 Iad = Idelt/24-Itil
      GOTO 320

  130 Time1 = 0
      Day1 = Day
  132 Month1 = Month
      GOTO 155

  320 Time1 = MOD(Idelt,24)
      IF(Time1) 321,322,322
  321 Time1 = Time1+24
  322 Day1 = Day+Iad
  330 Ix= Idmax(Month)+Ileap-Day1
      IF(Ix) 630,140,140
  630 IF(Month-12) 635,640,635
  635 Month1 = Month+1
      Year1 = Year
      GOTO 650

  640 Month1 = 1
      Year1 = Year+1
  650 Day1 = -Ix
      GOTO 160

  140 IF(Day1-1) 141,132,132
  141 IF(Month-1) 145,150,145
  145 Day1 = Day1+Idmax(Month-1)+Ileap
      Month1 = Month-1
  155 Year1 = Year
      GOTO 160

  150 Month1 = 12
      Year1 = Year-1
      Day1 = IDMAX(12)+Day1
  160 RETURN
!
      END

