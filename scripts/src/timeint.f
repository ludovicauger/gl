      program timeint
c
c     Input:  -mon_in  - input experiment  monthly climate fields
c     Output: _mon_out - output experiment geographical fields

      parameter (JGRIB=1000000, JMON=12, JHEAD=1024)
      
      parameter (jpbyte=4)

      integer isec0(2),isec1(JHEAD),isec2(JHEAD),isec3(2),isec4(JHEAD)

      integer igrib(JGRIB)
      integer iyyyymdh,iyyyy,imm,idd,ihh,iyy,icent,ihdiff2,ihdiff

      real zsec2(JHEAD),zsec3(2),zdummy(1)
      real,allocatable :: clim(:,:),expt(:),zsec4(:)

      logical lfirst
      
      INTEGER GETOPT
      
      CHARACTER*80 CLARG
      CHARACTER CLOPT
      CHARACTER*128 YINPFI, YOUTFI
      character*10  ydate

      data lfirst/.TRUE./

c          1.        Reads data
c                    ----------

      iarg=0
      get_loop:do
        ioptval=GETOPT('d:c:i:o:?',clarg)
        clopt=char(ioptval)
        if (ioptval.eq.-1) then
          if (iarg.eq.0) then
            print *,'NO OPTION SUPPLIED ...'
            print *,'USAGE: timeint -d basetime (YYYYMMDDHH) ',
     S              '-c grib_code -i input_mon -o output'
            print *,'more help with "timeint -\?"'
            stop
          else
            exit get_loop
          endif
        endif
        if (clopt.eq.'d') then
          iarg=iarg+1
          READ(UNIT=CLARG,FMT='(i10)') iyyyymdh
        endif
        if (clopt.eq.'c') then
          iarg=iarg+1
          READ(UNIT=CLARG,FMT='(i3)') ICODEMO
        endif
        if (clopt.eq.'i') then
          iarg=iarg+1
          READ(UNIT=CLARG,FMT='(a128)') YINPFI
        endif
        if (clopt.eq.'o') then
          iarg=iarg+1
          READ(UNIT=CLARG,FMT='(a128)') YOUTFI
        endif
        IF(CLOPT.EQ.'?') THEN
          print *,
     S     'timeint interpolates a monthly climate to a given date '
          print *,
     S     'basetime   == current date/time (YYYYMMDDHH)'
          print *,
     S     'grib_code  == GRIB code number'
          print *,
     S     'input_mon  == monthly climate input file'
          print *,
     S     'output     == time interpolated output file '
          print *,'USAGE: timeint -d basetime -c grib_code ',
     S              '-i input_mon -o output'
          stop
        endif
      enddo get_loop

c          2.        Read monthly climate file
c                    -------------------------

c            2.1     Open monthly climate file

      ierr=0

      call pbopen(imonin,YINPFI,'r',iret)
      if (iret .ne. 0) then
         write(ierr,'(''Error opening file _mon_in, iret = '',i10)')
     1              iret
         call abort
         stop
      endif
 
c            2.2     Read first record

      ilenb=JGRIB * jpbyte
      call pbgrib(imonin,igrib,ilenb,ilenoutb,iret)
      if (iret .ne. 0) then
         write(ierr,
     1     '(''Error reading monthly climate file, iret = '',i10)')
     1              iret
         call abort
         stop
      endif

c            2.3     Unpack header records to determine data lengths


      call gribex(isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,
     1            zdummy,1,igrib,JGRIB,iword,'J',iret)
      if (iret .ne. 0) then
         write(ierr,
     1      '(''Error decoding first monthly climate file record'')')
         write(ierr,'(''iret = '',i10)') iret
         call abort
         stop
      endif

c            2.4     Allocate arrays dynamically

      len=isec4(1)
      allocate(clim(len,JMON))
      allocate(zsec4(len))
      allocate(expt(len))

      ifoundfi=0
 
c            2.5     Loop over climate file, reading GRIB records

      scan:do
        if ( .not.lfirst ) then
          call pbgrib(imonin,igrib,ilenb,ilenoutb,iret)
          if (iret .ne. 0) then
            if (iret .eq. -1) then
              if (ifoundfi .eq. JMON) exit scan
              write(ierr,
     1            '(''EOF detected on monthly climate file'')')
              write(ierr,'(''Number of fields located = '',i10)')
     1                   ifoundfi
              write(ierr,'(''Number of fields required = '',i10)')
     1                   JMON
              call abort
              stop
            else
              write(ierr,'(''Error reading monthly climate file'')')
              write(ierr,'(''iret = '',i10)') iret
              call abort
              stop
            endif
          endif
        endif
        lfirst=.false.

c            2.6     Decode GRIB

        call gribex(isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,
     1            zsec4,len,igrib,JGRIB,iword,'D',iret)
        if (iret .ne. 0) then
          write(ierr,
     1      '(''Error decoding monthly climate GRIB record'')')
          write(ierr,'(''iret = '',i10)') iret
          call abort
          stop
        endif
 
c            2.7     Store monthly climate data values in array clim

        icode=isec1(6)

        if (icodemo.eq.icode) then
          imo=isec1(11)
          clim(:,imo)=zsec4(:)
          ifoundfi=ifoundfi+1
        endif
      enddo scan
 
c=======================================================================

c          3.        Interpolate in time to date iyyyymdh
c                    ------------------------------------

      write(ydate,'(i10)') iyyyymdh
      read(ydate,'(i4,3i2)') iyyyy,imm,idd,ihh

      if (idd.ge.15) then
        imt1=imm
        imt2=1+mod(imm,12)
        iyt1=iyyyy
        if(imt2.eq.1) then
          iyt2=iyt1+1
        else
          iyt2=iyt1
        endif
      else
        imt1=1+mod(imm+10,12)
        imt2=imm
        if(imt1.eq.12) then
          iyt1=iyyyy-1
        else
          iyt1=iyyyy
        endif
        iyt2=iyyyy
      endif

      call hourdiff(iyt2,imt2,15,0,iyyyy,imm,idd,ihh,ihdiff2,iret)
      call hourdiff(iyt2,imt2,15,0,iyt1,imt1,15,0,ihdiff,iret)

      zwei1=float(ihdiff2)/float(ihdiff)
      zwei2=1.-zwei1

      expt(:)=zwei1*clim(:,imt1)+zwei2*clim(:,imt2)

      write(*,*) ' Code ',icodemo,' Date/time= ',iyyyymdh
      write(*,"(' Interpolated between month ',i2,' with weight ',f5.3,
     *          ' and month ',i2,' with weight ',f5.3)") 
     *         imt1,zwei1,imt2,zwei2

c=======================================================================

c          4.        Recode and write
c                    ----------------


c            4.1     Open output file

      call pbopen(imonout,YOUTFI,'w',iret)
      if (iret .ne. 0) then
         write(ierr,'(''Error opening file _mon_out, iret = '',i10)')
     1              iret
         call abort
         stop
      endif
      icount=0

c            4.2     Recode GRIB

      isec1(6)=icodemo
      iyy=mod(iyyyy,100)
      icent=iyyyy/100
      if ( iyy .eq. 0 ) then
        iyy=100
      else
        icent=icent+1
      endif
      isec1(10)=iyy
      isec1(11)=imm
      isec1(12)=idd
      isec1(13)=ihh
      isec1(21)=icent

      call gribex(isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,
     1                  expt,len,igrib,JGRIB,iword,'C',iret)

c            4.3     Write modified GRIB record to file _mon_out

      call pbwrite(imonout,igrib,iword*jpbyte,iret)
      if (iret .eq. -1) then
         write(ierr,'(''Error writing GRIB record'')')
         write(ierr,'(''iret = '',i10)') iret
         write(ierr,'(''icode = '',i10)') icode
         call abort
         stop
      endif


c=======================================================================

c          5.        Termination
c                    -----------

c            5.1     Close files

      call pbclose(imonout,iret)
      if (iret .ne. 0) then
         write(ierr,'(''Error closing file _mon_out, iret = '',i10)')
     1              iret
         call abort
         stop
      endif

      call pbclose(imonin,iret)
      if (iret .ne. 0) then
         write(ierr,'(''Error closing file _mon_in, iret = '',i10)')
     1              iret
         call abort
         stop
      endif

      stop
      end
