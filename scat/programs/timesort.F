      PROGRAM TIMESORT
C
C**   PROGRAM TIMESORT:
C
C     PURPOSE.
C     --------
C          Read in Bufr messages and sort in observation time.
C
C     INTERFACE.
C     ----------
C
C          timesort -i infile -o outfile
C
C     METHOD.
C     -------
C
C          none
C
C
C     EXTERNALS.
C     ----------
C
C         CALL BUSEL
C         CALL BUFREX
C         CALL BUFREN
C         CALL BUPRS0
C         CALL BUPRS1
C         CALL BUPRS2
C         CALL BUPRS3
C         CALL BUPRT
C         CALL BUUKEY
C	  I_SYSTEM,YMD2C (ECLIB FUNCTIONS)
C
C     REFERENCE.
C     ----------
C
C          none.
C
C     AUTHORS.
C     --------
C
C          Ad Stoffelen     *ECMWF*       27/08/91.
C	       Didier Le Meur   *ECMWF*	      29/08/96.
C
C
C     MODIFICATIONS.
C     --------------
C
C     Jan Haseler    29/04/98  New date routines
C     Hans Hersbach  22/01/04  Redesign algorithm,
C                              remove system calls
C     Hans Hersbach  02/04/07  Allow for lat/lon out of range
C                              Such observation are removed elsewhere
C     F. Guillaume   12/11/09  check for memeory allocation
C
C
      PARAMETER(JPXMSG=400)
C
      PARAMETER(JSUP = 9, JSEC0 = 3, JSEC1 = 40, JSEC2=4096 , JSEC3 = 4,
     1          JSEC4= 2, KVALS= 20000, JCVAL = 50, JBUFL = 8192,
     3          JBPW = 32, JKEY=46, JBYTE = 80000, NROW=19,
     3          RESOL=25000., XFRAC=0.6, DMIN=XFRAC*RESOL)
C
      PARAMETER (KELEM= JCVAL)
C
C
      DIMENSION kbuf2(JBUFL,JPXMSG),nbufl(JPXMSG),nbufi(JPXMSG)
      DIMENSION nsortdat(JPXMSG),nsorttim(JPXMSG)
      DIMENSION xlat(NROW,JPXMSG),xlon(NROW,JPXMSG), NOK(NROW,JPXMSG)
C
      CHARACTER*64 cnames(KELEM)
      CHARACTER*24 cunits(KELEM)
      CHARACTER*80 cvals(JCVAL)
      CHARACTER*256 cinfile,coutfile,carg(10)
C
      DIMENSION kbuff(JBUFL)
      DIMENSION ksup (JSUP )
      DIMENSION ksec0(JSEC0)
      DIMENSION ksec1(JSEC1)
      DIMENSION ksec2(JSEC2)
      DIMENSION ksec3(JSEC3)
      DIMENSION ksec4(JSEC4)
      REAL*8    values(KVALS)
      DIMENSION ktdlst(KELEM)
      DIMENSION ktdexp(KELEM)

      character*14 zdate
      character*6  cblock
c
c
      parameter(pi=3.1415926535,deg2rad=pi/180.,deg2km=1000./9.)
C
C*    1. INITIALIZATIONS
C
 1000 CONTINUE
C
      NBYTPW=JBPW/8
C
C     GET INPUT AND OUTPUT FILE NAMES
C
      narg=COMMAND_ARGUMENT_COUNT()
      IF (narg.lt.4) THEN
         print*,'Usage -- timesort -i infile -o outfile'
	     stop
      ENDIF
C
      DO j=1,narg
	     call getarg(j,carg(j))
      ENDDO
C
      cinfile=' '
      coutfile=' '      
C
      do j=1,narg,2
        if(carg(j).eq.'-i') then
          cinfile=carg(j+1)
          elseif(carg(j).eq.'-o') then
          coutfile=carg(j+1)
        else
          print*,'Usage -- timesort  -i infile -o outfile'
          stop
        endif
      enddo
c
      ii=index(cinfile,' ')
      jj=index(coutfile,' ')
      if(ii.eq.1.or.jj.eq.1) then
          print*,'Usage -- bufr_0tn  -i infile -o outfile'
          stop
      end if
      ii=ii-1
      jj=jj-1
C
C*    2. OPEN FILE CONTAINING BUFR DATA
C*	 AND READ GTS-TYPE BUFR MESSAGE
C
      IRET=0
      CALL PBOPEN(IUNIT,cinfile(1:ii),'r',IRET)
      IF(IRET.EQ.-1) STOP 'open failed on input file'
      IF(IRET.EQ.-2) STOP 'Invalid file name'
      IF(IRET.EQ.-3) STOP 'Invalid open mode specified'
C
      CALL PBOPEN(IUNIT1,coutfile(1:jj),'w',IRET)
      IF(IRET.EQ.-1) STOP 'open failed on output file'
      IF(IRET.EQ.-2) STOP 'Invalid file name'
      IF(IRET.EQ.-3) STOP 'Invalid open mode specified'
C
C     2.0 READ AND WRITE GTS-HEADER
C
      KBUFL=0
      IRET=0
      CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET) 
      IF(IRET.EQ.-1) STOP 'No input data'
      IF(IRET.EQ.-2) STOP 'File handling problem' 
      IF(IRET.EQ.-3) STOP 'Array too small for product'
      write(*,*)" Length of GTS header: ",KBUFL
      KBUFL=KBUFL/NBYTPW+1
      ILEN=KBUFL*NBYTPW
      IERR=0

      CALL PBWRITE(IUNIT1,KBUFF,ILEN,IERR)
      IF(IERR.EQ.-1) STOP 'Error during write into output file'
C
C     2.1 READ BUFR-MESSAGE
C
      iblok=0
 2100 CONTINUE
C
C     2.3 BUFR-MESSAGE BLOCKED
C
 2300 CONTINUE
      KBUFL=0
      IRET=0
      CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET) 
      IF(IRET.EQ.-1) GOTO 2700
      IF(IRET.EQ.-2) STOP 'File handling problem' 
      IF(IRET.EQ.-3) THEN
        write(*,*)" ERROR: Message too long!!",kbufl,JBUFL
        STOP
      ENDIF
C
      iblok=iblok + 1
      IF (iblok.GE.JPXMSG) THEN
        write(*,*)" ERROR: Too many records!!",iblok,JPXMSG
        STOP
      ENDIF
C
C     2.4 STORE MESSAGE
C
      do j=1,kbufl
        kbuf2(j,iblok)=kbuff(j)
      enddo
      nbufl(iblok)=kbufl/NBYTPW+1
C
C*   2.5 BRANCH BACK TO 2100 / READ IN NEXT BUFR-MESSAGE
C
 2500 CONTINUE
      GOTO 2100
C
C*   2.7 LAST BUFR-MESSAGE EXPANDED
C
 2700 CONTINUE
      if(iblok.eq.0)goto 5000
C
C*   3.0 SORT IN TIME
C
      do 3030 j=1,iblok
        ierr = 0
        call bus012(nbufl(j),kbuf2(1,j),ksup,ksec0,ksec1,ksec2,ierr)
        IF (ierr .NE. 0) write(*,*)" BUS012!!"
        ierr = 0
        iElem = min( KELEM, kvals/ksup(6) )
        CALL bufrex(nbufl(j),kbuf2(1,j),ksup,ksec0
     +             ,ksec1,ksec2,ksec3,ksec4
     +             , iElem ,cnames,cunits, kvals ,values,cvals,ierr)
        IF (ierr .NE. 0) stop " BUFREX!!"
C
C     3.01  CALL PRINTING-ROUTINES (IF REQUIRED)
C
C
C    3.02 EXTRACT REQUIRED DATA FROM EXPANDED BUFR-SECTION 4
C
        iyear=nint(values(4))
        imonth=nint(values(5))
        iday=nint(values(6))
        idat=iyear*10000 + imonth*100 + iday

        ihour=nint(values(7))
        imin=nint(values(8))
        isec=nint(values(9))
        if (isec.eq.60) then
          isec=0
          call minincr(iyear,imonth,iday,ihour,imin,1,
     1                 iyearn,imonthn,idayn,ihourn,iminn,iret)
          idat=iyearn*10000 + imonthn*100 + idayn
          itim=ihourn*10000 + iminn*100
        else
          itim=ihour*10000 + imin*100 + isec
        endif

        nsortdat(j) = iDAT
    	nsorttim(j) = iTIM
        nbufi(j) = j


        IF(KSEC3(3).NE.NROW*NROW) THEN
          WRITE(*,*)'Incorrect BUFR size:'
          WRITE(*,*)'KSEC(3) = ',KSEC3(3), 'SHOULD BE',NROW*NROW
          STOP
        ENDIF

        DO IROW=1,NROW
           IOFF=(IROW-1)*NROW*IELEM
           IMID=(NROW/2)*IELEM
           XLAT(IROW,J)=VALUES(IOFF+IMID+10)
           XLON(IROW,J)=VALUES(IOFF+IMID+11)
           NOK (IROW,J)=0
           DO JCROSS=1,NROW
!             Decode ESA flag
              IOK=1

              IPC=NINT(VALUES(IOFF+(JCROSS-1)*IELEM+29))
              IF(MOD(IPC     ,2).NE.0)IOK=0;  !NO FOREBEAM CALCULATION
              IF(MOD(IPC/2   ,2).NE.0)IOK=0;  !NO MIDBEEAM "        "
              IF(MOD(IPC/4   ,2).NE.0)IOK=0;  !NO AFTBEAM  "        "
              IF(MOD(IPC/8   ,2).NE.0)IOK=0;  !FOREBEAM ARCING DETECTED
              IF(MOD(IPC/16  ,2).NE.0)IOK=0;  !MIDBEAM     "        "
              IF(MOD(IPC/32  ,2).NE.0)IOK=0;  !AFT         "        "
              IF(MOD(IPC/64  ,2).NE.0)IOK=0;  !KP ABOVE A THRESOLD
              IF(MOD(IPC/128 ,2).NE.0)IOK=0;  !LAND
              IF(MOD(IPC/1024,2).NE.0)IOK=0;  !FRAME CHECKSUM ERROR DETECTED
              IF(MOD(IPC/2048,2).NE.0)IOK=0;  !MISSING VALUE

              IF(IOK.EQ.1)NOK(IROW,J)=NOK(IROW,J)+1
           ENDDO
        ENDDO
                                
c
 3030 continue
      call sort(nsortdat,nsorttim,nbufi,iblok)
      iSmPos = 0
      do j=1,iblok
       if( j.eq.nbufi(j) ) iSmPos = iSmPos + 1
      enddo      
      write(*,*)"\nSORTING: ", iSmPos," OF ",iblok,
     +          " BLOCKS IN SAME POSITION."
      write(*,*)"Search for overlaying blocks"


C*   4.0 Search for overlapping blocks
C
      iover=0
      do j2=2,iblok
        do j1=j2-1,1,-1
           js1=nbufi(j1)
           js2=nbufi(j2)

c          determine time difference in seconds between two blocks
           write(zdate,'(i8,i6)') nsortdat(js1),nsorttim(js1)
           read(zdate,'(i4,2i2,3i2)')
     +                 iyear1,imonth1,iday1,ihour1,imin1,isec1

           write(zdate,'(i8,i6)') nsortdat(js2),nsorttim(js2)
           read(zdate,'(i4,2i2,3i2)')
     +                 iyearn,imonthn,idayn,ihourn,iminn,isecn

           call secdiff(iyearn,imonthn,idayn,ihourn,iminn,isecn,
     1               iyear1,imonth1,iday1,ihour1,imin1,isec1,
     2               iinc,iret)

           if (iinc.gt.68) CYCLE ! no overlap, jump to next one

           write(*,*)"OVERLAY; TIME DELAY TOO SHORT: ",iinc," SECONDS"
           if(j2-j1.gt.1) write(*,'(A,I2,A)')
     +        "   NOTE: at least ",j2-j1+1," blocks overlap!!"

           i1min=nrow ; i1max=1
           i2min=nrow ; i2max=1
           do i1=1,nrow
            if(abs(xlat(i1,js1)).gt. 90.) cycle
            if(abs(xlon(i1,js1)).gt.180.) cycle
            do i2=1,nrow
              if(abs(xlat(i2,js2)).gt. 90.) cycle
              if(abs(xlon(i2,js2)).gt.180.) cycle
              dist=xglob_dist(xlat(i1,js1),xlat(i2,js2),
     +                        xlon(i1,js1),xlon(i2,js2))
              if(dist.lt.dmin) then
                i1min=min(i1,i1min) ; i1max=max(i1,i1max)
                i2min=min(i2,i2min) ; i2max=max(i2,i2max)
c               write(*,*)i1,i2,dist,nok(i1,js1),nok(i2,js2)
              endif
            enddo
           enddo
           nok1=sum(nok(i1min:i1max,js1))
           nok2=sum(nok(i2min:i2max,js2))

           write(*,'(2I9,3(A,I3),A)')nsortdat(js1),nsorttim(js1),
     +     '  rows:',i1min,' -',i1max,'; ',nok1,' obs pass ESA flag'
           write(*,'(2I9,3(A,I3),A)')nsortdat(js2),nsorttim(js2),
     +     '  rows:',i2min,' -',i2max,'; ',nok2,' obs pass ESA flag'

c          determine the block that you mistrust
c          in case both perform equally, mistrust oldest
           cblock='first '
           if(nok2.lt.nok1) then
             cblock='second'
             js1  =js2
             i1min=i2min ; i1max=i2max 
           endif

c          first double check whether there was any overlap
           if(i1min.gt.i1max) cycle


c          De-code block that is to be modified
           ierr = 0
           call bus012(nbufl(js1),kbuf2(1,js1),
     &           ksup,ksec0,ksec1,ksec2,ierr)
           IF (ierr .NE. 0) write(*,*)" BUS012!!"
           ierr = 0
           iElem = min( KELEM, kvals/ksup(6) )
           CALL bufrex(nbufl(js1),kbuf2(1,js1),ksup,ksec0
     +                ,ksec1,ksec2,ksec3,ksec4
     +                ,iElem ,cnames,cunits, kvals ,values,cvals,ierr)
           IF (ierr .NE. 0) stop " BUFREX!!"
           ierr = 0
           CALL busel(ktdlen,ktdlst,ktdexl,ktdexp,ierr)
           IF (ierr .NE. 0) stop " BUSEL!!"

           do irow=i1min,i1max
             do inode=1,nrow
                jsubs=inode+(irow-1)*nrow
                iadd=(jsubs-1)*iElem
                ipc=nint(values(29+iadd))
                if (mod(ipc/2048,2).eq.0) ipc=ipc+2048
                values(29+iadd)=real(ipc)
             enddo
           enddo

c          Re-encode block with the updated flags
           ierr=0
           CALL bufren(ksec0,ksec1,ksec2,ksec3,ksec4,
     &               ktdlen,ktdlst,ktdexl,ktdexp,iElem,kvals,
     &               values,cvals,nbufl(js1),kbuf2(1,js1),ierr)
                IF (ierr .NE. 0) stop " BUFREN!!"

           write(*,'(2(A,I2),3A)')
     &             ' ----->    Set rows ',i1min,' to ',i1max,
     &             ' to missing for ',cblock,' block'

           iover=iover+1
        enddo
      enddo
      write(*,*)"\nSORTING: ", iover," overlaps treated."

C
C*   4.2 WRITE OUT SUBSETS
C
 4200 CONTINUE

      do 4210 j=1,iblok

        ibufl=nbufl(nbufi(j))
        do 4220 jw=1,ibufl
          kbuff(jw)=kbuf2(jw,nbufi(j))
 4220   continue
        IERR=0
        ILEN=IBUFL*NBYTPW
        CALL PBWRITE(IUNIT1,KBUFF,ILEN,IERR)
        IF(IERR.EQ.-1) STOP 'Error during write into output file'

 4210 CONTINUE


C
C*   5.0 END OF PROGRAM
C
 5000 CONTINUE
      CALL PBCLOSE(IUNIT,IRET)
      CALL PBCLOSE(IUNIT1,IRET)
      stop " End of TIMESORT."
      end
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
      subroutine sort(itab1,itab2,index,n)
c
c Subroutine sorting the elements
c of two coupled integer arrays of size n
c in increasing order,
c the values of the second array varying
c for fixed values of the first array
c (in practice the first array represents a date yymmdd
c  and the second one a time hhmmss)
c   input:
c        itab1,itab2 ... arrays to be sorted,
c        index ......... a priori array of the indices
c			 of the sorted elements,
c        n     ......... size of itab,
c   output:
c        itab1,itab2 ... input arrays unchanged,
c        index ......... final array of the indices
c			 of the sorted elements.
c
      dimension itab1(*),itab2(*),index(*)
      integer,allocatable :: iwork1(:),iwork2(:)
      integer :: iretalloc

c     copy the input arrays into working arrays

      allocate(iwork1(n),iwork2(n),STAT=iretalloc)
      if (iretalloc /= 0) stop 'Cannot allocate memory for iwork1 & 2'

      do i=1,n
	iwork1(i)=itab1(i)
	iwork2(i)=itab2(i)
      enddo

c     sort the working arrays
c     and keep the corresponding order
c     without touching the original arrays

      do k=1,n-1
      	do l=k+1,n
	  if (iwork1(l).lt.iwork1(k).
     +	      or.(iwork1(l).eq.iwork1(k).
     +	      and.iwork2(l).lt.iwork2(k))) then
	    ival1=iwork1(k)
	    ival2=iwork2(k)
	    ind=index(k)
	    iwork1(k)=iwork1(l)
	    iwork2(k)=iwork2(l)
	    index(k)=index(l)
	    iwork1(l)=ival1
	    iwork2(l)=ival2
	    index(l)=ind
	  endif
	enddo
      enddo
c
      end
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

       function xglob_dist(xla1,xla2,xlo1,xlo2)
!
!      arc distance between two points on the globe
!      exact calculation; works well for small distances
!      HANS HERSBACH, ECMWF, JUNE 2003
!
!      input  xla1,xla2, xlo1,xlo2:  lat-lon in degrees
!      output xglob_dis           :  arc-distance in meters

       real xglob_dist,xla1,xla2,xlo1,xlo2
       parameter (RA=6371229.)
       d2r=asin(1.)/90.

       if (abs(xla1).gt.90. .OR. abs(xla2).gt.90.) then
          write(*,*)"xglob_dist: out-range lattitude:",xla1,xla2
          call abort
       endif

       sx=cos(xla1*d2r)*cos(xla2*d2r)*sin(0.5*(xlo2-xlo1)*d2r)**2.
       sy=sin(0.5*(xla2-xla1)*d2r)**2.
       xglob_dist=2.*RA*asin(sqrt(sx+sy))

       end
c
