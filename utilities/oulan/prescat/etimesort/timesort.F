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
C
C
      PARAMETER(JPXMSG=400)
C
      PARAMETER(JSUP = 9, JSEC0 = 3, JSEC1 = 40, JSEC2= 64 , JSEC3 = 4,
     1          JSEC4= 2, KVALS= 20000, JCVAL = 50, JBUFL = 8192,
     3          JBPW = 32, JKEY=46, JBYTE = 80000)
C
      PARAMETER (KELEM= JCVAL)
C
C
      DIMENSION kbuf2(JBUFL,JPXMSG),nbufl(JPXMSG),nbufi(JPXMSG)
      DIMENSION nsortdat(JPXMSG),nsorttim(JPXMSG)
      DIMENSION rlat1(JPXMSG),rlon1(JPXMSG)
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
      DIMENSION values(KVALS)
      DIMENSION ktdlst(KELEM)
      DIMENSION ktdexp(KELEM)
      DIMENSION KEY(JKEY)
      character*8 zdate
      character*6 ztime
c
      EXTERNAL getarg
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
      narg=iargc()
      IF (narg.lt.4) THEN
	print*,'Usage -- timesort -i infile -o outfile'
	stop
      ENDIF
C
      DO 1001 j=1,narg
	call getarg(j,carg(j))
1001  CONTINUE
C
      cinfile=' '
      coutfile=' '      
C
      do 1002 j=1,narg,2
      if(carg(j).eq.'-i') then
         cinfile=carg(j+1)
      elseif(carg(j).eq.'-o') then
         coutfile=carg(j+1)
      else
          print*,'Usage -- timesort  -i infile -o outfile'
          stop
      end if
 1002  continue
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
 2000 CONTINUE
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
 2400 CONTINUE
      do 2410 j=1,kbufl
        kbuf2(j,iblok)=kbuff(j)
 2410 continue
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
 3000 CONTINUE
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
 3010 CONTINUE
C
C    3.02 EXTRACT REQUIRED DATA FROM EXPANDED BUFR-SECTION 4
C
 3020 CONTINUE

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
	rlat1(j)=values(10)
	rlon1(j)=values(11)
c
 3030 continue
      call sort(nsortdat,nsorttim,nbufi,iblok)
      iSmPos = 0
      do j=1,iblok
       if( j.eq.nbufi(j) ) iSmPos = iSmPos + 1
      enddo      
      write(*,*)" Sorting: ", iSmPos," of ",iblok," in same position."

C
C*   4.0 REMOVE DUPLICATES
C
      irem=0
      j=1

c Test products j and j+1
c
 4000 CONTINUE
      jsort=nbufi(j)
      write(zdate,'(i8)') nsortdat(jsort)
      read(zdate,'(i4,2i2)') iyear1,imonth1,iday1
      write(ztime,'(i6)') nsorttim(jsort)
      read(ztime,'(3i2)') ihour1,imin1,isec1

      jsortn=nbufi(j+1)
      write(zdate,'(i8)') nsortdat(jsortn)
      read(zdate,'(i4,2i2)') iyearn,imonthn,idayn
      write(ztime,'(i6)') nsorttim(jsortn)
      read(ztime,'(3i2)') ihourn,iminn,isecn
      call secdiff(iyearn,imonthn,idayn,ihourn,iminn,isecn,
     1             iyear1,imonth1,iday1,ihour1,imin1,isec1,
     2             iinc,iret)

c
c Duplicate product!
      if ( iInc.le.6 ) then
	write(*,*)" Message delay too small (duplicate) : ", iInc
     +        ,nsortdat(jsort),nsorttim(jsort),jsort,j
     +        ,nsortdat(jsortn),nsorttim(jsortn),jsortn,j+1
c
c Keep the bigger product,
c or the newest one by default
	if (jsort.gt.jsortn) then
	  isize=100000
	  isizen=-100000
	else
	  isize=-100000
	  isizen=100000
	endif

	IRET=0
        CALL PBOPEN(IUNIT2,'product','w',IRET)
        IF(IRET.EQ.-1) goto 4010
        ibufl=nbufl(nbufi(jsort))
        do jw=1,ibufl
          kbuff(jw)=kbuf2(jw,nbufi(jsort))
	enddo
        IERR=0
        ILEN=IBUFL*NBYTPW
        CALL PBWRITE(IUNIT2,KBUFF,ILEN,IERR)
        IF(IERR.EQ.-1) goto 4010
	IRET=0
	CALL PBCLOSE(IUNIT2,IRET)
        IF(IRET.EQ.-1) goto 4010
	ier=i_system('wc -c product > dummy')
	if (ier.ne.0) goto 4010
	ier=i_system('rm product')
	if (ier.ne.0) goto 4010
	open(1,file='dummy',status='unknown')
	read(1,*) isize
	close(1)

	IRET=0
        CALL PBOPEN(IUNIT2,'product','w',IRET)
        IF(IRET.EQ.-1) goto 4010
        ibufl=nbufl(nbufi(jsortn))
        do jw=1,ibufl
          kbuff(jw)=kbuf2(jw,nbufi(jsortn))
	enddo
        IERR=0
        ILEN=IBUFL*NBYTPW
        CALL PBWRITE(IUNIT2,KBUFF,ILEN,IERR)
        IF(IERR.EQ.-1) goto 4010
	IRET=0
	CALL PBCLOSE(IUNIT2,IRET)
        IF(IRET.EQ.-1) goto 4010
	ier=i_system('wc -c product > dummy')
	if (ier.ne.0) goto 4010
	ier=i_system('rm product')
	if (ier.ne.0) goto 4010
	open(1,file='dummy',status='unknown')
	read(1,*) isizen
	close(1)
	ier=i_system('rm dummy')

	write(*,*)" Sizes in bytes : ",isize,isizen

4010	if (isizen.gt.isize) then
	  nbufi(j)=jsortn
	  write(*,*)" Second product kept."
	else
	  write(*,*)" First product kept."
	endif
	do jj=j+1,iblok-1
	  nbufi(jj)=nbufi(jj+1)
	enddo
	iblok=iblok-1
	j=j-1
	irem=irem+1
      endif
c
c Move to the next couple of products
      if (j.lt.iblok-1) then
	j=j+1
	goto 4000
      endif

      write(*,*)" Sorting: ", irem," duplicates removed ",iblok," kept."
C
C*   4.1 TREAT OVERLAPS
C
 4100 CONTINUE
 
      iover=0

      do 4110 j=1,iblok-1

	jsort=nbufi(j)
        write(zdate,'(i8)') nsortdat(jsort)
        read(zdate,'(i4,2i2)') iyear1,imonth1,iday1
        write(ztime,'(i6)') nsorttim(jsort)
        read(ztime,'(3i2)') ihour1,imin1,isec1

	jsortn=nbufi(j+1)
        write(zdate,'(i8)') nsortdat(jsortn)
        read(zdate,'(i4,2i2)') iyearn,imonthn,idayn
        write(ztime,'(i6)') nsorttim(jsortn)
        read(ztime,'(3i2)') ihourn,iminn,isecn

        call secdiff(iyearn,imonthn,idayn,ihourn,iminn,isecn,
     1               iyear1,imonth1,iday1,ihour1,imin1,isec1,
     2               iinc,iret)

        if( iinc.le.68 )then
c
c Overlap!
	  write(*,*)" Message delay too small (overlap) : ", iInc
     +        ,nsortdat(jsort),nsorttim(jsort),jsort,j
     +        ,nsortdat(jsortn),nsorttim(jsortn),jsortn,j+1

c Expand the first product
          ierr = 0
          call bus012(nbufl(jsort),kbuf2(1,jsort),
     &		      ksup,ksec0,ksec1,ksec2,ierr)
          IF (ierr .NE. 0) write(*,*)" BUS012!!"
          ierr = 0
          iElem = min( KELEM, kvals/ksup(6) )
          CALL bufrex(nbufl(jsort),kbuf2(1,jsort),ksup,ksec0
     +               ,ksec1,ksec2,ksec3,ksec4
     +               ,iElem ,cnames,cunits, kvals ,values,cvals,ierr)
          IF (ierr .NE. 0) stop " BUFREX!!"
	  ierr = 0
	  CALL busel(ktdlen,ktdlst,ktdexl,ktdexp,ierr)
          IF (ierr .NE. 0) stop " BUSEL!!"

c Find the rows overlapped in this product
	  ilast=19
	  rlatnew=rlat1(jsortn)
	  rlonnew=rlon1(jsortn)
	  ifirst=1
 4120	  jsubs=1+(ifirst-1)*19
	  iadd=(jsubs-1)*iElem
          rlat = values(10+iadd)
          rlon = values(11+iadd)
	  dlat=rlat-rlatnew
	  rlatmean=(rlat+rlatnew)*0.5
	  dlon=amod(rlon-rlonnew+720.,360.)
	  if (dlon.gt.180.) dlon=dlon-360.
	  du=dlon*cos(rlatmean*deg2rad)*deg2km
	  dv=dlat*deg2km
	  dist=sqrt(du*du+dv*dv)
	  ifirst=ifirst+1
	  if (dist.gt.37.5.and.ifirst.lt.19) goto 4120

c Set to missing the flag presence bit
c of the data quality flags over the rows overlapped
	  do irow=ifirst,ilast
	    do inode=1,19
	      jsubs=inode+(irow-1)*19
	      iadd=(jsubs-1)*iElem
	      ipc=nint(values(29+iadd))
	      if (mod(ipc/2048,2).eq.0) ipc=ipc+2048
	      values(29+iadd)=real(ipc)
	    enddo
	  enddo

c Re-encode the product with the updated flags
	  ierr=0
	  CALL bufren(ksec0,ksec1,ksec2,ksec3,ksec4,
     &		    ktdlen,ktdlst,ktdexl,ktdexp,iElem,kvals,
     &		    values,cvals,nbufl(jsort),kbuf2(1,jsort),ierr)
          IF (ierr .NE. 0) stop " BUFREN!!"


          write(*,*)" Sorting: rows",ifirst," to",
     &		      ilast," set to missing for first block"
	  iover=iover+1
        endif

 4110 CONTINUE

      write(*,*)" Sorting: ", iover," overlaps treated."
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

c     copy the input arrays into working arrays

      allocate(iwork1(n))
      allocate(iwork2(n))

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
