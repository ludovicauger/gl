      PROGRAM proto1
      USE odb
      IMPLICIT NONE
      integer handle, npools, rc
      integer i,j,ii
      integer  nrows,  ncols
      integer  nhalf_hdr, nhalf_body
      integer  nrows_hdr ,  ncols_hdr
      integer  nrows_body,  ncols_body
      integer vnrows, vncols
      integer, parameter :: n = 10
      real, allocatable :: hdr(:,:), body(:,:), view(:,:)
      logical, allocatable :: vupdate(:)
      integer, parameter :: MDI = 2147483647
      character(len=32), allocatable :: tablenames(:)
      character(len=32), allocatable :: vartypes(:)
      character(len=32), allocatable :: varnames(:)
      integer, allocatable :: index(:)
      character(len=80) dbname
      character(len=8) statid
      character(len=20) cset(3)
      integer maxbits, ntables, nmod
      logical anyflp
      integer value, oldvalue
      integer myproc, nproc
      integer, allocatable :: poolids(:)

      rc = ODB_init(myproc, nproc)

 1000 format(1x,i12,1x,i5,1x,i10,2(1x,g13.5),1x,'"',a8,'"',
     $     1x,b32,2(1x,i8))
 1300 format(1x,i12,1x,i5,1x,f16.3)
 2000 format(1x,i12,1x,i5,1x,i5,1x,i10,2(1x,g13.5),1x,a8,
     $     1x,f16.3,1x,i3)

      if (myproc == 1) then
         npools = 2*nproc
         dbname = 'Proto1'
      else
         npools = 0
         dbname = ' '
      endif

c
c***  Open database
c

      handle = ODB_open(dbname, 'new', npools)
      write(0,*)'proto1(odb_open) : handle=',handle,
     $     ', npools=',npools

      if (handle <= 0) then
         write(0,*) 'Invalid handle=',handle,' from ODB_open'
         call ODB_abort('MAIN','Invalid handle',handle)
      endif

c
c***  Get info about no. of pools
c

      rc = ODB_poolinfo(handle)
      write(0,*)'proto1(odb_poolinfo) : Global no. of pools (rc)=',rc
      allocate(poolids(rc))
      rc = ODB_poolinfo(handle, poolids)
      write(0,*)'proto1(odb_poolinfo) :  Local no. of pools (rc)=',rc
      if (rc > 0) write(0,*)'--> My pools=',poolids(1:rc)
      deallocate(poolids)

c
c***  Get table names and information about them
c

      rc = ODB_getnames(handle, '*', 'table')
      write(0,*)'proto1(odb_getnames#1[table]) : rc=',rc
      ntables = rc

      allocate(tablenames(ntables))
      rc = ODB_getnames(handle, '*', 'table', tablenames)
      write(0,*)'proto1(odb_getnames#1[table]) : rc=',rc


      do i=1,ntables
         write(0,*) 'tablenames(',i,')=',tablenames(i)
      enddo

      do i=1,ntables
         write(0,*)
         write(0,*) 'tablenames(',i,')=',tablenames(i)
      
         rc = ODB_getsize(handle, trim(tablenames(i)), nrows, ncols)
         write(0,*)'proto1(odb_getsize) : rc=',rc,
     $        ', nrows, ncols=',nrows, ncols

         rc = ODB_getprecision(handle, trim(tablenames(i)), 
     $        maxbits, anyflp)
         write(0,*)'proto1(odb_getprecision) : rc=',rc,
     $        ', maxbits=',maxbits,', anyflp=',anyflp
         
         allocate(vartypes(ncols))
         rc = ODB_getnames(handle, trim(tablenames(i)), 
     $        'type', vartypes)
         write(0,*)'proto1(odb_getnames[type]) : rc=',rc
         do j=1,ncols
            write(0,*) 'vartypes(',j,')=',vartypes(j)
         enddo
         deallocate(vartypes)
         
         allocate(vartypes(ncols))
         rc = ODB_getnames(handle, trim(tablenames(i)), 
     $        'ftntype', vartypes)
         write(0,*)'proto1(odb_getnames[ftntype]) : rc=',rc
         do j=1,ncols
            write(0,*) 'FORTRAN-types(',j,')=',vartypes(j)
         enddo
         deallocate(vartypes)
         
         allocate(varnames(ncols))
         rc = ODB_getnames(handle, trim(tablenames(i)), 
     $        'name', varnames)
         write(0,*)'proto1(odb_getnames[name]) : rc=',rc
         do j=1,ncols
            write(0,*) 'varnames(',j,')=',varnames(j)
         enddo
         deallocate(varnames)
      enddo

c
c***  Establish table 'hdr'
c

      rc = ODB_getsize(handle, '@hdr', nrows_hdr, ncols_hdr)
      write(0,*)'proto1(odb_getsize[@hdr]) : rc=',rc,
     $     ', nrows_hdr, ncols_hdr=',nrows_hdr, ncols_hdr

      nrows_hdr = n / nproc
      nmod = mod(n,nproc)
      if (myproc == 1 .and. nmod /= 0) 
     $     nrows_hdr = nrows_hdr + nmod
      nhalf_hdr = max(1,nrows_hdr/2)

      write(0,*)'>>> hdr: nrows_hdr=',nrows_hdr,
     $                 ', ncols_hdr=',ncols_hdr
      allocate(hdr(nrows_hdr, 0:ncols_hdr))

c
c***  Pass data to 'hdr'
c

      allocate(index(ncols_hdr))
      allocate(varnames(ncols_hdr))

      varnames(1) = 'seqno'
      varnames(2) = 'statid'
      varnames(3) = 'lat'
      varnames(4) = 'lon'
      varnames(5) = 'procid'
      varnames(6) = 'status'
      varnames(7) = 'linkoffset(body)'
      varnames(8) = 'linklen(body)'

      rc = ODB_varindex(handle, '@hdr', varnames, index)
      write(0,*)'proto1(odb_varindex[from @hdr]) : rc=',rc
      do j=1,ncols_hdr
         write(0,*) 'Index to varnames(',
     $        j,')=',index(j),' for "'//trim(varnames(j))//'"'
      enddo      

      statid = '  AIREPX'

      hdr(:,:) =  0
      hdr(:,0) = -1
c--   the first local pool
      ii = 0
      do i=1,nhalf_hdr
         ii = ii + 1
         hdr(i, index(1)) = myproc * 1 00 000 + i ! seqno
         hdr(i, index(2)) = transfer(statid, hdr(i, index(2))) ! statid
         hdr(i, index(3)) = mod(myproc+i*10 + 0.1,  90.0) ! lat
         hdr(i, index(4)) = mod(myproc-i*30 + 0.2, 180.0) ! lon
         hdr(i, index(5)) = mod(i,nproc+1)        ! procid
         hdr(i, index(6)) = 0                     ! status
         hdr(i, index(7)) = (ii-1)*2               ! body.offset
         hdr(i, index(8)) = 2                     ! body.len
      enddo
c--   the second local pool
      nhalf_body = ii * 2
      ii = 0
      do i=nhalf_hdr+1,nrows_hdr
         ii = ii + 1
         hdr(i, index(1)) = myproc * 1 00 000 + i ! seqno
         hdr(i, index(2)) = transfer(statid, hdr(i, index(2))) ! statid
         hdr(i, index(3)) = mod(myproc+i*10 + 0.1,  90.0) ! lat
         hdr(i, index(4)) = mod(myproc-i*30 + 0.2, 180.0) ! lon
         hdr(i, index(5)) = mod(i,nproc+1)        ! procid
         hdr(i, index(6)) = 0                     ! status
         hdr(i, index(7)) = (ii-1)*2               ! body.offset
         hdr(i, index(8)) = 2                     ! body.len
      enddo

      deallocate(index)
      deallocate(varnames)

      write(0,*)'Initialized data for myproc=',myproc
      do i=1,nrows_hdr
         write(0,1000) 
     $        int(hdr(i,0)), 
     $        int(hdr(i,1)), 
     $        int(hdr(i,2)), 
     $        hdr(i,3),
     $        hdr(i,4), 
     $        hdr(i,5),
     $        int(hdr(i,6)), 
     $        int(hdr(i,7)), 
     $        int(hdr(i,8))
      enddo

      rc = ODB_put(handle, '@hdr', hdr(:nhalf_hdr,:), 
     $     nhalf_hdr,
     $     poolno=myproc)
      write(0,*)'proto1(odb_put[local pool#1@hdr]) : rc=',rc

      rc = ODB_put(handle, '@hdr', hdr(nhalf_hdr+1:,:), 
     $     nrows_hdr-nhalf_hdr,
     $     poolno=nproc+myproc)
      write(0,*)'proto1(odb_put[local pool#2@hdr]) : rc=',rc

      write(0,*)'Initialized data: (after put)'
      do i=1,nrows_hdr
         write(0,1000) 
     $        int(hdr(i,0)), 
     $        int(hdr(i,1)), 
     $        int(hdr(i,2)), 
     $        hdr(i,3),
     $        hdr(i,4), 
     $        hdr(i,5),
     $        int(hdr(i,6)), 
     $        int(hdr(i,7)), 
     $        int(hdr(i,8))
      enddo

c
c***  Print from ODB directly
c

      rc = ODB_print(handle, '@hdr')

c
c***  Establish table 'body'
c

      rc = ODB_getsize(handle, '@body', nrows_body, ncols_body)
      write(0,*)'proto1(odb_getsize[@body]) : rc=',rc,
     $     ', nrows_body, ncols_body=',nrows_body, ncols_body

      nrows_body = 2 * nrows_hdr

      write(0,*)'>>> body: nrows_body=',nrows_body,
     $                  ', ncols_body=',ncols_body
      allocate(body(nrows_body, 0:ncols_body))

c
c***  Pass data to 'body'
c

      allocate(index(ncols_body))
      allocate(varnames(ncols_body))

      varnames(1) = 'varno'
      varnames(2) = 'depar'

      rc = ODB_varindex(handle, '@body', varnames, index)
      write(0,*)'proto1(odb_varindex[from @body]) : rc=',rc
      do j=1,ncols_body
         write(0,*) 'Index to varnames(',
     $        j,')=',index(j),' for "'//trim(varnames(j))//'"'
      enddo      

      body(:,:) =  0
      body(:,0) = -1
      do i=1,nrows_body
         body(i, index(1)) = 4 - mod(i,2) ! varno
         body(i, index(2)) = MDI          ! depar
      enddo

      deallocate(index)
      deallocate(varnames)

      write(0,*)'Initialized data for myproc=',myproc
      do i=1,nrows_body
         write(0,1300) 
     $        int(body(i,0)), int(body(i,1)), body(i,2)
      enddo

      rc = ODB_put(handle, '@body', body(:nhalf_body,:), 
     $     nhalf_body,
     $     poolno=myproc)
      write(0,*)'proto1(odb_put[local pool#1@body]) : rc=',rc

      rc = ODB_put(handle, '@body', body(nhalf_body+1:,:), 
     $     nrows_body-nhalf_body,
     $     poolno=nproc+myproc)
      write(0,*)'proto1(odb_put[local pool#2@body]) : rc=',rc

      write(0,*)'Initialized data: (after put)'
      do i=1,nrows_body
         write(0,1300) 
     $        int(body(i,0)), int(body(i,1)), body(i,2)
      enddo

c
c***  Print from ODB directly
c

      rc = ODB_print(handle, '@body')

c
c***  Add view 'myset'
c

      cset(1) = '$procid = 0'
      cset(2) = '$dist = 100'
      cset(3) = '$v = 3'
      rc = ODB_addview(handle, 'myset',
     $     set=cset(1:3),
     $     select=
     $     'procid, varno, seqno, lat, lon, statid, '//
     $     'depar, status.active',
     $     from='hdr, body',
     $     where='procid = $procid',
     $     sortby='procid, -seqno')
      write(0,*)
     $     'proto1(odb_addview[myset(select,from,where)]): rc=',rc

c
c***  Play with $PROCID variable defined in view 'myset'
c

      value = odb_getval(handle, '$PROCID')
      write(0,*)'>>proto1(odb_getval): value of $PROCID =',value

      value = 1

      oldvalue = odb_setval(handle, '$PROCID', value)
      write(0,*)'>>proto1(odb_setval): newvalue of $PROCID =',value
      write(0,*)'>>proto1(odb_setval): oldvalue of $PROCID =',oldvalue

      value = odb_getval(handle, '$PROCID')
      write(0,*)'>>proto1(odb_getval): value of $PROCID (before)=',value

c
c***  Print 'myset' before any updates
c

      rc = ODB_print(handle, 'myset'
     $     , pevar='$PROCID'
     $     )

      value = odb_getval(handle, '$PROCID')
      write(0,*)'>>proto1(odb_getval): value of $PROCID (after) =',value

c
c***  Print checks
c

      CALL prtchecks(handle, myproc, nproc, npools)

c
c**   Select from view 'myset'
c

      rc = ODB_select(handle, 'myset', vnrows, vncols
     $     ,pevar='$procid')
      write(0,*)'proto1(odb_select[myset]) : rc=',rc,
     $     ', vnrows, vncols=',vnrows, vncols

      allocate(view(vnrows, 0:vncols))

      rc = ODB_get(handle, 'Myset', view, vnrows)
      write(0,*)'proto1(odb_get[myset]) : rc=',rc

      write(0,*)'View data after the SELECT/GET:'
      do i=1,vnrows
         write(0,2000)
     $        int(view(i,0)), int(view(i,1)), 
     $        int(view(i,2)), int(view(i,3)),
     $        view(i,4), view(i,5), view(i,6), view(i,7),
     $        int(view(i,8))
      enddo

c
c**   Update departure in the view data and put it back
c

!      allocate(index(vncols))
!      allocate(varnames(vncols))
!      rc = ODB_getnames(handle, 'myset', 
!     $     'name', varnames)
!      write(0,*)'proto1(odb_getnames[name]) : rc=',rc
!      do j=1,vncols
!         write(0,*) 'varnames(',j,')=',varnames(j)
!      enddo
!      rc = ODB_varindex(handle, 'myset', varnames, index)
!      write(0,*)'proto1(odb_varindex[from myset]) : rc=',rc
!      do j=1,vncols
!         write(0,*) 'Index to varnames(',
!     $        j,')=',index(j),' for "'//trim(varnames(j))//'"'
!      enddo      
!      deallocate(index)
!      deallocate(varnames)

      allocate(index(3))
      allocate(varnames(3))
      varnames(1) = 'depar@body'
      varnames(2) = 'status.active@hdr'
      varnames(3) = 'seqno@hdr'
      rc = ODB_varindex(handle, 'myset', varnames, index)
      write(0,*)'proto1(odb_varindex[from myset]) : rc=',rc

      do i=1,vnrows
         view(i,index(1)) = 1000 + float(i)/10
         view(i,index(2)) = 1
      enddo

      write(0,*)'View data after modification:'
      do i=1,vnrows
         write(0,2000)
     $        int(view(i,0)), int(view(i,1)), 
     $        int(view(i,2)), int(view(i,3)),
     $        view(i,4), view(i,5), view(i,6), view(i,7),
     $        int(view(i,8))
      enddo


      allocate(vupdate(vncols))
      vupdate(:) = .FALSE.
      vupdate(index(1)) = .TRUE. ! depar
      vupdate(index(2)) = .TRUE. ! status.active
      vupdate(index(3)) = .TRUE. ! seqno (although not *really* due to flags updated)

      rc = ODB_put(handle, 'myset', view, 
     $     vnrows,
     $     colput=vupdate)
      write(0,*)'proto1(odb_put[myset]) : rc=',rc

      deallocate(vupdate)
      deallocate(view)

      deallocate(index)
      deallocate(varnames)

c
c***  Print 'myset' after all updates
c

      rc = ODB_print(handle, 'myset'
     $     , pevar='$PROCID')

c
c**   Get table 'hdr' to see whether it has changed at all
c

      rc = ODB_get(handle, '@hdr', hdr, nrows_hdr)
      write(0,*)'proto1(odb_get[@hdr]) : rc=',rc

      write(0,*) 'Table @hdr after the view update:'
      do i=1,nrows_hdr
         write(0,1000) 
     $        int(hdr(i,0)), 
     $        int(hdr(i,1)), 
     $        int(hdr(i,2)), 
     $        hdr(i,3),
     $        hdr(i,4), 
     $        hdr(i,5),
     $        int(hdr(i,6)), 
     $        int(hdr(i,7)), 
     $        int(hdr(i,8))
      enddo

c
c***  Print from ODB directly
c

      rc = ODB_print(handle, '@hdr')

c
c**   Get table 'body' to see whether it has changed at all
c

      rc = ODB_get(handle, '@body', body, nrows_body)
      write(0,*)'proto1(odb_get[@body]) : rc=',rc

      write(0,*) 'Table @body after the view update:'
      do i=1,nrows_body
         write(0,1300) 
     $        int(body(i,0)), int(body(i,1)), body(i,2)
      enddo

c
c***  Print from ODB directly
c

      rc = ODB_print(handle, '@body')

c
c**   Close connection to the database
c

      write(0,*)'Starting proto1(odb_close with save) ...'
      rc = ODB_close(handle, save=.TRUE.)
      write(0,*)'proto1(odb_close) : rc=',rc

      rc = ODB_end()

      END PROGRAM proto1
