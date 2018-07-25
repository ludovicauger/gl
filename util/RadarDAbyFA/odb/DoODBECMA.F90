      subroutine DoODBECMA

      use mod_kons, only : jpim, jprb, missing
      use mod_nml, only  : vdate, vtime, npools
      use mod_luio, only : nout
      use mod_obs, only : odb_handle_ecma, odb_mdi, &
                          nRADARobs, mxRADARobs, nRADARdata, mxRADARdata, xRADARobs, xRADARdata, &
                          ecma_desc, ecma_tslotindx, ecma_hdr, ecma_sat, ecma_radar, ecma_radarbody, &
                          ecma_body, ecma_errstat, ecma_radarstation, &
                          ecma_nc_dsc, ecma_nc_tst, ecma_nc_hdr, ecma_nc_sat, &
                          ecma_nc_rad, ecma_nc_rbd, ecma_nc_bod, ecma_nc_err, ecma_nc_rst

      use mod_radar, only : radstatable 
      use mod_mpi, only : myproc, nproc, nactiveradars 
      use odb_module

      implicit none

integer(kind=jpim) :: rc,  ncols, nrows4radar
integer(kind=jpim) :: offbd, lenbd, offrdbd, lenrdbd

! miscellaneous

integer(kind=jpim), allocatable :: nobs(:), ipointer(:)
integer(kind=jpim) ::  seqno, datseqno, radarseqno
integer(kind=jpim) ::  kk,nn,jpool,jobs,jobstot,jj,jtypeobs
integer(kind=jpim) ::  jp4tsk, npools4tsk

    !
    !! Executables !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
    !
! pools assigned to this task in round-robin way (ODB manual pag 18)

      npools4tsk=0
      do jpool=myproc,npools,nproc
      npools4tsk=npools4tsk+1
      enddo

      write(nout(myproc),*) 'DoODBECMA: myproc=',myproc,' date(yyyymmdd) ',vdate
      write(nout(myproc),*) 'DoODBECMA: myproc=',myproc,' time(hhmmss) ',vtime
      write(nout(myproc),*) 'DoODBECMA: myproc=',myproc,' nRADARobs ',nRADARobs
      write(nout(myproc),*) 'DoODBECMA: myproc=',myproc,' npools ',npools,' npools4tsk ',npools4tsk

      allocate ( nobs(npools4tsk), ipointer(npools4tsk) )

      nobs=0
      ipointer=0

      nn=nRADARobs

      do jp4tsk=1,npools4tsk
      nobs(jp4tsk)=nn/npools4tsk
      enddo

      do jp4tsk=1,mod(nn,npools4tsk)
      nobs(jp4tsk)=nobs(jp4tsk)+1
      enddo

      ipointer(1)=1
      do jp4tsk=2,npools4tsk
      ipointer(jp4tsk)=ipointer(jp4tsk-1)+nobs(jp4tsk-1)
      enddo

      jp4tsk=0

      do jpool=myproc,npools,nproc

      jp4tsk=jp4tsk+1

  if ( nobs(jp4tsk) >= size(ecma_hdr,1) ) then
  print*,'myproc ',myproc,' nobs(jp4tsk) >= size(ecma_hdr,1) ',nobs(jp4tsk),size(ecma_hdr,1)
  print*,'npools < 2*nactive radars? '
  CALL abort
  endif 

  nrows4radar=0
  do jj=ipointer(jp4tsk),ipointer(jp4tsk)+nobs(jp4tsk)-1
  nrows4radar=nrows4radar+nRADARdata(jj)
  enddo
  if ( nrows4radar >= size(ecma_body,1) ) then
  print*,'myproc ',myproc,'  nrows4radar >= size(ecma_body,1) ',nrows4radar,size(ecma_body,1)
  CALL abort
  endif

  write(nout(myproc),'(A,I3.3,X,I2.2,A,I3.3,A,I6.6)') &
  'DoODBECMA: jp(jpool,jp4tsk)=',jpool,jp4tsk,' obs ',nobs(jp4tsk),' acc= ',sum(nobs(1:jp4tsk))

  write(nout(myproc),'(A,I2.2,A,I2.2,A,I4.4,A,100(X,I2.2))') &
  'DoODBECMA:           jp4tsk=',jp4tsk,' nradar ',nobs(jp4tsk),' : ',&
  ipointer(jp4tsk),' :: ',(nRADARdata(jj),jj=ipointer(jp4tsk),ipointer(jp4tsk)+nobs(jp4tsk)-1)

      enddo

!
!! ODB -stuff
!

  odb_mdi=ODB_getval(odb_handle_ecma,'$mdi')

  where ( xRADARobs == missing  ) xRADARobs=odb_mdi
  where ( xRADARdata == missing ) xRADARdata=odb_mdi

  jp4tsk=0

  POOLS : do jpool=myproc,npools,nproc

  jp4tsk=jp4tsk+1

! seqno@hdr unique in the DB
  seqno=(jpool-1)*(mxRADARobs)

  ecma_desc=0.0E+00
  call fill_ecma_desc

  ecma_tslotindx=0.0E+00
  call fill_ecma_tsltindx(nobs(jp4tsk)) 

  ecma_radarstation=0.0E+00
  call fill_ecma_radarstation

! intialize offsets within the pool
  offbd=0
  offrdbd=0

! unique in each pool
  datseqno=0
  radarseqno=0

!! radar obs in this pool?

  nrows4radar=0
  do jj=ipointer(jp4tsk),ipointer(jp4tsk)+nobs(jp4tsk)-1
  nrows4radar=nrows4radar+nRADARdata(jj)
  enddo

  ecma_sat=0.0E+00
  ecma_radar=0.0E+00
  ecma_radarbody=0.0E+00
    
  ecma_hdr=0.0E+00
  ecma_body=0.0E+00
  ecma_errstat=0.0E+00

  RADAROBS : do jobs=1,nobs(jp4tsk)

! pointer in xRADARobs/nRADARdata/xRADARdata

  jobstot=ipointer(jp4tsk)+jobs-1

  if ( jobstot > nRADARobs ) then
  print*,'myproc ',myproc,' obstot > nRADARobs '
  CALL abort 
  endif

  if ( nRADARdata(jobstot) <= 0 ) then
  print*,'DoODBECMA nRADARdata(jobstot) <= 0 jpool(jpool,jp4tsk)=',&
  jpool,jp4tsk,' jobs=',jobs
  CALL abort
  endif

  lenbd=nRADARdata(jobstot)
  lenrdbd=lenbd

! seqno@hdr unique to each DB
  seqno=seqno+1

  call fill_ecma_header (jobs,seqno,jobstot,offbd,lenbd)
  offbd=offbd+lenbd

! LINKOFFSET(radar_station)@sat unique to ODB !!! 

  do radarseqno=1,nactiveradars
  if ( radstatable(radarseqno,1) == xRADARobs(jobstot,7) ) exit 
  enddo

  if ( radarseqno > nactiveradars ) then
  print*,'DoODBECMA radarseqno > nactiveradars ? jpool(jpool,jp4tsk)=',&
  jpool,jp4tsk,' jobs=',jobs
  CALL abort
  endif

  call fill_ecma_sat    (jobs,jobstot,radarseqno-1)
  call fill_ecma_radar  (jobs,offrdbd,lenrdbd)

  offrdbd=offrdbd+lenrdbd

  RADARDATUM : do jj=1,nRADARdata(jobstot)

! entryno@body, unique in each pool
  datseqno=datseqno+1

  if ( datseqno > nrows4radar ) then
  print*,'myproc=',myproc,' datseqno > nrows4radar'
  CALL abort 
  endif

  call fill_ecma_body      (datseqno,jobstot,jj)
  call fill_ecma_radarbody (datseqno,jobstot,jj)
  call fill_ecma_errstat   (datseqno,jobstot,jj)

  enddo RADARDATUM

  enddo RADAROBS 

!!!!!!!!!!!!!!!
  if ( nrows4radar /= datseqno ) then
  print*,'myproc=',myproc,' nrows /= datseqno jpool,jp4tsk=',jpool,jp4tsk
  CALL abort 
  endif
!!!!!!!!!!!

  ncols=ecma_nc_dsc  
  rc=ODB_put(odb_handle_ecma,'@desc',ecma_desc,1,ncols,poolno=jpool)

  if ( rc /= 1 ) then
  print*,'ODB_put:@desc jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= 1 ',rc
  CALL abort 
  endif

  ncols=ecma_nc_tst 
  rc=ODB_put(odb_handle_ecma,'@timeslot_index',ecma_tslotindx,1,ncols,poolno=jpool)

  if ( rc /= 1 ) then
  print*,'ODB_put:@timeslot_index jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= 1 ',rc
  CALL abort 
  endif

  ncols=ecma_nc_rst
  nn=nactiveradars
  rc=ODB_put(odb_handle_ecma,'@radar_station',ecma_radarstation,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@radar_station jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nn ',rc,nn
  CALL abort
  endif

!!!!

  IF ( nobs(jp4tsk) >= 1 ) THEN 

  ncols=ecma_nc_hdr
  nn=max(nobs(jp4tsk),1)
  rc=ODB_put(odb_handle_ecma,'@hdr',ecma_hdr,nn,ncols,poolno=jpool) 

  if ( rc /= nn ) then
  print*,'ODB_put:@hdr jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nn ',rc,nn
  CALL abort 
  endif

  ncols=ecma_nc_sat
  nn=max(nobs(jp4tsk),1)
  rc=ODB_put(odb_handle_ecma,'@sat',ecma_sat,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@sat jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nn ',rc,nn
  CALL abort 
  endif

  ncols=ecma_nc_rad
  nn=max(nobs(jp4tsk),1)
  rc=ODB_put(odb_handle_ecma,'@radar',ecma_radar,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@radar (jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nn ',rc,nn
  CALL abort 
  endif

  ncols=ecma_nc_rbd
  nn=max(nrows4radar,1)
  rc=ODB_put(odb_handle_ecma,'@radar_body',ecma_radarbody,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@radar_body jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nrows4radar ',rc,nn
  CALL abort 
  endif
  
  ncols=ecma_nc_bod 
  nn=max(nrows4radar,1)
  rc=ODB_put(odb_handle_ecma,'@body',ecma_body,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@body jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nn ',rc,nn
  CALL abort 
  endif

  ncols=ecma_nc_err
  nn=max(nrows4radar,1)
  rc=ODB_put(odb_handle_ecma,'@errstat',ecma_errstat,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@errstat jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nn ',rc,nn
  CALL abort 
  endif

  ENDIF 

  enddo POOLS 

  call flush(nout(myproc))

  CONTAINS

#ifdef V38
include 'fill_ECMAtables_v38.h'
#endif

#ifdef V40
include 'fill_ECMAtables_v40.h'
#endif

  END subroutine DoODBECMA 
