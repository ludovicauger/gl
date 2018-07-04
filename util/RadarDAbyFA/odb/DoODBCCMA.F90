      subroutine DoODBCCMA

      use mod_kons, only : jprb, missing
      use mod_nml, only  : vdate, vtime, npools, lupsclFA
      use mod_luio, only : nout
      use mod_obs, only : odb_handle_ccma, odb_mdi, &
                          nRADARobs, mxRADARobs, nRADARdata, mxRADARdata, xRADARobs, xRADARdata, &
                          nAMDRobs, mxAMDRobs, nAMDRdata, mxAMDRdata, xAMDRobs, xAMDRdata


      use mod_obs, only : ccma_desc, ccma_tslotindx, ccma_indx, ccma_hdr, ccma_surf, ccma_conv, ccma_sat, &
                          ccma_radar, ccma_convbdy, ccma_radarbody, ccma_body, ccma_errstat, ccma_updt1, ccma_updt2, &
                          ccma_updt3, ccma_radarstation, &
                          ccma_nc_dsc, ccma_nc_tst, ccma_nc_indx, ccma_nc_hdr, ccma_nc_surf, ccma_nc_con, ccma_nc_sat, &
                          ccma_nc_rad, ccma_nc_cbd, ccma_nc_rbd, ccma_nc_bod, ccma_nc_err, ccma_nc_upd, ccma_nc_rst

      use mod_radar, only : radstatable
      use mod_mpi, only : myproc, nproc, nactiveradars 
      use odb_module

      implicit none
 
integer(kind=jpim) :: rc, ncols, nrows4radar, nrows4amdr, nrows4amdrtotal, nrows4radartotal, nrowstotal 
integer(kind=jpim) :: offbd, lenbd, offrdbd, offcnvbd, lenrdbd
integer(kind=jpim) :: offsetrsobs, offsetconobs

! miscellaneous

integer(kind=jpim), allocatable :: nobs(:,:), ipointer(:,:)
integer(kind=jpim) ::  seqno, datseqno, radarseqno
integer(kind=jpim) ::  nn,jpool,jobs,jpointer,jj,jtypeobs
integer(kind=jpim) ::  jp4tsk, npools4tsk

    !
    !! Executables !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
    !

! pools assigned to this task in round-robin way (ODB manual pag 18)

      npools4tsk=0
      do jpool=myproc,npools,nproc
      npools4tsk=npools4tsk+1
      enddo

      write(nout(myproc),*) 'DoODBCCMA: myproc=',myproc,' date(yyyymmdd) ',vdate
      write(nout(myproc),*) 'DoODBCCMA: myproc=',myproc,' time(hhmmss) ',vtime
      write(nout(myproc),*) 'DoODBCCMA: myproc=',myproc,' nRADARobs ',nRADARobs
      write(nout(myproc),*) 'DoODBCCMA: myproc=',myproc,' nAMDRobs ',nAMDRobs
      write(nout(myproc),*) 'DoODBCCMA: myproc=',myproc,' npools ',npools,' npools4tsk ',npools4tsk
  
      allocate ( nobs(npools4tsk,2), ipointer(npools4tsk,2) )

      nobs=0
      ipointer=0

      OBSTYPE : do jtypeobs=1,2
      if ( jtypeobs == 1 ) nn=nRADARobs
      if ( jtypeobs == 2 ) nn=nAMDRobs

      if ( nn == 0 ) cycle OBSTYPE

      do jp4tsk=1,npools4tsk
      nobs(jp4tsk,jtypeobs)=nn/npools4tsk
      enddo

      do jp4tsk=1,mod(nn,npools4tsk)
      nobs(jp4tsk,jtypeobs)=nobs(jp4tsk,jtypeobs)+1
      enddo

      ipointer(1,jtypeobs)=1
      do jp4tsk=2,npools4tsk
      ipointer(jp4tsk,jtypeobs)=ipointer(jp4tsk-1,jtypeobs)+nobs(jp4tsk-1,jtypeobs)
      enddo
      enddo OBSTYPE


      nrowstotal=0
      nrows4radartotal=0
      nrows4amdrtotal=0

      jp4tsk=0
      
      POOLS4TSK : do jpool=myproc,npools,nproc

      jp4tsk=jp4tsk+1

   if ( sum(nobs(jp4tsk,:)) == 0 ) then
   write(nout(myproc),*) 'myproc=',myproc,' pool ',jp4tsk,' is empty!'
   else
   write(nout(myproc),*) 'DoODBCCMA: jp4tsk=',jp4tsk,' nradar ',nobs(jp4tsk,1),' : ',ipointer(jp4tsk,1),&
                                                     & ' namdr  ',nobs(jp4tsk,2),' : ',ipointer(jp4tsk,2)
   endif

   if ( sum(nobs(jp4tsk,:)) >= size(ccma_hdr,1) ) then
   print*,'DoODBCCMA: myproc ',myproc,' sum(nobs(jp4tsk,:)) >= size(ccma_hdr,1) ',sum(nobs(jp4tsk,:)),size(ccma_hdr,1)
   CALL abort
   endif

   nrows4radar=0
   nrows4amdr=0

   IF ( nobs(jp4tsk,1) > 0 ) THEN
   do jj=ipointer(jp4tsk,1),ipointer(jp4tsk,1)+nobs(jp4tsk,1)-1
   nrows4radar=nrows4radar+nRADARdata(jj)
   enddo
   if ( nrows4radar == 0 ) then
   print*,'myproc ',myproc,' nrows4radar == 0 and nobs(jp4tsk,1) > 0 in pool ',jp4tsk
   CALL abort
   endif
   ENDIF

   IF ( nobs(jp4tsk,2) > 0 ) THEN
   do jj=ipointer(jp4tsk,2),ipointer(jp4tsk,2)+nobs(jp4tsk,2)-1
   nrows4amdr=nrows4amdr+nAMDRdata(jj)
   enddo
   if ( nrows4amdr == 0 ) then
   print*,'myproc ',myproc,' nrows4amdr == 0 in pool (jpool,jp4tsk) ? ',jpool,jp4tsk
   CALL abort
   endif
   ENDIF

   if ( nrows4radar+nrows4amdr >= size(ccma_body,1) ) then
   print*,'myproc ',myproc,'  nrows4radar+nrows4amdr >= size(ccma_body,1) ',nrows4radar+nrows4amdr,size(ccma_body,1)
   CALL abort
   endif

   nrowstotal=nrowstotal+(nrows4radar+nrows4amdr)
   write(nout(myproc),'(A,I3.3,X,I2.2,A,I3.3,A,I3.3,A,I6.6)') &
   'DoODBCCMA: jp(jpool,jp4tsk)=',jpool,jp4tsk,' total obs ',sum(nobs(jp4tsk,:)),&
   ' total data ',nrows4amdr+nrows4radar,' acc= ',nrowstotal

   nrows4radartotal=nrows4radartotal+nrows4radar
   write(nout(myproc),'(A,I3.3,A,I3.3,A,I6.6)') &
   'DoODBCCMA:                         radar obs ',nobs(jp4tsk,1),' data ',nrows4radar,' acc= ',nrows4radartotal

   nrows4amdrtotal=nrows4amdrtotal+nrows4amdr
   write(nout(myproc),'(A,I3.3,A,I3.3,A,I6.6)') &
   'DoODBCCMA:                    pseudoAMDR obs ',nobs(jp4tsk,2),' data ',nrows4amdr,' acc= ',nrows4amdrtotal 

      enddo POOLS4TSK 

      call flush(nout(myproc))

!
!! ODB -stuff
!

  odb_mdi=ODB_getval(odb_handle_ccma,'$mdi')

  where ( xRADARobs == missing  ) xRADARobs=odb_mdi
  where ( xRADARdata == missing ) xRADARdata=odb_mdi

  if ( lupsclFA ) then
  where ( xAMDRobs  == missing  ) xAMDRobs=odb_mdi
  where ( xAMDRdata == missing  ) xAMDRdata=odb_mdi
  endif

  jp4tsk=0

  POOLS : do jpool=myproc,npools,nproc
 
  jp4tsk=jp4tsk+1

! seqno@hdr unique in the DB
  seqno=(jpool-1)*(mxRADARobs+mxAMDRobs)

  ccma_desc=0.0E+00
  call fill_ccma_desc

  ccma_tslotindx=0.0E+00
  call fill_ccma_tsltindx (sum(nobs(jp4tsk,:))) 

  ccma_radarstation=0.0E+00
  call fill_ccma_radarstation

! intialize offsets within the pool
  offbd=0
  offrdbd=0
  offcnvbd=0

! unique in each pool
  datseqno=0
  radarseqno=0

!! radar obs in this pool?

  nrows4amdr=0
  nrows4radar=0

  IF ( nobs(jp4tsk,1) > 0 ) THEN 
  do jj=ipointer(jp4tsk,1),ipointer(jp4tsk,1)+nobs(jp4tsk,1)-1
  nrows4radar=nrows4radar+nRADARdata(jj)
  enddo
  ENDIF

  ccma_sat=0.0E+00
  ccma_radar=0.0E+00
  ccma_radarbody=0.0E+00

! pseudo-amdr obs in this pool ?  

  IF ( nobs(jp4tsk,2) > 0 ) THEN
  do jj=ipointer(jp4tsk,2),ipointer(jp4tsk,2)+nobs(jp4tsk,2)-1
  nrows4amdr=nrows4amdr+nAMDRdata(jj)
  enddo
  ENDIF

  ccma_indx=0.0E+00
  ccma_hdr=0.0E+00
  ccma_surf=0.0E+00
  ccma_body=0.0E+00
  ccma_errstat=0.0E+00
  ccma_updt1=0.0E+00
  ccma_updt2=0.0E+00 
  ccma_updt3=0.0E+00 
  ccma_conv=0.0E+00 
  ccma_convbdy=0.0E+00

  offsetrsobs=0

  RADAROBS : do jobs=1,nobs(jp4tsk,1)

! pointer in xRADARobs/nRADARdata/xRADARdata

  jpointer=ipointer(jp4tsk,1)+jobs-1

  if ( jpointer > nRADARobs ) then
  print*,'myproc ',myproc,' obstot > nRADARobs '
  CALL abort 
  endif

  if ( nRADARdata(jpointer) <= 0 ) then
  print*,'DoODBCCMA nRADARdata(jpointer) <= 0 jpool(jpool,jp4tsk)=',jpool,jp4tsk,' jobs=',jobs
  CALL abort 
  endif

  lenbd=nRADARdata(jpointer)
  lenrdbd=lenbd

  call fill_ccma_index  (jpool,jobs+offsetrsobs)

! seqno@hdr unique to each DB
  seqno=seqno+1

  call fill_ccma_header (jobs+offsetrsobs,offsetrsobs,seqno,jpointer,offbd,lenbd,1)

  offbd=offbd+lenbd

  call fill_ccma_surface(jobs+offsetrsobs,jpointer,1)

! LINKOFFSET(radar_station)@sat unique to ODB !! 

  do radarseqno=1,nactiveradars
  if ( radstatable(radarseqno,1) == xRADARobs(jpointer,7) ) exit
  enddo

  if ( radarseqno > nactiveradars ) then
  print*,'RadarODBECMA_v38 radarseqno > nactiveradars ? jpool(jpool,jp4tsk)=',&
  jpool,jp4tsk,' jobs=',jobs
  CALL abort
  endif

  call fill_ccma_sat         (jobs,jpointer,radarseqno-1)

  call fill_ccma_radar       (jobs,offrdbd,lenrdbd)

  offrdbd=offrdbd+lenrdbd

  RADARDATUM : do jj=1,lenbd

! entryno@body, unique in each pool
  datseqno=datseqno+1

  if ( datseqno > nrows4radar ) then
  print*,'myproc=',myproc,' datseqno > nrows4radar'
  CALL abort 
  endif

  call fill_ccma_body     (datseqno,jpointer,jj,1)
  call fill_ccma_radarbody(datseqno,jpointer,jj)
  call fill_ccma_errstat  (datseqno,jpointer,jj,1)
  call fill_ccma_update   (datseqno,jpointer,jj,1)

  enddo RADARDATUM

  enddo RADAROBS 

  if ( nrows4radar /= datseqno ) then
  print*,'myproc=',myproc,' nrows4radar /= datseqno jpool,jp4tsk=',jpool,jp4tsk
  CALL abort
  endif

  offsetconobs=nobs(jp4tsk,1)
!
!!
!

  AMDROBS : do jobs=1,nobs(jp4tsk,2)

! pointer in xAMDRobs/nAMDRdata/xmadrdata

  jpointer=ipointer(jp4tsk,2)+jobs-1

  if ( jpointer > nAMDRobs ) then
  print*,'myproc=',myproc,' jpointer > nAMDRobs '
  CALL abort 
  endif

  if ( nAMDRdata(jpointer) <= 0 ) then
  print*,'myproc=',myproc,' DoODBCCMA nAMDRdata(jpointer) <= 0 (jpool,jp4tsk)=',jpool,jp4tsk,' jobs=',jobs
  CALL abort 
  endif

! offset pointer carried forward 
  lenbd=nAMDRdata(jpointer)

  call fill_ccma_index  (jpool,jobs+offsetconobs)

! seqno unique in each DB
  seqno=seqno+1

  call fill_ccma_header (jobs+offsetconobs,offsetconobs,seqno,jpointer,offbd,lenbd,2)
  offbd=offbd+lenbd

  call fill_ccma_surface(jobs+offsetconobs,jpointer,2)

  call fill_ccma_conv   (jobs,offcnvbd,lenbd)

  offcnvbd=offcnvbd+lenbd

  AMDRDATUM : do jj=1,lenbd 

! entryno@body, unique in each pool
  datseqno=datseqno+1

  if ( datseqno > nrows4radar+nrows4amdr ) then
  print*,'myproc=',myproc,' datseqno > nrows4radar+nrows4amdr'
  CALL abort 
  endif

  call fill_ccma_body   (datseqno,jpointer,jj,2) 
  call fill_ccma_errstat(datseqno,jpointer,jj,2)
  call fill_ccma_update (datseqno,jpointer,jj,2)
 
  enddo AMDRDATUM

  enddo AMDROBS

!!!!!!!!!!!!!!!
  if ( nrows4radar+nrows4amdr /= datseqno ) then
  print*,'myproc=',myproc,' nrows4radar+nrows4amdr /= datseqno jpool,jp4tsk=',jpool,jp4tsk
  CALL abort 
  endif
!!!!!!!!!!!
 
  ncols=ccma_nc_dsc
  rc=ODB_put(odb_handle_ccma,'@desc',ccma_desc,1,ncols,poolno=jpool)

  if ( rc /= 1 ) then
  print*,'ODB_put:@desc jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= 1 ',rc
  CALL abort 
  endif

  ncols=ccma_nc_tst
  rc=ODB_put(odb_handle_ccma,'@timeslot_index',ccma_tslotindx,1,ncols,poolno=jpool)

  if ( rc /= 1 ) then
  print*,'ODB_put:@timeslot_index jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= 1 ',rc
  CALL abort 
  endif

  ncols=ccma_nc_rst
  nn=nactiveradars
  rc=ODB_put(odb_handle_ccma,'@radar_station',ccma_radarstation,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@radar_station jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nn ',rc,nn
  CALL abort
  endif

  IF ( sum(nobs(jp4tsk,:)) > 1 ) THEN

  ncols=ccma_nc_indx
  nn=sum(nobs(jp4tsk,:))
  rc=ODB_put(odb_handle_ccma,'@index',ccma_indx,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@index jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nn ',rc,nn
  CALL abort 
  endif

  ncols=ccma_nc_hdr
  nn=sum(nobs(jp4tsk,:))
  rc=ODB_put(odb_handle_ccma,'@hdr',ccma_hdr,nn,ncols,poolno=jpool) 

  if ( rc /= nn ) then
  print*,'ODB_put:@hdr jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nn ',rc,nn
  CALL abort 
  endif

  ncols=ccma_nc_surf
  nn=sum(nobs(jp4tsk,:))
  rc=ODB_put(odb_handle_ccma,'@modsurf',ccma_surf,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@modsurf jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nn ',rc,nn
  CALL abort 
  endif

!!

  IF ( nobs(jp4tsk,2) > 0 ) THEN

  ncols=ccma_nc_con
  nn=nobs(jp4tsk,2)
  rc=ODB_put(odb_handle_ccma,'@conv',ccma_conv,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@conv jp=',jpool,' rc /= nn ',rc,nn
  stop
  endif

  ncols=ccma_nc_cbd
  nn=nrows4amdr
  rc=ODB_put(odb_handle_ccma,'@conv_body',ccma_convbdy,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@convbdy jp=',jpool,' rc /= nn ',rc,nn
  stop
  endif

  ENDIF

!!

  IF ( nobs(jp4tsk,1) > 0 ) THEN
 
  ncols=ccma_nc_sat
  nn=nobs(jp4tsk,1)
  rc=ODB_put(odb_handle_ccma,'@sat',ccma_sat,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@sat jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nn ',rc,nn
  CALL abort 
  endif

  ncols=ccma_nc_rad
  nn=nobs(jp4tsk,1)
  rc=ODB_put(odb_handle_ccma,'@radar',ccma_radar,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@radar (jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nn ',rc,nn
  CALL abort 
  endif

  ncols=ccma_nc_rbd
  nn=nrows4radar
  rc=ODB_put(odb_handle_ccma,'@radar_body',ccma_radarbody,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@radar_body jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nn ',rc,nn
  CALL abort 
  endif

  ENDIF

!!

  ncols=ccma_nc_bod 
  nn=nrows4radar+nrows4amdr
  rc=ODB_put(odb_handle_ccma,'@body',ccma_body,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@body jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nn ',rc,nn
  CALL abort 
  endif

  ncols=ccma_nc_err
  nn=nrows4radar+nrows4amdr
  rc=ODB_put(odb_handle_ccma,'@errstat',ccma_errstat,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@errstat jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nn ',rc,nn
  CALL abort 
  endif

  ncols=ccma_nc_upd
  nn=nrows4radar+nrows4amdr
  rc=ODB_put(odb_handle_ccma,'@update_1',ccma_updt1,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@update_1 jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nn ',rc,nn
  CALL abort 
  endif

  ncols=ccma_nc_upd
  nn=nrows4radar+nrows4amdr
  rc=ODB_put(odb_handle_ccma,'@update_2',ccma_updt2,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@update_2 jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nn ',rc,nn
  CALL abort 
  endif

  ncols=ccma_nc_upd
  nn=nrows4radar+nrows4amdr
  rc=ODB_put(odb_handle_ccma,'@update_3',ccma_updt3,nn,ncols,poolno=jpool)

  if ( rc /= nn ) then
  print*,'ODB_put:@update_3 jp(jpool,jp4tsk)=',jpool,jp4tsk,' rc /= nrows ',rc,nn
  CALL abort 
  endif

  ENDIF 

  enddo POOLS 

  call flush(nout(myproc))

  CONTAINS

#ifdef V38
include 'fill_CCMAtables_v38.h'
#endif

#ifdef V40
include 'fill_CCMAtables_v40.h'
#endif
 
  END subroutine DoODBCCMA 
