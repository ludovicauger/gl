SUBROUTINE output_2_memory(fid,nreadkey,npppkey,outgeo,allfld)
 
 !
 ! Store allfld in memory for later usage
 !
 ! Ulf Andrae, 2014-2017 SMHI
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key,grib_api_head
 USE grib_api_list,    ONLY : glist,memid,clear_grib_api_head, &
                              lmakemean, print_grib_api_key
 USE namelist_control, ONLY : readkey,output_type,maxfl,maxkey, &
                              printlev,lwrite_pponly,rmisval

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim), INTENT(IN) :: fid,nreadkey,npppkey
 TYPE(geometry),     INTENT(IN) :: outgeo
 REAL(KIND=jprb),    INTENT(IN) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,j,k,nwrites,nwritee,nwritet
 REAL(KIND=jprb), POINTER :: fld(:,:,:) => NULL()
 LOGICAL :: append
 CHARACTER(LEN=20) :: txt

 TYPE(grib_api_head), POINTER :: mem => NULL()
 TYPE(grib_api_key), POINTER :: key => NULL()
 ! ----------------------------------------------------------------

 append = ( output_type == 'APPEND' )

 IF ( lwrite_pponly ) THEN
  nwrites = nreadkey - npppkey + 1
  nwritee = nreadkey
  nwritet = npppkey
 ELSE
  nwrites = 1
  nwritee = nreadkey
  nwritet = nreadkey
 ENDIF

 ! Re-allocated memory header if we are not in append mode
 IF (memid > 0 ) THEN
   IF (.NOT. append) THEN
     CALL clear_grib_api_head(glist(memid))
     CALL allocate_grib_api_head(memid)
   ENDIF
   mem => glist(memid)
 ELSE
   CALL allocate_grib_api_head(memid)
   mem => glist(memid)
   ALLOCATE(mem%kl(maxkey))
 ENDIF

 ! Set the total number of fields
 IF ( append ) THEN
   j = mem%nkey + 1
   k = nwritet + mem%nkey
 ELSE
   j = 1
   k = nwritet
 ENDIF
 mem%nkey = k
 mem%geo  = outgeo

 DO i=j,k
   mem%key(i) = readkey(i+nwrites-j)
   mem%key(i)%pos = i
 ENDDO

 IF ( append ) THEN

   ! In append mode we have to keep track in which
   ! field line we have stored the field
   ! this is done in the kl index
   ! Check mread to find how it's used

   IF ( .NOT. ASSOCIATED(mem%fl) ) THEN
     mem%ml = maxfl
     ALLOCATE(mem%fl(mem%ml))
   ENDIF
   mem%nl = mem%nl+1 
   ALLOCATE(mem%fl(mem%nl)%fld(mem%geo%nlon,mem%geo%nlat,nwritet))
   mem%fl(mem%nl)%ks = j
   mem%fl(mem%nl)%ke = k
   mem%fl(mem%nl)%fld(:,:,:) = allfld (:,:,nwrites:nwritee)
   mem%kl(j:k) = mem%nl
   fld => mem%fl(mem%nl)%fld
 ELSE
   ALLOCATE(mem%fld(mem%geo%nlon,mem%geo%nlat,mem%nkey))

   mem%fld(:,:,j:k) = allfld (:,:,nwrites:nwritee)
   fld => mem%fld
 ENDIF

 IF ( printlev > 0 .AND. nwritet > 0 ) THEN
  WRITE(6,*)'Store data in memory for further processing',rmisval
  DO i=j,k
   key => mem%key(i)
   IF ( lmakemean ) THEN
    CALL calc_fld_stat(mem%geo%nlon,mem%geo%nlat, &
              fld(:,:,i),rmisval,.TRUE.,&
              key%fmin,key%fmen,key%fmax,key%fstd,key%nmiss)
   ENDIF
   txt = 'STORE '//mem%key(i)%faname//'>'
   CALL print_grib_api_key(txt,key)
  ENDDO
 ENDIF
 
 ! Store vertical level information

 IF ( ASSOCIATED(glist(fid)%ahalf) ) THEN
  ALLOCATE(mem%ahalf(mem%geo%nlev+1), &
           mem%bhalf(mem%geo%nlev+1))
  mem%ahalf = glist(fid)%ahalf
  mem%bhalf = glist(fid)%bhalf
 ENDIF

 IF ( ASSOCIATED(glist(fid)%afull) ) THEN
  ALLOCATE(mem%afull(mem%geo%nlev), &
           mem%bfull(mem%geo%nlev))
  mem%afull = glist(fid)%afull
  mem%bfull = glist(fid)%bfull
 ENDIF

 NULLIFY(mem)
 RETURN

END SUBROUTINE output_2_memory
