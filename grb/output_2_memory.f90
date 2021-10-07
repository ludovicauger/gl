SUBROUTINE output_2_memory(fid,nreadkey,outgeo,allfld)
 
 !
 ! Store allfld in memory for later usage
 !
 ! Ulf Andrae, 2014-2017 SMHI
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key,grib_api_head
 USE grib_api_list,    ONLY : glist,memid,clear_grib_api_head, &
                              lmakemean, print_grib_api_key, &
                              soft_check_key
 USE namelist_control, ONLY : readkey,output_type,maxfl,maxkey, &
                              printlev,lwrite_pponly,rmisval, &
                              lignore_duplicates

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim), INTENT(IN) :: fid,nreadkey
 TYPE(geometry),     INTENT(IN) :: outgeo
 REAL(KIND=jprb),    INTENT(IN) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,j,k,l,nwritet,keymap(nreadkey)
 REAL(KIND=jprb), POINTER :: fld(:,:,:) => NULL()
 LOGICAL :: append
 CHARACTER(LEN=25) :: txt

 TYPE(grib_api_head), POINTER :: mem => NULL()
 TYPE(grib_api_key), POINTER :: key => NULL()
 ! ----------------------------------------------------------------

 append = ( output_type == 'APPEND' )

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

 ! Find out how many fields that should be written

 i = mem%nkey
 k = 0
 DO j=1,nreadkey
  IF ( readkey(j)%lwrite ) THEN
   i = i + 1
   mem%key(i) = readkey(j)
   mem%key(i)%pos = i
   k = k + 1
   keymap(k) = j
  ENDIF
 ENDDO
 nwritet = k

 ! Set the total number of fields
 IF ( append ) THEN
   j = mem%nkey + 1
   k = nwritet + mem%nkey
 ELSE
   j = 1
   k = nwritet
 ENDIF
 mem%nkey = i
 mem%geo  = outgeo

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
   mem%kl(j:k) = mem%nl
   fld => mem%fl(mem%nl)%fld
 ELSE
   ALLOCATE(mem%fld(mem%geo%nlon,mem%geo%nlat,nwritet))
   fld => mem%fld
 ENDIF

 ! Copy the fields
 DO i=j,k
  l = keymap(i-j+1)
  fld(:,:,i-j+1) = allfld(:,:,l)
  IF ( printlev > 1 ) THEN
   key => mem%key(i)
   txt = 'CHK1:'//key%faname//'>'
   CALL print_grib_api_key(txt,key)
   key => readkey(l)
   txt = 'CHK2:'//key%faname//'>'
   CALL print_grib_api_key(txt,key)
  ENDIF
  
 ENDDO

 IF ( printlev > 0 .AND. nwritet > 0 ) THEN
  WRITE(6,*)'Store data in memory for further processing'
  DO i=j,k
   key => mem%key(i)
   IF ( lmakemean ) THEN
    CALL calc_fld_stat(mem%geo%nlon,mem%geo%nlat, &
              fld(:,:,i),rmisval,.TRUE.,&
              key%fmin,key%fmen,key%fmax,key%fstd,key%nmiss)
   ENDIF
   txt = 'STORE '//key%faname//'>'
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
