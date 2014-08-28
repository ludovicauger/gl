SUBROUTINE output_2_memory(fid,allfld,nreadkey,outgeo)
 
 !
 ! Store allfld in memory for later usage
 !
 ! Ulf Andrae, 2014, SMHI
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry, grib_api_head
 USE grib_api_list,    ONLY : glist,memid,clear_grib_api_head
 USE namelist_control, ONLY : readkey,output_type,maxfl,maxkey

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim), INTENT(IN) :: nreadkey,fid
 TYPE(geometry),     INTENT(IN) :: outgeo
 REAL(KIND=jprb),    INTENT(IN) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,j,k
 LOGICAL :: append
 CHARACTER(LEN=20) :: txt

 TYPE(grib_api_head), POINTER :: mem => NULL()
 ! ----------------------------------------------------------------
 
 append = ( output_type == 'APPEND' )

 ! Re-allocated memory header if we are not in append mode
 IF (memid > 0 ) THEN
   IF (.NOT. append) THEN
     CALL clear_grib_api_head(glist(memid))
     CALL allocate_grib_api_head(memid)
     mem => glist(memid)
   ENDIF
 ELSE
   IF ( append ) THEN
    i = maxkey
   ELSE
    i = nreadkey
   ENDIF
   CALL allocate_grib_api_head(memid)
   mem => glist(memid)
   ALLOCATE(mem%kl(maxkey))
 ENDIF

 ! Set the total number of fields
 IF ( append ) THEN
   j = mem%nkey + 1
   k = nreadkey + mem%nkey
   mem%nkey = k
 ELSE
   j = 1
   k = nreadkey
   mem%nkey = k
 ENDIF
 mem%geo  = outgeo


 DO i=j,k
   mem%key(i) = readkey(i+1-j)
   mem%key(i)%pos = i
 ENDDO
 DO i=1,k
   txt = mem%key(i)%faname // '>'
   CALL print_grib_api_key(txt,mem%key(i))
 ENDDO

 IF ( append ) THEN

   ! In append mode we have to keep track in which
   ! field line we havet stored the field
   ! this is done in the kl index
   ! Check mread to find how it's used

   IF ( .NOT. ASSOCIATED(mem%fl) ) THEN
     mem%ml = maxfl
     ALLOCATE(mem%fl(mem%ml))
   ENDIF
   mem%nl = mem%nl+1 
   ALLOCATE(mem%fl(mem%nl)%fld(mem%geo%nlon,mem%geo%nlat,nreadkey))
   mem%fl(mem%nl)%ks = j
   mem%fl(mem%nl)%ke = k
   mem%fl(mem%nl)%fld(:,:,:) = allfld (:,:,:)
   mem%kl(j:k) = mem%nl
 ELSE
   ALLOCATE(mem%fld(mem%geo%nlon,mem%geo%nlat,mem%nkey))
   mem%fld(:,:,j:k) = allfld (:,:,:)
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

 WRITE(6,*)'Store data in memory for further processing'

 NULLIFY(mem)
 RETURN

END SUBROUTINE output_2_memory
