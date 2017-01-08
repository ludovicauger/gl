SUBROUTINE output_2_memory(allfld,nreadkey,outgeo)
 
 !
 ! Store allfld in memory for later usage
 !
 ! Ulf Andrae, 2012,2013, SMHI
 !

 ! Modules

 USE glkind,   ONLY: jpim,jprb
 USE typez,    ONLY: geometry
 USE griblist, ONLY : glist,mem,clear_gribhead, &
                      allocate_gribhead,maxkey, &
                      print_gribkey,maxkey
 USE namelist_control, ONLY : readkey,output_type,& 
                              maxfl,printlev

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim), INTENT(IN) :: nreadkey
 TYPE(geometry),     INTENT(IN) :: outgeo
 REAL(KIND=jprb),    INTENT(IN) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,j,k
 LOGICAL :: append
 CHARACTER(LEN=20) :: txt

 ! ----------------------------------------------------------------
 
 append = ( output_type == 'APPEND' )

 ! Re-allocated memory header if we are not in append mode
 IF (mem%allocated) THEN
   IF (.NOT. append) THEN
     CALL clear_gribhead(mem)
     CALL allocate_gribhead(mem,nreadkey)
   ENDIF
 ELSE
   IF ( append ) THEN
    i = maxkey
   ELSE
    i = nreadkey
   ENDIF
   CALL allocate_gribhead(mem,i)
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
 IF ( printlev > 0 ) THEN
  DO i=1,k
   txt = mem%key(i)%name // '>'
   CALL print_gribkey(txt,mem%key(i))
  ENDDO
 ENDIF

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

 IF ( ASSOCIATED(glist%ahalf) ) THEN
  ALLOCATE(mem%ahalf(mem%geo%nlev+1), &
           mem%bhalf(mem%geo%nlev+1))
  mem%ahalf = glist%ahalf
  mem%bhalf = glist%bhalf
 ENDIF

 IF ( ASSOCIATED(glist%afull) ) THEN
  ALLOCATE(mem%afull(mem%geo%nlev), &
           mem%bfull(mem%geo%nlev))
  mem%afull = glist%afull
  mem%bfull = glist%bfull
 ENDIF


 WRITE(6,*)'Store data in memory for further processing'

 RETURN

END SUBROUTINE output_2_memory
