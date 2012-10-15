SUBROUTINE output_2_memory(allfld,nreadkey,outgeo)
 
 !
 ! Store allfld in memory for later usage
 !
 ! Ulf Andrae, 2012, SMHI
 !

 ! Modules

 USE glkind,   ONLY: jpim,jprb
 USE typez,    ONLY: geometry
 USE griblist, ONLY : glist,mem,clear_gribhead,allocate_gribhead
 USE namelist_control, ONLY : readkey

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim), INTENT(IN) :: nreadkey
 TYPE(geometry),     INTENT(IN) :: outgeo
 REAL(KIND=jprb),    INTENT(IN) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i

 ! ----------------------------------------------------------------

 IF ( mem%allocated) CALL clear_gribhead(mem)
 CALL allocate_gribhead(mem,nreadkey)

 mem%nkey = nreadkey
 mem%geo  = outgeo

 DO i=1,mem%nkey
   mem%key(i) = readkey(i)
   mem%key(i)%pos = i
 ENDDO

 ALLOCATE(mem%fld(mem%geo%nlat,mem%geo%nlon,mem%nkey))
 mem%fld(:,:,:) = allfld (:,:,:)
 
 IF ( ASSOCIATED(glist%ahalf) ) THEN
  ALLOCATE(mem%ahalf(mem%geo%nlev+1), &
           mem%bhalf(mem%geo%nlev+1))
  mem%ahalf = glist%ahalf
  mem%bhalf = glist%bhalf
 ENDIF

 WRITE(6,*)'Store data in memory for further processing'

 RETURN

END SUBROUTINE output_2_memory
