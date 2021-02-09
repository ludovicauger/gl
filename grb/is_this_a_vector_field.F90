SUBROUTINE check_vector_buddy(faname,buddy,ind)

  USE glkind, ONLY : jpim

  IMPLICIT NONE

  INTEGER(KIND=jpim), PARAMETER :: swap(2) = (/2,1/)

  CHARACTER(LEN=*),   INTENT(IN ) :: faname
  CHARACTER(LEN=*),   INTENT(OUT) :: buddy
  INTEGER(KIND=jpim), INTENT(OUT) :: ind

  INTEGER(KIND=jpim) :: i,j,jj,k,l,ll
  CHARACTER(LEN=16) :: prefix,suffix
  CHARACTER(LEN=16) :: pairs(7,2)

   pairs = TRANSPOSE(RESHAPE(                  &
    (/'ZON10M          ','MER10M          ',   &
      'FMU             ','FMV             ',   &
      'VENT.ZONAL      ','VENT.MERIDIEN   ',   &
      'VENT_ZONAL      ','VENT_MERIDIEN   ',   &
      'WIND.U.PHY      ','WIND.V.PHY      ',   &
      'SURFTENS.TURB.ZO','SURFTENS.TURB.ME',   &
      'CLSU.RAF.MOD.XFU','CLSV.RAF.MOD.XFU'/), &
     (/ SIZE(pairs, 2), SIZE(pairs, 1) /)))

  ll=0
   k=0
  ind=-1
  SEARCH : DO WHILE( k == 0 .AND. ll <= 10 )
   DO j=1,SIZE(pairs, 2)
    DO i=1,SIZE(pairs, 1)
     l=LEN(TRIM(pairs(i,j)))
     IF ( l-ll < 3 ) CYCLE

     k=INDEX(TRIM(faname),TRIM(pairs(i,j)(1:l-ll)))
     IF ( k > 0 ) THEN
       jj = swap(j)
       prefix = faname(1:k-1)
       suffix = faname(k+l:)
       buddy = TRIM(prefix)//TRIM(pairs(i,jj))//TRIM(suffix)
       ind = j
       EXIT SEARCH
     ENDIF
    ENDDO
   ENDDO
   ll=ll+1
  ENDDO SEARCH

  RETURN 

END SUBROUTINE check_vector_buddy
SUBROUTINE check_vector_buddy_sn(sn,buddy,ind)

  USE glkind, ONLY : jpim

  IMPLICIT NONE

  INTEGER(KIND=jpim), PARAMETER :: swap(2) = (/2,1/)

  CHARACTER(LEN=*),   INTENT(IN ) :: sn
  CHARACTER(LEN=*),   INTENT(OUT) :: buddy
  INTEGER(KIND=jpim), INTENT(OUT) :: ind

  INTEGER(KIND=jpim) :: i,j,jj,k,l,ll
  CHARACTER(LEN=16) :: prefix,suffix
  CHARACTER(LEN=16) :: pairs(3,2)

   pairs = TRANSPOSE(RESHAPE( &
    (/'u   ','v   ',   &
      'ugst','vgst',   &
      'uflx','vflx'/), &
     (/ SIZE(pairs, 2), SIZE(pairs, 1) /)))

  ll=0
   k=0
  ind=-1
  SEARCH : DO WHILE( k == 0 .AND. ll <= 10 )
   DO j=1,SIZE(pairs, 2)
    DO i=1,SIZE(pairs, 1)
     l=LEN(TRIM(pairs(i,j)))
     IF ( l-ll < 1 ) CYCLE

     k=INDEX(TRIM(sn),TRIM(pairs(i,j)(1:l-ll)))
     IF ( k > 0 ) THEN
       jj = swap(j)
       prefix = sn(1:k-1)
       suffix = sn(k+l:)
       buddy = TRIM(prefix)//TRIM(pairs(i,jj))//TRIM(suffix)
       ind = j
       EXIT SEARCH
     ENDIF
    ENDDO
   ENDDO
   ll=ll+1
  ENDDO SEARCH

  RETURN 

END SUBROUTINE check_vector_buddy_sn
SUBROUTINE check_vector_buddy_pid(pid,buddy,ind)

  USE glkind, ONLY : jpim

  IMPLICIT NONE

  INTEGER(KIND=jpim), PARAMETER :: swap(2) = (/2,1/)

  INTEGER(KIND=jpim), INTENT(IN ) :: pid
  INTEGER(KIND=jpim), INTENT(OUT) :: buddy
  INTEGER(KIND=jpim), INTENT(OUT) :: ind

  INTEGER(KIND=jpim) :: i,j,jj,ll
  INTEGER(KIND=jpim) :: pairs(2,2)

  pairs = TRANSPOSE(RESHAPE( &
    (/ 33, 34,   &
      124,125/), &
      (/ SIZE(pairs, 2), SIZE(pairs, 1) /)))

  ll=0
  ind=-1
  SEARCH : DO j=1,SIZE(pairs, 2)
    DO i=1,SIZE(pairs, 1)
     IF ( pid == pairs(i,j) ) THEN
       jj = swap(j)
       buddy = pairs(i,jj)
       ind = j
       EXIT SEARCH
     ENDIF
    ENDDO
  ENDDO SEARCH

  RETURN 

END SUBROUTINE check_vector_buddy_pid
SUBROUTINE is_this_a_vector_field(key)

 ! Set reference system for a vector field

  USE glkind, ONLY : jpim
  USE typez, only : grib_api_key

  IMPLICIT NONE

  CHARACTER(LEN=16), PARAMETER :: &
 
  ! Winds from SURFEX are in geographical components
  geo_oriented_fields(4) = (/'ZON10M','MER10M','FMU   ','FMV   '/), &

  ! Other fields recognized as winds
  grid_oriented_fields(10) = &
   (/'VENT.ZONAL      ', &
     'VENT.MERIDIEN   ', &
     'VENT_ZONAL      ', &
     'VENT_MERIDIEN   ', &
     'WIND.U.PHY      ', &
     'WIND.V.PHY      ', &
     'SURFTENS.TURB.ZO', &
     'SURFTENS.TURB.ME', &
     'CLSU.RAF.MOD.XFU', &
     'CLSV.RAF.MOD.XFU'/)

  TYPE(grib_api_key), INTENT(INOUT) :: key

  INTEGER(KIND=jpim) :: i,ind
  CHARACTER(LEN=20) :: buddy

 !----------------------------------------------------------------------------

 IF ( key%faname /= '#' ) THEN

  DO i=1,SIZE(geo_oriented_fields)
   IF ( INDEX(TRIM(key%faname),TRIM(geo_oriented_fields(i))) > 0 ) THEN
    IF ( key%uvrelativetogrid /= -1 ) RETURN
    key%uvrelativetogrid = 0
    RETURN
   ENDIF
  ENDDO

  DO i=1,SIZE(grid_oriented_fields)
   IF ( INDEX(TRIM(key%faname),TRIM(grid_oriented_fields(i))) > 0 ) THEN
    IF ( key%uvrelativetogrid /= -1 ) RETURN
    key%uvrelativetogrid = 1
    RETURN
   ENDIF
  ENDDO

 ELSEIF( key%shortname /= '#' ) THEN

   CALL check_vector_buddy_sn(key%shortname,buddy,ind)
   IF( ind /= -1 ) THEN
     IF ( key%uvrelativetogrid == -1 ) CALL abort
     RETURN
   ENDIF

 ELSEIF( key%pid /= -1 ) THEN

   IF( key%pid == 033 .OR.  &
       key%pid == 034 .OR.  &
       key%pid == 124 .OR.  &
       key%pid == 125 ) THEN
     IF ( key%uvrelativetogrid == -1 ) CALL abort
     RETURN
   ENDIF
 ELSE

  WRITE(6,*)'Cannot identify field in is_this_a_wind_field'
  CALL print_grib_api_key('',key,.FALSE.)
  CALL abort

 ENDIF

 key%uvrelativetogrid = -1 

 END subroutine is_this_a_vector_field
