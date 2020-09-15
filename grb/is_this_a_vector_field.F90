SUBROUTINE check_vector_buddy(faname,buddy,ind)

  USE glkind, ONLY : jpim

  IMPLICIT NONE

  CHARACTER(LEN=16),  INTENT(IN ) :: faname
  CHARACTER(LEN=16),  INTENT(OUT) :: buddy
  INTEGER(KIND=jpim), INTENT(OUT) :: ind

  INTEGER :: swap(2) = (/2,1/)
  INTEGER :: i,j,jj,k,l,ll
  CHARACTER(LEN=16) :: prefix,suffix
  CHARACTER(LEN=16) :: pairs(7,2)

   pairs = transpose(reshape(                  &
    (/'ZON10M          ','MER10M          ',   &
      'FMU             ','FMV             ',   &
      'VENT.ZONAL      ','VENT.MERIDIEN   ',   &
      'VENT_ZONAL      ','VENT_MERIDIEN   ',   &
      'WIND.U.PHY      ','WIND.V.PHY      ',   &
      'SURFTENS.TURB.ZO','SURFTENS.TURB.ME',   &
      'CLSU.RAF.MOD.XFU','CLSV.RAF.MOD.XFU'/), &
     (/ size(pairs, 2), size(pairs, 1) /)))


  ll=0
   k=0
  SEARCH : DO WHILE( k == 0 .AND. ll <= 10 )
   DO j=1,size(pairs, 2)
    DO i=1,size(pairs, 1)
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

  INTEGER(KIND=jpim) :: i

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

   IF( TRIM(key%shortname) == 'u' .OR.  &
       TRIM(key%shortname) == 'v' ) THEN
     IF ( key%uvrelativetogrid == -1 ) CALL abort
     RETURN

   ENDIF

 ELSEIF( key%pid /= -1 ) THEN

   IF( key%pid == 33 .OR.  &
       key%pid == 34  ) THEN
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
