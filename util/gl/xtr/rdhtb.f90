SUBROUTINE rdhtb(unit,n_dim,n_l,stnr_l,lat_l,lon_l,height_l)
 !
 IMPLICIT NONE
 !
 INTEGER, INTENT(IN)  :: unit
 INTEGER, INTENT(IN)  :: n_dim

 INTEGER, INTENT(OUT) :: n_l
 INTEGER, INTENT(OUT) :: stnr_l(n_dim)
 REAL, INTENT(OUT)    :: lat_l(n_dim)
 REAL, INTENT(OUT)    :: lon_l(n_dim)
 REAL, INTENT(OUT)    :: height_l(n_dim)

 INTEGER            :: lstat
 CHARACTER(LEN=100) :: line

 !
 OPEN(unit,FILE='htb.list',FORM='formatted',STATUS='old')

 n_l = 1
 lstat = 0
 DO WHILE ( lstat == 0 )

    READ(unit,'(A)',IOSTAT=lstat) line

    IF ( lstat == 0 ) THEN
       READ(line,*) stnr_l(n_l), &
                    lat_l(n_l),  &
                    lon_l(n_l),  &
                    height_l(n_l)
       n_l = n_l + 1    
    END IF

 END DO

 n_l = n_l - 1    

 CLOSE(unit)

 RETURN

END SUBROUTINE rdhtb
