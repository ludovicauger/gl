SUBROUTINE rdhtbdata(unit,unit2,n_dim,n_l,lat_l,lon_l, &
                     tt_l,ps_l,rh_l,rr_l)
 !
 USE glkind, ONLY: jpim,jprb
 IMPLICIT NONE
 !
 INTEGER(KIND=jpim), INTENT(IN)  :: unit
 INTEGER(KIND=jpim), INTENT(IN)  :: unit2
 INTEGER(KIND=jpim), INTENT(IN)  :: n_dim
 INTEGER(KIND=jpim), INTENT(IN)  :: n_l
 REAL(KIND=jprb),    INTENT(IN)  :: lat_l(n_dim)
 REAL(KIND=jprb),    INTENT(IN)  :: lon_l(n_dim)

 REAL(KIND=jprb), INTENT(INOUT)  :: tt_l(n_dim)
 REAL(KIND=jprb), INTENT(INOUT)  :: ps_l(n_dim)
 REAL(KIND=jprb), INTENT(INOUT)  :: rh_l(n_dim)
 REAL(KIND=jprb), INTENT(INOUT)  :: rr_l(n_dim)

 LOGICAL            :: lexist, lfound, lnewstation, &
                       linlist
 INTEGER(KIND=jpim)            :: istat,j
 CHARACTER(LEN=100) :: line,parname,firstpar
 CHARACTER(LEN=10)  :: filenam

 REAL(KIND=jprb) :: tt,ps,rh,rr,prev_rr,lat,lon,parvalue,height, &
         lon_old,lat_old
 REAL(KIND=jprb) :: rr_2(n_dim)

 DO j=1,n_l
    rr_2(j)     = -99._jprb
 END DO

 ! Open file1 and file2 (if exists)
 WRITE(filenam,'("fort.",I2)') unit
 INQUIRE(FILE=filenam,EXIST=lexist)
 IF (.NOT.lexist) then
    WRITE(6,*) "FILE ",filenam," DOES NOT EXIST... ABORT"
    CALL ABORT
 END IF

 OPEN(unit,FORM='formatted',STATUS='old')

 WRITE(filenam,'("fort.",I2)') unit2
 INQUIRE(FILE=filenam,EXIST=lexist)
 IF (lexist) THEN
    OPEN(unit2,FORM='formatted',STATUS='old')
 END IF

 ! If file 2 exist, read the precipitation information beforehand
 IF (lexist) THEN

    istat = 0
    lat_old=0._jprb
    lon_old=0._jprb
    lnewstation=.TRUE.
    linlist=.FALSE.
    file2 : DO 
       
       ! Read line from file2
       READ(unit2,'(A)',IOSTAT=istat) line
       IF ( istat == 0 ) THEN
          READ(line,'(1X,A20,2F9.3,2F9.1)') parname,lat,lon,height,parvalue
       ELSE
          EXIT file2
       ENDIF
       
       ! Check if this is a new station
       lnewstation = (lat /= lat_old).OR.(lon /= lon_old) 
       IF (lnewstation) THEN
          lat_old=lat
          lon_old=lon
       ENDIF
       
       ! Check if the station is in the list
       ! and get the proper index value
       IF ( lnewstation ) THEN
          
          j = 0
          linlist=.FALSE.
          DO WHILE ( .NOT.linlist )
             j = j + 1 
             IF (j > n_l ) CYCLE file2
             linlist = ( lat == lat_l(j).AND.lon == lon_l(j) )       
          END DO
          
       ENDIF
       
       ! If ths station is in the list, store the data
       IF (linlist.AND.(TRIM(parname)=="rainamount")) THEN
          rr_2(j) = parvalue             
       ENDIF
    
    END DO file2
 ENDIF

 ! Start reading the actual data file
 istat = 0
 lat_old=0._jprb
 lon_old=0._jprb
 lnewstation=.TRUE.
 linlist=.FALSE.
 extract: DO 

    ! Read line from file1
    READ(unit,'(A)',IOSTAT=istat) line
    IF ( istat == 0 ) THEN
       READ(line,'(1X,A20,2F9.3,2F9.1)') parname,lat,lon,height,parvalue
    ELSE
       EXIT extract
    ENDIF

    ! Check if this is a new station
    lnewstation = (lat /= lat_old).OR.(lon /= lon_old) 
    IF (lnewstation) THEN
      lat_old=lat
      lon_old=lon
    ENDIF

    ! Check if the station is in the list
    ! and get the proper index value
    IF ( lnewstation ) THEN

       j = 0
       linlist=.FALSE.
       DO WHILE ( .NOT.linlist )
          j = j + 1 
          IF (j > n_l ) CYCLE extract
          linlist = ( lat == lat_l(j).AND.lon == lon_l(j) )       
       END DO

    ENDIF

    ! If ths station is in the list, store the data
    IF (linlist) THEN
       IF (TRIM(parname)=="pressure") THEN
          ps_l(j) = parvalue
       ENDIF
       IF (TRIM(parname)=="rainamount") THEN
          IF (lexist.AND.(rr_2(j) > -99.0_jprb)) THEN
             rr_l(j) = MAX(parvalue-rr_2(j),0.0_jprb)
          ENDIF
       ENDIF
       IF (TRIM(parname)=="relativehumidity") THEN
          IF (parvalue > 0.001_jprb ) rh_l(j) = parvalue
       ENDIF
       IF (TRIM(parname)=="temperature") THEN
          tt_l(j) = parvalue + 273.16_jprb
       ENDIF
       
    ENDIF

 END DO extract

 RETURN

END SUBROUTINE rdhtbdata
