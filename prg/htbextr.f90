PROGRAM htbextr
 !
 !     Extract data from Helsinki Testbed
 !     for verification
 !    
 !     Input: Pre-parsed ascii output from Helsinki Testbed database. 
 !     Output: Observation file for "verobs"
 !
 !     Sami Niemela, FMI, 2006
 !
 !

 USE glkind, ONLY: jpim,jprb
 IMPLICIT NONE

 !
 !     arrays for HTB data
 !
 INTEGER(KIND=jpim) :: n_s, n_stations, lun, lun2, j

 INTEGER(KIND=jpim), PARAMETER :: n_dim_s=5000

 INTEGER(KIND=jpim) :: stnr_s(n_dim_s)
 REAL(KIND=jprb)    :: lat_s(n_dim_s),lon_s(n_dim_s), &
            height_s(n_dim_s)


 REAL(KIND=jprb)    :: ntotal_s(n_dim_s), dd_s(n_dim_s), &
            ff_s(n_dim_s), tt_s(n_dim_s),     &
            rh_s(n_dim_s), pmsl_s(n_dim_s),   &
            rr_s(n_dim_s), qq_s(n_dim_s),     &
            ps_s(n_dim_s), vis_s(n_dim_s),    &
            td_s(n_dim_s)

 REAL(KIND=jprb)    :: tt_tmp(n_dim_s), ps_tmp(n_dim_s), &
            rh_tmp(n_dim_s), fis_tmp(n_dim_s)

 REAL(KIND=jprb)    :: t_dummy(n_dim_s,1)   

 CHARACTER(LEN=50) :: filnam

 LOGICAL :: lmissing(n_dim_s)
          
 !-------------------------------------------------------------------------------
 !
 !     Namelist
 !

 LOGICAL            :: lnamex  = .false.
 CHARACTER(LEN=20)  :: htbname = 'htbextr.dat'

 CHARACTER(LEN=12)  :: cdate = 'YYYYMMDDHHLL'

 NAMELIST /namhtb/ cdate

 INQUIRE(file=htbname,exist=lnamex)
 !
 IF (lnamex) THEN
    OPEN(3,file=htbname)
    READ(3,namhtb)
    WRITE(6,namhtb)
    CLOSE(3)
 ENDIF

 !-------------------------------------------------------------------------------
 !
 !     Initialization of saturation pressure tables
 !
 CALL tabdef

 !-------------------------------------------------------------------------------
 !
 ! read Helsinki Testbed station list
 !
 lun = 20
 !
 CALL rdhtb(lun,n_dim_s,n_s,stnr_s,lat_s,lon_s,height_s)
  
 WRITE(6,*)'DONE READING HTB'

 !-------------------------------------------------------------------------------
 !
 !     Set output array to missing value indicator
 !
 DO j=1,n_s
    ntotal_s(j)     = -99._jprb
    dd_s(j)         = -99._jprb
    ff_s(j)         = -99._jprb
    tt_s(j)         = -99._jprb
    rh_s(j)         = -99._jprb
    qq_s(j)         = -99._jprb
    pmsl_s(j)       = -99._jprb
    ps_s(j)         = -99._jprb
    rr_s(j)         = -99._jprb
    td_s(j)         = -99._jprb
    vis_s(j)         = -99._jprb
    lmissing(j) =.FALSE.
 END DO

 !-------------------------------------------------------------------------------
 !
 !     Read HTB data file (ascii)
 !

 lun  = 10
 lun2 = 11

 CALL rdhtbdata(lun,lun2,n_dim_s,n_s,lat_s,lon_s,     &
                tt_s,ps_s,rh_s,rr_s)

 !-------------------------------------------------------------------------------
 !
 !     Calculate specific humidity
 !
 
 tt_tmp=tt_s
 ps_tmp=ps_s*100._jprb
 rh_tmp=rh_s/100._jprb
 ! Deal the missing values
 WHERE (tt_tmp < 0._jprb) tt_tmp=273.16_jprb 
 WHERE (ps_tmp < 0._jprb) ps_tmp=101325 
 WHERE (rh_tmp < 0._jprb) rh_tmp=0.5_jprb 
 
 CALL rh2m_to_q2m(tt_tmp,qq_s,ps_tmp,rh_tmp,n_dim_s,1)

 ! Set the missing qq values
 DO j=1, n_s
    IF( (tt_s(j) < 0._jprb) .OR. (rh_s(j) < 0._jprb) .OR. (ps_s(j) < 0._jprb) ) qq_s(j)=-99.0_jprb
 END DO

 !-------------------------------------------------------------------------------
 !
 !     Calculate mean sea level pressure
 !

 DO j=1, n_dim_s
    fis_tmp(j) = height_s(j)*9.80665_jprb
 END DO
 
 CALL pmslcom(ps_tmp,fis_tmp,t_dummy,tt_tmp,pmsl_s,n_dim_s,1,1)

 ! Rescale and set the missing pmsl values
 DO j=1, n_s
    pmsl_s(j) = pmsl_s(j)/100._jprb
    IF( (tt_s(j) < 0._jprb) .OR. (ps_s(j) < 0._jprb) ) pmsl_s(j)=-99.0_jprb
 END DO

 !-------------------------------------------------------------------------------
 !
 !     Check if the station have data at all
 !

 n_stations=n_s
 DO j=1,n_s
    lmissing(j)=(ntotal_s(j) <= -99.0_jprb).AND.(dd_s(j) <= -99.0_jprb).AND. &
                    (ff_s(j) <= -99.0_jprb).AND.(tt_s(j) <= -99.0_jprb).AND.     &
                    (rh_s(j) <= -99.0_jprb).AND.(pmsl_s(j) <= -99.0_jprb).AND.   &
                    (vis_s(j) <= -99.0_jprb).AND.(td_s(j) <= -99.0_jprb).AND.   &
                    (rr_s(j) <= -99.0_jprb).AND.(qq_s(j) <= -99.0_jprb)

    IF (lmissing(j)) n_stations = n_stations - 1 
    
 END DO

 !-------------------------------------------------------------------------------
 !
 !     Write the output file
 !

 filnam = ' '
 filnam = 'vhtb'//TRIM(cdate)
 
 WRITE(6,*)'OUTPUT TO:',TRIM(filnam)

 OPEN(16,file=filnam,form='formatted',status='unknown') 

 WRITE(16,'(1x,3I6)') n_stations,0,1
 WRITE(16,*) 11

999 FORMAT(1x,i5.5,2F8.3,F8.1,F5.0,F5.0,F6.1,F6.1,F6.1,F7.1,f8.2, &
           en13.3e2,F8.0,F6.1)

 DO j=1, n_s
    IF (.NOT.lmissing(j)) THEN
       WRITE(16,999)  &
            stnr_s(j),lat_s(j),lon_s(j), &
            height_s(j), &
            ntotal_s(j), &
            dd_s(j), &
            ff_s(j), &
            tt_s(j), &
            rh_s(j), &
            pmsl_s(j), &
            rr_s(j), &
            qq_s(j), &
            vis_s(j), &
            td_s(j)
    END IF
 END DO
 
 CLOSE(16)

END PROGRAM htbextr
