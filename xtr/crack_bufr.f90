SUBROUTINE crack_bufr(print_lev,luse_list,ln75,      &
     filename,year,month,day,hour,minute,second,     &
     synop_win,temp_win,rmisval,                     &
     n_dim_s,smvar,stnr_s,                           &
     n_dim_t,tmvar,stnr_t,nlev_t,nlev_t_max,         &
     pres_t,                                         &
     ch_ind,nn_ind,lc_ind,n7_ind,                    &
     vi_ind,td_ind,tt_ind,ff_ind,                    &
     tth_ind,ffh_ind,                                &
     lc_limit,cb_limit,vi_limit,cb_at_fog,           &
     max_cb,bkp_s,qc_s,                              &
     cvars_s,svars,n_s,                              &
     cvars_t,tvars,n_t,ierror)

 USE glkind, ONLY : jpim,jpib,jprb,jprd
 USE eccodes
 USE konstants, ONLY : gravit,eps

 IMPLICIT NONE

 ! Input and output parameters

 LOGICAL,            INTENT(   IN) :: luse_list,ln75
 CHARACTER(LEN=*),   INTENT(INOUT) :: filename
 INTEGER(KIND=jpim), INTENT(   IN) :: print_lev,              &
                                      year,month,day,hour,    &
                                      minute,second,          &
                                      synop_win,temp_win,     &
                                      n_dim_s,smvar,          &
                                      n_dim_t,nlev_t,tmvar,   &
                                      nlev_t_max,             &
                                      pres_t(nlev_t_max),     &
                                      ch_ind,nn_ind,lc_ind,   &
                                      n7_ind,ff_ind,          &
                                      vi_ind,td_ind,tt_ind,   &
                                      tth_ind,ffh_ind,        &
                                      bkp_s(smvar)
 CHARACTER(LEN=*),   INTENT(   IN) :: cvars_s(smvar,2),cvars_t(tmvar,2)
 REAL(KIND=jprb),    INTENT(   IN) :: rmisval,cb_at_fog, &
                                      vi_limit,lc_limit,cb_limit, &
                                      max_cb,qc_s(smvar,2)
 REAL(KIND=jprd),    INTENT(INOUT) :: svars(0:smvar,n_dim_s)
 REAL(KIND=jprd),    INTENT(INOUT) :: tvars(0:tmvar,nlev_t_max,n_dim_t)
 INTEGER(KIND=jpim), INTENT(INOUT) :: stnr_s(n_dim_s), &
                                      stnr_t(n_dim_t)
 INTEGER(KIND=jpim), INTENT(  OUT) :: n_s,n_t,ierror

 ! Local declarations

 INTEGER(KIND=jpim) :: stnr,blocknumber,stationnumber, &
                       yy,mm,dd,hh,mn,ss,ival,         &
                       dc,dsc,iret,iret_hgt,     &
                       ibufr,i,ii,j,k,td,tt,nlevels

 REAL(KIND=jprd) :: xvars_s(smvar),xvars_t(tmvar),rval,rval2(2)
 REAL(KIND=jprb), ALLOCATABLE :: heights(:)
 REAL(KIND=jprb), ALLOCATABLE :: templevs(:)

 INTEGER(KIND=jpim) ifile


 INTEGER(KIND=jpim) stn_s_ind(1000000),stnr_s_comp(n_dim_s)
 INTEGER(KIND=jpim) stn_t_ind(1000000),stnr_t_comp(n_dim_t)

 INTEGER(KIND=jpib) :: difftime,difftime_s(n_dim_s), &
     difftime_t(nlev_t_max,n_dim_t)
 INTEGER(KIND=jpim) :: odate,otime,cdate,ctime,time_window(0:2)

 INTEGER(KIND=jpib),external :: difdtg

 CHARACTER(LEN=100) :: ctag
 CHARACTER(LEN=  3) :: hid
 CHARACTER(LEN=  5) :: ctmp


!-------------------------------------------------------------------------------

! Initialize constants etc.
 time_window=(/synop_win,synop_win,temp_win/)

 ierror = 0
 n_s = 0
 n_t = 0
 stn_s_ind(:) = 0
 stn_t_ind(:) = 0
 stnr_s_comp = stnr_s
 stnr_t_comp = stnr_t
 svars = CODES_MISSING_DOUBLE
 tvars = CODES_MISSING_DOUBLE

 difftime_s(:)   = int(synop_win + 1_jpim, kind=jpib)
 difftime_t(:,:) = int(temp_win + 1_jpim, kind=jpib)

 cdate = year * 10000 + month * 100 + day
 ctime = hour * 10000 + minute * 100 + second

!-------------------------------------------------------------------------------

 ! Open the BUFR file

 IF ( filename == '#' ) &
 WRITE(filename,'(''ob'',i4,3i2.2)')year,month,day,hour
 WRITE(6,*)'OPEN:',TRIM(filename)

 CALL codes_open_file(ifile,filename,'r',iret)

 IF ( iret /= 0 ) THEN
   WRITE(6,*)' Could not open file:',iret
   ierror = -1
   RETURN
 ENDIF

!-------------------------------------------------------------------------------

! Read BUFR record, return if end of file or reading error

n_s = 0
MESSAGES : DO

  CALL codes_release(ibufr)
  CALL codes_bufr_new_from_file(ifile,ibufr,iret)

  IF ( iret == CODES_END_OF_FILE ) EXIT MESSAGES

  CALL codes_set(ibufr,"skipExtraKeyAttributes",1)
  CALL codes_set(ibufr,"unpack",1)

  ! Extract the correct category
  CALL codes_get(ibufr,'dataCategory',dc)
  CALL codes_get(ibufr,'dataSubCategory',dsc)
  IF ( print_lev > 2 ) WRITE(6,*)'dc,dsc',dc,dsc
  IF ( .NOT. ANY( dc == (/0,1,2/) ) ) CYCLE MESSAGES

  ! WMO block and station number
  CALL codes_get(ibufr,'blockNumber',blockNumber,iret)
  IF ( iret /= 0 .OR. blockNumber == CODES_MISSING_LONG ) CYCLE MESSAGES
  CALL codes_get(ibufr,'stationNumber',stationNumber,iret)
  IF ( iret /= 0 .OR. stationNumber == CODES_MISSING_LONG ) CYCLE MESSAGES
  stnr=1000*blockNumber + stationNumber
    
  ! Time information
  CALL codes_get(ibufr,'localYear',yy,iret)
  IF ( iret /= 0 ) THEN
   CALL codes_get(ibufr,'typicalDate',td)
   CALL codes_get(ibufr,'typicalTime',tt)
   yy = td/10000
   mm = MOD(td/100,100)
   dd = MOD(td,100)
   hh = tt/10000
   mn = MOD(tt/100,100)
   ss = MOD(tt,100)
  ELSE
   CALL codes_get(ibufr,'localYear',yy)
   CALL codes_get(ibufr,'localMonth',mm)
   CALL codes_get(ibufr,'localDay',dd)
   CALL codes_get(ibufr,'localHour',hh)
   CALL codes_get(ibufr,'localMinute',mn,iret)
   IF (iret /= 0 ) mn = 0
   CALL codes_get(ibufr,'localSecond',ss,iret)
   IF (iret /= 0 ) ss = 0
  ENDIF


  odate = yy*10000+mm*100+dd
  otime = hh*10000+mn*100+ss

  difftime =difdtg(odate,otime,cdate,ctime)
  difftime =ABS(difftime)
  IF ( print_lev > 2 ) THEN
    WRITE(6,*)'stnr:',stnr
    WRITE(6,*)'  date,time:',odate,otime,difftime
  ENDIF

  SELECT CASE(dc)

   CASE(0,1)
   !
   ! SYNOP
   !

   IF ( luse_list .AND. ALL( stnr /= stnr_s_comp ) .OR. stnr == 0 ) THEN
     IF ( print_lev > 2 ) WRITE(6,*)' skip:',stnr
     CYCLE MESSAGES
   ENDIF
   IF ( difftime > time_window(dc) ) CYCLE MESSAGES

   IF ( print_lev > 1 ) THEN
    WRITE(6,*)
    WRITE(6,*)'NEW MESSAGE'
    WRITE(6,*)
   ENDIF

   ! Check if we have any measurement height information
   IF ( ALLOCATED(heights) ) DEALLOCATE(heights)
   CALL codes_get(ibufr,'heightOfSensorAboveLocalGroundOrDeckOfMarinePlatform',heights,iret_hgt)

   xvars_s = CODES_MISSING_DOUBLE
   DO i=1,smvar

    IF ( bkp_s(i) < 0 ) CYCLE
    
    CALL codes_get(ibufr,TRIM(cvars_s(i,1)),rval,iret)
    IF ( print_lev > 2 ) WRITE(6,*)TRIM(cvars_s(i,1)),rval,iret
    IF ( iret == 0 ) THEN
      ! Update height information
      IF ( i == tt_ind .AND. rval >= qc_s(i,1) .AND. rval <= qc_s(i,2) ) &
      xvars_s(tth_ind)=2.0_jprd
      IF ( i == ff_ind .AND. rval >= qc_s(i,1) .AND. rval <= qc_s(i,2) ) &
      xvars_s(ffh_ind)=10.0_jprd
    ELSE
     SELECT CASE(bkp_s(i))
      CASE(1)
       CALL codes_get(ibufr,TRIM(cvars_s(i,2)),rval,iret)
      CASE(2)
       IF ( iret_hgt == 0 ) THEN
        DO j=1,SIZE(heights)
         IF ( heights(j) <= 0._jprb .OR. heights(j) > 100._jprb ) CYCLE
         WRITE(ctmp,'(F5.2)')heights(j)
         ctag='/heightOfSensorAboveLocalGroundOrDeckOfMarinePlatform='//TRIM(ADJUSTL(ctmp))//'/'//TRIM(cvars_s(i,2))
         CALL codes_get(ibufr,ctag,rval,iret)
         IF ( print_lev > 2 ) WRITE(6,*)ctag,rval,iret
         IF ( iret == 0 ) THEN
          IF ( i == tt_ind ) xvars_s(tth_ind)=heights(j)
          IF ( i == ff_ind ) xvars_s(ffh_ind)=heights(j)
          EXIT
         ENDIF
        ENDDO
        ! Try without height
        CALL codes_get(ibufr,TRIM(cvars_s(i,2)),rval,iret)
       ENDIF
     END SELECT
    ENDIF
    IF ( iret == 0 .AND. rval /= CODES_MISSING_DOUBLE ) THEN
      IF ( rval >= qc_s(i,1) .AND. rval <= qc_s(i,2) ) &
      xvars_s(i) = rval
    ENDIF
   ENDDO

   IF ( ALL( xvars_s == CODES_MISSING_DOUBLE )) CYCLE MESSAGES

   ! Extract cloud properties
   rval2(:) = CODES_MISSING_DOUBLE
   IDX : DO i=1,9
     WRITE(hid,'(A1,I1,A1)')'#',i,'#'
     ctag = hid//'cloudAmount'
     CALL codes_get(ibufr,TRIM(ctag),rval2(1),iret)
     ctag = hid//'heightOfBaseOfCloud'
     CALL codes_get(ibufr,TRIM(ctag),rval2(2),iret)

     IF ( ALL(rval2 /= CODES_MISSING_DOUBLE) ) THEN
       IF ( rval2(2) < cb_limit ) THEN
        xvars_s(lc_ind) = MAX(rval2(1),xvars_s(lc_ind))
       ENDIF
       IF ( rval2(1) >= lc_limit ) THEN
        xvars_s(ch_ind) = rval2(2)
        xvars_s(lc_ind) = MAX(xvars_s(lc_ind),0._jprd)
        EXIT IDX
       ENDIF
     ENDIF
   ENDDO IDX

   IF (stn_s_ind(stnr) == 0 ) THEN
     n_s = n_s+1
     svars(0 ,n_s)   = stnr
     svars(1:,n_s)   = xvars_s
     stn_s_ind(stnr) = n_s
     stnr_s(n_s)     = stnr
     difftime_s(n_s) = difftime
     IF ( print_lev > 1 ) THEN 
      WRITE(6,*)'Add:',n_s,stnr
      WRITE(6,*)'    ',NINT(svars(0,n_s)),odate,otime,difftime_s(n_s)
      DO i = 1,smvar
         IF ( xvars_s(i) /= CODES_MISSING_DOUBLE ) &
         WRITE(6,'(2X,2(A60,X),en14.4e2)')cvars_s(i,:),svars(i,n_s)
      ENDDO
     ENDIF
   ELSE
    j=stn_s_ind(stnr)
    IF ( print_lev > 1 ) &
    WRITE(6,*)'Update:',NINT(svars(0,j)),odate,otime,difftime,difftime_s(j)
    DO i = 1,smvar
     IF (( difftime < difftime_s(j) .OR. &
         svars(i,j) == CODES_MISSING_DOUBLE ) .AND. &
         xvars_s(i) /= CODES_MISSING_DOUBLE ) THEN
         IF ( print_lev > 1 ) &
         WRITE(6,'(2X,2(A60,X),2en14.4e2)')cvars_s(i,:),svars(i,j),xvars_s(i)
         svars(i,j) = xvars_s(i)
      ENDIF
    ENDDO
    IF ( difftime < difftime_s(j) ) difftime_s(j) = difftime
   ENDIF

   CASE(2)

    !
    ! TEMP
    !

    IF ( luse_list .AND. ALL( stnr /= stnr_t_comp ) .OR. stnr == 0 ) CYCLE MESSAGES
    IF ( difftime > time_window(dc) ) CYCLE MESSAGES

    ! Find number of levels in the message
    CALL codes_get(ibufr,'windSpeed',templevs,iret)
    IF ( iret == 0 ) THEN
      nlevels = size(templevs)
      DEALLOCATE(templevs)
    ELSE
      IF ( print_lev > 1 ) &
      WRITE(6,*)'Could not determine number of levels for station:',stnr
      nlevels = 0
    ENDIF
    IF ( print_lev > 1 ) WRITE(6,*)'TEMP levels:', nlevels

    xvars_t = CODES_MISSING_DOUBLE
    DO i=1,3
     CALL codes_get(ibufr,TRIM(cvars_t(i,1)),rval,iret)
     IF ( print_lev > 3 ) WRITE(6,*)cvars_t(i,1),rval,iret
     IF ( iret == 0 .AND. rval /= CODES_MISSING_DOUBLE ) &
     xvars_t(i) = rval
    ENDDO
    IDXT : DO ii=1,nlevels

     WRITE(hid,'(I3)')ii
     ctag = '#'//TRIM(ADJUSTL(hid))//'#'//TRIM(cvars_t(4,1))
     CALL codes_get(ibufr,TRIM(ctag),ival,iret)
   
     IF ( iret /= 0 .OR. ival == CODES_MISSING_LONG ) CYCLE IDXT
     
     DO j=1,nlev_t 
      IF( pres_t(j) == ival ) THEN
       DO i=4,tmvar
        DO k=1,2
         ctag = '#'//TRIM(ADJUSTL(hid))//'#'//TRIM(cvars_t(i,k))
         CALL codes_get(ibufr,TRIM(ctag),rval,iret)
         IF ( iret == 0 .AND. rval /= CODES_MISSING_DOUBLE ) THEN
          xvars_t(i) = rval
          IF ( cvars_t(i,k) == 'nonCoordinateGeopotentialHeight' ) &
          xvars_t(i) = xvars_t(i) * gravit 
          IF ( print_lev > 2 .AND. k > 1 ) WRITE(6,*)'FALLBACK!'
          IF ( print_lev > 2 ) WRITE(6,*)'   ',ctag,xvars_t(i)
          EXIT
         ENDIF
        ENDDO
       ENDDO
       EXIT
      ENDIF
     ENDDO

     IF ( ALL( xvars_t == CODES_MISSING_DOUBLE ) .OR. j > nlev_t ) CYCLE IDXT

     IF (stn_t_ind(stnr) == 0 ) THEN
      n_t = n_t+1
      tvars(0,1,n_t)  = stnr
      tvars(1:,j,n_t) = xvars_t
      stn_t_ind(stnr) = n_t
      stnr_t(n_t)     = stnr
      difftime_t(j,n_t) = difftime
      IF ( print_lev > 1 ) THEN
       WRITE(6,*)'Add:',stnr,odate,otime
       DO i = 1,tmvar
         IF ( tvars(i,j,n_t) /= CODES_MISSING_DOUBLE ) &
          WRITE(6,'(3X,A60,en14.4e2)')cvars_t(i,1),tvars(i,j,n_t)
       ENDDO
      ENDIF
     ELSE
      k=stn_t_ind(stnr)
      i=4
      tvars(i,j,k) = xvars_t(i)
      IF ( print_lev > 1 ) WRITE(6,*)'Update:',stnr,pres_t(j),difftime,difftime_t(j,k)
      IF ( print_lev > 1 ) WRITE(6,'(3X,A60,en14.4e2)')cvars_t(i,1),tvars(i,j,k)
      DO i = 1,tmvar
        IF (( difftime <= difftime_t(j,k) .OR. &
         tvars(i,j,k) == CODES_MISSING_DOUBLE ) .AND. &
         xvars_t(i)   /= CODES_MISSING_DOUBLE ) THEN
         tvars(i,j,k) = xvars_t(i)
         IF ( difftime < difftime_t(j,k) ) difftime_t(j,k) = difftime
         IF ( print_lev > 1 ) WRITE(6,'(3X,A60,en14.4e2)')cvars_t(i,1),tvars(i,j,k)
        ENDIF
      ENDDO
     ENDIF

    ENDDO IDXT

   END SELECT

 ENDDO MESSAGES

 CALL codes_close_file(ifile)

 ! Some final diagnostics and settings

 ! Fraction to octas and limit to 8/8
 WHERE ( svars(nn_ind,1:n_s) /= CODES_MISSING_DOUBLE ) 
  svars(nn_ind,1:n_s) = MIN(svars(nn_ind,1:n_s),100._jprd)
  svars(nn_ind,1:n_s) = NINT(svars(nn_ind,1:n_s) / 12.5_jprd)
 END WHERE

 ! Defined cloud base in case of fog
 DO j = 1,n_s
    IF ( svars(vi_ind,j) /= CODES_MISSING_DOUBLE .AND. &
         svars(tt_ind,j) /= CODES_MISSING_DOUBLE .AND. &
         svars(td_ind,j) /= CODES_MISSING_DOUBLE ) THEN
     IF ( svars(vi_ind,j) < vi_limit .AND. &
          ABS(svars(tt_ind,j)-svars(td_ind,j)) < eps ) THEN
          svars(ch_ind,j) = cb_at_fog
          svars(lc_ind,j) = CODES_MISSING_DOUBLE
     ENDIF
    ENDIF
 ENDDO

 ! Limit to 8/8
 WHERE ( svars(lc_ind,1:n_s) /= CODES_MISSING_DOUBLE ) &
  svars(lc_ind,1:n_s) = MIN(svars(lc_ind,1:n_s),8._jprd)

 ! Set low cloud = 0 if missing and total cloud cover = 0
 WHERE ( svars(lc_ind,1:n_s) == CODES_MISSING_DOUBLE .AND. &
         svars(nn_ind,1:n_s) /= CODES_MISSING_DOUBLE .AND. &
         svars(nn_ind,1:n_s) < 1._jprd ) &
         svars(lc_ind,1:n_s) = 0._jprd

 ! Set cloud base = max_cb if missing, 
 ! total cloud cover = 0 and max_cb > 0
 IF ( max_cb > 0. ) &
 WHERE ( svars(ch_ind,1:n_s) == CODES_MISSING_DOUBLE .AND. &
         svars(nn_ind,1:n_s) /= CODES_MISSING_DOUBLE .AND. &
         svars(nn_ind,1:n_s) < 1._jprd ) &
         svars(ch_ind,1:n_s) = max_cb

 IF ( ln75 ) THEN
  ! Assume automatic stations seeing clouds up to 7500m for Finland and Sweden:
  ! (May be some very few exceptions)
  svars(n7_ind,1:n_s) = CODES_MISSING_DOUBLE
  WHERE(svars(0 ,1:n_s) > 2000 .AND. svars(0 ,1:n_s) < 3000) 
    svars(n7_ind,1:n_s) = svars(nn_ind,1:n_s)
    ! Avoid verifying total cloud cover against aut. station seeing only up to 7.5 km
    svars(nn_ind,1:n_s) = CODES_MISSING_DOUBLE 
  END WHERE
 ENDIF

 ! Remove unrealistic 1000hPa geopotential from TEMP
 DO j = 1,nlev_t
    IF ( .NOT. pres_t(j) == 100000 ) CYCLE
    WHERE ( tvars(5,j,:) >  gravit*300._jprd ) tvars(5,j,:) = CODES_MISSING_DOUBLE
    EXIT
 ENDDO

 !
 ! Set position and station height 
 ! to the one in the lowermost pressure level found
 !
 DO k = 1,n_t
  DO j = 2,nlev_t
   DO i = 1,3
     IF (tvars(i,1,k) == CODES_MISSING_DOUBLE .AND. &
         tvars(i,j,k) /= CODES_MISSING_DOUBLE ) &
         tvars(i,1,k) = tvars(i,j,k)
   ENDDO
   IF ( ALL(tvars(1:3,1,k) /= CODES_MISSING_DOUBLE) ) EXIT
  ENDDO
 ENDDO

 IF ( print_lev > 1 ) THEN
 DO j = 1,n_s
    WRITE(6,*)'Info:',NINT(svars(0,j)),difftime_s(j)
    DO i = 1,smvar
     IF ( svars(i,j) /= CODES_MISSING_DOUBLE ) THEN
         WRITE(6,'(2X,2(A60,X),en14.4e2)')cvars_s(i,:),svars(i,j)
     ENDIF
    ENDDO
 ENDDO
 ENDIF

 IF ( print_lev > 1 ) THEN
 DO k = 1,n_t
   WRITE(6,*)'Info:',NINT(tvars(0,1,k))
   j=1
   DO i = 1,3
     IF ( tvars(i,j,k) /= CODES_MISSING_DOUBLE ) THEN
         WRITE(6,'(2X,A60,en14.4e2)')cvars_t(i,1),tvars(i,j,k)
     ENDIF
   ENDDO
   DO j = 1,nlev_t
    WRITE(6,'(1X,A60,en14.4e2,I6)')cvars_t(4,1),tvars(4,j,k),difftime_t(j,k)
    DO i = 5,tmvar
     IF ( tvars(i,j,k) /= CODES_MISSING_DOUBLE ) THEN
         WRITE(6,'(2X,A60,en14.4e2)')cvars_t(i,1),tvars(i,j,k)
     ENDIF
    ENDDO
   ENDDO
 ENDDO
 ENDIF

 ! Change missing indicator
 WHERE( svars == CODES_MISSING_DOUBLE ) svars = rmisval
 WHERE( tvars == CODES_MISSING_DOUBLE ) tvars = rmisval

 RETURN

END SUBROUTINE crack_bufr

