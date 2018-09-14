SUBROUTINE FILTER_GPSSOL(kmodel,nmaxs,ns,statids,lats,lons,alts,dts, &
    nmax,n,statid,hhmmss,tslot,timediff,lat,lon,alt,dt,obsvalue, &
    nobs,mask,ll_timediff)
  USE parkind1, ONLY:JPRB,JPIM
  implicit none

  ! I/O variables
  integer(KIND=JPIM), intent(in)   :: kmodel,nmax,nmaxs,n,ns
  character(len=8),  dimension(nmaxs),intent(in) :: statids
  character(len=8),  dimension(nmax), intent(in) :: statid
  real(KIND=JPRB),   dimension(nmaxs),intent(in) :: lats,lons,alts,dts
  real(KIND=JPRB),   dimension(nmax), intent(in) :: lat,lon,alt,dt,obsvalue
  integer(KIND=JPIM),dimension(nmax), intent(in) :: hhmmss,tslot,timediff
  integer(KIND=JPIM), dimension(nmaxs,7), intent(out) :: nobs
  integer(KIND=JPIM), dimension(nmaxs,7,12), intent(out) :: mask
  logical,           intent(in) :: ll_timediff
  ! flag ll_timediff indicates the observation with the smallest time 
  ! difference with respect to model timeslot central time has to be retained

  ! local variables
  integer(KIND=JPIM) :: i,j,k,l,m,nobstot,hh0,mn0
  character(len=8)   :: statid0
  character(len=4)   :: cent0
  real(KIND=JPRB)    :: timecov,timewindowlength
  integer(KIND=JPIM), dimension(1:nmaxs) :: mintimediff

  IF (kmodel == 2) THEN ! 3-hour AROME
     timewindowlength=180.
  ELSE IF (kmodel == 1) THEN ! 6-hour ALADIN
     timewindowlength=360.
  ELSE ! 6-hour ARPEGE
     timewindowlength=360.
  ENDIF

  nobs(:,:)=0
  k=0
  loopobs: DO i=1,n
    ! find whether the station is in the list
    l=-1
    DO j=1,ns
      IF (statid(i) == statids(j)) l=j
    ENDDO
    IF (l == -1) GOTO 200
    statid0=statid(i)
    cent0=statid0(5:8)
    mn0=INT(hhmmss(i)/100)
    hh0=INT(hhmmss(i)/10000)
    mn0=mn0-hh0*100
    ! check that lat,lon,dt is the same as that specified in the list
    ! check that alt        is the same as that specified in the list (for 
    !         all centers EXCEPT ACR)
    ! check that minutes are either 00,15,30,or 45 for METO SGN_ SGN1 ASI_
    ! check that data are NOT at 59 minutes
!    IF (abs(lat(i)-lats(l)) > 0.1 .or. abs(lon(i)-lons(l)) > 0.1 .or. &
!      & (cent0 /= 'ACR_' .and. abs(alt(i)-alts(l)) > 0.5) .or. &
!      & ((cent0=='METO'.or.cent0=='SGN_'.or.cent0=='SGN1'.or.cent0=='ASI_').and. &
!      &  (mn0/=0.and.mn0/=15.and.mn0/=30.and.mn0/=45)) .or. &
!      & mn0==59 .or. &
!      & dt(i) /= dts(l)) GOTO 200
    ! check obsvalue physically possible and tslot defined
    IF (obsvalue(i) < 1.8 .or. obsvalue(i) > 3. .or. tslot(i) == -1 .or. &
      & timediff(i) == -1) GOTO 200
    ! add observation into mask
    IF (.not.(ll_timediff)) THEN 
      m=tslot(i)
      nobs(l,m)=nobs(l,m)+1
      mask(l,m,nobs(l,m))=i
    ELSE
      m=4
      IF (nobs(l,m) == 0) THEN
        nobs(l,m)=nobs(l,m)+1
        mask(l,m,nobs(l,m))=i
        mintimediff(l)=timediff(i)
      ELSE
        IF (timediff(i) < mintimediff(l)) THEN
          mask(l,m,nobs(l,m))=i
          mintimediff(l)=timediff(i)
        ENDIF
      ENDIF
    ENDIF
200  k=k+1
  ENDDO loopobs

  print *,'filter_gpssol: Result of filtering operation:',ns,'stations'
  print '(A)','STATCENT | nb obs per timeslot | time coverage | timeslots covered'
  DO j=1,ns
    nobstot=SUM(nobs(j,:))
    timecov=FLOAT(nobstot)*dts(j)
    IF (SUM(nobs(j,:)) /= 0) THEN
       print '(A8," |",7I3,"|",1X,I12,"% |",I12,"%")', &
       statids(j),nobs(j,:),INT(timecov/timewindowlength*100.), &
       INT(REAL(SUM((/1,1,1,1,1,1,1/),(nobs(j,1:7) > 0)))/7.*100.)
    ELSE
      print '(A8,1X,A6)',statids(j),'no obs'
    ENDIF
  ENDDO
  print '(A,I5)','TOTAL NUMBER OF OBSERVATIONS SELECTED: ',SUM(nobs(:,:))

END SUBROUTINE FILTER_GPSSOL
