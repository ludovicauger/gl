SUBROUTINE FILTER_GPSSOL(nmaxs,ns,statids,lats,lons,alts,dts, &
    nmax,n,statid,hhmmss,tslot,lat,lon,alt,dt,obsvalue, &
    nobs,mask)
  USE parkind1, ONLY:JPRB,JPIM
  implicit none

  ! I/O variables
  integer(KIND=JPIM), intent(in)   :: nmax,nmaxs,n,ns
  character(len=8),  dimension(nmaxs),intent(in) :: statids
  character(len=8),  dimension(nmax), intent(in) :: statid
  real(KIND=JPRB),   dimension(nmaxs),intent(in) :: lats,lons,alts,dts
  real(KIND=JPRB),   dimension(nmax), intent(in) :: lat,lon,alt,dt,obsvalue
  integer(KIND=JPIM),dimension(nmax), intent(in) :: hhmmss,tslot
  integer(KIND=JPIM), dimension(nmaxs,7), intent(out) :: nobs
  integer(KIND=JPIM), dimension(nmaxs,7,12), intent(out) :: mask

  ! local variables
  integer(KIND=JPIM) :: i,j,k,l,m,nobstot,hh0,mn0
  character(len=8)   :: statid0
  character(len=3)   :: cent0
  real(KIND=JPRB)    :: timecov

  nobs(:,:)=0
  k=0
  loopobs: DO i=1,n
    ! find whether the station is in the list
    l=-1
    DO j=1,ns
      IF (statid(i) .eq. statids(j)) l=j
    ENDDO
    IF (l == -1) GOTO 200
    statid0=statid(i)
    cent0=statid0(6:8)
    mn0=INT(hhmmss(i)/100)
    hh0=INT(hhmmss(i)/10000)
    mn0=mn0-hh0*100
    ! check that lat,lon,dt is the same as that specified in the list
    ! check that alt        is the same as that specified in the list (for 
    !         all centers EXCEPT ACR)
    ! check that minutes are either 00,15,30,or 45 for MET
    IF (abs(lat(i)-lats(l)) .gt. 0.1 .or. abs(lon(i)-lons(l)) .gt. 0.1 .or. &
      & (cent0 .ne. 'ACR' .and. abs(alt(i)-alts(l)) .gt. 0.5) .or. &
      & (cent0 .eq. 'MET' .and. &
      &  (mn0.ne.0.and.mn0.ne.15.and.mn0.ne.30.and.mn0.ne.45)) .or. &
      & dt(i) .ne. dts(l)) GOTO 200
    ! check obsvalue physically possible and tslot defined
    IF (obsvalue(i) < 1.8 .or. obsvalue(i) > 3. .or. tslot(i) == -1) GOTO 200
    ! add observation into mask
    m=tslot(i)
    nobs(l,m)=nobs(l,m)+1
    mask(l,m,nobs(l,m))=i
200  k=k+1
  ENDDO loopobs

  print *,'filter_gpssol: Result of filtering operation:',ns,'stations'
  print '(A)','STAT-CEN | nb obs per timeslot | time coverage | timeslots covered'
  DO j=1,ns
    nobstot=SUM(nobs(j,:))
    timecov=FLOAT(nobstot)*dts(j)
    IF (SUM(nobs(j,:)) .ne. 0) THEN
       print '(A8," |",7I3,"|",1X,I12,"% |",I12,"%")', &
       statids(j),nobs(j,:),INT(timecov/360.*100.), &
       INT(REAL(SUM((/1,1,1,1,1,1,1/),(nobs(j,1:7) .gt. 0)))/7.*100.)
    ELSE
      print '(A8,1X,A6)',statids(j),'no obs'
    ENDIF
  ENDDO
  print *,'TOTAL NUMBER OF OBSERVATIONS SELECTED :',SUM(nobs(:,:))

END SUBROUTINE FILTER_GPSSOL
