SUBROUTINE GET_TSLOT_GPSSOL(dat0,tim0,nmax,n,date,hhmmss,tslot, &
  timediff,tslot_cent)
  USE parkind1, ONLY:JPRB,JPIM
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! History:
  !  Mar2006  Paul Poli, METEO FRANCE    Original code
  !  Jul2006  Paul Poli, METEO FRANCE    Added output timediff
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  implicit none

  ! I/O variables
  integer(KIND=JPIM), intent(in)   :: dat0,tim0,nmax,n
  integer(KIND=JPIM), dimension(nmax), intent(in)  :: date
  integer(KIND=JPIM), dimension(nmax), intent(in)  :: hhmmss
  integer(KIND=JPIM), dimension(nmax), intent(out) :: tslot,timediff
  integer(KIND=JPIM), dimension(7),    intent(out) :: tslot_cent

  ! local variables
  integer(KIND=JPIM), dimension(8) :: tslots_00,tslots_06,tslots_12,tslots_18,&
                                      tslots
  integer(KIND=JPIM) :: i,j,obstime,timecentral

  tslots_00=(/2100,2130,2230,2330,2430,2530,2630,2700/)
  tslots_06=(/300,330,430,530,630,730,830,900/)
  tslots_12=(/900,930,1030,1130,1230,1330,1430,1500/)
  tslots_18=(/1500,1530,1630,1730,1830,1930,2030,2100/)

  if (tim0 .eq. 0) tslots=100*tslots_00
  if (tim0 .eq. 6) tslots=100*tslots_06
  if (tim0 .eq.12) tslots=100*tslots_12
  if (tim0 .eq.18) tslots=100*tslots_18

  if (tim0 .eq. 0) tslot_cent=(/2115,2200,2300,0,100,200,245/)
  if (tim0 .eq. 6) tslot_cent=(/ 315, 400, 500,600,700,800,845/)
  if (tim0 .eq.12) tslot_cent=(/ 915,1000,1100,1200,1300,1400,1445/)
  if (tim0 .eq.18) tslot_cent=(/1515,1600,1700,1800,1900,2000,2045/)
  tslot_cent=tslot_cent*100

  timecentral=tslot_cent(4)
  if (tim0 .eq. 0) timecentral=240000

  !print *,'get_tslots_gpssol: tslots=',tslots

  tslot(1:n)=-1
  timediff(1:n)=-1

  obsloop: DO i=1,n
    IF (date(i) > 20040101 .and. date(i) < 21000000 .and. &
        hhmmss(i) >= 0 .and. hhmmss(i) <= 235959) THEN
      IF (tim0 .eq. 0 .and. hhmmss(i) <= 30000) THEN
        obstime=hhmmss(i)+240000
      ELSE
        obstime=hhmmss(i)
      ENDIF
      IF (obstime >= tslots(1) .and. obstime <= tslots(2)) tslot(i)=1
      timloop: DO j=2,6
        IF (obstime > tslots(j) .and. obstime <= tslots(j+1)) tslot(i)=j
      ENDDO timloop
      IF (obstime > tslots(7) .and. obstime < tslots(8)) tslot(i)=7
      timediff(i)=obstime-timecentral
    ELSE
      tslot(i)=-1
      timediff(i)=-1
    ENDIF
  ENDDO obsloop
  !print *,'get_tslots_gpssol: tslot=',tslot(1:n)
  
END SUBROUTINE GET_TSLOT_GPSSOL
