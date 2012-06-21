  SUBROUTINE PRED_CONV(pred,NX,temp,hum,T_skin)

  IMPLICIT NONE

! temp - 40 level temperatures
! hum  - 40 level moistures
! T-skin - model skin temperature

! pred(1) - 1000-300 thickness
! pred(2) - 200-50 thickness
! pred(3) - T_skin
! pred(4) - total column precipitable water

  INTEGER, PARAMETER :: JPRTLEV = 40

  REAL, PARAMETER :: Kth = 287.0597*0.5/9.806650
  REAL, PARAMETER :: Kpc = 100.0*0.5/9.806650

  INTEGER, INTENT(IN)  :: NX
  REAL, INTENT(IN)     :: temp(JPRTLEV), hum(JPRTLEV), T_skin
  REAL, INTENT(OUT)    :: pred(NX)

  REAL :: tv(JPRTLEV)

  LOGICAL, SAVE :: FIRST = .TRUE.

  REAL :: PLEVS(JPRTLEV) = (/0.1,0.2,0.5,1.0,1.5,2.0,3.0,4.0,5.0,7.0, &
                             10.0,15.0,20.0,25.0,30.0,50.0,60.0,70.0,85.0,100.0, &
                             115.0,135.0,150.0,200.0,250.0,300.0,350.0, &
                             400.0,430.0,475.0,500.0,570.0,620.0,670.0, &
                             700.0,780.0,850.0,920.0,950.0,1000.0/)

  REAL, SAVE :: DLP(JPRTLEV-1), DP(JPRTLEV-1)

  INTEGER :: IST, ILAY, I

! If first time compute log P(i)/P(i-1) and P(i)-P(i-1)
  IF (FIRST) THEN
    DLP(1:JPRTLEV-1) = LOG(PLEVS(2:JPRTLEV)) - LOG(PLEVS(1:JPRTLEV-1))
    DP(1:JPRTLEV-1) = PLEVS(2:JPRTLEV) - PLEVS(1:JPRTLEV-1)
    FIRST = .FALSE.
  ENDIF

! 1.0 Convert all temperatures to virtual temperatures
! ----------------------------------------------------
  tv =  temp/(1.0 - 0.6*hum)

! 2.0 Construct averages for NESDIS thick layers
! ----------------------------------------------

  pred(1) = Kth*SUM((tv(27:40) + tv(26:39))*DLP(26:39))
  pred(2) = Kth*SUM((tv(17:24) + tv(16:23))*DLP(16:23))
  pred(3) = T_skin
  pred(4) = Kpc*SUM((hum(2:40) + hum(1:39))*DP(1:39))

  IF (NX == 5) THEN
!   pred(5) = Kth*SUM((tv(12:16) + tv(11:15))*DLP(11:15))
    pred(5) = Kth*(tv(12) + tv(11))*DLP(11)
  ENDIF

  RETURN
  END SUBROUTINE PRED_CONV
