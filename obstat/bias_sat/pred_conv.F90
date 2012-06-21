  SUBROUTINE PRED_CONV(pred,NX,temp,hum,T_skin)

  

IMPLICIT NONE

! temp - 43 level temperatures
! hum  - 43 level moistures
! T-skin - model skin temperature

! pred(1) - 1000-300 thickness 43 1005.43-521.46 thickness
! pred(2) - 200-50 thickness   43  194.36-56.73  thickness
! pred(3) - T_skin
! pred(4) - total column precipitable water
! pred(5) - 10 -2 thickness    43  10.37-2.61 thickness
! pred(6) - 50 -10thickness    43  45.29-10.37 thickness

  INTEGER, PARAMETER :: JPRTLEV = 43

  REAL, PARAMETER :: Kth = 287.0597*0.5/9.806650
  REAL, PARAMETER :: Kpc = 100.0*0.5/9.806650

  INTEGER, INTENT(IN)  :: NX
  REAL, INTENT(IN)     :: temp(JPRTLEV), hum(JPRTLEV), T_skin
  REAL, INTENT(OUT)    :: pred(NX)

  REAL :: tv(JPRTLEV)

  LOGICAL, SAVE :: FIRST = .TRUE.

  REAL :: PLEVS(JPRTLEV) =  (/ 0.10,    0.29,    0.69,   1.42,    2.61, &
                                            4.41,    6.95,   10.37,  14.81,   20.40, &
                                           27.26,   35.51,   45.29,  56.73,   69.97, &
                                           85.18,  102.05,  122.04, 143.84,  167.95, &
                                          194.36,  222.94,  253.71, 286.60,  321.50, &
                                          358.28,  396.81,  436.95, 478.54,  521.46, &
                                          565.54,  610.60,  656.43, 702.73,  749.12, &
                                          795.09,  839.95,  882.80, 922.46,  957.44, &
                                          985.88, 1005.43, 1013.25 /)

 ! old 40 levels

 !REAL :: PLEVS(JPRTLEV) = (/0.1,0.2,0.5,1.0,1.5,2.0,3.0,4.0,5.0,7.0, &
 !                           10.0,15.0,20.0,25.0,30.0,50.0,60.0,70.0,85.0,100.0, &
 !                           115.0,135.0,150.0,200.0,250.0,300.0,350.0, &
 !                           400.0,430.0,475.0,500.0,570.0,620.0,670.0, &
 !                           700.0,780.0,850.0,920.0,950.0,1000.0/)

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
! print * , 'in PRED_CONV '
! do i=1,43
! print * , i,tv(i)
! enddo
! if(i .ne. 100)stop ' PRED_CONV '

  pred(1) = Kth*SUM((tv(26:42) + tv(25:41))*DLP(25:41))
  pred(2) = Kth*SUM((tv(14:21) + tv(13:20))*DLP(13:20))
  pred(3) = T_skin
  pred(4) = Kpc*SUM((hum(2:43) + hum(1:42))*DP(1:42))
  IF (NX == 6) THEN

   pred(5) = Kth*SUM((tv(5:8)  + tv(4:7))*DLP(4:7))
   pred(6) = Kth*SUM((tv(8:13)  + tv(7:12))*DLP(7:12))

  ENDIF

  RETURN
  END SUBROUTINE PRED_CONV
