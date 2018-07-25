SUBROUTINE PROBU(tiw850,wgt,t2m,prob)
  
  USE glkind, ONLY : jprb,jpim

  IMPLICIT NONE

  REAL(kind=jprb), INTENT(in) :: tiw850, wgt, t2m

  REAL(kind=jprb), INTENT(out) :: prob

!     beräkna sannolikhet för underkylt regn. bygger på
!     hirlam prognoser över mesanområdet jan-mars 2001
!     t850,wgt,t2m =850,925 mb resp 2m  temperatur skall vara i c.

  INTEGER(kind=jpim) :: ix,iy

  PARAMETER(ix=9,iy=9)

  INTEGER(kind=jpim) prob2(ix,iy), prob3(ix,iy), tt, tmixlow, t2mlow, kz

  REAL(kind=jprb) :: tmix,t2mv(iy),tmixv(ix),t2mi,redtmix,redt2m,ps(4),psm(2),paso

  DATA tmixv /-17.5_jprb,-12.5_jprb, -8._jprb,  -5._jprb, -3._jprb , -1._jprb , 1._jprb , 3._jprb, 6._jprb/
  DATA t2mv /-17.5_jprb,-12.5_jprb, -8._jprb,  -5._jprb, -3._jprb , -1._jprb , 1._jprb , 3._jprb, 6._jprb/

!     prob2(t2mv,tmixv) för prognoserad t2m,t850 sannolikhetsfördelning 

!         -17.5-12.5 -8  -5  -3  -1   1   3   6  
!             1   2   3   4   5   6   7   8   9
  DATA prob2/ 0  ,0  ,0  ,0  ,0  ,1  ,2 , 2  ,5, &
              0  ,0  ,0  ,0  ,3 ,15 ,20 ,25 ,30, &
              0  ,0  ,1  ,2 ,15 ,35 ,50 ,60 ,60, &
              0  ,0  ,1  ,2 ,10 ,45 ,75 ,75 ,75, &
              0  ,0  ,1  ,1  ,5 ,15 ,35 ,40 ,50, &
              0  ,0  ,1  ,1  ,2  ,5 ,10 ,20 ,30, &
              0  ,0  ,0  ,1  ,1  ,1  ,2  ,3  ,2, &
              0  ,0  ,0  ,0  ,0  ,0  ,1  ,1  ,0, &
              0  ,0  ,0  ,0  ,0  ,0  ,0  ,0  ,0/  

!    prob3(t2mv,tmixv) för observerad t2m,t850 sannolikhetsfördelning 


!         -17.5-12.5 -8  -5  -3  -1   1   3   6  
!             1   2   3   4   5   6   7   8   9
  DATA prob3/ 0  ,0  ,0  ,0  ,0  ,0 ,30 ,50 ,80, &
              0  ,0  ,0  ,0  ,0 ,20 ,50 ,90 ,95, &
              0  ,0  ,0  ,0  ,3 ,35 ,95 ,95 ,95, &
              0  ,0  ,0  ,1  ,9 ,45 ,95 ,95 ,95, &
              0  ,0  ,1  ,1  ,3 ,35 ,95 ,95 ,95, &
              0  ,1  ,2  ,2  ,3 ,20 ,70 ,90 ,90, &
              0  ,0  ,0  ,0  ,0  ,1  ,0  ,1  ,0, &
              0  ,0  ,0  ,0  ,0  ,0  ,0  ,0  ,0, &
              0  ,0  ,0  ,0  ,0  ,0  ,0  ,0  ,0/  

  tmix  = tiw850 - 273.15_jprb 
  t2mi  = t2m - 273.15_jprb

  IF (tmix > 6._jprb)tmix = 6._jprb

  IF (tmix < -17.5_jprb)tmix = -17.5_jprb

  IF (t2mi > 6._jprb)t2mi = 6._jprb
  
  IF (t2mi < -17.5_jprb)t2mi = -17.5_jprb

  tt = 2

  DO 

     IF(t2mv(tt-1) <= tmix .AND. t2mv(tt) >= tmix)THEN

        tmixlow = tt - 1
        redtmix = (tmix-t2mv(tmixlow))/(t2mv(tt)-t2mv(tt-1))
        EXIT

     ENDIF

     tt = tt + 1

  ENDDO

  kz = 2

  DO 

     IF(tmixv(kz-1) <= t2mi .AND. tmixv(kz) >= t2mi)THEN

        t2mlow = kz - 1
        redt2m = (t2mi-tmixv(t2mlow))/(tmixv(kz)-tmixv(kz-1))
        EXIT

     ENDIF

     kz = kz + 1

  ENDDO

!     sannolikhetsfördelning vid prognoserad t2m:

  ps(1) = REAL(prob2(tmixlow,t2mlow))
  ps(2) = REAL(prob2(tmixlow,t2mlow+1))
  ps(3) = REAL(prob2(tmixlow+1,t2mlow))
  ps(4) = REAL(prob2(tmixlow+1,t2mlow+1))
  psm(1) = ps(1)+redt2m*(ps(2)-ps(1))
  psm(2) = ps(3)+redt2m*(ps(4)-ps(3))

  prob = psm(1)+redtmix*(psm(2)-psm(1))

!     sannolikhetsfördelning vid observerad t2m:

  ps(1) = REAL(prob3(tmixlow,t2mlow))
  ps(2) = REAL(prob3(tmixlow,t2mlow+1))
  ps(3) = REAL(prob3(tmixlow+1,t2mlow))
  ps(4) = REAL(prob3(tmixlow+1,t2mlow+1))
  psm(1) = ps(1)+redt2m*(ps(2)-ps(1))
  psm(2) = ps(3)+redt2m*(ps(4)-ps(3))

  paso = psm(1)+redtmix*(psm(2)-psm(1))

!     sannolikhetsfördelning vid sammanvägning med viktfaktorn wgt:

  prob = wgt*paso + (1._jprb-wgt)*prob

  RETURN

END SUBROUTINE PROBU
