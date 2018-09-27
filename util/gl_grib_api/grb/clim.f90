SUBROUTINE CLIM(mm,hh,typ,climt)
  
  USE glkind, ONLY: jpim,jprb

  IMPLICIT NONE

  INTEGER(kind=jpim), INTENT(in) :: mm, hh, typ

  REAL(kind=jprb), INTENT(out) :: climt

  REAL(kind=jprb) :: aa,bb

  IF( typ == 1)THEN

!     underkylt regn ifall regn:  

     aa = SIN((mm + 12._jprb/4._jprb-1._jprb)*3.14_jprb*2._jprb/12._jprb)*0.85_jprb ! max i månad 1

     bb = (1._jprb + SIN((hh+24._jprb/4._jprb-6._jprb)*3.14_jprb*2._jprb/24._jprb))*0.2_jprb ! max i tid 6z

     climt = aa + bb + 0.1_jprb
     climt = MAX(0.0_jprb,climt)
        
  ELSE

!     åska +/- 3 timmar:

     aa = SIN((mm + 12._jprb/4._jprb-7._jprb)*3.14_jprb*2._jprb/12._jprb) ! max i månad 7
     aa = 0.5_jprb*( aa + 1._jprb )
     bb = SIN((hh + 24._jprb/4._jprb-15._jprb)*3.14_jprb*2._jprb/24._jprb) ! max i tid 15z
     bb = 0.5_jprb*( bb + 1._jprb )
     climt = 0.01_jprb + 2.5_jprb*aa**3 + bb*0.01_jprb + (aa**3)*bb*3.75_jprb


  ENDIF

  RETURN

END SUBROUTINE CLIM
