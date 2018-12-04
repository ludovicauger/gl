MODULE mod_solbas 

use mod_kons, only : jprb 
use mod_greenf, only : VDAr1, VDAr2, VDArr, VDAri, sumRR, difRR, COEF1, COEF2, COEF3, COEF4, ksihat 

implicit none

CONTAINS

FUNCTION msinx(x)

      implicit none

      real(kind=jprb) :: msinx 
      real(kind=jprb), intent(in) :: x

      msinx = x  
      if ( (VDAri**3)/6.0_jprb > epsilon(x) ) msinx=sin(VDAri*x)/VDAri

END FUNCTION msinx

FUNCTION w1(x)
      
      implicit none

      real(kind=jprb) :: w1
      real(kind=jprb), intent(in) :: x

      w1= 2.0_jprb * ( sinh(VDArr*x) * cos(VDAri*x) - VDArr * exp(-VDArr*x) * msinx(x) )

END FUNCTION w1

FUNCTION dw1(x)

      implicit none

      real(kind=jprb) :: dw1
      real(kind=jprb), intent(in) :: x

      dw1= 2.0_jprb * ( VDArr * cosh(VDArr*x) * cos(VDAri*x) - VDAri * sinh(VDArr*x) * sin(VDAri*x) + &
                      VDArr * exp(-VDArr*x) * ( VDArr * msinx(x) - cos(VDAri*x) ) )

END FUNCTION dw1

FUNCTION d2w1(x)

      implicit none

      real(kind=jprb) :: d2w1
      real(kind=jprb), intent(in) :: x

      d2w1= 2.0_jprb * ( ( VDArr**2 - VDAri**2 ) * sinh(VDArr*x) * cos(VDAri*x) - 2.0_jprb*VDArr*VDAri * cosh(VDArr*x) * sin(VDAri*x) + &
                         VDArr**2 * exp(-VDArr*x) * ( 2.0_jprb *  cos(VDAri*x) - ( VDArr - VDAri**2/VDArr ) * msinx(x) ) )

END FUNCTION d2w1

FUNCTION d3w1(x)

      implicit none

      real(kind=jprb) :: d3w1
      real(kind=jprb), intent(in) :: x

      d3w1= 2.0_jprb * ( ( VDArr**3 - 3.0_jprb * VDArr*VDAri**2 ) * cosh(VDArr*x) * cos(VDAri*x) + &
                       ( VDAri**3 - 3.0_jprb * VDAri*VDArr**2 ) * sinh(VDArr*x) * sin(VDAri*x) + &
                         exp(-VDArr*x) * ( ( VDArr*VDAri**2 - 3.0_jprb * VDArr**3 ) * cos(VDAri*x) + &
                                           ( VDArr**4 - 3.0_jprb*(VDAri*VDArr)**2 ) * msinx(x) ) )

END FUNCTION d3w1

FUNCTION pw1(x)

      implicit none

      real(kind=jprb) :: pw1
      real(kind=jprb), intent(in) :: x

      real(kind=jprb) :: c1, c2, c3, c4, c5

      c1=(1.0_jprb + VDArr)/( (1.0_jprb + VDArr)**2 + VDAri**2 )
      c2=VDAri/( (1.0_jprb + VDArr)**2 + VDAri**2 )
      c3=(-1.0_jprb + 3.0_jprb * VDArr)/( (1.0_jprb - VDArr)**2 + VDAri**2 )
      c4=VDAri/( (1.0_jprb - VDArr)**2 + VDAri**2 )
      c5=2.0_jprb*VDArr*(1.0_jprb - VDArr)/( (1.0_jprb - VDArr)**2 + VDAri**2 )

      pw1= exp(VDArr*x) * ( c1 * cos(VDAri*x) + c2 * sin(VDAri*x) ) + exp(-VDArr*x) * ( c3 * cos(VDAri*x) - c4 * sin(VDAri*x) - c5 * msinx(x) )
 
END FUNCTION pw1


FUNCTION w2(x)

      implicit none

      real(kind=jprb) :: w2
      real(kind=jprb), intent(in) :: x

      w2= 2.0_jprb * sinh(VDArr*x) * sin(VDAri*x) 

END FUNCTION w2

FUNCTION xw2(x)

      implicit none

      real(kind=jprb) :: xw2
      real(kind=jprb), intent(in) :: x

      xw2= 2.0_jprb * VDArr * sinh(VDArr*x) * msinx(x) 

END FUNCTION xw2

FUNCTION dw2(x)

      implicit none

      real(kind=jprb) :: dw2
      real(kind=jprb), intent(in) :: x

      dw2= 2.0_jprb * VDAri * ( VDArr * cosh(VDArr*x) * msinx(x) + sinh(VDArr*x) * cos(VDAri*x) )

END FUNCTION dw2

FUNCTION dxw2(x)

      implicit none

      real(kind=jprb) :: dxw2
      real(kind=jprb), intent(in) :: x

      dxw2= 2.0_jprb * VDArr * ( VDArr * cosh(VDArr*x) * msinx(x) + sinh(VDArr*x) * cos(VDAri*x) ) 

END FUNCTION dxw2

FUNCTION d2w2(x)

      implicit none

      real(kind=jprb) :: d2w2
      real(kind=jprb), intent(in) :: x

      d2w2= 2.0_jprb * VDAri * ( ( VDArr**2 - VDAri**2 ) * sinh(VDArr*x) * msinx(x) + 2.0_jprb * VDArr * cosh(VDArr*x) * cos(VDAri*x) )

END FUNCTION d2w2

FUNCTION d2xw2(x)

      implicit none

      real(kind=jprb) :: d2xw2
      real(kind=jprb), intent(in) :: x

      d2xw2= 2.0_jprb * VDArr * ( ( VDArr**2 - VDAri**2 ) * sinh(VDArr*x) * msinx(x) + 2.0_jprb * VDArr * cosh(VDArr*x) * cos(VDAri*x) ) 

END FUNCTION d2xw2

FUNCTION d3w2(x)

      implicit none

      real(kind=jprb) :: d3w2
      real(kind=jprb), intent(in) :: x

      d3w2= 2.0_jprb * VDAri * ( ( 3.0_jprb*VDArr**2 - VDAri**2 ) * sinh(VDArr*x) * cos(VDAri*x) + &
                               ( VDArr**3 - 3.0_jprb*VDArr*VDAri**2 ) * cosh(VDArr*x) * msinx(x)  )

END FUNCTION d3w2

FUNCTION d3xw2(x)

      implicit none

      real(kind=jprb) :: d3xw2
      real(kind=jprb), intent(in) :: x

      d3xw2= 2.0_jprb * VDArr * ( ( 3.0_jprb*VDArr**2 - VDAri**2 ) * sinh(VDArr*x) * cos(VDAri*x) + & 
                                ( VDArr**3 - 3.0_jprb*VDArr*VDAri**2 ) * cosh(VDArr*x) * msinx(x)  )

END FUNCTION d3xw2

FUNCTION pxw2(x)

      implicit none

      real(kind=jprb) :: pxw2
      real(kind=jprb), intent(in) :: x

      real(kind=jprb) :: c1, c2, c3, c4

      c1=VDArr/( (1.0_jprb + VDArr)**2 + VDAri**2 )
      c2=VDArr*(1.0_jprb + VDArr)/( (1.0_jprb + VDArr)**2 + VDAri**2 )
      c3=VDArr/( (1.0_jprb - VDArr)**2 + VDAri**2 )
      c4=VDArr*(1.0_jprb - VDArr)/( (1.0_jprb - VDArr)**2 + VDAri**2 )

      pxw2= exp(VDArr*x) * ( - c1 * cos(VDAri*x) + c2 * msinx(x) ) + exp(-VDArr*x) * ( c3 * cos(VDAri*x) - c4 * msinx(x) )

END FUNCTION pxw2

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

FUNCTION ffD(x)

      implicit none

      real(kind=jprb) :: ffD
      real(kind=jprb), intent(in) :: x
      real(kind=jprb) :: aux

      aux=-x
      if ( difRR > sqrt(2.0_jprb*epsilon(x)) ) aux=(exp(-difRR*x) - 1.0_jprb)/difRR
      ffD = -1.0_jprb + sumRR * aux 

END FUNCTION ffD

FUNCTION DffD(x)

      implicit none

      real(kind=jprb) :: DffD
      real(kind=jprb), intent(in) :: x
      real(kind=jprb) :: aux

      aux=1.0_jprb - VDAr1 * x
      if ( difRR > sqrt(2.0_jprb*epsilon(x)) ) aux=(VDAr1*exp(-difRR*x) - VDAr2)/difRR
      DffD = VDAr2 -  sumRR * aux

END FUNCTION DffD

FUNCTION D2ffD(x)

      implicit none

      real(kind=jprb) :: D2ffD
      real(kind=jprb), intent(in) :: x
      real(kind=jprb) :: aux

      aux=sumRR - VDAr1**2 * x
      if ( difRR > sqrt(2.0_jprb*epsilon(x)) ) aux=(VDAr1**2 * exp(-difRR*x) - VDAr2**2)/difRR
      D2ffD = -VDAr2**2 +  sumRR * aux

END FUNCTION D2ffD

FUNCTION SffD(x)

      implicit none

      real(kind=jprb) :: SffD
      real(kind=jprb), intent(in) :: x
      real(kind=jprb) :: aux

      aux=-x
      if ( difRR > sqrt(2.0_jprb*epsilon(x)) ) aux=(exp(-difRR*x) - 1.0_jprb)/difRR
      SffD= sumRR * ( 1.0_jprb + ( 1.0_jprb - VDAr2) * aux )/(1.0_jprb - VDAr1) -1.0_jprb

END FUNCTION SffD

FUNCTION ggD(x)

      implicit none

      real(kind=jprb) :: ggD
      real(kind=jprb), intent(in) :: x
      real(kind=jprb) :: aux

      aux=-x
      if ( difRR > sqrt(2.0_jprb*epsilon(x)) ) aux=(exp(-difRR*x) - 1.0_jprb)/difRR
      ggD = 1.0_jprb + sumRR * aux 

END FUNCTION ggD

FUNCTION DggD(x)

      implicit none

      real(kind=jprb) :: DggD
      real(kind=jprb), intent(in) :: x
      real(kind=jprb) :: aux

      aux=-1.0_jprb - VDAr2 * x
      if ( difRR > sqrt(2.0_jprb*epsilon(x)) ) aux=(VDAr2 * exp(-difRR*x) - VDAr1)/difRR
      DggD = VDAr1 + sumRR * aux

END FUNCTION DggD

FUNCTION D2ggD(x)

      implicit none

      real(kind=jprb) :: D2ggD
      real(kind=jprb), intent(in) :: x
      real(kind=jprb) :: aux

      aux=-sumRR - VDAr2**2 * x 
      if ( difRR > sqrt(2.0_jprb*epsilon(x)) ) aux=(VDAr2**2 * exp(-difRR*x) - VDAr1**2)/difRR
      D2ggD = VDAr1**2 + sumRR * aux

END FUNCTION D2ggD

FUNCTION SggD(x)

      implicit none

      real(kind=jprb) :: SggD
      real(kind=jprb), intent(in) :: x
      real(kind=jprb) :: aux

      aux=-x
      if ( difRR > sqrt(2.0_jprb*epsilon(x)) ) aux=(exp(-difRR*x) - 1.0_jprb)/difRR
      SggD= sumRR * ( 1.0_jprb + ( 1.0_jprb + VDAr1) * aux )/(1.0_jprb + VDAr2) + 1.0_jprb

END FUNCTION SggD

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

FUNCTION mexpl(x)

      implicit none

      real(kind=jprb) :: mexpl 
      real(kind=jprb), intent(in) :: x

      mexpl = x
      if ( difRR > sqrt(2.0_jprb*epsilon(x)) ) mexpl=(exp(difRR*x) - 1.0_jprb)/difRR

END FUNCTION mexpl 

FUNCTION fd(x)

      implicit none

      real(kind=jprb) :: fd 
      real(kind=jprb), intent(in) :: x

      fd = 1.0_jprb + 2.0_jprb*VDAr1 * mexpl(x) 

END FUNCTION fd 

FUNCTION Dfd(x)

      implicit none

      real(kind=jprb) :: Dfd
      real(kind=jprb), intent(in) :: x

      Dfd = -2.0_jprb * exp(difRR*x) + 1.0_jprb + 2.0_jprb*VDAr1 * mexpl(x)

END FUNCTION Dfd

FUNCTION D2fd(x)

      implicit none

      real(kind=jprb) :: D2fd
      real(kind=jprb), intent(in) :: x

      D2fd = -2.0_jprb * (sumRR/VDAr1) * exp(difRR*x) + 1.0_jprb + 2.0_jprb*VDAr1 * mexpl(x)

END FUNCTION D2fd

FUNCTION D3fd(x)

      implicit none

      real(kind=jprb) :: D3fd
      real(kind=jprb), intent(in) :: x

      D3fd = -2.0_jprb * (sumRR*VDAr2/VDAr1**2 + 1.0_jprb) * exp(difRR*x) + 1.0_jprb + 2.0_jprb*VDAr1 * mexpl(x)

END FUNCTION D3fd

FUNCTION gd(x)

      implicit none

      real(kind=jprb) :: gd
      real(kind=jprb), intent(in) :: x

      gd = 1.0_jprb - 2.0_jprb*VDAr2 * mexpl(x)

END FUNCTION gd

FUNCTION Dgd(x)

      implicit none

      real(kind=jprb) :: Dgd
      real(kind=jprb), intent(in) :: x

      Dgd = -2.0_jprb * exp(difRR*x) + 1.0_jprb - 2.0_jprb*VDAr2 * mexpl(x)

END FUNCTION Dgd

FUNCTION D2gd(x)

      implicit none

      real(kind=jprb) :: D2gd
      real(kind=jprb), intent(in) :: x

      D2gd = -2.0_jprb * (sumRR/VDAr2) * exp(difRR*x) + 1.0_jprb - 2.0_jprb*VDAr2 * mexpl(x)

END FUNCTION D2gd

FUNCTION D3gd(x)

      implicit none

      real(kind=jprb) :: D3gd
      real(kind=jprb), intent(in) :: x

      D3gd = -2.0_jprb * (sumRR*VDAr1/VDAr2**2 + 1.0_jprb) * exp(difRR*x) + 1.0_jprb - 2.0_jprb*VDAr2 * mexpl(x)

END FUNCTION D3gd

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

FUNCTION s1(x)

      implicit none

      real(kind=jprb) :: s1
      real(kind=jprb), intent(in) :: x

      s1= exp(VDAr1*x) + (sumRR/difRR) * exp(-VDAr1*x) - (2.0_jprb*VDAr1/difRR) * exp(-VDAr2*x)  

END FUNCTION s1

FUNCTION ds1(x)

      implicit none

      real(kind=jprb) :: ds1
      real(kind=jprb), intent(in) :: x

      ds1= VDAr1 * ( exp(VDAr1*x) - (sumRR/difRR) * exp(-VDAr1*x)  + (2.0_jprb*VDAr2/difRR) * exp(-VDAr2*x) )

END FUNCTION ds1

FUNCTION d2s1(x)

      implicit none

      real(kind=jprb) :: d2s1
      real(kind=jprb), intent(in) :: x

      d2s1= VDAr1**2 * ( exp(VDAr1*x) + (sumRR/difRR) * exp(-VDAr1*x) ) - (2.0_jprb*VDAr2**2*VDAr1/difRR) * exp(-VDAr2*x) 

END FUNCTION d2s1

FUNCTION d3s1(x)

      implicit none

      real(kind=jprb) :: d3s1
      real(kind=jprb), intent(in) :: x

      d3s1= VDAr1**3 * ( exp(VDAr1*x) - (sumRR/difRR) * exp(-VDAr1*x) ) + (2.0_jprb*VDAr2**3*VDAr1/difRR) * exp(-VDAr2*x)

END FUNCTION d3s1

FUNCTION s2(x)

      implicit none

      real(kind=jprb) :: s2
      real(kind=jprb), intent(in) :: x

      s2= -(2.0_jprb*VDAr2/sumRR) * exp(VDAr1*x) +  exp(VDAr2*x) - (difRR/sumRR) * exp(-VDAr2*x)

END FUNCTION s2

FUNCTION ds2(x)

      implicit none

      real(kind=jprb) :: ds2
      real(kind=jprb), intent(in) :: x

      ds2= VDAr2 * ( -(2.0_jprb*VDAr1/sumRR) * exp(VDAr1*x) +  exp(VDAr2*x) + (difRR/sumRR) * exp(-VDAr2*x) )

END FUNCTION ds2

FUNCTION d2s2(x)

      implicit none

      real(kind=jprb) :: d2s2
      real(kind=jprb), intent(in) :: x

      d2s2= -(2.0_jprb*VDAr1**2*VDAr2/sumRR) * exp(VDAr1*x) +  VDAr2**2 * ( exp(VDAr2*x) - (difRR/sumRR) * exp(-VDAr2*x) )

END FUNCTION d2s2

FUNCTION d3s2(x)

      implicit none

      real(kind=jprb) :: d3s2
      real(kind=jprb), intent(in) :: x

      d3s2= -(2.0_jprb*VDAr1**3*VDAr2/sumRR) * exp(VDAr1*x) +  VDAr2**3 * ( exp(VDAr2*x) + (difRR/sumRR) * exp(-VDAr2*x) )

END FUNCTION d3s2

!!!!!!!!!!!!!!!!!

FUNCTION D0A(x)

      implicit none

      real(kind=jprb) :: D0A 
      real(kind=jprb), intent(in) :: x


      D0A = COEF1 * (          exp(VDAr1*(x-ksihat)) + ffD(x) * exp(-VDAr2*x-VDAr1*ksihat) ) + &
            COEF3 * ( ggD(x) * exp(VDAr1*(x-ksihat)) -          exp(-VDAr2*x-VDAr1*ksihat) )

END FUNCTION D0A

FUNCTION D1A(x)

      implicit none

      real(kind=jprb) :: D1A
      real(kind=jprb), intent(in) :: x


      D1A = COEF1 * ( VDAr1   * exp(VDAr1*(x-ksihat)) + DffD(x) * exp(-VDAr2*x-VDAr1*ksihat) ) + &
            COEF3 * ( DggD(x) * exp(VDAr1*(x-ksihat)) + VDAr2   * exp(-VDAr2*x-VDAr1*ksihat) )

END FUNCTION D1A

FUNCTION D2A(x)

      implicit none

      real(kind=jprb) :: D2A
      real(kind=jprb), intent(in) :: x


      D2A = COEF1 * ( VDAr1**2 * exp(VDAr1*(x-ksihat))  + D2ffD(x) * exp(-VDAr2*x-VDAr1*ksihat) ) + &
            COEF3 * ( D2ggD(x) * exp(VDAr1*(x-ksihat))  - VDAr2**2 * exp(-VDAr2*x-VDAr1*ksihat) )

END FUNCTION D2A

FUNCTION I1A(x)

      implicit none

      real(kind=jprb) :: I1A
      real(kind=jprb), intent(in) :: x


      I1A = COEF1 * ( exp(-ksihat*VDAr1+(1.0_jprb+VDAr1)*x)/(1.0_jprb + VDAr1)         + SffD(x) * exp(-VDAr1*ksihat+(1.0_jprb-VDAr2)*x)/(1.0_jprb-VDAr2) ) + &
            COEF3 * ( SggD(x) * exp(-ksihat*VDAr1+(1.0_jprb+VDAr1)*x)/(1.0_jprb+VDAr1) -           exp(-VDAr1*ksihat+(1.0_jprb-VDAr2)*x)/(1.0_jprb-VDAr2) )

END FUNCTION I1A

!!

FUNCTION D0Br(x)

      implicit none

      real(kind=jprb) :: D0Br
      real(kind=jprb), intent(in) :: x


      D0Br = COEF2 * (          exp(VDAr1*(x-ksihat)) + ffD(x) * exp(-VDAr2*x-VDAr1*ksihat) ) + &
             COEF4 * ( ggD(x) * exp(VDAr1*(x-ksihat)) -          exp(-VDAr2*x-VDAr1*ksihat) )

END FUNCTION D0Br

FUNCTION D1Br(x)

      implicit none

      real(kind=jprb) :: D1Br
      real(kind=jprb), intent(in) :: x


      D1Br = COEF2 * ( VDAr1   * exp(VDAr1*(x-ksihat)) + DffD(x) * exp(-VDAr2*x-VDAr1*ksihat) ) + & 
             COEF4 * ( DggD(x) * exp(VDAr1*(x-ksihat)) + VDAr2   * exp(-VDAr2*x-VDAr1*ksihat) ) 

END FUNCTION D1Br

FUNCTION D2Br(x)

      implicit none

      real(kind=jprb) :: D2Br
      real(kind=jprb), intent(in) :: x


      D2Br = COEF2 * ( VDAr1**2 * exp(VDAr1*(x-ksihat))  + D2ffD(x) * exp(-VDAr2*x-VDAr1*ksihat) ) + &
             COEF4 * ( D2ggD(x) * exp(VDAr1*(x-ksihat))  - VDAr2**2 * exp(-VDAr2*x-VDAr1*ksihat) )

END FUNCTION D2Br

FUNCTION I1Br(x)

      implicit none

      real(kind=jprb) :: I1Br
      real(kind=jprb), intent(in) :: x


      I1Br= COEF2 * ( exp(-ksihat*VDAr1+(1.0_jprb+VDAr1)*x)/(1.0_jprb + VDAr1)         + SffD(x) * exp(-VDAr1*ksihat+(1.0_jprb-VDAr2)*x)/(1.0_jprb-VDAr2) ) + &
            COEF4 * ( SggD(x) * exp(-ksihat*VDAr1+(1.0_jprb+VDAr1)*x)/(1.0_jprb+VDAr1) -           exp(-VDAr1*ksihat+(1.0_jprb-VDAr2)*x)/(1.0_jprb-VDAr2) )

END FUNCTION I1Br

!

FUNCTION D0D_dot(x)

      implicit none

      real(kind=jprb) :: D0D_dot, arg 
      real(kind=jprb), intent(in) :: x
   
      arg=x-ksihat 

      D0D_dot = COEF1 * (            exp(VDAr1*(arg-ksihat)) + ffD(arg) * exp(-VDAr1*ksihat-VDAr2*arg) ) + &
                COEF2 * ( ggD(arg) * exp(VDAr1*(arg-ksihat)) -            exp(-VDAr1*ksihat-VDAr2*arg) )

END FUNCTION D0D_dot

FUNCTION D1D_dot(x)

      implicit none

      real(kind=jprb) :: D1D_dot, arg
      real(kind=jprb), intent(in) :: x

      arg=x-ksihat

      D1D_dot = COEF1 * ( VDAr1     * exp(VDAr1*(arg-ksihat)) + DffD(arg) * exp(-VDAr1*ksihat-VDAr2*arg) ) + &
                COEF2 * ( DggD(arg) * exp(VDAr1*(arg-ksihat)) + VDAr2     * exp(-VDAr1*ksihat-VDAr2*arg) )

END FUNCTION D1D_dot

FUNCTION D2D_dot(x)

      implicit none

      real(kind=jprb) :: D2D_dot, arg
      real(kind=jprb), intent(in) :: x

      arg=x-ksihat

      D2D_dot = COEF1 * ( VDAr1**2   * exp(VDAr1*(arg-ksihat)) + D2ffD(arg) * exp(-VDAr1*ksihat-VDAr2*arg) ) + &
                COEF2 * ( D2ggD(arg) * exp(VDAr1*(arg-ksihat)) - VDAr2**2   * exp(-VDAr1*ksihat-VDAr2*arg) )

END FUNCTION D2D_dot

FUNCTION I1D_dot(x)

      implicit none

      real(kind=jprb) :: I1D_dot, arg
      real(kind=jprb), intent(in) :: x

      arg=x-ksihat

      I1D_dot=COEF1 * ( exp(-ksihat*VDAr1+(1.0_jprb+VDAr1)*arg)/(1.0_jprb + VDAr1) + SffD(arg) * exp(-VDAr1*ksihat+(1.0_jprb-VDAr2)*arg)/(1.0_jprb-VDAr2) ) + &
              COEF2 * ( SggD(arg) * exp(-ksihat*VDAr1+(1.0_jprb+VDAr1)*arg)/(1.0_jprb+VDAr1) -   exp(-VDAr1*ksihat+(1.0_jprb-VDAr2)*arg)/(1.0_jprb-VDAr2) )

END FUNCTION I1D_dot

!

FUNCTION D0Er_dot(x)

      implicit none

      real(kind=jprb) :: D0Er_dot, arg
      real(kind=jprb), intent(in) :: x

      arg=x-ksihat

      D0Er_dot = COEF3 * (            exp(VDAr1*(arg-ksihat)) + ffD(arg) * exp(-VDAr1*ksihat-VDAr2*arg) ) + &
                 COEF4 * ( ggD(arg) * exp(VDAr1*(arg-ksihat)) -            exp(-VDAr1*ksihat-VDAr2*arg) )

END FUNCTION D0Er_dot

FUNCTION D1Er_dot(x)

      implicit none

      real(kind=jprb) :: D1Er_dot, arg
      real(kind=jprb), intent(in) :: x

      arg=x-ksihat

      D1Er_dot = COEF3 * ( VDAr1     * exp(VDAr1*(arg-ksihat)) + DffD(arg) * exp(-VDAr1*ksihat-VDAr2*arg) ) + &
                 COEF4 * ( DggD(arg) * exp(VDAr1*(arg-ksihat)) + VDAr2     * exp(-VDAr1*ksihat-VDAr2*arg) )

END FUNCTION D1Er_dot

FUNCTION D2Er_dot(x)

      implicit none

      real(kind=jprb) :: D2Er_dot, arg
      real(kind=jprb), intent(in) :: x

      arg=x-ksihat

      D2Er_dot = COEF3 * ( VDAr1**2   * exp(VDAr1*(arg-ksihat)) + D2ffD(arg) * exp(-VDAr1*ksihat-VDAr2*arg) ) + &
                 COEF4 * ( D2ggD(arg) * exp(VDAr1*(arg-ksihat)) - VDAr2**2   * exp(-VDAr1*ksihat-VDAr2*arg) )

END FUNCTION D2Er_dot

FUNCTION I1Er_dot(x)

      implicit none

      real(kind=jprb) :: I1Er_dot, arg
      real(kind=jprb), intent(in) :: x

      arg=x-ksihat

      I1Er_dot=COEF3 * ( exp(-ksihat*VDAr1+(1.0_jprb+VDAr1)*arg)/(1.0_jprb + VDAr1) + SffD(arg) * exp(-VDAr1*ksihat+(1.0_jprb-VDAr2)*arg)/(1.0_jprb-VDAr2) ) + &
               COEF4 * ( SggD(arg) * exp(-ksihat*VDAr1+(1.0_jprb+VDAr1)*arg)/(1.0_jprb+VDAr1) -   exp(-VDAr1*ksihat+(1.0_jprb-VDAr2)*arg)/(1.0_jprb-VDAr2) )

END FUNCTION I1Er_dot

!

FUNCTION D0GFe(x)

	implicit none

	real(kind=jprb) :: D0GFe
        real(kind=jprb), intent(in) :: x
	real(kind=jprb) :: x1,x2,x3,x4,cc1,cc2,cc3

	cc1=(2.0_jprb*VDAr1*sumRR)/((1.0_jprb-VDAr1**2)*(1.0_jprb-VDAr2))
	cc2=(2.0_jprb*VDAr2*sumRR)/((1.0_jprb-VDAr2**2)*(1.0_jprb+VDAr1))
	cc3=1.0_jprb/((1.0_jprb-VDAr1**2)*(1.0_jprb-VDAr2**2))

	x1=D0A(x)
	x2=D0Br(x)
	x3=D0D_dot(x)
	x4=D0Er_dot(x)

	D0GFe=(x1 - x3*exp(-ksihat)) * cc1 - ( x2 - x4*exp(-ksihat) ) * cc2 + exp(x-ksihat) * cc3

END FUNCTION D0GFe

FUNCTION D1GFe(x)

        implicit none

        real(kind=jprb) :: D1GFe
        real(kind=jprb), intent(in) :: x
        real(kind=jprb) :: x1,x2,x3,x4,cc1,cc2,cc3

        cc1=(2.0_jprb*VDAr1*sumRR)/((1.0_jprb-VDAr1**2)*(1.0_jprb-VDAr2))
        cc2=(2.0_jprb*VDAr2*sumRR)/((1.0_jprb-VDAr2**2)*(1.0_jprb+VDAr1))
        cc3=1.0_jprb/((1.0_jprb-VDAr1**2)*(1.0_jprb-VDAr2**2))

        x1=D1A(x)
        x2=D1Br(x)
        x3=D1D_dot(x)
        x4=D1Er_dot(x)

        D1GFe=(x1 - x3*exp(-ksihat)) * cc1 - ( x2 - x4*exp(-ksihat) ) * cc2 + exp(x-ksihat) * cc3

END FUNCTION D1GFe

FUNCTION D2GFe(x)

        implicit none

        real(kind=jprb) :: D2GFe
        real(kind=jprb), intent(in) :: x
        real(kind=jprb) :: x1,x2,x3,x4,cc1,cc2,cc3

        cc1=(2.0_jprb*VDAr1*sumRR)/((1.0_jprb-VDAr1**2)*(1.0_jprb-VDAr2))
        cc2=(2.0_jprb*VDAr2*sumRR)/((1.0_jprb-VDAr2**2)*(1.0_jprb+VDAr1))
        cc3=1.0_jprb/((1.0_jprb-VDAr1**2)*(1.0_jprb-VDAr2**2))

        x1=D2A(x)
        x2=D2Br(x)
        x3=D2D_dot(x)
        x4=D2Er_dot(x)

        D2GFe=(x1 - x3*exp(-ksihat)) * cc1 - ( x2 - x4*exp(-ksihat) ) * cc2 + exp(x-ksihat) * cc3

END FUNCTION D2GFe

FUNCTION NGFe(xdummy)

        implicit none

        real(kind=jprb) :: NGFe
        real(kind=jprb), intent(in) :: xdummy
        real(kind=jprb) :: is1_p,is1_m,is2r_p,is2r_m
        real(kind=jprb) :: x1,x2,x3,x4,cc1,cc2,cc3
	real(kind=jprb) :: chi(4)

! D=0 and VDAr2=1 safe but not VDAr1=1 safe

	cc1= 1.0_jprb/(1.0_jprb + VDAr1)
	cc2= sumRR/(1.0_jprb - VDAr1) - 1.0_jprb
	cc3= sumRR/(1.0_jprb - VDAr1)

	x1= exp(ksihat) - exp(-VDAr1*ksihat)
	x2= exp(-VDAr2*ksihat) * ksihat
	if ( abs(1.0_jprb-VDAr2) > sqrt(2.0_jprb*epsilon(1.0_jprb)) ) x2 = (exp((1.0_jprb - sumRR)*ksihat) - exp(-VDAr1*ksihat))/(1.0_jprb - VDAr2)
	x3=-ksihat
	if ( difRR > sqrt(2.0_jprb*epsilon(1.0_jprb)) ) x3=(exp(-difRR*ksihat) - 1.0_jprb)/difRR
	x3 = exp((1.0_jprb - sumRR)*ksihat) * x3

        is1_p = cc1 * x1 + cc2 * x2 + cc3 * x3

	x1= exp(-VDAr1*ksihat) - exp(-(1.0_jprb+2.0_jprb*VDAr1)*ksihat)
	x2= exp(-VDAr1*ksihat) * ksihat
	if ( abs(1.0_jprb-VDAr2) > sqrt(2.0_jprb*epsilon(1.0_jprb)) ) x2= (exp(-VDAr1*ksihat) - exp(-(difRR+1.0_jprb)*ksihat))/(1.0_jprb - VDAr2)
	x3=-ksihat
	if ( difRR > sqrt(2.0_jprb*epsilon(1.0_jprb)) ) x3=(exp(-difRR*ksihat) - 1.0_jprb)/difRR
	x3= exp(-ksihat) * x3

        is1_m = cc1 * x1 + cc2 * x2 + cc3 * x3

	cc1= 1.0_jprb/(1.0_jprb + VDAr1)
	cc2= sumRR/(1.0_jprb + VDAr1)/(1.0_jprb + VDAr2)
	cc3= sumRR/(1.0_jprb + VDAr1)

	x1= exp(ksihat) - exp(-VDAr1*ksihat)
	x2= exp((1.0_jprb-difRR)*ksihat) - exp(-VDAr1*ksihat)
	x3= -ksihat
	if ( difRR > sqrt(2.0_jprb*epsilon(1.0_jprb)) ) x3=(exp(-difRR*ksihat) - 1.0_jprb)/difRR
	x3= exp(ksihat)*x3
	x4= ksihat
	if ( abs(1.0_jprb-VDAr2) > sqrt(2.0_jprb*epsilon(1.0_jprb)) ) x4= (exp((1.0_jprb-sumRR)*ksihat) - exp(-VDAr1*ksihat))/(1.0_jprb - VDAr2)

	is2r_p= cc1 * x1 + cc2 * x2 + cc3 * x3 - x4

	x1= exp(-VDAr1*ksihat) - exp(-(1.0_jprb+2.0_jprb*VDAr1)*ksihat)
	x2= exp(-VDAr1*ksihat) - exp(-(1.0_jprb+sumRR)*ksihat)
	x3= -ksihat
	if ( difRR > sqrt(2.0_jprb*epsilon(1.0_jprb)) ) x3=(exp(-difRR*ksihat) - 1.0_jprb)/difRR
	x3= exp(-(1.0_jprb+sumRR)*ksihat) * x3
	x4= ksihat
	if ( abs(1.0_jprb-VDAr2) > sqrt(2.0_jprb*epsilon(1.0_jprb)) ) x4= (exp(-VDAr1*ksihat) - exp(-(1.0_jprb+difRR)*ksihat))/(1.0_jprb - VDAr2)

	is2r_m= cc1 * x1 + cc2 * x2 + cc3 * x3 - x4

	chi(1)=( VDAr1*COEF1/(1-VDAr1) - VDAr2*COEF2/(1+VDAr2) )
	chi(2)=( VDAr1*COEF3/(1-VDAr1) - VDAr2*COEF4/(1+VDAr2) )
	chi(3)=(-VDAr1*COEF1/(1-VDAr1) + VDAr2*COEF3/(1+VDAr2) )
	chi(4)=(-VDAr1*COEF2/(1-VDAr1) + VDAr2*COEF4/(1+VDAr2) )

	chi=chi*2.0_jprb*sumRR*exp(-ksihat)/(1+VDAr1)/(1-VDAr2)

	NGFe= is1_p*chi(1) + is2r_p*chi(2) + is1_m*chi(3) + is2r_m*chi(4) + 0.5_jprb*(1.0_jprb - exp(-2.0_jprb*ksihat))/(1-VDAr1**2)/(1-VDAr2**2)

END FUNCTION NGFe


END MODULE mod_solbas 
