subroutine SolveMdagM(spgwfor,scale,mode)

use mod_kons, only : jprb, kappav, gdry, na2, ttstep 
use mod_greenf
use mod_oper
use mod_solbas, only : ffD, DffD, D2ffD, SffD, ggD, DggD, D2ggD, SggD 
use mod_solbas, only : D0A, D1A, D2A, I1A, D0Br, D1Br, D2Br, I1Br
use mod_solbas, only : D0D_dot, D1D_dot, D2D_dot, I1D_dot, D0Er_dot, D1Er_dot, D2Er_dot, I1Er_dot
use mod_solbas, only : msinx, w1, dw1, d2w1, xw2, dxw2, d2xw2, pw1, pxw2
use mod_intf, only : nrlocate

implicit none

real(kind=jprb), intent(inout) :: spgwfor(1:nlev_i)
real(kind=jprb), intent(in)    :: scale
integer, intent(in)            :: mode
 
integer :: js, j
real(kind=jprb) :: aa, bb, cc, dd, cc2, xx, yy(3), aux1, aux2, aux3, aux4
real(kind=jprb) :: pdtop, pdbot, pdfreq

gfsol=0.0_jprb

IF ( VDAr1 < 0 ) THEN 

call SolveComplexRoots

ELSE

call SolveRealRoots

ENDIF

gwsol=0.0_jprb
hDsol=0.0_jprb
Tsol=0.0_jprb
pis_sol=0.0_jprb
Fisol=0.0_jprb
PDsol=0.0_jprb
PDsol2=0.0_jprb

! gfsol(1) <-> D0GF_spl
! gfsol(2) <-> D1GF_spl
! gfsol(3) <-> D2GF_spl 
! gfsol(4) <-> S(GF_spl)
! gfsol(5) <-> D0GF_exp
! gfsol(6) <-> D1GF_exp
! gfsol(7) <-> D2GF_exp
! gfsol(8) <-> S(GF_exp)

cc= ( kappav * k2 * Fk + kappav**2 * ow_T_Fob ) 

cc2= ( cc * cc ) / xfactor 

yy(1)= myspl(Sop_Spl_FD(1:5,1:nlev_i-1),5,nlev_i,2,ksihat)
yy(2)= myspl(Sop_Spl_FT(1:5,1:nlev_i-1),5,nlev_i,2,ksihat)

aa=  xfactor + ow_pis_Fob * ( exp(-ksihat) * sinh(ksihat) + cc2 * gfsol(8,nlev_c) )

aux2=  w_D_Fob * yy(1) -  kappav * ow_T_Fob * yy(2) - ow_pis_Fob * Fpis *  exp(-ksihat) * sinh(ksihat)

bb= aux2  - cc * gfsol(4,nlev_c) - cc2 * ow_pis_Fob * Fpis * gfsol(8,nlev_c) 

ND=0.0_jprb
ND = bb / aa 

! for analysis of results (nlev_i=nlevmod)

spgwfor(1:nlev_i)=spgwfor(1:nlev_i) + cc/xfactor * ow_pis_Fob * ( Fpis + ND ) * exp(ksi_i(1:nlev_i) - ksihat) 
spgwfor(1)=ND
!

gwsol(1,1:nlev_c)= gfsol(1,1:nlev_c) + ow_pis_Fob * ( ND + Fpis ) * gfsol(5,1:nlev_c) * (cc/xfactor) 
gwsol(2,1:nlev_c)= gfsol(2,1:nlev_c) + ow_pis_Fob * ( ND + Fpis ) * gfsol(6,1:nlev_c) * (cc/xfactor) 
gwsol(3,1:nlev_c)= gfsol(3,1:nlev_c) + ow_pis_Fob * ( ND + Fpis ) * gfsol(7,1:nlev_c) * (cc/xfactor) 
gwsol(4,1:nlev_c)= gfsol(4,1:nlev_c) + ow_pis_Fob * ( ND + Fpis ) * gfsol(8,1:nlev_c) * (cc/xfactor) 

!! now
! gwsol(1) <-> D0_gw
! gwsol(2) <-> D1_gw
! gwsol(3) <-> D2_gw
! gwsol(4) <-> S(gw)

if ( mode == 0 ) return

!! back-substitution
! hDsol(1) <-> D0_HD, Tsol(1) <-> D0_T, Fisol(1) <-> D0_Fi, pis_sol
! hDsol(2) <-> D1_HD, Tsol(2) <-> D1_T, Fisol(2) <-> D1_Fi
! hDsol(3) <-> S(HD)

gwsol = scale * gwsol

aa=  xfactor + ow_pis_Fob * exp(-ksihat) * sinh(ksihat)

dd= ( Fk * k2 * gdry   + kappav**2 * ow_T_Fob )

yy(1)= myspl(Sop_Spl_FD(1:5,1:nlev_i-1),5,nlev_i,2,ksihat)
yy(2)= myspl(Sop_Spl_FT(1:5,1:nlev_i-1),5,nlev_i,2,ksihat)

aux2=  w_D_Fob * yy(1)   - kappav * ow_T_Fob * yy(2) - ow_pis_Fob * Fpis * exp(-ksihat) * sinh(ksihat) 

bb= aux2 - cc * gwsol(4,nlev_c) 

ND = bb / aa

! make use of spgwfor to diagnose ND
spgwfor(2)=ND

!!
!
pis_sol= ow_pis_Fob * Fpis - ND/(1.0_jprb + w_pis_Fob)

do j=1,nlev_c

xx=ksi_c(j)

yy(1)= myspl(Spl_FD(1:4,1:nlev_i-1),4,nlev_i,1,xx)
yy(2)= myspl(Spl_FT(1:4,1:nlev_i-1),4,nlev_i,1,xx)

hDsol(1,j)=  w_D_Fob * yy(1) - ow_T_Fob * kappav * yy(2) - ow_pis_Fob * ( ND + Fpis ) * exp(ksi_c(j)-ksihat) + &
            ( Fk * k2 * ( gwsol(1,j) + gdry * gwsol(2,j) ) + kappav**2 * ow_T_Fob * gwsol(2,j) )

hDsol(1,j)= hDsol(1,j)/xfactor

Tsol(1,j)= ow_T_Fob * yy(2) + (kappav/(1.0_jprb + w_T_Fob)) * ( gwsol(2,j) - hDsol(1,j) )

!!

yy(1)= dmyspl(Spl_FD(1:4,1:nlev_i-1),4,nlev_i,1,xx)
yy(2)= dmyspl(Spl_FT(1:4,1:nlev_i-1),4,nlev_i,1,xx)

hDsol(2,j)= w_D_Fob * yy(1) - ow_T_Fob * kappav * yy(2) - ow_pis_Fob * ( ND + Fpis ) * exp(ksi_c(j) - ksihat) + &
            ( Fk * k2 * ( gwsol(2,j) + gdry * gwsol(3,j) ) + kappav**2 * ow_T_Fob *  gwsol(3,j) )

hDsol(2,j)= hDsol(2,j)/xfactor

Tsol(2,j)= ow_T_Fob * yy(2) + (kappav/(1.0_jprb + w_T_Fob)) * ( gwsol(3,j) - hDsol(2,j) )  

!!

yy(1)= myspl(Sop_Spl_FD(1:5,1:nlev_i-1),5,nlev_i,2,xx)
yy(2)= myspl(Sop_Spl_FT(1:5,1:nlev_i-1),5,nlev_i,2,xx)

aux1= aa * ( w_D_Fob * yy(1)   - kappav * ow_T_Fob * yy(2) - ow_pis_Fob * Fpis * exp(-ksihat) * sinh(xx) )

yy(1)= myspl(Sop_Spl_FD(1:5,1:nlev_i-1),5,nlev_i,2,ksihat)
yy(2)= myspl(Sop_Spl_FT(1:5,1:nlev_i-1),5,nlev_i,2,ksihat)

aux2= ( ow_pis_Fob * exp(-ksihat) * sinh(xx) ) * ( w_D_Fob * yy(1)   - kappav * ow_T_Fob * yy(2) - ow_pis_Fob * Fpis * exp(-ksihat) * sinh(ksihat) )

aux3= ( ow_pis_Fob * exp(-ksihat) * sinh(xx) ) * cc * gwsol(4,nlev_c)

aux4= aa                                       * ( cc * gwsol(4,j) - dd * gwsol(1,j) )
  
hDsol(3,j)=  ( aux1 - aux2  + aux3 - aux4 )/aa/xfactor

Fisol(1,j)= gwsol(1,j) - hDsol(3,j)

Fisol(2,j)= gwsol(2,j) - hDsol(1,j) + hDsol(3,j)

enddo


!!! we need PD
!

pdtop= - gdry * ( hDsol(1,1) - gwsol(2,1) )

pdbot= ND - gdry * ( hDsol(1,nlev_c) - gwsol(2,nlev_c) ) 

!! or maybe: pdbot= -pis_sol ?  

!! here enters the second Tref

pdfreq=na2*ttstep*ttstep

do j=1,nlev_c

!! eq of state

PDsol(j)=   Fisol(2,j) + Tsol(1,j)

!! better

xx=ksi_c(j)

PDsol(j)= pdtop * exp(-xx) + &
          ((1.0_jprb - exp(-xx))/(1.0_jprb - exp(-ksihat))) * ( pdbot - pdtop * exp(-ksihat)) + &
          ( gwsol(4,j) - ((1.0_jprb - exp(-xx))/(1.0_jprb - exp(-ksihat))) * gwsol(4,nlev_c) )/pdfreq

PDsol2(j)= ( gwsol(4,j) - ((1.0_jprb - exp(-xx))/(1.0_jprb - exp(-ksihat))) * gwsol(4,nlev_c) )/pdfreq

enddo

CONTAINS

subroutine SolveRealRoots

implicit none

integer(kind=jpim) :: i, iz, j, js

real(kind=jprb) :: z, b, h, zs, ksi_is 
real(kind=jprb) :: a1(4), a2(4), b1(4), b2(4), d1(4), d2(4), e1(4), e2(4)
real(kind=jprb) :: e111, e121, e112, e122, aa, bb, dd, ee, cc1, cc2, cc3

C_GRID123 : do i=1,nlev_c

z=ksi_c(i)
zs=z-ksihat

a1(1) = COEF1          + COEF3 * ggD(z) 
a2(1) = COEF1 * ffD(z) - COEF3  
b1(1) = COEF2          + COEF4 * ggD(z)
b2(1) = COEF2 * ffD(z) - COEF4
d1(1) = COEF1                 + COEF2 * ggD(z-ksihat)
d2(1) = COEF1 * ffD(z-ksihat) - COEF2
e1(1) = COEF3                 + COEF4 * ggD(z-ksihat)
e2(1) = COEF3 * ffD(z-ksihat) - COEF4

a1(2) = COEF1 * VDAr1   + COEF3 * DggD(z)
a2(2) = COEF1 * DffD(z) + COEF3 * VDAr2
b1(2) = COEF2 * VDAr1   + COEF4 * DggD(z)
b2(2) = COEF2 * DffD(z) + COEF4 * VDAr2
d1(2) = COEF1 * VDAr1          + COEF2 * DggD(z-ksihat)
d2(2) = COEF1 * DffD(z-ksihat) + COEF2 * VDAr2
e1(2) = COEF3 * VDAr1          + COEF4 * DggD(z-ksihat)
e2(2) = COEF3 * DffD(z-ksihat) + COEF4 * VDAr2

a1(3) = COEF1 * VDAr1**2 + COEF3 * D2ggD(z)
a2(3) = COEF1 * D2ffD(z) - COEF3 * VDAr2**2
b1(3) = COEF2 * VDAr1**2 + COEF4 * D2ggD(z)
b2(3) = COEF2 * D2ffD(z) - COEF4 * VDAr2**2
d1(3) = COEF1 * VDAr1**2        + COEF2 * D2ggD(z-ksihat)
d2(3) = COEF1 * D2ffD(z-ksihat) - COEF2 * VDAr2**2
e1(3) = COEF3 * VDAr1**2        + COEF4 * D2ggD(z-ksihat)
e2(3) = COEF3 * D2ffD(z-ksihat) - COEF4 * VDAr2**2

!!!!!!
! note that grid_c and grid_i may not coincide 

iz=max(min(nrlocate(ksi_i(1:nlev_i),z),nlev_i-1),1)

h=ksi_i(iz+1)-ksi_i(iz)

b=(z-ksi_i(iz))/h

SOLS123 : do js=1,3

! C.T

gfsol(js,i)= CTRe(js,iz,b)

! B.T.L

e111= exp(-VDAr1*ksihat+VDAr1*zs)
e121= exp(-VDAr1*ksihat-VDAr2*zs)
e112= exp(-VDAr1*ksihat+VDAr1*zs)
e122= exp(-VDAr1*ksihat-VDAr2*zs)

dd = d1(js) * e111 + d2(js) * e121
ee = e1(js) * e112 + e2(js) * e122

gfsol(js,i)= gfsol(js,i) - dd * ( Qr(VDAr1,1,0.0_jprb)   - QDm(0.0_jprb,1,0.0_jprb) ) - &
                           ee * ( QDp(0.0_jprb,1,0.0_jprb) - Qr(-VDAr2,1,0.0_jprb) ) 

! B.T.R

e111= exp(-VDAr1*ksihat+VDAr1*z)
e121= exp(-VDAr1*ksihat-VDAr2*z)
e112= exp(-VDAr1*ksihat+VDAr1*z)
e122= exp(-VDAr1*ksihat-VDAr2*z)

aa = a1(js) * e111 + a2(js) * e121
bb = b1(js) * e112 + b2(js) * e122

gfsol(js,i)= gfsol(js,i) + aa * ( Qr(VDAr1,nlev_i-1,1.0_jprb)   - QDm(0.0_jprb,nlev_i-1,1.0_jprb) )  + &
                           bb * ( QDp(0.0_jprb,nlev_i-1,1.0_jprb) - Qr(-VDAr2,nlev_i-1,1.0_jprb) ) 
 
! J.T

LEFT123 : do j=2,iz

e111= exp(-VDAr1*ksihat+VDAr1*zs+VDAr1*ksi_i(j))
e121= exp(-VDAr1*ksihat-VDAr2*zs+VDAr1*ksi_i(j))
e112= exp(-VDAr1*ksihat+VDAr1*zs-VDAr2*ksi_i(j))
e122= exp(-VDAr1*ksihat-VDAr2*zs-VDAr2*ksi_i(j))

gfsol(js,i)= gfsol(js,i) + ( d1(js) * e111 + d2(js) * e121 ) * ( Qr(VDAr1,j-1,1.0_jprb)   - Qr(VDAr1,j,0.0_jprb)   ) &
                         - ( d1(js) * e112 + d2(js) * e122 ) * ( QDm(ksi_i(j),j-1,1.0_jprb) - QDm(ksi_i(j),j,0.0_jprb) ) &
                         + ( e1(js) * e111 + e2(js) * e121 ) * ( QDp(ksi_i(j),j-1,1.0_jprb) - QDp(ksi_i(j),j,0.0_jprb) ) &
                         - ( e1(js) * e112 + e2(js) * e122 ) * ( Qr(-VDAr2,j-1,1.0_jprb)  - Qr(-VDAr2,j,0.0_jprb)  )
enddo LEFT123 

RIGHT123 : do j=iz+1,nlev_i-1

ksi_is=ksi_i(j)-ksihat

e111= exp(-VDAr1*ksihat+VDAr1*z+VDAr1*ksi_is)
e121= exp(-VDAr1*ksihat-VDAr2*z+VDAr1*ksi_is)
e112= exp(-VDAr1*ksihat+VDAr1*z-VDAr2*ksi_is)
e122= exp(-VDAr1*ksihat-VDAr2*z-VDAr2*ksi_is)

gfsol(js,i)= gfsol(js,i) + ( a1(js) * e111 + a2(js) * e121 ) * ( Qr(VDAr1,j-1,1.0_jprb)  - Qr(VDAr1,j,0.0_jprb) ) &
                         - ( a1(js) * e112 + a2(js) * e122 ) * ( QDm(ksi_is,j-1,1.0_jprb)  - QDm(ksi_is,j,0.0_jprb) ) &
                         + ( b1(js) * e111 + b2(js) * e121 ) * ( QDp(ksi_is,j-1,1.0_jprb)  - QDp(ksi_is,j,0.0_jprb) ) &
                         - ( b1(js) * e112 + b2(js) * e122 ) * ( Qr(-VDAr2,j-1,1.0_jprb) - Qr(-VDAr2,j,0.0_jprb))
enddo RIGHT123

enddo SOLS123 

enddo C_GRID123

!!! different cases depending on roots close to 1 or not 

IF ( abs(1.0_jprb - VDAr1) > sqrt(epsilon(z)*6.0_jprb/ksihat**3) .AND. abs(1.0_jprb - VDAr2) > sqrt(epsilon(z)*6.0_jprb/ksihat**3) ) THEN

C_GRID4 : do i=1,nlev_c

z=ksi_c(i)
zs=z-ksihat

a1(4) = (COEF1 + COEF3 * SggD(z))/(1.0_jprb + VDAr1)
a2(4) = (COEF1 * SffD(z) - COEF3)/(1.0_jprb - VDAr2)
b1(4) = (COEF2 + COEF4 * SggD(z))/(1.0_jprb + VDAr1)
b2(4) = (COEF2 * SffD(z) - COEF4)/(1.0_jprb - VDAr2)

d1(4) = (COEF1  + COEF2 * SggD(z-ksihat))/(1.0_jprb + VDAr1)
d2(4) = (COEF1  * SffD(z-ksihat) - COEF2)/(1.0_jprb - VDAr2)
e1(4) = (COEF3  + COEF4 * SggD(z-ksihat))/(1.0_jprb + VDAr1)
e2(4) = (COEF3 * SffD(z-ksihat)  - COEF4)/(1.0_jprb - VDAr2)

!!!!!!
! note that grid_c and grid_i may not coincide

iz=max(min(nrlocate(ksi_i(1:nlev_i),z),nlev_i-1),1)

h=ksi_i(iz+1)-ksi_i(iz)

b=(z-ksi_i(iz))/h

!!! Last-term-sum

gfsol(4,i) = -Qr(1.0_jprb,1,0.0_jprb)

do j=2,iz
gfsol(4,i)= gfsol(4,i) + exp(ksi_i(j)) * ( Qr(1.0_jprb,j-1,1.0_jprb) - Qr(1.0_jprb,j,0.0_jprb) )
enddo 

gfsol(4,i)= gfsol(4,i) + exp(z) * Qr(1.0_jprb,iz,b) 

gfsol(4,i)= gfsol(4,i)/(1.0_jprb - VDAr1**2)/(1.0_jprb - VDAr2**2)

!!! Central-term

gfsol(4,i)= gfsol(4,i) + exp(z) * CTRe(4,iz,b)

!!! B.T.L

e111= exp((1.0_jprb-VDAr1)*ksihat+(1.0_jprb+VDAr1)*zs)
e121= exp((1.0_jprb-VDAr1)*ksihat+(1.0_jprb-VDAr2)*zs)
e112= exp((1.0_jprb-VDAr1)*ksihat+(1.0_jprb+VDAr1)*zs)
e122= exp((1.0_jprb-VDAr1)*ksihat+(1.0_jprb-VDAr2)*zs)

dd = d1(4) * e111 + d2(4) * e121
ee = e1(4) * e112 + e2(4) * e122

gfsol(4,i)= gfsol(4,i) - dd * ( Qr(VDAr1,1,0.0_jprb)   - QDm(0.0_jprb,1,0.0_jprb) ) - &
                         ee * ( QDp(0.0_jprb,1,0.0_jprb) - Qr(-VDAr2,1,0.0_jprb) )


!!! B.T.R

e111= exp(-VDAr1*ksihat+(1.0_jprb+VDAr1)*z)
e121= exp(-VDAr1*ksihat+(1.0_jprb-VDAr2)*z)
e112= exp(-VDAr1*ksihat+(1.0_jprb+VDAr1)*z)
e122= exp(-VDAr1*ksihat+(1.0_jprb-VDAr2)*z)

aa = a1(4) * e111 + a2(4) * e121
bb = b1(4) * e112 + b2(4) * e122

gfsol(4,i)=gfsol(4,i) + aa * (Qr(VDAr1,nlev_i-1,1.0_jprb)     - QDm (0.0_jprb,nlev_i-1,1.0_jprb) ) + &
                        bb * (QDp (0.0_jprb,nlev_i-1,1.0_jprb) - Qr(-VDAr2,nlev_i-1,1.0_jprb) )

!!! J.T

LEFT4 : do j=2,iz

e111= exp((1.0_jprb-VDAr1)*ksihat+(1.0_jprb+VDAr1)*zs+VDAr1*ksi_i(j))
e121= exp((1.0_jprb-VDAr1)*ksihat+(1.0_jprb-VDAr2)*zs+VDAr1*ksi_i(j))
e112= exp((1.0_jprb-VDAr1)*ksihat+(1.0_jprb+VDAr1)*zs-VDAr2*ksi_i(j))
e122= exp((1.0_jprb-VDAr1)*ksihat+(1.0_jprb-VDAr2)*zs-VDAr2*ksi_i(j))

gfsol(4,i)= gfsol(4,i) + ( d1(4) * e111 + d2(4) * e121 ) * ( Qr(VDAr1,j-1,1.0_jprb)     - Qr(VDAr1,j,0.0_jprb)   ) &
                       - ( d1(4) * e112 + d2(4) * e122 ) * ( QDm(ksi_i(j),j-1,1.0_jprb) - QDm(ksi_i(j),j,0.0_jprb) ) &
                       + ( e1(4) * e111 + e2(4) * e121 ) * ( QDp(ksi_i(j),j-1,1.0_jprb) - QDp(ksi_i(j),j,0.0_jprb) ) &
                       - ( e1(4) * e112 + e2(4) * e122 ) * ( Qr(-VDAr2,j-1,1.0_jprb)    - Qr(-VDAr2,j,0.0_jprb)  )
enddo LEFT4

RIGHT4 : do j=iz+1,nlev_i-1

ksi_is=ksi_i(j)-ksihat

e111= exp(-VDAr1*ksihat+(1.0_jprb+VDAr1)*z+VDAr1*ksi_is)
e121= exp(-VDAr1*ksihat+(1.0_jprb-VDAr2)*z+VDAr1*ksi_is)
e112= exp(-VDAr1*ksihat+(1.0_jprb+VDAr1)*z-VDAr2*ksi_is)
e122= exp(-VDAr1*ksihat+(1.0_jprb-VDAr2)*z-VDAr2*ksi_is)

gfsol(4,i)= gfsol(4,i) + ( a1(4) * e111 + a2(4) * e121 ) * ( Qr(VDAr1,j-1,1.0_jprb)   - Qr(VDAr1,j,0.0_jprb) ) &
                       - ( a1(4) * e112 + a2(4) * e122 ) * ( QDm(ksi_is,j-1,1.0_jprb) - QDm(ksi_is,j,0.0_jprb) ) &
                       + ( b1(4) * e111 + b2(4) * e121 ) * ( QDp(ksi_is,j-1,1.0_jprb) - QDp(ksi_is,j,0.0_jprb) ) &
                       - ( b1(4) * e112 + b2(4) * e122 ) * ( Qr(-VDAr2,j-1,1.0_jprb)  - Qr(-VDAr2,j,0.0_jprb))
enddo RIGHT4

enddo C_GRID4

! this only works if ksi_c(1)=0.0_jprb

gfsol(4,1:nlev_c)=gfsol(4,1:nlev_c) - gfsol(4,1)

gfsol(4,1:nlev_c)=gfsol(4,1:nlev_c) * exp(-ksi_c(1:nlev_c))

!!!! include here also the solutions correspondig to exp-forcing

C_GRID5678 : do i=1,nlev_c 

z=ksi_c(i)

cc1=(2.0_jprb*VDAr1*sumRR)/((1.0_jprb-VDAr1**2)*(1.0_jprb-VDAr2))

cc2=-(2.0_jprb*VDAr2*sumRR)/((1.0_jprb-VDAr2**2)*(1.0_jprb+VDAr1))

cc3=1.0_jprb/((1.0_jprb-VDAr1**2)*(1.0_jprb-VDAr2**2))

gfsol(5,i)=(D0A(z) - D0D_dot(z)*exp(-ksihat)) * cc1 + ( D0Br(z) - D0Er_dot(z)*exp(-ksihat) ) * cc2 + exp(z-ksihat) * cc3

gfsol(6,i)=(D1A(z) - D1D_dot(z)*exp(-ksihat)) * cc1 + ( D1Br(z) - D1Er_dot(z)*exp(-ksihat) ) * cc2 + exp(z-ksihat) * cc3

gfsol(7,i)=(D2A(z) - D2D_dot(z)*exp(-ksihat)) * cc1 + ( D2Br(z) - D2Er_dot(z)*exp(-ksihat) ) * cc2 + exp(z-ksihat) * cc3

gfsol(8,i)=(I1A(z) - I1D_dot(z)) * cc1    + ( I1Br(z) - I1Er_dot(z) ) * cc2 + 0.5_jprb * (exp(2*z-ksihat) - exp(-ksihat)) * cc3  

enddo C_GRID5678

! this only works if ksi_c(1)=0.0_jprb

gfsol(8,1:nlev_c)=gfsol(8,1:nlev_c) - gfsol(8,1)

gfsol(8,1:nlev_c)=gfsol(8,1:nlev_c) * exp(-ksi_c(1:nlev_c))

ELSE

!!!!!!!!!! other cases

write(*,*) 'abs(1.0_jprb - VDAr1) <= sqrt(epsilon(z)*6.0_jprb/ksihat**3) .AND. abs(1.0_jprb - VDAr2) <= sqrt(epsilon(z)*6.0_jprb/ksihat**3)'
stop 

ENDIF

end subroutine SolveRealRoots

!!!!!!!!!!!!!!!!!!!!!!

subroutine SolveComplexRoots

implicit none

integer(kind=jpim) :: i, iz, j, js

real(kind=jprb) :: z, b, h, zs, ksi_is
real(kind=jprb) :: e111, e121, e112, e122, aa(4), bb(4), dd(4), ee(4)
real(kind=jprb) :: c1Fodd, c2Fodd, c1Feven, c2Feven, c1Godd, c2Godd, c1Geven, c2Geven
real(kind=jprb) :: aux1, aux2, cc1, cc2, cc3

C_GRID1234 : do i=1,nlev_c

z=ksi_c(i)
zs=z-ksihat

aa(1)= COEF1 * w1(z)   + COEF2 * xw2(z)
aa(2)= COEF1 * dw1(z)  + COEF2 * dxw2(z)
aa(3)= COEF1 * d2w1(z) + COEF2 * d2xw2(z)
aa(4)= ( COEF1 * pw1(z)  + COEF2 * pxw2(z) ) * exp(z)

bb(1)= COEF3 * w1(z)   + COEF4 * xw2(z)
bb(2)= COEF3 * dw1(z)  + COEF4 * dxw2(z)
bb(3)= COEF3 * d2w1(z) + COEF4 * d2xw2(z)
bb(4)= ( COEF3 * pw1(z)  + COEF4 * pxw2(z) ) * exp(z)

dd(1)= COEF1 * w1(z-ksihat)   + COEF3 * xw2(z-ksihat)
dd(2)= COEF1 * dw1(z-ksihat)  + COEF3 * dxw2(z-ksihat)
dd(3)= COEF1 * d2w1(z-ksihat) + COEF3 * d2xw2(z-ksihat)
dd(4)= ( COEF1 * pw1(z-ksihat)  + COEF3 * pxw2(z-ksihat) ) * exp(z)

ee(1)= COEF2 * w1(z-ksihat)   + COEF4 * xw2(z-ksihat)
ee(2)= COEF2 * dw1(z-ksihat)  + COEF4 * dxw2(z-ksihat)
ee(3)= COEF2 * d2w1(z-ksihat) + COEF4 * d2xw2(z-ksihat)
ee(4)= ( COEF2 * pw1(z-ksihat)  + COEF4 * pxw2(z-ksihat) ) * exp(z)

! calculation and interpolation grids may not coincide

iz=max(min(nrlocate(ksi_i(1:nlev_i),z),nlev_i-1),1)

h=ksi_i(iz+1)-ksi_i(iz)

b=(z-ksi_i(iz))/h

!!! Last-term-sum

gfsol(4,i) = -Qr(1.0_jprb,1,0.0_jprb)

do j=2,iz
gfsol(4,i)= gfsol(4,i) + exp(ksi_i(j)) * ( Qr(1.0_jprb,j-1,1.0_jprb) - Qr(1.0_jprb,j,0.0_jprb) )
enddo

gfsol(4,i)= gfsol(4,i) + exp(z) * Qr(1.0_jprb,iz,b)

gfsol(4,i)= gfsol(4,i)/((1.0_jprb - VDArr)**2 + VDAri**2)/((1.0_jprb + VDArr)**2 + VDAri**2)

! C.T

gfsol(1,i)= ( Fodd(iz,b) - xGeven(iz,b) ) / ( 2.0_jprb * VDArr * (VDArr**2 + VDAri**2) )

gfsol(2,i)= xGodd(iz,b)/(2.0_jprb * VDArr**2)

gfsol(3,i)= -0.5_jprb * ( Fodd(iz,b) + xGeven(iz,b) )/VDArr

aux1= ( Fodd(iz,b) + Feven(iz,b) )*(1.0_jprb - 2.0_jprb * VDArr) - VDAri*( Godd(iz,b) + Geven(iz,b) ) - ( 1.0_jprb - VDArr )*( xGodd(iz,b) + xGeven(iz,b) )

aux1=aux1/( (1.0_jprb - VDArr)**2 + VDAri**2 )

aux2= ( Fodd(iz,b) - Feven(iz,b) )*(1.0_jprb + 2.0_jprb * VDArr) - VDAri*( Godd(iz,b) - Geven(iz,b) ) + ( 1.0_jprb + VDArr )*( xGodd(iz,b) - xGeven(iz,b) )

aux2=aux2/( (1.0_jprb + VDArr)**2 + VDAri**2 )

gfsol(4,i)= gfsol(4,i) + exp(z) * ( aux1 + aux2 )/( 4.0_jprb * VDArr * (VDArr**2 + VDAri**2) ) 

SOLS : do js=1,4

! B.T.L

gfsol(js,i)= gfsol(js,i) - dd(js) * 2.0_jprb * ( Fodd(1,0.0_jprb) + xGodd(1,0.0_jprb) - xGeven(1,0.0_jprb) ) &
                         - ee(js) * 2.0_jprb *   xGodd(1,0.0_jprb)  

! B.T.R

gfsol(js,i)= gfsol(js,i) + aa(js) * 2.0_jprb * ( Fodd(nlev_i-1,1.0_jprb) + xGodd(nlev_i-1,1.0_jprb) - xGeven(nlev_i-1,1.0_jprb) ) &
                         + bb(js) * 2.0_jprb *   xGodd(nlev_i-1,1.0_jprb)

! J.T

LEFT : do j=2,iz

c1Fodd=   2.0_jprb * ( cosh(VDArr*ksi_i(j)) * cos(VDAri*ksi_i(j))                 + VDArr * msinx(ksi_i(j)) * exp(-VDArr*ksi_i(j)) )
c2Fodd=   2.0_jprb * ( cosh(VDArr*ksi_i(j)) * VDArr * msinx(ksi_i(j)) )

c1Feven=  2.0_jprb * ( sinh(VDArr*ksi_i(j)) * cos(VDAri*ksi_i(j))                 - VDArr * msinx(ksi_i(j)) * exp(-VDArr*ksi_i(j)) )
c2Feven=  2.0_jprb * ( sinh(VDArr*ksi_i(j)) * VDArr * msinx(ksi_i(j)) )

c1Godd=  -2.0_jprb * ( cosh(VDArr*ksi_i(j)) * (VDAri/VDArr) * sin(VDAri*ksi_i(j)) - cos(VDAri*ksi_i(j)) * exp(-VDArr*ksi_i(j)) )
c2Godd=   2.0_jprb * ( cosh(VDArr*ksi_i(j)) * cos(VDAri*ksi_i(j)) )

c1Geven= -2.0_jprb * ( sinh(VDArr*ksi_i(j)) * (VDAri/VDArr) * sin(VDAri*ksi_i(j)) + cos(VDAri*ksi_i(j)) * exp(-VDArr*ksi_i(j)) )
c2Geven=  2.0_jprb * ( sinh(VDArr*ksi_i(j)) * cos(VDAri*ksi_i(j)) )


gfsol(js,i)= gfsol(js,i) + ( dd(js) * c1Fodd  + ee(js) * c2Fodd )  * ( Fodd(j-1,1.0_jprb)   - Fodd(j,0.0_jprb) )  & 
                         + ( dd(js) * c1Feven + ee(js) * c2Feven ) * ( Feven(j-1,1.0_jprb)  - Feven(j,0.0_jprb) ) &
                         + ( dd(js) * c1Godd  + ee(js) * c2Godd )  * ( xGodd(j-1,1.0_jprb)  - xGodd(j,0.0_jprb) ) &
                         + ( dd(js) * c1Geven + ee(js) * c2Geven ) * ( xGeven(j-1,1.0_jprb) - xGeven(j,0.0_jprb) ) 
enddo LEFT 


RIGHT : do j=iz+1,nlev_i-1

ksi_is=ksi_i(j)-ksihat

c1Fodd=   2.0_jprb * ( cosh(VDArr*ksi_is) * cos(VDAri*ksi_is)                 + VDArr * msinx(ksi_is) * exp(-VDArr*ksi_is) )
c2Fodd=   2.0_jprb * ( cosh(VDArr*ksi_is) * VDArr * msinx(ksi_is) )

c1Feven=  2.0_jprb * ( sinh(VDArr*ksi_is) * cos(VDAri*ksi_is)                 - VDArr * msinx(ksi_is) * exp(-VDArr*ksi_is) )
c2Feven=  2.0_jprb * ( sinh(VDArr*ksi_is) * VDArr * msinx(ksi_is) )

c1Godd=  -2.0_jprb * ( cosh(VDArr*ksi_is) * (VDAri/VDArr) * sin(VDAri*ksi_is) - cos(VDAri*ksi_is) * exp(-VDArr*ksi_is) )
c2Godd=   2.0_jprb * ( cosh(VDArr*ksi_is) * cos(VDAri*ksi_is) )

c1Geven= -2.0_jprb * ( sinh(VDArr*ksi_is) * (VDAri/VDArr) * sin(VDAri*ksi_is) + cos(VDAri*ksi_is) * exp(-VDArr*ksi_is) )
c2Geven=  2.0_jprb * ( sinh(VDArr*ksi_is) * cos(VDAri*ksi_is) )


gfsol(js,i)= gfsol(js,i) + ( aa(js) * c1Fodd  + bb(js) * c2Fodd )  * ( Fodd(j-1,1.0_jprb)   - Fodd(j,0.0_jprb) )  &
                         + ( aa(js) * c1Feven + bb(js) * c2Feven ) * ( Feven(j-1,1.0_jprb)  - Feven(j,0.0_jprb) ) &
                         + ( aa(js) * c1Godd  + bb(js) * c2Godd )  * ( xGodd(j-1,1.0_jprb)  - xGodd(j,0.0_jprb) ) & 
                         + ( aa(js) * c1Geven + bb(js) * c2Geven ) * ( xGeven(j-1,1.0_jprb) - xGeven(j,0.0_jprb) ) 

enddo RIGHT 

enddo SOLS

enddo C_GRID1234

! this only works if ksi_c(1)=0.0_jprb

gfsol(4,1:nlev_c)=gfsol(4,1:nlev_c) - gfsol(4,1)

gfsol(4,1:nlev_c)=gfsol(4,1:nlev_c) * exp(-ksi_c(1:nlev_c))

!!!! include here also the solutions correspondig to exp-forcing

C_GRID5678 : do i=1,nlev_c

z=ksi_c(i)
zs=z-ksihat

aa(1)= COEF1 * w1(z)   + COEF2 * xw2(z)
aa(2)= COEF1 * dw1(z)  + COEF2 * dxw2(z)
aa(3)= COEF1 * d2w1(z) + COEF2 * d2xw2(z)
aa(4)= ( COEF1 * pw1(z)  + COEF2 * pxw2(z) ) * exp(z)

bb(1)= COEF3 * w1(z)   + COEF4 * xw2(z)
bb(2)= COEF3 * dw1(z)  + COEF4 * dxw2(z)
bb(3)= COEF3 * d2w1(z) + COEF4 * d2xw2(z)
bb(4)= ( COEF3 * pw1(z)  + COEF4 * pxw2(z) ) * exp(z)

dd(1)= COEF1 * w1(z-ksihat)   + COEF3 * xw2(z-ksihat)
dd(2)= COEF1 * dw1(z-ksihat)  + COEF3 * dxw2(z-ksihat)
dd(3)= COEF1 * d2w1(z-ksihat) + COEF3 * d2xw2(z-ksihat)
dd(4)= ( COEF1 * pw1(z-ksihat)  + COEF3 * pxw2(z-ksihat) ) * exp(z)

ee(1)= COEF2 * w1(z-ksihat)   + COEF4 * xw2(z-ksihat)
ee(2)= COEF2 * dw1(z-ksihat)  + COEF4 * dxw2(z-ksihat)
ee(3)= COEF2 * d2w1(z-ksihat) + COEF4 * d2xw2(z-ksihat)
ee(4)= ( COEF2 * pw1(z-ksihat)  + COEF4 * pxw2(z-ksihat) ) * exp(z)

cc1=(1.0_jprb + VDArr)/((1.0_jprb + VDArr)**2 + VDAri**2) + (3.0_jprb * VDArr - 1.0_jprb)/((1.0_jprb - VDArr)**2 + VDAri**2) 

cc2=VDArr/((1.0_jprb + VDArr)**2 + VDAri**2) - VDArr/((1.0_jprb - VDArr)**2 + VDAri**2) 

cc3=1.0_jprb/((1.0_jprb -VDArr)**2 + VDAri**2)/((1.0_jprb + VDArr)**2 + VDAri**2)

gfsol(5,i)=(aa(1) - dd(1)*exp(-ksihat)) * cc1 - ( bb(1) - ee(1)*exp(-ksihat) ) * cc2 + exp(z-ksihat) * cc3

gfsol(6,i)=(aa(2) - dd(2)*exp(-ksihat)) * cc1 - ( bb(2) - ee(2)*exp(-ksihat) ) * cc2 + exp(z-ksihat) * cc3 

gfsol(7,i)=(aa(3) - dd(3)*exp(-ksihat)) * cc1 - ( bb(3) - ee(3)*exp(-ksihat) ) * cc2 + exp(z-ksihat) * cc3 

gfsol(8,i)=(aa(4) - dd(4)*exp(-ksihat)) * cc1 - ( bb(4) - ee(4)*exp(-ksihat) ) * cc2 + 0.5_jprb * (exp(2*z-ksihat) - exp(-ksihat)) * cc3 

enddo C_GRID5678

! this only works if ksi_c(1)=0.0_jprb

gfsol(8,1:nlev_c)=gfsol(8,1:nlev_c) - gfsol(8,1)

gfsol(8,1:nlev_c)=gfsol(8,1:nlev_c) * exp(-ksi_c(1:nlev_c))

end subroutine SolveComplexRoots

end subroutine SolveMdagM 
