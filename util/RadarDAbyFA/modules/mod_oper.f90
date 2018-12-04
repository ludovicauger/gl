MODULE mod_oper

! operators on polynomials (splines) DEFINED on the ksi_i GRID !! 

use mod_kons, only : jpim, jprb 
use mod_greenf, only : nlev_i, ksi_i, ksihat, Spl_rhsGW
use mod_greenf, only : VDArr, VDAri, VDAr1, VDAr2, sumRR, difRR 

use mod_intf, only : nrlocate, nrtridag

! spline values calculations
! real(kind=jprb) :: myspl, dmyspl, d2myspl

! J on a product of 3rd order pol
! real(kind=jprb) :: Spl_J

! G op on a 3rd order pol
! real(kind=jprb) :: Spl_Gop(5)
!! (1) -> 4th power
!! (2) -> 3rd power
!! (3) -> 2nd power
!! (4) -> 1st power
!! (5) -> 0th power

! G op on a 4th order pol
! real(kind=jprb) :: Spl_Gop2(6)
!! (1) -> 5th power
!! (2) -> 4th power
!! (3) -> 3rd power
!! (4) -> 2nd power
!! (5) -> 1st power
!! (6) -> 0th power

! G op on a 3rd order pol + exp term
! real(kind=jprb) :: Spl_GopExp(6)
!! (1) -> 4th power
!! (2) -> 3rd power
!! (3) -> 2nd power 
!! (4) -> 1st power
!! (5) -> 0th power
!! (6) -> exp(-z) term

! S op on a 3rd order pol
! real(kind=jprb) :: Spl_Sop(5)
!! (1) -> 3th power
!! (2) -> 2nd power
!! (3) -> 1st power
!! (4) -> 0th
!! (5) -> exp(-z) term

! SAD op on a 3rd order pol
! real(kind=jprb) :: Spl_SADop(5)
!! (1) -> 3th power
!! (2) -> 2nd power
!! (3) -> 1st power
!! (4) -> 0th
!! (5) -> exp(z) term

! S op on a 4th order pol
! real(kind=jprb) :: Spl_Sop2(6)
!! (1) -> 4th power
!! (2) -> 3rd power
!! (3) -> 2nd power
!! (4) -> 1st power
!! (5) -> 0th  
!! (6) -> exp(-z) term

! L op on a 3rd order pol
! real(kind=jprb) :: Spl_Lop(3)
!! (1) -> 2nd power
!! (2) -> 1st power
!! (3) -> 0th power

! D op on a 3rd order pol
! real(kind=jprb) :: Spl_Dop(3)
!! (1) -> 2nd power
!! (2) -> 1st power
!! (3) -> 0th power

! D2 op on a 3rd order pol
! real(kind=jprb) :: Spl_D2op(2)
!! (1) -> 1st power
!! (2) -> 0th power

!!! quadratures with GF kernels

! Real roots GF kernel:

! CTRe - central term
! Qr   - ordinary junction term
! QDp  - Diff with plus junction term
! QDm  - Diff with minus junction term
! Qodd - odd junction term
! Qeven - even junction term

! Complex roots GF kernel:

! Feven
! Fodd
! Geven
! Godd
! lGeven
! lGodd
! xGeven
! xGodd

CONTAINS

!!!!!!!!!!!! DEFINITIONS

!! ordinary spline definiton, run the sequence
!! CALL spline(ksi_i(1:nlev),yval(1:nlev),yd1_0,yd1_1,yd2(1:nlev)) with yd1_0=yd1_1=1.0E31 for "natural" splines
!! DefSpls(yval(1:nlev),yd2(1:nlev),Spl_hdiv(1:4,1:nlev-1),nlev)

subroutine DefSpls(vv,d2v,splarr,nn)

! splarr(1,:)*B^3 + splarr(2,:)*B^2 + splarr(3,:)*B + splarr(4,:) 

implicit none
integer(kind=jpim), intent(in) :: nn
real(kind=jprb), intent(in)  :: vv(nn), d2v(nn)
real(kind=jprb), intent(out) :: splarr(4,nn-1)
real(kind=jprb) :: h
integer(kind=jpim) :: klo, khi

if ( nn /= nlev_i ) stop 'DefSpls: nn /= nlev_i'

do klo=1,nlev_i-1
khi=klo+1
h=ksi_i(khi)-ksi_i(klo)
splarr(1,klo)= ( d2v(khi) - d2v(klo) ) * (h**2/6.0_jprb)
splarr(2,klo)=   d2v(klo) * (h**2/2.0_jprb)
splarr(3,klo)=   vv(khi) - vv(klo) - (2.0_jprb*d2v(klo)+d2v(khi)) * (h**2/6.0_jprb)
splarr(4,klo)=   vv(klo)
enddo
end subroutine DefSpls

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!! Spline CALCULATION with non-knots n <-> n

subroutine spline_r(vv,mm,n) 

implicit none

integer(kind=jpim), intent(in) :: n
real(kind=jprb), intent(in) :: vv(n)
real(kind=jprb), intent(out) :: mm(n)

integer(kind=jpim) :: i   
real(kind=jprb) :: h2, h3, h32, hn_1, hn, hnn_1
real(kind=jprb) :: sig1, sig2
real(kind=jprb) :: mu(n), ll(n), bb(n), dd(n) 

if ( n /= nlev_i ) stop "spline_r:  n /= nlev_i"

do i=2,nlev_i-1
ll(i)=(ksi_i(i+1)-ksi_i(i))/(ksi_i(i+1)-ksi_i(i-1))
mu(i)=1.0_jprb - ll(i)
bb(i)=2.0_jprb
sig1=(vv(i+1)-vv(i))/(ksi_i(i+1)-ksi_i(i))
sig2=(vv(i)-vv(i-1))/(ksi_i(i)-ksi_i(i-1))
dd(i)=6.0_jprb*(sig1 - sig2)/(ksi_i(i+1)-ksi_i(i-1))
enddo

! boundaries not regarded as knots 

mm(nlev_i)=-999.0
mm(1)=-999.0

h2=ksi_i(2)-ksi_i(1)
h3=ksi_i(3)-ksi_i(2)
h32=ksi_i(3)-ksi_i(1)

ll(2)=2.0_jprb*(h2/h32)*( h3**2 - h2**2 )/( h32**2 - h3**2 )
dd(2)=12.0_jprb * ( vv(1)*h3 + vv(3)*h2 - vv(2)*h32 )/( h32*(h32**2 - h3**2) )

hn=ksi_i(nlev_i)-ksi_i(nlev_i-1)
hn_1=ksi_i(nlev_i-1)-ksi_i(nlev_i-2)
hnn_1=ksi_i(nlev_i)-ksi_i(nlev_i-2)

mu(nlev_i-1)=2.0_jprb*(hn/hnn_1)*( hn_1**2 - hn**2 )/( hnn_1**2 - hn_1**2 ) 
dd(nlev_i-1)=12.0_jprb * ( vv(nlev_i)*hn_1 + vv(nlev_i-2)*hn - vv(nlev_i-1)*hnn_1)/( hnn_1*(hnn_1**2 - hn_1**2) )

CALL nrtridag(mu(3:nlev_i-1),bb(2:nlev_i-1),ll(2:nlev_i-2),dd(2:nlev_i-1),mm(1:nlev_i-2))

do i=nlev_i-1,2,-1
mm(i)=mm(i-1)
enddo

end subroutine spline_r 

!! Spline DEFINITION with non-knots n <-> n

subroutine DefSpls_r(vv,d2v,splarr,nn)

! splarr(1,:)*B^3 + splarr(2,:)*B^2 + splarr(3,:)*B + splarr(4,:)

implicit none
integer(kind=jpim), intent(in) :: nn
real(kind=jprb), intent(in)  :: vv(nn), d2v(nn)
real(kind=jprb), intent(out) :: splarr(4,nn-1)
real(kind=jprb) :: h
integer(kind=jpim) :: klo, khi
real(kind=jprb) :: h3, w2, alfa2, beta2, hn_1, wn, alfan_1, betan_1

if ( nn /= nlev_i ) stop 'DefSpls_r: nn /= nlev_i'

do klo=2,nlev_i-2
khi=klo+1
h=ksi_i(khi)-ksi_i(klo)
splarr(1,klo)= ( d2v(khi) - d2v(klo) ) * (h**2/6.0_jprb)
splarr(2,klo)=   d2v(klo) * (h**2/2.0_jprb)
splarr(3,klo)=   vv(khi) - vv(klo) - (2.0_jprb*d2v(klo)+d2v(khi)) * (h**2/6.0_jprb)
splarr(4,klo)=   vv(klo)
enddo

h3=ksi_i(3)-ksi_i(2)
w2=(ksi_i(2)-ksi_i(1))/h3
alfa2=d2v(2)*h3**2/6.0_jprb
beta2=d2v(3)*h3**2/6.0_jprb

splarr(1,1)=          ( beta2 - alfa2 ) * w2**3
splarr(2,1)= 3.0_jprb * ( alfa2 - beta2 ) * w2**3 + 3.0_jprb * alfa2 * w2**2
splarr(3,1)= 3.0_jprb * ( beta2 - alfa2 ) * w2**3 - 6.0_jprb * alfa2 * w2**2 + &
                      ( vv(3) - vv(2) - 2.0_jprb*alfa2 - beta2 ) * w2
splarr(4,1)=          ( alfa2 - beta2 ) * w2**3 + 3.0_jprb * alfa2 * w2**2 + &
                      ( vv(2) - vv(3) + 2.0_jprb*alfa2 + beta2 ) * w2 + vv(2)
   
hn_1=ksi_i(nlev_i-1) - ksi_i(nlev_i-2)
wn=(ksihat - ksi_i(nlev_i-1))/hn_1
alfan_1=d2v(nlev_i-2)*hn_1**2/6.0_jprb 
betan_1=d2v(nlev_i-1)*hn_1**2/6.0_jprb

splarr(1,nlev_i-1)= ( betan_1 - alfan_1 ) * wn**3
splarr(2,nlev_i-1)= 3.0_jprb * betan_1 * wn**2
splarr(3,nlev_i-1)= ( vv(nlev_i-1) - vv(nlev_i-2) + 2.0_jprb*betan_1 + alfan_1 ) * wn
splarr(4,nlev_i-1)= vv(nlev_i-1) 

end subroutine DefSpls_r

!!!!!!!!!!!! EVALUATIONS

function myspl(pars,n,nn,type,xx)
implicit none
integer(kind=jpim), intent(in) :: n, nn, type
real(kind=jprb), intent(in) :: pars(n,nn-1), xx
real(kind=jprb) :: myspl
real(kind=jprb) :: b, h
integer(kind=jpim) :: klo, khi
integer(kind=jpim) :: itm, ipw

if ( nn /= nlev_i ) stop 'myspl: nn /= nlev_i'

klo=max(min(nrlocate(ksi_i(1:nlev_i),xx),nlev_i-1),1)
khi=klo+1
h=ksi_i(khi)-ksi_i(klo)
b=(xx-ksi_i(klo))/h

myspl=0.0_jprb
select case (type)

!! n-1 pol
case(1)
do itm=1,n
ipw=itm - 1
myspl= myspl + pars(n-ipw,klo) * b**ipw
enddo

!! n-1 order pol + exp(-) term
case(2)
do itm=1,n-1
ipw=itm - 1
myspl= myspl + pars((n-1)-ipw,klo) * b**ipw
enddo
myspl= myspl + exp(-xx) * pars(n,klo)

!! n-1 order pol + exp(+)
case(3)
do itm=1,n-1
ipw=itm - 1
myspl= myspl + pars((n-1)-ipw,klo) * b**ipw
enddo
myspl= myspl + exp(xx) * pars(n,klo)

case default
stop 'myspl: wrong type'
end select

end function myspl

function dmyspl(pars,n,nn,type,xx)
implicit none
integer, intent(in) :: type, n, nn
real(kind=jprb), intent(in) :: pars(n,nn-1), xx
real(kind=jprb) :: dmyspl
real(kind=jprb) :: b, h
integer(kind=jpim) :: klo, khi
integer(kind=jpim) :: itm, ipw

if ( nn /= nlev_i ) stop 'dmyspl: nn /= nlev_i'

klo=max(min(nrlocate(ksi_i(1:nlev_i),xx),nlev_i-1),1)
khi=klo+1
h=ksi_i(khi)-ksi_i(klo)
b=(xx-ksi_i(klo))/h

dmyspl=0.0_jprb
select case (type)

!! nth pol
case(1)
do itm=1,n
ipw=itm - 1
if ( ipw <= 0 ) cycle
dmyspl= dmyspl + ipw * b**(ipw-1) * pars(n-ipw,klo)/h
enddo

!! n-1 order pol + exp term
case(2)
do itm=1,n-1
ipw=itm - 1
if ( ipw <= 0 ) cycle
dmyspl= dmyspl + ipw * b**(ipw-1) * pars((n-1)-ipw,klo)/h
enddo
dmyspl= dmyspl - exp(-xx) * pars(n,klo)

case default
stop 'dmyspl: wrong type'
end select

end function dmyspl

function d2myspl(pars,n,nn,type,xx)
implicit none
integer, intent(in) :: type, n, nn
real(kind=jprb), intent(in) :: pars(n,nn-1), xx
real(kind=jprb) :: d2myspl
real(kind=jprb) :: b, h
integer(kind=jpim) :: klo, khi
integer(kind=jpim) :: itm, ipw

if ( nn /= nlev_i ) stop 'd2myspl: nn /= nlev_i'

klo=max(min(nrlocate(ksi_i(1:nlev_i),xx),nlev_i-1),1)
khi=klo+1
h=ksi_i(khi)-ksi_i(klo)
b=(xx-ksi_i(klo))/h

d2myspl=0.0_jprb
select case (type)

!! nth pol
case(1)
do itm=1,n
ipw=itm - 1
if ( ipw-1 <= 0 ) cycle
d2myspl= d2myspl + ipw*(ipw-1) * b**(ipw-2) * pars(n-ipw,klo)/h**2
enddo

!! n-1 order pol + exp term
case(2)
do itm=1,n-1
ipw=itm - 1
if ( ipw-1 <= 0 ) cycle
d2myspl= d2myspl + ipw*(ipw-1) * b**(ipw-2) * pars((n-1)-ipw,klo)/h**2
enddo
d2myspl= d2myspl + exp(-xx) * pars(n,klo)

case default
stop 'd2myspl: wrong type'
end select

end function d2myspl

!!!!! integral ops : J

function Spl_J(alfa1,alfa2,nn)
implicit none
real(kind=jprb) :: Spl_J
real(kind=jprb), intent(in) :: alfa1(4,nn-1), alfa2(4,nn-1)
!! alfa(1) -> 3rd power
!! alfa(2) -> 2nd power
!! alfa(3) -> 1st power
!! alfa(4) -> 0th power

integer, intent(in) :: nn
real(kind=jprb) :: h
integer(kind=jpim) :: klo, khi, i, j 

if ( nn /= nlev_i ) stop 'Spl_J: nn /= nlev_i'

Spl_J=0.0_jprb

do klo=1,nlev_i-1
khi=klo+1
h=ksi_i(khi)-ksi_i(klo)
do i=1,4
do j=1,4
Spl_J= Spl_J + h * alfa1(i,klo)*alfa2(j,klo)/((4.0_jprb-i)+(4.0_jprb-j)+1.0_jprb) 
enddo
enddo
enddo

end function Spl_J

!!!!! Other integral ops :  Gop, GopExp, Gop2 , Sop

function Spl_Gop(alfa,nn,ll)

! G operator on a (piece-wise) 3rd order pol

implicit none
real(kind=jprb) :: Spl_Gop(5)
!! Spl_Gop(1) -> 4th power
!! Spl_Gop(2) -> 3rd power
!! Spl_Gop(3) -> 2nd power
!! Spl_Gop(4) -> 1st power
!! Spl_Gop(5) -> 0th power

real(kind=jprb), intent(in) :: alfa(4,nn-1)
!! alfa(1) -> 3rd power
!! alfa(2) -> 2nd power
!! alfa(3) -> 1st power
!! alfa(4) -> 0th power

integer, intent(in) :: nn, ll
real(kind=jprb) :: h
integer(kind=jpim) :: klo, khi

if ( nn /= nlev_i ) stop 'Spl_Gop: nn /= nlev_i'
if ( ll >= nlev_i ) stop 'Spl_Gop: ll >= nlev_i'

Spl_Gop=0.0_jprb

do klo=ll,nlev_i-1
khi=klo+1
h=ksi_i(khi)-ksi_i(klo)
Spl_Gop(5)=Spl_Gop(5) + h * ( alfa(4,klo) + alfa(3,klo)/2.0_jprb + alfa(2,klo)/3.0_jprb + alfa(1,klo)/4.0_jprb )
enddo

h=ksi_i(ll+1)-ksi_i(ll)

Spl_Gop(1)= -h * alfa(1,ll)/4.0_jprb
Spl_Gop(2)= -h * alfa(2,ll)/3.0_jprb
Spl_Gop(3)= -h * alfa(3,ll)/2.0_jprb
Spl_Gop(4)= -h * alfa(4,ll)

end function Spl_Gop

function Spl_Gop2(alfa,nn,ll)

! G operator on a (piece-wise) 4th order pol

implicit none
real(kind=jprb) :: Spl_Gop2(6)
!! Spl_Gop(1) -> 5th power
!! Spl_Gop(2) -> 4th power
!! Spl_Gop(3) -> 3rd power
!! Spl_Gop(4) -> 2nd power
!! Spl_Gop(5) -> 1st power
!! Spl_Gop(6) -> 0th power

real(kind=jprb), intent(in) :: alfa(5,nn-1)
!! alfa(1) -> 4th power
!! alfa(2) -> 3rd power
!! alfa(3) -> 2nd power
!! alfa(4) -> 1st power
!! alfa(5) -> 0th power 

integer, intent(in) :: nn, ll
real(kind=jprb) :: h
integer(kind=jpim) :: klo, khi

if ( nn /= nlev_i ) stop 'Spl_Gop2: nn /= nlev_i'
if ( ll >= nlev_i ) stop 'Spl_Gop2: ll >= nlev_i'

Spl_Gop2=0.0_jprb

do klo=ll,nlev_i-1
khi=klo+1
h=ksi_i(khi)-ksi_i(klo)
Spl_Gop2(6)=Spl_Gop2(6) + h * ( alfa(5,klo) + alfa(4,klo)/2.0_jprb + alfa(3,klo)/3.0_jprb + alfa(2,klo)/4.0_jprb + alfa(1,klo)/5.0_jprb )
enddo

h=ksi_i(ll+1)-ksi_i(ll)

Spl_Gop2(1)= -h * alfa(1,ll)/5.0_jprb
Spl_Gop2(2)= -h * alfa(2,ll)/4.0_jprb
Spl_Gop2(3)= -h * alfa(3,ll)/3.0_jprb
Spl_Gop2(4)= -h * alfa(4,ll)/2.0_jprb
Spl_Gop2(5)= -h * alfa(5,ll)

end function Spl_Gop2

function Spl_GopExp(alfa,nn,ll)

! G operator on a (piece-wise) 3rd order pol + exp term

implicit none
real(kind=jprb) :: Spl_GopExp(6)
!! Spl_GopExp(1) -> 4th power
!! Spl_GopExp(2) -> 3rd power
!! Spl_GopExp(3) -> 2nd power
!! Spl_GopExp(4) -> 1st power
!! Spl_GopExp(5) -> 0th power
!! Spl_GopExp(6) -> exp(-z) term

real(kind=jprb), intent(in) :: alfa(5,nn-1)
!! alfa(1) ->  3rd power
!! alfa(2) -> 2nd power
!! alfa(3) -> 1st power
!! alfa(4) -> 0th power
!! alfa(5) -> exp(-z) term

integer, intent(in) :: nn, ll
real(kind=jprb) :: h
integer(kind=jpim) :: klo, khi

if ( nn /= nlev_i ) stop 'Spl_GopExp: nn /= nlev_i'
if ( ll >= nlev_i ) stop 'Spl_GopExp: ll >= nlev_i'

Spl_GopExp=0.0_jprb

do klo=ll+1,nlev_i-1
khi=klo+1
h=ksi_i(khi)-ksi_i(klo)
Spl_GopExp(5)=Spl_GopExp(5) + h * ( alfa(4,klo) + alfa(3,klo)/2.0_jprb + alfa(2,klo)/3.0_jprb + alfa(1,klo)/4.0_jprb ) &
                        +       alfa(5,klo) * ( exp(-ksi_i(klo)) - exp(-ksi_i(khi)) )
enddo
h=ksi_i(ll+1)-ksi_i(ll)
Spl_GopExp(5)=Spl_GopExp(5) + h * ( alfa(4,ll) + alfa(3,ll)/2.0_jprb + alfa(2,ll)/3.0_jprb + alfa(1,ll)/4.0_jprb ) &
                        -       alfa(5,ll) * exp(-ksi_i(ll+1))

Spl_GopExp(1)= -h * alfa(1,ll)/4.0_jprb
Spl_GopExp(2)= -h * alfa(2,ll)/3.0_jprb
Spl_GopExp(3)= -h * alfa(3,ll)/2.0_jprb
Spl_GopExp(4)= -h * alfa(4,ll)
Spl_GopExp(6)=      alfa(5,ll)

end function Spl_GopExp


function Spl_Sop(alfa,nn,ll)

! S operator on a (piece-wise) 3rd order pol

implicit none
real(kind=jprb) :: Spl_Sop(5)
!! Spl_Sop(1) -> 3rd power
!! Spl_Sop(2) -> 2nd power
!! Spl_Sop(3) -> 1st power
!! Spl_Sop(4) -> 0th power
!! Spl_Sop(5) -> exp(-xi) term

real(kind=jprb), intent(in) :: alfa(4,nn-1)
!! alfa(1) -> 3rd power
!! alfa(2) -> 2nd power
!! alfa(3) -> 1st power
!! alfa(4) -> 0th power

integer, intent(in) :: nn, ll
real(kind=jprb) :: h
integer(kind=jpim) :: klo, khi
real(kind=jprb) :: h2, pp0, pp1

if ( nn /= nlev_i ) stop 'Spl_Sop: nn /= nlev_i'
if ( ll >= nlev_i ) stop 'Spl_Sop: ll >= nlev_i'
 
Spl_Sop=0.0_jprb

do klo=1,ll-1
khi=klo+1
h=ksi_i(khi)-ksi_i(klo)
pp1= alfa(4,klo) + &
     alfa(3,klo) * ( 1.0_jprb - 1.0_jprb/h ) + &
     alfa(2,klo) * ( 1.0_jprb - 2.0_jprb/h + 2.0_jprb/h**2 ) + &
     alfa(1,klo) * ( 1.0_jprb - 3.0_jprb/h + 6.0_jprb/h**2 - 6.0_jprb/h**3 )
pp0= alfa(4,klo) - alfa(3,klo) *  1.0_jprb/h  + alfa(2,klo) * 2.0_jprb/h**2 - alfa(1,klo) * 6.0_jprb/h**3
Spl_Sop(5)=Spl_Sop(5) + exp(ksi_i(khi)) * pp1 - exp(ksi_i(klo)) * pp0 
enddo

h=ksi_i(ll+1)-ksi_i(ll)
pp0= alfa(4,ll) - alfa(3,ll) *  1.0_jprb/h  + alfa(2,ll) * 2.0_jprb/h**2 - alfa(1,ll) * 6.0_jprb/h**3
Spl_Sop(5)=Spl_Sop(5) - exp(ksi_i(ll)) * pp0

Spl_Sop(1)=  alfa(1,ll)
Spl_Sop(2)=  alfa(2,ll) - alfa(1,ll)*3.0_jprb/h
Spl_Sop(3)=  alfa(3,ll) - alfa(2,ll)*2.0_jprb/h + alfa(1,ll)*6.0_jprb/h**2
Spl_Sop(4)=  alfa(4,ll) - alfa(3,ll)/h        + alfa(2,ll)*2.0_jprb/h**2 - alfa(1,ll)*6.0_jprb/h**3

end function Spl_Sop


function Spl_SADop(alfa,nn,ll)

! SAD operator on a (piece-wise) 3rd order pol

implicit none
real(kind=jprb) :: Spl_SADop(5)
!! Spl_SADop(1) -> 3rd power
!! Spl_SADop(2) -> 2nd power
!! Spl_SADop(3) -> 1st power
!! Spl_SADop(4) -> 0th power
!! Spl_SADop(5) -> exp(xi) term

real(kind=jprb), intent(in) :: alfa(4,nn-1)
!! alfa(1) -> 3rd power
!! alfa(2) -> 2nd power
!! alfa(3) -> 1st power
!! alfa(4) -> 0th power

integer, intent(in) :: nn, ll
real(kind=jprb) :: h
integer(kind=jpim) :: klo, khi
real(kind=jprb) :: h2, pp0, pp1

if ( nn /= nlev_i ) stop 'Spl_Sop: nn /= nlev_i'
if ( ll >= nlev_i ) stop 'Spl_Sop: ll >= nlev_i'

Spl_SADop=0.0_jprb

do klo=ll+1,nlev_i-1
khi=klo+1
h=ksi_i(khi)-ksi_i(klo)
pp1= alfa(4,klo) + &
     alfa(3,klo) * ( 1.0_jprb + 1.0_jprb/h ) + &
     alfa(2,klo) * ( 1.0_jprb + 2.0_jprb/h + 2.0_jprb/h**2 ) + &
     alfa(1,klo) * ( 1.0_jprb + 3.0_jprb/h + 6.0_jprb/h**2 + 6.0_jprb/h**3 )
pp1=-pp1
pp0= alfa(4,klo) + alfa(3,klo) *  1.0_jprb/h  + alfa(2,klo) * 2.0_jprb/h**2 + alfa(1,klo) * 6.0_jprb/h**3
pp0=-pp0
Spl_SADop(5)=Spl_SADop(5) + exp(-ksi_i(khi)) * pp1 - exp(-ksi_i(klo)) * pp0
enddo

h=ksi_i(ll+1)-ksi_i(ll)
pp1= alfa(4,ll) + &
     alfa(3,ll) * ( 1.0_jprb + 1.0_jprb/h ) + &
     alfa(2,ll) * ( 1.0_jprb + 2.0_jprb/h + 2.0_jprb/h**2 ) + &
     alfa(1,ll) * ( 1.0_jprb + 3.0_jprb/h + 6.0_jprb/h**2 + 6.0_jprb/h**3 )
pp1=-pp1
Spl_SADop(5)=Spl_SADop(5) + exp(-ksi_i(ll+1)) * pp1

Spl_SADop(1)=  alfa(1,ll)
Spl_SADop(2)=  alfa(2,ll) + alfa(1,ll)*3.0_jprb/h
Spl_SADop(3)=  alfa(3,ll) + alfa(2,ll)*2.0_jprb/h + alfa(1,ll)*6.0_jprb/h**2
Spl_SADop(4)=  alfa(4,ll) + alfa(3,ll)/h        + alfa(2,ll)*2.0_jprb/h**2 + alfa(1,ll)*6.0_jprb/h**3

end function Spl_SADop



function Spl_Sop2(alfa,nn,ll)

! S operator on a (piece-wise) 4th order pol

implicit none
real(kind=jprb) :: Spl_Sop2(6)
!! Spl_Sop2(1) -> 4th power
!! Spl_Sop2(2) -> 3rd power
!! Spl_Sop2(3) -> 2nd power
!! Spl_Sop2(4) -> 1st power
!! Spl_Sop2(5) -> 0th  
!! Spl_Sop2(6) -> exp(-xi) term

real(kind=jprb), intent(in) :: alfa(5,nn-1)
!! alfa(1) -> 4th power
!! alfa(2) -> 3rd power
!! alfa(3) -> 2nd power
!! alfa(4) -> 1st power
!! alfa(5) -> 0th

integer, intent(in) :: nn, ll
real(kind=jprb) :: h
integer(kind=jpim) :: klo, khi
real(kind=jprb) :: h2, pp0, pp1

if ( nn /= nlev_i ) stop 'Spl_Sop2: nn /= nlev_i'
if ( ll >= nlev_i ) stop 'Spl_Sop2: ll >= nlev_i'

Spl_Sop2=0.0_jprb

do klo=1,ll-1
khi=klo+1
h=ksi_i(khi)-ksi_i(klo)
pp1= alfa(5,klo) + &
     alfa(4,klo) * ( 1.0_jprb - 1.0_jprb/h ) + &
     alfa(3,klo) * ( 1.0_jprb - 2.0_jprb/h + 2.0_jprb/h**2 ) + &
     alfa(2,klo) * ( 1.0_jprb - 3.0_jprb/h + 6.0_jprb/h**2 - 6.0_jprb/h**3 ) + &
     alfa(1,klo) * ( 1.0_jprb - 4.0_jprb/h + 12.0_jprb/h**2 - 24.0_jprb/h**3 + 24.0_jprb/h**4 )
pp0= alfa(5,klo) - alfa(4,klo)*1.0_jprb/h  + alfa(3,klo)*2.0_jprb/h**2 - alfa(2,klo)*6.0_jprb/h**3 + alfa(1,klo)*24.0_jprb/h**4
Spl_Sop2(6)=Spl_Sop2(6) + exp(ksi_i(khi)) * pp1 - exp(ksi_i(klo)) * pp0
enddo

h=ksi_i(ll+1)-ksi_i(ll)
pp0= alfa(5,ll) - alfa(4,ll)*1.0_jprb/h  + alfa(3,ll)*2.0_jprb/h**2 - alfa(2,ll)*6.0_jprb/h**3 + alfa(1,ll)*24.0_jprb/h**4
Spl_Sop2(6)=Spl_Sop2(6) - exp(ksi_i(ll)) * pp0

Spl_Sop2(1)=  alfa(1,ll)
Spl_Sop2(2)=  alfa(2,ll) - alfa(1,ll)*4.0_jprb/h
Spl_Sop2(3)=  alfa(3,ll) - alfa(2,ll)*3.0_jprb/h + alfa(1,ll)*12.0_jprb/h**2
Spl_Sop2(4)=  alfa(4,ll) - alfa(3,ll)*2.0_jprb/h + alfa(2,ll)*6.0_jprb/h**2 - alfa(1,ll)*24.0_jprb/h**3
Spl_Sop2(5)=  alfa(5,ll) - alfa(4,ll)*1.0_jprb/h + alfa(3,ll)*2.0_jprb/h**2 - alfa(2,ll)*6.0_jprb/h**3  + alfa(1,ll)*24.0_jprb/h**4 

end function Spl_Sop2

!!!!! Diferential ops

function Spl_Lop(alfa,nn,ll)

! L operator on a (piece-wise) third order pol

implicit none
real(kind=jprb), intent(in) :: alfa(4,nn-1)
!! (1) -> 3rd power
!! (2) -> 2nd power
!! (3) -> 1st power
!! (4) -> 0th power

integer, intent(in) :: nn, ll
real(kind=jprb) :: Spl_Lop(3)
real(kind=jprb) :: h

if ( nn /= nlev_i ) stop 'Spl_Lop: nn /= nlev_i'
if ( ll >= nlev_i ) stop 'Spl_Lop: ll >= nlev_i'

Spl_Lop=0.0_jprb

h=ksi_i(ll+1)-ksi_i(ll)
Spl_Lop(1)= 3.0_jprb*alfa(1,ll)/h
Spl_lop(2)= 6.0_jprb*alfa(1,ll)/h**2 + 2.0_jprb*alfa(2,ll)/h
Spl_Lop(3)= 2.0_jprb*alfa(2,ll)/h**2 + alfa(3,ll)/h

end function Spl_Lop

function Spl_Dop(alfa,nn,ll)

! D operator on a (piece-wise) third order pol

implicit none
real(kind=jprb), intent(in) :: alfa(4,nn-1)
!! (1) -> 3rd power
!! (2) -> 2nd power
!! (3) -> 1st power
!! (4) -> 0th power

integer, intent(in) :: nn, ll
real(kind=jprb) :: Spl_Dop(3)
real(kind=jprb) :: h

if ( nn /= nlev_i ) stop 'Spl_Dop: nn /= nlev_i'

Spl_Dop=0.0_jprb

h=ksi_i(ll+1)-ksi_i(ll)
Spl_Dop(1)= 3.0_jprb*alfa(1,ll)/h
Spl_Dop(2)= 2.0_jprb*alfa(2,ll)/h
Spl_Dop(3)=        alfa(3,ll)/h

end function Spl_Dop

function Spl_D2op(alfa,nn,ll)

! D2 operator on a (piece-wise) third order pol

implicit none
real(kind=jprb), intent(in) :: alfa(4,nn-1)
!! (1) -> 3rd power
!! (2) -> 2nd power
!! (3) -> 1st power
!! (4) -> 0th power

integer, intent(in) :: nn, ll
real(kind=jprb) :: Spl_D2op(2)
real(kind=jprb) :: h

if ( nn /= nlev_i ) stop 'Spl_D2op: nn /= nlev_i'

Spl_D2op=0.0_jprb

h=ksi_i(ll+1)-ksi_i(ll)
Spl_D2op(1)= 6.0_jprb*alfa(1,ll)/h**2 
Spl_D2op(2)= 2.0_jprb*alfa(2,ll)/h**2

end function Spl_D2op

!!!
!!! quadratures with GF kernels 

function CTRe(ic,ip,bb)

implicit none

real(kind=jprb) :: CTRe 
real(kind=jprb), intent(in) :: bb
integer, intent(in) :: ic, ip
real(kind=jprb) :: d0p, d1p, d2p, d3p, xi_inc

CTRe=0.0_jprb
if ( ip < 1 .or. ip > nlev_i-1 ) return

xi_inc=ksi_i(ip+1)-ksi_i(ip)

d0p=(Spl_rhsGW(4,ip) + Spl_rhsGW(3,ip) * bb + Spl_rhsGW(2,ip) * bb**2 + Spl_rhsGW(1,ip) * bb**3)
d1p=(Spl_rhsGW(3,ip) + 2.0_jprb * Spl_rhsGW(2,ip) * bb + 3.0_jprb * Spl_rhsGW(1,ip) * bb**2)/xi_inc
d2p=(2.0_jprb * Spl_rhsGW(2,ip) + 6.0_jprb * Spl_rhsGW(1,ip) * bb)/xi_inc**2
d3p=6.0_jprb * Spl_rhsGW(1,ip)/xi_inc**3

SELECT CASE (ic)

CASE (1)

CTRe= ( d0p + d2p * ( VDAr1**2 + VDAr2**2 )/(VDAr1*VDAr2)**2 ) 

CASE (2)

CTRe= ( d1p + d3p * ( VDAr1**2 + VDAr2**2 )/(VDAr1*VDAr2)**2 )

CASE (3)

CTRe= d2p 

CASE (4)

CTRe= ( 1.0_jprb - (  VDAr1**2 + VDAr2**2 ) ) * ( d0p - d1p )  + &
      ( (  VDAr1**2 + VDAr2**2 ) - ( sumRR - VDAr1*VDAr2/sumRR ) * (  VDAr1**3 + VDAr2**3 ) ) * ( d2p - d3p )/(VDAr1*VDAr2)**2 

CTRe= CTRe/(1.0_jprb - VDAr1**2)/(1.0_jprb - VDAr2**2)

END SELECT

CTRe= CTRe/(VDAr1*VDAr2)**2

end function CTRe

!!!!

function Qr(rr,ip,bb)

implicit none

real(kind=jprb) :: Qr
real(kind=jprb), intent(in) :: rr, bb 
integer, intent(in) :: ip
real(kind=jprb) :: d0p, d1p, d2p, d3p
real(kind=jprb) :: p0, p1, p2, p3, xi_inc

Qr=0.0_jprb
if ( abs(rr) < epsilon(rr) ) stop 'Qr: abs(rr) < epsilon(rr)' 
if ( ip < 1 .or. ip > nlev_i-1 ) return

xi_inc=ksi_i(ip+1)-ksi_i(ip)

p0=1.0_jprb/rr
p1=bb/rr    - 1.0_jprb/xi_inc/rr**2
p2=bb**2/rr - 2.0_jprb*bb/xi_inc/rr**2    + 2.0_jprb/xi_inc**2/rr**3
p3=bb**3/rr - 3.0_jprb*bb**2/xi_inc/rr**2 + 6.0_jprb*bb/xi_inc**2/rr**3 - 6.0_jprb/xi_inc**3/rr**4

Qr= Spl_rhsGW(4,ip) * p0 + Spl_rhsGW(3,ip) * p1 + &
    Spl_rhsGW(2,ip) * p2 + Spl_rhsGW(1,ip) * p3

d0p=(Spl_rhsGW(4,ip) + Spl_rhsGW(3,ip) * bb + Spl_rhsGW(2,ip) * bb**2 + Spl_rhsGW(1,ip) * bb**3)
d1p=(Spl_rhsGW(3,ip) + 2.0_jprb * Spl_rhsGW(2,ip) * bb + 3.0_jprb * Spl_rhsGW(1,ip) * bb**2)/xi_inc
d2p=(2.0_jprb * Spl_rhsGW(2,ip) + 6.0_jprb * Spl_rhsGW(1,ip) * bb)/xi_inc**2
d3p=6.0_jprb * Spl_rhsGW(1,ip)/xi_inc**3

Qr= d0p/rr - d1p/rr**2 + d2p/rr**3 - d3p/rr**4
! Qr= d0p/rr - d1p/rr**2 + d2p/rr**3 

end function Qr

function QDp(xx,ip,bb)

implicit none

real(kind=jprb) :: QDp
real(kind=jprb), intent(in) :: xx, bb
integer, intent(in) :: ip
!
real(kind=jprb) :: d0p, d1p, d2p, d3p, xi_inc
real(kind=jprb) :: c0, c1, c2, c3, aux

QDp=0.0_jprb
if ( ip < 1 .or. ip > nlev_i-1 ) return

xi_inc=ksi_i(ip+1)-ksi_i(ip)

d0p=(Spl_rhsGW(4,ip) + Spl_rhsGW(3,ip) * bb + Spl_rhsGW(2,ip) * bb**2 + Spl_rhsGW(1,ip) * bb**3)
d1p=(Spl_rhsGW(3,ip) + 2.0_jprb * Spl_rhsGW(2,ip) * bb + 3.0_jprb * Spl_rhsGW(1,ip) * bb**2)/xi_inc
d2p=(2.0_jprb * Spl_rhsGW(2,ip) + 6.0_jprb * Spl_rhsGW(1,ip) * bb)/xi_inc**2
d3p=6.0_jprb * Spl_rhsGW(1,ip)/xi_inc**3

aux=-xx
if ( difRR > sqrt(2.0_jprb*epsilon(xx)) ) aux=(exp(-difRR*xx) - 1.0_jprb)/difRR

c0=( 1.0_jprb + sumRR * ( aux + exp(-difRR*xx)/VDAr2 ) )
c0=c0 * (1.0_jprb/VDAr1)

c1=( 1.0_jprb + sumRR * ( aux + (sumRR/VDAr2**2) * exp(-difRR*xx) ) )
c1=c1 * (1.0_jprb/VDAr1)**2

c2=( 1.0_jprb + sumRR * ( aux + (sumRR/VDAr2**2 + VDAr1**2/VDAr2**3) * exp(-difRR*xx) ) )
c2=c2 * (1.0_jprb/VDAr1)**3

c3=( 1.0_jprb + sumRR * ( aux + (sumRR/VDAr2**2 + VDAr1**2/VDAr2**3 + VDAr1**3/VDAr2**4) * exp(-difRR*xx) ) )
c3=c3 * (1.0_jprb/VDAr1)**4

QDp= c0 * d0p - c1 * d1p + c2 * d2p - c3 * d3p
! QDp= c0 * d0p - c1 * d1p + c2 * d2p
 
end function QDp

function QDm(xx,ip,bb)

implicit none

real(kind=jprb) :: QDm
real(kind=jprb), intent(in) :: xx, bb
integer, intent(in) :: ip
!
real(kind=jprb) :: d0p, d1p, d2p, d3p, xi_inc
real(kind=jprb) :: c0, c1, c2, c3, aux

QDm=0.0_jprb
if ( ip < 1 .or. ip > nlev_i-1 ) return

xi_inc=ksi_i(ip+1)-ksi_i(ip)

d0p=(Spl_rhsGW(4,ip) + Spl_rhsGW(3,ip) * bb + Spl_rhsGW(2,ip) * bb**2 + Spl_rhsGW(1,ip) * bb**3)
d1p=(Spl_rhsGW(3,ip) + 2.0_jprb * Spl_rhsGW(2,ip) * bb + 3.0_jprb * Spl_rhsGW(1,ip) * bb**2)/xi_inc
d2p=(2.0_jprb * Spl_rhsGW(2,ip) + 6.0_jprb * Spl_rhsGW(1,ip) * bb)/xi_inc**2
d3p=6.0_jprb * Spl_rhsGW(1,ip)/xi_inc**3

aux=-xx
if ( difRR > sqrt(2.0_jprb*epsilon(xx)) ) aux=(exp(-difRR*xx) - 1.0_jprb)/difRR

c0=( 1.0_jprb + sumRR * ( -aux + exp(-difRR*xx)/VDAr1 ) )
c0=c0 * (1.0_jprb/VDAr2)

c1=( 1.0_jprb + sumRR * ( -aux + (sumRR/VDAr1**2) * exp(-difRR*xx) ) )
c1=c1 * (1.0_jprb/VDAr2)**2

c2=( 1.0_jprb + sumRR * ( -aux + (sumRR/VDAr1**2 + VDAr2**2/VDAr1**3) * exp(-difRR*xx) ) )
c2=c2 * (1.0_jprb/VDAr2)**3

c3=( 1.0_jprb + sumRR * ( -aux + (sumRR/VDAr1**2 + VDAr2**2/VDAr1**3 + VDAr2**3/VDAr1**4) * exp(-difRR*xx) ) )
c3=c3 * (1.0_jprb/VDAr2)**4

QDm= -( c0 * d0p + c1 * d1p + c2 * d2p + c3 * d3p )
! QDm= -( c0 * d0p + c1 * d1p + c2 * d2p )

end function QDm

function Qodd(rr,ip,bb)

implicit none

real(kind=jprb) :: Qodd
real(kind=jprb), intent(in) :: rr, bb
integer, intent(in) :: ip
!
real(kind=jprb) :: d0p, d2p, xi_inc

Qodd=0.0_jprb
if ( abs(rr) < epsilon(rr) ) stop 'Qodd: abs(rr) < epsilon(rr)' 
if ( ip < 1 .or. ip > nlev_i-1 ) return

xi_inc=ksi_i(ip+1)-ksi_i(ip)

d0p=(Spl_rhsGW(4,ip) + Spl_rhsGW(3,ip) * bb + Spl_rhsGW(2,ip) * bb**2 + Spl_rhsGW(1,ip) * bb**3)/rr
d2p=(2.0_jprb * Spl_rhsGW(2,ip) + 6.0_jprb * Spl_rhsGW(1,ip) * bb)/xi_inc**2/rr**3

Qodd=d0p + d2p

end function Qodd

function Qeven(rr,ip,bb)

implicit none

real(kind=jprb) :: Qeven
real(kind=jprb), intent(in) :: rr, bb
integer, intent(in) :: ip
!
real(kind=jprb) :: d1p, d3p, xi_inc

Qeven=0.0_jprb
if ( abs(rr) < epsilon(rr) ) stop 'Qeven: abs(rr) < epsilon(rr)' 
if ( ip < 1 .or. ip > nlev_i-1 ) return

xi_inc=ksi_i(ip+1)-ksi_i(ip)

d1p=(Spl_rhsGW(3,ip) + 2.0_jprb * Spl_rhsGW(2,ip) * bb + 3.0_jprb * Spl_rhsGW(1,ip) * bb**2)/xi_inc/rr**2
d3p=6.0_jprb * Spl_rhsGW(1,ip)/xi_inc**3/rr**4

Qeven=-(d1p + d3p) 

end function Qeven

!!!!!!!!!!!

function Feven(ip,bb)

implicit none

real(kind=jprb) :: Feven
real(kind=jprb), intent(in) :: bb
integer, intent(in) :: ip
!
real(kind=jprb) :: rr, d1p, d3p, xi_inc

Feven=0.0_jprb
rr=(VDArr**2 + VDAri**2)
if ( abs(rr) < epsilon(rr) ) stop 'Feven: abs(rr) < epsilon(rr)' 
if ( ip < 1 .or. ip > nlev_i-1 ) return

xi_inc=ksi_i(ip+1)-ksi_i(ip)

d1p=(Spl_rhsGW(3,ip) + 2.0_jprb * Spl_rhsGW(2,ip) * bb + 3.0_jprb * Spl_rhsGW(1,ip) * bb**2)*(VDArr**2 - VDAri**2)/xi_inc/rr**2
d3p=6.0_jprb * Spl_rhsGW(1,ip)*(VDArr**4 - 6.0_jprb*(VDArr*VDAri)**2 + VDAri**4)/xi_inc**3/rr**4

Feven=-(d1p + d3p)

end function Feven

function Fodd(ip,bb)

implicit none

real(kind=jprb) :: Fodd
real(kind=jprb), intent(in) :: bb
integer, intent(in) :: ip
!
real(kind=jprb) :: rr, d0p, d2p, xi_inc

Fodd=0.0_jprb
rr=(VDArr**2 + VDAri**2)
if ( abs(rr) < epsilon(rr) ) stop 'Fodd: abs(rr) < epsilon(rr)' 
if ( ip < 1 .or. ip > nlev_i-1 ) return

xi_inc=ksi_i(ip+1)-ksi_i(ip)

d0p=(Spl_rhsGW(4,ip) + Spl_rhsGW(3,ip) * bb + Spl_rhsGW(2,ip) * bb**2 + Spl_rhsGW(1,ip) * bb**3)*VDArr/rr
d2p=(2.0_jprb * Spl_rhsGW(2,ip) + 6.0_jprb * Spl_rhsGW(1,ip) * bb)*(VDArr**3 - 3.0_jprb*VDArr*VDAri**2)/xi_inc**2/rr**3

Fodd=d0p + d2p

end function Fodd

function Geven(ip,bb)

implicit none

real(kind=jprb) :: Geven
real(kind=jprb), intent(in) :: bb
integer, intent(in) :: ip
!
real(kind=jprb) :: rr, d0p, d2p, xi_inc

Geven=0.0_jprb
rr=(VDArr**2 + VDAri**2)
if ( abs(rr) < epsilon(rr) ) stop 'Geven: abs(rr) < epsilon(rr)' 
if ( ip < 1 .or. ip > nlev_i-1 ) return

xi_inc=ksi_i(ip+1)-ksi_i(ip)

d0p=(Spl_rhsGW(4,ip) + Spl_rhsGW(3,ip) * bb + Spl_rhsGW(2,ip) * bb**2 + Spl_rhsGW(1,ip) * bb**3)*VDAri/rr
d2p=(2.0_jprb * Spl_rhsGW(2,ip) + 6.0_jprb * Spl_rhsGW(1,ip) * bb)*(3.0_jprb*VDAri*VDArr**2 - VDAri**3)/xi_inc**2/rr**3

Geven=-(d0p + d2p)

end function Geven

function Godd(ip,bb)

implicit none

real(kind=jprb) :: Godd
real(kind=jprb), intent(in) :: bb
integer, intent(in) :: ip
!
real(kind=jprb) :: rr, d1p, d3p, xi_inc

Godd=0.0_jprb
rr=(VDArr**2 + VDAri**2)
if ( abs(rr) < epsilon(rr) ) stop 'Godd: abs(rr) < epsilon(rr)' 
if ( ip < 1 .or. ip > nlev_i-1 ) return

xi_inc=ksi_i(ip+1)-ksi_i(ip)

d1p=(Spl_rhsGW(3,ip) + 2.0_jprb * Spl_rhsGW(2,ip) * bb + 3.0_jprb * Spl_rhsGW(1,ip) * bb**2)*(2.0_jprb*VDArr*VDAri)/xi_inc/rr**2
d3p=6.0_jprb * Spl_rhsGW(1,ip)*4.0_jprb*(VDAri*VDArr**3 - VDArr*VDAri**3)/xi_inc**3/rr**4

Godd=(d1p + d3p)

end function Godd

function lGeven(ip,bb)

implicit none

real(kind=jprb) :: lGeven
real(kind=jprb), intent(in) :: bb
integer, intent(in) :: ip
!
real(kind=jprb) :: rr, d0p, d2p, xi_inc

lGeven=0.0_jprb
rr=(VDArr**2 + VDAri**2)
if ( abs(rr) < epsilon(rr) ) stop 'lGeven: abs(rr) < epsilon(rr)' 
if ( ip < 1 .or. ip > nlev_i-1 ) return

xi_inc=ksi_i(ip+1)-ksi_i(ip)

d0p=(Spl_rhsGW(4,ip) + Spl_rhsGW(3,ip) * bb + Spl_rhsGW(2,ip) * bb**2 + Spl_rhsGW(1,ip) * bb**3)/rr
d2p=(2.0_jprb * Spl_rhsGW(2,ip) + 6.0_jprb * Spl_rhsGW(1,ip) * bb)*(3.0_jprb*VDArr**2 - VDAri**2)/xi_inc**2/rr**3

lGeven=-(d0p + d2p)

end function lGeven

function lGodd(ip,bb)

implicit none

real(kind=jprb) :: lGodd
real(kind=jprb), intent(in) :: bb
integer, intent(in) :: ip
!
real(kind=jprb) :: rr, d1p, d3p, xi_inc

lGodd=0.0_jprb
rr=(VDArr**2 + VDAri**2)
if ( abs(rr) < epsilon(rr) ) stop 'lGodd: abs(rr) < epsilon(rr)' 
if ( ip < 1 .or. ip > nlev_i-1 ) return

xi_inc=ksi_i(ip+1)-ksi_i(ip)

d1p=(Spl_rhsGW(3,ip) + 2.0_jprb * Spl_rhsGW(2,ip) * bb + 3.0_jprb * Spl_rhsGW(1,ip) * bb**2)*(2.0_jprb*VDArr)/xi_inc/rr**2
d3p=6.0_jprb * Spl_rhsGW(1,ip)*4.0_jprb*(VDArr**3 - VDArr*VDAri**2)/xi_inc**3/rr**4

lGodd=(d1p + d3p)

end function lGodd

function xGeven(ip,bb)

implicit none

real(kind=jprb) :: xGeven
real(kind=jprb), intent(in) :: bb
integer, intent(in) :: ip
!
real(kind=jprb) :: rr, d0p, d2p, xi_inc

xGeven=0.0_jprb
rr=(VDArr**2 + VDAri**2)
if ( abs(rr) < epsilon(rr) ) stop 'xGeven: abs(rr) < epsilon(rr)' 
if ( ip < 1 .or. ip > nlev_i-1 ) return

xi_inc=ksi_i(ip+1)-ksi_i(ip)

d0p=(Spl_rhsGW(4,ip) + Spl_rhsGW(3,ip) * bb + Spl_rhsGW(2,ip) * bb**2 + Spl_rhsGW(1,ip) * bb**3)*VDArr/rr
d2p=(2.0_jprb * Spl_rhsGW(2,ip) + 6.0_jprb * Spl_rhsGW(1,ip) * bb)*(3.0_jprb*VDArr**3 - VDArr*VDAri**2)/xi_inc**2/rr**3

xGeven=-(d0p + d2p)

end function xGeven

function xGodd(ip,bb)

implicit none

real(kind=jprb) :: xGodd
real(kind=jprb), intent(in) :: bb
integer, intent(in) :: ip
!
real(kind=jprb) :: rr, d1p, d3p, xi_inc

xGodd=0.0_jprb
rr=(VDArr**2 + VDAri**2)
if ( abs(rr) < epsilon(rr) ) stop 'xGodd: abs(rr) < epsilon(rr)' 
if ( ip < 1 .or. ip > nlev_i-1 ) return

xi_inc=ksi_i(ip+1)-ksi_i(ip)

d1p=(Spl_rhsGW(3,ip) + 2.0_jprb * Spl_rhsGW(2,ip) * bb + 3.0_jprb * Spl_rhsGW(1,ip) * bb**2)*(2.0_jprb*VDArr**2)/xi_inc/rr**2
d3p=6.0_jprb * Spl_rhsGW(1,ip)*4.0_jprb*(VDArr**4 - (VDArr*VDAri)**2)/xi_inc**3/rr**4

xGodd=(d1p + d3p)

end function xGodd

END MODULE mod_oper 
