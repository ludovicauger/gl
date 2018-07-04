subroutine GFsetup2(jm,jn)

use mod_kons,   only : jpim, jprb, RPI, hscale, ttstep, n2, GDRY, RKAPPA, KAPPAV 
use mod_nml, only : verboselev
use mod_luio, only : nout
use mod_mpi, only : myproc

use mod_greenf, only : w_gw_Fob, w_D_Fob, w_T_Fob, ow_T_Fob
use mod_greenf, only : k2, Fk, xfactor, lambda, delta, VDAr1, VDAr2, VDArr, VDAri, sumRR, difRR
use mod_greenf, only : COEF1, COEF2, COEF3, COEF4
use mod_greenf, only : mxwn, mywn, nlev_i, ksihat, ksi_i 
use mod_solbas, only : mexpl, msinx

implicit none
integer(kind=jpim), intent(in) :: jm,jn 
logical :: lprin=.FALSE.

real(kind=jprb) :: kkx, kky, scale

real(kind=jprb) :: LP, HP, B, C, BE, CE, ro, fi
real(kind=jprb) :: det, det2

!! 

if ( verboselev > 2 ) lprin=.TRUE.

kkx=jm*mxwn
kky=jn*mywn

scale=-1.0
if ( sqrt(kkx**2 + kky**2 ) > 0.0 ) then
scale=2.0_jprb*RPI/sqrt(kkx**2 + kky**2 )
scale=scale/1000.0_jprb
endif

k2=( (kkx*hscale)**2 + (kky*hscale)**2 ) * n2*ttstep*ttstep

lambda= ( 1.0_jprb + k2 * gdry * ( 1.0_jprb + (n2*ttstep*ttstep) * RKAPPA) )/(n2*ttstep*ttstep*gdry)

!!!

Fk=1.0_jprb + GDRY * k2

xfactor= Fk**2 + w_D_Fob + KAPPAV**2 * ow_T_Fob

LP= 1.0_jprb/xfactor
HP=  k2**2/xfactor

B=  2.0_jprb * lambda + 1.0_jprb
C=  lambda**2 + w_gw_Fob

BE=   GDRY**2 * w_D_Fob * HP + KAPPAV**2 * ow_T_Fob * (1.0_jprb + w_D_Fob ) * LP
CE= ( KAPPAV**2 * ow_T_Fob   + w_D_Fob ) * HP

delta= ( 4.0_jprb*lambda + 1.0_jprb + BE ) * (1.0_jprb + BE) - 4.0_jprb * ( w_gw_Fob + CE )

IF ( delta < 0.0_jprb ) THEN

fi=atan( sqrt(-delta)/(B + BE) )
ro=0.5_jprb * sqrt( (B + BE)**2 + delta**2 )

VDArr=sqrt(ro)*cos(fi*0.5_jprb)
VDAri=sqrt(ro)*sin(fi*0.5_jprb)

VDAr1=-1.0_jprb
VDAr2=VDAr1

if ( lprin ) then
write(nout(myproc),'(A,I3.3,X,I3.3,A,F7.2,2(A,E22.14))') &
                   'GFsetup2: jm, jn=',jm,jn,' scale(km)=',scale,' COMPLEX: VDArr=',VDArr,' VDAri=',VDAri
endif

det2= sinh(VDArr*ksihat)**2 + sin(VDAri*ksihat)**2  - (VDArr**2 + VDAri**2) * (msinx(ksihat))**2

det= -8.0_jprb * (VDArr**2 + VDAri**2) * 2.0_jprb*VDArr * det2

COEF1 = 2.0_jprb * ( sinh(VDArr*ksihat) * cos(VDAri*ksihat) + VDArr * msinx(ksihat) * cosh(VDArr*ksihat) )/det

COEF4 = 2.0_jprb * ( ( 2.0_jprb + (VDAri/VDArr)**2 ) * sinh(VDArr*ksihat) * cos(VDAri*ksihat) - &
                                                       cosh(VDArr*ksihat) * (VDAri/VDArr) * sin(VDAri*ksihat) )/det

COEF3 =-2.0_jprb * ( VDArr * msinx(ksihat) * exp(VDArr*ksihat) + sinh(VDArr*ksihat) * &
                                                               ( cos(VDAri*ksihat) + (VDAri/VDArr) * sin(VDAri*ksihat) ) )/det

COEF2 =-2.0_jprb * ( VDArr * msinx(ksihat) *exp(-VDArr*ksihat) + sinh(VDArr*ksihat) * &
                                                               ( cos(VDAri*ksihat) - (VDAri/VDArr) * sin(VDAri*ksihat) ) )/det

if ( lprin ) then
write(nout(myproc),'(A,I3.3,X,I3.3,A,F7.2,4(A,E22.14))') &
                   'GFsetup2: jm, jn=',jm,jn,' scale(km)=',scale,' COMPLEX: COEF1=',COEF1,' COEF2=',COEF2,' COEF3=',COEF3,' COEF4=',COEF4
endif

ELSE

VDAr1=sqrt( 0.5_jprb * ((B + BE) + sqrt(delta)) )
VDAr2=sqrt( 0.5_jprb * ((B + BE) - sqrt(delta)) )

sumRR=VDAr1 + VDAr2
difRR=VDAr1 - VDAr2

VDArr=-1.0_jprb
VDAri=VDArr

if ( lprin ) then
write(nout(myproc),'(A,I3.3,X,I3.3,A,F7.2,3(A,E22.14))') &
                   'GFsetup2: jm, jn=',jm,jn,' scale(km)=',scale,' REAL: VDAr1=',VDAr1,' VDAr2=',VDAr2,' VDAr1-VDAr2=',VDAr1-VDAr2 
endif

	IF ( difRR <= sqrt(2.0_jprb *epsilon(VDAr1)) ) THEN
	det2= 0.5_jprb * ( 1.0_jprb + exp(-2.0_jprb*sumRR*ksihat) ) -  &
                 exp(-sumRR*ksihat) * ( cosh(difRR*ksihat) +  2.0_jprb*VDAr1*VDAr2*ksihat*ksihat )
	ELSE
	det2= 0.5_jprb * ( 1.0_jprb + exp(-2.0_jprb*sumRR*ksihat) ) -  &
                 exp(-sumRR*ksihat) * ( cosh(difRR*ksihat) + 4.0_jprb * VDAr1*VDAr2 * (cosh(difRR*ksihat) - 1.0_jprb)/difRR**2 )
	ENDIF

det= -8.0_jprb * VDAr1*VDAr2 * sumRR * det2

COEF1= 2.0_jprb * (VDAr2/sumRR) * ( 1.0_jprb           - exp(-2.0_jprb*VDAr2*ksihat) ) / det

COEF4= 2.0_jprb * (VDAr1/sumRR) * ( exp(difRR*ksihat)  - exp(-sumRR*ksihat) ) / det

COEF3= 4.0_jprb * (VDAr1*VDAr2/sumRR) * mexpl(ksihat)  * exp(-sumRR*ksihat)   / det

COEF2= 4.0_jprb * (VDAr1*VDAr2/sumRR) * mexpl(ksihat)                         / det

if ( lprin ) then
write(nout(myproc),'(A,I3.3,X,I3.3,A,F7.2,4(A,E22.14))') &
                   'GFsetup2: jm, jn=',jm,jn,' scale(km)=',scale,' REAL: COEF1=',COEF1,' COEF2=',COEF2,' COEF3=',COEF3,' COEF4=',COEF4 
endif

ENDIF

end subroutine GFsetup2
