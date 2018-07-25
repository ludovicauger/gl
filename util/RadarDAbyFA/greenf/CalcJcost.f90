subroutine CalcJcost(ispec,jm,jn,lp)

use mod_kons
use mod_luio, only : nout
use mod_mpi, only : myproc

use mod_domain, only : nlevmod

use mod_greenf 
use mod_oper, only : myspl, Spl_J, spline_r, DefSpls_r 

implicit none
integer(kind=jpim), intent(in) :: ispec,jn,jm
logical, intent(in) :: lp

integer :: ii
real(kind=jprb) :: yd2(nlevmax)
real(kind=jprb) :: jo_i, jo_f, jc1, jc2, jc3, jc4
real(kind=jprb) :: gwres(nlevmax), hDres(nlevmax), Tres(nlevmax), pisres
real(kind=jprb) :: Spl_gw_Fob_res(4,nlevmax-1), Spl_hD_Fob_res(4,nlevmax-1), Spl_T_Fob_res(4,nlevmax-1)
real(kind=jprb) :: const1(nlevmax), const2(nlevmax), const3(nlevmax), const4
real(kind=jprb) :: Spl_C1(4,nlevmax-1), Spl_C2(4,nlevmax-1), Spl_C3(4,nlevmax-1)
real(kind=jprb) :: xx

! jo_i

nlev_i=nlevmod
ksi_i(1:nlev_i)=ksi(1:nlevmod)

jo_i= w_gw_Fob  * Spl_J(Spl_Fw(1:4,1:nlev_i-1),Spl_Fw(1:4,1:nlev_i-1),nlev_i) + &
      w_D_Fob   * Spl_J(Spl_FD(1:4,1:nlev_i-1),Spl_FD(1:4,1:nlev_i-1),nlev_i) + &
      w_T_Fob   * Spl_J(Spl_FT(1:4,1:nlev_i-1),Spl_FT(1:4,1:nlev_i-1),nlev_i) + &
      w_pis_Fob * Fpis**2

do ii=1,nlev_c
xx=ksi_c(ii)
gwres(ii)= myspl(Spl_Fw(1:4,1:nlev_i-1),4,nlev_i,1,xx) - gwsol(1,ii)
hDres(ii)= myspl(Spl_FD(1:4,1:nlev_i-1),4,nlev_i,1,xx) - hDsol(1,ii)
Tres(ii)=  myspl(Spl_FT(1:4,1:nlev_i-1),4,nlev_i,1,xx) - Tsol(1,ii)
enddo

pisres= Fpis - pis_sol

!! Operators on splines work on nlev_i grids
 
nlev_i=nlev_c
ksi_i(1:nlev_i)=ksi_c(1:nlev_c)

!! jo_f

yd2=0.0_jprb
CALL spline_r(gwres(1:nlev_c),yd2(1:nlev_c),nlev_c)
CALL DefSpls_r(gwres(1:nlev_c),yd2(1:nlev_c),Spl_gw_Fob_res(1:4,1:nlev_c-1),nlev_c)

yd2=0.0_jprb
CALL spline_r(hDres(1:nlev_c),yd2(1:nlev_c),nlev_c)
CALL DefSpls_r(hDres(1:nlev_c),yd2(1:nlev_c),Spl_hD_Fob_res(1:4,1:nlev_c-1),nlev_c)

yd2=0.0_jprb
CALL spline_r(gwres(1:nlev_c),yd2(1:nlev_c),nlev_c)
CALL DefSpls_r(Tres(1:nlev_c),yd2(1:nlev_c),Spl_T_Fob_res(1:4,1:nlev_c-1),nlev_c)

jo_f= w_gw_Fob  * Spl_J(Spl_gw_Fob_res(1:4,1:nlev_c-1),Spl_gw_Fob_res(1:4,1:nlev_c-1),nlev_c) + &
      w_D_Fob   * Spl_J(Spl_hD_Fob_res(1:4,1:nlev_c-1),Spl_hD_Fob_res(1:4,1:nlev_c-1),nlev_c) + &
      w_T_Fob   * Spl_J(Spl_T_Fob_res(1:4,1:nlev_c-1),Spl_T_Fob_res(1:4,1:nlev_c-1),nlev_c) + &
      w_pis_Fob * pisres**2

!! computation of the constraint cost

const1(1:nlev_c)=-lambda*gwsol(1,1:nlev_c) + gwsol(2,1:nlev_c) + gwsol(3,1:nlev_c)
const2(1:nlev_c)=-k2 * ( gwsol(1,1:nlev_c) + gdry * gwsol(2,1:nlev_c) ) + Fk * hDsol(1,1:nlev_c) 
const3(1:nlev_c)=-kappav * ( gwsol(2,1:nlev_c) - hDsol(1,1:nlev_c) ) + Tsol(1,1:nlev_c) 
const4=pis_sol + ND 

yd2=0.0_jprb
CALL spline_r(const1(1:nlev_c),yd2(1:nlev_c),nlev_c)
CALL DefSpls_r(const1(1:nlev_c),yd2(1:nlev_c),Spl_C1(1:4,1:nlev_c-1),nlev_c)

yd2=0.0_jprb
CALL spline_r(const2(1:nlev_c),yd2(1:nlev_c),nlev_c)
CALL DefSpls_r(const2(1:nlev_c),yd2(1:nlev_c),Spl_C2(1:4,1:nlev_c-1),nlev_c)

yd2=0.0_jprb
CALL spline_r(const3(1:nlev_c),yd2(1:nlev_c),nlev_c)
CALL DefSpls_r(const3(1:nlev_c),yd2(1:nlev_c),Spl_C3(1:4,1:nlev_c-1),nlev_c)


jc1= Spl_J(Spl_C1(1:4,1:nlev_c-1),Spl_C1(1:4,1:nlev_c-1),nlev_c)

jc2= Spl_J(Spl_C2(1:4,1:nlev_c-1),Spl_C2(1:4,1:nlev_c-1),nlev_c) 

jc3= Spl_J(Spl_C3(1:4,1:nlev_c-1),Spl_C3(1:4,1:nlev_c-1),nlev_c)  

jc4= const4**2

if (lp) then
do ii=1,nlev_c
write(nout(myproc),'(A10,I3.3,A1,I3.3,A,F6.4,7(x,F20.15))') &
                   'CalcJcost_',jm,'_',jn,' Constraints ',ksi_c(ii),const1(ii),const2(ii),const3(ii),const4
enddo
write(nout(myproc),'(A10,I3.3,A1,I3.3,4(A,F9.6))') &
                   'CalcJcost_',jm,'_',jn,' w_gw_Fob=',w_gw_Fob,' w_D_Fob=',w_D_Fob,' w_T_Fob=',w_T_Fob,' w_pis_Fob=',w_pis_Fob 

write(nout(myproc),'(A14,I3.3,A1,I3.3,7(X,F20.15))') 'GREPCalcJcost_',jm,'_',jn, jo_i,jo_f+jc1+jc2+jc3+jc4,jo_f,jc1,jc2,jc3,jc4

endif

!!

jcost(1,ispec)=jo_i
jcost(2,ispec)=jo_f + jc1 + jc2 + jc3 + jc4
jcost(3,ispec)=jo_f
jcost(4,ispec)=jc1
jcost(5,ispec)=jc2
jcost(6,ispec)=jc3
jcost(7,ispec)=jc4

end subroutine CalcJcost
