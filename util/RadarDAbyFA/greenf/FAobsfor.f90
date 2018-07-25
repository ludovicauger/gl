subroutine FAobsfor(spw,spvor,spdiv,sptem,spps,isp,nl,lp,spgwfor)

use mod_kons, only : jpim,jprb, KAPPAV, GDRY, SSIPR, TTSTEP, SSITR, RG, RD
use mod_nml,  only : lHD, lTT, lPS, lVV
use mod_luio, only : nout
use mod_mpi,  only : myproc

use mod_domain, only : nlevmod

use mod_greenf, only : nlevmax, nlev_i, ksi_i, ksi 
use mod_greenf, only : k2, Fk, xfactor
use mod_greenf, only : w_gw_Fob, w_D_Fob, w_T_Fob, ow_T_Fob, w_pis_Fob, ow_pis_Fob, w_fi_Fob
use mod_greenf, only : Spl_Fw, Spl_FD, Sop_Spl_FD, spl_FV, Spl_FT, Sop_Spl_FT, Spl_FFi, Fpis, Spl_rhsGW 

use mod_oper, only : myspl, spline_r, DefSpls_r, Spl_Sop

implicit none

integer(kind=jpim), intent(in) :: isp, nl 
real(kind=jprb), intent(in) :: spw(nl), spvor(nl), spdiv(nl), sptem(nl), spps
real(kind=jprb), intent(inout) :: spgwfor(nl)

logical, intent(in) :: lp

real(kind=jprb) :: xx, yy(7) 
real(kind=jprb) :: yval(nlevmax), yd2(nlevmax)
integer         :: i, klo, khi 

real(kind=jprb) :: dhDf1, dhDf2, dTf1, h, hDf1, Tf1  

!! Obs-Forcing on model levels 

        if ( nl /= nlevmod ) then
        print*,'FAobsfor  nl /= nlevmod'
        call abort
        endif

        nlev_i=nl
        ksi_i(1:nlev_i)=ksi(1:nl)

        Fpis=0.0_jprb

        Spl_Fw=0.0_jprb

        Spl_FD=0.0_jprb
        Sop_Spl_FD=0.0_jprb

        Spl_FV=0.0_jprb

        Spl_FT=0.0_jprb
        Sop_Spl_FT=0.0_jprb

        Spl_FFi=0.0_jprb

        Spl_rhsGW=0.0_jprb

! Fpis
        IF ( lPS ) Fpis= spps/SSIPR
 
! Fgw
        IF ( lVV ) THEN 

        yval(1:nl)=spw(1:nl) * TTSTEP*RG/RD/SSITR
        
        yd2=0.0_jprb
        CALL spline_r(yval(1:nl),yd2(1:nl),nl)

        CALL DefSpls_r(yval(1:nl),yd2(1:nl),Spl_Fw(1:4,1:nl-1),nl)

        ENDIF
 
! FD
        IF ( lHD ) THEN 

        yval(1:nl)=spdiv(1:nl) * TTSTEP

        yd2=0.0_jprb
        CALL spline_r(yval(1:nl),yd2(1:nl),nl)

        CALL DefSpls_r(yval(1:nl),yd2(1:nl),Spl_FD(1:4,1:nl-1),nl)

        do i=1,nl-1
        Sop_spl_FD(1:5,i)=Spl_Sop(Spl_FD(1:4,1:nl-1),nl,i)
        enddo

! FV
        yval(1:nl)=spvor(1:nl) * TTSTEP

        yd2=0.0_jprb
        CALL spline_r(yval(1:nl),yd2(1:nl),nl)

        CALL DefSpls_r(yval(1:nl),yd2(1:nl),Spl_FV(1:4,1:nl-1),nl)

        ENDIF

! FT
        IF ( lTT ) THEN 

        yval(1:nl)=sptem(1:nl)/SSITR 

        yd2=0.0_jprb
        CALL spline_r(yval(1:nl),yd2(1:nl),nl)

        CALL DefSpls_r(yval(1:nl),yd2(1:nl),Spl_FT(1:4,1:nl-1),nl)

        do i=1,nl-1
        Sop_spl_FT(1:5,i)=Spl_Sop(Spl_FT(1:4,1:nl-1),nl,i)
        enddo

        ENDIF 

! define ( the spline part of ) Right-Hand-Side 

        hDf1 = k2 * Fk / xfactor
        dhDf1= k2 * Fk * GDRY / xfactor
        dhDf2= KAPPAV**2 * ow_T_Fob / xfactor

        Tf1 = k2 * Fk * KAPPAV / xfactor
        dTf1= KAPPAV * ( Fk + w_D_Fob ) / xfactor 
 
        RHS : do klo=1,nl-1
        khi=klo+1
        h=ksi(khi)-ksi(klo)

! B^3
        Spl_rhsGW(1,klo)= w_gw_Fob * Spl_Fw(1,klo) + w_D_Fob *   hDf1 * Spl_FD(1,klo) &
                                                   - ow_T_Fob *   Tf1 * Spl_FT(1,klo) 
! B^2
        Spl_rhsGW(2,klo)= w_gw_Fob * Spl_Fw(2,klo) + w_D_Fob * ( hDf1 * Spl_FD(2,klo) - ( dhDf1 + dhDf2 ) * 3.0_jprb * Spl_FD(1,klo)/h ) &
                                                   - ow_T_Fob * (  Tf1 * Spl_FT(2,klo) + dTf1 * 3.0_jprb * Spl_FT(1,klo)/h )                             
! B^1
        Spl_rhsGW(3,klo)= w_gw_Fob * Spl_Fw(3,klo) + w_D_Fob * ( hDf1 * Spl_FD(3,klo) - ( dhDf1 + dhDf2 ) * 2.0_jprb * Spl_FD(2,klo)/h ) &
                                                   - ow_T_Fob * (  Tf1 * Spl_FT(3,klo) + dTf1 * 2.0_jprb * Spl_FT(2,klo)/h ) 

! B^0
        Spl_rhsGW(4,klo)= w_gw_Fob * Spl_Fw(4,klo) + w_D_Fob * ( hDf1 * Spl_FD(4,klo) - ( dhDf1 + dhDf2 ) * Spl_FD(3,klo)/h ) &
                                                   - ow_T_Fob * (  Tf1 * Spl_FT(4,klo) + dTf1 * Spl_FT(3,klo)/h ) 

        enddo RHS
      
        do i=1,nl
        xx=ksi(i)
        spgwfor(i)=myspl(Spl_rhsGW(1:4,1:nl-1) ,4,nl,1,xx)
        enddo

        if ( .not.lp ) return

!! plotting
        if ( mod(isp,1000) /= 0 ) return

        do i=1,nl-1
        yy(1)= myspl(Spl_Fw(1:4,1:nl-1)    ,4,nl,1,xx)
        yy(2)= myspl(Spl_FD(1:4,1:nl-1)    ,4,nl,1,xx)
        yy(3)= myspl(Sop_Spl_FD(1:5,1:nl-1),5,nl,2,xx)
        yy(4)= myspl(Spl_FV(1:4,1:nl-1)    ,4,nl,1,xx)
        yy(5)= myspl(Spl_FT(1:4,1:nl-1)    ,4,nl,1,xx)
        yy(6)= myspl(Sop_Spl_FT(1:5,1:nl-1),5,nl,2,xx)
        yy(7)= myspl(Spl_rhsGW(1:4,1:nl-1) ,4,nl,1,xx)
        write(nout(myproc),'(A,I6.6,X,f7.4,X,I2.2,8(x,E22.14))') 'FAobsfor: ',isp,xx,i,Spl_FT(1:4,i),Spl_rhsGW(1:4,i)
        enddo

        return
 
        do i=1,nl
        xx=ksi(i)
        yy(1)= myspl(Spl_Fw(1:4,1:nl-1)    ,4,nl,1,xx)
        yy(2)= myspl(Spl_FD(1:4,1:nl-1)    ,4,nl,1,xx)
        yy(3)= myspl(Sop_Spl_FD(1:5,1:nl-1),5,nl,2,xx) 
        yy(4)= myspl(Spl_FV(1:4,1:nl-1)    ,4,nl,1,xx)
        yy(5)= myspl(Spl_FT(1:4,1:nl-1)    ,4,nl,1,xx) 
        yy(6)= myspl(Sop_Spl_FT(1:5,1:nl-1),5,nl,2,xx)
        yy(7)= myspl(Spl_rhsGW(1:4,1:nl-1) ,4,nl,1,xx)
        write(nout(myproc),'(A,I6.6,X,f7.4,7(x,E22.14))') 'FAobsfor: ',isp,xx,yy(1),yy(2),yy(3),yy(4),yy(5),yy(6),yy(7)
        enddo

end subroutine FAobsfor
