subroutine GFsetup

use mod_kons, only : jprb, jpim, ssipr, RG, hscale, weight
use mod_luio, only : nout
use mod_nml, only : lVV, lHD, lTT, lPS
use mod_mpi, only : myproc

use mod_domain, only : ahalf, bhalf, afull, bfull, nlevmod
use mod_greenf, only : iarrFobs, w_gw_Fob, w_D_Fob, w_T_Fob, w_pis_Fob, w_fi_Fob, ow_T_Fob, ow_pis_Fob
use mod_greenf, only : nlev_c, nlev_i, ksi, ksihat, ksi_c, ksi_i, mstar, fistar, pistar_l, nlevmax

implicit none

integer :: i
real(kind=jprb) :: xx(1024)

   do i=1,nlevmod
   pistar_l(i)=afull(i)+bfull(i) * ssipr
   mstar(i)   =nlevmod * ( (ahalf(i)-ahalf(i-1)) + (bhalf(i)-bhalf(i-1)) * ssipr ) 
   ksi(i)=log(pistar_l(i)/pistar_l(1))
   fistar(i)=RG * hscale * ( log(ssipr/pistar_l(1)) - ksi(i) )
   enddo

   do i=1,nlevmod
   write(nout(myproc),'(A,I3.3,A,F9.3,A,F9.7)') 'GFsetup: MOD FULL LEV  ',i,' Af=',afull(i),' Bf=',bfull(i)
   enddo
!
   do i=1,nlevmod
   write(nout(myproc),'(A,I3.3,A,F10.2,A,F10.7,8(A,E14.7))') 'GFsetup: MOD star LEV  ',i,' pi*(Pa)=',pistar_l(i),&
   ' ksi*=',ksi(i),' fi*(dm)=',fistar(i),' m*(Pa)=',mstar(i),' m*/pi*=',mstar(i)/pistar_l(i)
   enddo

   ksihat=ksi(nlevmod)

! interpolation levels

   nlev_i=nlevmod
   ksi_i(1:nlev_i)=ksi(1:nlevmod)

   do i=1,nlev_i-1
   write(nout(myproc),'(A,I3.3,A,F10.2,A,F10.7)') 'GFsetup: INTERPOL LEV  ',i,' pi*(Pa)=',pistar_l(i),' ksi_i=',ksi_i(i)
   enddo
   i=nlev_i
   write(nout(myproc),'(A,I3.3,A,F10.2,2(A,F10.7))') 'GFsetup: INTERPOL LEV  ',i,' pi*(Pa)=',pistar_l(i),' ksi_i=',ksi_i(i),' ksihat=',ksihat  

! calculation levels

   nlev_c=2*nlevmod-1

   do i=1,nlevmod
   xx(2*i-1)=afull(i)+bfull(i) * ssipr  
   ksi_c(2*i-1)=log(xx(2*i-1)/pistar_l(1)) 
   xx(2*i)=ahalf(i)+bhalf(i) * ssipr
   ksi_c(2*i  )=log(xx(2*i)/pistar_l(1)) 
   enddo

   do i=1,nlev_c-1
   write(nout(myproc),'(A,I3.3,A,F10.2,A,F10.7)') 'GFsetup: CALCULATION LEV  ',i,' pi*(Pa)=',xx(i),' ksi_c=',ksi_c(i)
   enddo
   i=nlev_c
   write(nout(myproc),'(A,I3.3,A,F10.2,2(A,F10.7))') 'GFsetup: CALCULATION LEV  ',i,' pi*(Pa)=',xx(i),' ksi_c=',ksi_c(i),' ksihat=',ksihat
!
   iarrFobs=(/0,0,0,0,0/)

   if ( lVV ) iarrFobs(1)=1
   if ( lHD ) iarrFobs(2)=1
   if ( lTT ) iarrFobs(3)=1
   if ( lPS ) iarrFobs(4)=1

   w_gw_Fob=0.0_jprb
   w_D_Fob=0.0_jprb
   w_T_Fob=0.0_jprb
   w_pis_Fob=0.0_jprb
   w_fi_Fob=0.0_jprb

   if ( iarrFobs(1) == 1 ) w_gw_Fob=weight
   if ( iarrFobs(2) == 1 ) w_D_Fob=weight
   if ( iarrFobs(3) == 1 ) w_T_Fob=weight
   if ( iarrFobs(4) == 1 ) w_pis_Fob=weight

! desperate test on April18
   w_T_Fob=weight*100.
   w_pis_Fob=weight*100.

   ow_T_Fob=w_T_Fob/(1.0_jprb + w_T_Fob)
   ow_pis_Fob=w_pis_Fob/(1.0_jprb + w_pis_Fob)

   write(nout(myproc),'(A19,F6.2)') 'GFsetup: w_gw_Fob= ',w_gw_Fob
   write(nout(myproc),'(A19,F6.2)') 'GFsetup: w_D_Fob=  ',w_D_Fob
   write(nout(myproc),'(A19,F6.2)') 'GFsetup: w_T_Fob=  ',w_T_Fob
   write(nout(myproc),'(A19,F6.2)') 'GFsetup: w_pis_Fob=',w_pis_Fob
   write(nout(myproc),'(A19,F6.2)') 'GFsetup: w_fi_Fob= ',w_fi_Fob

end subroutine GFsetup
