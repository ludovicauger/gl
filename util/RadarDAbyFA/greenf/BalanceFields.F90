subroutine BalanceFields

      use mod_kons
      use mod_luio, only : nout
      use mod_nml, only : lVVscale, pdfactor, lvorfil, verboselev
      use mod_domain, only : mgeom, nxmodez, nymodez, nlevmod, bfull, GMVSPVD, NPROMA, ZGPUV, ragob, ragin
      use mod_mpi

      use mod_greenf 
      use mod_flds, only : iwvnarr, iptsparr, SP_W, SPVOR, SPDIV, SPT, SPPS
      use mod_flds, only : SPVD2, SPVD, SPPD, SP_FI, SP_SHD, SP_GWRHS, SPPD2 

 IMPLICIT NONE

 integer :: jn, jm, isp, spdim, kl 

 logical :: lprint=.FALSE.
 real(kind=jprb), allocatable :: PWDIVf(:), PWDIV(:), PWVORf(:), PWVOR(:)
 integer(kind=jpim) :: ierror

! ----------------------------------------------------------------

#include "edir_trans.h"
#include "einv_trans.h"

! minimum x,y wave-numbers (nedeed by GFsetup )

   if ( myproc == 1 .and. abs(ragob) < epsilon(1.0_jprb) ) then
   print*,'BalanceFields: myproc == 1 .and. abs(ragob) < epsilon(1.0_jprb) ',abs(ragob)
   call abort
   endif

   if ( verboselev > 2 ) lprint=.TRUE.
 
   spdim=iptsparr(myproc,3)

   mxwn=2.0_jprb*RPI/(nxmodez*mgeom%dlon)
   mywn=2.0_jprb*RPI/(nymodez*mgeom%dlat)

! levels and forcing flags

   call GFsetup

   DO isp=1,spdim

       jn=iwvnarr(isp,1)
       jm=iwvnarr(isp,2)

       call GFsetup2(jm,jn)

       call FAobsfor(SP_W(1:nlevmod,isp),SPVOR(1:nlevmod,isp),SPDIV(1:nlevmod,isp),SPT(1:nlevmod,isp),SPPS(isp),isp,mgeom%nlev,lprint,&
      & SP_GWRHS(1:nlevmod,isp))

       call SolveMdagM(SP_GWRHS(1:nlevmod,isp),1.0_jprb,0)

! use SPVD as auxiliary 

       do kl=1,nlevmod
       SPVD(kl,isp) = gwsol(1,2*kl-1) * (RD*SSITR/RG/TTSTEP)
       enddo

   ENDDO

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   if ( myproc == 1 ) then

   CALL ReceiveSP_W_Field

   CALL EINV_TRANS(PSPSCALAR=GMVSPVD,KPROMA=NPROMA,PGP=ZGPUV(:,1:nlevmod,:))

   ragin = maxval(ZGPUV(1:nxmodez*nymodez,1:nlevmod,1)) - minval(ZGPUV(1:nxmodez*nymodez,1:nlevmod,1))

   if ( .not.lVVscale ) ragin=ragob 
 
   write(nout(myproc),*) 'BalanceFields: ragob=',ragob,' ragin=',ragin,' ragob/ragin=',ragob/ragin

   ragbuf(1)=ragob
   ragbuf(2)=ragin

   else

   CALL SendSP_W_Field

   endif 

! let all know the W-scale
   call MPI_BCAST(ragbuf,size(ragbuf),MPI_REAL8,0,MPI_COMM_WORLD,ierror)

   if ( myproc /=1 ) then
   ragob=ragbuf(1)
   ragin=ragbuf(2)
   write(nout(myproc),*) 'BalanceFields: ragob=',ragob,' ragin=',ragin,' ragob/ragin=',ragob/ragin
   endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   allocate(jcost(7,spdim))

   jcost=missing

IF ( lvorfil ) THEN

   allocate(PWDIVf(1:nlevmod),PWDIV(1:nlevmod),PWVOR(1:nlevmod),PWVORf(1:nlevmod))

   PWDIV(1:nlevmod)  = 0.0_jprb
   PWDIVf(1:nlevmod) = 0.0_jprb
   PWVOR(1:nlevmod)  = 0.0_jprb
   PWVORf(1:nlevmod) = 0.0_jprb

    DO isp=1,spdim 

       jn=iwvnarr(isp,1)
       jm=iwvnarr(isp,2)

       call GFsetup2(jm,jn)

       call FAobsfor(SP_W(1:nlevmod,isp),SPVOR(1:nlevmod,isp),SPDIV(1:nlevmod,isp),SPT(1:nlevmod,isp),SPPS(isp),isp,mgeom%nlev,lprint,&
      & SP_GWRHS(1:nlevmod,isp))

       call SolveMdagM(SP_GWRHS(1:nlevmod,isp),(ragob/ragin),1)

       call CalcJcost(isp,jm,jn,lprint)

       IF ( mod(isp,4) == 0 ) THEN 

           PWVOR(1:nlevmod)  = PWVOR(1:nlevmod)  + SPVOR(1:nlevmod,isp)**2
           PWDIV(1:nlevmod)  = PWDIV(1:nlevmod)  + SPDIV(1:nlevmod,isp)**2

           do kl=1,nlevmod
           SPDIV(kl,isp)=hDsol(1,2*kl-1)/TTSTEP
           enddo

           PWDIVf(1:nlevmod) = PWDIVf(1:nlevmod) + SPDIV(1:nlevmod,isp)**2

	      do kl=1,nlevmod 
	      if ( PWDIV(kl) > 0.0_jprb ) SPVOR(kl,isp-3:isp) = SPVOR(kl,isp-3:isp) * sqrt( PWDIVf(kl)/PWDIV(kl) ) 

          PWVORf(kl)= sum(SPVOR(kl,isp-3:isp)**2)
!          write(nout(myproc),'(A,I6.6,X,I3.3,4(X,E22.14))') 'BalanceFields: isp=',isp,kl,PWDIV(kl),PWDIVf(kl),PWVOR(kl),PWVORf(kl) 
	      enddo 
 
	       PWVOR(1:nlevmod)  = 0.0_jprb
	       PWDIV(1:nlevmod)  = 0.0_jprb 
	       PWDIVf(1:nlevmod) = 0.0_jprb 
       ELSE
	       PWVOR(1:nlevmod)  = PWVOR(1:nlevmod)  + SPVOR(1:nlevmod,isp)**2
	       PWDIV(1:nlevmod)  = PWDIV(1:nlevmod)  + SPDIV(1:nlevmod,isp)**2

           do kl=1,nlevmod
	       SPDIV(kl,isp)=hDsol(1,2*kl-1)/TTSTEP
           enddo

	       PWDIVf(1:nlevmod) = PWDIVf(1:nlevmod) + SPDIV(1:nlevmod,isp)**2
       ENDIF

       PDsol=PDsol/pdfactor
       PDsol2=PDsol2/pdfactor

       SPPS(isp)   = pis_sol * SSIPR

       kl=1
       SPT(kl,isp) = Tsol(1,2*kl-1) * SSITR

       SPPD(kl,isp)= PDsol(2*kl-1) + PDsol2(2*kl-1)
       SPPD2(kl,isp)= PDsol2(2*kl-1)

       SP_FI(kl,isp) = (Fisol(1,2*kl-1)-bfull(kl)*pis_sol) * RD*SSITR

       SP_SHD(kl,isp)= hDsol(3,2*kl-1)/TTSTEP

       SP_W(kl,isp) = gwsol(1,2*kl-1) * (RD*SSITR/RG/TTSTEP)
       SPVD(kl,isp) = 0.0_jprb  
       SPVD2(kl,isp)= -1.0_jprb * gwsol(2,2*kl-1)/TTSTEP

       do kl=2,nlevmod-1

       SPT(kl,isp)  =Tsol(1,2*kl-1) * SSITR

       SPPD(kl,isp) =PDsol(2*kl-1) + PDsol2(2*kl-1)
       SPPD2(kl,isp)= PDsol2(2*kl-1)

       SP_FI(kl,isp) =(Fisol(1,2*kl-1)-bfull(kl)*pis_sol) * RD*SSITR

       SP_SHD(kl,isp)=hDsol(3,2*kl-1)/TTSTEP 

       SP_W(kl,isp)  = gwsol(1,2*kl-1) * (RD*SSITR/RG/TTSTEP)
! as in file (1/s)(m^2/s^2)
       SPVD(kl,isp) = -RG * (gwsol(1,2*kl) - gwsol(1,2*kl-2)) * (RD*SSITR/RG/TTSTEP)  
! D-psi (1/s)
       SPVD2(kl,isp)= -1.0_jprb * gwsol(2,2*kl-1)/TTSTEP

       enddo

       kl=nlevmod
       SPT(kl,isp) = Tsol(1,2*kl-1) * SSITR

       SPPD(kl,isp)= PDsol(2*kl-1) + PDsol2(2*kl-1)
       SPPD2(kl,isp)= PDsol2(2*kl-1)

       SP_FI(kl,isp) = (Fisol(1,2*kl-1)-bfull(kl)*pis_sol) * RD*SSITR

       SP_SHD(kl,isp)= hDsol(3,2*kl-1)/TTSTEP

       SP_W(kl,isp) = gwsol(1,2*kl-1) * (RD*SSITR/RG/TTSTEP)
       SPVD(kl,isp) = 0.0_jprb
       SPVD2(kl,isp)= -1.0_jprb * gwsol(2,2*kl-1)/TTSTEP

    ENDDO

ELSE

   DO isp=1,spdim

       jn=iwvnarr(isp,1)
       jm=iwvnarr(isp,2)

       call GFsetup2(jm,jn)

       call FAobsfor(SP_W(1:nlevmod,isp),SPVOR(1:nlevmod,isp),SPDIV(1:nlevmod,isp),SPT(1:nlevmod,isp),SPPS(isp),isp,mgeom%nlev,lprint,&
      & SP_GWRHS(1:nlevmod,isp))

       call SolveMdagM(SP_GWRHS(1:nlevmod,isp),(ragob/ragin),1)

       call CalcJcost(isp,jm,jn,lprint)

       PDsol=PDsol/pdfactor
       PDsol2=PDsol2/pdfactor

       SPPS(isp)=pis_sol * SSIPR

       kl=1
       SPDIV(kl,isp)=hDsol(1,2*kl-1)/TTSTEP

       SPT(kl,isp)  =Tsol(1,2*kl-1) * SSITR

       SPPD(kl,isp) =PDsol(2*kl-1) + PDsol2(2*kl-1)
       SPPD2(kl,isp)= PDsol2(2*kl-1)

       SP_FI(kl,isp) =(Fisol(1,2*kl-1)-bfull(kl)*pis_sol) * RD*SSITR

       SP_SHD(kl,isp)=hDsol(3,2*kl-1)/TTSTEP

       SP_W(kl,isp) = gwsol(1,2*kl-1) * (RD*SSITR/RG/TTSTEP)
       SPVD(kl,isp) = 0.0_jprb
       SPVD2(kl,isp)= -1.0_jprb * gwsol(2,2*kl-1)/TTSTEP

       do kl=2,nlevmod-1
       SPDIV(kl,isp)=hDsol(1,2*kl-1)/TTSTEP

       SPT(kl,isp)  =Tsol(1,2*kl-1) * SSITR

       SPPD(kl,isp) =PDsol(2*kl-1) + PDsol2(2*kl-1)
       SPPD2(kl,isp)= PDsol2(2*kl-1)

       SP_FI(kl,isp) =(Fisol(1,2*kl-1)-bfull(kl)*pis_sol) * RD*SSITR

       SP_SHD(kl,isp)=hDsol(3,2*kl-1)/TTSTEP

       SP_W(kl,isp)  =gwsol(1,2*kl-1) * (RD*SSITR/RG/TTSTEP)
! as in file (1/s)(m^2/s^2)
       SPVD(kl,isp)  = -RG * (gwsol(1,2*kl) - gwsol(1,2*kl-2)) * (RD*SSITR/RG/TTSTEP)
! D-psi (1/s)
       SPVD2(kl,isp) = -1.0_jprb * gwsol(2,2*kl-1)/TTSTEP
       enddo
    
       kl=nlevmod
       SPT(kl,isp) = Tsol(1,2*kl-1) * SSITR

       SPPD(kl,isp)= PDsol(2*kl-1) + PDsol2(2*kl-1)
       SPPD2(kl,isp)= PDsol2(2*kl-1)

       SP_FI(kl,isp) = (Fisol(1,2*kl-1)-bfull(kl)*pis_sol) * RD*SSITR

       SP_SHD(kl,isp)= hDsol(3,2*kl-1)/TTSTEP

       SP_W(kl,isp) = gwsol(1,2*kl-1) * (RD*SSITR/RG/TTSTEP)
       SPVD(kl,isp) = 0.0_jprb
       SPVD2(kl,isp)= -1.0_jprb * gwsol(2,2*kl-1)/TTSTEP

   ENDDO

ENDIF

   call flush(nout(myproc))

END subroutine BalanceFields 
