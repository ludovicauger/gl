      subroutine GatherFields 

      use mod_kons,   only : jprb
      use mod_nml,    only : lnhBAL 
      use mod_mpi,    only : myproc, ibuf2, nrecvradars, nactiveradars
      use mod_domain, only : nxmodez, nymodez, nlevmod, GMVPUF5, GMVPVF5, GMVPUF5o, GMVPVF5o, ZGPUV, NPROMA, PSUB, PSVB
      use mod_domain, only : GMVSP_W, GMVSPT, GMVSPPS, GMVSPVOR, GMVSPDIV, InitializeGlobalSPFields

      implicit none

      integer :: i, j

#include "edir_trans.h"

      IF ( myproc == 1 ) THEN

	  call ReceiveFields

        print*,'Main task. GatherFields. nactiveradars= ',nactiveradars,' nrecvradars= ',nrecvradars

        IF ( nactiveradars > 0 .and. .not.lnhBAL ) THEN 

        call Dump2FA 

        ELSE IF ( lnhBAL ) THEN

        call InitializeGlobalSPFields

! this computes div and vor in k-space, from (u,v) in GP-space, mean wind output

        do j=1,nymodez
        do i=1,nxmodez
        ZGPUV((j-1)*nxmodez+i,1:nlevmod,1)          =GMVPUF5(i,j,1:nlevmod)-GMVPUF5o(i,j,1:nlevmod)
        ZGPUV((j-1)*nxmodez+i,nlevmod+1:2*nlevmod,1)=GMVPVF5(i,j,1:nlevmod)-GMVPVF5o(i,j,1:nlevmod)
        enddo
        enddo

        CALL EDIR_TRANS(PSPVOR=GMVSPVOR,PSPDIV=GMVSPDIV,KPROMA=NPROMA,PGP=ZGPUV,PMEANU=PSUB,PMEANV=PSVB)

! no increments for the other variables

        GMVSP_W = 0.0_jprb
        GMVSPT  = 0.0_jprb
        GMVSPPS = 0.0_jprb

        ENDIF

      ELSE

        IF ( ibuf2(1) == 1 ) call SendFields 
  
      ENDIF

      end subroutine GatherFields 
