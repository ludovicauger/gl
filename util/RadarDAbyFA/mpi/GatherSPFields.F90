      subroutine GatherSPFields 

      use mod_kons
      use mod_luio,   only : nout, dumpGFluo
      use mod_nml,    only : lDumpGFflds4GRADS
      use mod_radar,  only : rdnam
      use mod_mpi,    only : myproc
      use mod_domain
      use spectral, only   : nspec, spg
      use mod_greenf, only : nlev_i,  ksi_i, pistar_l, mstar 
      use mod_oper, only   : dmyspl, spline_r, DefSpls_r

      implicit none

      integer(kind=jpim)           ::  i,j,k,ndmpout,nlon,nlat,nlev,luorec,luorec_o

      character(len=14) :: clab
      real(kind=jprb)  :: dum1, dum2, dum3, dum4
      real(kind=jprb)  :: ppii, incppii, incppdd, mm
      logical, allocatable :: lmask(:,:)

      real(kind=jprb), allocatable :: hmfld_e(:,:)

#include "edir_trans.h"
#include "einv_trans.h"

      IF ( myproc == 1 ) THEN

      write(nout(myproc),*) 'GatherSPFields lDumpGFflds4GRADS=',lDumpGFflds4GRADS

	  CALL ReceiveSPFields

      allocate(hmfld_e(nxmodez,nymodez),lmask(nxmodez,nymodez))
      
      ZGPUV=0.0_jprb

      do k=1,nlevmod
      lmask=.FALSE.
      where ( GMVPQF5(:,:,k) == missing ) lmask=.TRUE.
      if ( count(lmask) > 0 ) then
      print*,'gatherSPFields GMVPQF5(:,:,k) == missing k=',k
      call abort
      endif
      enddo

      ZGPUV=0.0_jprb

!!!! SURFACE PRESSURE Inc 
      call spg(GMVSPPS,nspec,hmfld_e,mgeom%nlon,mgeom%nlat)
      GMVPPS=GMVPPSo + hmfld_e

!!!! TEMPERATURE Inc
      CALL EINV_TRANS(PSPSCALAR=GMVSPT,KPROMA=NPROMA,PGP=ZGPUV(:,1:nlevmod,:))

!!!! WIND Increments (in GP) from div, vor incrments (in k)
!    PSUB, PSVB mean (increment) wind fields input. 
! ZGPUV(2) - vor
! ZGPUV(3) - div
! ZGPUV(4) - u
! ZGPUV(5) - v 
      CALL EINV_TRANS(PSPVOR=GMVSPVOR,PSPDIV=GMVSPDIV,LDVORGP=.TRUE.,LDDIVGP=.TRUE.,KPROMA=NPROMA,&
                      PGP=ZGPUV(:,nlevmod+1:5*nlevmod,:),PMEANU=PSUB,PMEANV=PSVB) 

!!!! PRESSURE DEPARTURE Inc(nd) : has to be converted to Pascals ( i.e., P = PI + PD )
      CALL EINV_TRANS(PSPSCALAR=GMVSPPD,KPROMA=NPROMA,PGP=ZGPUV(:,5*nlevmod+1:6*nlevmod,:))

!!!! VERTICAL DIVERGENCE Inc ((1/s)(m^2/s^2))
      CALL EINV_TRANS(PSPSCALAR=GMVSPVD,KPROMA=NPROMA,PGP=ZGPUV(:,6*nlevmod+1:7*nlevmod,:))

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!! FOR DIAGNOSTICS
!!!!!!  VERTICAL VELOCITY Inc (m/s)
      CALL EINV_TRANS(PSPSCALAR=GMVSP_W,KPROMA=NPROMA,PGP=ZGPUV(:,7*nlevmod+1:8*nlevmod,:))

!!!!!! SHD Inc (1/s)
      CALL EINV_TRANS(PSPSCALAR=GMVSP_SHD,KPROMA=NPROMA,PGP=ZGPUV(:,8*nlevmod+1:9*nlevmod,:))

!!!!!!  Fi Inc (m^2/s^2) ( pi component already substracted )
      CALL EINV_TRANS(PSPSCALAR=GMVSP_FI,KPROMA=NPROMA,PGP=ZGPUV(:,9*nlevmod+1:10*nlevmod,:))

!!!!!!  VERTICAL DIVERGENCE Inc (1/s)
      CALL EINV_TRANS(PSPSCALAR=GMVSPVD2,KPROMA=NPROMA,PGP=ZGPUV(:,10*nlevmod+1:11*nlevmod,:))

!!!!!! PD2(nd)
      CALL EINV_TRANS(PSPSCALAR=GMVSPPD2,KPROMA=NPROMA,PGP=ZGPUV(:,11*nlevmod+1:12*nlevmod,:))

!!!!!! GWRHS(nd)
      CALL EINV_TRANS(PSPSCALAR=GMVSP_GWRHS,KPROMA=NPROMA,PGP=ZGPUV(:,12*nlevmod+1:13*nlevmod,:))


do i=1,nxmodez
do j=1,nymodez

! FG geopotential and also PRESF(1:nlevmod) 

!! Compute pressure at full levels and geopotential
! PCP, PR, PKAP -> R, Cp ,Kap for humid air
      call mygprcp2(nlevmod,GMVPQF5(i,j,:),PCP(:),PR(:),PKAP(:))

      PRESH(nlevmod)=GMVPPSo(i,j)
      do k=0,nlevmod-1
      PRESH(k)=ahalf(k)+bhalf(k)*PRESH(nlevmod)
      enddo

! calculate numerical integration weights and pressure on full levels, depend on the value of NDLNPR
      call mygpxyb(nlevmod,VDELB(:),VC(:),PRESH(:),ZDELP(:),ZRDELP(:),ZLNPR(:),ZALPH(:),ZRTGR(:),ZRPRE(:),ZRPP(:))
      call mygppref(nlevmod,ahalf,bhalf,ZALPH,PRESH,PRESF)

! calculates geopotential
      GEOPH(nlevmod)=GMVPORO(i,j)
      call mygpgeo(nlevmod,GEOPH(:),GEOPF(:),GMVPTF5o(i,j,:),PR(:),ZLNPR(:),ZALPH(:))

      ZGPUV((j-1)*nxmodez+i,13*nlevmod+1:14*nlevmod,1)=GEOPF(1:nlevmod)

! 1) PS already computed -> GMVPPS

! 2)
      GMVPTF5(i,j,1:nlevmod)=GMVPTF5o(i,j,1:nlevmod) + ZGPUV((j-1)*nxmodez+i,1:nlevmod,1)

! 3)
      GMVPUF5(i,j,1:nlevmod)=GMVPUF5o(i,j,1:nlevmod) + ZGPUV((j-1)*nxmodez+i,3*nlevmod+1:4*nlevmod,1) 

! 4)
      GMVPVF5(i,j,1:nlevmod)=GMVPVF5o(i,j,1:nlevmod) + ZGPUV((j-1)*nxmodez+i,4*nlevmod+1:5*nlevmod,1)

! 5)  has to be converted to Pascals ( i.e., P = PI + PD ) 
      GMVPPDF5(i,j,1:nlevmod)= GMVPPDF5o(i,j,1:nlevmod) + PRESF(1:nlevmod) * ZGPUV((j-1)*nxmodez+i,5*nlevmod+1:6*nlevmod,1) 

! 6) (as in file) VD (1/s * m^2/s^2) 
      GMVPVDF5(i,j,1:nlevmod) = GMVPVDF5o(i,j,1:nlevmod) + ZGPUV((j-1)*nxmodez+i,6*nlevmod+1:7*nlevmod,1) 

enddo
enddo

!
!!
!
! unit=156
! increments: 
! ORO, PI, T, VOR, HD, U, V, PD(Pa), VD(1/s(m^2/s^2)) : W, S(HD) 
! GWRHS(Spline-part), PD(nd), PD2(nd,not BC part)

      if ( lDumpGFflds4GRADS ) then
      rdnam='TestGreenFmpi' 
      ndmpout=dumpGFluo(1)
      endif

      nlon=nxmodez
      nlat=nymodez
      nlev=nlevmod

     luorec=1
     IF ( lDumpGFflds4GRADS ) call dumpfield2grads(ndmpout,luorec,nlon,nlat,real(GMVPORO(1:nlon,1:nlat),kind=jprm))
     luorec_o=luorec

! PS
     clab(1:12)='INC:PS(Pa)__'
     CALL Fnorm(GMVPPS(1:nlon,1:nlat)-GMVPPSo(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:12),.TRUE.)

     luorec=luorec_o+1
     IF ( lDumpGFflds4GRADS ) &
     call dumpfield2grads(ndmpout,luorec,nlon,nlat,real(GMVPPS(1:nlon,1:nlat)-GMVPPSo(1:nlon,1:nlat),kind=jprm))
     luorec_o=luorec_o + 1

! T
     do k=1,nlev
     	luorec=nlev-k+1+luorec_o
     IF ( lDumpGFflds4GRADS )  &
     call dumpfield2grads(ndmpout,luorec,nlon,nlat,real(GMVPTF5(1:nlon,1:nlat,k)-GMVPTF5o(1:nlon,1:nlat,k),kind=jprm))
     clab(1:10)='INC:T_____'
     write(clab(9:10),'(I2.2)') k
     CALL Fnorm(GMVPTF5(1:nlon,1:nlat,k)-GMVPTF5o(1:nlon,1:nlat,k),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:10),.TRUE.)
     enddo
     	luorec_o=luorec_o + nlev

! Vor
     do k=1,nlev
        luorec=nlev-k+1+luorec_o
     IF ( lDumpGFflds4GRADS )  &
     call dumpfield2grads(ndmpout,luorec,nlon,nlat,real(ZGPUV(1:nlon*nlat,1*nlevmod+k,1),kind=jprm))
     clab(1:10)='INC:VOR___'
     write(clab(9:10),'(I2.2)') k
     CALL Fnorm(ZGPUV(1:nlon*nlat,1*nlevmod+k,1),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:10),.TRUE.)
     enddo
        luorec_o=luorec_o + nlev
! HDiv
      do k=1,nlev
        luorec=nlev-k+1+luorec_o
      IF ( lDumpGFflds4GRADS )  &
      call dumpfield2grads(ndmpout,luorec,nlon,nlat,real(ZGPUV(1:nlon*nlat,2*nlevmod+k,1),kind=jprm))
      clab(1:10)='INC:HD____'
      write(clab(9:10),'(I2.2)') k
      CALL Fnorm(ZGPUV(1:nlon*nlat,2*nlevmod+k,1),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:10),.TRUE.)
      enddo
        luorec_o=luorec_o + nlev

! U
      do k=1,nlev
        luorec=nlev-k+1+luorec_o
      IF ( lDumpGFflds4GRADS )  &
      call dumpfield2grads(ndmpout,luorec,nlon,nlat,real(GMVPUF5(1:nlon,1:nlat,k)-GMVPUF5o(1:nlon,1:nlat,k),kind=jprm))
      clab(1:10)='INC:U_____'
      write(clab(9:10),'(I2.2)') k
      CALL Fnorm(GMVPUF5(1:nlon,1:nlat,k)-GMVPUF5o(1:nlon,1:nlat,k),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:10),.TRUE.)
      enddo
        luorec_o=luorec_o + nlev

! V
      do k=1,nlev
        luorec=nlev-k+1+luorec_o
      IF ( lDumpGFflds4GRADS )  &
      call dumpfield2grads(ndmpout,luorec,nlon,nlat,real(GMVPVF5(1:nlon,1:nlat,k)-GMVPVF5o(1:nlon,1:nlat,k),kind=jprm))
      clab(1:10)='INC:V_____'
      write(clab(9:10),'(I2.2)') k
      CALL Fnorm(GMVPVF5(1:nlon,1:nlat,k)-GMVPVF5o(1:nlon,1:nlat,k),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:10),.TRUE.)
      enddo
        luorec_o=luorec_o + nlev
! PD
      do k=1,nlev
        luorec=nlev-k+1+luorec_o
      IF ( lDumpGFflds4GRADS )  &
      call dumpfield2grads(ndmpout,luorec,nlon,nlat,real(GMVPPDF5(1:nlon,1:nlat,k)-GMVPPDF5o(1:nlon,1:nlat,k),kind=jprm))
      clab(1:12)='INC:PD(Pa)__'
      write(clab(11:12),'(I2.2)') k
      CALL Fnorm(GMVPPDF5(1:nlon,1:nlat,k)-GMVPPDF5o(1:nlon,1:nlat,k),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:12),.TRUE.)
      enddo
        luorec_o=luorec_o + nlev

! VD
      do k=1,nlev
        luorec=nlev-k+1+luorec_o
      IF ( lDumpGFflds4GRADS )  &
      call dumpfield2grads(ndmpout,luorec,nlon,nlat,real(GMVPVDF5(1:nlon,1:nlat,k)-GMVPVDF5o(1:nlon,1:nlat,k),kind=jprm))
      clab(1:12)='INC:VD(F)___'
      write(clab(11:12),'(I2.2)') k
      CALL Fnorm(GMVPVDF5(1:nlon,1:nlat,k)-GMVPVDF5o(1:nlon,1:nlat,k),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:12),.TRUE.)
      enddo
        luorec_o=luorec_o + nlev

! W 
      do k=1,nlev
        luorec=nlev-k+1+luorec_o
      IF ( lDumpGFflds4GRADS )  &
      call dumpfield2grads(ndmpout,luorec,nlon,nlat,real(ZGPUV(1:nlon*nlat,7*nlevmod+k,1),kind=jprm))
      clab(1:12)='INC:W(m/s)__'
      write(clab(11:12),'(I2.2)') k
      CALL Fnorm(ZGPUV(1:nlon*nlat,7*nlevmod+k,1),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:12),.TRUE.)
      enddo
        luorec_o=luorec_o + nlev

! S[HD] 
      do k=1,nlev
        luorec=nlev-k+1+luorec_o
      IF ( lDumpGFflds4GRADS )  &
      call dumpfield2grads(ndmpout,luorec,nlon,nlat,real(ZGPUV(1:nlon*nlat,8*nlevmod+k,1),kind=jprm))
      clab(1:14)='INC:SHD(1/s)__'
      write(clab(13:14),'(I2.2)') k
      CALL Fnorm(ZGPUV(1:nlon*nlat,8*nlevmod+k,1),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:14),.TRUE.)
      enddo
        luorec_o=luorec_o + nlev

! GWRHS (ND)
      do k=1,2
        luorec=nlev-k+1+luorec_o
      IF ( lDumpGFflds4GRADS )  &
      call dumpfield2grads(ndmpout,luorec,nlon,nlat,real(ZGPUV(1:nlon*nlat,12*nlevmod+k,1),kind=jprm))
      clab(1:14)='INC:ND(nd)____'
      write(clab(13:14),'(I2.2)') k
      CALL Fnorm(ZGPUV(1:nlon*nlat,12*nlevmod+k,1),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:14),.TRUE.)
      enddo
        luorec_o=luorec_o + 1

      do k=3,nlev
        luorec=nlev-k+1+luorec_o
      IF ( lDumpGFflds4GRADS )  &
      call dumpfield2grads(ndmpout,luorec,nlon,nlat,real(ZGPUV(1:nlon*nlat,12*nlevmod+k,1),kind=jprm))
      clab(1:12)='INC:GWfor___'
      write(clab(11:12),'(I2.2)') k
      CALL Fnorm(ZGPUV(1:nlon*nlat,12*nlevmod+k,1),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:12),.TRUE.)
      enddo
        luorec_o=luorec_o + nlev
 
! PD(nd)
      do k=1,nlev
        luorec=nlev-k+1+luorec_o
      IF ( lDumpGFflds4GRADS )  &
      call dumpfield2grads(ndmpout,luorec,nlon,nlat,real(ZGPUV(1:nlon*nlat,5*nlevmod+k,1),kind=jprm))
      clab(1:14)='INC:PD(nd)____'
      write(clab(13:14),'(I2.2)') k
      CALL Fnorm(ZGPUV(1:nlon*nlat,5*nlevmod+k,1),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:14),.TRUE.)
      enddo
        luorec_o=luorec_o + nlev

! PD2(nd)
      do k=1,nlev
        luorec=nlev-k+1+luorec_o
      IF ( lDumpGFflds4GRADS )  &
      call dumpfield2grads(ndmpout,luorec,nlon,nlat,real(ZGPUV(1:nlon*nlat,11*nlevmod+k,1),kind=jprm))
      clab(1:14)='INC:PD2(nd)___'
      write(clab(13:14),'(I2.2)') k
      CALL Fnorm(ZGPUV(1:nlon*nlat,11*nlevmod+k,1),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:14),.TRUE.)
      enddo
        luorec_o=luorec_o + nlev
     

! Check on Periodicity ? 
! GMVPPS, GMVPUF5, GMVPVF5, GMVPTF5, GMVPPDF5, GMVPVDF5
! 
      CALL Dump2FABAL_LETKF 

      ELSE

      CALL SendSPFields 
  
      ENDIF

      end subroutine GatherSPFields 
