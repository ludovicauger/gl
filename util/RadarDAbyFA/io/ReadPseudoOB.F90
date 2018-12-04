      SUBROUTINE ReadPseudoOb

      use mod_nml, only : lDumpPOB4GRADS, lHD, lTT, lPS, lVV, k0pob, k1pob, j0pob, j1pob, i0pob, i1pob 
      use mod_kons, only : jprb, jpim, jprm, RG, missing
      use mod_mpi, only : myproc
      use mod_luio, only : nout, dumpluo, lunpseudoob, fnampseudoob
      use mod_radar, only : rdnam

      use mod_domain

      use typez   
      use spectral
      use cadre
      use griblist
      use fa_and_grib

      implicit none

      integer(kind=jpim) :: i, j, k
!
      real(kind=jprb), allocatable :: hmfld_e(:,:), spfld(:), wrk(:)
      integer, allocatable :: index2(:,:), index(:)
!
      type(geometry) :: modgeo
      type(gribkey)  :: key
      type(trans)   :: tab

      integer(kind=jpim) :: ibari,ibari2,ierr,jlev,knrec
!
      logical :: lfile
      logical, allocatable :: lmask(:,:)

      INTEGER(kind=jpim) :: iret
      CHARACTER(len=16) ::  cname,startrec

      INTEGER(KIND=jpim) ilen,ipos,&
           kngrib,knbits,kstron,&
           puila

      LOGICAL :: lexists,lspectral

      integer ::  luorec, luorec_o, nlon, nlat, nlev 
      real(kind=jprb) :: dum1, dum2, dum3, dum4
      character(len=6) :: clab

!!!!!!!!!!!!!!!!!!!!!
#include "einv_trans.h"
#include "edir_trans.h"

    !
    !! Executables !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
    !

      if ( myproc /= 1 ) then
      print*,'ReadPseudoOb: must run with root mpi task but myproc=',myproc
      call abort
      endif
    
      write(nout(myproc),*) 'ReadPseudoOb file: name ',fnampseudoob, ' unit ',lunpseudoob

      inquire(file=fnampseudoob,exist=lfile)

      if(.not.lfile) then
         print*,'ReadPseudoOb: NO FA FILE FOUND : ABORT '
         call abort
      end if

      lfainfo        = .FALSE.

      call openfa(lunpseudoob,fnampseudoob,modgeo,key,knrec)

      fctime(1)=real(icad7(1),kind=jprb)
      fctime(2)=real(icad7(2),kind=jprb)
      fctime(3)=real(icad7(3),kind=jprb)
      fctime(4)=real(icad7(4),kind=jprb)
      fctime(5)=real(icad7(7),kind=jprb)

      write(nout(myproc),*) 'ReadPseudoOb: Number of Records in File: ',knrec

      write(nout(myproc),'(5(A,F6.1))') &
      & 'ReadPseudoOb: FA valid at year=',fctime(1),' month=',fctime(2),' day=',fctime(3),' hour=',fctime(4),' h+=',fctime(5)

      write(nout(myproc),*) 'ReadPseudoOb: Printing File modgeo'
      call print_geoinfo(modgeo)

      if ( modgeo%nlon /= nxmodez .or. (modgeo%nlon - modgeo%nlon_e) /= nxmod ) then
      print*,'ReadPseudoOb: geometry not expected 1 '
      print*,'modgeo%nlon ',modgeo%nlon
      print*,'modgeo%nlon - modgeo%nlon_e ',modgeo%nlon - modgeo%nlon_e 
      call abort 
      endif

      if ( modgeo%nlat /= nymodez .or. (modgeo%nlat - modgeo%nlat_e) /= nymod ) then
      print*,'ReadPseudoOb: geometry not expected'
      print*,'modgeo%nlat ',modgeo%nlat
      print*,'modgeo%nlat - modgeo%nlat_e ',modgeo%nlat - modgeo%nlat_e 
      call abort 
      endif

      if ( modgeo%nlev /= nlevmod ) then
      print*,'ReadPseudoOb: geometry not expected'
      print*,'modgeo%nlev ',modgeo%nlev,' nlevmod ',nlevmod
      call abort 
      endif
 
      write(nout(myproc),'(A,L)') 'ReadPseudoOB: do_spectral=',do_spectral

      IF ( do_spectral ) THEN
      scale_spectral=.TRUE. 
      call setup_spectral(modgeo) 
      ENDIF

      if ( modgeo%truncx /= nmsmax .OR. modgeo%truncy /= nsmax ) THEN
      print*,' Truncation not expected'
      print*,'modgeo%truncx ',modgeo%truncx
      print*,'modgeo%truncy ',modgeo%truncy
      call abort
      endif

      ibari=0
      ibari2=0
      call faitou(ierr,lunpseudoob,.true.,fnampseudoob,'OLD',.true.,.true.,0,ibari,ibari2,'ALD')

      call lfinim(ierr,lunpseudoob,0)         ! lower print level
      call lfimst(ierr,lunpseudoob,0)         ! do not print stats

      CALL lficas(ierr,lunpseudoob,startrec,ilen,ipos,.TRUE.)
      CALL lficap(ierr,lunpseudoob,startrec,ilen,ipos,.FALSE.)

! here?
      do k=1,nlevmod
      write(nout(myproc),'(A,I2.2,2(A,E14.7))') 'ReadPseudoOB:  k=',k,' afull=',afull(k),' bfull=',bfull(k)
      if ( afull(k) == glist%afull(k) .and. bfull(k) == glist%bfull(k) ) cycle
      write(nout(myproc),*) 'ReadPseudoOb: geometry not expected'
      call flush(nout(myproc))
      call abort
      enddo
!

      if ( allocated(hmfld_e) ) deallocate(hmfld_e)
      if ( allocated(spfld) ) deallocate(spfld)
      if ( allocated(wrk) ) deallocate(wrk)

      allocate(hmfld_e(nxmodez,nymodez))
      allocate(spfld(nspec))
      allocate(wrk(nspec))

      if ( allocated(index2) ) deallocate(index2)
      if ( allocated(index)  ) deallocate(index)

      allocate(index2(5,nlevmod), index(2) )

 index=-1
 index2=-1

 CALL lfinfo(ierr,lunpseudoob,startrec,ilen,ipos)

 RECORDS : DO 

 hmfld_e= 0._jprb
 spfld= 0._jprb

 call lficas(iret,lunpseudoob,cname,ilen,ipos,.FALSE.)

 if ( ilen == 0 ) exit RECORDS

 call find_fa(cname,tab)

 call fanion(iret,lunpseudoob,tab%cpar,tab%flev,tab%ctyp,lexists,lspectral,kngrib,knbits,kstron,puila) 

 IF (.not.lexists .or. .not.lspectral ) cycle

 IF( .not. adjustl(trim(tab%ctyp)) == "WIND.V.PHYS"  .and. &
     .not. adjustl(trim(tab%ctyp)) == "WIND.U.PHYS"  .and. &
     .not. adjustl(trim(tab%ctyp)) == "TEMPERATURE"  .and. &
     .not. adjustl(trim(tab%ctyp)) == "PRESSION"     .and. &
     .not. adjustl(trim(tab%ctyp)) == "VERTIC.DIVER" .and. &
     .not. adjustl(trim(tab%ctyp)) == "PRESS.DEPART" .and. &
     .not. adjustl(trim(tab%ctyp)) == "SURFGEOPOTEN" ) cycle

 call facile(iret,lunpseudoob,tab%cpar,tab%flev,tab%ctyp,spfld,lspectral)
 CALL espareord(1,nspec,spfld,wrk,.TRUE. )

        if ( tab%par == 6 .and. tab%typ == 105 .and. tab%lev == 0 ) then
        call spg(wrk,nspec,hmfld_e,modgeo%nlon,modgeo%nlat)
        GMVPORO(:,:)=hmfld_e(:,:)
        index(1)=1
        endif

        if ( tab%par == 1 .and. tab%typ == 105 .and. tab%lev == 0 ) then
        call spg(wrk,nspec,hmfld_e,modgeo%nlon,modgeo%nlat)
        GMVPPS(:,:)=exp(hmfld_e(:,:))
        index(2)=1
        endif
 
        if ( tab%par == 11 .and. tab%typ == 109 ) then
        call spg(wrk,nspec,hmfld_e,modgeo%nlon,modgeo%nlat)
        GMVPTF5(:,:,tab%lev)=hmfld_e(:,:)
        index2(1,tab%lev)=1
        endif

        if ( tab%par == 33 .and. tab%typ == 109 ) then
        call spg(wrk,nspec,hmfld_e,modgeo%nlon,modgeo%nlat)
        GMVPUF5(:,:,tab%lev)=hmfld_e(:,:)
        index2(2,tab%lev)=1
        endif

        if ( tab%par == 34 .and. tab%typ == 109 ) then
        call spg(wrk,nspec,hmfld_e,modgeo%nlon,modgeo%nlat)
        GMVPVF5(:,:,tab%lev)=hmfld_e(:,:)
        index2(3,tab%lev)=1
        endif

        if ( tab%par == 213 .and. tab%typ == 109 ) then
        call spg(wrk,nspec,hmfld_e,modgeo%nlon,modgeo%nlat)
        GMVPVDF5(:,:,tab%lev)=hmfld_e(:,:)
        index2(4,tab%lev)=1
        endif

        if ( tab%par == 212 .and. tab%typ == 109 ) then
        call spg(wrk,nspec,hmfld_e,modgeo%nlon,modgeo%nlat)
        GMVPPDF5(:,:,tab%lev)=hmfld_e(:,:)
        index2(5,tab%lev)=1
        endif

 ENDDO RECORDS

 call fairme(ierr,lunpseudoob,'CLOSE')

 if ( any(index(:)< 0 ) .or. any(index2(:,:)< 0 ) ) then
 print*,'PseudoObs: FA incomplete !!'
! call abort 
 endif

 allocate(lmask(nxmodez,nymodez))

 lmask=.FALSE.
! 15 - 55
 if ( k0pob == -1 ) k0pob=10
 if ( k1pob == -1 ) k1pob=50
 if ( i0pob == -1 ) i0pob=nxmodez/2-50
 if ( i1pob == -1 ) i1pob=nxmodez/2+50
 if ( j0pob == -1 ) j0pob=nymodez/2-50
 if ( j1pob == -1 ) j1pob=nymodez/2+50
 lmask(i0pob:i1pob,j0pob:j1pob)=.TRUE.

 call InitializeGlobalSPFields

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!! Dump fields if required
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! 1 -oro
! 2 -ps_nat
! 3 -T_nat(1:nlevmod)
! 4 -U_nat(1:nlevmod)
! 5 -V_nat(1:nlevmod)
! 6 -VD_nat(1:nlevmod)
! 7 -Vor_nat(1:nlevmod)
! 8 -Div_nat(1:nlevmod)
! .......
! 9 -W_nat(1:nlevmod) 
!10 -POB_ps
!11 -POBT(1:nlevmod)
!12 -POBU(1:nlevmod)
!13 -POBV(1:nlevmod)
!14 -POBVD(1:nlevmod)
!15 -POBvor(1:nlevmod)
!16 -POBDiv(1:nlevmod)
!17 -POBW(1:nlevmod)
!18 -POBPD(1:nlevmod)

 nlon=modgeo%nlon
 nlat=modgeo%nlat
 nlev=modgeo%nlev

 IF ( lDumpPOB4GRADS ) THEN

 rdnam='POB'

 luorec=1
 call dumpfield2grads(dumpluo(myproc),luorec,nlon,nlat,real(GMVPORO(1:nlon,1:nlat),kind=jprm))
 clab='ORO___'
 CALL Fnorm(GMVPORO(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 luorec_o=luorec

 luorec=luorec_o+1
 hmfld_e = 0.0_jprb
 hmfld_e(:,:) = GMVPPS(:,:)
 call dumpfield2grads(dumpluo(myproc),luorec,nlon,nlat,real(hmfld_e(1:nlon,1:nlat),kind=jprm))
 clab='PSn___'
 CALL Fnorm(hmfld_e(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 luorec_o=luorec_o + 1

 do k=1,nlev
 luorec=nlev-k+1+luorec_o
 hmfld_e = 0.0_jprb
 hmfld_e(:,:) = GMVPTF5(:,:,k)
 call dumpfield2grads(dumpluo(myproc),luorec,nlon,nlat,real(hmfld_e(1:nlon,1:nlat),kind=jprm))
 clab='Tn__'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(hmfld_e(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo
 luorec_o=luorec_o + nlev

 do k=1,nlev
 luorec=nlev-k+1+luorec_o
 hmfld_e = 0.0_jprb
 hmfld_e(:,:) = GMVPUF5(:,:,k)
 call dumpfield2grads(dumpluo(myproc),luorec,nlon,nlat,real(hmfld_e(1:nlon,1:nlat),kind=jprm))
 clab='Un__'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(hmfld_e(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo
 luorec_o=luorec_o + nlev

 do k=1,nlev
 luorec=nlev-k+1+luorec_o
 hmfld_e = 0.0_jprb
 hmfld_e(:,:) = GMVPVF5(:,:,k)
 call dumpfield2grads(dumpluo(myproc),luorec,nlon,nlat,real(hmfld_e(1:nlon,1:nlat),kind=jprm))
 clab='Vn__'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(hmfld_e(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo
 luorec_o=luorec_o + nlev

 do k=1,nlev
 luorec=nlev-k+1+luorec_o
 hmfld_e = 0.0_jprb
 hmfld_e(:,:) = GMVPVDF5(:,:,k)
 call dumpfield2grads(dumpluo(myproc),luorec,nlon,nlat,real(hmfld_e(1:nlon,1:nlat),kind=jprm))
 clab='VDn_'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(hmfld_e(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo
 luorec_o=luorec_o + nlev

 ENDIF

!!!!!!!!!!!!!!!!!!!!!!! to avoid crash with lDumpPOB4GRADS=.F. 

 ZGPUV=0.0_jprb

 do i=1,nlon
 do j=1,nlat
 ZGPUV((j-1)*nxmodez+i,k0pob:k1pob,1)                =GMVPUF5(i,j,k0pob:k1pob)
 ZGPUV((j-1)*nxmodez+i,nlevmod+k0pob:nlevmod+k1pob,1)=GMVPVF5(i,j,k0pob:k1pob)
 enddo
 enddo

!
 CALL EDIR_TRANS(PSPVOR=GMVSPVOR,PSPDIV=GMVSPDIV,KPROMA=NPROMA,PGP=ZGPUV,PMEANU=PSUB,PMEANV=PSVB)

! vor,div (and u,v) in GP. Needs them in k-space, mean wind input
 CALL EINV_TRANS(PSPVOR=GMVSPVOR,PSPDIV=GMVSPDIV,LDVORGP=.TRUE.,LDDIVGP=.TRUE.,KPROMA=NPROMA,PGP=ZGPUV(:,1:4*nlevmod,:),PMEANU=PSUB,PMEANV=PSVB)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 IF ( lDumpPOB4GRADS ) THEN
 
 do k=1,nlev
 luorec=nlev-k+1+luorec_o
 hmfld_e = 0.0_jprb

 do i=1,nlon
 do j=1,nlat
!vor
 hmfld_e(i,j)=ZGPUV((j-1)*nlon+i,       k,1)
 enddo
 enddo

 call dumpfield2grads(dumpluo(myproc),luorec,nlon,nlat,real(hmfld_e(1:nlon,1:nlat),kind=jprm))
 clab='VORn'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(hmfld_e(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo
 luorec_o=luorec_o + nlev

 do k=1,nlev
 luorec=nlev-k+1+luorec_o
 hmfld_e = 0.0_jprb

 do i=1,nlon
 do j=1,nlat
!div
 hmfld_e(i,j)=ZGPUV((j-1)*nlon+i,  nlev+k,1)
 enddo
 enddo

 call dumpfield2grads(dumpluo(myproc),luorec,nlon,nlat,real(hmfld_e(1:nlon,1:nlat),kind=jprm))
 clab='DIVn'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(hmfld_e(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo
 luorec_o=luorec_o + nlev

 ENDIF

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!! Calculation of obs-forcing
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! the W at ground is required to obtaind POBW

 ZGPUV=0.0_jprb

 do i=1,nxmodez
 do j=1,nymodez
 ZGPUV((j-1)*nxmodez+i,1,1)=GMVPORO(i,j)
 enddo
 enddo

 CALL EDIR_TRANS(PSPSCALAR=GMVSP_FI(1:1,1:nspec),KPROMA=NPROMA,PGP=ZGPUV(:,1:1,:))

 CALL EINV_TRANS(PSPSCALAR=GMVSP_FI(1:1,1:nspec),LDSCDERS=.TRUE.,KPROMA=NPROMA,PGP=ZGPUV(:,1:3,:))
 GMVSP_FI(1:nlevmod,1:nspec)=missing

 SUMW(:) =1.0_jprb/RG
 ZLNPR(:)=1.0_jprb
 ZALPH(:)=1.0_jprb

 do i=1,nxmodez
 do j=1,nymodez

 VVH(nlevmod)= GMVPUF5o(i,j,nlevmod) * ZGPUV((j-1)*nxmodez+i,3,1) + GMVPVF5o(i,j,nlevmod) * ZGPUV((j-1)*nxmodez+i,2,1)
 VVH(nlevmod)= VVH(nlevmod)/RG

 call mygpgw(nlevmod,VVH(:),VVF(:),GMVPVDF5o(i,j,:),SUMW(:),ZLNPR(:),ZALPH(:))
 GMVPVVF5o(i,j,1:nlevmod)=VVH(1:nlevmod)

 VVH(nlevmod)= GMVPUF5(i,j,nlevmod) * ZGPUV((j-1)*nxmodez+i,3,1) + GMVPVF5(i,j,nlevmod) * ZGPUV((j-1)*nxmodez+i,2,1)
 VVH(nlevmod)= VVH(nlevmod)/RG

 call mygpgw(nlevmod,VVH(:),VVF(:),GMVPVDF5(i,j,:),SUMW(:),ZLNPR(:),ZALPH(:))
 GMVPVVF5(i,j,1:nlevmod)=VVH(1:nlevmod)

 ZGPUV((j-1)*nxmodez+i,1:nlevmod,1)=0.0_jprb
 if ( lmask(i,j) ) ZGPUV((j-1)*nxmodez+i,k0pob:k1pob,1)= GMVPVVF5(i,j,k0pob:k1pob)-GMVPVVF5o(i,j,k0pob:k1pob) 

 enddo
 enddo

! i need to scale the w-solution, otherwise it usually becomes negligible
 ragob=maxval(ZGPUV(1:nxmodez*nymodez,1:nlevmod,1)) - minval(ZGPUV(1:nxmodez*nymodez,1:nlevmod,1))

 write(nout(myproc),*) 'ReadPseudoOb: ragob ',ragob

 IF ( lVV ) THEN
 CALL EDIR_TRANS(PSPSCALAR=GMVSP_W,KPROMA=NPROMA,PGP=ZGPUV(:,1:nlevmod,:)) 

 ELSE
 GMVSP_W=0.0_jprb
 ENDIF

! need of vor,div pob in POB file

 ZGPUV=0.0_jprb

 do i=i0pob,i1pob
 do j=j0pob,j1pob
 ZGPUV((j-1)*nxmodez+i,k0pob:k1pob,1)                =GMVPUF5(i,j,k0pob:k1pob)-GMVPUF5o(i,j,k0pob:k1pob)
 ZGPUV((j-1)*nxmodez+i,nlevmod+k0pob:nlevmod+k1pob,1)=GMVPVF5(i,j,k0pob:k1pob)-GMVPVF5o(i,j,k0pob:k1pob)
 enddo
 enddo

! here mean wind is computed and stored
  CALL EDIR_TRANS(PSPVOR=GMVSPVD,PSPDIV=GMVSPVD2,KPROMA=NPROMA,PGP=ZGPUV(:,1:2*nlevmod,:),PMEANU=PSUB,PMEANV=PSVB)

! vor,div (and u,v) in GP. Needs them in k-space, mean wind input
! CALL EINV_TRANS(PSPVOR=GMVSPVOR,PSPDIV=GMVSPDIV,LDVORGP=.TRUE.,LDDIVGP=.TRUE.,KPROMA=NPROMA,PGP=ZGPUV(:,1:4*nlevmod,:),PMEANU=PSUB,PMEANV=PSVB)

 ZGPUV=0.0_jprb

 do i=1,nlon
 do j=1,nlat
 ZGPUV((j-1)*nxmodez+i,k0pob:k1pob,1)                =GMVPUF5o(i,j,k0pob:k1pob)
 ZGPUV((j-1)*nxmodez+i,nlevmod+k0pob:nlevmod+k1pob,1)=GMVPVF5o(i,j,k0pob:k1pob)
 enddo
 enddo

 CALL EDIR_TRANS(PSPVOR=GMVSPVD,PSPDIV=GMVSPVD2,KPROMA=NPROMA,PGP=ZGPUV(:,1:2*nlevmod,:),PMEANU=SUMW,PMEANV=VVF)

 GMVSPVOR=GMVSPVOR-GMVSPVD

 GMVSPDIV=GMVSPDIV-GMVSPVD2

 SUMW=PSUB-SUMW

 VVF=PSVB-VVF

! vor,div (and u,v) in GP. Needs them in k-space, mean wind input
 CALL EINV_TRANS(PSPVOR=GMVSPVOR,PSPDIV=GMVSPDIV,LDVORGP=.TRUE.,LDDIVGP=.TRUE.,KPROMA=NPROMA,PGP=ZGPUV(:,1:4*nlevmod,:),PMEANU=SUMW,PMEANV=VVF)

 do i=1,nlon
 do j=1,nlat
 if ( ( i >= i0pob .and. i <= i1pob ) .and. ( j >= j0pob .and. j <= j1pob ) ) cycle
 ZGPUV((j-1)*nxmodez+i,k0pob:k1pob,1)=0.0_jprb
 ZGPUV((j-1)*nxmodez+i,nlevmod+k0pob:nlevmod+k1pob,1)=0.0_jprb
 enddo
 enddo

 CALL EDIR_TRANS(PSPSCALAR=GMVSPVOR,KPROMA=NPROMA,PGP=ZGPUV(:,1:nlevmod,:))

 CALL EDIR_TRANS(PSPSCALAR=GMVSPDIV,KPROMA=NPROMA,PGP=ZGPUV(:,nlevmod+1:2*nlevmod,:))

 IF ( .not.lHD ) THEN 
 GMVSPVOR=0.0_jprb
 GMVSPDIV=0.0_jprb
 PSUB=0.0_jprb
 PSVB=0.0_jprb
 ENDIF

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!! Dump the rest of fields if required
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 IF ( lDumpPOB4GRADS ) THEN 

 nlon=modgeo%nlon
 nlat=modgeo%nlat
 nlev=modgeo%nlev

 rdnam='POB'

 do k=1,nlev
 luorec=nlev-k+1+luorec_o
 hmfld_e = 0.0_jprb
 hmfld_e(:,:) = GMVPVVF5(:,:,k)
 call dumpfield2grads(dumpluo(myproc),luorec,nlon,nlat,real(hmfld_e(1:nlon,1:nlat),kind=jprm))
 clab='Wn__'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(hmfld_e(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo
 luorec_o=luorec_o + nlev

! now with mask

 luorec=luorec_o + 1
 hmfld_e = 0.0_jprb
 where ( lmask(:,:) ) hmfld_e(:,:) = GMVPPS(:,:) - GMVPPSo(:,:)
 call dumpfield2grads(dumpluo(myproc),luorec,nlon,nlat,real(hmfld_e(1:nlon,1:nlat),kind=jprm))
 clab='POBPS_'
 CALL Fnorm(hmfld_e(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 luorec_o = luorec_o + 1

 do k=1,nlev
 luorec=nlev-k+1+luorec_o
 hmfld_e = 0.0_jprb
 if ( k >= k0pob .and. k <= k1pob ) then
 where ( lmask(:,:) ) hmfld_e(:,:) = GMVPTF5(:,:,k)-GMVPTF5o(:,:,k)
 endif
 call dumpfield2grads(dumpluo(myproc),luorec,nlon,nlat,real(hmfld_e(1:nlon,1:nlat),kind=jprm))
 clab='POBT'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(hmfld_e(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo
 luorec_o = luorec_o + nlev

 do k=1,nlev
 luorec=nlev-k+1+luorec_o
 hmfld_e = 0.0_jprb
 if ( k >= k0pob .and. k <= k1pob ) then
 where ( lmask(:,:) ) hmfld_e(:,:) = GMVPUF5(:,:,k)-GMVPUF5o(:,:,k)
 endif
 call dumpfield2grads(dumpluo(myproc),luorec,nlon,nlat,real(hmfld_e(1:nlon,1:nlat),kind=jprm))
 clab='POBU'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(hmfld_e(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo
 luorec_o = luorec_o + nlev

 do k=1,nlev
 luorec=nlev-k+1+luorec_o
 hmfld_e = 0.0_jprb
 if ( k >= k0pob .and. k <= k1pob ) then
 where ( lmask(:,:) ) hmfld_e(:,:) = GMVPVF5(:,:,k)-GMVPVF5o(:,:,k)
 endif
 call dumpfield2grads(dumpluo(myproc),luorec,nlon,nlat,real(hmfld_e(1:nlon,1:nlat),kind=jprm))
 clab='POBV'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(hmfld_e(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo
 luorec_o = luorec_o + nlev

 do k=1,nlev
 luorec=nlev-k+1+luorec_o
 hmfld_e = 0.0_jprb
 if ( k >= k0pob .and. k <= k1pob ) then
 where ( lmask(:,:) ) hmfld_e(:,:) = GMVPVDF5(:,:,k)-GMVPVDF5o(:,:,k)
 endif
 call dumpfield2grads(dumpluo(myproc),luorec,nlon,nlat,real(hmfld_e(1:nlon,1:nlat),kind=jprm))
 clab='POVD'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(hmfld_e(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo
 luorec_o = luorec_o + nlev

 do k=1,nlev
 luorec=nlev-k+1+luorec_o
 hmfld_e = 0.0_jprb

 if ( k >= k0pob .and. k <= k1pob ) then
 do i=1,nlon
 do j=1,nlat
!vor
 hmfld_e(i,j)=ZGPUV((j-1)*nlon+i,       k,1)
 enddo
 enddo
 endif

 call dumpfield2grads(dumpluo(myproc),luorec,nlon,nlat,real(hmfld_e(1:nlon,1:nlat),kind=jprm))
 clab='POVo'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(hmfld_e(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo
 luorec_o = luorec_o + nlev

 do k=1,nlev
 luorec=nlev-k+1+luorec_o
 hmfld_e = 0.0_jprb

 if ( k >= k0pob .and. k <= k1pob ) then
 do i=1,nlon
 do j=1,nlat
!div
 hmfld_e(i,j)=ZGPUV((j-1)*nlon+i,  nlev+k,1)
 enddo
 enddo
 endif

 call dumpfield2grads(dumpluo(myproc),luorec,nlon,nlat,real(hmfld_e(1:nlon,1:nlat),kind=jprm))
 clab='PODi'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(hmfld_e(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo
 luorec_o = luorec_o + nlev
 
 do k=1,nlev
 luorec=nlev-k+1+luorec_o
 hmfld_e = 0.0_jprb
 if ( k >= k0pob .and. k <= k1pob ) then
 where ( lmask(:,:) ) hmfld_e(:,:) = GMVPVVF5(:,:,k)-GMVPVVF5o(:,:,k) 
 endif
 call dumpfield2grads(dumpluo(myproc),luorec,nlon,nlat,real(hmfld_e(1:nlon,1:nlat),kind=jprm))
 clab='POBW'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(hmfld_e(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo
 luorec_o = luorec_o + nlev

 do k=1,nlev
 luorec=nlev-k+1+luorec_o
 hmfld_e = 0.0_jprb
 if ( k >= k0pob .and. k <= k1pob ) then
 where ( lmask(:,:) ) hmfld_e(:,:) = GMVPPDF5(:,:,k)-GMVPPDF5o(:,:,k)
 endif
 call dumpfield2grads(dumpluo(myproc),luorec,nlon,nlat,real(hmfld_e(1:nlon,1:nlat),kind=jprm))
 clab='POPD'
 write(clab(5:6),'(I2.2)') k
 CALL Fnorm(hmfld_e(1:nlon,1:nlat),nlon*nlat,dum1,dum2,dum3,dum4,clab(1:6),.TRUE.)
 enddo
 luorec_o = luorec_o + nlev

 ENDIF

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!! rest of forcing fields
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 IF ( lTT ) THEN

 ZGPUV=0.0_jprb

 do j=j0pob,j1pob
 do i=i0pob,i1pob
 ZGPUV((j-1)*nxmodez+i,k0pob:k1pob,1)=GMVPTF5(i,j,k0pob:k1pob)-GMVPTF5o(i,j,k0pob:k1pob)
 enddo
 enddo

 CALL EDIR_TRANS(PSPSCALAR=GMVSPT,KPROMA=NPROMA,PGP=ZGPUV(:,1:nlevmod,:))

 ELSE
 GMVSPT=0.0_jprb
 ENDIF

 IF ( lPS ) THEN

 ZGPUV=0.0_jprb

 do j=j0pob,j1pob
 do i=i0pob,i1pob
 ZGPUV((j-1)*nxmodez+i,1:1,1)=GMVPPS(i,j)-GMVPPSo(i,j)
 enddo
 enddo

 CALL EDIR_TRANS(PSPSCALAR=GMVSP_FI(1:1,1:nspec),KPROMA=NPROMA,PGP=ZGPUV(:,1:1,:))
 GMVSPPS(1:nspec)=GMVSP_FI(1,1:nspec)

 ELSE
 GMVSPPS(1:nspec)=0.0_jprb
 ENDIF

! Sorry,  No Fi-forcing

 GMVSP_FI(:,:)=0.0_jprb

 deallocate(hmfld_e,spfld,wrk)

      END SUBROUTINE ReadPseudoOb
