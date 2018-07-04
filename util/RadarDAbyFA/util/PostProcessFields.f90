 SUBROUTINE PostProcessFields

 use mod_kons, only : jpim, jprm, missing 
 use mod_luio, only : nout, dumpFAluo
 use mod_domain, only : nlevmod 
 use mod_radar, only : rdnam, jdim, idim 
 use mod_obs, only :   lthinningWNDMask, lthinningREFMask 
 use mod_radar, only : OBSDOWSCAN, OBSREFSCAN, MODDOWSCAN, MODREFSCAN, MODDOWSCANinit, MODREFSCANinit
 use mod_fldalgn, only : FAcorrectionREF, FAcorrectionDOW
 use mod_flds, only : PORO,PRHo,PTF5o,PQF5o,PUF5o,PVF5o,PCLWF5o,PCIWF5o,PSWF5o,PRWF5o,PGWF5o,&
                      PRH,PTF5,PQF5,PUF5,PVF5,PCLWF5,PCIWF5,PSWF5,PRWF5,PGWF5 

 use mod_nml, only : lradarODB, lupsclFA, lINConModLevels, lhydro, nscans, lDumpFAflds4GRADS
 use mod_mpi, only : myproc
 
 implicit none 

! Harm0 and HarmF fields are on different types of levels -> back to model levels 

    write(nout(myproc),*) 'PostProcessFields:Running for radar '//trim(adjustl(rdnam))//'  lradarODB=',lradarODB,&
    '  lINConModLevels=',lINConModLevels,' lupsclFA=',lupsclFA,' lDumpFAflds4GRADS=',lDumpFAflds4GRADS
    
    if ( lINConModLevels ) then

! intp 2 model levels
    call Intp(' A') 

    if ( lradarODB ) then
    call RadarThinning('A')
    if ( lupsclFA ) call PseudoAMDRProc('A')
    endif
 
    else

! generate incr on horinz levels
    call Intp('B1')

    if ( lradarODB ) then
    call RadarThinning('B')
    if ( lupsclFA ) call PseudoAMDRProc('B')
    endif

! intp 2 mod levels 
    call Intp('B2')

    endif

! Process Radar obs for the amplitude ass. (only DOW ! amplitude corr for RH not available!)   
! Fg values computed from corrected fields and MF obsop

    if ( lradarODB ) call RadarObsProc

    if ( lhydro .and. lDumpFAflds4GRADS ) call DumpAllFields

    if ( .not.lhydro .and. lDumpFAflds4GRADS ) call DumpAllFieldsWND
 
    CONTAINS

      subroutine DumpAllFields

      implicit none

! File structure
! PORO
! thinningDOW
! OBSDOWSCAN (isc=1:2)
! MODDOWSCAN (isc=1:2) init
! MODDOWSCAN (isc=1:2) final
!
! thinningREF
! OBSREFSCAN (isc=1:2)
! MODREFSCAN (isc=1:2) init
! MODREFSCAN (isc=1:2) final
!
! u (1:NLEVMOD=65) init
! v (1:NLEVMOD=65) init
! rh (1:NLEVMOD=65) init
! clw (1:NLEVMOD=65) init
! ciw (1:NLEVMOD=65) init
! sw (1:NLEVMOD=65) init
! rw (1:NLEVMOD=65) init
! gw (1:NLEVMOD=65) init
! T  (1:NLEVMOD=65) init
! Q  (1:NLEVMOD=65) init

! u (1:NLEVMOD=65) final 
! v (1:NLEVMOD=65) final 
! rh (1:NLEVMOD=65) final
! clw (1:NLEVMOD=65) final
! ciw (1:NLEVMOD=65) final
! sw (1:NLEVMOD=65) final
! rw (1:NLEVMOD=65) final
! gw (1:NLEVMOD=65) final
! T  (1:NLEVMOD=65) final
! Q  (1:NLEVMOD=65) final

      integer :: ndmpout,k,luorec

      ndmpout=dumpFAluo(myproc)
      luorec=1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PORO(1:idim,1:jdim),kind=jprm))

      FAcorrectionDOW(:,:,1)=1.0

      if ( lradarODB ) then
      where ( .not.lthinningWNDMask ) FAcorrectionDOW(:,:,1)=missing 
      endif

      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(FAcorrectionDOW(1:idim,1:jdim,1),kind=jprm))

      do k=1,nscans
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(OBSDOWSCAN(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nscans
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(MODDOWSCANinit(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nscans
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(MODDOWSCAN(1:idim,1:jdim,k),kind=jprm))
      enddo

      FAcorrectionREF(:,:,1)=1.0

      if ( lradarODB ) then
      where ( .not.lthinningREFMask ) FAcorrectionREF(:,:,1)=missing
      endif

      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(FAcorrectionREF(1:idim,1:jdim,1),kind=jprm))

      do k=1,nscans
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(OBSREFSCAN(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nscans
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(MODREFSCANinit(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nscans
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(MODREFSCAN(1:idim,1:jdim,k),kind=jprm))
      enddo
!
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PUF5o(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PVF5o(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PRHo(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PCLWF5o(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PCIWF5o(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PRWF5o(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PSWF5o(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PGWF5o(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PTF5o(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PQF5o(1:idim,1:jdim,k),kind=jprm))
      enddo
!
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PUF5(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PVF5(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PRH(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PCLWF5(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PCIWF5(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PRWF5(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PSWF5(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PGWF5(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PTF5(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PQF5(1:idim,1:jdim,k),kind=jprm))
      enddo

      end subroutine DumpAllFields

      subroutine DumpAllFieldsWND

      implicit none

! File structure
! PORO
! thinningDOW
! OBSDOWSCAN (isc=1:2)
! MODDOWSCAN (isc=1:2) init
! MODDOWSCAN (isc=1:2) final
!
! u (1:NLEVMOD=65) init
! v (1:NLEVMOD=65) init

! u (1:NLEVMOD=65) final
! v (1:NLEVMOD=65) final

      integer :: ndmpout,k,luorec

      ndmpout=dumpFAluo(myproc)
      luorec=1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PORO(1:idim,1:jdim),kind=jprm))

      FAcorrectionDOW(:,:,1)=1.0

      if ( lradarODB ) then
      where ( .not.lthinningWNDMask ) FAcorrectionDOW(:,:,1)=missing
      endif

      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(FAcorrectionDOW(1:idim,1:jdim,1),kind=jprm))

      do k=1,nscans
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(OBSDOWSCAN(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nscans
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(MODDOWSCANinit(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nscans
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(MODDOWSCAN(1:idim,1:jdim,k),kind=jprm))
      enddo

      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PUF5o(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PVF5o(1:idim,1:jdim,k),kind=jprm))
      enddo

      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PUF5(1:idim,1:jdim,k),kind=jprm))
      enddo
      do k=1,nlevmod
      luorec=luorec+1
      call dumpfield2grads(ndmpout,luorec,idim,jdim,real(PVF5(1:idim,1:jdim,k),kind=jprm))
      enddo

      end subroutine DumpAllFieldsWND

 END SUBROUTINE PostProcessFields
