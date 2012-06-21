!=============================================================
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  Sous-programmes 
!     batodb_ecrloco 
!     batodb_ecrbody
!     batodb_ecrerrstat
!     batodb_ecrupdate
!     batodb_divers
!=============================================================

SUBROUTINE batodb_ecrloco(kpool,KTNBDATA)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  arguments
!   KTNBDATA : nb de donnees
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE, ONLY : INBOBS, INBPOOL, IADRO, CLSID, ZOBIN, ISORT,  &
 &     NABSO, RABSO, RABSI, RADIANS, NCISTD, NCIOTP, NCIDAT, NCIETM,  &
 &     NCILAT, NCILON, NCIOCH, NCIALT, NCIRFL, NULOUT, ZDATALOC, ITNBOPO
USE YOMCOCTP, ONLY : NGTHR1, NGTHR2, NGTHRB, NSATOB, NSATEM, NSYNOP, &
 &     NPILOT, NTEMP, NDRIBU, NSTB87, NSCATT, NSHSCD, NATSHS
USE YOMVNMB, ONLY : NVNUMB
USE YOMCMA, ONLY : NO1DVLV, NRESUPD
USE YOMDB
USE PARDIMO, ONLY : JPNOTP
implicit none
#include "batodb_fonction.h"

  INTEGER_M, INTENT(IN)  :: kpool, KTNBDATA(INBPOOL,JPNOTP,6)
  INTEGER_M :: jobs, j, josat, ioad, icodmes , jtyp, ingth, iotp, isat
  INTEGER_M :: irfl, jcq, id, istd, iamend, itypcol, inbosat, iobsat
  INTEGER_M :: icq(5), info(3)

#include "openmp_obs.h"

  info(:) = 0
  inbosat = 0

! - I -  initialisation table HDR
!=========================================================
  info(1) = ITNBOPO(kpool)
  info(2) = kpool
  call getatdb('@HDR',-1,info,2)  ! allocate ROBHDR
  write(NULOUT,*) 'HDR : ROBHDR(',ubound(ROBHDR,1)-1,',',ubound(ROBHDR,2),  &
    & ') info : ', info(1:2)
  do j=1,ITNBOPO(kpool)
    jobs=int(sum(ITNBOPO(0:kpool-1)))+j
    ioad = IADRO(jobs)  ! adresse initiale apres rangement
    iotp    = int(ZOBIN(ioad+NCIOTP))
    icodmes = MOD( int(ZOBIN(ioad+NCIOCH)) , 1000 )

! - 1 -  initialisation valeurs constantes de la loco
!---------------------------------------------------------
    ROBHDR(j,:) = 0
    ROBHDR(j,MDBONM) = ISORT(jobs)        ! int:seqno@hdr !xxx
    ROBHDR(j,MDBOTP) = int(ZOBIN(ioad+NCIOTP)) ! pk2int:obstype@hdr
    ROBHDR(j,MDB_SUBTYPE_AT_HDR)  = ZDATALOC(jobs,7) ! susbtype@hdr
    ROBHDR(j,MDBDAT) = int(ZOBIN(ioad+NCIDAT)) ! YYYYMMDD:date@hdr
    ROBHDR(j,MDBETM) = int(ZOBIN(ioad+NCIETM)) ! HHMMSS:time@hdr
    ROBHDR(j,MLNK_HDR2BODY(2)) = ZDATALOC(jobs,1)    
    ROBHDR(j,MLNK_HDR2ERRSTAT(2)) = ZDATALOC(jobs,1) 
    ROBHDR(j,MLNK_HDR2UPDATE(2,1:NRESUPD)) = ZDATALOC(jobs,1)  
    ROBHDR(j,MDBRST)  = _ZERO_             ! STATUS_t:status@hdr
    ROBHDR(j,MDBREV1) = _ZERO_             ! REPORT_EVENT1_t:event1@hdr
    ROBHDR(j,MDBRBLE) = _ZERO_             ! REPORT_BLACKLIST_t:blacklist@hdr
    ROBHDR(j,MDBBOX)  = NABSO              ! pk9int:sortbox@hdr

    ROBHDR(j,MDBSID)=transfer(CLSID(jobs),ROBHDR(jobs,MDBSID)) ! string:statid@hdr

    ROBHDR(j,MDBLAT) = ZOBIN(ioad+NCILAT) * RADIANS   ! real8:lat@hdr
    ROBHDR(j,MDBLON) = ZOBIN(ioad+NCILON) * RADIANS   ! real8:lon@hdr
    if( ZOBIN(ioad+NCIALT) /= RABSI) then
      ROBHDR(j,MDBALT) = ZOBIN(ioad+NCIALT)         ! pk9real:stalt@hdr
    else
      ROBHDR(j,MDBALT) = RABSO
    endif
    ROBHDR(j,MDBMOR) = RABSO
    ROBHDR(j,MDBTLA) = RABSO
    ROBHDR(j,MDBTLO) = RABSO
    ROBHDR(j,MDBINS) = NABSO
    ROBHDR(j,MDBREV2)= NABSO
    if ( icodmes == NGTHRB ) ROBHDR(j,MDBSSIA) = ZDATALOC(jobs,11) ! pk9int:sensor@hdr
    if ((iotp == NSATOB).or.(iotp == NSATEM).or.(iotp == NSCATT)) then
       read(CLSID(jobs),'(i8)')  isat
       ROBHDR(j,MDB_IDENT_AT_HDR)=isat
    endif
    if (iotp == NSYNOP) then 
      if ((icodmes >= NSHSCD).and.(icodmes <= NATSHS)) then   ! ship
	if (ROBHDR(j,MDBALT) <= 0) then
	  ROBHDR(j,MDBHOANS)=24.
        else
	  ROBHDR(j,MDBHOANS)=ROBHDR(j,MDBALT)
	  ROBHDR(j,MDBALT) = RABSO
        endif
      else
	ROBHDR(j,MDBHOANS)=10
      endif
      ROBHDR(j,MDBHOBAS)=RABSO
    endif
    if (iotp == NDRIBU) then 
      ROBHDR(j,MDBHOAND)=RABSO
      ROBHDR(j,MDBHOBAD)=RABSO
    endif
    if (iotp == NTEMP) then 
      ROBHDR(j,MDBHOANT)=RABSO
      ROBHDR(j,MDBHOBAT)=RABSO
    endif
    if (iotp == NPILOT) then 
      ROBHDR(j,MDBHOANP)=RABSO
      ROBHDR(j,MDBHOBAP)=RABSO
    endif
    if ((icodmes == NGTHRB).and.(CLSID(jobs)(6:8) == '784')) then  ! airs
      ROBHDR(j,MDBREV2)=ZDATALOC(jobs,19)            ! couche nuageuse  xx provisoire xx
      ROBHDR(j,MDB_SUBTYPE_AT_HDR)=ZDATALOC(jobs,20) ! numero orbite  xx provisoire xx
      ROBHDR(j,MDBBOX)=ZDATALOC(jobs,21)             ! numero paquet  xx provisoire xx
      ROBHDR(j,MDBINS)=ZDATALOC(jobs,22)             ! instrument   xx provisoire xx
    endif

! - I.2 - saisie des valeurs complexes de la loco
!--------------------------------------------------------

! - I.2.1 - caracteristique de l'obs NCMOCH
!.........................................................
    ROBHDR(j,MDBOCH) =  ZDATALOC(jobs,2)    ! OBSCHAR_t:obschar@hdr

! - I.2.2 - codes qualite NCMRFL
!.........................................................
    irfl   = 0
    icq(1) = mod( int(ZOBIN(ioad+NCIRFL)) , 10 )
    icq(2) = mod( int(ZOBIN(ioad+NCIRFL))/10 , 10 )
    icq(3) = mod( int(ZOBIN(ioad+NCIRFL))/100 , 10 )
    icq(4) = mod( int(ZOBIN(ioad+NCIRFL))/1000 , 10 )
    icq(5) = mod( int(ZOBIN(ioad+NCIRFL))/10000 , 10 )
    do jcq=1,5
      id    = (jcq-1)*6
      irfl  = KBITEC(irfl,0,id+1)
      irfl  = KBITEC(irfl,0,id+2)
      irfl  = KBITEC(irfl,0,id+3)
      irfl  = KBITEC(irfl,icq(jcq),id+4)
      irfl  = KBITEC(irfl,0,id+6)
    enddo
    ROBHDR(j,MDBRFL) = irfl     ! REPORT_RDBFLAG_t:rdbflag@hdr


! - I.2.3 - code propre au site de production NCMSTD
!.........................................................
    istd    = 0
    iamend  = mod( int(ZOBIN(ioad+NCISTD)) , 1000 )
    itypcol = mod( int(ZOBIN(ioad+NCISTD))/1000 , 100 )
    istd    = KBITEC(istd,iamend,1)
    istd    = KBITEC(istd,itypcol,5)
    ROBHDR(j,MDBSTD) = istd     ! pk9int:sitedep@hdr

! - I.2.4 - init odb MLNK_HDR2SAT(2)  
!-----------------------------------------
    if ( (icodmes == NGTHR1).or.(icodmes == NGTHR2).or. & ! tovs/atovs ngthr1,ngthr2
     &   (icodmes == NGTHRB).or.                        & ! atovs bruts ngthrb
     &   (iotp == NSCATT).or.                           & ! scatt
     &   (iotp == NSATOB) )  then                         ! satob
       inbosat = inbosat + 1
       ROBHDR(j,MLNK_HDR2SAT(2)) = 1  
    endif

  enddo
  call putatdb('@HDR',-1,info,2) 


! - II -  initialisation table SAT
!=========================================================
  info(1) = inbosat
  info(2) = kpool
  call getatdb('@SAT',-1,info,2)  ! allocate SATHDR
  write(NULOUT,*) 'SAT : SATHDR(',ubound(SATHDR,1)-1,',',ubound(SATHDR,2),  &
    & ') info : ', info(1:2)
  SATHDR(:,:)=0
  iobsat=0
  do j=1,ITNBOPO(kpool)
    jobs=int(sum(ITNBOPO(0:kpool-1)))+j
    ioad = IADRO(jobs)  ! adresse initiale apres rangement
    iotp    = int(ZOBIN(ioad+NCIOTP))
    icodmes = mod( int(ZOBIN(ioad+NCIOCH)) , 1000 )
    if ( (icodmes == NGTHR1).or.(icodmes == NGTHR2) ) then  ! tovs/atovs ngthr1,ngthr2
      iobsat = iobsat + 1
      read(CLSID(jobs),'(i8)') isat
      SATHDR(iobsat,MLNK_SAT2RTOVS(2)) = 1
      SATHDR(iobsat,MDB_SATID_AT_SAT) = isat
    elseif (icodmes == NGTHRB)   then                       ! ngthrb
      iobsat = iobsat + 1
      read(CLSID(jobs),'(i8)') isat
      SATHDR(iobsat,MLNK_SAT2ATOVS(2)) = 1
      SATHDR(iobsat,MDB_SATID_AT_SAT) = isat
    elseif (iotp == NSATOB)  then                           ! satob
      iobsat = iobsat + 1
      read(CLSID(jobs),'(i8)') isat
      SATHDR(iobsat,MLNK_SAT2SATOB(2)) = 1
      SATHDR(iobsat,MDB_SATID_AT_SAT) = isat
    elseif (iotp == NSCATT ) then                           ! scatt
      iobsat = iobsat + 1
      read(CLSID(jobs),'(i8)') isat
      SATHDR(iobsat,MLNK_SAT2SCATT(2)) = 1
      SATHDR(iobsat,MDB_SATID_AT_SAT) = isat
    endif
  enddo
  call putatdb('@SAT',-1,info,2)


! - III -  initialisation table SATHDR
!=========================================================

! - III.3 - saisie de la partie optionnelle de la loco
!---------------------------------------------------------         

! - III.3.1 - SATOB
!.........................................................
  info(1) = KTNBDATA(kpool,NSATOB,1) 
  if (info(1) > 0) then
    info(2) = kpool
    info(3) = NSATOB
    call getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
    write(NULOUT,*) 'SATHDR-satob : SATHDR(',ubound(SATHDR,1)-1,',',ubound(SATHDR,2),  &
      & ') info : ', info(1:3)
    josat=0
    SATHDR(:,:) = 0
    boucle_obs_satob : do j=1,ITNBOPO(kpool)
      jobs=int(sum(ITNBOPO(0:kpool-1)))+j
      ioad = IADRO(jobs)
      icodmes = mod( int(ZOBIN(ioad+NCIOCH)) , 1000 )
      iotp    = int(ZOBIN(ioad+NCIOTP))
      if ( iotp /= NSATOB ) cycle boucle_obs_satob
      josat = josat + 1
      SATHDR(josat,MDBSBCMM) = NABSO
      SATHDR(josat,MDBSBIUP) = NABSO
      if (icodmes == NSTB87) then
        SATHDR(josat,MDBSBQI1) = ZDATALOC(jobs,11)   ! mdbsbqi1 - qi[1]@satob
        SATHDR(josat,MDBSBQI2) = ZDATALOC(jobs,12)   ! mdbsbqi2 - qi[2]@satob
        SATHDR(josat,MDBSBQI3) = ZDATALOC(jobs,13)   ! mdbsbqi3 - qi[3]@satob
        SATHDR(josat,MDBSBDPT) = ZDATALOC(jobs,14)   ! mdbsbdpt - dataproc@satob
      else
        SATHDR(josat,MDBSBQI1) = RABSO
        SATHDR(josat,MDBSBQI2) = RABSO
        SATHDR(josat,MDBSBQI3) = RABSO
        SATHDR(josat,MDBSBDPT) = NABSO
      endif
    enddo boucle_obs_satob
    call putatdb('@SATHDR',-1,info,3) 
  endif

! - III.3.2 - tovs/atovs - donnees preprocessees  NGTHR1
!         tovs - donnees preprocessees  NGTHR2
!.........................................................
  do jtyp=3,4  ! 3=ngthr1  4=ngthr2
  if ( KTNBDATA(kpool,NSATEM,jtyp) /= 0) then  
    if (jtyp == 3) ingth=NGTHR1
    if (jtyp == 4) ingth=NGTHR2
    info(1) = KTNBDATA(kpool,NSATEM,jtyp)  
    info(2) = kpool
    info(3) = ingth*100 + NSATEM
    call getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
    write(NULOUT,*) 'SATHDR-',ingth,' : SATHDR(',ubound(SATHDR,1)-1,',',ubound(SATHDR,2),  &
      & ') info : ', info(1:3)
    josat=0
    SATHDR(:,:) = 0
    boucle_obs_ngthr : do j=1,ITNBOPO(kpool)
      jobs=int(sum(ITNBOPO(0:kpool-1)))+j
      ioad = IADRO(jobs)
      icodmes = mod( int(ZOBIN(ioad+NCIOCH)) , 1000 )
      iotp    = int(ZOBIN(ioad+NCIOTP))
      if ( icodmes /= ingth ) cycle boucle_obs_ngthr
      josat = josat + 1
      SATHDR(josat,MLNK_RTOVS2RTOVS_BODY(2)) = ZDATALOC(jobs,1)
      SATHDR(josat,MLNK_RTOVS2RTOVS_SLEV(2)) = 1
      SATHDR(josat,MLNK_RTOVS2RTOVS_MLEV(2)) = NO1DVLV
      SATHDR(josat,MLNK_RTOVS2RTOVS_PRED(2)) = 1
      SATHDR(josat,MDBSOE) = ZDATALOC(jobs,11)    ! pk9real:solar_elevation@rtovs
      if(ZDATALOC(jobs,12) /= RABSI) then         ! pk9int:numchan@rtovs
         SATHDR(josat,MDBCHU) = ZDATALOC(jobs,12)
      else
	 SATHDR(josat,MDBCHU) = RABSO
      endif
      SATHDR(josat,MDBDPT) = ZDATALOC(jobs,13)    ! pk9int:dataproc@rtovs
      SATHDR(josat,MDBSLC) = ZDATALOC(jobs,14)    ! pk9int:loc_counter@rtovs
      if(ZDATALOC(jobs,15) /= RABSI) then      ! pk9real:ozone@rtovs
         SATHDR(josat,MDBOZO) = ZDATALOC(jobs,15)
      else
	 SATHDR(josat,MDBOZO) = RABSO
      endif
      if(ZDATALOC(jobs,16) /= RABSI) then      ! pk9real:press_1@rtovs
         SATHDR(josat,MDBPP1) = ZDATALOC(jobs,16)
      else
	 SATHDR(josat,MDBPP1) = RABSO
      endif
      SATHDR(josat,MDBCLC) = ZDATALOC(jobs,17)    ! pk9int:cloud_cover@rtovs 
      SATHDR(josat,MDBLSQ) = ZDATALOC(jobs,18)   ! pk9int:landsea@rtovs
      if ((CLSID(jobs)(6:8) /= '206').and.(CLSID(jobs)(6:8) /= '207')) then
        SATHDR(josat,MDBHLS) = ZDATALOC(jobs,19) ! pk9real:landsurf_height@rtovs
      else
        SATHDR(josat,MDBVS4) = ZDATALOC(jobs,19)*100 ! pk9int:vertsign_4@rtovs - zenith 206/207
      endif
      SATHDR(josat,MDBSKT) = ZDATALOC(jobs,20)   ! pk9real:skintemp@rtovs  
      SATHDR(josat,MDBPP2) = ZDATALOC(jobs,21)   ! pk9real:press_2@rtovs
    enddo boucle_obs_ngthr
    call putatdb('@SATHDR',-1,info,3) 
    info(1) = KTNBDATA(kpool,NSATEM,jtyp) 
    info(2) = kpool
    info(3) = ingth*100 + NSATEM
    call getatdb('@SATSLEV',-1,info,3)  ! allocate SATSLEV
    write(NULOUT,*) 'SATSLEV-',ingth,' : SATSLEV(',ubound(SATSLEV,1)-1,',',ubound(SATSLEV,2),  &
      & ') info : ', info(1:3)
    SATSLEV(:,:) = RABSO
    call putatdb('@SATSLEV',-1,info,3)
    info(1) = KTNBDATA(kpool,NSATEM,jtyp)*NO1DVLV  
    info(2) = kpool
    info(3) = ingth*100 + NSATEM
    call getatdb('@SATMLEV',-1,info,3)  ! allocate SATMLEV
    write(NULOUT,*) 'SATMLEV-',ingth,' : SATMLEV(',ubound(SATMLEV,1)-1,',',ubound(SATMLEV,2),  &
      & ') info : ', info(1:3)
    SATMLEV(:,:) = RABSO
    call putatdb('@SATMLEV',-1,info,3)
    info(1) = KTNBDATA(kpool,NSATEM,jtyp) 
    info(2) = kpool
    info(3) = ingth*100 + NSATEM
    call getatdb('@SATPRED',-1,info,3)  ! allocate SATPRED
    write(NULOUT,*) 'SATPRED-',ingth,' : SATPRED(',ubound(SATPRED,1)-1,',',ubound(SATPRED,2),  &
      & ') info : ', info(1:3)
    SATPRED(:,:) = RABSO
    call putatdb('@SATPRED',-1,info,3)
  endif
  enddo

! - III.3.3 - atovs - donnees brutes  NGTHRB
!.........................................................
  if ( KTNBDATA(kpool,NSATEM,5) /= 0) then 
    info(1) = KTNBDATA(kpool,NSATEM,5)  
    info(2) = kpool
    info(3) = NGTHRB*100 + NSATEM
    call getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
    write(NULOUT,*) 'SATHDR-ngthrb : SATHDR(',ubound(SATHDR,1)-1,',',ubound(SATHDR,2),  &
      & ') info : ', info(1:3)
    josat=0
    boucle_obs_ngthrb : do j=1,ITNBOPO(kpool)
      jobs=int(sum(ITNBOPO(0:kpool-1)))+j
      ioad = IADRO(jobs)
      icodmes = mod( int(ZOBIN(ioad+NCIOCH)) , 1000 )
      if ( icodmes /= NGTHRB ) cycle boucle_obs_ngthrb
      josat = josat + 1
      SATHDR(josat,MLNK_ATOVS2ATOVS_PRED(2)) = 1
      SATHDR(josat,MDBSTHA) = ZDATALOC(jobs,14)   ! mdbstha - station_height@atovs
      SATHDR(josat,MDBSAZA) = ZDATALOC(jobs,15)   ! mdbsaza - zenith@atovs
      SATHDR(josat,MDBFOVA) = ZDATALOC(jobs,13)   ! mdbfova - fov@atovs
      SATHDR(josat,MDBSABA) = ZDATALOC(jobs,16)   ! mdbsaba - bearing_azimuth@atovs
      SATHDR(josat,MDBSOZA) = ZDATALOC(jobs,17)   ! mdbsoza - solar_zenith@atovs
      SATHDR(josat,MDBSOBA) = ZDATALOC(jobs,18)   ! mdbsoba - solar_azimuth@atovs
      SATHDR(josat,MDBSCLA) = ZDATALOC(jobs,12)   ! mdbscla - scanline@atovs
    enddo boucle_obs_ngthrb
    call putatdb('@SATHDR',-1,info,3) 
    info(1) = KTNBDATA(kpool,NSATEM,5)  
    info(2) = kpool
    info(3) = NGTHRB*100 + NSATEM
    call getatdb('@SATPRED',-1,info,3)  ! allocate SATPRED
    write(NULOUT,*) 'SATPRED-',NGTHRB,' : SATPRED(',ubound(SATPRED,1)-1,',',ubound(SATPRED,2),  &
      & ') info : ', info(1:3)
    SATPRED(:,:) = RABSO
    call putatdb('@SATPRED',-1,info,3)
  endif

! - III.3.4 - SCATT
!.........................................................
  if ( KTNBDATA(kpool,NSCATT,1) /= 0) then 
    info(1) = KTNBDATA(kpool,NSCATT,1)
    info(2) = kpool
    info(3) = NSCATT
    call getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
    write(NULOUT,*) 'SATHDR-scatt : SATHDR(',ubound(SATHDR,1)-1,',',ubound(SATHDR,2),  &
      & ') info : ', info(1:3)
    josat=0
    SATHDR(:,:) = 0
    boucle_obs_scatt : do j=1,ITNBOPO(kpool)
      jobs=int(sum(ITNBOPO(0:kpool-1)))+j
      ioad = IADRO(jobs)
      icodmes = mod( int(ZOBIN(ioad+NCIOCH)) , 1000 )
      iotp    = int(ZOBIN(ioad+NCIOTP))
      if ( iotp /= NSCATT ) cycle boucle_obs_scatt
      josat = josat + 1
      SATHDR(josat,MLNK_SCATT2SCATT_BODY(2)) = ZDATALOC(jobs,1)
      SATHDR(josat,MDBSCSAT) = ZDATALOC(jobs,11)  ! mdbscsat - track@scatt
      SATHDR(josat,MDBSCCNO) = ZDATALOC(jobs,12)  ! mdbsccno - cellno@scatt
      SATHDR(josat,MDBSCPFL) = ZDATALOC(jobs,13)  ! mdbscpfl - prodflag@scatt
    enddo boucle_obs_scatt
    call putatdb('@SATHDR',-1,info,3)
  endif

RETURN
END SUBROUTINE batodb_ecrloco

!======================================================================

SUBROUTINE batodb_ecrbody(kpool,KTNBDATA) 

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  arguments
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE
USE YOMCOCTP, ONLY : NSYNOP, NTEMP, NPILOT, NSATEM, NWPPCD, NEWPPCD, &
  &   NGTHR1, NGTHR2, NSCATT, NGTHRB
USE YOMVNMB, ONLY : NVNUMB
USE YOMCST, ONLY : RD, RG
USE PARDIMO, ONLY : JPNOTP
USE YOMDB
implicit none
#include "batodb_fonction.h"

  INTEGER_M, intent(IN) :: kpool, KTNBDATA(INBPOOL,JPNOTP,6)
  INTEGER_M :: jobs, iwagon, jw, icodmes, irdfl, ivcv, ivpa
  INTEGER_M :: ibnsv, ibnst, ibnvx, ibtro, ibsur, ibpar, iidnv
  INTEGER_M :: iflg, idsta, iotp, iprod, inlv, ioadw, iflgz
  INTEGER_M :: iflgp, iniv, iovnm, j, jj, ingth, jtyp, ioff
  INTEGER_M :: ilndiap(JPMXVNM), ilndiapw, itlnloc(10), ilnlocw
  INTEGER_M :: info(3)
  REAL_B :: RAD2DEG, zalt, zpres, zzdt, zzdz, zu, zv, zdir
  RAD2DEG(zdir) = 57.295779513082323_JPRB * zdir

#include "openmp_obs.h"

!  initialisation table BODY
!===================================
  info(1)=INBWAG      ! nb de wagons   
  info(2) = kpool
  call getatdb('@BODY',-1,info,2)  ! allocate ROBODY
  write(NULOUT,*) 'BODY : ROBODY(',ubound(ROBODY,1)-1,',',ubound(ROBODY,2),  &
      & ') info : ', info(1:2)

  ROBODY(1:INBWAG,:) = 0
  ROBODY(1:INBWAG,MDBPRL) = RABSO
  ROBODY(1:INBWAG,MDB_AUX1_AT_BODY) = RABSO
  iwagon=0

  boucle_obs_body : do j=1,ITNBOPO(kpool)
    jobs=int(sum(ITNBOPO(0:kpool-1)))+j
    iotp  = int(ZOBIN(IADRO(jobs)+NCIOTP))
    icodmes = mod( int(ZOBIN(IADRO(jobs)+NCIOCH)) , 1000 )
    iprod = mod( int(ZOBIN(IADRO(jobs)+NCIOCH))/1000 , 1000 )
    inlv  = int(ZOBIN(IADRO(jobs)+NCINLV))

    call batodb_saisielndiap(jobs,iotp,icodmes,ilndiap)
    call batodb_saisielnloc(iotp,icodmes,CLSID(jobs),iprod,itlnloc)

!  - I.1 -  Saisie des parametres "simples" des wagons et
!           de la partie dependante du type de l'obs.
!========================================================

    boucle_wagon_body : do jw=1,inlv   ! boucle sans decompte des vents
      iwagon = iwagon + 1
      ioadw = IADRO(jobs) + NCILET + (jw-1)*NCILBO
      iovnm = int(ZOBIN(ioadw+NCIVNM))
! partie fixe du wagon
      ROBODY(iwagon,MDBVNM) = iovnm                 ! pk5int:varno@body
      ROBODY(iwagon,MDBVCO) = _ONE_                 ! pk5int:vertco_type@body 
      ROBODY(iwagon,MDBDEV1) = _ZERO_               ! DATUM_EVENT1_t:event1@body
      ROBODY(iwagon,MDBDBLE) = _ZERO_               ! DATUM_BLACKLIST_t:blacklist@body
      ROBODY(iwagon,MDBESQN) = iwagon               ! pk5int:entryno@body
      if ((ZOBIN(ioadw+NCIPPP) == RABSI).or.(iotp == NSCATT)) then
        ROBODY(iwagon,MDBPPP) = RABSO               ! pk9real:press@body
        ROBODY(iwagon,MDBPRL) = RABSO          
	ZDATAWAG(iwagon,4) = NABSO
      else
	ROBODY(iwagon,MDBPPP) = abs( ZOBIN(ioadw+NCIPPP) )  ! pk9real:press_rl@body
        if ((icodmes == NGTHRB).and.(CLSID(jobs)(6:8) == '784')) then  ! airs
	  ROBODY(iwagon,MDBPRL) = abs( ZOBIN(ioadw+NCIPRL) )
        else
	  ROBODY(iwagon,MDBPRL) = ROBODY(iwagon,MDBPPP)       ! pk9real:press@body
        endif
	ZDATAWAG(iwagon,4) = _ONE_     ! canari standard
      endif
! partie dependante de l'obs
      ROBODY(iwagon,MDBDEV2) = _ZERO_           
      if (iotp == NSYNOP) ROBODY(iwagon,MDBSYPC) = RABSO  ! pk9int:ppcode@body
      if ( (iotp == NTEMP).or.(iotp == NPILOT) ) then
        ibnsv = KBITLU(int(ZOBIN(ioadw+NCIFLG)), 5,1) ! niveau significatif de vent
        ibnst = KBITLU(int(ZOBIN(ioadw+NCIFLG)), 6,1) ! niveau significatif de temperature
        ibnvx = KBITLU(int(ZOBIN(ioadw+NCIFLG)), 7,1) ! niveau de vent maximal
        ibtro = KBITLU(int(ZOBIN(ioadw+NCIFLG)), 8,1) ! niveau tropopause
        ibsur = KBITLU(int(ZOBIN(ioadw+NCIFLG)),10,1) ! niveau de surface
        ibpar = KBITLU(int(ZOBIN(ioadw+NCIFLG)),14,2) ! 0=A, 1=B, 2=C, 3=D
        iidnv = 0
        iidnv = KBITEC(iidnv,ibnvx,1)     ! NPMWLBP
        iidnv = KBITEC(iidnv,ibtro,2)     ! NPTROBP
        iidnv = KBITEC(iidnv,1,6-ibpar)   ! NPxPABD  x=A,B,C,D
        iidnv = KBITEC(iidnv,ibsur,7)     ! NPSURBP
        iidnv = KBITEC(iidnv,ibnsv,8)     ! NPSWLBP
        iidnv = KBITEC(iidnv,ibnst,9)     ! NPSTLBP
        ROBODY(iwagon,MDBTELID) = iidnv   ! LEVEL_t:level@body   MDBTELID=MDBPILID
      endif

! - I.2 - Saisie des parametres "complexes" des wagons
!=========================================================

! - I.2.1 - codes qualite base de donnees (NCMRDFL)
!---------------------------------------------------------
      if (iotp /= NSCATT) then
	if (CLSID(jobs)(6:8) /= '784') then
          irdfl = 0
          ivcv  = 0
          ivpa  = 0
          if ( int(ZOBIN(ioadw+NCIFLG)) /= NABSI ) then
            if (KBITLU(int(ZOBIN(ioadw+NCIFLG)),1,2) == 2) ivcv=3 ! cq coor. verticale
            if (KBITLU(int(ZOBIN(ioadw+NCIFLG)),3,2) == 2) ivpa=3 ! cq parametre mesure
          endif
          irdfl = KBITEC(irdfl,ivcv,4)      ! cq coor. verticale  bits 4 et 5
          irdfl = KBITEC(irdfl,ivpa,19)     ! cq para. mesure  bits 4 et 5 -> 19 et 20
	else  ! airs
	  ivpa  = 0
	  irdfl = 0
	  if ( KBITLU(int(ZOBIN(ioadw+NCIFLG)),1,9) /= 2 ) ivpa=3    ! 1 pb quelque part
	  irdfl = KBITEC(irdfl,ivpa,19)     ! cq para. mesure  bits 4 et 5 -> 19 et 20
        endif
      endif
      ROBODY(iwagon,MDBRDFL) = irdfl    ! DATUM_RDBFLAG_t:rdbflag@body

! - I.2.3 - conversion altitude en pression si necessaire
!---------------------------------------------------------
      ioadw = IADRO(jobs) + NCILET + (jw-1)*NCILBO
      if ( int(ZOBIN(ioadw+NCIFLG)) /= NABSI ) then
        iflgz = KBITLU(int(ZOBIN(ioadw+NCIFLG)),13,1)
        if ( iflgz == 1 ) then
	  ZDATAWAG(iwagon,4) = _TWO_
          if ( icodmes == NWPPCD )  ROBODY(iwagon,MDBPRL) = &
           & ROBODY(iwagon,MDBPRL) + ZOBIN(IADRO(jobs)+NCIALT)
          zalt = ROBODY(iwagon,MDBPRL)
          if ( (iotp == NPILOT).and. &
           &   (icodmes /= NWPPCD).and.(icodmes /= NEWPPCD)) then
             zalt = zalt / RG
	     ROBODY(iwagon,MDBPRL) = zalt
	  endif
	  iniv=1
          do jj=1,9
            if (zalt > RATMSZ(jj)) iniv=jj
          enddo
          zzdt = RDTDZ(iniv)
          zzdz = zalt - RATMSZ(iniv)
          if ( zzdt /= _ZERO_ ) then
            zpres = RATMSP(iniv) * &
             &    (1.+zzdt*zzdz/RATMST(iniv))**(-RG/RD/zzdt)
          else
            zpres = RATMSP(iniv) * &
             &    exp(-RG/RD/RATMST(iniv)*zzdz)
          endif
          ROBODY(iwagon,MDBPPP) = zpres
        endif
      endif

! - I.2.3 - codes liste noire (NCMFLG et NCMDSTA)
!---------------------------------------------------------
      iflg    = 0
      idsta   = 0
      idsta = KBITEC(idsta,IPACTIF(iovnm),1)
      idsta = KBITEC(idsta,IPPASSIF(iovnm),2)
      ilnlocw=0; ilndiapw=ilndiap(iovnm)
      if(ilndiap(iovnm) > 0) call batodb_saisielndiapw(ilndiap(iovnm),iwagon,ilndiapw)
      if(sum(itlnloc(:)) /= 0) call batodb_saisielnlocw(itlnloc,iovnm,jobs,iwagon,ilnlocw)
      if ( (ilndiapw < 0).or.(ilnlocw == -1)) then  ! noir-listage
        iflg  = KBITEC(iflg,1,20)
        idsta = KBITEC(idsta,1,4)
      else
        iflg  = KBITEC(iflg,1,17)
      endif
      ROBODY(iwagon,MDBFLG) = iflg       ! DATUM_FLAG_t:anflag@body
      ROBODY(iwagon,MDBDSTA) = idsta     ! STATUS_t:status@body

! - I.2.4 - Saisie des valeurs observees ou mesurees
!     mise a jour NCMESQN 
!=========================================================

! - 4.1 - Saisie d'un vent (conversion de DD et FF en u et v)
!---------------------------------------------------------------
      if ( (iovnm == NVNUMB(1)).or.(iovnm == NVNUMB(56)) ) then
        iwagon = iwagon + 1    ! dedoublement du wagon
        ROBODY(iwagon,MDBVCO:MDBTELID)  = ROBODY(iwagon-1,MDBVCO:MDBTELID)
        ROBODY(iwagon,MDBESQN) = iwagon
        ROBODY(iwagon-1,MDBVAR) = - ZOBIN(ioadw+NCIPRL) *  &   ! real8:obsvalue@body
         &        sin(ZOBIN(ioadw+NCIVAR)*RADIANS)
        ROBODY(iwagon,MDBVAR) = -ZOBIN(ioadw+NCIPRL) * &
         &        cos(ZOBIN(ioadw+NCIVAR)*RADIANS)
        ROBODY(iwagon-1,MDB_AUX1_AT_BODY) = ZOBIN(ioadw+NCIPRL)  ! ff
        ROBODY(iwagon,MDB_AUX1_AT_BODY)   = ZOBIN(ioadw+NCIVAR)  ! dd
        ROBODY(iwagon,MDBVNM) = int(ZOBIN(ioadw+NCIVNM))+1        ! 1 -> 2, 56 -> 57
        if ( int(ZOBIN(ioadw+NCIFLG)) /= NABSI ) then        ! adaptation NCMRBVC
          iflgp = 0; iflgz = 0
          iflgp = KBITLU(int(ZOBIN(ioadw+NCIFLG)),12,1)  ! Pascals
          iflgz = KBITLU(int(ZOBIN(ioadw+NCIFLG)),13,1)  ! Metres
          if (iflgp == 1) then
            ZDATAWAG(iwagon-1:iwagon,4) = 1
          else if (iflgz == 1) then
            ZDATAWAG(iwagon-1:iwagon,4) = 2
          endif
        endif

! - 4.2 - Saisie des composantes u et v des PROFILER
!----------------------------------------------------
      else if ( iovnm == NVNUMB(2) ) then
        iwagon = iwagon + 1    ! dedoublement du wagon
        ROBODY(iwagon-1,MDBVNM) = NVNUMB(1)    ! wagon 1
        ROBODY(iwagon-1,MDBVAR) = ZOBIN(ioadw+NCIVAR)
        ROBODY(iwagon,MDBVNM) = NVNUMB(2)      ! wagon 2
        ROBODY(iwagon,MDBVCO)  = ROBODY(iwagon-1,MDBVCO)
        ROBODY(iwagon,MDBRDFL) = ROBODY(iwagon-1,MDBRDFL)
        ROBODY(iwagon,MDBFLG)  = ROBODY(iwagon-1,MDBFLG)
        ROBODY(iwagon,MDBDSTA) = ROBODY(iwagon-1,MDBDSTA)
        ROBODY(iwagon,MDBDEV1) = ROBODY(iwagon-1,MDBDEV1)
        ROBODY(iwagon,MDBDBLE) = ROBODY(iwagon-1,MDBDBLE)
        ROBODY(iwagon,MDBESQN) = iwagon 
        ROBODY(iwagon,MDBPPP)  = ROBODY(iwagon-1,MDBPPP)
        ROBODY(iwagon,MDBPRL)  = ROBODY(iwagon-1,MDBPRL)
        ROBODY(iwagon,MDBVAR)  = ZOBIN(ioadw+NCIPRL)
        zu = ROBODY(iwagon-1,MDBVAR)
        zv = ROBODY(iwagon,MDBVAR)
	ROBODY(iwagon-1,MDB_AUX1_AT_BODY) = SQRT(zu*zu + zv*zv)
	if (zu==0 .and. zv == 0) then
	  zdir=0
        else
	  zdir = ATAN2(zu,zv)
        endif
	zdir = RAD2DEG(zdir)
	if (zv > 0) zdir=zdir+180
	if (zdir < 0) zdir=zdir+360
	ROBODY(iwagon,MDB_AUX1_AT_BODY) = zdir
        ROBODY(iwagon,MDBTELID) = ROBODY(iwagon-1,MDBTELID)  ! LEVEL_t:level@body   MDBTELID=MDBPILID
        ZDATAWAG(iwagon,4) = ZDATAWAG(iwagon-1,4)

! - 4.3 - Saisie d'une humidite (passage de pourcents a l'intervalle 0,1)
!----------------------------------------------------
      else if ((iovnm == NVNUMB(5)).or.(iovnm == NVNUMB(7)).or. & 
       &  (iovnm == NVNUMB(58)) ) then
         ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR) * 0.01_JPRB

! - 4.4 - Saisie d'une humidite specifique
!----------------------------------------------------
      else if ( iovnm == NVNUMB(63) ) then
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)
	ZDATAWAG(iwagon,3) = ZOBIN(ioadw+NCIPRL)

! - 4.5 - Saisie de temperature de brillance
!----------------------------------------------------
      else if ( iovnm == NVNUMB(50) ) then
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)
        ROBODY(iwagon,MDBVCO) = 3_JPRB
        ZDATAWAG(iwagon,4) = 3

! - 4.6 - Saisie de temperature virtuelle (conversion en epaisseur)
!----------------------------------------------------
      else if ( iovnm == NVNUMB(67) ) then
        ROBODY(iwagon,MDBVNM) = NVNUMB(4)
        ROBODY(iwagon,MDBPRL) = ZOBIN(ioadw+NCIPRL)
        ROBODY(iwagon,MDBVAR) = RCOEF * ZOBIN(ioadw+NCIVAR) * &
         &    log10(ROBODY(iwagon,MDBPRL)/ROBODY(iwagon,MDBPPP)) * RG

! - 4.7 - Saisie des precipitations (passage de mm en kg/m2/s)
!  (duree stockee dans NCMPRL)
!----------------------------------------------------
      else if ( iovnm == NVNUMB(34) ) then
        ROBODY(iwagon,MDBPRL) = ZOBIN(ioadw+NCIPRL)
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR) / ROBODY(iwagon,MDBPRL)

! - 4.8 - Saisie de la neige (passage de  m en kg.m-2 avec d = 100 kg.m-3)
!----------------------------------------------------
      else if ( iovnm == NVNUMB(46) ) then
        if ( ZOBIN(ioadw+NCIPRL) /= RABSI )  &
         &  ROBODY(iwagon,MDBPRL) = ZOBIN(ioadw+NCIPRL)
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR) * 100._JPRB

! - 4.8 - Saisie des vents scatt
!----------------------------------------------------
      else if ( (iovnm == NVNUMB(62)).or.(iovnm == NVNUMB(61)) ) then  
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)
	ZDATAWAG(iwagon,3) = ZOBIN(ioadw+NCIPPP) ! MDBSCIRF - invresid[1]@scatt_body 
	ZDATAWAG(iwagon,5) = ZOBIN(ioadw+NCIPRL) ! MDBSCDIS - dirskill@scatt_body 

! - 4.9 - Saisie VAR + PRL        
!----------------------------------------------------
      else if ( iovnm == NVNUMB(4) ) then  ! epaisseur de couche (pour les SATEM)
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)
        ROBODY(iwagon,MDBPRL) = ZOBIN(ioadw+NCIPRL)
      else if ( iovnm == NVNUMB(6) ) then  ! contenus en eau precipitable
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)
        ROBODY(iwagon,MDBPRL) = ZOBIN(ioadw+NCIPRL)

! - 4.10 - Saisie VAR 
!----------------------------------------------------
      else if ( iovnm == NVNUMB(3) ) then    ! geopotentiel
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)
      else if ((iovnm == NVNUMB(8)).or.(iovnm == NVNUMB(9)).or. &  ! temperature
       &  (iovnm == NVNUMB(10)).or.(iovnm == NVNUMB(11)).or.    &
       &  (iovnm == NVNUMB(12)) ) then
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)
      else if ( iovnm == NVNUMB(45) ) then  ! nebulosites
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)
      else if ( iovnm == NVNUMB(68) ) then  ! ozone
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)

! - 4.11 - Autre parametre
!----------------------------------------------------
      else
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)
        ROBODY(iwagon,MDBPRL) = ZOBIN(ioadw+NCIPRL)
        write (NULOUT,401) int(ZOBIN(IADRO(jobs)+NCIOTP)),jobs,iovnm
      endif
    enddo boucle_wagon_body

  enddo boucle_obs_body

  do jw = 1,INBWAG ! table update
    ROBODY(jw,MDBOMN) = RABSO
    ROBODY(jw,MDBOMF) = RABSO
    ROBODY(jw,MDBFGC1) = RABSO
    ROBODY(jw,MDBFGC2) = RABSO
    ROBODY(jw,MDBRBVC) = ZDATAWAG(jw,4)    ! pk9int:mf_vertco_type@update
  enddo

  ZDATAWAG(1:INBWAG,1) = ROBODY(1:INBWAG,MDBVNM)
! pour paob, satob, temp, pilot - initialisation MDBOER
  ZDATAWAG(1:INBWAG,2) = ROBODY(1:INBWAG,MDBPPP)

  call putatdb('@BODY',-1,info,2)  

! table  RTOVS_BODY
!--------------------
  do jtyp=3,4  ! 3=ngthr1  4=ngthr2
  if ( KTNBDATA(kpool,NSATEM,jtyp) /= 0) then  
    if (jtyp == 3) ingth=NGTHR1
    if (jtyp == 4) ingth=NGTHR2
    inlv=0
    do j=1,ITNBOPO(kpool)
      jobs=int(sum(ITNBOPO(0:kpool-1)))+j
      icodmes = KBITLU(int(ZDATALOC(jobs,2)),1,10)
      if (icodmes == ingth) inlv = inlv + int(ZDATALOC(jobs,1))
    enddo
    info(1) = inlv
    info(2) = kpool
    info(3) = ingth*100 + NSATEM
    call getatdb('@SATBODY',-1,info,3)  ! allocate SATBODY
    write(NULOUT,*) 'SATBODY-',ingth,' : SATBODY(',ubound(SATBODY,1)-1,',',ubound(SATBODY,2),  &
      & ') info : ', info(1:3)
    SATBODY(:,:) = RABSO
    call putatdb('@SATBODY',-1,info,3)
  endif
  enddo

! tables SCATT_BODY
!------------------------
  inlv=0
  do j=1,ITNBOPO(kpool)
    jobs = int(sum(ITNBOPO(0:kpool-1)))+j
    iotp = int(ZDATALOC(jobs,3))
    if (iotp == NSCATT) inlv = inlv + int(ZDATALOC(jobs,1))
  enddo
  info(1) = inlv
  info(2) = kpool
  info(3) = NSCATT
  call getatdb('@SATBODY',-1,info,3)  ! allocate SATBODY
  write(NULOUT,*) 'SATBODY-scatt : SATBODY(',ubound(SATBODY,1)-1,',',ubound(SATBODY,2),  &
    & ') info : ', info(1:3)
  iwagon=0
  ioff=0
  boucle_body_scatt : do j=1,ITNBOPO(kpool)
    jobs=int(sum(ITNBOPO(0:kpool-1)))+j
    iotp = int(ZDATALOC(jobs,3))
    if (iotp == NSCATT) then
      inlv=int(ZDATALOC(jobs,1))
      do jw=1,inlv
        iwagon=iwagon+1
        SATBODY(iwagon,MDBSCIRF) = ZDATAWAG(ioff+jw,3)  ! invresid[1]@scatt_body
        SATBODY(iwagon,MDBSCDIS) = ZDATAWAG(ioff+jw,5)  ! dirskill@scatt_body
      enddo
    endif
    ioff = ioff + int(ZDATALOC(jobs,1))
  enddo boucle_body_scatt
  call putatdb('@SATBODY',-1,info,3)

!---------- Formats d'impressions -----------------------------
 401 format(' Type d''obs. : ',I2,'   obs. numero ',I5, &
      &        '   code parametre : ',I3)

RETURN
END SUBROUTINE batodb_ecrbody

!======================================================================

SUBROUTINE batodb_ecrerrstat(kpool)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  arguments
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE, ONLY : JPNVS, INBOBS, INBWAG, ITNBOPO, REF_STAT, &
 &   ECTERO, PRPAOB, RABSO, NULOUT, JPMXVNM, ZDATALOC, ZDATAWAG, CLSID
USE YOMCOCTP, ONLY : NSYNOP, NAIREP, NSATOB,  NTEMP, NPILOT, NSATEM, &
 &   NATSHS, NSHRED, NABSCD, NSHSCD, NGTHR1, NGTHR2, NPAOB
USE YOMVNMB, ONLY : NVNUMB
USE YOMCST, ONLY : RD, RG
USE YOMDB
implicit none
#include "batodb_fonction.h"

  INTEGER_M, INTENT(IN)  :: kpool
  INTEGER_M :: jobs, iwagon, jwn, j, jj, iotp, ioch, icodmes, ipar
  INTEGER_M :: iovnm, inivo, istp, inumsat 
  INTEGER_M :: info(2), invvnm(JPMXVNM)
  REAL_B :: zpress
  REAL_B :: zouave(JPNVS-1),zlogp(JPNVS)

#include "openmp_obs.h"

! - 1 - initialisations
!-------------------------------------------------- 
  invvnm(:)=0                                    ! foe, oer standard
  invvnm(NVNUMB( 3)) = 1        
  invvnm(NVNUMB( 8)) = 2; invvnm(NVNUMB(10)) = 2
  invvnm(NVNUMB( 1)) = 3; invvnm(NVNUMB( 2)) = 3
  invvnm(NVNUMB(56)) = 3; invvnm(NVNUMB(57)) = 3
  invvnm(NVNUMB( 5)) = 4; invvnm(NVNUMB( 7)) = 4
  invvnm(NVNUMB(34)) = 4; invvnm(NVNUMB(46)) = 4
  invvnm(NVNUMB(58)) = 4
  invvnm(NVNUMB( 4)) = 5; invvnm(NVNUMB(12)) = 5
  invvnm(NVNUMB(61)) = 6; invvnm(NVNUMB(62)) = 6

  do jj=1,JPNVS
    zlogp(jj) = log( REF_STAT(jj,1) )
  enddo
  do jj=1,JPNVS-1
    zouave(jj) =  1. / ( zlogp(jj) - zlogp(jj+1) )
  enddo

! - 2 - initialisation table ERRSTAT
!-----------------------------------------
  info(1)=INBWAG    ! nb total de wagons  
  info(2) = kpool
  call getatdb('@ERRSTAT',-1,info,2)  ! allocate ROBODY
  write(NULOUT,*) 'ERRSTAT : ROBODY(',ubound(ROBODY,1)-1,',',ubound(ROBODY,2),  &
      & ') info : ', info(1:2)

! - 3 - init RER,PER defaut et FOE/OER vnumb(63)
!-------------------------------------------------
  ROBODY(1:INBWAG,MDBFOE) = RABSO 
  ROBODY(1:INBWAG,MDBOER) = RABSO 
  ROBODY(1:INBWAG,MDBFGE) = RABSO 

  boucle_wagon_1 : do jwn = 1,INBWAG
    ROBODY(jwn,MDBRER) = _ZERO_    ! pk9real:repres_error@errstat
    ROBODY(jwn,MDBPER) = _ZERO_    ! pk9real:pers_error@errstat

!  Saisie d'une humidite specifique
    iovnm = ZDATAWAG(jwn,1)
    if ( iovnm == NVNUMB(63) ) then
      ROBODY(jwn,MDBOER) = ZDATAWAG(jwn,3)   ! pk9real:obs_error@errstat
      ROBODY(jwn,MDBFOE) = ZDATAWAG(jwn,3)   ! pk9real:final_obs_error@errstat
    endif

  enddo boucle_wagon_1

! - 4 - sigmao
!-------------------------------------------------- 
  iwagon = 0

  boucle_obs_2 : do j=1,ITNBOPO(kpool)
    jobs=int(sum(ITNBOPO(0:kpool-1)))+j
    ioch = int(ZDATALOC(jobs,2))
    iotp = int(ZDATALOC(jobs,3))
    icodmes = KBITLU(ioch,1,10)  

    if ((icodmes == NGTHR1).or.(icodmes == NGTHR2)) then
      iwagon = iwagon + int(ZDATALOC(jobs,1))
      cycle boucle_obs_2
    endif
    istp=1
    if (iotp == NSATOB) then
      read(CLSID(jobs),'(i8)') inumsat
      select case (inumsat/100) ! code instrument
        case (0); istp = 1    ! meteosat
        case (2); istp = 2    ! goes 
        case (1); istp = 3    ! gms
        case (4); istp = 4    ! sat indien
        case default; istp = 5 ! autres
      end select
    else if (iotp == NSYNOP) then
      if ((icodmes == NSHSCD).or.(icodmes == NABSCD).or. &
       &  (icodmes == NSHRED).or.(icodmes == NATSHS)) istp=2
    endif 
 
    boucle_wagon_2 : do jwn=1,int(ZDATALOC(jobs,1))
      iwagon = iwagon + 1
      ipar = invvnm(int(ZDATAWAG(iwagon,1)))
 
! saisie des ecarts-type d'erreur de representativite et de persistance
!......................................................................

! saisie de l'ecart-type d'erreur d'obs. final
!......................................................................
      ROBODY(iwagon,MDBFOE) = ROBODY(iwagon,MDBOER) ! valeur par defaut
      if (ipar == 0) cycle boucle_wagon_2 
      if (ipar == 6) then                   ! scatt
        ROBODY(iwagon,MDBOER) = _TWO_
        ROBODY(iwagon,MDBFOE) = ROBODY(iwagon,MDBOER)
        cycle boucle_wagon_2
      endif
! PAOB
      if (iotp == NPAOB) then
	ROBODY(iwagon,MDBOER) = ECTERO(iotp,istp,ipar,1)
	do jj=4,2,-1
	  if ( ZDATAWAG(iwagon,2) < PRPAOB(jj-1) ) then
	    ROBODY(iwagon,MDBOER) = ECTERO(iotp,istp,ipar,jj)
	    exit 
	  endif
        enddo
! AIREP, SATOB, TEMP, PILOT
      elseif ((iotp == NAIREP).or.(iotp == NSATOB).or. &
       &      (iotp == NTEMP).or.(iotp == NPILOT)) then
        zpress = ZDATAWAG(iwagon,2)
        inivo = 0
        do jj=JPNVS-1,1,-1 ! recherche du niveau de pression idoine
          if (zpress > REF_STAT(jj+1,1) ) inivo = jj
        enddo
        if (inivo == 0) then
          ROBODY(iwagon,MDBOER) = ECTERO(iotp,istp,ipar,jpnvs)
        else
	  ROBODY(iwagon,MDBOER) = zouave(inivo) * (   &
         & (zlogp(inivo)-log(zpress))*ECTERO(iotp,istp,ipar,inivo+1) + &
         & (log(zpress)-zlogp(inivo+1))*ECTERO(iotp,istp,ipar,inivo) )
        endif
! autres cas
      else
        ROBODY(iwagon,MDBOER) = ECTERO(iotp,istp,ipar,1)
      endif

      ROBODY(iwagon,MDBFOE) = ROBODY(iwagon,MDBOER)

    enddo boucle_wagon_2
  enddo boucle_obs_2

  call putatdb('@ERRSTAT',-1,info,2) 

RETURN
END SUBROUTINE batodb_ecrerrstat

!=======================================================================

SUBROUTINE batodb_ecrupdate(kpool)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  arguments
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE
USE YOMDB
USE YOMCMA, ONLY : NRESUPD
implicit none

  INTEGER_M, INTENT(IN)  :: kpool
  INTEGER_M :: jup
  INTEGER_M :: info(2)

#include "openmp_obs.h"


! - 1 - initialisation table UPDATE 
!-----------------------------------------
  info(1)=INBWAG    ! nb total de wagons  
  info(2) = kpool
  do jup = 1, NRESUPD
    call getatdb('@UPDATE',jup,info,2)  ! allocate ROBODY
    write(NULOUT,*) 'UPDATE : ROBODY(',ubound(ROBODY,1)-1,',',ubound(ROBODY,2),  &
        & ') info : ', info(1:2)
    call putatdb('@UPDATE',jup,info,2) 
  enddo

RETURN
END SUBROUTINE batodb_ecrupdate

!=======================================================================

SUBROUTINE batodb_ecrdivers(kpool,KTNBDATA)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  arguments
!   KTNBDATA : nb de donnees
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE, ONLY : JPNOTP, INBOBS, INBSLOT, NDATE, NRESO, &
   &  ZDATALOC, NULOUT, RABSO, INBPOOL, ITNBOPO
USE YOMCMDDR, ONLY : NCD1OT,  NCD1OD,  NCD1TO, NCD1NSY, NCD1NAI, NCD1NSA, &
 &         NCD1NDB, NCD1NTE, NCD1NPI, NCD1NSM, NCD1NT, NCD1NPA, NCD1SC, &
 &         NCD1NRR, NCD1NSSM, NCD1NAT, NCD1NUP, NCD1TSL_NUMSLOTS, NCD1SOH, &
 &         NCD1NPU, NCD11DL ,NCD11DV ,NCD11DS , NCD11DLS, NCD11DVS, NCD11DSS, &
 &         NLENCD1, NLENCD2 , NCD1AL, NCD1RM, NCD1NL, NCD1LN, NCD2LN, NCD2LND, &
 &         NCD1TSL_INIT_DATE, NCD1TSL_INIT_TIME, NCD1TSL_END_DATE, NCD1TSL_END_TIME, &
 &         NCD1TSL_WORDS, NCD1TSL_TIMESLOT_NO, NCD1DR, NCD1MR
USE YOMCOCTP, ONLY : NSYNOP, NAIREP, NSATOB, NDRIBU, NTEMP, NPILOT, &
 &    NSATEM, NPAOB, NSCATT, NRARAD
USE YOMCMA, ONLY : NRESUPD, NO1DVLV, NO1DVVA, NO1DVSLV, NO1DVLVS, NO1DVVAS, NO1DSLVS
USE YOMDB
implicit none

  INTEGER_M, INTENT(IN)  :: kpool, KTNBDATA(INBPOOL,JPNOTP,6)
  INTEGER_M :: jobs, j, icd1soh, icmalen, ilenddr, ilenobs, idat, iheur, ioffset
  INTEGER_M :: info(2), itnbosl(INBSLOT)

#include "openmp_obs.h"

! - 1 - table INDEX
!-----------------------------------------
  itnbosl(:)=0
  info(1) = ITNBOPO(kpool)
  info(2) = kpool
  call getatdb('@INDEX',-1,info,2)  ! allocate MOBHDR
  write(NULOUT,*) 'INDEX : MOBHDR(',ubound(MOBHDR,1)-1,',',ubound(MOBHDR,2),  &
      & ') info : ', info(1:2)
  do j=1,ITNBOPO(kpool)
    jobs=int(sum(ITNBOPO(0:kpool-1)))+j
    MOBHDR(j,MDB_TARGET_AT_INDEX) = 0  ! kpool
    MOBHDR(j,MDB_PROCID_AT_INDEX) = kpool  !1
    MOBHDR(j,MDB_TSLOT_AT_INDEX) = int(ZDATALOC(jobs,5))
    itnbosl(int(ZDATALOC(jobs,5)))=itnbosl(int(ZDATALOC(jobs,5)))+1
    MOBHDR(j,MDB_KSET_AT_INDEX) = 0
    MOBHDR(j,MDB_ABNOB_AT_INDEX) = int(RABSO)
    MOBHDR(j,MDB_MAPOMM_AT_INDEX) = int(RABSO)
    MOBHDR(j,MLNK_INDEX2HDR(2)) = 1
  enddo
  call putatdb('@INDEX',-1,info,2) 

! - 2 - table TIMESLOT_INDEX
!-----------------------------------------
  info(1) = INBSLOT
  info(2) = kpool
  call getatdb('@TIMESLOT_INDEX',-1,info,2)  ! allocate MOBHDR
  write(NULOUT,*) 'TIMESLOT_INDEX : MOBHDR(',ubound(MOBHDR,1)-1,',',ubound(MOBHDR,2),  &
      & ') info : ', info(1:2)
  do j=1,INBSLOT
    MOBHDR(j,MDB_TIMESLOT_AT_TIMESLOT_INDEX) = j
    MOBHDR(j,MLNK_TIMESLOT_INDEX2INDEX(2)) = itnbosl(j)
  enddo
  call putatdb('@TIMESLOT_INDEX',-1,info,2)

! - 3 - table DDRS
!-----------------------------------------
  info(1) = NLENCD1 + NLENCD2
  info(2) = kpool
  call getatdb('@DDRS',-1,info,2)  ! allocate ROBDDR
  write(NULOUT,*) 'DDRS : ROBDDR(',ubound(ROBDDR,1)-1,',',ubound(ROBDDR,2),  &
      & ') info : ', info(1:2)
  ROBDDR(1:NLENCD1,MDB_DDRNO_AT_DDRS) = 1
  ROBDDR(NLENCD1+1:NLENCD1+NLENCD2,MDB_DDRNO_AT_DDRS) = 2
  do j=1,NLENCD1
    ROBDDR(j,MDB_WORDNO_AT_DDRS) = j
  enddo
  do j=1,NLENCD2
    ROBDDR(NLENCD1+j,MDB_WORDNO_AT_DDRS) = j
  enddo
  ROBDDR(NCD1OD,MDB_BULKDATA_AT_DDRS) = NDATE
  ROBDDR(NCD1OT,MDB_BULKDATA_AT_DDRS) = NRESO*10000
  ROBDDR(NCD1NPU,MDB_BULKDATA_AT_DDRS) = NRESUPD
  ROBDDR(NCD1NUP,MDB_BULKDATA_AT_DDRS) = -1
  ROBDDR(NCD1DR,MDB_BULKDATA_AT_DDRS) = ITNBOPO(kpool)
  ROBDDR(NCD1TO,MDB_BULKDATA_AT_DDRS) = ITNBOPO(kpool)
  ROBDDR(NCD1NSY ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(kpool,NSYNOP,1)
  ROBDDR(NCD1NAI ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(kpool,NAIREP,1)
  ROBDDR(NCD1NSA ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(kpool,NSATOB,1)
  ROBDDR(NCD1NDB ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(kpool,NDRIBU,1)
  ROBDDR(NCD1NTE ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(kpool,NTEMP ,1)
  ROBDDR(NCD1NPI ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(kpool,NPILOT,1)
  ROBDDR(NCD1NSM ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(kpool,NSATEM,2)
  ROBDDR(NCD1NT  ,MDB_BULKDATA_AT_DDRS) = &
    &                KTNBDATA(kpool,NSATEM,3) + KTNBDATA(kpool,NSATEM,4)
  ROBDDR(NCD1NPA ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(kpool,NPAOB ,1)
  ROBDDR(NCD1SC  ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(kpool,NSCATT,1)
  ROBDDR(NCD1NRR ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(kpool,NRARAD,1)
  ROBDDR(NCD1NSSM,MDB_BULKDATA_AT_DDRS) = KTNBDATA(kpool,NSATEM,6)
  ROBDDR(NCD1NAT ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(kpool,NSATEM,5)
  ROBDDR(NCD11DL ,MDB_BULKDATA_AT_DDRS) = NO1DVLV
  ROBDDR(NCD11DV ,MDB_BULKDATA_AT_DDRS) = NO1DVVA
  ROBDDR(NCD11DS ,MDB_BULKDATA_AT_DDRS) = NO1DVSLV
  ROBDDR(NCD11DLS,MDB_BULKDATA_AT_DDRS) = NO1DVLVS
  ROBDDR(NCD11DVS,MDB_BULKDATA_AT_DDRS) = NO1DVVAS
  ROBDDR(NCD11DSS,MDB_BULKDATA_AT_DDRS) = NO1DSLVS
  call batodb_initsoh(icd1soh)
  ROBDDR(NCD1SOH ,MDB_BULKDATA_AT_DDRS) = icd1soh
  call cmalen(kpool,icmalen,ilenobs,ilenddr)
  ROBDDR(NCD1AL  ,MDB_BULKDATA_AT_DDRS) = icmalen
  ROBDDR(NCD1LN  ,MDB_BULKDATA_AT_DDRS) = ilenddr
  ROBDDR(NLENCD1+NCD2LN,MDB_BULKDATA_AT_DDRS) = ilenddr
  ROBDDR(NCD1NL  ,MDB_BULKDATA_AT_DDRS) = ilenddr
  ROBDDR(NLENCD1+NCD2LND,MDB_BULKDATA_AT_DDRS) = 0
  ROBDDR(NCD1MR  ,MDB_BULKDATA_AT_DDRS) = ilenobs
  ROBDDR(NCD1RM  ,MDB_BULKDATA_AT_DDRS) = ilenobs
  ROBDDR(NCD1TSL_NUMSLOTS ,MDB_BULKDATA_AT_DDRS) = INBSLOT  
  ROBDDR(NCD1TSL_WORDS ,MDB_BULKDATA_AT_DDRS) = 20
  open(55,fILE='ficdate')
  read(55,'(i8,i6)') idat, iheur
  ROBDDR(NCD1TSL_INIT_DATE ,MDB_BULKDATA_AT_DDRS) = idat
  ROBDDR(NCD1TSL_INIT_TIME ,MDB_BULKDATA_AT_DDRS) = iheur
  ioffset=ROBDDR(NCD1TSL_WORDS ,MDB_BULKDATA_AT_DDRS)
  do j=1, INBSLOT
    read(55,'(i8,i6)') idat, iheur
    ROBDDR(NCD1TSL_TIMESLOT_NO+ioffset*(j-1) ,MDB_BULKDATA_AT_DDRS) = j
    ROBDDR(NCD1TSL_END_DATE+ioffset*(j-1) ,MDB_BULKDATA_AT_DDRS) = idat
    ROBDDR(NCD1TSL_END_TIME+ioffset*(j-1) ,MDB_BULKDATA_AT_DDRS) = iheur
  enddo
  close(55)
  call putatdb('@DDRS',-1,info,2) 

! - 4 - table DESC
!-----------------------------------------
  info(1) = 1
  info(2) = kpool
  call getatdb('@DESC',-1,info,2)  ! allocate ROBHDR
  write(NULOUT,*) 'DESC : ROBDDR(',ubound(ROBDDR,1)-1,',',ubound(ROBDDR,2),  &
      & ') info : ', info(1:2)
  ROBHDR(1,MDB_ANDATE_AT_DESC) = NDATE
  ROBHDR(1,MDB_ANTIME_AT_DESC) = NRESO*10000
  ROBHDR(1,MLNK_DESC2DDRS(2)) = NLENCD1 + NLENCD2
  ROBHDR(1,MLNK_DESC2INDEX(2)) = ITNBOPO(kpool)
  ROBHDR(1,MLNK_DESC2TIMESLOT_INDEX(2)) = INBSLOT
  call putatdb('@DESC',-1,info,2) 

! - 4 - table POOLMASK
!-----------------------------------------
  call gather4poolmask(L_swapout)

RETURN
END SUBROUTINE batodb_ecrdivers

!=======================================================================
