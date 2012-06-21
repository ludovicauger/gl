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

SUBROUTINE batodb_ecrloco(KTNBDATA)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  arguments
!   KTNBDATA : nb de donnees
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE, ONLY : INBOBS, IOBIN, IADRO, CLSID, ZOBIN, ISORT,  &
 &     NABSO, RABSO, RABSI, RADIANS, NCISTD, NCIOTP, NCIDAT, NCIETM,  &
 &     NCILAT, NCILON, NCIOCH, NCIALT, NCIRFL, NULOUT, ZDATALOC
USE YOMCOCTP, ONLY : NGTHR1, NGTHR2, NGTHRB, NSATOB, NSATEM, NSYNOP, &
 &     NPILOT, NTEMP, NDRIBU
USE YOMVNMB, ONLY : NVNUMB
USE YOMCMA, ONLY : NO1DVLV
USE YOMDB
USE PARDIMO, ONLY : JPNOTP
implicit none
#include "batodb_fonction.h"

  INTEGER_M, INTENT(IN)  :: KTNBDATA(JPNOTP,6)
  INTEGER_M :: jobs, josat, ioad, icodmes , jtyp, ingth, iotp, isat
  INTEGER_M :: irfl, jcq, id, istd, iamend, itypcol, inbosat, iobsat
  INTEGER_M :: icq(5), info(3)

#include "openmp_obs.h"

  info(:) = 0
  inbosat = 0

! - I -  initialisation table HDR
!=========================================================
  info(1) = INBOBS
  info(2) = 1
  call getatdb('@HDR',-1,info,2)  ! allocate ROBHDR
  write(NULOUT,*) 'HDR : ROBHDR(',ubound(ROBHDR,1)-1,',',ubound(ROBHDR,2),  &
    & ') info : ', info(1:2)
  do jobs=1,INBOBS
    ioad = IADRO(jobs)  ! adresse initiale apres rangement
    iotp    = IOBIN(ioad+NCIOTP)
    icodmes = MOD( IOBIN(ioad+NCIOCH) , 1000 )

! - 1 -  initialisation valeurs constantes de la loco
!---------------------------------------------------------
    ROBHDR(jobs,:) = 0
    ROBHDR(jobs,MDBONM) = ISORT(jobs)        ! int:seqno@hdr !xxx
    ROBHDR(jobs,MDBOTP) = IOBIN(ioad+NCIOTP) ! pk2int:obstype@hdr
    ROBHDR(jobs,MDBDAT) = IOBIN(ioad+NCIDAT) ! YYYYMMDD:date@hdr
    ROBHDR(jobs,MDBETM) = IOBIN(ioad+NCIETM) ! HHMMSS:time@hdr
    ROBHDR(jobs,MLNK_HDR2BODY(2)) = ZDATALOC(jobs,1)    
    ROBHDR(jobs,MLNK_HDR2ERRSTAT(2)) = ZDATALOC(jobs,1) 
    ROBHDR(jobs,MLNK_HDR2UPDATE(2)) = ZDATALOC(jobs,1)  
    ROBHDR(jobs,MDBRST)  = _ZERO_             ! STATUS_t:status@hdr
    ROBHDR(jobs,MDBREV1) = _ZERO_             ! REPORT_EVENT1_t:event1@hdr
    ROBHDR(jobs,MDBRBLE) = _ZERO_             ! REPORT_BLACKLIST_t:blacklist@hdr
    ROBHDR(jobs,MDBBOX)  = NABSO              ! pk9int:sortbox@hdr

    ROBHDR(jobs,MDBSID)=transfer(CLSID(jobs),ROBHDR(jobs,MDBSID)) ! string:statid@hdr

    ROBHDR(jobs,MDBLAT) = ZOBIN(ioad+NCILAT) * RADIANS   ! real8:lat@hdr
    ROBHDR(jobs,MDBLON) = ZOBIN(ioad+NCILON) * RADIANS   ! real8:lon@hdr
    if( ZOBIN(ioad+NCIALT) /= RABSI) then
      ROBHDR(jobs,MDBALT) = ZOBIN(ioad+NCIALT)         ! pk9real:stalt@hdr
    else
      ROBHDR(jobs,MDBALT) = RABSO
    endif
    ROBHDR(jobs,MDBMOR) = RABSO
    ROBHDR(jobs,MDBTLA) = RABSO
    ROBHDR(jobs,MDBTLO) = RABSO
    ROBHDR(jobs,MDBINS) = NABSO
    ROBHDR(jobs,MDBREV2)= NABSO
    if ( icodmes == NGTHRB ) ROBHDR(jobs,MDBSSIA) = ZDATALOC(jobs,11) ! pk9int:sensor@hdr
    if ((iotp == NSATOB).or.(iotp == NSATEM)) then
       read(CLSID(jobs),'(i8)')  isat
       ROBHDR(jobs,MDB_IDENT_AT_HDR)=isat
    endif
    if (iotp == NSYNOP) then 
      ROBHDR(jobs,MDBHOANS)=RABSO
      ROBHDR(jobs,MDBHOBAS)=RABSO
    endif
    if (iotp == NDRIBU) then 
      ROBHDR(jobs,MDBHOAND)=RABSO
      ROBHDR(jobs,MDBHOBAD)=RABSO
    endif
    if (iotp == NTEMP) then 
      ROBHDR(jobs,MDBHOANT)=RABSO
      ROBHDR(jobs,MDBHOBAT)=RABSO
    endif
    if (iotp == NPILOT) then 
      ROBHDR(jobs,MDBHOANP)=RABSO
      ROBHDR(jobs,MDBHOBAP)=RABSO
    endif

! - I.2 - saisie des valeurs complexes de la loco
!--------------------------------------------------------

! - I.2.1 - caracteristique de l'obs NCMOCH
!.........................................................
    ROBHDR(jobs,MDBOCH) =  ZDATALOC(jobs,2)    ! OBSCHAR_t:obschar@hdr

! - I.2.2 - codes qualite NCMRFL
!.........................................................
    irfl   = 0
    icq(1) = mod( IOBIN(ioad+NCIRFL) , 10 )
    icq(2) = mod( IOBIN(ioad+NCIRFL)/10 , 10 )
    icq(3) = mod( IOBIN(ioad+NCIRFL)/100 , 10 )
    icq(4) = mod( IOBIN(ioad+NCIRFL)/1000 , 10 )
    icq(5) = mod( IOBIN(ioad+NCIRFL)/10000 , 10 )
    do jcq=1,5
      id    = (jcq-1)*6
      irfl  = KBITEC(irfl,0,id+1)
      irfl  = KBITEC(irfl,0,id+2)
      irfl  = KBITEC(irfl,0,id+3)
      irfl  = KBITEC(irfl,icq(jcq),id+4)
      irfl  = KBITEC(irfl,0,id+6)
    enddo
    ROBHDR(jobs,MDBRFL) = irfl     ! REPORT_RDBFLAG_t:rdbflag@hdr


! - I.2.3 - code propre au site de production NCMSTD
!.........................................................
    istd    = 0
    iamend  = mod( IOBIN(ioad+NCISTD) , 1000 )
    itypcol = mod( IOBIN(ioad+NCISTD)/1000 , 100 )
    istd    = KBITEC(istd,iamend,1)
    istd    = KBITEC(istd,itypcol,5)
    ROBHDR(jobs,MDBSTD) = istd     ! pk9int:sitedep@hdr

! - I.2.4 - init odb MLNK_HDR2SAT(2)    + scatt , ssmi
!---------------------------------------------------------
    if ( (icodmes == NGTHR1).or.(icodmes == NGTHR2).or. & ! tovs/atovs ngthr1,ngthr2
     &   (icodmes == NGTHRB).or.                        & ! atovs bruts ngthrb
     &   (iotp == NSATOB) )  then                         ! satob
       inbosat = inbosat + 1
       ROBHDR(jobs,MLNK_HDR2SAT(2)) = 1  
    endif

  enddo
  call putatdb('@HDR',-1,info,2) 


! - II -  initialisation table SAT
!=========================================================
  info(1) = inbosat
  info(2) = 1
  call getatdb('@SAT',-1,info,2)  ! allocate SATHDR
  write(NULOUT,*) 'SAT : SATHDR(',ubound(SATHDR,1)-1,',',ubound(SATHDR,2),  &
    & ') info : ', info(1:2)
  SATHDR(:,:)=0
  iobsat=0
  do jobs=1,INBOBS
    ioad = IADRO(jobs)  ! adresse initiale apres rangement
    iotp    = IOBIN(ioad+NCIOTP)
    icodmes = MOD( IOBIN(ioad+NCIOCH) , 1000 )
    if ( (icodmes == NGTHR1).or.(icodmes == NGTHR2) ) then  ! tovs/atovs ngthr1,ngthr2
      iobsat = iobsat + 1
      read(CLSID(jobs),'(i8)') isat
      SATHDR(iobsat,MLNK_SAT2RTOVS(2)) = 1
      SATHDR(iobsat,MDB_SATID_AT_SAT) = isat
    elseif (icodmes == NGTHRB)   then                       ! atovs bruts ngthrb
      iobsat = iobsat + 1
      read(CLSID(jobs),'(i8)') isat
      SATHDR(iobsat,MLNK_SAT2ATOVS(2)) = 1
      SATHDR(iobsat,MDB_SATID_AT_SAT) = isat
    elseif (iotp == NSATOB)  then                           ! satob
      iobsat = iobsat + 1
      read(CLSID(jobs),'(i8)') isat
      SATHDR(iobsat,MDB_SATID_AT_SAT) = isat
      SATHDR(iobsat,MLNK_SAT2SATOB(2)) = 1
    endif
  enddo
  call putatdb('@SAT',-1,info,2)


! - III -  initialisation table SATHDR
!=========================================================

! - III.3 - saisie de la partie optionnelle de la loco
!---------------------------------------------------------         

! - III.3.1 - SATOB
!.........................................................
  info(1) = KTNBDATA(NSATOB,1)
  info(2) = 1
  info(3) = NSATOB
  call getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
  write(NULOUT,*) 'SATHDR-satob : SATHDR(',ubound(SATHDR,1)-1,',',ubound(SATHDR,2),  &
    & ') info : ', info(1:3)
  josat=0
  SATHDR(:,:) = 0
  boucle_obs_satob : do jobs=1,INBOBS
    ioad = IADRO(jobs)
    icodmes = mod( IOBIN(ioad+NCIOCH) , 1000 )
    iotp    = IOBIN(ioad+NCIOTP)
    if ( iotp /= NSATOB ) cycle boucle_obs_satob
    josat = josat + 1
    SATHDR(josat,MDBSBCMM) = NABSO
    SATHDR(josat,MDBSBIUP) = NABSO
    SATHDR(josat,MDBSBDPT) = NABSO
    SATHDR(josat,MDBSBQI1) = RABSO
    SATHDR(josat,MDBSBQI2) = RABSO
    SATHDR(josat,MDBSBQI3) = RABSO
  enddo boucle_obs_satob
  call putatdb('@SATHDR',-1,info,3) 

! - III.3.2 - tovs/atovs - donnees preprocessees  NGTHR1
!         tovs - donnees preprocessees  NGTHR2
!.........................................................
  do jtyp=3,4  ! 3=ngthr1  4=ngthr2
  if ( KTNBDATA(NSATEM,jtyp) /= 0) then
    if (jtyp == 3) ingth=NGTHR1
    if (jtyp == 4) ingth=NGTHR2
    info(1) = KTNBDATA(NSATEM,jtyp)
    info(2) = 1
    info(3) = ingth*100 + NSATEM
    call getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
    write(NULOUT,*) 'SATHDR-',ingth,' : SATHDR(',ubound(SATHDR,1)-1,',',ubound(SATHDR,2),  &
      & ') info : ', info(1:3)
    josat=0
    SATHDR(:,:) = 0
    boucle_obs_ngthr : do jobs=1,INBOBS
      ioad = IADRO(jobs)
      icodmes = mod( IOBIN(ioad+NCIOCH) , 1000 )
      iotp    = IOBIN(ioad+NCIOTP)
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
    info(1) = KTNBDATA(NSATEM,jtyp)
    info(2) = 1
    info(3) = ingth*100 + NSATEM
    call getatdb('@SATSLEV',-1,info,3)  ! allocate SATSLEV
    write(NULOUT,*) 'SATSLEV-',ingth,' : SATSLEV(',ubound(SATSLEV,1)-1,',',ubound(SATSLEV,2),  &
      & ') info : ', info(1:3)
    SATSLEV(:,:) = RABSO
    call putatdb('@SATSLEV',-1,info,3)
    info(1) = KTNBDATA(NSATEM,jtyp)*NO1DVLV
    info(2) = 1
    info(3) = ingth*100 + NSATEM
    call getatdb('@SATMLEV',-1,info,3)  ! allocate SATMLEV
    write(NULOUT,*) 'SATMLEV-',ingth,' : SATMLEV(',ubound(SATMLEV,1)-1,',',ubound(SATMLEV,2),  &
      & ') info : ', info(1:3)
    SATMLEV(:,:) = RABSO
    call putatdb('@SATMLEV',-1,info,3)
    info(1) = KTNBDATA(NSATEM,jtyp)
    info(2) = 1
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
  if ( KTNBDATA(NSATEM,5) /= 0) then
    info(1) = KTNBDATA(NSATEM,5)
    info(2) = 1
    info(3) = NGTHRB*100 + NSATEM
    call getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
    write(NULOUT,*) 'SATHDR-ngthrb : SATHDR(',ubound(SATHDR,1)-1,',',ubound(SATHDR,2),  &
      & ') info : ', info(1:3)
    josat=0
    boucle_obs_ngthrb : do jobs=1,INBOBS
      ioad = IADRO(jobs)
      icodmes = mod( IOBIN(ioad+NCIOCH) , 1000 )
      if ( icodmes /= NGTHRB ) cycle boucle_obs_ngthrb
      josat = josat + 1
      SATHDR(josat,MLNK_ATOVS2ATOVS_PRED(2)) = 1
      SATHDR(josat,MDBSTHA) = ZDATALOC(jobs,14)   ! pk9real:station_height@atovs
      SATHDR(josat,MDBSAZA) = ZDATALOC(jobs,15)   ! pk9real:zenith@atovs
      SATHDR(josat,MDBFOVA) = ZDATALOC(jobs,13)   ! pk9int:fov@atovs
      SATHDR(josat,MDBSABA) = ZDATALOC(jobs,16)   ! pk9real:bearing_azimuth@atovs
      SATHDR(josat,MDBSOZA) = ZDATALOC(jobs,17)   ! pk9real:solar_zenith@atovs
      SATHDR(josat,MDBSOBA) = ZDATALOC(jobs,18)   ! pk9real:solar_azimuth@atovs
      SATHDR(josat,MDBSCLA) = ZDATALOC(jobs,12)   ! pk9int:scanline@atovs
    enddo boucle_obs_ngthrb
    call putatdb('@SATHDR',-1,info,3) 
    info(1) = KTNBDATA(NSATEM,5)
    info(2) = 1
    info(3) = NGTHRB*100 + NSATEM
    call getatdb('@SATPRED',-1,info,3)  ! allocate SATPRED
    write(NULOUT,*) 'SATPRED-',NGTHRB,' : SATPRED(',ubound(SATPRED,1)-1,',',ubound(SATPRED,2),  &
      & ') info : ', info(1:3)
    SATPRED(:,:) = RABSO
    call putatdb('@SATPRED',-1,info,3)
  endif

RETURN
END SUBROUTINE batodb_ecrloco

!======================================================================

SUBROUTINE batodb_ecrbody(KNLVT,KTNBDATA) 

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  arguments
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE
USE YOMCOCTP, ONLY : NSYNOP, NTEMP, NPILOT, NSATEM, NWPPCD, NEWPPCD, &
  &   NGTHR1, NGTHR2
USE YOMVNMB, ONLY : NVNUMB
USE YOMCST, ONLY : RD, RG
USE PARDIMO, ONLY : JPNOTP
USE YOMDB
implicit none
#include "batodb_fonction.h"

  INTEGER_M, INTENT(IN)  :: KNLVT
  INTEGER_M, INTENT(IN) :: KTNBDATA(JPNOTP,6)
  INTEGER_M :: jobs, iwagon, jw, icodmes, irdfl, ivcv, ivpa
  INTEGER_M :: ibnsv, ibnst, ibnvx, ibtro, ibsur, ibpar, iidnv
  INTEGER_M :: iflg, idsta, iotp, itypins, inlv, ioadw, iflgz
  INTEGER_M :: iflgp, iniv, iovnm, j, ingth, jtyp
  INTEGER_M :: ilndiap(JPMXVNM), ilndiapw, ilnloc, ilnlocw
  INTEGER_M :: info(2)
  REAL_B :: RAD2DEG, zalt, zpres, zzdt, zzdz, zu, zv, zdir
  RAD2DEG(zdir) = 57.295779513082323_JPRB * zdir

#include "openmp_obs.h"

!  initialisation table BODY
!===================================
  info(1)=sum(ZDATALOC(:,1))    ! nb total de wagons
  info(2) = 1
  call getatdb('@BODY',-1,info,2)  ! allocate ROBODY
  write(NULOUT,*) 'BODY : ROBODY(',ubound(ROBODY,1)-1,',',ubound(ROBODY,2),  &
      & ') info : ', info(1:2)

  ROBODY(1:KNLVT,:) = 0
  ROBODY(1:KNLVT,MDBPRL) = RABSO
  ROBODY(1:KNLVT,MDB_AUX1_AT_BODY) = RABSO
  ZDATAWAG(1:KNLVT,5) = RABSO
  iwagon = 0

  boucle_obs_body : do jobs=1,INBOBS
    iotp  = IOBIN(IADRO(jobs)+NCIOTP)
    icodmes = MOD( IOBIN(IADRO(jobs)+NCIOCH) , 1000 )
    itypins = MOD( IOBIN(IADRO(jobs)+NCIOCH)/1000 , 100 )
    inlv  = IOBIN(IADRO(jobs)+NCINLV)

    call batodb_saisielndiap(jobs,iotp,icodmes,itypins,ilndiap)
    call batodb_saisielnloc(iotp,icodmes,CLSID(jobs),ilnloc)

!  - I.1 -  Saisie des parametres "simples" des wagons et
!           de la partie dependante du type de l'obs.
!========================================================

    boucle_wagon_body : do jw=1,inlv   ! boucle sans decompte des vents
      iwagon = iwagon + 1
      ioadw = IADRO(jobs) + NCILET + (jw-1)*NCILBO
      iovnm = IOBIN(ioadw+NCIVNM)
! partie fixe du wagon
      ROBODY(iwagon,MDBVNM) = iovnm                  ! pk5int:varno@body
      ROBODY(iwagon,MDBVCO) = _ONE_                 ! pk5int:vertco_type@body 
      ROBODY(iwagon,MDBDEV1) = _ZERO_               ! DATUM_EVENT1_t:event1@body
      ROBODY(iwagon,MDBDBLE) = _ZERO_               ! DATUM_BLACKLIST_t:blacklist@body
      ROBODY(iwagon,MDBESQN) = iwagon               ! pk5int:entryno@body
      if ( ZOBIN(ioadw+NCIPPP) == RABSI ) then
        ROBODY(iwagon,MDBPPP) = RABSO               ! pk9real:press@body
        ROBODY(iwagon,MDBPRL) = RABSO          
	ZDATAWAG(iwagon,5) = NABSO
      else
        ROBODY(iwagon,MDBPRL) = abs( ZOBIN(ioadw+NCIPPP) )  ! pk9real:press_rl@body
        ROBODY(iwagon,MDBPPP) = ROBODY(iwagon,MDBPRL)       ! pk9real:press@body
	ZDATAWAG(iwagon,5) = _ONE_     ! canari standard
      endif
! partie dependante de l'obs
      ROBODY(iwagon,MDBDEV2) = _ZERO_           
      if (iotp == NSYNOP) ROBODY(iwagon,MDBSYPC) = RABSO  ! pk9int:ppcode@body
      if ( (iotp == NTEMP).or.(iotp == NPILOT) ) then
        ibnsv = KBITLU(IOBIN(ioadw+NCIFLG), 5,1) ! niveau significatif de vent
        ibnst = KBITLU(IOBIN(ioadw+NCIFLG), 6,1) ! niveau significatif de temperature
        ibnvx = KBITLU(IOBIN(ioadw+NCIFLG), 7,1) ! niveau de vent maximal
        ibtro = KBITLU(IOBIN(ioadw+NCIFLG), 8,1) ! niveau tropopause
        ibsur = KBITLU(IOBIN(ioadw+NCIFLG),10,1) ! niveau de surface
        ibpar = KBITLU(IOBIN(ioadw+NCIFLG),14,2) ! 0=A, 1=B, 2=C, 3=D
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
      irdfl = 0
      ivcv  = 0
      ivpa  = 0
      if ( IOBIN(ioadw+NCIFLG) /= NABSI ) then
        if (KBITLU(IOBIN(ioadw+NCIFLG),1,2) == 2) ivcv=3 ! cq coor. verticale
        if (KBITLU(IOBIN(ioadw+NCIFLG),3,2) == 2) ivpa=3 ! cq parametre mesure
      endif
      irdfl = KBITEC(irdfl,ivcv,4)      ! cq coor. verticale  bits 4 et 5
      irdfl = KBITEC(irdfl,ivpa,19)     ! cq para. mesure  bits 4 et 5 -> 19 et 20
      ROBODY(iwagon,MDBRDFL) = irdfl    ! DATUM_RDBFLAG_t:rdbflag@body

! - I.2.3 - conversion altitude en pression si necessaire
!---------------------------------------------------------
      ioadw = IADRO(jobs) + NCILET + (jw-1)*NCILBO
      if ( IOBIN(ioadw+NCIFLG) /= NABSI ) then 
        iflgz = KBITLU(IOBIN(ioadw+NCIFLG),13,1)
        if ( iflgz == 1 ) then
	  ZDATAWAG(iwagon,5) = _TWO_
          if ( icodmes == NWPPCD )  ROBODY(iwagon,MDBPRL) = &
           & ROBODY(iwagon,MDBPRL) + ZOBIN(IADRO(jobs)+NCIALT)
          zalt = ROBODY(iwagon,MDBPRL)
          if ( (iotp == NPILOT).and. &
           &   (icodmes /= NWPPCD).and.(icodmes /= NEWPPCD)) then
             zalt = zalt / RG
	     ROBODY(iwagon,MDBPRL) = zalt
	  endif
	  iniv=1
          do j=1,9
            if (zalt > RATMSZ(j)) iniv=j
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
      if(ilnloc /= 0) call batodb_saisielnlocw(ilnloc,iovnm,jobs,iwagon,ilnlocw)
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
      if ( (iovnm == NVNUMB(1)).or.(iovnm == NVNUMB(56)).or. &
       &   (iovnm == NVNUMB(62)) ) then
        iwagon = iwagon + 1    ! dedoublement du wagon
        ROBODY(iwagon,MDBVCO:MDBTORB)  = ROBODY(iwagon-1,MDBVCO:MDBTORB)
        ROBODY(iwagon,MDBESQN) = iwagon
        ROBODY(iwagon-1,MDBVAR) = - ZOBIN(ioadw+NCIPRL) *  &   ! real8:obsvalue@body
         &        sin(ZOBIN(ioadw+NCIVAR)*RADIANS)
        ROBODY(iwagon,MDBVAR) = -ZOBIN(ioadw+NCIPRL) * &
         &        cos(ZOBIN(ioadw+NCIVAR)*RADIANS)
        ROBODY(iwagon-1,MDB_AUX1_AT_BODY) = ZOBIN(ioadw+NCIPRL)  ! ff
        ROBODY(iwagon,MDB_AUX1_AT_BODY)   = ZOBIN(ioadw+NCIVAR)  ! dd
        if ( iovnm == NVNUMB(62) ) then                             ! scatt
          ROBODY(iwagon,MDBVNM) = NVNUMB(61)                        ! 62 -> 61
        else                                                        ! u , z
          ROBODY(iwagon,MDBVNM) = IOBIN(ioadw+NCIVNM)+1             ! 1 -> 2, 56 -> 57
        endif
        if ( IOBIN(ioadw+NCIFLG) /= NABSI ) then        ! adaptation NCMRBVC
          iflgp = 0; iflgz = 0
          iflgp = KBITLU(IOBIN(ioadw+NCIFLG),12,1)  ! Pascals
          iflgz = KBITLU(IOBIN(ioadw+NCIFLG),13,1)  ! Metres
          if (iflgp == 1) then
            ZDATAWAG(iwagon:iwagon+1,5) = 1
          else if (iflgz == 1) then
            ZDATAWAG(iwagon:iwagon+1,5) = 2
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
         ZDATAWAG(iwagon,5) = ZDATAWAG(iwagon-1,5)

! - 4.3 - Saisie d'un geopotentiel
!----------------------------------------------------
      else if ( iovnm == NVNUMB(3) ) then
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)

! - 4.4 - Saisie d'une humidite (passage de pourcents a l'intervalle 0,1)
!----------------------------------------------------
      else if ((iovnm == NVNUMB(5)).or.(iovnm == NVNUMB(7)).or. &
       &  (iovnm == NVNUMB(58)) ) then
         ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR) * 0.01_JPRB

! - 4.5 - Saisie d'une humidite specifique
!----------------------------------------------------
      else if ( iovnm == NVNUMB(63) ) then
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)
	ZDATAWAG(iwagon,4) = ZOBIN(ioadw+NCIPRL)

! - 4.6 - Saisie de temperature
!----------------------------------------------------
      else if ((iovnm == NVNUMB(8)).or.(iovnm == NVNUMB(9)).or. &
       &  (iovnm == NVNUMB(10)).or.(iovnm == NVNUMB(11)).or.    &
       &  (iovnm == NVNUMB(12)) ) then
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)

! - 4.7 - Saisie de temperature de brillance
!----------------------------------------------------
      else if ( iovnm == NVNUMB(50) ) then
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)
        ROBODY(iwagon,MDBVCO) = 3_JPRB
        ZDATAWAG(iwagon,5) = 3

! - 4.8 - Saisie d'epaisseur de couche (pour les SATEM)
!----------------------------------------------------
      else if ( iovnm == NVNUMB(4) ) then
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)
        ROBODY(iwagon,MDBPRL) = ZOBIN(ioadw+NCIPRL)

! - 4.9 - Saisie de temperature virtuelle (conversion en epaisseur)
!----------------------------------------------------
      else if ( iovnm == NVNUMB(67) ) then
        ROBODY(iwagon,MDBVNM) = NVNUMB(4)
        ROBODY(iwagon,MDBPRL) = ZOBIN(ioadw+NCIPRL)
        ROBODY(iwagon,MDBVAR) = RCOEF * ZOBIN(ioadw+NCIVAR) * &
         &    log10(ROBODY(iwagon,MDBPRL)/ROBODY(iwagon,MDBPPP)) * RG

! - 4.10 - Saisie des precipitations (passage de mm en kg/m2/s)
!  (duree stockee dans NCMPRL)
!----------------------------------------------------
      else if ( iovnm == NVNUMB(34) ) then
        ROBODY(iwagon,MDBPRL) = ZOBIN(ioadw+NCIPRL)
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR) / ROBODY(iwagon,MDBPRL)

! - 4.11 - Saisie de la neige (passage de  m en kg.m-2 avec d = 100 kg.m-3)
!----------------------------------------------------
      else if ( iovnm == NVNUMB(46) ) then
        if ( ZOBIN(ioadw+NCIPRL) /= RABSI )  &
         &  ROBODY(iwagon,MDBPRL) = ZOBIN(ioadw+NCIPRL)
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR) * 100._JPRB

! - 4.12 - Saisie des contenus en eau precipitable
!----------------------------------------------------
      else if ( iovnm == NVNUMB(6) ) then
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)
        ROBODY(iwagon,MDBPRL) = ZOBIN(ioadw+NCIPRL)

! - 4.13 - Saisie des nebulosites
!----------------------------------------------------
      else if ( iovnm == NVNUMB(45) ) then
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)

! - 4.14 - Saisie de l'ozone
!----------------------------------------------------
      else if ( iovnm == NVNUMB(68) ) then
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)

! - 4.15 - Autre parametre
!----------------------------------------------------
      else
        ROBODY(iwagon,MDBVAR) = ZOBIN(ioadw+NCIVAR)
        ROBODY(iwagon,MDBPRL) = ZOBIN(ioadw+NCIPRL)
        write (NULOUT,401) IOBIN(IADRO(jobs)+NCIOTP),jobs,iovnm
      endif

    enddo boucle_wagon_body

  enddo boucle_obs_body

  ZDATAWAG(1:KNLVT,1) = ROBODY(1:KNLVT,MDBVNM)
  ZDATAWAG(1:KNLVT,2) = ROBODY(1:KNLVT,MDBPRL)
  ZDATAWAG(1:KNLVT,3) = ROBODY(1:KNLVT,MDBPPP)

  call putatdb('@BODY',-1,info,2)  

  do jtyp=3,4  ! 3=ngthr1  4=ngthr2
  if ( KTNBDATA(NSATEM,jtyp) /= 0) then
    if (jtyp == 3) ingth=NGTHR1
    if (jtyp == 4) ingth=NGTHR2
    inlv=0
    do jobs=1,INBOBS
      icodmes = KBITLU(int(ZDATALOC(jobs,2)),1,10)
      if (icodmes == ingth) inlv = inlv + int(ZDATALOC(jobs,1))
    enddo
    info(1) = inlv
    info(2) = 1
    info(3) = ingth*100 + NSATEM
    call getatdb('@SATBODY',-1,info,3)  ! allocate SATBODY
    write(NULOUT,*) 'SATBODY-',ingth,' : SATBODY(',ubound(SATBODY,1)-1,',',ubound(SATBODY,2),  &
      & ') info : ', info(1:3)
    SATBODY(:,:) = RABSO
    call putatdb('@SATBODY',-1,info,3)
  endif
  enddo

!---------- Formats d'impressions -----------------------------
 401 format(' Type d''obs. : ',I2,'   obs. numero ',I5, &
      &        '   code parametre : ',I3)

RETURN
END SUBROUTINE batodb_ecrbody

!======================================================================

SUBROUTINE batodb_ecrerrstat(KNLVT) 

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  arguments
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE, ONLY : JPNVS, INBOBS, REF_STAT, &
 &   PRSATEM7, ETEOST, ECTERO, RABSO, NULOUT, JPMXVNM, &
 &   ZDATALOC, ZDATAWAG
USE YOMCOCTP, ONLY : NSYNOP, NAIREP, NSATOB,  NTEMP, NPILOT, NSATEM, &
 &   NATSHS, NSHRED, NABSCD, NSHSCD, NGTHR1, NGTHR2
USE YOMVNMB, ONLY : NVNUMB
USE YOMCST, ONLY : RD, RG
USE YOMDB
implicit none
#include "batodb_fonction.h"

  INTEGER_M, INTENT(IN)  :: KNLVT
  INTEGER_M :: jobs, iwagon, jwn, j, iotp, ioch, icodmes, ipar
  INTEGER_M :: iovnm, inivo, istp 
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

  do j=1,JPNVS
    zlogp(j) = log( REF_STAT(j,1) )
  enddo
  do j=1,JPNVS-1
    zouave(j) =  1. / ( zlogp(j) - zlogp(j+1) )
  enddo

! - 2 - initialisation table ERRSTAT
!-----------------------------------------
  info(1)=sum(ZDATALOC(:,1))    ! nb total de wagons
  info(2) = 1
  call getatdb('@ERRSTAT',-1,info,2)  ! allocate ROBODY
  write(NULOUT,*) 'ERRSTAT : ROBODY(',ubound(ROBODY,1)-1,',',ubound(ROBODY,2),  &
      & ') info : ', info(1:2)

! - 3 - init RER,PER defaut et FOE/OER vnumb(63)
!-------------------------------------------------
  ROBODY(1:KNLVT,MDBFOE) = RABSO 
  ROBODY(1:KNLVT,MDBOER) = RABSO 
  ROBODY(1:KNLVT,MDBFGE) = RABSO 
  iwagon = 0

  boucle_obs_1 : do jobs=1,INBOBS
    boucle_wagon_1 : do jwn = 1,int(ZDATALOC(jobs,1))
      iwagon = iwagon + 1
      ROBODY(iwagon,MDBRER) = _ZERO_    ! pk9real:repres_error@errstat
      ROBODY(iwagon,MDBPER) = _ZERO_    ! pk9real:pers_error@errstat

!  Saisie d'une humidite specifique
      iovnm = ZDATAWAG(iwagon,1)
      if ( iovnm == NVNUMB(63) ) then
        ROBODY(iwagon,MDBOER) = ZDATAWAG(iwagon,4)   ! pk9real:obs_error@errstat
        ROBODY(iwagon,MDBFOE) = ZDATAWAG(iwagon,4)   ! pk9real:final_obs_error@errstat
      endif

    enddo boucle_wagon_1
  enddo boucle_obs_1

! - 4 - sigmao
!-------------------------------------------------- 
  iwagon = 0

  boucle_obs_2 : do jobs=1,INBOBS
    ioch = int(ZDATALOC(jobs,2))
    iotp = int(ZDATALOC(jobs,3))
    icodmes = KBITLU(ioch,1,10)  

    if ((icodmes == NGTHR1).or.(icodmes == NGTHR2)) then
      iwagon = iwagon + int(ZDATALOC(jobs,1))
      cycle boucle_obs_2
    endif
    istp=1
    if (iotp == NSATOB) then
      select case (KBITLU(ioch,11,7)) ! code instrument
        case (62); istp = 1    ! meteosat
        case (60); istp = 2    ! goes 
        case (68); istp = 3    ! gms
        case (63); istp = 4    ! sat indien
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
! SATEM
      if (iotp == NSATEM) then
        if (int(ZDATAWAG(iwagon,1)) /= NVNUMB(4)) cycle boucle_wagon_2
        ROBODY(iwagon,MDBOER) = 9999.99_JPRB
        do j=1,7
	  if ( abs(ZDATAWAG(iwagon,3)-PRSATEM7(j+1)) < 1.E-5_JPRB ) then
            ROBODY(iwagon,MDBOER) = ETEOST(8 - j)          
	    cycle
          endif
        enddo
! AIREP, SATOB, TEMP, PILOT
      elseif ((iotp == NAIREP).or.(iotp == NSATOB).or. &
       &      (iotp == NTEMP).or.(iotp == NPILOT)) then
        zpress = ZDATAWAG(iwagon,3)
        inivo = 0
        do j=JPNVS-1,1,-1 ! recherche du niveau de pression idoine
          if (zpress > REF_STAT(j+1,1) ) inivo = j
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

SUBROUTINE batodb_ecrupdate(KNLVT) 

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  arguments
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE, ONLY : INBOBS, NULOUT, ZDATALOC, ZDATAWAG
USE YOMDB
implicit none

  INTEGER_M, INTENT(IN)  :: KNLVT
  INTEGER_M :: jwagon
  INTEGER_M :: info(2)

#include "openmp_obs.h"


! - 1 - initialisation table UPDATE 
!-----------------------------------------
  info(1)=sum(ZDATALOC(:,1))    ! nb total de wagons
  info(2) = 1
  call getatdb('@UPDATE',-1,info,2)  ! allocate ROBODY
  write(NULOUT,*) 'UPDATE : ROBODY(',ubound(ROBODY,1)-1,',',ubound(ROBODY,2),  &
      & ') info : ', info(1:2)

! - 2 - update
!-------------------------------------------------

  boucle_wagon : do jwagon = 1,KNLVT
    ROBODY(jwagon,MDBRBVC) = ZDATAWAG(jwagon,5)    ! pk9int:mf_vertco_type@update
  enddo boucle_wagon

  call putatdb('@UPDATE',-1,info,2) 

RETURN
END SUBROUTINE batodb_ecrupdate

!=======================================================================

SUBROUTINE batodb_ecrdivers(KTNBDATA)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  arguments
!   KTNBDATA : nb de donnees
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE, ONLY : JPNOTP, INBOBS, INBSLOT, NDATE, NRESO, &
   &  ZDATALOC, NULOUT, RABSO
USE YOMCMDDR, ONLY : NCD1OT,  NCD1OD,  NCD1TO, NCD1NSY, NCD1NAI, NCD1NSA, &
 &         NCD1NDB, NCD1NTE, NCD1NPI, NCD1NSM, NCD1NT, NCD1NPA, NCD1SC, &
 &         NCD1NRR, NCD1NSSM, NCD1NAT, NCD1NUP, NCD1TSL_NUMSLOTS, NCD1SOH, &
 &         NCD1NPU, NCD11DL ,NCD11DV ,NCD11DS , NCD11DLS, NCD11DVS, NCD11DSS, &
 &         NLENCD1, NLENCD2 , NCD1AL, NCD1RM, NCD1NL, NCD1LN, NCD2LN, NCD2LND, &
 &         NCD1TSL_INIT_DATE, NCD1TSL_INIT_TIME, NCD1TSL_END_DATE, NCD1TSL_END_TIME, &
 &         NCD1TSL_WORDS, NCD1TSL_TIMESLOT_NO
USE YOMCOCTP, ONLY : NSYNOP, NAIREP, NSATOB, NDRIBU, NTEMP, NPILOT, &
 &    NSATEM, NPAOB, NSCATT, NRARAD
USE YOMCMA, ONLY : NRESUPD, NO1DVLV, NO1DVVA, NO1DVSLV, NO1DVLVS, NO1DVVAS, NO1DSLVS
USE YOMDB
implicit none

  INTEGER_M, INTENT(IN)  :: KTNBDATA(JPNOTP,6)
  INTEGER_M :: jobs, j, icd1soh, icmalen, ilenddr, ilenobs, idat, iheur, ioffset
  INTEGER_M :: info(2)

#include "openmp_obs.h"

! - 1 - table INDEX
!-----------------------------------------
  info(1) = INBOBS
  info(2) = 1
  call getatdb('@INDEX',-1,info,2)  ! allocate MOBODY
  write(NULOUT,*) 'INDEX : MOBHDR(',ubound(MOBHDR,1)-1,',',ubound(MOBHDR,2),  &
      & ') info : ', info(1:2)
  do jobs=1,INBOBS
    MOBHDR(jobs,MDB_PROCID_AT_INDEX) = 1
    MOBHDR(jobs,MDB_TARGET_AT_INDEX) = 1
    MOBHDR(jobs,MDB_KSET_AT_INDEX) = 0
    MOBHDR(jobs,MDB_TSLOT_AT_INDEX) = int(ZDATALOC(jobs,5))
    MOBHDR(jobs,MDB_ABNOB_AT_INDEX) = int(RABSO)
    MOBHDR(jobs,MLNK_INDEX2HDR(2)) = 1
  enddo
  call putatdb('@INDEX',-1,info,2) 

! - 2 - table DDRS
!-----------------------------------------
  info(1) = NLENCD1 + NLENCD2
  info(2) = 1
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
  ROBDDR(NCD1TO,MDB_BULKDATA_AT_DDRS) = INBOBS
  ROBDDR(NCD1NSY ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(NSYNOP,1)
  ROBDDR(NCD1NAI ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(NAIREP,1)
  ROBDDR(NCD1NSA ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(NSATOB,1)
  ROBDDR(NCD1NDB ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(NDRIBU,1)
  ROBDDR(NCD1NTE ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(NTEMP ,1)
  ROBDDR(NCD1NPI ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(NPILOT,1)
  ROBDDR(NCD1NSM ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(NSATEM,2)
  ROBDDR(NCD1NT  ,MDB_BULKDATA_AT_DDRS) = &
    &                KTNBDATA(NSATEM,3) + KTNBDATA(NSATEM,4)
  ROBDDR(NCD1NPA ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(NPAOB ,1)
  ROBDDR(NCD1SC  ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(NSCATT,1)
  ROBDDR(NCD1NRR ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(NRARAD,1)
  ROBDDR(NCD1NSSM,MDB_BULKDATA_AT_DDRS) = KTNBDATA(NSATEM,6)
  ROBDDR(NCD1NAT ,MDB_BULKDATA_AT_DDRS) = KTNBDATA(NSATEM,5)
  ROBDDR(NCD11DL ,MDB_BULKDATA_AT_DDRS) = NO1DVLV
  ROBDDR(NCD11DV ,MDB_BULKDATA_AT_DDRS) = NO1DVVA
  ROBDDR(NCD11DS ,MDB_BULKDATA_AT_DDRS) = NO1DVSLV
  ROBDDR(NCD11DLS,MDB_BULKDATA_AT_DDRS) = NO1DVLVS
  ROBDDR(NCD11DVS,MDB_BULKDATA_AT_DDRS) = NO1DVVAS
  ROBDDR(NCD11DSS,MDB_BULKDATA_AT_DDRS) = NO1DSLVS
  call batodb_initsoh(icd1soh)
  ROBDDR(NCD1SOH ,MDB_BULKDATA_AT_DDRS) = icd1soh
  call cmalen(icmalen,ilenobs,ilenddr)
  ROBDDR(NCD1AL  ,MDB_BULKDATA_AT_DDRS) = icmalen
  ROBDDR(NCD1LN  ,MDB_BULKDATA_AT_DDRS) = ilenddr
  ROBDDR(NLENCD1+NCD2LN,MDB_BULKDATA_AT_DDRS) = ilenddr
  ROBDDR(NCD1NL  ,MDB_BULKDATA_AT_DDRS) = ilenddr
  ROBDDR(NLENCD1+NCD2LND,MDB_BULKDATA_AT_DDRS) = 0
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

! - 1 - table DESC
!-----------------------------------------
  info(1) = 1
  info(2) = 1
  call getatdb('@DESC',-1,info,2)  ! allocate ROBHDR
  write(NULOUT,*) 'DESC : ROBHDR( 1 , 7 ) info : ', info(1:2)
  ROBHDR(1,MDB_ANDATE_AT_DESC) = NDATE
  ROBHDR(1,MDB_ANTIME_AT_DESC) = NRESO*10000
  ROBHDR(1,MLNK_DESC2DDRS(2)) = NLENCD1 + NLENCD2
  ROBHDR(1,MLNK_DESC2INDEX(2)) = INBOBS
  call putatdb('@DESC',-1,info,2) 

RETURN
END SUBROUTINE batodb_ecrdivers

!=======================================================================
