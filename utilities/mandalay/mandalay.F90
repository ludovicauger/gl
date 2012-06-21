!-----------------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS1    11/2001
!-----------------------------------------------------------------------
!  les arguments
!     VERSION   version du contexte   
!         1 : manda_gene_hdr.sql, manda_gene_body.sql 
!         mandalay.sql  (utilisateur)  -> 0
!         manda_laelalo.sql  -> 1
!         manda_update.sql 
!     ODB_CMA   CCMA, ECMA, ECMASCR     def=ECMA
!     DEGRE    transformation en degre si =1
!-----------------------------------------------------------------------
! contexte MANDALAY
!
!    version  =  0     manda_gene_hdr.sql, manda_gene_body.sql
!
!    version  =  1     mandalay.sql  definie par l'utilisateur
!                1-1   run sur nb de proc
!       
!    version  =  2-x     manda_laelalo.sql
!       x = 1,2,3   obstype/obschar/ident
!
!    version = 3-x   update    ECMA*
!       x=1  zone=1 
!       x=2  status.active=0  elimination
!       x=3  status.active=1  forcage
!-------------------------------------------------------------

PROGRAM mandalay

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : DR_HOOK, LHOOK

implicit none
! definitions odb
  character(len=20) :: dbname 
  character :: l_version*4, l_degre*1
  INTEGER(KIND=JPIM) :: iversion,idegre,ibig
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('MANDALAY',0,ZHOOK_HANDLE)

!x#include "openmp_obs.h"

! lecture des informations exterieures 
!-----------------------------------------
  call getenv('VERSION',l_version)  ! numero version contexte mandalay
  call getenv('DEGRE',l_degre)  ! conversion des lat/lon si 1
  call getenv('ODB_CMA',dbname)  

  read(l_version,'(i1)') iversion
  read(l_degre,'(i1)') idegre

  if (dbname == '') then
    dbname='ECMA'
  endif
  call setcomcm(6)
  call sucmoctp(6)

! impressions
!-------------------
  if ((iversion /= 1).and.(iversion /= 3)) open(10,FILE='fic_odb.lst')

  select case (iversion)
  case (0)  ! informations generales
    call mandalay_gene(dbname)
  case (1)  ! lecture
    read(l_version,'(2x,i1)') ibig
    if (ibig /= 1) then
      call mandalay_lecture(dbname,idegre)
    else 
      call mandalay_biglect(dbname,idegre)
    endif
  case (2)  ! laelalo
    call mandalay_laelalo(dbname,l_version)
  case (3)  ! update
    call mandalay_update(dbname,l_version)
  end select

  if ((iversion /= 1).and.(iversion /= 3)) close(10)

  IF (LHOOK) CALL DR_HOOK('MANDALAY',0,ZHOOK_HANDLE)

stop
END PROGRAM mandalay

!===========================================================================

SUBROUTINE mandalay_lecture(dbname,kdegre)

USE PARKIND1, ONLY : JPRB
USE YOMHOOK, ONLY : DR_HOOK, LHOOK

USE ODB_MODULE

implicit none

! definitions odb
  character :: dbname*20
  integer(4) :: kdegre, ihandle, nbpool, irc, nbval, nbvar
  integer(4) :: imyproc, inproc, ligne, ivar, idirect
  real(8) :: raddeg
  real(8), allocatable :: ROBODY(:,:)
  character(len=64) :: clvecteur(2)
  integer :: indexvecteur(2), MDBLAT, MDBLON
  character(len=12) :: chaine(50)
  character*1 :: l_direct
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('MANDALAY_LECTURE',0,ZHOOK_HANDLE)


  raddeg = 180./(2.*asin(1.))
  call getenv('DIRECT',l_direct)  ! ecriture directe 
  read(l_direct,'(i1)') idirect
  if (idirect > 0) open(20,FILE='fic_odb_direct.lst')

  irc=ODB_init(myproc=imyproc,nproc=inproc)
  ihandle=ODB_open(trim(dbname),'READONLY',nbpool)

  irc=ODB_addview(ihandle,'mandalay')

  clvecteur(1)='lat@hdr'
  clvecteur(2)='lon@hdr'
  irc=ODB_varindex(ihandle,'mandalay',clvecteur,indexvecteur)
  MDBLAT=indexvecteur(1)
  MDBLON=indexvecteur(2)

  irc=ODB_select(ihandle,'mandalay',nbval,nbvar)
  allocate(ROBODY(nbval,0:nbvar))
  irc=ODB_get(ihandle,'mandalay',ROBODY,nbval)

  lecligne : do ligne=1,nbval
    lecvar : do ivar=1,nbvar
      if ((kdegre == 1).and.((ivar == MDBLAT).or.(ivar == MDBLON)))  &
        & ROBODY(ligne,ivar)=ROBODY(ligne,ivar)*raddeg
      write(chaine(ivar),'(F12.3)') ROBODY(ligne,ivar)
    enddo lecvar     
    if (idirect > 0) write(20,*) chaine(1:nbvar)
  enddo lecligne   
  if( idirect < 2) call manda_print(ihandle,'mandalay',ROBODY,nbval,nbvar,0)

  irc=ODB_cancel(ihandle,'mandalay')
!x  irc=ODB_swapout(ihandle,'*') ! elimination des datas du pool jp de la memoire
  deallocate(ROBODY)

  irc=ODB_close(ihandle,save=.false.)
  irc=ODB_end()
  if(idirect > 0 ) close(20)
  IF (LHOOK) CALL DR_HOOK('MANDALAY_LECTURE',0,ZHOOK_HANDLE)

RETURN
END SUBROUTINE mandalay_lecture

!==============================================================

SUBROUTINE mandalay_biglect(dbname,kdegre)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS1    11/2001
!-------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : DR_HOOK, LHOOK

USE odb
use odbutil, only : ODB_varindex

implicit none
  character(len=20), INTENT(IN) :: dbname
  INTEGER(KIND=JPIM) :: ihandle, nbpool, irc, nbval, nbvar, ip, ipn, ipool
  integer(4) :: imyproc, inproc, ligne, ivar, kdegre, idirect
  INTEGER(KIND=JPRB) :: raddeg
  character(len=12) :: chaine(50), nomfile
  real(8), allocatable :: ROBODY(:,:)
  character(len=64) :: clvecteur(2)
  integer(4) :: indexvecteur(2), MDBLAT, MDBLON
  character*1 :: l_direct
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('MANDALAY_BIGLECT',0,ZHOOK_HANDLE)

  raddeg = 180./(2.*asin(1.))
  call getenv('DIRECT',l_direct)  ! ecriture directe
  read(l_direct,'(i1)') idirect
  if (idirect > 0) open(20,FILE='fic_odb_direct.lst')

  irc=ODB_init(myproc=imyproc,nproc=inproc)
  ihandle=ODB_open(trim(dbname),'READONLY',nbpool)
  irc=ODB_addview(ihandle,'mandalay')

  clvecteur(1)='lat@hdr'
  clvecteur(2)='lon@hdr'
  irc=ODB_varindex(ihandle,'mandalay',clvecteur,indexvecteur)
  MDBLAT=indexvecteur(1)
  MDBLON=indexvecteur(2)

  do ipool=1,nbpool
    irc=ODB_select(ihandle,'mandalay',nbval,nbvar,poolno=ipool)
    allocate(ROBODY(nbval,0:nbvar))
    irc=ODB_get(ihandle,'mandalay',ROBODY,nbval,poolno=ipool)
    lecligne : do ligne=1,nbval
      lecvar : do ivar=1,nbvar
        if ((kdegre == 1).and.((ivar == MDBLAT).or.(ivar == MDBLON)))  &
	  & ROBODY(ligne,ivar)=ROBODY(ligne,ivar)*raddeg
        write(chaine(ivar),'(F12.3)') ROBODY(ligne,ivar)
      enddo lecvar
      if (idirect > 0) write(20,*) chaine(1:nbvar)
    enddo lecligne
    ip=ipool
    if (ipool==nbpool) ip=-1
    if( idirect < 2) call manda_print(ihandle,'mandalay',ROBODY,nbval,nbvar,ip)
    irc=ODB_swapout(ihandle,'mandalay',ipool)
    irc=ODB_cancel(ihandle,'mandalay',ipool)
    deallocate(ROBODY)
  enddo
  irc=ODB_close(ihandle,save=.false.)
  irc=ODB_end()
  if(idirect > 0 ) close(20)
  IF (LHOOK) CALL DR_HOOK('MANDALAY_BIGLECT',0,ZHOOK_HANDLE)

RETURN
END SUBROUTINE mandalay_biglect

!===========================================================================

SUBROUTINE mandalay_laelalo(dbname,l_version)

USE PARKIND1, ONLY : JPRB
USE YOMHOOK, ONLY : DR_HOOK, LHOOK

USE ODB_MODULE

implicit none

! definitions odb
  character :: dbname*20, l_version*4, clstid*8
  character(len=12) :: chaine(50)
  integer(4) :: ihandle, nbpool, irc, nbval, nbvar
  integer(4) :: imyproc, inproc, ivlue, ligne, ivar
  real(8) :: raddeg
  real(8), allocatable :: ROBODY(:,:)
  character(len=64) :: clvecteur(4)
  integer(4) :: indexvecteur(4), MDBLAT, MDBLON, MDBOCH, MDBSID
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('MANDALAY_LAELALO',0,ZHOOK_HANDLE)

  raddeg = 180./(2.*asin(1.))

  write(10,'(a4)') '#GEO'
  write(10,'(11a)') '#FORMAT LLV'
  write(10,'(a5)') '#DATA'
  read(l_version,'(2x,i1)') ivlue

  irc=ODB_init(myproc=imyproc,nproc=inproc)
  ihandle=ODB_open(trim(dbname),'READONLY',nbpool)

  irc=ODB_addview(ihandle,'manda_laelalo')

  clvecteur(1)='lat@hdr'
  clvecteur(2)='lon@hdr'
  clvecteur(3)='obschar@hdr'
  clvecteur(4)='statid@hdr'
  irc=ODB_varindex(ihandle,'manda_laelalo',clvecteur,indexvecteur)
  MDBLAT=indexvecteur(1)
  MDBLON=indexvecteur(2)
  MDBOCH=indexvecteur(3)
  MDBSID=indexvecteur(4)

  irc=ODB_select(ihandle,'manda_laelalo',nbval,nbvar)
  allocate(ROBODY(nbval,0:nbvar))
  irc=ODB_get(ihandle,'manda_laelalo',ROBODY,nbval)

  lecligne : do ligne=1,nbval
    lecval : do ivar=1,nbvar
      if (MDBSID == ivar) then
        clstid = adjustl(TRANSFER(ROBODY(ligne,ivar),clstid))
        chaine(ivar)='  '//clstid//'  '
      else if ((ivar == MDBLAT).or.(ivar == MDBLON)) then
        ROBODY(ligne,ivar)=ROBODY(ligne,ivar)*raddeg
        write(chaine(ivar),'(F12.2)') ROBODY(ligne,ivar)
      else if (ivar == MDBOCH)  then
        ROBODY(ligne,ivar)=IBITS(int(ROBODY(ligne,ivar)),0,10)
        write(chaine(ivar),'(i12)') int(ROBODY(ligne,ivar))
      else
        write(chaine(ivar),'(i12)') int(ROBODY(ligne,ivar))
      endif
    enddo lecval     
    write(10,*) chaine(1:2),chaine(2+ivlue)
  enddo lecligne   

  irc=ODB_cancel(ihandle,'manda_laelalo')
!x  irc=ODB_swapout(ihandle,'*') ! elimination des datas de la memoire

  deallocate(ROBODY)
  irc=ODB_close(ihandle,save=.false.)
  irc=ODB_end()
  IF (LHOOK) CALL DR_HOOK('MANDALAY_LAELALO',0,ZHOOK_HANDLE)

RETURN
END SUBROUTINE mandalay_laelalo

!==============================================================

SUBROUTINE mandalay_update(dbname,l_version)              

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS1    05/2002
!-------------------------------------------------------------

USE PARKIND1, ONLY : JPRB
USE YOMHOOK, ONLY : DR_HOOK, LHOOK

USE ODB_MODULE

implicit none
! definitions odb
  character :: dbname*20, l_version*4 
  integer(4) :: ihandle, nbpool, irc, nbval, nbvar
  integer(4) :: imyproc, inproc, ivlue, iaction, ipos
  real(8), allocatable :: ROBODY(:,:)
  character(len=64) :: clvecteur(1), cformat(3), caction(2)
  integer :: indexvecteur(1), MDB_update,j
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('MANDALAY_UPDATE',0,ZHOOK_HANDLE)

  cformat(1)='update zone'
  cformat(2)='update status.actif@hdr'
  cformat(3)='update status.blacklisted@hdr'
  caction(1)='desactivation'
  caction(2)='activation'

  read(l_version,'(2x,i1,i1)') ivlue,iaction

  irc=ODB_init(myproc=imyproc,nproc=inproc)
  ihandle=ODB_open(trim(dbname),'OLD',nbpool)

  irc=ODB_addview(ihandle,'manda_update')

  write(6,*)
  write(6,*) trim(cformat(ivlue)),' - ',caction(iaction+1)

  select case (ivlue)
  case(1)  ! zone
    clvecteur(1)='zone@hdr'
  case(2)  ! actif
    clvecteur(1)='status@hdr'
    ipos=0
  case(3)  ! blacklist
    clvecteur(1)='status@hdr'
    ipos=3
  end select
  irc=ODB_varindex(ihandle,'manda_update',clvecteur,indexvecteur)
  MDB_update=indexvecteur(1)
  if (MDB_update == 0) then
     write(6,200) trim(clvecteur(1))
     irc=ODB_close(ihandle)
     return
  endif

  irc=ODB_select(ihandle,'manda_update',nbval,nbvar)
  allocate(ROBODY(nbval,0:nbvar))
  irc=ODB_get(ihandle,'manda_update',ROBODY,nbval)
  write(6,300) nbval

  if ( ivlue == 1 ) then
    ROBODY(1:nbval,MDB_update)=iaction
  else
    if ( iaction == 0 ) then
      ROBODY(1:nbval,MDB_update)=IBCLR(int(ROBODY(1:nbval,MDB_update)),ipos)
    else
      ROBODY(1:nbval,MDB_update)=IBSET(int(ROBODY(1:nbval,MDB_update)),ipos)
    endif
  endif

  irc=ODB_put(ihandle,'manda_update',ROBODY,nbval)
  irc=ODB_store(ihandle)
  irc=ODB_cancel(ihandle,'manda_update')
  irc=ODB_swapout(ihandle,'*')

  deallocate(ROBODY)
  irc=ODB_close(ihandle,save=.true.)
  irc=ODB_end()
  IF (LHOOK) CALL DR_HOOK('MANDALAY_UPDATE',0,ZHOOK_HANDLE)

! formats
!-------------
200  format(/,'ERR update : ',a12,' non selectionne ',/)
300  format('  -> ',i7,' update')

RETURN
END SUBROUTINE mandalay_update

!==============================================================

SUBROUTINE mandalay_gene(dbname)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS1    11/2001
!-------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : DR_HOOK, LHOOK

USE YOMDB
USE YOMCMDDR, ONLY : NCD1OT,  NCD1OD, NCD1TSL_NUMSLOTS
USE YOMCOCTP, ONLY : NSATOB, NSATEM, NGTHR1, NGTHR2, NGTHRB

implicit none
  character(len=20), INTENT(IN) :: dbname
  character :: ch1*8,ch2*2, chtitre*100
  INTEGER(KIND=JPIM) :: iret, info(2), j, jobs, jw, k, iobstype, icodmes, inbsatob, inbtovs, inumvar
  INTEGER(KIND=JPIM) :: islot, nbslot, ipos
  INTEGER(KIND=JPIM) :: itnbobs(10),itnbtype(10,350),itstath(10,350,2),itstatb(10,200,2),itnbsatob(500)
  INTEGER(KIND=JPIM) :: itnbtovs(800), itnbvar(10,200), itnbslot(10), inbwag
  INTEGER(KIND=JPRB) :: zinfo
  character :: ch_obs(10)*7, ch_mess(350)*20, ch_sat(800)*20, ch_var(200)*20
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

  DATA ch_obs/'synop','airep','satob','dribu','temp', &
     &        'pilot','satem','paob','scatt','rarad' /

  IF (LHOOK) CALL DR_HOOK('MANDALAY_GENE',0,ZHOOK_HANDLE)

  itnbobs(:)=0; inbwag=0
  itnbtype(:,:)=0
  itstath(:,:,:)=0
  itstatb(:,:,:)=0
  inbsatob=0 ; itnbsatob(:)=0
  inbtovs=0 ; itnbtovs(:)=0
  itnbvar(:,:)=0
  itnbslot(:)=0
  ch_mess(:)=''; ch_sat(:)=''; ch_var(:)=''
  chtitre(:)=' '

! definition des codes messages
  ch_mess(11)='synop surface'; ch_mess(14)='synop auto'; ch_mess(21)='synop-ship'
  ch_mess(22)='synop-ship abrege'; ch_mess(23)='synop-shred'; ch_mess(24)='synor auto ship'
  ch_mess(15)='synor'; ch_mess(16)='radome'
  ch_mess(141)='airep'; ch_mess(41)='codar'; ch_mess(241)='colba'
  ch_mess(144)='amdar'; ch_mess(145)='acar'; ch_mess(142)='airep simule'
  ch_mess(88)='satob'; ch_mess(188)='sst'; ch_mess(89)='haute reso'; ch_mess(90)='amv'
  ch_mess(165)='dribu'; ch_mess(63)='bathy'; ch_mess(64)='tesac'; ch_mess(160)='ers1'
  ch_mess(35)='temp'; ch_mess(36)='temp-ship'; ch_mess(135)='temp-drop'; ch_mess(39)='rocob'
  ch_mess(40)='rocob-ship'; ch_mess(37)='temp-mobile'; ch_mess(137)='temp simule'
  ch_mess(32)='pilot'; ch_mess(33)='pilot-ship'; ch_mess(34)='profileur'
  ch_mess(134)='profileur europeen'; ch_mess(132)='pilot mobile'
  ch_mess(86)='satem 500'; ch_mess(186)='satem 250'; ch_mess(185)='lidar simule'
  ch_mess(184)='tovs simule'; ch_mess(200)='satem 250 smt'; ch_mess(201)='radiances smt'
  ch_mess(202)='prof+rad. smt'; ch_mess(210)='radiances brutes'; ch_mess(211)='(a)tovs pre-proc'
  ch_mess(212)='tovs pre-proc'; ch_mess(215)='ssmi'; ch_mess(206)='ozone'
  ch_mess(180)='paob'; ch_mess(181)='cyclone'
  ch_mess(8)='scatt 1'; ch_mess(122)='scatt 2'; ch_mess(300)='adeos 1'; ch_mess(301)='quicksat'
  ch_mess(1)='radiance brute'

! definition des satellites
  ch_sat(52)='meteosat-5' ; ch_sat(54)='meteosat-7'
  ch_sat(152)='gms japonais'
  ch_sat(206)='noaa-15' ; ch_sat(207)='noaa-16' ; ch_sat(208)='noaa-17'
  ch_sat(784)='airs '
  ch_sat(252)='goes-8 '; ch_sat(254)='goes-10' ; ch_sat(256)='goes-12'
  ch_sat(420)='sat indien'

! definition des parametres
  ch_var(3)='vent zonal' ; ch_var(4)='vent meridien'           ! nvnumb(1) et (2)
  ch_var(1)='geopotentiel'                                     ! (3)
  ch_var(57)='epaisseur satem'                                 ! (4)
  ch_var(29)='humidite rel.'                                   ! (5)
  ch_var(58)='hum. rel. 2m'                                    ! (7)
  ch_var(2)='temperature'                                      ! (8)
  ch_var(39)='tempe. 2m'                                       ! (10)
  ch_var(11)='tempe. surf.'                                    ! (12)
  ch_var(80)='precipitations'                                  ! (34)
  ch_var(91)='nebulosite'                                      ! (45)
  ch_var(92)='neige'                                           ! (46)
  ch_var(119)='temp. de brillance'                             ! (50)
  ch_var(41)='vent zonal 10m' ; ch_var(42)='vent mer. 10m'     ! (56) (57)
  ch_var(7)='hum specifique'                                   ! (63)
  ch_var(124)='u scatt'; ch_var(125)='v scatt'                 ! (61) (62)

! ouverture de la base
!--------------------------
  call opendb(trim(dbname),'READONLY',info,1)

! table DDRS
!--------------------------
  info(1)=-1  
  info(2)=1
  call getatdb('@DDRS',-1,info,2)  ! allocate ROBDDR
  write(ch1,'(i8)') int(ROBDDR(NCD1OD,MDB_BULKDATA_AT_DDRS))
  write(ch2,'(i2)') int(ROBDDR(NCD1OT,MDB_BULKDATA_AT_DDRS))/10000
  write(10,101) ch1(7:8),ch1(5:6),ch1(1:4),ch2,dbname
  write(6,*) ROBDDR(NCD1OT,MDB_BULKDATA_AT_DDRS),ch2
  nbslot=int(ROBDDR(NCD1TSL_NUMSLOTS,MDB_BULKDATA_AT_DDRS))
  info(1)=-1
  call putatdb('@DDRS',-1,info,2)

  do islot=1,nbslot ! boucle sur le nombre de timeslot
    ipos=22+(islot-1)*7
    write(chtitre(ipos:ipos+2),'(i2)') islot

! vue mandalay_gene
!--------------------------
    iret=0
    call getdb('MANDALAY',0,iret,info,0,zinfo,0,-1,islot,-1,-1,-1,-1)

! decomptes
!-------------------
    do jobs=1,iret
      iobstype=MOBHDR(jobs,MDBOTP)
      icodmes=IBITS(MOBHDR(jobs,MDBOCH),0,10) 
      itnbobs(iobstype)=itnbobs(iobstype)+1
      itnbtype(iobstype,icodmes)=itnbtype(iobstype,icodmes)+1
      itstath(iobstype,icodmes,1)=itstath(iobstype,icodmes,1)+IBITS(MOBHDR(jobs,MDBRST),0,1) ! active
      itstath(iobstype,icodmes,2)=itstath(iobstype,icodmes,2)+IBITS(MOBHDR(jobs,MDBRST),3,1) ! liste noire
      if (iobstype == NSATOB) then
        inbsatob=inbsatob+1
        itnbsatob(MOBHDR(jobs,MDB_IDENT_AT_HDR))=itnbsatob(MOBHDR(jobs,MDB_IDENT_AT_HDR))+1
      endif
      if ((iobstype == NSATEM).and. &
      &  ((icodmes == NGTHR1).or.(icodmes == NGTHR2).or.(icodmes == NGTHRB)) ) then
        inbtovs=inbtovs+1
        itnbtovs(MOBHDR(jobs,MDB_IDENT_AT_HDR))=itnbtovs(MOBHDR(jobs,MDB_IDENT_AT_HDR))+1
      endif
      itnbslot(islot)=itnbslot(islot)+1
      do jw=MLNKH2B(jobs),MLNKH2B(jobs+1)-1
        inumvar=MOBODY(jw,MDBVNM)
        itnbvar(iobstype,inumvar)=itnbvar(iobstype,inumvar)+1
        itstatb(iobstype,inumvar,1)=itstatb(iobstype,inumvar,1)+IBITS(MOBODY(jw,MDBDSTA),0,1) ! active
        itstatb(iobstype,inumvar,2)=itstatb(iobstype,inumvar,2)+IBITS(MOBODY(jw,MDBDSTA),3,1) ! liste noire
	inbwag=inbwag+1
      enddo
    enddo

    call putdb('MANDALAY',0,iret,info,0,zinfo,0)

  enddo ! fin boucle timeslot

! impressions
!---------------------
  write(10,102) ch_obs
  write(10,103) itnbobs
  write(10,203) sum(itnbobs)
  write(10,*) chtitre 
  write(10,204) itnbslot(1:nbslot)
  write(10,104)
  write(10,105)
  do j=1,10
    if(itnbobs(j) /= 0) write(10,*) 'observations : ',ch_obs(j),itnbobs(j)
    do k=1,350
      if (itnbtype(j,k) /= 0) then
	write(10,106) ch_mess(k),k,itnbtype(j,k),itstath(j,k,2),itstath(j,k,1)
      endif
    enddo
  enddo
  write(10,107) inbsatob
  do j=1,500
    if(itnbsatob(j) /= 0) write(10,109) ch_sat(j),j,itnbsatob(j)
  enddo
  write(10,108) inbtovs
  do j=1,800
    if(itnbtovs(j) /= 0) write(10,109) ch_sat(j),j,itnbtovs(j)
  enddo
  write(10,110) inbwag
  write(10,102) ch_obs
  do j=1,200
    if(ch_var(j)(1:1) /= "") write(10,113) ch_var(j),itnbvar(:,j)
  enddo
  write(10,111) 
  write(10,102) ch_obs
  do j=1,200
    if(ch_var(j)(1:1) /= "") write(10,113) ch_var(j),itstatb(:,j,1)
  enddo
  write(10,112)
  write(10,102) ch_obs
  do j=1,200
    if(ch_var(j)(1:1) /= "") write(10,113) ch_var(j),itstatb(:,j,2)
  enddo

  call closedb(.false.)
  IF (LHOOK) CALL DR_HOOK('MANDALAY_GENE',0,ZHOOK_HANDLE)

! Formats
!---------------
101 format(//,' ***   Lecture du fichier d''observations du ',a2,'/',a2,'/',a4,' a ',a2, &
       & ' utc  ***',/,20x,'base de type : ',a20,//)
102 format(20x,6a7,a9,3a7,/)
103 format('Nb observations   ',6i7,i9,3i7)
203 format('  total = ',i10,/)
204 format('Nb obs / tslot    ',10i7,/)
104 format(//,'***  nb d''observation par code message ***',/)
105 format(6x,'type de message',19x,'nb d''obs',8x,'liste noire',9x,'active',/)
106 format(6x,a20,5x,'(',i3,')',4x,3(i7,10x))
107 format(//,'***  observations satellites - NSATOB ***   total = ',i7,/)
108 format(//,'***  observations satellites - NSATEM   (a)tovs  ***   total = ',i7,/)
109 format(a20,2x,'(',i3,')',6x,I7)
110 format(//,'***  parametres :   total =',i10,/)
111 format(//,'***  parametres - actifs',/)
112 format(//,'***  parametres - liste noire',/)
113 format(a18,6i7,i9,3i7)

RETURN
END SUBROUTINE mandalay_gene

!==============================================================
