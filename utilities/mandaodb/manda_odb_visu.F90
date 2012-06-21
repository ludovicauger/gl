!-----------------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS1    11/2001
!-----------------------------------------------------------------------
!  les arguments
!     OPTION    "general"    'selection'  'update'   def="general"
!     VERSION   version du contexte   
!         mandalay.sql  (utilisateur)  -> 0
!         manda_laelalo.sql  -> 1
!         manda_gene_hdr.sql, manda_gene_body.sql (9 definie en interne)
!         manda_update.sql    (8 definie en interne)
!     ODB_CMA   CCMA, ECMA, ECMASCR     def=ECMA
!-----------------------------------------------------------------------
! contexte MANDALAY
!
! option '  '  -> general  sans format - version predefinie
!    version  =  9     manda_gene_hdr.sql, manda_gene_body.sql
!
! option 'selection'
!    version  =  0     mandalay.sql  definie par l'utilisateur
!       format =  101 F  102 E  111 *  
!        +1000  -> lat/lon en radians
!       
!    version  =  1     manda_laelalo.sql
!       format =  201 202 203   lalo    obstype/obschar/ident
!        +1000  -> lat/lon en radians
!-------------------------------------------------------------

PROGRAM manda_odb

#include "tsmbkind.h"
USE ODB, ONLY : ODB_init, ODB_end
USE YOMDB

implicit none
! definitions odb
  character(len=20) :: dbname 
  character :: l_option*20, l_version*1, l_opendb*8
  INTEGER_M :: info(32), iversion

#include "openmp_obs.h"

! lecture des informations exterieures 
!-----------------------------------------
  call getenv('OPTION',l_option) ! selection ou general
  call getenv('VERSION',l_version)  ! numero version contexte mandalay
  call getenv('ODB_CMA',dbname)  

  l_opendb='READONLY'
  if (l_option == 'update') l_opendb='OLD'
  if (dbname /= ' ') then
    call opendb(trim(dbname),l_opendb,info,0)
  else
    call opendb('ECMA',l_opendb,info,0)
  endif
  call sucmoctp(6)

! impressions
!-------------------
  open(10,FILE='fic_odb.lst')

  if (l_option == 'selection') then
    read(l_version,'(i1)') iversion
    call mandaodb_select(iversion)
  elseif (l_option == 'update') then
    call mandaodb_update
  else
    call mandaodb_general(dbname)  ! version 9
  endif

  close(10)

stop
END PROGRAM manda_odb

SUBROUTINE mandaodb_select(kversion)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS1    11/2001
!  kversion =   0  -> mandalay.sql
!               1  -> mandalay_laelalo
!-------------------------------------------------------------

#include "tsmbkind.h"
USE YOMDB

implicit none

  INTEGER_M, INTENT(IN) :: kversion
! definitions odb
  character(len=8) :: clstid
  character*100 format
  character(len=20) :: l_nformat
  character(len=12) :: chaine(50)
  INTEGER_M :: info(32), iret, nformat, ival, ivlue, nbval, irad, ligne
  REAL_B :: zinfo, raddeg
#include "openmp_obs.h"

  raddeg = 180./(2.*asin(1.))
  irad=0

  call getenv('NUM_FORMAT',l_nformat)
  read(l_nformat,'(i20)') nformat
  if (nformat > 1000) then
    nformat = nformat - 1000
    irad=1
  endif
  write(6,*) 'format = ',nformat,'  -  irad = ',irad

! definition des formats
!----------------------------
! 111 format = '*'
  select case (nformat)
  case (101,201,202,203)
    format = '(F12.2)' 
  case (102)
    format = '(E12.2)'
  end select

! lecture de la vue
!----------------------
!x  info(:)=0
  iret=0
!x  set,numslot,pool,obstype,codetype
  call getdb('MANDALAY',kversion,iret,info,0,zinfo,0,-1,-1,-1,-1,-1)
  write(6,100) iret
  nbval=ubound(ROBODY,2)

! impressions
!-------------------
  if (nformat/10 == 20) then    ! laelalo
    write(10,'(a4)') '#GEO'
    write(10,'(11a)') '#FORMAT LLV'
    write(10,'(a5)') '#DATA'
    ivlue = nformat-200+2
    nbval=3
  endif

  lecligne : do ligne=1,iret
    if (nformat == 111) then
      write(10,*) ROBODY(ligne,1:nbval)
    else
      lecval : do ival=1,ubound(ROBODY,2)
        if (MDBSID == ival) then
	  clstid = TRANSFER(ROBODY(ligne,ival),clstid)
	  chaine(ival)='  '//clstid//'  '
        else
	  if (nformat/10 == 20) then    ! laelalo
	    if (ival == MDBOCH)  ROBODY(ligne,ival)=IBITS(int(ROBODY(ligne,ival)),0,10)
	    if (ival > 2) then
	      if (ival == ivlue) write(chaine(3),'(I12)') int(ROBODY(ligne,ival))
	      cycle lecval
	    endif
	  endif
          if ((irad == 0).and.((ival == MDBLAT).or.(ival == MDBLON)))  &
	    & ROBODY(ligne,ival)=ROBODY(ligne,ival)*raddeg
          write(chaine(ival),format) ROBODY(ligne,ival)
        endif
      enddo lecval     
      write(10,*) chaine(1:nbval)
    endif
  enddo lecligne   

! fermeture de la base et de la vue
!--------------------------------------
  call putdb('MANDALAY',kversion,iret,info,0,zinfo,0)

  call closedb(.false.)

! formats
!-------------
100  format(/,'nb de lignes : ',I8,/)

RETURN
END SUBROUTINE mandaodb_select

!==============================================================

SUBROUTINE mandaodb_update              

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS1    05/2002
!-------------------------------------------------------------

#include "tsmbkind.h"
USE YOMDB

implicit none
! definitions odb
  INTEGER_M :: info(32), iret, ival, ivlue, nbval, ligne
  REAL_B :: zinfo

#include "openmp_obs.h"

! lecture de la vue
!----------------------
!x  info(:)=0
  iret=0
!x  set,numslot,pool,obstype,codetype
  call getdb('MANDALAY',8,iret,info,0,zinfo,0,-1,-1,-1,-1,-1)
  write(6,100) iret
  if (MDB_SUBTYPE_AT_HDR == MDIDB) then
     write(6,200) 
     call closedb(.false.)
     return
  endif

! update     
!-------------------
  lecligne : do ligne=1,iret
    ROBODY(ligne,MDB_SUBTYPE_AT_HDR)=1
  enddo lecligne   

! fermeture de la base et de la vue
!--------------------------------------
  call putdb('MANDALAY',8,iret,info,0,zinfo,0)

  call closedb(.true.)

! formats
!-------------
100  format(/,'nb de lignes : ',I8,/)
200  format(/,'ERR update : subtype non selectionne ',/)

RETURN
END SUBROUTINE mandaodb_update

!==============================================================

SUBROUTINE mandaodb_general(dbname)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS1    11/2001
!-------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDB
USE YOMCMDDR, ONLY : NCD1OT,  NCD1OD
USE YOMCOCTP, ONLY : NSATOB, NSATEM, NGTHR1, NGTHR2

implicit none
  character(len=20), INTENT(IN) :: dbname
  character :: ch1*8,ch2*2
  INTEGER_M :: iret, info(2), j, jobs, jw, k, iobstype, icodmes, inbsatob, inbtovs, inumvar
  INTEGER_M :: itnbobs(10),itnbtype(10,350),itstath(10,350,2),itstatb(10,200,2),itnbsatob(500)
  INTEGER_M :: itnbtovs(200:220), itnbvar(10,200), itnbslot(7)
  REAL_B :: zinfo
  character :: ch_obs(10)*7, ch_mess(350)*20, ch_sat(500)*20, ch_var(200)*20

#include "openmp_obs.h"

  DATA ch_obs/'synop','airep','satob','dribu','temp', &
     &        'pilot','satem','paob','scatt','rarad' /

  itnbobs(:)=0
  itnbtype(:,:)=0
  itstath(:,:,:)=0
  itstatb(:,:,:)=0
  inbsatob=0 ; itnbsatob(:)=0
  inbtovs=0 ; itnbtovs(:)=0
  itnbvar(:,:)=0
  itnbslot(:)=0
  ch_mess(:)=''; ch_sat(:)=''; ch_var(:)=''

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
  ch_sat(206)='noaa-15' ; ch_sat(207)='noaa-16'
  ch_sat(252)='goes-8 '; ch_sat(254)='goes-10'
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

! table DDRS
!--------------------------
  info(1)=-1  
  info(2)=1
  call getatdb('@DDRS',-1,info,2)  ! allocate ROBDDR
  write(ch1,'(i8)') int(ROBDDR(NCD1OD,MDB_BULKDATA_AT_DDRS))
  write(ch2,'(i2)') int(ROBDDR(NCD1OT,MDB_BULKDATA_AT_DDRS))/10000
  write(10,101) ch1(7:8),ch1(5:6),ch1(1:4),ch2,dbname
  info(1)=-1
  call putatdb('@DDRS',-1,info,2)

! vue mandalay_gene
!--------------------------
  iret=0
  call getdb('MANDALAY',9,iret,info,0,zinfo,0,-1,-1,-1,-1,-1)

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
    if ((iobstype == NSATEM).and.((icodmes == NGTHR1).or.(icodmes == NGTHR2)) ) then
      inbtovs=inbtovs+1
      itnbtovs(MOBHDR(jobs,MDB_IDENT_AT_HDR))=itnbtovs(MOBHDR(jobs,MDB_IDENT_AT_HDR))+1
    endif
    itnbslot(MOBHDR(jobs,MDB_TSLOT_AT_INDEX))=itnbslot(MOBHDR(jobs,MDB_TSLOT_AT_INDEX))+1
    do jw=MLNKH2B(jobs),MLNKH2B(jobs+1)-1
      inumvar=MOBODY(jw,MDBVNM)
      itnbvar(iobstype,inumvar)=itnbvar(iobstype,inumvar)+1
      itstatb(iobstype,inumvar,1)=itstatb(iobstype,inumvar,1)+IBITS(MOBODY(jw,MDBDSTA),0,1) ! active
      itstatb(iobstype,inumvar,2)=itstatb(iobstype,inumvar,2)+IBITS(MOBODY(jw,MDBDSTA),3,1) ! liste noire
    enddo
  enddo

! impressions
!---------------------
  write(10,102) ch_obs
  write(10,103) itnbobs
  write(10,202) 
  write(10,203) itnbslot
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
  do j=200,220
    if(itnbtovs(j) /= 0) write(10,109) ch_sat(j),j,itnbtovs(j)
  enddo
  write(10,110) 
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

  call putdb('MANDALAY',9,iret,info,0,zinfo,0)

! Formats
!---------------
101 format(//,' ***   Lecture du fichier d''observations du ',a2,'/',a2,'/',a4,' a ',a2, &
       & ' utc  ***',/,20x,'base de type : ',a20,//)
102 format(20x,10a7,/)
202 format(22x,'1',6x,'2',6x,'3',6x,'4',6x,'5',6x,'6',6x,'7',/)
103 format('Nb observations   ',10i7,/)
203 format('Nb obs / tslot    ',10i7,/)
104 format(//,'***  nb d''observation par code message ***',/)
105 format(6x,'type de message',19x,'nb d''obs',8x,'liste noire',9x,'active',/)
106 format(6x,a20,5x,'(',i3,')',4x,3(i7,10x))
107 format(//,'***  observations satellites - NSATOB ***   total = ',i7,/)
108 format(//,'***  observations satellites - NSATEM   (a)tovs  ***   total = ',i7,/)
109 format(a20,2x,'(',i3,')',6x,I7)
110 format(//,'***  parametres ',/)
111 format(//,'***  parametres - actifs',/)
112 format(//,'***  parametres - liste noire',/)
113 format(a18,10i7)

RETURN
END SUBROUTINE mandaodb_general
