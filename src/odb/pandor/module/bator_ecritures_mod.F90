MODULE BATOR_ECRITURES_MOD

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARDIMO, ONLY : JPNOTP
USE YOMCMA, ONLY : NO1DVLV, NO1DVVA, NO1DVSLV, NO1DVLVS, NO1DVVAS, NO1DSLVS
USE YOMCOCTP, ONLY : NGTHRB, NSATOB, NSATEM, NSYNOP, NRADAR, NPGPS, &
 & NPILOT, NTEMP, NDRIBU, NSTB87, NSCATT, NSHSCD, NATSHS, NSSMI , NLIMB, &
 & NWPPCD, NEWPPCD, NSHRED, NABSCD, NAIREP, NPAOB
USE YOMDB
USE CONTEXT, ONLY : mctx_debug_proc
USE BATOR_MODULE
USE BATOR_SAISIES_MOD

INTERFACE
#include "getatdb.h"
#include "putatdb.h"
END INTERFACE

!=============================================================
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  Sous-programmes 
!     bator_ecrloco 
!     bator_ecrbody
!     bator_ecrerrstat
!     bator_ecrupdate
!     bator_divers
!=============================================================

CONTAINS

SUBROUTINE bator_ecrloco(kpool,KTNBDATA)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  arguments
!   KTNBDATA : nb de donnees
!-------------------------------------------------------------

USE YOMVNMB, ONLY : NVNUMB
implicit none
#include "bator_fonction.h"

INTEGER(KIND=JPIM),INTENT(IN)    :: KPOOL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTNBDATA(INBPOOL,JPNOTP,6) 
INTEGER(KIND=JPIM) :: jobs, j, josat, icodmes , iotp, isat, iobs0, ident
INTEGER(KIND=JPIM) :: irfl, jcq, id, istd, iamend, itypcol, inbosat, iobsat
INTEGER(KIND=JPIM) :: icq(5), info(3), jb
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('BATOR_ECRLOCO',0,ZHOOK_HANDLE)
info(:) = 0
inbosat = 0
iobs0=int(sum(ITNBOPO(0:kpool-1)))

! - I -  initialisation table HDR
!=========================================================
info(1) = ITNBOPO(kpool)
info(2) = NUMPOOL
call getatdb('@HDR',-1,info,2)  ! allocate ROBHDR
if(mctx_debug_proc > 0) write(BATOUT,*) 'HDR : ROBHDR(',info(1),',',ubound(ROBHDR,2),')'
do j=1,ITNBOPO(kpool)
  jobs=iobs0+j
  iotp    = int(ZENT(jobs,NCIOTP))
  icodmes = MOD( int(ZENT(jobs,NCIOCH)) , 1000 )

! - 1 -  initialisation valeurs constantes de la loco
!---------------------------------------------------------
  ROBHDR(j,:) = 0
!x  ROBHDR(j,MDBONM) = jobs        ! int:seqno@hdr !xxx
  ROBHDR(j,MDBOTP) = int(ZENT(jobs,NCIOTP)) ! pk2int:obstype@hdr
  if ( iotp == NSATOB ) ROBHDR(j,MDB_SUBTYPE_AT_HDR)  = int(ZENT(jobs,NCIOCH))/10000000
  ROBHDR(j,MDBDAT) = int(ZENT(jobs,NCIDAT)) ! YYYYMMDD:date@hdr
  ROBHDR(j,MDBETM) = int(ZENT(jobs,NCIETM)) ! HHMMSS:time@hdr
  ROBHDR(j,MLNK_HDR2BODY(2)) = ZDATALOC(jobs,1)    
  ROBHDR(j,MLNK_HDR2ERRSTAT(2)) = ZDATALOC(jobs,1) 
  ROBHDR(j,MDBRST)  = 0.0_JPRB             ! STATUS_t:status@hdr
  ROBHDR(j,MDBREV1) = 0.0_JPRB             ! REPORT_EVENT1_t:event1@hdr
  ROBHDR(j,MDBRBLE) = 0.0_JPRB             ! REPORT_BLACKLIST_t:blacklist@hdr
  ROBHDR(j,MDBBOX)  = NABSO              ! pk9int:sortbox@hdr

  ROBHDR(j,MDBSID)=transfer(CLSID(jobs),ROBHDR(jobs,MDBSID)) ! string:statid@hdr

  ROBHDR(j,MDBLAT) = ZENT(jobs,NCILAT) * RADIANS   ! real8:lat@hdr
  ROBHDR(j,MDBLON) = ZENT(jobs,NCILON) * RADIANS   ! real8:lon@hdr
  ROBHDR(j,MDBALT) = ZENT(jobs,NCIALT)  ! pk9real:stalt@hd
  ROBHDR(j,MDBMOR) = RABSO
  ROBHDR(j,MDBTLA) = RABSO
  ROBHDR(j,MDBTLO) = RABSO
  ROBHDR(j,MDBINS) = NABSO
  ROBHDR(j,MDBREV2)= 0.0_JPRB    
  if ( icodmes == NGTHRB ) then
    ROBHDR(j,MDBSSIA) = int(ZDATALOC(jobs,8))
  elseif ( icodmes == NSSMI ) then
    ROBHDR(j,MDBSSIA) = 6
  endif
  if ((iotp == NSATOB).or.(iotp == NSATEM).or.(iotp == NSCATT) &
    & .or.(iotp == NRADAR)) then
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
  if ((icodmes == NGTHRB).and.(int(ZDATALOC(jobs,8)) == 11)) then  ! airs
    if(ZENTSUP(jobs,2)<NABSO) ROBHDR(j,MDB_SUBTYPE_AT_HDR)=ZENTSUP(jobs,2) ! numero orbite  xx provisoire xx
    if(ZENTSUP(jobs,4)<NABSO) ROBHDR(j,MDBBOX)=ZENTSUP(jobs,4)             ! numero paquet  xx provisoire xx
    ROBHDR(j,MDBINS)=ZENTSUP(jobs,8)                                       ! instrument   xx provisoire xx
  endif
  if (iotp == NLIMB) then  ! gpsro
    ROBHDR(j,MDBRADCURV)=ZENTSUP(jobs,1)             ! radius of curvature
    ROBHDR(j,MDB_LIMB_AZIMUTH)=ZENTSUP(jobs,2)       ! satellite azimuth angle
    ROBHDR(j,MDB_IDENT_AT_HDR)=int(ZENTSUP(jobs,3))  ! sounding id
    ROBHDR(j,MDB_UNDULATION)=ZENTSUP(jobs,5)         ! geoid undulation
  endif

! - I.2 - saisie des valeurs complexes de la loco
!--------------------------------------------------------

! - I.2.1 - caracteristique de l'obs NCMOCH
!.........................................................
  ROBHDR(j,MDB_CODETYPE_AT_HDR) =  ZDATALOC(jobs,2)    ! ex OBSCHAR_t:obschar@hdr
  ROBHDR(j,MDB_INSTTYPE_AT_HDR) =  ZDATALOC(jobs,3)
  ROBHDR(j,MDB_RETRTYPE_AT_HDR) =  ZDATALOC(jobs,4)
  ROBHDR(j,MDB_AREATYPE_AT_HDR) =  ZDATALOC(jobs,5)

! - I.2.2 - codes qualite NCMRFL
!.........................................................
  irfl   = 0
  icq(1) = mod( int(ZENT(jobs,NCIRFL)) , 10 )
  icq(2) = mod( int(ZENT(jobs,NCIRFL))/10 , 10 )
  icq(3) = mod( int(ZENT(jobs,NCIRFL))/100 , 10 )
  icq(4) = mod( int(ZENT(jobs,NCIRFL))/1000 , 10 )
  icq(5) = mod( int(ZENT(jobs,NCIRFL))/10000 , 10 )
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
  if (int(ZENT(jobs,NCISTD)) == RABSO) ZENT(jobs,NCISTD)=0
  iamend  = mod( int(ZENT(jobs,NCISTD)) , 1000 )
  itypcol = mod( int(ZENT(jobs,NCISTD))/1000 , 100 )
  istd    = KBITEC(istd,iamend,1)
  istd    = KBITEC(istd,itypcol,5)
  ROBHDR(j,MDBSTD) = istd     ! pk9int:sitedep@hdr

! - I.2.4 - init odb MLNK_HDR2SAT(2)  
!-----------------------------------------
  if ( (icodmes == NGTHRB).or.          &! atovs bruts ngthrb
     & (iotp == NSCATT).or.             &! scatt
     & (icodmes == NSSMI ).or.          &! ssmi 
     & (iotp == NSATOB).or.             &! satob
     & (iotp == NRADAR).or.             &! radar
     & (iotp == NLIMB) ) then            ! limb   
    inbosat = inbosat + 1
    ROBHDR(j,MLNK_HDR2SAT(2)) = 1  
  endif

enddo
call putatdb('@HDR',-1,info,2) 

! - II -  initialisation table SAT
!=========================================================
info(1) = inbosat
info(2) = NUMPOOL
call getatdb('@SAT',-1,info,2)  ! allocate SATHDR
if(mctx_debug_proc > 0) write(BATOUT,*) 'SAT : SATHDR(',info(1),',',ubound(SATHDR,2),')'
SATHDR(:,:)=0
iobsat=0
do j=1,ITNBOPO(kpool)
  jobs=iobs0+j
  iotp    = int(ZENT(jobs,NCIOTP))
  icodmes = mod( int(ZENT(jobs,NCIOCH)) , 1000 )
  if (icodmes == NGTHRB)   then                     ! ngthrb
    iobsat = iobsat + 1
    read(CLSID(jobs),'(i8)') isat
    SATHDR(iobsat,MLNK_SAT2ATOVS(2)) = 1
    SATHDR(iobsat,MDB_SATID_AT_SAT) = isat
  elseif (iotp == NSATOB)  then                     ! satob
    iobsat = iobsat + 1
    read(CLSID(jobs),'(i8)') isat
    SATHDR(iobsat,MLNK_SAT2SATOB(2)) = 1
    SATHDR(iobsat,MDB_SATID_AT_SAT) = isat
  elseif (iotp == NSCATT ) then                     ! scatt
    iobsat = iobsat + 1
    read(CLSID(jobs),'(i8)') isat
    SATHDR(iobsat,MLNK_SAT2SCATT(2)) = 1
    SATHDR(iobsat,MDB_SATID_AT_SAT) = isat
  elseif (icodmes == NSSMI  ) then                  ! ssmi
    iobsat = iobsat + 1
    read(CLSID(jobs),'(i8)') isat
    SATHDR(iobsat,MLNK_SAT2SSMI(2)) = 1
    SATHDR(iobsat,MDB_SATID_AT_SAT) = isat
  elseif (iotp == NRADAR ) then                     ! radar / radar_station
    iobsat = iobsat + 1
    read(CLSID(jobs),'(i8)') ident
    SATHDR(iobsat,MLNK_SAT2RADAR(2)) = 1
    do jb=1,JPXRADS
      if (TREF_RADAR(jb)%ident == ident) then
        SATHDR(iobsat,MLNK_SAT2RADAR_STATION(1)) = jb-1
	cycle
      endif 
    enddo
    SATHDR(iobsat,MLNK_SAT2RADAR_STATION(2)) = 1
    SATHDR(iobsat,MDB_SATID_AT_SAT) = ident
  elseif (iotp == NLIMB  ) then                  ! limb
    iobsat = iobsat + 1
    read(CLSID(jobs),'(i8)') isat
    SATHDR(iobsat,MLNK_SAT2LIMB(2)) = 1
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
  info(2) = NUMPOOL
  info(3) = NSATOB
  call getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
  if(mctx_debug_proc > 0) write(BATOUT,*) 'SATHDR-satob : SATHDR(',info(1),',',ubound(SATHDR,2),')'
  josat=0
  SATHDR(:,:) = 0
  boucle_obs_satob : do j=1,ITNBOPO(kpool)
    jobs=iobs0+j
    icodmes = mod( int(ZENT(jobs,NCIOCH)) , 1000 )
    iotp    = int(ZENT(jobs,NCIOTP))
    if ( iotp /= NSATOB ) cycle boucle_obs_satob
    josat = josat + 1
    SATHDR(josat,MDBSBCMM) = NABSO
    SATHDR(josat,MDBSBIUP) = NABSO
    if (icodmes == NSTB87) then
      SATHDR(josat,MDBSBQI1) = ZENTSUP(jobs,1)     ! mdbsbqi1 - qi[1]@satob
      SATHDR(josat,MDBSBQI2) = ZENTSUP(jobs,2)     ! mdbsbqi2 - qi[2]@satob
      SATHDR(josat,MDBSBQI3) = ZENTSUP(jobs,3)     ! mdbsbqi3 - qi[3]@satob
      SATHDR(josat,MDBSBDPT) = ZENTSUP(jobs,4)     ! mdbsbdpt - dataproc@satob
      if(int(ZENT(jobs,NCIRLN)) == 310014) then  !BUFR
        SATHDR(josat,MDBSBCMM) = ZENTSUP(jobs,5)               ! comp_method@satob - bufr
        SATHDR(josat,MDB_CHAN_FREQ_AT_SATOB) = ZENTSUP(jobs,6) ! chan_freq@satob
        SATHDR(josat,MDB_TB_AT_SATOB)     = ZENTSUP(jobs,7)    ! tb@satob
        SATHDR(josat,MDB_ZENITH_AT_SATOB) = ZENTSUP(jobs,8)    ! zenith@satob
      endif
    else
      SATHDR(josat,MDBSBQI1) = NABSO
      SATHDR(josat,MDBSBQI2) = NABSO
      SATHDR(josat,MDBSBQI3) = NABSO
      SATHDR(josat,MDBSBDPT) = NABSO
    endif
  enddo boucle_obs_satob
  call putatdb('@SATHDR',-1,info,3) 
endif

! - III.3.2 - atovs - donnees brutes  NGTHRB
!.........................................................
if ( KTNBDATA(kpool,NSATEM,2)+KTNBDATA(kpool,NSATEM,3) > 0) then 
  info(1) = KTNBDATA(kpool,NSATEM,2)+ KTNBDATA(kpool,NSATEM,3) 
  info(2) = NUMPOOL
  info(3) = NGTHRB*100 + NSATEM
  call getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
  if(mctx_debug_proc > 0) write(BATOUT,*) 'SATHDR-ngthrb : SATHDR(',info(1),',',ubound(SATHDR,2),')'
  SATHDR(:,:)=0
  josat=0
  boucle_obs_ngthrb : do j=1,ITNBOPO(kpool)
    jobs=iobs0+j
    icodmes = mod( int(ZENT(jobs,NCIOCH)) , 1000 )
    if ( icodmes /= NGTHRB ) cycle boucle_obs_ngthrb
    josat = josat + 1
    SATHDR(josat,MLNK_ATOVS2ATOVS_PRED(2)) = 1
    SATHDR(josat,MLNK_ATOVS2ATOVS_BODY(2)) = ZDATALOC(jobs,1)
    select case ( int(ZDATALOC(jobs,8)) )
    case default
      SATHDR(josat,MDBSTHA) = ZENTSUP(jobs,5)    ! mdbstha - station_height@atovs
      SATHDR(josat,MDBSAZA) = ZENTSUP(jobs,6)    ! mdbsaza - zenith@atovs
      SATHDR(josat,MDBFOVA) = ZENTSUP(jobs,3)    ! mdbfova - fov@atovs
      SATHDR(josat,MDBSABA) = ZENTSUP(jobs,7)    ! mdbsaba - bearing_azimuth@atovs
      SATHDR(josat,MDBSOZA) = ZENTSUP(jobs,9)    ! mdbsoza - solar_zenith@atovs
      SATHDR(josat,MDBSOBA) = ZENTSUP(jobs,10)   ! mdbsoba - solar_azimuth@atovs
      SATHDR(josat,MDBSCLA) = ZENTSUP(jobs,2)    ! mdbscla - scanline@atovs
    case (11)  ! airs
      SATHDR(josat,MDBSTHA) = ZENTSUP(jobs,5)    ! mdbstha - station_height@atovs
      SATHDR(josat,MDBSAZA) = ZENTSUP(jobs,9)    ! mdbsaza - zenith@atovs
      SATHDR(josat,MDBFOVA) = ZENTSUP(jobs,11)   ! mdbfova - fov@atovs
      SATHDR(josat,MDBSABA) = ZENTSUP(jobs,10)   ! mdbsaba - bearing_azimuth@atovs
      SATHDR(josat,MDBSOZA) = ZENTSUP(jobs,6)    ! mdbsoza - solar_zenith@atovs
      SATHDR(josat,MDBSOBA) = ZENTSUP(jobs,7)    ! mdbsoba - solar_azimuth@atovs
      SATHDR(josat,MDBSCLA) = ZENTSUP(jobs,3)    ! mdbscla - scanline@atovs
      SATHDR(josat,MDB_CLDCOVER_AT_ATOVS) = ZENTSUP(jobs,1)   ! couche nuageuse
    case (16)  ! iasi
      SATHDR(josat,MDBSTHA) = ZENTSUP(jobs,5)    ! mdbstha - station_height@atovs
      SATHDR(josat,MDBSAZA) = ZENTSUP(jobs,9)    ! mdbsaza - zenith@atovs
      SATHDR(josat,MDBFOVA) = ZENTSUP(jobs,11)   ! mdbfova - fov@atovs
      SATHDR(josat,MDBSABA) = ZENTSUP(jobs,10)   ! mdbsaba - bearing_azimuth@atovs
      SATHDR(josat,MDBSOZA) = ZENTSUP(jobs,6)    ! mdbsoza - solar_zenith@atovs
      SATHDR(josat,MDBSOBA) = ZENTSUP(jobs,7)    ! mdbsoba - solar_azimuth@atovs
      SATHDR(josat,MDBSCLA) = ZENTSUP(jobs,3)    ! mdbscla - scanline@atovs
      SATHDR(josat,MDB_CLDCOVER_AT_ATOVS) = ZENTSUP(jobs,1)   ! couche nuageuse    
    case (21,29)  ! seviri HR and CSR
      SATHDR(josat,MDBSTHA) = ZENTSUP(jobs,5)    ! ncmstha - station_height@atovs
      SATHDR(josat,MDBSAZA) = ZENTSUP(jobs,6)    ! ncmsaza - zenith@atovs
      SATHDR(josat,MDBSOZA) = ZENTSUP(jobs,9)    ! ncmsoza - solar_zenith
      if ( int(ZDATALOC(jobs,8)).EQ.29) THEN     ! SEVIRI HR
        SATHDR(josat,MDBFOVA) = ZENTSUP(jobs,3)    ! ncmfova - fov@atovs
        SATHDR(josat,MDBSABA) = ZENTSUP(jobs,7)    ! ncmsaba - bearing_azimuth@atovs
        SATHDR(josat,MDBSOBA) = ZENTSUP(jobs,10)   ! ncmsoba - solar_azimuth
        SATHDR(josat,MDBSCLA) = ZENTSUP(jobs,2)    ! ncmscla - scanline@atovs
        SATHDR(josat,MDB_CLDNE1_AT_ATOVS) = ZENTSUP(jobs,4)     ! cloud type - mdb* - cldne_1@atovs
        SATHDR(josat,MDB_CLDNE2_AT_ATOVS) = ZENTSUP(jobs,8)     ! flag cloud type - mdb* - cldne_2@atovs
        SATHDR(josat,MDB_CLDPTOP1_AT_ATOVS) = ZENTSUP(jobs,11)  ! press top cloud - mdb* - cldtop_1@atovs
        SATHDR(josat,MDB_CLDPTOP2_AT_ATOVS) = ZENTSUP(jobs,12)  ! flag press top cloud - mdb* - cldtop_2@atovs
      endif
    end select
      
  enddo boucle_obs_ngthrb
  call putatdb('@SATHDR',-1,info,3) 
endif

! - III.3.3 - SCATT
!.........................................................
if ( KTNBDATA(kpool,NSCATT,1) > 0) then 
  info(1) = KTNBDATA(kpool,NSCATT,1)
  info(2) = NUMPOOL
  info(3) = NSCATT
  call getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
  if(mctx_debug_proc > 0) write(BATOUT,*) 'SATHDR-scatt : SATHDR(',info(1),',',ubound(SATHDR,2),')'
  josat=0
  SATHDR(:,:) = 0
  boucle_obs_scatt : do j=1,ITNBOPO(kpool)
    jobs=iobs0+j
    icodmes = mod( int(ZENT(jobs,NCIOCH)) , 1000 )
    iotp    = int(ZENT(jobs,NCIOTP))
    if ( iotp /= NSCATT ) cycle boucle_obs_scatt
    josat = josat + 1
    SATHDR(josat,MLNK_SCATT2SCATT_BODY(2)) = ZDATALOC(jobs,1)
    SATHDR(josat,MDB_WVC_QF) = ZENTSUP(jobs,2)    ! mdb_wvc_qf - wvc_qf@scat (flag productEUR ds bufr (Prescat|ESA|KNMI)
    SATHDR(josat,MDBSCCNO) = ZENTSUP(jobs,3)      ! mdbsccno - cellno@scatt
    SATHDR(josat,MDBSCPFL) = ZENTSUP(jobs,4)      ! mdbscpfl - prodflag@scatt (flag productION MAISON (RABSO|prebdm|screening)) 
    SATHDR(josat,MDB_NRETR_AMB) = ZENTSUP(jobs,5) ! mdb_nretr_amb - nretr_amb@scatt
  enddo boucle_obs_scatt
  call putatdb('@SATHDR',-1,info,3)
endif

! - III.3.4 - SSMI 
!.........................................................
if ( KTNBDATA(kpool,NSATEM,4) > 0) then 
  info(1) = KTNBDATA(kpool,NSATEM,4)
  info(2) = NUMPOOL
  info(3) = NSSMI*100 + NSATEM
  call getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
  if(mctx_debug_proc > 0) write(BATOUT,*) 'SATHDR-ssmi : SATHDR(',info(1),',',ubound(SATHDR,2),')'
  josat=0
  SATHDR(:,:) = 0
  boucle_obs_ssmi : do j=1,ITNBOPO(kpool)
    jobs=iobs0+j
    icodmes = mod( int(ZENT(jobs,NCIOCH)) , 1000 )
    if ( icodmes /= NSSMI ) cycle boucle_obs_ssmi 
    josat = josat + 1
    SATHDR(josat,MLNK_SSMI2SSMI_BODY(2)) = ZDATALOC(jobs,1)
    SATHDR(josat,MDBORNO) = ZENTSUP(jobs,1)    ! mdborno - orbit@ssmi
    SATHDR(josat,MDBSLNO) = ZENTSUP(jobs,2)    ! mdbslno - scanline@ssmi
    SATHDR(josat,MDBPNAS) = ZENTSUP(jobs,3)    ! mdbpnas - scanpos@ssmi
    SATHDR(josat,MDBTOS)  = ZENTSUP(jobs,4)    ! mdbtos  - typesurf@ssmi
    SATHDR(josat,MDBVSG)  = ZENTSUP(jobs,5)    ! mdbvsg  - vertsign@ssmi
    SATHDR(josat,MDBZAN)  = ZENTSUP(jobs,6)    ! mdbzan  - zenith@ssmi
  enddo boucle_obs_ssmi 
  call putatdb('@SATHDR',-1,info,3)
endif

! - III.3.5 - RADAR_STATION
!.........................................................
 if ( KTNBDATA(kpool,NRADAR,1) > 0) then 
   info(1) = JPXRADS
   info(2) = NUMPOOL
   info(3) = NRADAR
   call getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
   if(mctx_debug_proc > 0) write(BATOUT,*) 'SATHDR-radar : SATHDR(',ubound(SATHDR,1)-1,',',ubound(SATHDR,2),')'
   josat=0
   SATHDR(:,:) = 0
   boucle_ref_radar : do j=1,info(1)
     SATHDR(j,MDB_IDENT_AT_RADAR_STATION) = TREF_RADAR(j)%ident
     SATHDR(j,MDB_TYPE_AT_RADAR_STATION) = &
         transfer(TREF_RADAR(j)%type,SATHDR(j,MDB_TYPE_AT_RADAR_STATION))
     SATHDR(j,MDB_LAT_AT_RADAR_STATION) = TREF_RADAR(j)%lat
     SATHDR(j,MDB_LON_AT_RADAR_STATION) = TREF_RADAR(j)%lon
     SATHDR(j,MDB_STALT_AT_RADAR_STATION) = TREF_RADAR(j)%stalt
     SATHDR(j,MDB_ANTENHT_AT_RADAR_STATION) = TREF_RADAR(j)%antenht
     SATHDR(j,MDB_BEAMWIDTH_AT_RADAR_STATION) = TREF_RADAR(j)%beamwidth
     SATHDR(j,MDB_FREQUENCY_AT_RADAR_STATION) = TREF_RADAR(j)%frequency
   enddo boucle_ref_radar
   call putatdb('@SATHDR',-1,info,3)
 endif

! - III.3.6 - RADAR
!.........................................................
if ( KTNBDATA(kpool,NRADAR,1) > 0) then 
  info(1) = KTNBDATA(kpool,NRADAR,1)
  info(2) = NUMPOOL
  info(3) = 1*100 + NRADAR
  call getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
  if(mctx_debug_proc > 0) write(BATOUT,*) 'SATHDR-radar : SATHDR(',ubound(SATHDR,1)-1,',',ubound(SATHDR,2),')'
  josat=0
  SATHDR(:,:) = 0
  boucle_obs_radar : do j=1,ITNBOPO(kpool)
    jobs=iobs0+j
    iotp    = int(ZENT(jobs,NCIOTP))
    if ( iotp /= NRADAR ) cycle boucle_obs_radar
    josat = josat + 1
    SATHDR(josat,MLNK_RADAR2RADAR_BODY(2)) = ZDATALOC(jobs,1)
  enddo boucle_obs_radar
  call putatdb('@SATHDR',-1,info,3)
endif

! - III.3.7 - LIMB
!.........................................................
if ( KTNBDATA(kpool,NLIMB,1) > 0) then 
  info(1) = KTNBDATA(kpool,NLIMB,1)
  info(2) = NUMPOOL
  info(3) = NLIMB
  call getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
  if(mctx_debug_proc > 0) write(BATOUT,*) 'SATHDR-limb : SATHDR(',info(1),',',ubound(SATHDR,2),')'
  SATHDR(:,:) = 0
  call putatdb('@SATHDR',-1,info,3)
endif

IF (LHOOK) CALL DR_HOOK('BATOR_ECRLOCO',1,ZHOOK_HANDLE)
RETURN
END SUBROUTINE bator_ecrloco

!======================================================================

SUBROUTINE bator_ecrbody(kpool,kw0) 

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  arguments
!    kw0 = numero du 1er wagon correspondant au pool
!-------------------------------------------------------------

USE BATOR_UTIL_MOD
USE YOMVNMB, ONLY : NVNUMB
USE YOMCST, ONLY : RG, RD
implicit none
#include "bator_fonction.h"

INTEGER(KIND=JPIM), intent(IN) :: kpool 
INTEGER(KIND=JPIM), intent(INOUT) :: kw0
INTEGER(KIND=JPIM) :: jobs, iwagon, jw, iw0, iobs0, icodmes, irdfl, ivcv, ivpa, ivref
INTEGER(KIND=JPIM) :: ibnsv, ibnst, ibnvx, ibtro, ibsur, ibpar, iidnv
INTEGER(KIND=JPIM) :: idsta, iotp, iprod, inlv, iflgz, iflg
INTEGER(KIND=JPIM) :: iflgp, iniv, iovnm, j, jj, jw0
INTEGER(KIND=JPIM) :: ilndiap(JPMXVNM), ilndiapw, itlnloc(NBLOCMAX), ilnlocw
INTEGER(KIND=JPIM) :: info(3)
REAL(KIND=JPRB) :: zalt, zpres, zzdt, zzdz, zff, zdd, vppp
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

!  initialisation table BODY
!===================================
IF (LHOOK) CALL DR_HOOK('BATOR_ECRBODY',0,ZHOOK_HANDLE)
info(1)=INBWAG      ! nb de wagons   
info(2) = NUMPOOL
call getatdb('@BODY',-1,info,2)  ! allocate ROBODY
if(mctx_debug_proc > 0) write(BATOUT,*) 'BODY : ROBODY(',info(1),',',ubound(ROBODY,2),')' 

ROBODY(1:INBWAG,:) = 0
ROBODY(1:INBWAG,MDBPRL) = RABSO
ROBODY(1:INBWAG,MDB_AUX_AT_BODY(1)) = RABSO
iwagon=0; 
iobs0=int(sum(ITNBOPO(0:kpool-1)))
iw0=kw0

boucle_obs_body : do j=1,ITNBOPO(kpool)
  jobs=iobs0 + j
  iotp  = int(ZENT(jobs,NCIOTP))
  icodmes = mod( int(ZENT(jobs,NCIOCH)) , 1000 )
  iprod = mod( int(ZENT(jobs,NCIOCH))/1000 , 1000 )
  inlv  = int(ZENT(jobs,NCINLV))

  call bator_saisielndiap(jobs,iotp,icodmes,ilndiap)
  call bator_saisielnloc(0,iotp,icodmes,CLSID(jobs),iprod,itlnloc)

!  - I.1 -  Saisie des parametres "simples" des wagons et
!           de la partie dependante du type de l'obs.
!========================================================

  boucle_wagon_body : do jw=1,inlv   ! boucle sans decompte des vents
    iwagon = iwagon + 1
    iovnm = int(ZWAGON(iw0+jw,NCIVNM))
! partie fixe du wagon
    ROBODY(iwagon,MDBVNM) = iovnm                 ! pk5int:varno@body
    select case (iovnm)    ! pk5int:vertco_type@body /1,2,3,4/=/p,h,rad,scat/
    !VOIR : nvnumb, nscatt,... devrait etre parameter mais on ne va pas refaire le code
    !VOIR : sinon faire avec des elseif
      case (41,42,111,112,122,124,125)                ! scatt data 
        select case (iotp)
          case (9) ; ROBODY(iwagon,MDBVCO) = 4.0_JPRB
          case default ; ROBODY(iwagon,MDBVCO) = 1.0_JPRB !VOIR val defaut mais plutot 2
        end select
      case (119) ; ROBODY(iwagon,MDBVCO) = 3.0_JPRB   ! temp. brillance
      case (192) ; ROBODY(iwagon,MDBVCO) = 2.0_JPRB   ! ref. radar
      case (162) ; ROBODY(iwagon,MDBVCO) = 2.0_JPRB   ! gps-ro
      case (195) ; ROBODY(iwagon,MDBVCO) = 2.0_JPRB   ! vrad. radar
      case default ; ROBODY(iwagon,MDBVCO) = 1.0_JPRB ! pression
    end select
    ROBODY(iwagon,MDBDEV1) = 0.0_JPRB               ! DATUM_EVENT1_t:event1@body
    ROBODY(iwagon,MDBDBLE) = 0.0_JPRB               ! DATUM_BLACKLIST_t:blacklist@body
    ROBODY(iwagon,MDBESQN) = iwagon               ! pk5int:entryno@body
    if ((ZWAGON(iw0+jw,NCIPPP) == RABSO).or.(iotp == NSCATT)) then
      ROBODY(iwagon,MDBPPP) = RABSO               ! pk9real:press@body
      ROBODY(iwagon,MDBPRL) = RABSO          
      ROBODY(iwagon,MDBRBVC) = NABSO
    else
      ROBODY(iwagon,MDBPPP) = abs( ZWAGON(iw0+jw,NCIPPP) )  ! pk9real:press_rl@body
      ROBODY(iwagon,MDBPRL) = ROBODY(iwagon,MDBPPP)         ! pk9real:press@body
      if (icodmes == NGTHRB) then
        select case ( int(ZDATALOC(jobs,8)) )  ! sensor
        case (11)
          ROBODY(iwagon,MDBPRL) = abs( ZWAGON(iw0+jw,NCIPRL) )
        case (21)
          ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)
        end select
      endif
      ROBODY(iwagon,MDBRBVC) = 1.0_JPRB     ! canari standard
    endif
! partie dependante de l'obs
    ROBODY(iwagon,MDBDEV2) = 0.0_JPRB           
    if (iotp == NSYNOP) ROBODY(iwagon,MDBSYPC) = RABSO  ! pk9int:ppcode@body
    if ( (iotp == NTEMP).or.(iotp == NPILOT) ) then
      ibnsv = KBITLU(int(ZWAGON(iw0+jw,NCIFLG)), 5,1) ! niveau significatif de vent
      ibnst = KBITLU(int(ZWAGON(iw0+jw,NCIFLG)), 6,1) ! niveau significatif de temperature
      ibnvx = KBITLU(int(ZWAGON(iw0+jw,NCIFLG)), 7,1) ! niveau de vent maximal
      ibtro = KBITLU(int(ZWAGON(iw0+jw,NCIFLG)), 8,1) ! niveau tropopause
      ibsur = KBITLU(int(ZWAGON(iw0+jw,NCIFLG)),10,1) ! niveau de surface
      ibpar = KBITLU(int(ZWAGON(iw0+jw,NCIFLG)),14,2) ! 0=A, 1=B, 2=C, 3=D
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
    irdfl=0
    if ((iotp /= NSCATT).and.(icodmes /= NPGPS)) then
      if (int(ZDATALOC(jobs,8)) == 11 ) then  ! airs
        ivpa  = 0
        if ( KBITLU(int(ZWAGON(iw0+jw,NCIFLG)),1,9) /= 2 ) ivpa=3    ! 1 pb sur 1 canal
        irdfl = KBITEC(irdfl,ivpa,19)     ! cq para. mesure  bits 4 et 5 -> 19 et 20
      else if (ZWAGON(iw0+jw,NCIFLG) /= RABSO) then
        ivcv  = 0
        ivpa  = 0
        if (KBITLU(int(ZWAGON(iw0+jw,NCIFLG)),1,2) == 2) ivcv=3 ! cq coor. verticale
        if (KBITLU(int(ZWAGON(iw0+jw,NCIFLG)),3,2) == 2) ivpa=3 ! cq parametre mesure
        irdfl = KBITEC(irdfl,ivcv,4)      ! cq coor. verticale  bits 4 et 5
        irdfl = KBITEC(irdfl,ivpa,19)     ! cq para. mesure  bits 4 et 5 -> 19 et 20
      endif
    endif
    ROBODY(iwagon,MDBRDFL) = irdfl    ! DATUM_RDBFLAG_t:rdbflag@body

! - I.2.3 - conversion altitude en pression si necessaire
!---------------------------------------------------------
    if ((icodmes /= NPGPS).and.(ZWAGON(iw0+jw,NCIFLG) /= RABSO)) then
      iflgz = KBITLU(int(ZWAGON(iw0+jw,NCIFLG)),13,1)
      if ( iflgz == 1 ) then
        ROBODY(iwagon,MDBRBVC) = 2.0_JPRB 
        if ( icodmes == NWPPCD )  ROBODY(iwagon,MDBPRL) = &
         & ROBODY(iwagon,MDBPRL) + ZENT(jobs,NCIALT)  
        zalt = ROBODY(iwagon,MDBPRL)
        if ( (iotp == NPILOT).and. &
           & (icodmes /= NWPPCD).and.(icodmes /= NEWPPCD)) then  
          zalt = zalt / RG
          ROBODY(iwagon,MDBPRL) = zalt
        endif
        iniv=1
        do jj=1,9
          if (zalt > RATMSZ(jj)) iniv=jj
        enddo
        zzdt = RDTDZ(iniv)
        zzdz = zalt - RATMSZ(iniv)
        if ( zzdt /= 0.0_JPRB ) then
          zpres = RATMSP(iniv) * &
           & (1.+zzdt*zzdz/RATMST(iniv))**(-RG/RD/zzdt)  
        else
          zpres = RATMSP(iniv) * &
           & exp(-RG/RD/RATMST(iniv)*zzdz)  
        endif
        ROBODY(iwagon,MDBPPP) = zpres
      endif
    endif

! - I.2.3 - codes liste noire (NCMFLG et NCMDSTA)
!---------------------------------------------------------
    idsta   = 0 ; iflg = 0
    idsta = KBITEC(idsta,IPACTIF(iovnm),1)
    idsta = KBITEC(idsta,IPPASSIF(iovnm),2)
    ilnlocw=-999 ; ilndiapw=ilndiap(iovnm)
    if(ilndiap(iovnm) > 0) call bator_saisielndiapw(ilndiap(iovnm),iwagon,ilndiapw)
    if (iotp /= NSATEM) then
      ivref=iovnm
    else
      ivref=int(ZDATALOC(jobs,8))
    endif
    vppp=ROBODY(iwagon,MDBPPP)
    if (iovnm == 162) vppp=ZWAGON(iw0+jw,NCIPRL) ! use press_rl for gps-ro
    if (int(ROBODY(iwagon,MDBVCO)) == 1) vppp=vppp/100.
    if(sum(iabs(itlnloc(:))) /= 0) call bator_saisielnlocw(itlnloc,ivref,jobs,vppp,ilnlocw)
    if ( (ilndiapw < 0).or.(ilnlocw == 0)) then
      idsta = KBITEC(idsta,1,4)
      iflg = KBITEC(iflg,1,20)
    endif
    if ((iotp == NSATEM).and.(int(ZDATALOC(jobs,8)) == 11)) then  ! airs
      if (int(ROBODY(iwagon,MDBRDFL)) /= 0) idsta = KBITEC(idsta,1,4)
    endif
    if ((icodmes == NPGPS).and.(int(ZDATALOC(jobs,5)) == 1)) idsta = KBITEC(idsta,1,4) ! gps sol
    ROBODY(iwagon,MDBFLG) = iflg       ! DATUM_FLAG_t:anflag@body
    ROBODY(iwagon,MDBDSTA) = idsta     ! STATUS_t:status@body

! - I.2.4 - Saisie des valeurs observees ou mesurees
!     mise a jour NCMESQN 
!=========================================================

! - 4.1 - Saisies des vents
!---------------------------------------------------------------

! - 4.1.a - Saisie d'un vent (conversion de DD et FF en u et v)
!---------------------------------------------------------------
    if ( (iovnm == NVNUMB(1)).or.(iovnm == NVNUMB(56).and.iotp /= NSCATT) ) then
      iwagon = iwagon + 1    ! dedoublement du wagon
      ROBODY(iwagon,MDBVCO:MDBTELID)  = ROBODY(iwagon-1,MDBVCO:MDBTELID)
      ROBODY(iwagon,MDBESQN) = iwagon
      ROBODY(iwagon-1,MDBVAR) = -ZWAGON(iw0+jw,NCIPRL) *     &! real8:obsvalue@body
       & sin(ZWAGON(iw0+jw,NCIVAR)*RADIANS)  
      ROBODY(iwagon,MDBVAR) = -ZWAGON(iw0+jw,NCIPRL) * &
       & cos(ZWAGON(iw0+jw,NCIVAR)*RADIANS)  
      ROBODY(iwagon-1,MDB_AUX_AT_BODY(1)) = ZWAGON(iw0+jw,NCIPRL)  ! ff
      ROBODY(iwagon,MDB_AUX_AT_BODY(1))   = ZWAGON(iw0+jw,NCIVAR)  ! dd
      ROBODY(iwagon,MDBVNM) = int(ZWAGON(iw0+jw,NCIVNM))+1        ! 1 -> 2, 56 -> 57
      if ( ZWAGON(iw0+jw,NCIFLG) /= RABSO ) then         ! adaptation NCMRBVC
        iflgp = 0; iflgz = 0
        iflgp = KBITLU(int(ZWAGON(iw0+jw,NCIFLG)),12,1)  ! Pascals
        iflgz = KBITLU(int(ZWAGON(iw0+jw,NCIFLG)),13,1)  ! Metres
        if (iflgp == 1) then
          ROBODY(iwagon-1:iwagon,MDBRBVC) = 1
        elseif (iflgz == 1) then
          ROBODY(iwagon-1:iwagon,MDBRBVC) = 2
        endif
      endif

! - 4.1.b - Saisie des composantes u et v des PROFILER
!----------------------------------------------------
    elseif ( iovnm == NVNUMB(2) ) then
      iwagon = iwagon + 1    ! dedoublement du wagon
      ROBODY(iwagon-1,MDBVNM) = NVNUMB(1)    ! wagon 1
      ROBODY(iwagon-1,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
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
      ROBODY(iwagon,MDBVAR)  = ZWAGON(iw0+jw,NCIPRL)
      call ddff(ROBODY(iwagon-1,MDBVAR),ROBODY(iwagon,MDBVAR),zdd,zff)
      ROBODY(iwagon-1,MDB_AUX_AT_BODY(1)) = zff
      ROBODY(iwagon,MDB_AUX_AT_BODY(1)) = zdd
      ROBODY(iwagon,MDBTELID) = ROBODY(iwagon-1,MDBTELID)  ! LEVEL_t:level@body   MDBTELID=MDBPILID
      ROBODY(iwagon,MDBRBVC) = ROBODY(iwagon-1,MDBRBVC)

! - 4.1.c - Saisie des vents scatt et calcul ddff 
!--------------------------------------------------------
    elseif ( (iovnm == NVNUMB(62)).or.(iovnm == NVNUMB(61)).or. &
       & (iovnm == NVNUMB(48)).or.(iovnm == NVNUMB(49))    .or. &
       & (iovnm == NVNUMB(56)).or.(iovnm == NVNUMB(57)) ) then
      ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
      ZDATAWAG(iwagon,3) = ZWAGON(iw0+jw,NCIPPP) ! MDBSCRES - invresid@scatt_body 
      if ( (iovnm == NVNUMB(61)).or.(ROBODY(iwagon,MDBVNM) == NVNUMB(57)) &
      &.and.ROBODY(iwagon-1,MDBVAR)/=RABSO.and.ROBODY(iwagon,MDBVAR)/=RABSO ) then
        call DDFF(ROBODY(iwagon-1,MDBVAR),ROBODY(iwagon,MDBVAR),zdd,zff)
        ROBODY(iwagon-1,MDB_AUX_AT_BODY(1)) = zff
        ROBODY(iwagon,MDB_AUX_AT_BODY(1)) = zdd
      endif

! - 4.1.d - Saisie des sigma0s scatt !ERS/ASCAT only
!--------------------------------------------------------
    elseif ( iovnm == NVNUMB(53) ) then
      ROBODY(iwagon,MDBVAR)   = ZWAGON(iw0+jw,NCIVAR) ! backscatter value (dB) (in LMKCMARPL(IFS) db-->watt)
      ZDATAWAG(iwagon,4) = ZWAGON(iw0+jw, 3) ! MDB_MPC_AT_SCATT_BODY - mpc
      ZDATAWAG(iwagon,5) = ZWAGON(iw0+jw, 6) ! MDBSCBAA - azimuth (deg) (in LMKCMARPL(IFS) deg-->rad)
      ZDATAWAG(iwagon,6) = ZWAGON(iw0+jw, 7) ! MDBSCBIA - incidence (deg) (idem ci-dessus)
      ZDATAWAG(iwagon,7) = ZWAGON(iw0+jw, 8) ! MDBSCKP  - Kp noise value (%)
      ZDATAWAG(iwagon,8) = ZWAGON(iw0+jw, 9) ! MDBSCKPQ - kp_qf
      ZDATAWAG(iwagon,9) = ZWAGON(iw0+jw,10) ! MDBSCS0Q - sigma0_qf
      ZDATAWAG(iwagon,10) = ZWAGON(iw0+jw,11) ! MDBSCLFR - land_fraction

! - 4.1.e - Saisie de la partie Soil Moisture !ASCAT only
!---------------------------------------------------------
    elseif ( iovnm == NVNUMB(89) ) then
      ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR) ! soil moisture
      ZDATAWAG(iwagon,11)   = ZWAGON(iw0+jw,12)     ! MDBSCSMS - soilmoist_sd@scatt_body
!devrait etre supprime au CEP - Pas utilise - A confirmer par equipe surface ici et la-bas ?     
!     ZDATAWAG(iwagon,?)   = ZWAGON(iw0+jw,??)     ! MDBSCSM  - sigma0_sm@scatt_body (dB)
      ZDATAWAG(iwagon,12)   = ZWAGON(iw0+jw,13)     ! MDBSCSMC - soilmoist_cf@scatt_body
      ZDATAWAG(iwagon,13)   = ZWAGON(iw0+jw,14)     ! MDBSCSMP - soilmoist_pf@scatt_body

! - 4.2 - Saisie d'une humidite (passage de pourcents a l'intervalle 0,1)
!----------------------------------------------------
    elseif ((iovnm == NVNUMB(5)).or.(iovnm == NVNUMB(7)).or.  &
       & (iovnm == NVNUMB(58)) ) then  
      ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR) * 0.01_JPRB
      if ((iovnm == NVNUMB(5)).and.(iotp == NRADAR)) then
          ROBODY(iwagon,MDBPRL) = RABSO
          ROBODY(iwagon,MDBPPP) = ZWAGON(iw0+jw,NCIPRL)
          ROBODY(iwagon,MDB_AUX_AT_BODY(1)) = ZWAGON(iw0+jw,6) ! attenuation du pixel
          ROBODY(iwagon,MDB_AUX_AT_BODY(2)) = ZWAGON(iw0+jw,7) ! flag statique echos fixes
          ZDATAWAG(iwagon,3) = ZWAGON(iw0+jw,8) ! flgdyn
          ZDATAWAG(iwagon,4) = ZWAGON(iw0+jw,9) ! distance
          ZDATAWAG(iwagon,5) = ZWAGON(iw0+jw,2) ! elevation
          ZDATAWAG(iwagon,6) = ZWAGON(iw0+jw,10) ! polarisation
          ZDATAWAG(iwagon,7) = ZWAGON(iw0+jw,11) ! anaprop
          ZDATAWAG(iwagon,8) = ZWAGON(iw0+jw,12) ! time
          ZDATAWAG(iwagon,9) = ZWAGON(iw0+jw,5)  ! Azimuth
      endif

! - 4.3 - Saisie d'une humidite specifique
!----------------------------------------------------
    elseif ( iovnm == NVNUMB(63) ) then
      ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
      ZDATAWAG(iwagon,3) = ZWAGON(iw0+jw,NCIPRL)

! - 4.4 - Saisie de temperature de brillance
!----------------------------------------------------
    elseif ( iovnm == NVNUMB(50) ) then
      ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
!x      ROBODY(iwagon,MDBRBVC) = 3

! - 4.5 - Saisie de temperature virtuelle (conversion en epaisseur)
!----------------------------------------------------
    elseif ( iovnm == NVNUMB(67) ) then
      ROBODY(iwagon,MDBVNM) = NVNUMB(4)
      ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)
      ROBODY(iwagon,MDBVAR) = RCOEF * ZWAGON(iw0+jw,NCIVAR) * &
       & log10(ROBODY(iwagon,MDBPRL)/ROBODY(iwagon,MDBPPP)) * RG  

! - 4.6 - Saisie des precipitations (passage de mm en kg/m2/s)
!  (duree stockee dans NCMPRL)
!----------------------------------------------------
    elseif ( iovnm == NVNUMB(34) ) then
      ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)
      ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR) / ROBODY(iwagon,MDBPRL)

! - 4.7 - Saisie de la neige (passage de  m en kg.m-2 avec d = 100 kg.m-3)
!----------------------------------------------------
    elseif ( iovnm == NVNUMB(46) ) then
      if ( ZWAGON(iw0+jw,NCIPRL) /= RABSO )  &
       & ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)  
      ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR) * 100._JPRB

! - 4.8 - Saisie VAR + PRL        
!----------------------------------------------------
    elseif ( iovnm == NVNUMB(4) ) then  ! epaisseur de couche (pour les SATEM)
      ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
      ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)
    elseif ( iovnm == NVNUMB(6) ) then  ! contenus en eau precipitable
      ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
      ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)

! - 4.9 - Saisie radar
!----------------------------------------------------
    elseif ( iovnm == NVNUMB(74) .or. iovnm == NVNUMB(93) ) then   
      ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
      ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)
      ROBODY(iwagon,MDBPPP) = RABSO
      ROBODY(iwagon,MDB_AUX_AT_BODY(1)) = ZWAGON(iw0+jw,6) ! attenuation du pixel
      ROBODY(iwagon,MDB_AUX_AT_BODY(2)) = ZWAGON(iw0+jw,7) ! flag statique echos fixes
      ZDATAWAG(iwagon,3) = ZWAGON(iw0+jw,8) ! flgdyn
      ZDATAWAG(iwagon,4) = ZWAGON(iw0+jw,9) ! distance
      ZDATAWAG(iwagon,5) = ZWAGON(iw0+jw,2) ! elevation
      ZDATAWAG(iwagon,6) = ZWAGON(iw0+jw,10) ! polarisation
      ZDATAWAG(iwagon,7) = ZWAGON(iw0+jw,11) ! anaprop
      ZDATAWAG(iwagon,8) = ZWAGON(iw0+jw,12) ! time
      ZDATAWAG(iwagon,9) = ZWAGON(iw0+jw,5)  ! Azimuth

! - 4.10 - Saisie VAR 
!----------------------------------------------------
    elseif ( iovnm == NVNUMB(3) ) then    ! geopotentiel
      ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
    elseif ((iovnm == NVNUMB(8)).or.(iovnm == NVNUMB(9)).or.   &! temperature
       & (iovnm == NVNUMB(10)).or.(iovnm == NVNUMB(11)).or.    &
       & (iovnm == NVNUMB(12)) ) then  
      ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
    elseif ( iovnm == NVNUMB(45) ) then  ! nebulosites
      ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
    elseif ( iovnm == NVNUMB(68) ) then  ! ozone
      ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)

! - 4.11 - ground-based GPS
!----------------------------------------------------
    elseif ( iovnm == NVNUMB(75) ) then ! ground-based GPS
      ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR) ! ZTD observation
      ROBODY(iwagon,MDBASO) = ZWAGON(iw0+jw,NCIPPP) ! integration time
      IF (ZWAGON(iw0+jw,NCIPRL) .GE. 1.E-6_JPRB .AND. &
        & ZWAGON(iw0+jw,NCIPRL) .LE. 1._JPRB) THEN
        ZDATAWAG(iwagon,3) = ZWAGON(iw0+jw,NCIPRL)    ! save ZTD error for l8r
      ELSE
        ZDATAWAG(iwagon,3) = 0.010_JPRB               ! set ZTD error to 10mm
      ENDIF
      if (ZDATALOC(jobs,5) == 0) ROBODY(iwagon,MDBTORB) = ZWAGON(iw0+jw,NCIFLG)/1000000.

! - 4.12 - gps radio occultation
!----------------------------------------------------
    elseif ( iovnm == NVNUMB(76) ) then ! gpsro
      ROBODY(iwagon,MDBPPP) = ZWAGON(iw0+jw,NCIPPP) !2 impact parameter
      ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL) !3 height above geoid
      ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR) !4 observation (bending angle)
      ROBODY(iwagon,MDB_AUX_AT_BODY(1)) = ZWAGON(iw0+jw,6) !6 dN/dz in m-1
      ROBODY(iwagon,MDB_AUX_AT_BODY(2)) = ZWAGON(iw0+jw,7) !7 refractivity
      ROBODY(iwagon,MDBTBV) = ZWAGON(iw0+jw,8) !8 temperature
      ROBODY(iwagon,MDBTBVAD) = ZWAGON(iw0+jw,9) !9 geop. hgt

! - 4.13 - Autre parametre
!----------------------------------------------------
    else
      ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
      ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)
      write (BATOUT,401) int(ZENT(jobs,NCIOTP)),jobs,iovnm
    endif
  enddo boucle_wagon_body
  iw0 = iw0 + inlv  

enddo boucle_obs_body
kw0=iw0  ! sans decompte des vents

do jw = 1,INBWAG ! ex table "update"
  ROBODY(jw,MDBOMN) = RABSO
  ROBODY(jw,MDBOMF) = RABSO
  ROBODY(jw,MDBFGC1) = RABSO
  ROBODY(jw,MDBFGC2) = RABSO
  ZDATAWAG(jw,1) = ROBODY(jw,MDBVNM)
  ZDATAWAG(jw,2) = ROBODY(jw,MDBPPP) ! pour paob, satob, temp, pilot - initialisation MDBOER
enddo

call putatdb('@BODY',-1,info,2)  

! table SCATT_BODY
!================================
inlv=0
do j=1,ITNBOPO(kpool)
  jobs = iobs0 + j
  iotp = int(ZENT(jobs,NCIOTP))
  if (iotp == NSCATT) inlv = inlv + int(ZDATALOC(jobs,1))
enddo
if (inlv > 0) then
  info(1) = inlv
  info(2) = NUMPOOL
  info(3) = NSCATT
  call getatdb('@SATBODY',-1,info,3)  ! allocate SATBODY
  if(mctx_debug_proc > 0) write(BATOUT,*) 'SATBODY-scatt : SATBODY(',info(1),',',ubound(SATBODY,2),')'
  iwagon=0 ; jw0=0
  SATBODY(:,:)=0 
  boucle_body_scatt : do j=1,ITNBOPO(kpool)
    jobs=iobs0+j
    iotp = int(ZENT(jobs,NCIOTP))
    inlv=int(ZDATALOC(jobs,1))
    if (iotp == NSCATT) then
      do jw=1,inlv
        iwagon=iwagon+1
!x	if ((ZDATAWAG(jw0+jw,1) == NVNUMB(61)).or.(ZDATAWAG(jw0+jw,1) == NVNUMB(62))) then
          SATBODY(iwagon,MDBSCRES)  = ZDATAWAG(jw0+jw, 3)  ! invresid@scatt_body
!x        elseif (ZDATAWAG(jw0+jw,1) == NVNUMB(53)) then
          SATBODY(iwagon,MDB_MPC_AT_SCATT_BODY) = ZDATAWAG(jw0+jw,4)  ! mpc@scatt_body
          SATBODY(iwagon,MDBSCBAA)  = ZDATAWAG(jw0+jw,5)  ! azimuth@scatt_body
          SATBODY(iwagon,MDBSCBIA)  = ZDATAWAG(jw0+jw,6)  ! incidence@scatt_body
          SATBODY(iwagon,MDBSCKP)   = ZDATAWAG(jw0+jw,7)  ! kp@scatt_body
          SATBODY(iwagon,MDBSCKPQ)  = ZDATAWAG(jw0+jw,8)  ! kp_qf@scatt_body
          SATBODY(iwagon,MDBSCS0Q)  = ZDATAWAG(jw0+jw,9)  ! sigma0_qf@scatt_body
          SATBODY(iwagon,MDBSCLFR)  = ZDATAWAG(jw0+jw,10)  ! land_fraction@scatt_body
!x        elseif (ZDATAWAG(jw0+jw,1) == NVNUMB(89)) then
          SATBODY(iwagon,MDBSCSMS)  = ZDATAWAG(jw0+jw,11)  ! soilmoist_sd@scatt_body
  !       SATBODY(iwagon,MDBSCSM)   = ZDATAWAG(jw0+jw,??)  ! sigma0_sm@scatt_body (dB)
          SATBODY(iwagon,MDBSCSMC)  = ZDATAWAG(jw0+jw,12)  ! soilmoist_cf@scatt_body
          SATBODY(iwagon,MDBSCSMP)  = ZDATAWAG(jw0+jw,13)  ! soilmoist_pf@scatt_body        
!x        endif
      enddo
    endif
    jw0=jw0+inlv
  enddo boucle_body_scatt
  call putatdb('@SATBODY',-1,info,3)
endif

! tables RADAR_BODY
!================================
inlv=0
do j=1,ITNBOPO(kpool)
  jobs = iobs0 + j
  iotp = int(ZENT(jobs,NCIOTP))
  if (iotp == NRADAR) inlv = inlv + int(ZDATALOC(jobs,1))
enddo
if (inlv > 0) then
  info(1) = inlv
  info(2) = NUMPOOL
  info(3) = 1*100 + NRADAR
  call getatdb('@SATBODY',-1,info,3)  ! allocate SATBODY
  if(mctx_debug_proc > 0) write(BATOUT,*) 'SATBODY-radar : SATBODY(',ubound(SATBODY,1)-1,',',ubound(SATBODY,2),')'
  iwagon=0; jw0=0
  SATBODY(:,:)=0 
  boucle_body_radar : do j=1,ITNBOPO(kpool)
    jobs=iobs0+j
    iotp = int(ZENT(jobs,NCIOTP))
    inlv=int(ZDATALOC(jobs,1))
    if (iotp == NRADAR) then
      do jw=1,inlv
        iwagon=iwagon+1
        SATBODY(iwagon,MDB_FLGDYN_AT_RADAR_BODY) = ZDATAWAG(jw0+jw,3)  
        SATBODY(iwagon,MDB_DISTANCE_AT_RADAR_BODY) = ZDATAWAG(jw0+jw,4)  
        SATBODY(iwagon,MDB_ELEVATION_AT_RADAR_BODY) = ZDATAWAG(jw0+jw,5)  
        SATBODY(iwagon,MDB_POLARISATION_AT_RADAR_BODY) = ZDATAWAG(jw0+jw,6)  
        SATBODY(iwagon,MDB_ANAPROP_AT_RADAR_BODY) = ZDATAWAG(jw0+jw,7)  
        SATBODY(iwagon,MDB_TIME_AT_RADAR_BODY) = ZDATAWAG(jw0+jw,8)  
        SATBODY(iwagon,MDB_AZIMUTH_AT_RADAR_BODY) = ZDATAWAG(jw0+jw,9) 
      enddo
    endif
    jw0=jw0+inlv
  enddo boucle_body_radar
  call putatdb('@SATBODY',-1,info,3)
endif

! tables ATOVS_BODY
!================================
inlv=0
do j=1,ITNBOPO(kpool)
  jobs = iobs0 + j
  iotp = int(ZENT(jobs,NCIOTP))
  if (iotp == NSATEM) inlv = inlv + int(ZDATALOC(jobs,1))
enddo
if (inlv > 0) then
  info(1) = inlv
  info(2) = NUMPOOL
  info(3) = NGTHRB*100 + NSATEM
  call getatdb('@SATBODY',-1,info,3)  ! allocate SATBODY
  if(mctx_debug_proc > 0) write(BATOUT,*) 'SATBODY-atovs : SATBODY(',ubound(SATBODY,1)-1,',',ubound(SATBODY,2),')'
  SATBODY(:,:)=0 
  call putatdb('@SATBODY',-1,info,3)
endif

IF (LHOOK) CALL DR_HOOK('BATOR_ECRBODY',1,ZHOOK_HANDLE)
RETURN

!---------- Formats d'impressions -----------------------------
401 format(' Type d''obs. : ',I2,'   obs. numero ',I5, &
 & '   code parametre : ',I3)  

END SUBROUTINE bator_ecrbody

!======================================================================

SUBROUTINE bator_ecrerrstat(kpool)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000

!  arguments
!-------------------------------------------------------------

USE YOMVNMB, ONLY : NVNUMB
USE YOMCST, ONLY : RD, RG
implicit none
#include "bator_fonction.h"

INTEGER(KIND=JPIM), INTENT(IN)  :: kpool
INTEGER(KIND=JPIM) :: jobs, jw, j, jj, iotp, ioch, icodmes
INTEGER(KIND=JPIM) :: iovnm, inivo, istp, inumsat , iobs0, iwagon
INTEGER(KIND=JPIM) :: info(2)
REAL(KIND=JPRB) :: zpress
REAL(KIND=JPRB) :: zouave(JPNVS-1),zlogp(JPNVS)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

! - 1 - initialisations
!-------------------------------------------------- 
IF (LHOOK) CALL DR_HOOK('BATOR_ECRERRSTAT',0,ZHOOK_HANDLE)

do jj=1,JPNVS
  zlogp(jj) = log( REF_STAT(jj,1) )
enddo
do jj=1,JPNVS-1
  zouave(jj) =  1. / ( zlogp(jj) - zlogp(jj+1) )
enddo

! - 2 - initialisation table ERRSTAT
!-----------------------------------------
info(1)=INBWAG    ! nb total de wagons  
info(2) = NUMPOOL
call getatdb('@ERRSTAT',-1,info,2)  ! allocate ROBODY
if(mctx_debug_proc > 0) write(BATOUT,*) 'ERRSTAT : ROBODY(',info(1),',',ubound(ROBODY,2),')'

! - 3 - init RER,PER defaut et FOE/OER vnumb(63)
!-------------------------------------------------
ROBODY(1:INBWAG,MDBFOE) = RABSO 
ROBODY(1:INBWAG,MDBOER) = RABSO 
ROBODY(1:INBWAG,MDBFGE) = RABSO 
ROBODY(1:INBWAG,MDBRER) = 0.0_JPRB    ! pk9real:repres_error@errstat
ROBODY(1:INBWAG,MDBPER) = 0.0_JPRB    ! pk9real:pers_error@errstat

! - 4 - sigmao
!-------------------------------------------------- 
iwagon=0
iobs0=int(sum(ITNBOPO(0:kpool-1)))
boucle_obs : do j=1,ITNBOPO(kpool)
  jobs = iobs0 + j
  ioch = int(ZENT(jobs,NCIOCH))
  iotp = int(ZENT(jobs,NCIOTP))
  icodmes = mod(ioch,1000)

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
  elseif (iotp == NSYNOP) then
    if ((icodmes == NSHSCD).or.(icodmes == NABSCD).or. &
     & (icodmes == NSHRED).or.(icodmes == NATSHS)) istp=2  
  endif 
 
  boucle_wagon : do jw=1,int(ZDATALOC(jobs,1))
    iwagon=iwagon+1
    iovnm = int(ZDATAWAG(iwagon,1))
 
! saisie des ecarts-type d'erreur de representativite et de persistance
!......................................................................

! saisie de l'ecart-type d'erreur d'obs. final
!......................................................................
    ROBODY(iwagon,MDBFOE) = ROBODY(iwagon,MDBOER) ! valeur par defaut
    if (iovnm == NVNUMB(63)) then    ! humidite relative  synop/temp
      ROBODY(iwagon,MDBOER) = ZDATAWAG(iwagon,3)   ! pk9real:obs_error@errstat
      ROBODY(iwagon,MDBFOE) = ZDATAWAG(iwagon,3)   ! pk9real:final_obs_error@errstat
      cycle boucle_wagon
    endif
! GROUND-BASED GPS
    if (iovnm == NVNUMB(75)) then
      ROBODY(iwagon,MDBOER) = ZDATAWAG(iwagon,3)
      ROBODY(iwagon,MDBFOE) = ROBODY(iwagon,MDBOER)
      cycle boucle_wagon
    endif
! NSCATT
    if (iotp == NSCATT) then                 
      ROBODY(iwagon,MDBOER) = 2.0_JPRB
      ROBODY(iwagon,MDBFOE) = ROBODY(iwagon,MDBOER)
      cycle boucle_wagon
! PAOB
    elseif (iotp == NPAOB) then
      ROBODY(iwagon,MDBOER) = ECTERO(iotp,istp,iovnm,1)
      do jj=4,2,-1
        if ( ZDATAWAG(iwagon,2) < PRPAOB(jj-1) ) then
          ROBODY(iwagon,MDBOER) = ECTERO(iotp,istp,iovnm,jj)
          exit 
        endif
      enddo
! AIREP, SATOB, TEMP, PILOT
    elseif ((iotp == NAIREP).or.(iotp == NSATOB).or. &
       & (iotp == NTEMP).or.(iotp == NPILOT)) then  
      zpress = ZDATAWAG(iwagon,2)
      inivo = 0
      do jj=JPNVS-1,1,-1 ! recherche du niveau de pression idoine
        if (zpress > REF_STAT(jj+1,1) ) inivo = jj
      enddo
      if (inivo == 0) then
        ROBODY(iwagon,MDBOER) = ECTERO(iotp,istp,iovnm,jpnvs)
      else
        ROBODY(iwagon,MDBOER) = zouave(inivo) * (   &
         & (zlogp(inivo)-log(zpress))*ECTERO(iotp,istp,iovnm,inivo+1) + &
         & (log(zpress)-zlogp(inivo+1))*ECTERO(iotp,istp,iovnm,inivo) )  
      endif
! DOPPLER WIND
    elseif ((iotp == NRADAR).and.(iovnm == NVNUMB(93))) then
      ROBODY(iwagon,MDBOER) = 2._JPRB/250000._JPRB*ZDATAWAG(iwagon,4) + 1._JPRB
! RADAR RETRIEVAL RELATIVE HUMIDITY
    elseif ((iotp == NRADAR).and.(iovnm == NVNUMB(5))) then
!      ROBODY(iwagon,MDBOER) = 0.2_JPRB
      ROBODY(iwagon,MDBOER) = 0.25_JPRB*ZDATAWAG(iwagon,4)/160000._JPRB + 0.15_JPRB
! autres cas
    else
      ROBODY(iwagon,MDBOER) = ECTERO(iotp,istp,iovnm,1)
    endif

    ROBODY(iwagon,MDBFOE) = ROBODY(iwagon,MDBOER)

  enddo boucle_wagon
enddo boucle_obs

call putatdb('@ERRSTAT',-1,info,2) 

IF (LHOOK) CALL DR_HOOK('BATOR_ECRERRSTAT',1,ZHOOK_HANDLE)
RETURN
END SUBROUTINE bator_ecrerrstat

!=======================================================================

SUBROUTINE bator_ecrgene(kpool)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000

!  arguments
!-------------------------------------------------------------

USE BATOR_INIT_MOD
USE YOMCMDDR, ONLY : NCD1OT, NCD1OD, NCD1TO, NCD1NUP, NCD1TSL_NUMSLOTS, &
 & NCD1SOH, NCD11DL, NCD11DV, NCD11DS, NCD11DLS, NCD11DVS, NCD11DSS, &
 & NLENCD1, NLENCD2, NCD1NL, NCD1LN, NCD2LND, NCD1TSL_INIT_DATE, &
 & NCD1TSL_INIT_TIME, NCD1TSL_END_DATE, NCD1TSL_END_TIME, NCD1TSL_WORDS, &
 & NCD1TSL_TIMESLOT_NO, NCD1DR, NTSL_STEPSIZE
implicit none

INTEGER(KIND=JPIM), INTENT(IN)  :: kpool
INTEGER(KIND=JPIM) :: j, icd1soh, ioffset, nbarg, iargc
INTEGER(KIND=JPIM) :: info(2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER*8 :: nomexpr

#include "openmp_obs.h"
IF (LHOOK) CALL DR_HOOK('BATOR_ECRGENE',0,ZHOOK_HANDLE)

! - 1 - table DESC
!-----------------------------------------
nbarg=iargc()
nomexpr=""
if (nbarg > 0) call getarg(1,nomexpr)
info(1) = 1
info(2) = NUMPOOL
call getatdb('@DESC',-1,info,2)  ! allocate ROBDDR
ROBHDR(1,MDB_EXPVER_AT_DESC) = TRANSFER(nomexpr,ROBHDR(1,MDB_EXPVER_AT_DESC)) 
call putatdb('@DESC',-1,info,2) 

! - 2 - table DDRS
!-----------------------------------------
info(1) = NLENCD1 + NLENCD2
info(2) = NUMPOOL
call getatdb('@DDRS',-1,info,2)  ! allocate ROBDDR
if(mctx_debug_proc > 0) write(BATOUT,*) 'DDRS : ROBDDR(',info(1),',',ubound(ROBDDR,2),')'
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
ROBDDR(NCD1NUP,MDB_BULKDATA_AT_DDRS) = -1
ROBDDR(NCD1DR,MDB_BULKDATA_AT_DDRS) = ITNBOPO(kpool)
ROBDDR(NCD1TO,MDB_BULKDATA_AT_DDRS) = ITNBOPO(kpool)
ROBDDR(NCD11DL ,MDB_BULKDATA_AT_DDRS) = NO1DVLV
ROBDDR(NCD11DV ,MDB_BULKDATA_AT_DDRS) = NO1DVVA
ROBDDR(NCD11DS ,MDB_BULKDATA_AT_DDRS) = NO1DVSLV
ROBDDR(NCD11DLS,MDB_BULKDATA_AT_DDRS) = NO1DVLVS
ROBDDR(NCD11DVS,MDB_BULKDATA_AT_DDRS) = NO1DVVAS
ROBDDR(NCD11DSS,MDB_BULKDATA_AT_DDRS) = NO1DSLVS
call bator_initsoh(icd1soh)
ROBDDR(NCD1LN  ,MDB_BULKDATA_AT_DDRS) = NLENCD1
ROBDDR(NCD1NL  ,MDB_BULKDATA_AT_DDRS) = NLENCD2
ROBDDR(NCD1SOH ,MDB_BULKDATA_AT_DDRS) = icd1soh
ROBDDR(NLENCD1+NCD2LND,MDB_BULKDATA_AT_DDRS) = 0
if (INBSLOT > 0) then
  ROBDDR(NCD1TSL_NUMSLOTS ,MDB_BULKDATA_AT_DDRS) = INBSLOT  
  ROBDDR(NCD1TSL_WORDS ,MDB_BULKDATA_AT_DDRS) = NTSL_STEPSIZE ! init cep
  ROBDDR(NCD1TSL_INIT_DATE ,MDB_BULKDATA_AT_DDRS) = IT_DATE_SLOT(0,1)
  ROBDDR(NCD1TSL_INIT_TIME ,MDB_BULKDATA_AT_DDRS) = IT_DATE_SLOT(0,2)
  ioffset=ROBDDR(NCD1TSL_WORDS ,MDB_BULKDATA_AT_DDRS)
  do j=1, INBSLOT
    ROBDDR(NCD1TSL_TIMESLOT_NO+ioffset*(j-1) ,MDB_BULKDATA_AT_DDRS) = j
    ROBDDR(NCD1TSL_END_DATE+ioffset*(j-1) ,MDB_BULKDATA_AT_DDRS) = IT_DATE_SLOT(j,1)
    ROBDDR(NCD1TSL_END_TIME+ioffset*(j-1) ,MDB_BULKDATA_AT_DDRS) = IT_DATE_SLOT(j,2)
  enddo
endif
call putatdb('@DDRS',-1,info,2) 

IF (LHOOK) CALL DR_HOOK('BATOR_ECRGENE',1,ZHOOK_HANDLE)
RETURN
END SUBROUTINE bator_ecrgene

END MODULE BATOR_ECRITURES_MOD
!=======================================================================
