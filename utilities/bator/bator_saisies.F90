!=============================================================
!  D. Puech   CNRM/GMAP/AAD    01/2000

!  Sous-programmes 
!     bator_saisieloco   
!     bator_saisiewagons
!     bator_saisiesigmao
!     bator_saisieddr
!     bator_saisielndiap, bator_saisielndiapw
!     bator_saisielnloc, bator_saisielnlocw
!=============================================================

SUBROUTINE bator_saisieloco

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000

!   ZDATALOC : (jobs,i)
!       2 : ioch
!       3 : iotp
!       4 : itermer
!       5-6 : date, heure
!      11-21 : partie optionnelle loco des tovs
!-------------------------------------------------------------
! Modifications  ODB
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE
USE YOMCOCTP, ONLY : NGTHR1, NGTHR2, NGTHRB, NSYNOP, NAIREP, NSATOB, &
 & NDRIBU, NTEMP, NPILOT, NSATEM, NSTB87, NTYPHO, NSCATT  
implicit none
#include "bator_fonction.h"

INTEGER(KIND=JPIM) :: jobs, jw, inlv
INTEGER(KIND=JPIM) :: iotp, ioch, icodmes, itypspe, itermer, isstyp, idivers
INTEGER(KIND=JPIM) :: ioadw, ioadwb
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! - 1 - caracteristique de l'obs NCMOCH
!=========================================================

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELOCO',0,ZHOOK_HANDLE)
do jobs=1,INBOBS
  iotp    = int(ZOBIN(IADRO(jobs)+NCIOTP))
  ioch    = 0
  icodmes = mod( int(ZOBIN(IADRO(jobs)+NCIOCH)) , 1000 )
  itypspe = mod( int(ZOBIN(IADRO(jobs)+NCIOCH))/1000 , 1000 )
  idivers = int(ZOBIN(IADRO(jobs)+NCIOCH))/1000000

  ioch    = KBITEC(ioch,icodmes,1)

  if ( (iotp == NSYNOP).or.(iotp == NDRIBU).or.(iotp == NTEMP).or. &
     & (iotp == NPILOT) ) then  
    ioch = KBITEC(ioch,itypspe,11)                ! type station
    ioch = KBITEC(ioch,int(ZDATALOC(jobs,6)),21)
  elseif (iotp == NAIREP ) then
    ioch = KBITEC(ioch,mod(itypspe,10),11)  ! systeme de navigation
!x      ioch = KBITEC(ioch,(itypspe/10),16)     ! phase de vol
    ioch = KBITEC(ioch,(itypspe/10),21)     ! phase de vol
  elseif (iotp == NSATOB ) then
    ioch = KBITEC(ioch,itypspe,11)            ! code producteur
    ioch = KBITEC(ioch,mod(idivers,10),21)    ! methode de calcul des vents
    isstyp  = idivers/10                      ! sous-type de message
  elseif (iotp == NSATEM ) then
    if (icodmes /= NGTHRB) then
      ioch = KBITEC(ioch,mod(itypspe,10),11)        ! couverture nuageuse
      ioch = KBITEC(ioch,mod((itypspe/10),10),21)   ! technique d'inversion
      itermer = itypspe/100
      ioch = KBITEC(ioch,itermer,27)                ! indicateur terre/mer
    else
      ioch = KBITEC(ioch,itypspe,11)     ! code producteur
    endif
  elseif ( icodmes == NTYPHO) then     ! (paob)
    ioch = KBITEC(ioch,itypspe,11)     ! code producteur
  endif
  ZDATALOC(jobs,2) = ioch
  ZDATALOC(jobs,3) = iotp
  ZDATALOC(jobs,4) = itermer
  ZDATALOC(jobs,7) = isstyp   ! sous-type de message - geowind
enddo

! - 2 - saisie de la partie optionnelle de la loco
!==================================================================

boucle_obs : do jobs=1,INBOBS
  iotp = int(ZOBIN(IADRO(jobs)+NCIOTP))
  icodmes = mod( int(ZOBIN(IADRO(jobs)+NCIOCH)) , 1000 )

! - 3.1 - tovs/atovs - donnees preprocessees
!---------------------------------------------
  if ( (icodmes == NGTHR1).or.(icodmes == NGTHR2) ) then
    inlv = int(ZOBIN(IADRO(jobs)+NCINLV))
    ioadw = IADRO(jobs) + NCILET
    ZDATALOC(jobs,11) = ZOBIN(ioadw+NCIPPP)          ! ncmsoe
    if(ZOBIN(ioadw+NCIPRL) /= RABSI)                &! ncmchu
     & ZDATALOC(jobs,12) = ZOBIN(ioadw+NCIPRL)  
    ZDATALOC(jobs,13) = ZOBIN(ioadw+NCIVAR)          ! ncmdpt
    ZDATALOC(jobs,14) = int(ZOBIN(ioadw+NCIFLG))     ! ncmslc
    ioadw = IADRO(jobs) + NCILET + NCILBO
    if(ZOBIN(ioadw+NCIPPP) /= RABSI)                &! ncmozo
     & ZDATALOC(jobs,15) = ZOBIN(ioadw+NCIPPP)  
    if(ZOBIN(ioadw+NCIPRL) /= RABSI)                &! ncmpp1
     & ZDATALOC(jobs,16) = ZOBIN(ioadw+NCIPRL)  
    ZDATALOC(jobs,17) = ZOBIN(ioadw+NCIVAR)          ! ncmclc
    ZDATALOC(jobs,18) = int(ZOBIN(ioadw+NCIFLG))     ! ncmlsq
    ioadw = IADRO(jobs) + NCILET + 2*NCILBO
    ZDATALOC(jobs,19) = ZOBIN(ioadw+NCIPPP) ! tovs=ncmhls  atovs=ncmvs4 zenith
    ZDATALOC(jobs,20) = ZOBIN(ioadw+NCIPRL) ! ncmskt
    ZDATALOC(jobs,21) = ZOBIN(ioadw+NCIVAR) ! ncmpp2

!  suppression des 3 premiers wagons d'information auxiliaire
    do jw=4,inlv
      ioadwb = IADRO(jobs) + NCILET + (jw-4)*NCILBO 
      ioadw  = ioadwb + 3*NCILBO
      ZOBIN(ioadwb+NCIVNM) = int(ZOBIN(ioadw+NCIVNM))
      ZOBIN(ioadwb+NCIPPP) = ZOBIN(ioadw+NCIPPP)
      ZOBIN(ioadwb+NCIPRL) = ZOBIN(ioadw+NCIPRL)
      ZOBIN(ioadwb+NCIVAR) = ZOBIN(ioadw+NCIVAR)
      ZOBIN(ioadwb+NCIFLG) = int(ZOBIN(ioadw+NCIFLG))
    enddo
    ZOBIN(IADRO(jobs)+NCINLV) = inlv - 3
    
! - 3.2 - atovs - donnees brutes
!---------------------------------------------
  elseif (icodmes == NGTHRB) then
    inlv = int(ZOBIN(IADRO(jobs)+NCINLV))
    ioadw = IADRO(jobs) + NCILET
    select case (CLSID(jobs)(6:8))
    case default
      ZDATALOC(jobs,11) = ZOBIN(ioadw+NCIPPP)    ! ncmssia - sensor@hdr
      ZDATALOC(jobs,12) = ZOBIN(ioadw+NCIPRL)    ! ncmscla - scanline@atovs
      ZDATALOC(jobs,13) = ZOBIN(ioadw+NCIVAR)    ! ncmfova - fov@atovs
      ioadw = IADRO(jobs) + NCILET + NCILBO
      ZDATALOC(jobs,14) = ZOBIN(ioadw+NCIPPP)    ! ncmstha - station_height@atovs
      ZDATALOC(jobs,15) = ZOBIN(ioadw+NCIPRL)    ! ncmsaza - zenith@atovs
      ZDATALOC(jobs,16) = ZOBIN(ioadw+NCIVAR)    ! ncmsaba - bearing_azimuth@atovs
      ioadw = IADRO(jobs) + NCILET + 2*NCILBO
      ZDATALOC(jobs,17) = ZOBIN(ioadw+NCIPPP)    ! ncmsoza - solar_zenith
      ZDATALOC(jobs,18) = ZOBIN(ioadw+NCIPRL)    ! ncmsoba - solar_azimuth
    case ('784')  ! airs
      ZDATALOC(jobs,11) = 11                     ! ncmssia - sensor@hdr
      ZDATALOC(jobs,19) = ZOBIN(ioadw+NCIPPP)    ! mdbrev2 - event2@hdr   xx provisoire xx
      ZDATALOC(jobs,20) = ZOBIN(ioadw+NCIPRL)    ! mdb* - subtype@hdr  xx provisoire xx
      ZDATALOC(jobs,12) = ZOBIN(ioadw+NCIVAR)    ! mdbscla - scanline@atovs
      ZDATALOC(jobs,21) = ZOBIN(ioadw+NCIFLG)    ! mdbbox - sortbox@hdr  xx provisoire xx
      ioadw = IADRO(jobs) + NCILET + NCILBO
      ZDATALOC(jobs,14) = ZOBIN(ioadw+NCIPPP)    ! mdbstha - station_height@atovs
      ZDATALOC(jobs,17) = ZOBIN(ioadw+NCIPRL)    ! mdbsoza - solar_zenith@atovs
      ZDATALOC(jobs,18) = ZOBIN(ioadw+NCIVAR)    ! mdbsoba - solar_azimuth@atovs
      ZDATALOC(jobs,22) = ZOBIN(ioadw+NCIFLG)    ! mdbins - instspec@hdr
      ioadw = IADRO(jobs) + NCILET + 2*NCILBO
      ZDATALOC(jobs,15) = ZOBIN(ioadw+NCIPPP)    ! mdbsaza - zenith@atovs
      ZDATALOC(jobs,16) = ZOBIN(ioadw+NCIPRL)    ! mdbsaba - bearing_azimuth@atovs
      ZDATALOC(jobs,13) = ZOBIN(ioadw+NCIVAR)    ! mdbfova - fov@atovs
!xxx      ZDATALOC(jobs,23) = ZOBIN(ioadw+NCIFLG)    ! ???????
    case (' 71')  ! seviri
      ZDATALOC(jobs,11) = ZOBIN(ioadw+NCIPPP)    ! ncmssia - sensor@hdr
      ZDATALOC(jobs,12) = ZOBIN(ioadw+NCIPRL)    ! ncmscla - scanline@atovs
      ZDATALOC(jobs,13) = ZOBIN(ioadw+NCIVAR)    ! ncmfova - fov@atovs
      ZDATALOC(jobs,19) = ZOBIN(ioadw+NCIFLG)    ! mdb* - cldne_1@atovs
      ioadw = IADRO(jobs) + NCILET + NCILBO
      ZDATALOC(jobs,14) = ZOBIN(ioadw+NCIPPP)    ! ncmstha - station_height@atovs
      ZDATALOC(jobs,15) = ZOBIN(ioadw+NCIPRL)    ! ncmsaza - zenith@atovs
      ZDATALOC(jobs,16) = ZOBIN(ioadw+NCIVAR)    ! ncmsaba - bearing_azimuth@atovs
      ZDATALOC(jobs,20) = ZOBIN(ioadw+NCIFLG)    ! mdb* - cldne_2@atovs
      ioadw = IADRO(jobs) + NCILET + 2*NCILBO
      ZDATALOC(jobs,17) = ZOBIN(ioadw+NCIPPP)    ! ncmsoza - solar_zenith
      ZDATALOC(jobs,18) = ZOBIN(ioadw+NCIPRL)    ! ncmsoba - solar_azimuth
      ZDATALOC(jobs,21) = ZOBIN(ioadw+NCIVAR)    ! mdb* - cldtop_1@atovs
      ZDATALOC(jobs,22) = ZOBIN(ioadw+NCIFLG)    ! mdb* - cldtop_2@atovs
    end select

!  suppression des 3 premiers wagons d'information auxiliaire

    do jw=4,inlv
      ioadwb = IADRO(jobs) + NCILET + (jw-4)*NCILBO
      ioadw  = ioadwb + 3*NCILBO
      ZOBIN(ioadwb+NCIVNM) = int(ZOBIN(ioadw+NCIVNM))
      ZOBIN(ioadwb+NCIPPP) = ZOBIN(ioadw+NCIPPP)
      ZOBIN(ioadwb+NCIPRL) = ZOBIN(ioadw+NCIPRL)
      ZOBIN(ioadwb+NCIVAR) = ZOBIN(ioadw+NCIVAR)
      ZOBIN(ioadwb+NCIFLG) = int(ZOBIN(ioadw+NCIFLG))
    enddo
    ZOBIN(IADRO(jobs)+NCINLV) = inlv - 3

! - 3.3 - SATOB - geowind
!--------------------------
  elseif ( (iotp == NSATOB).and.(icodmes == NSTB87) ) then
    inlv = int(ZOBIN(IADRO(jobs)+NCINLV))
    ioadw = IADRO(jobs) + NCILET
    ZDATALOC(jobs,11) = ZOBIN(ioadw+NCIPPP)   ! mdbsbqi1 - qi[1]@satob 
    ZDATALOC(jobs,12) = ZOBIN(ioadw+NCIPRL)   ! mdbsbqi2 - qi[2]@satob
    ZDATALOC(jobs,13) = ZOBIN(ioadw+NCIVAR)   ! mdbsbqi3 - qi[3]@satob
    ZDATALOC(jobs,14) = ZOBIN(ioadw+NCIFLG)   ! mdbsbdpt - dataproc@satob

!  suppression du 1 premier wagon d'information auxiliaire
    do jw=2,inlv
      ioadwb = IADRO(jobs) + NCILET + (jw-2)*NCILBO 
      ioadw  = ioadwb + NCILBO
      ZOBIN(ioadwb+NCIVNM) = int(ZOBIN(ioadw+NCIVNM))
      ZOBIN(ioadwb+NCIPPP) = ZOBIN(ioadw+NCIPPP)
      ZOBIN(ioadwb+NCIPRL) = ZOBIN(ioadw+NCIPRL)
      ZOBIN(ioadwb+NCIVAR) = ZOBIN(ioadw+NCIVAR)
      ZOBIN(ioadwb+NCIFLG) = int(ZOBIN(ioadw+NCIFLG))
    enddo
    ZOBIN(IADRO(jobs)+NCINLV) = inlv - 1

! - 3.4 - NSCATT
!----------------------
  elseif (iotp == NSCATT) then
    inlv = int(ZOBIN(IADRO(jobs)+NCINLV))
    ioadw = IADRO(jobs) + NCILET
    ZDATALOC(jobs,11) = ZOBIN(ioadw+NCIFLG)   ! mdbscsat - track@scatt
    ZDATALOC(jobs,12) = ZOBIN(ioadw+NCIVAR)   ! mdbsccno - cellno@scatt

!  suppression du 1 premier wagon d'information auxiliaire
    do jw=2,inlv
      ioadwb = IADRO(jobs) + NCILET + (jw-2)*NCILBO
      ioadw  = ioadwb + NCILBO
      ZOBIN(ioadwb+NCIVNM) = int(ZOBIN(ioadw+NCIVNM))
      ZOBIN(ioadwb+NCIPPP) = ZOBIN(ioadw+NCIPPP)
      ZOBIN(ioadwb+NCIPRL) = ZOBIN(ioadw+NCIPRL)
      ZOBIN(ioadwb+NCIVAR) = ZOBIN(ioadw+NCIVAR)
      ZOBIN(ioadwb+NCIFLG) = int(ZOBIN(ioadw+NCIFLG))
    enddo
    ZOBIN(IADRO(jobs)+NCINLV) = inlv - 1

  endif
enddo boucle_obs

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELOCO',1,ZHOOK_HANDLE)
END SUBROUTINE bator_saisieloco

!=============================================================

SUBROUTINE bator_saisieddr(KTNBDATA)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000

!  arguments
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE
USE YOMCOCTP, ONLY : NSYNOP, NAIREP, NSATOB, NDRIBU,  NTEMP, NPILOT, &
 & NSATEM,  NPAOB, NSCATT, NSRSCD, NATSCD, NSHSCD, NABSCD, NSHRED, &
 & NATSHS, NSYRCD, NAIRCD, NAMDAR, NACARS, NSTBCD, NSTB86, NDRBCD, &
 & NBATHY, NTESAC, NLDTCD, NSHTCD, NMBTMP, NTDROP, NLDPCD, NSHPCD, &
 & NSTMCD, NGTHR1, NGTHR2, NGTHRB, NWPPCD, NEWPPCD, NMBPLT,&
 & NRADOH, NSTB87  
USE YOMCMDDR
USE PARDIMO, ONLY : JPNOTP
USE PARCMA, ONLY : JPXSATS
implicit none
#include "bator_fonction.h"

INTEGER(KIND=JPIM), INTENT(OUT) :: KTNBDATA(INBPOOL,JPNOTP,6)
INTEGER(KIND=JPIM) :: jobs, iotp, icodmes, jsat, j, itermer, iindic, ipool, jotp
INTEGER(KIND=JPIM) :: itnbsat(JPXSATS,2), itnbtot(JPNOTP,6)
INTEGER(KIND=JPIM) :: itrefsat(JPXSATS,3,0:3)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIEDDR',0,ZHOOK_HANDLE)
KTNBDATA(:,:,:) = 0
itnbsat(:,:) = 0
itrefsat(:,:,:) = 0

! - 1 - decomptes des donnees
!-------------------------------------------------------------

boucle_obs_1 : do jobs=1,INBOBS
  icodmes = KBITLU(int(ZDATALOC(jobs,2)),1,10)
  iotp = int(ZDATALOC(jobs,3))
  ipool = int(ZDATALOC(jobs,8))

! - 1.1 - traitement des NSYNOP
!.............................................................
  if (iotp == NSYNOP) then
    KTNBDATA(ipool,NSYNOP,1) = KTNBDATA(ipool,NSYNOP,1) + 1
    if ((icodmes == NSRSCD).or.(icodmes == NATSCD)) then
      KTNBDATA(ipool,NSYNOP,2) = KTNBDATA(ipool,NSYNOP,2) + 1
    ELSEIF ((icodmes == NSHSCD).or.(icodmes == NABSCD).or. &
       & (icodmes == NSHRED).or.(icodmes == NATSHS) ) then  
      KTNBDATA(ipool,NSYNOP,3) = KTNBDATA(ipool,NSYNOP,3) + 1
    ELSEIF (icodmes == NSYRCD ) then
      KTNBDATA(ipool,NSYNOP,4) = KTNBDATA(ipool,NSYNOP,4) + 1
    ELSEIF (icodmes == NRADOH ) then
      KTNBDATA(ipool,NSYNOP,5) = KTNBDATA(ipool,NSYNOP,5) + 1
    endif

! - 1.2 - traitement des NAIREP
!.............................................................
  ELSEIF (iotp == NAIREP) then
    KTNBDATA(ipool,NAIREP,1) = KTNBDATA(ipool,NAIREP,1) + 1
    if (icodmes == NAIRCD) then
      KTNBDATA(ipool,NAIREP,2) = KTNBDATA(ipool,NAIREP,2) + 1
    ELSEIF (icodmes == NAMDAR) then
      KTNBDATA(ipool,NAIREP,3) = KTNBDATA(ipool,NAIREP,3) + 1
    ELSEIF (icodmes == NACARS) then
      KTNBDATA(ipool,NAIREP,4) = KTNBDATA(ipool,NAIREP,4) + 1
    endif

! - 1.3 - traitement des NSATOB
!.............................................................
  ELSEIF (iotp == NSATOB) then
    KTNBDATA(ipool,NSATOB,1) = KTNBDATA(ipool,NSATOB,1) + 1
    if (icodmes == NSTBCD) then
      KTNBDATA(ipool,NSATOB,2) = KTNBDATA(ipool,NSATOB,2) + 1
    ELSEIF (icodmes == NSTB86) then
      KTNBDATA(ipool,NSATOB,3) = KTNBDATA(ipool,NSATOB,3) + 1
    ELSEIF (icodmes == NSTB87) then
      KTNBDATA(ipool,NSATOB,4) = KTNBDATA(ipool,NSATOB,4) + 1
    endif

! - 1.4 - traitement des NDRIBU
!.............................................................
  ELSEIF (iotp == NDRIBU) then
    KTNBDATA(ipool,NDRIBU,1) = KTNBDATA(ipool,NDRIBU,1) + 1
    if (icodmes == NDRBCD) then
      KTNBDATA(ipool,NDRIBU,2) = KTNBDATA(ipool,NDRIBU,2) + 1
    ELSEIF (icodmes == NBATHY) then
      KTNBDATA(ipool,NDRIBU,3) = KTNBDATA(ipool,NDRIBU,3) + 1
    ELSEIF (icodmes == NTESAC) then
      KTNBDATA(ipool,NDRIBU,4) = KTNBDATA(ipool,NDRIBU,4) + 1
    endif

! - 1.5 - traitement des NTEMP
!.............................................................
  ELSEIF (iotp == NTEMP) then
    KTNBDATA(ipool,NTEMP,1) = KTNBDATA(ipool,NTEMP,1) + 1
    if (icodmes == NLDTCD) then
      KTNBDATA(ipool,NTEMP,2) = KTNBDATA(ipool,NTEMP,2) + 1
    ELSEIF (icodmes == NSHTCD) then
      KTNBDATA(ipool,NTEMP,3) = KTNBDATA(ipool,NTEMP,3) + 1
    ELSEIF (icodmes == NMBTMP) then
      KTNBDATA(ipool,NTEMP,4) = KTNBDATA(ipool,NTEMP,4) + 1
    ELSEIF (icodmes == NTDROP) then
      KTNBDATA(ipool,NTEMP,5) = KTNBDATA(ipool,NTEMP,5) + 1
    endif

! - 1.6 - traitement des NPILOT
!.............................................................
  ELSEIF (iotp == NPILOT) then
    KTNBDATA(ipool,NPILOT,1) = KTNBDATA(ipool,NPILOT,1) + 1
    if ( icodmes == NLDPCD ) then
      KTNBDATA(ipool,NPILOT,2) = KTNBDATA(ipool,NPILOT,2) + 1
    ELSEIF (icodmes == NSHPCD) then
      KTNBDATA(ipool,NPILOT,3) = KTNBDATA(ipool,NPILOT,3) + 1
    ELSEIF (icodmes == NWPPCD) then
      KTNBDATA(ipool,NPILOT,4) = KTNBDATA(ipool,NPILOT,4) + 1
    ELSEIF (icodmes == NEWPPCD) then
      KTNBDATA(ipool,NPILOT,5) = KTNBDATA(ipool,NPILOT,5) + 1
    ELSEIF (icodmes == NMBPLT) then
      KTNBDATA(ipool,NPILOT,6) = KTNBDATA(ipool,NPILOT,6) + 1
    endif

! - 1.7 - traitement des NSATEM
!.............................................................
  ELSEIF (iotp == NSATEM) then
    read(CLSID(jobs)(6:8),'(i3)') iindic
    blsat : do jsat=1,JPXSATS
      if( (itnbsat(jsat,1) /= 0).and.(iindic == itnbsat(jsat,1)).or. &
         & (itnbsat(jsat,1) == 0) ) then  
        itnbsat(jsat,1) = iindic
        itnbsat(jsat,2) = itnbsat(jsat,2) + 1
        exit blsat
      endif
    enddo blsat
    KTNBDATA(ipool,NSATEM,1) = KTNBDATA(ipool,NSATEM,1) + 1
    itermer = int(ZDATALOC(jobs,4))
    if (icodmes == NSTMCD) then                  
      KTNBDATA(ipool,NSATEM,2) = KTNBDATA(ipool,NSATEM,2) + 1
      itrefsat(jsat,1,itermer) = itrefsat(jsat,1,itermer) + 1
    ELSEIF ( icodmes == NGTHR1 ) then
      KTNBDATA(ipool,NSATEM,3) = KTNBDATA(ipool,NSATEM,3) + 1
      itrefsat(jsat,2,itermer) = itrefsat(jsat,2,itermer) + 1
    ELSEIF ( icodmes == NGTHR2 ) then
      KTNBDATA(ipool,NSATEM,4) = KTNBDATA(ipool,NSATEM,4) + 1
      itrefsat(jsat,2,itermer) = itrefsat(jsat,2,itermer) + 1
    ELSEIF ( icodmes == NGTHRB ) then
      KTNBDATA(ipool,NSATEM,5) = KTNBDATA(ipool,NSATEM,5) + 1
! 6 = ssmi
    endif

! - 1.8 - traitement des NPAOB
!.............................................................
  ELSEIF (iotp == NPAOB) then
    KTNBDATA(ipool, NPAOB,1) = KTNBDATA(ipool, NPAOB,1) + 1

! - 1.9 - traitement des NSCATT
!.............................................................
  ELSEIF (iotp == NSCATT) then
    KTNBDATA(ipool,NSCATT,1) = KTNBDATA(ipool,NSCATT,1) + 1
  endif

enddo boucle_obs_1

! - 2 - impressions                       
!-------------------------------------------------------------

! - 2.1 - impressions  categorie satem                     
!.............................................................
if ( KTNBDATA(ipool,NSATEM,2) >= 1 ) then  ! affichage satem
  write(NULOUT,212)
  do jsat=1,JPXSATS
    if (sum(itrefsat(jsat,1,0:3)) /= 0) &
     & write(NULOUT,210) itnbsat(jsat,1),itrefsat(jsat,1,0:3), &
     & itnbsat(jsat,2)  
  enddo
  write(NULOUT,211) (sum(itrefsat(1:JPXSATS,1,j)),j=0,3), &
   & sum(itrefsat(1:JPXSATS,1,0:3))  
endif
if ( KTNBDATA(ipool,NSATEM,3)+KTNBDATA(ipool,NSATEM,4) >= 1 ) then   ! affichage tovs
  write(NULOUT,213)
  do jsat=1,JPXSATS
    if (sum(itrefsat(jsat,2,0:3)) /= 0) &
     & write(NULOUT,210) itnbsat(jsat,1),itrefsat(jsat,2,0:3), &
     & itnbsat(jsat,2)  
  enddo
  write(NULOUT,211) (sum(itrefsat(1:JPXSATS,2,j)),j=0,3), &
   & sum(itrefsat(1:JPXSATS,2,0:3))  
endif
if ( KTNBDATA(ipool,NSATEM,5) >= 1 ) then   ! affichage tovs-brut
  write(NULOUT,214)
  do jsat=1,JPXSATS
    if (itnbsat(jsat,2) /= 0) &
     & write(NULOUT,210) itnbsat(jsat,1:2)  
  enddo
endif

! - 2.1 - impressions  generales
!.............................................................
do jotp=1,JPNOTP
  do j=1,6
    itnbtot(jotp,j)=sum(KTNBDATA(1:INBPOOL,jotp,j))
  enddo
enddo
write(NULOUT,220) &
 & itnbtot(NSYNOP,2),itnbtot(NSYNOP,3),itnbtot(NSYNOP,4),    &
 & itnbtot(NSYNOP,5),itnbtot(NSYNOP,1),                    &
 & itnbtot(NAIREP,2),itnbtot(NAIREP,3),itnbtot(NAIREP,4),    &
 & itnbtot(NAIREP,1),                                      &
 & itnbtot(NSATOB,2),itnbtot(NSATOB,3),itnbtot(NSATOB,4),    &
 & itnbtot(NSATOB,1),                                      &
 & itnbtot(NDRIBU,2),itnbtot(NDRIBU,3),itnbtot(NDRIBU,4),    &
 & itnbtot(NDRIBU,1),                                      &
 & itnbtot( NTEMP,2),itnbtot( NTEMP,3),itnbtot( NTEMP,4),    &
 & itnbtot( NTEMP,5),itnbtot( NTEMP,1),                    &
 & itnbtot(NPILOT,2),itnbtot(NPILOT,3),itnbtot(NPILOT,6),    &
 & itnbtot(NPILOT,5),itnbtot(NPILOT,4),itnbtot(NPILOT,1),  &
 & itnbtot(NSATEM,2),itnbtot(NSATEM,3)+itnbtot(NSATEM,4),    &
 & itnbtot(NSATEM,5),sum(itnbtot(NSATEM,2:5)),             &
 & itnbtot(NSCATT,1),itnbtot(NSCATT,1),                      &
 & sum(itnbtot(1:JPNOTP,1))  

! Formats
!----------------------------------------------------------
210 format(7x,I3,5x,4I10,I12)
211 format(/,15x,4I10,I12)
212 format(//,'  observations SATEM de la categorie NSATEM ',/,1x, &
 & 70('-'),/,4x,'indicatif',14x,'indicateur terre/mer',/,4x,  &
 & 'satellite        terre      mer       cote   non defini', &
 & '    total',/)  
213 format(//,'  observations TOVS de la categorie NSATEM ',/,1x,  &
 & 70('-'),/,4x,'indicatif',14x,'indicateur terre/mer',/,4x,  &
 & 'satellite        terre      mer       cote   non defini', &
 & '    total',/)  
214 format(//,'  observations TOVS-brut de la categorie NSATEM',/,1x, &
 & 70('-'),/,4x,'indicatif',4x,'nb d''observations')    
220 format(//,5x,'Nombres de messages copies',50x,'total cat.',//,  &
 & ' SYNOP',6x,':',i6.0,'  SHIP',8x,':',i6.0,'  SYNOR',6x,':',i6.0, &
 & '  RADOME',5x,':',i6.0,3x,i6.0,/,                           &
 & ' AIREP',6x,':',i6.0,'  AMDAR',7x,':',i6.0,'  ACAR',7x,':',i6.0, &
 & 23x,i6.0,/,                                                 &
 & ' SATOB',6x,':',i6.0,'  SATGEO',6x,':',i6.0,'  AMV',8x,':',i6.0, &
 & 23x,i6.0,/,                                                 &
 & ' BUOY',7x,':',i6.0,'  BATHY',7x,':',i6.0,'  TESAC',6x,':',i6.0, &
 & 23x,i6.0,/,                                                 &
 & ' TEMP',7x,':',i6.0,'  TEMPSHIP    :',i6.0,                      &
 & '  TEMPDROP   :',i6.0,'  TEMPMOBIL  :',i6.0,                &
 & 3x,i6.0,/,                                                  &
 & ' PILOT',6x,':',i6.0,'  PILOTSHIP   :',i6.0,                     &
 & '  PILOTMOBIL :',i6.0,/,' EUROPROFIL :',i6.0,               &
 & '  PROFILER    :',i6.0,                                     &
 & 43x,i6.0,/,                                                 &
 & ' SATEM',6x,':',i6.0,'  TOVS_nesdis :',i6.0,                     &
 & '  TOVS_brut  :',i6.0,                                      &
 & 23x,I6.0,/,                                                 &
 & ' ERS1UWI    :',i6.0,                                           &
 & 63x,i6.0,/,                                                 &
 & /,' nombre total d''observations copiees  : ',i6.0,//)  

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIEDDR',1,ZHOOK_HANDLE)
END SUBROUTINE bator_saisieddr

!=============================================================

SUBROUTINE bator_saisielndiap(kobs,kotp,kcodmes,klndiap)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000

!  arguments
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE
USE YOMCOCTP, ONLY : NSYNOP, NSATOB,  NTEMP, NPILOT, NSATEM, NAIRCD, &
 & NAMDAR, NACARS, NWPPCD, NSTB86, NTDROP, NGTHR1, NGTHR2, NGTHRB, &
 & NEWPPCD, NRADOH  
USE YOMVNMB, ONLY : NVNUMB
implicit none

INTEGER(KIND=JPIM), INTENT(IN)  :: kobs, kotp, kcodmes
INTEGER(KIND=JPIM), INTENT(OUT) :: klndiap(JPMXVNM)
INTEGER(KIND=JPIM) :: icmd, jst, ival, inb
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNDIAP',0,ZHOOK_HANDLE)
klndiap(:) = 0

! - I.2.2.1 -  cas des NSATOB
!..............................
!                            positions   identifiants   typins
!  satellites    Meteosat 7       0           054         62
!                Meteosat 5      63           052         62
!                GMS            140           152         68      
!                GOES 10       -135           254         60
!                GOES  8        -75           252         60

! - I.2.2.8 -  gestion liste noire
!.................................

if ( INBLNDIAP(kotp) > 0 ) then
  do jst=1,sum(INBLNDIAP(:))
    select case (kcodmes)
    case (14)    ; icmd=11    ! anciennes LN   SYNOP=11 ou 14
    case (24)    ; icmd=21    ! anciennes LN   SHIP =21 ou 24
    case default ; icmd=kcodmes
    end select
    ival=-1
    if (LN_DIAP(jst)%code == 'PROF') ival=jst
    if ( (CLSID(kobs) == LN_DIAP(jst)%cident).and. &
       & ((kcodmes == LN_DIAP(jst)%icodmes).or.(icmd == LN_DIAP(jst)%icodmes)) ) then  
      klndiap( LN_DIAP(jst)%ivarno ) = ival
      if ( kotp == NSYNOP ) then     !------- SYNOP -------------
        if ( LN_DIAP(jst)%ivarno == NVNUMB(10) ) then      ! temp 2m
          klndiap( NVNUMB( 7) ) = ival    ! hum 2m
          klndiap( NVNUMB(63) ) = ival    ! hum spec.
        ELSEIF ( LN_DIAP(jst)%ivarno == NVNUMB(7) ) then  ! hum 2m
          klndiap( NVNUMB(63) ) = ival
        endif
      ELSEIF ( kotp == NTEMP ) then !------- NTEMP -------------
        if ( LN_DIAP(jst)%ivarno == NVNUMB(3) ) then       ! geop.
          klndiap( NVNUMB( 5) ) = ival    ! hum
          klndiap( NVNUMB( 8) ) = ival    ! temp
          klndiap( NVNUMB( 9) ) = ival    ! temp pt de rosee
          klndiap( NVNUMB(58) ) = ival    ! hum. de couche
          klndiap( NVNUMB(63) ) = ival    ! hum spec.
        ELSEIF ( LN_DIAP(jst)%ivarno == NVNUMB(8) ) then  ! temp
          klndiap( NVNUMB( 5) ) = ival
          klndiap( NVNUMB(63) ) = ival
        ELSEIF ( LN_DIAP(jst)%ivarno == NVNUMB(5) ) then  ! hum
          klndiap( NVNUMB(63) ) = ival
        endif
      endif
    endif
  enddo
endif

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNDIAP',1,ZHOOK_HANDLE)
END SUBROUTINE bator_saisielndiap

!=====================================================================

SUBROUTINE bator_saisielndiapw(klndiap,kw,klndiapw)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    11/2001
!  input
!     klndiap  : numero dans LN_DIAP
!     kw : numero de wagon
!  output  
!     klndiapw : -1=noir listage    1=forcage    0=rien

!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE BATOR_MODULE

implicit none

INTEGER(KIND=JPIM), INTENT(OUT) :: klndiapw
INTEGER(KIND=JPIM), INTENT(IN) :: klndiap, kw
INTEGER(KIND=JPIM) :: j, inb
REAL(KIND=JPRB) :: zval
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNDIAPW',0,ZHOOK_HANDLE)
klndiapw = 0
inb=int(LN_DIAP(klndiap)%vref(1))

select case (LN_DIAP(klndiap)%code)
case ('PROF')
  zval = ROBODY(kw,MDBPPP)/100.
  do j=1,inb+1  ! nb de niveaux de pression
    if(zval > LN_DIAP(klndiap)%vref(j+1)) then
      klndiapw = LN_DIAP(klndiap)%vref(inb+1+j)*(-1)
      IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNDIAPW',1,ZHOOK_HANDLE)
      RETURN
    endif
  enddo
end select

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNDIAPW',1,ZHOOK_HANDLE)
END SUBROUTINE bator_saisielndiapw

!=====================================================================

SUBROUTINE bator_saisielnloc(kotp,kcodmes,CD_KCSID,kprod,ktlnloc)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    11/2001
!    ktlnloc     0 : aucune action 
!               <1 : action au niveau de l'obs ou tout les wagons
!                      abs = numero dans LN_LOC
!               >1 : action au niveau du wagon - numero dans LN_LOC
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE

implicit none

INTEGER(KIND=JPIM), INTENT(OUT) :: ktlnloc(10)
INTEGER(KIND=JPIM), INTENT(IN) :: kotp, kcodmes, kprod
CHARACTER (LEN = 8), INTENT(IN) :: CD_KCSID

INTEGER(KIND=JPIM) :: jst,il
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNLOC',0,ZHOOK_HANDLE)
ktlnloc=0
il=1
if ( INBLNLOC > 0 ) then
  blln : do jst=1,INBLNLOC
    if (LN_LOC(jst)%iotp == kotp) then
      if ((LN_LOC(jst)%icodmes == 0).or.(LN_LOC(jst)%icodmes == kcodmes)) then
        if ((LN_LOC(jst)%cident == '').or.(adjustl(LN_LOC(jst)%cident) == adjustl(CD_KCSID))) then
          if ((LN_LOC(jst)%iprod == 0).or.(LN_LOC(jst)%iprod == kprod)) then
            ktlnloc(il)=jst
            if (LN_LOC(jst)%ivarno == 0) ktlnloc(il)=-jst ! tous les wagons
            il=il+1
          endif
        endif
      endif
    endif
  enddo blln
endif

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNLOC',1,ZHOOK_HANDLE)
END SUBROUTINE bator_saisielnloc

!=====================================================================

SUBROUTINE bator_saisielnlocw(ktlnloc,kvnm,kobs,kw,klnlocw)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    11/2001
!  input
!     ktlnloc    0 : aucune action 
!               <1 : action au niveau de l'obs soit tous les wagons
!                      abs = numero dans LN_LOC
!     kvnm : type de variable 
!     kobs : numero de l'obs
!     kw : numero du wagon
!  output  
!     klnlocw : -1=noir listage    1=forcage    0=rien

!     klnpos
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE BATOR_MODULE

implicit none

INTEGER(KIND=JPIM), INTENT(OUT) :: klnlocw
INTEGER(KIND=JPIM), INTENT(IN) :: ktlnloc(10), kvnm, kobs, kw
INTEGER(KIND=JPIM) :: j, iln, ilnpos, inb, jl, ilnw
REAL(KIND=JPRB) :: zval, zlat, zlon
LOGICAL, SAVE :: print=.true.
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNLOCW',0,ZHOOK_HANDLE)
klnlocw=0
do jl=1,10
  if (ktlnloc(jl) == 0 .AND. LHOOK) CALL DR_HOOK('BATOR_SAISIELNLOCW',1,ZHOOK_HANDLE)
  if (ktlnloc(jl) == 0) RETURN
  ilnpos = ktlnloc(jl)
  ilnw = 0

  iln=iabs(ilnpos)

  select case (LN_LOC(iln)%code)
  case ('')
    if ( ilnpos < 0 ) then
      ilnw = LN_LOC(iln)%iaction
    else
      if (LN_LOC(iln)%ivarno == kvnm) ilnw=LN_LOC(iln)%iaction
    endif
  case ('PPPP')
    zval = ROBODY(kw,MDBPPP)
    do j=1,20
      if (LN_LOC(iln)%vref(j) == 0) exit
      if (LN_LOC(iln)%vref(j) == zval) then
        ilnw=LN_LOC(iln)%iaction
        exit
      endif
    enddo
  case ('ZONB')
    zlat = ZOBIN(IADRO(kobs)+NCILAT)
    zlon = ZOBIN(IADRO(kobs)+NCILON)
    if ( (zlat < LN_LOC(iln)%vref(1)).or.(zlat > LN_LOC(iln)%vref(2)).or. &
     & (zlon < LN_LOC(iln)%vref(3)).or.(zlon > LN_LOC(iln)%vref(4)) )  &
     & ilnw=LN_LOC(iln)%iaction  
  case ('ZONC')
    zlat = ZOBIN(IADRO(kobs)+NCILAT)
    zlon = ZOBIN(IADRO(kobs)+NCILON)
    if ( (zlat < LN_LOC(iln)%vref(1)).or.(zlat > LN_LOC(iln)%vref(2)).or. &
     & ((zlon > LN_LOC(iln)%vref(3)).and.(zlon < LN_LOC(iln)%vref(4))) )  &
     & ilnw=LN_LOC(iln)%iaction  
  case ('TOVS')
    if (LN_LOC(iln)%ivarno /= int(ZDATALOC(kobs,11)) .AND. LHOOK) CALL DR_HOOK('BATOR_SAISIELNLOCW',1,ZHOOK_HANDLE)
    if (LN_LOC(iln)%ivarno /= int(ZDATALOC(kobs,11))) RETURN
    zval = ROBODY(kw,MDBPPP)
    do j=1,20
      if (LN_LOC(iln)%vref(j) == 0) exit  
      if (LN_LOC(iln)%vref(j) == zval) then
        ilnw=LN_LOC(iln)%iaction
        exit  
      endif
    enddo
  case ('PROF')
    inb=int(LN_LOC(iln)%vref(1))
    zval = ROBODY(kw,MDBPPP)/100.
    do j=1,inb+1  ! nb de niveaux de pression
      if(zval > LN_LOC(iln)%vref(j+1)) then
        ilnw = LN_LOC(iln)%vref(inb+1+j)*(-1)
        exit  
      endif
    enddo
  end select

  if (ilnw /= 0) then
    if (klnlocw == 0) then
      klnlocw = ilnw
    else
      if ((klnlocw /= ilnw).and.(print)) then
        write(NULOUT,801) iln
        print=.false.
      endif
    endif
  endif

enddo

801  format(/,' Warning : Incoherence sur LISTE_LOC : ',i3,/)

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNLOCW',1,ZHOOK_HANDLE)
END SUBROUTINE bator_saisielnlocw
