!=============================================================
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  Sous-programmes 
!     batodb_saisieloco   
!     batodb_saisiewagons
!     batodb_saisiesigmao
!     batodb_saisieddr
!     batodb_saisielndiap, batodb_saisielndiapw
!     batodb_saisielnloc, batodb_saisielnlocw
!=============================================================

SUBROUTINE batodb_saisieloco

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!   ZDATALOC : (jobs,i)
!       2 : ioch
!       3 : iotp
!       4 : itermer
!       5-6 : date, heure
!      11-21 : partie optionnelle loco des tovs
!-------------------------------------------------------------
! Modifications  ODB
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE
USE YOMCOCTP, ONLY : NGTHR1, NGTHR2, NGTHRB, NSYNOP, NAIREP, NSATOB, &
 & NDRIBU, NTEMP, NPILOT, NSATEM
implicit none
#include "batodb_fonction.h"

  INTEGER_M :: jobs, jw, inlv
  INTEGER_M :: iotp, ioch, icodmes, itypins, itecinv
  INTEGER_M :: izongeo, itermer, ioadw, ioadwb


! - 1 - caracteristique de l'obs NCMOCH
!=========================================================

  do jobs=1,INBOBS
    iotp    = IOBIN(IADRO(jobs)+NCIOTP)
    ioch    = 0
    icodmes = mod( IOBIN(IADRO(jobs)+NCIOCH) , 1000 )
    itypins = mod( IOBIN(IADRO(jobs)+NCIOCH)/1000 , 100 )
    itecinv = mod( IOBIN(IADRO(jobs)+NCIOCH)/100000 , 100 )
    izongeo = mod( IOBIN(IADRO(jobs)+NCIOCH)/10000000 , 10 )
    itermer = mod( IOBIN(IADRO(jobs)+NCIOCH)/100000000 , 10 )

    ioch    = KBITEC(ioch,icodmes,1)

    if ( (iotp == NSYNOP).or.(iotp == NDRIBU).or.(iotp == NTEMP).or. &
     & (iotp == NPILOT) ) then
      ioch = KBITEC(ioch,itypins,11)
      ioch = KBITEC(ioch,int(ZDATALOC(jobs,6)),21)
      ioch = KBITEC(ioch,izongeo,27)
    elseif (iotp == NAIREP ) then
      ioch = KBITEC(ioch,mod(itypins,10),11)
      ioch = KBITEC(ioch,(itypins/10),16)
      ioch = KBITEC(ioch,izongeo,27)
    elseif (iotp == NSATOB ) then
      ioch = KBITEC(ioch,itypins,11)
      ioch = KBITEC(ioch,itecinv,21)
      ioch = KBITEC(ioch,izongeo,27)
    elseif (iotp == NSATEM ) then
      ioch = KBITEC(ioch,itypins,11)
      ioch = KBITEC(ioch,mod(itecinv,10),21)
      ioch = KBITEC(ioch,itermer,27)
    endif
    ZDATALOC(jobs,2) = ioch
    ZDATALOC(jobs,3) = iotp
    ZDATALOC(jobs,4) = itermer
  enddo


! - 2 - saisie de la partie optionnelle de la loco
!==================================================================

  boucle_obs : do jobs=1,INBOBS
    iotp = IOBIN(IADRO(jobs)+NCIOTP)
    icodmes = mod( IOBIN(IADRO(jobs)+NCIOCH) , 1000 )

! - 3.1 - tovs/atovs - donnees preprocessees
!---------------------------------------------
    if ( (icodmes == NGTHR1).or.(icodmes == NGTHR2) ) then
      inlv = IOBIN(IADRO(jobs)+NCINLV)
      ioadw = IADRO(jobs) + NCILET
      ZDATALOC(jobs,11) = ZOBIN(ioadw+NCIPPP)          ! ncmsoe
      if(ZOBIN(ioadw+NCIPRL) /= RABSI) &               ! ncmchu
       &       ZDATALOC(jobs,12) = ZOBIN(ioadw+NCIPRL)
      ZDATALOC(jobs,13) = ZOBIN(ioadw+NCIVAR)          ! ncmdpt
      ZDATALOC(jobs,14) = IOBIN(ioadw+NCIFLG)          ! ncmslc
      ioadw = IADRO(jobs) + NCILET + NCILBO
      if(ZOBIN(ioadw+NCIPPP) /= RABSI) &               ! ncmozo
       &       ZDATALOC(jobs,15) = ZOBIN(ioadw+NCIPPP)
      if(ZOBIN(ioadw+NCIPRL) /= RABSI) &               ! ncmpp1
       &       ZDATALOC(jobs,16) = ZOBIN(ioadw+NCIPRL)
      ZDATALOC(jobs,17) = ZOBIN(ioadw+NCIVAR)          ! ncmclc
      ZDATALOC(jobs,18) = IOBIN(ioadw+NCIFLG)          ! ncmlsq
      ioadw = IADRO(jobs) + NCILET + 2*NCILBO
      ZDATALOC(jobs,19) = ZOBIN(ioadw+NCIPPP) ! tovs=ncmhls  atovs=ncmvs4 zenith
      ZDATALOC(jobs,20) = ZOBIN(ioadw+NCIPRL) ! ncmskt
      ZDATALOC(jobs,21) = ZOBIN(ioadw+NCIVAR) ! ncmpp2

!  suppression des 3 premiers wagons d'information auxiliaire
      do jw=4,inlv
        ioadwb = IADRO(jobs) + NCILET + (JW-4)*NCILBO 
        ioadw  = ioadwb + 3*NCILBO
        IOBIN(ioadwb+NCIVNM) = IOBIN(ioadw+NCIVNM)
        ZOBIN(ioadwb+NCIPPP) = ZOBIN(ioadw+NCIPPP)
        ZOBIN(ioadwb+NCIPRL) = ZOBIN(ioadw+NCIPRL)
        ZOBIN(ioadwb+NCIVAR) = ZOBIN(ioadw+NCIVAR)
        IOBIN(ioadwb+NCIFLG) = IOBIN(ioadw+NCIFLG)          
      enddo
      IOBIN(IADRO(jobs)+NCINLV) = inlv - 3
    
! - 3.2 - atovs - donnees brutes
!---------------------------------------------
    elseif (icodmes == NGTHRB) then
      inlv = IOBIN(IADRO(jobs)+NCINLV)
      ioadw = IADRO(jobs) + NCILET
      ZDATALOC(jobs,11) = ZOBIN(ioadw+NCIPPP)    ! ncmssia
      ZDATALOC(jobs,12) = ZOBIN(ioadw+NCIPRL)    ! ncmscla
      ZDATALOC(jobs,13) = ZOBIN(ioadw+NCIVAR)    ! ncmfova
      ioadw = IADRO(jobs) + NCILET + NCILBO
      ZDATALOC(jobs,14) = ZOBIN(ioadw+NCIPPP)    ! ncmstha 
      ZDATALOC(jobs,15) = ZOBIN(ioadw+NCIPRL)    ! ncmsaza
      ZDATALOC(jobs,16) = ZOBIN(ioadw+NCIVAR)    ! ncmsaba
      ioadw = IADRO(jobs) + NCILET + 2*NCILBO
      ZDATALOC(jobs,17) = ZOBIN(ioadw+NCIPPP)    ! ncmsoza
      ZDATALOC(jobs,18) = ZOBIN(ioadw+NCIPRL)    ! ncmsoba

!  suppression des 3 premiers wagons d'information auxiliaire

      do jw=4,inlv
        ioadwb = IADRO(jobs) + NCILET + (JW-4)*NCILBO
        ioadw  = ioadwb + 3*NCILBO
        IOBIN(ioadwb+NCIVNM) = IOBIN(ioadw+NCIVNM)
        ZOBIN(ioadwb+NCIPPP) = ZOBIN(ioadw+NCIPPP)
        ZOBIN(ioadwb+NCIPRL) = ZOBIN(ioadw+NCIPRL)
        ZOBIN(ioadwb+NCIVAR) = ZOBIN(ioadw+NCIVAR)
        IOBIN(ioadwb+NCIFLG) = IOBIN(ioadw+NCIFLG)
      enddo
      IOBIN(IADRO(jobs)+NCINLV) = inlv - 3

    endif
  enddo boucle_obs

RETURN
END SUBROUTINE batodb_saisieloco

!=============================================================


SUBROUTINE batodb_saisieddr(KTNBDATA)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  arguments
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE
USE YOMCOCTP, ONLY : NSYNOP, NAIREP, NSATOB, NDRIBU,  NTEMP, NPILOT, &
 &   NSATEM,  NPAOB, NSCATT, NSRSCD, NATSCD, NSHSCD, NABSCD, NSHRED, &
 &   NATSHS, NSYRCD, NAIRCD, NAMDAR, NACARS, NSTBCD, NSTB86, NDRBCD, &
 &   NBATHY, NTESAC, NLDTCD, NSHTCD, NMBTMP, NTDROP, NLDPCD, NSHPCD, &
 &   NSTMCD, NSTOVS, NGTHR1, NGTHR2, NGTHRB, NWPPCD, NEWPPCD, NMBPLT,&
 &   NRADOH
USE YOMCMDDR
USE PARDIMO, ONLY : JPNOTP
USE PARCMA, ONLY : JPXSATS
implicit none
#include "batodb_fonction.h"

  INTEGER_M, INTENT(OUT) :: KTNBDATA(JPNOTP,6)
  INTEGER_M :: jobs, iotp, icodmes, jsat, j, itermer, iindic
  INTEGER_M :: itnbsat(JPXSATS,2)
  INTEGER_M :: itrefsat(JPXSATS,3,0:3)

  KTNBDATA(:,:) = 0
  itnbsat(:,:) = 0
  itrefsat(:,:,:) = 0


! - 1 - decomptes des donnees
!-------------------------------------------------------------

  boucle_obs_1 : do jobs=1,INBOBS
    icodmes = KBITLU(int(ZDATALOC(jobs,2)),1,10)
    iotp = int(ZDATALOC(jobs,3))

! - 1.1 - traitement des NSYNOP
!.............................................................
    if (iotp == NSYNOP) then
      KTNBDATA(NSYNOP,1) = KTNBDATA(NSYNOP,1) + 1
      if ((icodmes == NSRSCD).or.(icodmes == NATSCD)) then
        KTNBDATA(NSYNOP,2) = KTNBDATA(NSYNOP,2) + 1
      else if ((icodmes == NSHSCD).or.(icodmes == NABSCD).or. &
       &       (icodmes == NSHRED).or.(icodmes == NATSHS) ) then
        KTNBDATA(NSYNOP,3) = KTNBDATA(NSYNOP,3) + 1
      else if (icodmes == NSYRCD ) then
        KTNBDATA(NSYNOP,4) = KTNBDATA(NSYNOP,4) + 1
      else if (icodmes == NRADOH ) then
        KTNBDATA(NSYNOP,5) = KTNBDATA(NSYNOP,5) + 1
      endif

! - 1.2 - traitement des NAIREP
!.............................................................
    else if (iotp == NAIREP) then
      KTNBDATA(NAIREP,1) = KTNBDATA(NAIREP,1) + 1
      if (icodmes == NAIRCD) then
	KTNBDATA(NAIREP,2) = KTNBDATA(NAIREP,2) + 1
      else if (icodmes == NAMDAR) then
	KTNBDATA(NAIREP,3) = KTNBDATA(NAIREP,3) + 1
      else if (icodmes == NACARS) then
	KTNBDATA(NAIREP,4) = KTNBDATA(NAIREP,4) + 1
      endif

! - 1.3 - traitement des NSATOB
!.............................................................
    else if (iotp == NSATOB) then
      KTNBDATA(NSATOB,1) = KTNBDATA(NSATOB,1) + 1
      if (icodmes == NSTBCD) then
        KTNBDATA(NSATOB,2) = KTNBDATA(NSATOB,2) + 1
      else if (icodmes == NSTB86) then
        KTNBDATA(NSATOB,3) = KTNBDATA(NSATOB,3) + 1
      endif

! - 1.4 - traitement des NDRIBU
!.............................................................
    else if (iotp == NDRIBU) then
      KTNBDATA(NDRIBU,1) = KTNBDATA(NDRIBU,1) + 1
      if (icodmes == NDRBCD) then
        KTNBDATA(NDRIBU,2) = KTNBDATA(NDRIBU,2) + 1
      else if (icodmes == NBATHY) then
        KTNBDATA(NDRIBU,3) = KTNBDATA(NDRIBU,3) + 1
      else if (icodmes == NTESAC) then
        KTNBDATA(NDRIBU,4) = KTNBDATA(NDRIBU,4) + 1
      endif

! - 1.5 - traitement des NTEMP
!.............................................................
    else if (iotp == NTEMP) then
      KTNBDATA(NTEMP,1) = KTNBDATA(NTEMP,1) + 1
      if (icodmes == NLDTCD) then
        KTNBDATA(NTEMP,2) = KTNBDATA(NTEMP,2) + 1
      else if (icodmes == NSHTCD) then
        KTNBDATA(NTEMP,3) = KTNBDATA(NTEMP,3) + 1
      else if (icodmes == NMBTMP) then
        KTNBDATA(NTEMP,4) = KTNBDATA(NTEMP,4) + 1
      else if (icodmes == NTDROP) then
        KTNBDATA(NTEMP,5) = KTNBDATA(NTEMP,5) + 1
      endif

! - 1.6 - traitement des NPILOT
!.............................................................
    else if (iotp == NPILOT) then
      KTNBDATA(NPILOT,1) = KTNBDATA(NPILOT,1) + 1
      if ( icodmes == NLDPCD ) then
        KTNBDATA(NPILOT,2) = KTNBDATA(NPILOT,2) + 1
      else if (icodmes == NSHPCD) then
        KTNBDATA(NPILOT,3) = KTNBDATA(NPILOT,3) + 1
      else if (icodmes == NWPPCD) then
        KTNBDATA(NPILOT,4) = KTNBDATA(NPILOT,4) + 1
      else if (icodmes == NEWPPCD) then
        KTNBDATA(NPILOT,5) = KTNBDATA(NPILOT,5) + 1
      else if (icodmes == NMBPLT) then
        KTNBDATA(NPILOT,6) = KTNBDATA(NPILOT,6) + 1
      endif

! - 1.7 - traitement des NSATEM
!.............................................................
    else if (iotp == NSATEM) then
      read(CLSID(jobs)(6:8),'(i3)') iindic
      blsat : do jsat=1,JPXSATS
	if( (itnbsat(jsat,1) /= 0).and.(iindic == itnbsat(jsat,1)).or. &
	 &  (itnbsat(jsat,1) == 0) ) then
	    itnbsat(jsat,1) = iindic
	    itnbsat(jsat,2) = itnbsat(jsat,2) + 1
	    exit blsat
        endif
      enddo blsat
      KTNBDATA(NSATEM,1) = KTNBDATA(NSATEM,1) + 1
      itermer = int(ZDATALOC(jobs,4))
      if (icodmes == NSTMCD) then                  
        KTNBDATA(NSATEM,2) = KTNBDATA(NSATEM,2) + 1
	itrefsat(jsat,1,itermer) = itrefsat(jsat,1,itermer) + 1
      else if ( icodmes == NGTHR1 ) then
	KTNBDATA(NSATEM,3) = KTNBDATA(NSATEM,3) + 1
	itrefsat(jsat,2,itermer) = itrefsat(jsat,2,itermer) + 1
      else if ( icodmes == NGTHR2 ) then
	KTNBDATA(NSATEM,4) = KTNBDATA(NSATEM,4) + 1
	itrefsat(jsat,2,itermer) = itrefsat(jsat,2,itermer) + 1
      else if ( icodmes == NGTHRB ) then
        KTNBDATA(NSATEM,5) = KTNBDATA(NSATEM,5) + 1
! 6 = ssmi
      endif

! - 1.8 - traitement des NPAOB
!.............................................................
    else if (iotp == NPAOB) then
      KTNBDATA( NPAOB,1) = KTNBDATA( NPAOB,1) + 1

! - 1.9 - traitement des NSCATT
!.............................................................
    else if (iotp == NSCATT) then
      KTNBDATA(NSCATT,1) = KTNBDATA(NSCATT,1) + 1
    endif

  enddo boucle_obs_1


! - 2 - mise a jour entete 1
!-------------------------------------------------------------

! - 2.1 - partie integer
!.............................................................

! - 4 - impressions                       
!-------------------------------------------------------------

! - 4.1 - impressions  categorie satem                     
!.............................................................
      if ( KTNBDATA(NSATEM,2) >= 1 ) then  ! affichage satem
        write(NULOUT,412)
	do jsat=1,JPXSATS
	  if (sum(itrefsat(jsat,1,0:3)) /= 0) &
  	   &  write(NULOUT,410) itnbsat(jsat,1),itrefsat(jsat,1,0:3), &
  	   &  itnbsat(jsat,2)
        enddo
  	write(NULOUT,411) (sum(itrefsat(1:jsat,1,j)),j=0,3), &
  	 & sum(itrefsat(1:jsat,1,0:3))
      endif
      if ( KTNBDATA(NSATEM,3)+KTNBDATA(NSATEM,4) >= 1 ) then   ! affichage tovs
        write(NULOUT,413)
  	do jsat=1,JPXSATS
  	  if (sum(itrefsat(jsat,2,0:3)) /= 0) &
  	   &  write(NULOUT,410) itnbsat(jsat,1),itrefsat(jsat,2,0:3), &
  	   &  itnbsat(jsat,2)
        enddo
  	write(NULOUT,411) (sum(itrefsat(1:jsat,2,j)),j=0,3), &
  	 & sum(itrefsat(1:jsat,2,0:3))
      endif
      if ( KTNBDATA(NSATEM,5) >= 1 ) then   ! affichage tovs-brut
        write(NULOUT,414)
  	do jsat=1,JPXSATS
  	  if (itnbsat(jsat,2) /= 0) &
  	   &  write(NULOUT,410) itnbsat(jsat,1:2)
        enddo
      endif

! - 4.1 - impressions  generales
!.............................................................
      write(NULOUT,420) &
       & KTNBDATA(NSYNOP,2),KTNBDATA(NSYNOP,3),KTNBDATA(NSYNOP,4),    &
       &   KTNBDATA(NSYNOP,5),KTNBDATA(NSYNOP,1),                     &
       & KTNBDATA(NAIREP,2),KTNBDATA(NAIREP,3),KTNBDATA(NAIREP,4),    &
       &   KTNBDATA(NAIREP,1),                                        &
       & KTNBDATA(NSATOB,2),KTNBDATA(NSATOB,3),KTNBDATA(NSATOB,1),    &
       & KTNBDATA(NDRIBU,2),KTNBDATA(NDRIBU,3),KTNBDATA(NDRIBU,4),    &
       &   KTNBDATA(NDRIBU,1),                                        &
       & KTNBDATA( NTEMP,2),KTNBDATA( NTEMP,3),KTNBDATA( NTEMP,4),    &
       &   KTNBDATA( NTEMP,5),KTNBDATA( NTEMP,1),                     &
       & KTNBDATA(NPILOT,2),KTNBDATA(NPILOT,3),KTNBDATA(NPILOT,6),    &
       &   KTNBDATA(NPILOT,5),KTNBDATA(NPILOT,4),KTNBDATA(NPILOT,1),  &
       & KTNBDATA(NSATEM,2),KTNBDATA(NSATEM,3)+KTNBDATA(NSATEM,4),    &
       &   KTNBDATA(NSATEM,5),sum(KTNBDATA(NSATEM,2:4)),              &
       & KTNBDATA(NSCATT,1),KTNBDATA(NSCATT,1),                       &
       & sum(KTNBDATA(1:JPNOTP,1))


! Formats
!----------------------------------------------------------
 410 format(7x,I3,5x,4I10,I12)
 411 format(/,15x,4I10,I12)
 412 format(//,'  observations SATEM de la categorie NSATEM ',/,1x, &
      &  70('-'),/,4x,'indicatif',14x,'indicateur terre/mer',/,4x,  &
      &  'satellite        terre      mer       cote   non defini', &
      &  '    total',/)
 413 format(//,'  observations TOVS de la categorie NSATEM ',/,1x,  &
      &  70('-'),/,4x,'indicatif',14x,'indicateur terre/mer',/,4x,  &
      &  'satellite        terre      mer       cote   non defini', &
      &  '    total',/)
 414 format(//,'  observations TOVS-brut de la categorie NSATEM',/,1x, &
      &  70('-'),/,4x,'indicatif',4x,'nb d''observations')  
 420 format(//,5x,'Nombres de messages copies',50x,'total cat.',//,  &
  & ' SYNOP',6x,':',i6.0,'  SHIP',8x,':',i6.0,'  SYNOR',6x,':',i6.0, &
  &      '  RADOME',5x,':',i6.0,3x,i6.0,/,                           &
  & ' AIREP',6x,':',i6.0,'  AMDAR',7x,':',i6.0,'  ACAR',7x,':',i6.0, &
  &      23x,i6.0,/,                                                 &
  & ' SATOB',6x,':',i6.0,'  SATGEO',6x,':',i6.0,                     &
  &      43x,i6.0,/,                                                 &
  & ' BUOY',7x,':',i6.0,'  BATHY',7x,':',i6.0,'  TESAC',6x,':',i6.0, &
  &      23x,i6.0,/,                                                 &
  & ' TEMP',7x,':',i6.0,'  TEMPSHIP    :',i6.0,                      &
  &      '  TEMPDROP   :',i6.0,'  TEMPMOBIL  :',i6.0,                &
  &      3x,i6.0,/,                                                  &
  & ' PILOT',6x,':',i6.0,'  PILOTSHIP   :',i6.0,                     &
  &      '  PILOTMOBIL :',i6.0,/,' EUROPROFIL :',i6.0,               &
  &      '  PROFILER    :',i6.0,                                     &
  &      43x,i6.0,/,                                                 &
  & ' SATEM',6x,':',i6.0,'  TOVS_nesdis :',i6.0,                     &
  &      '  TOVS_brut  :',i6.0,                                      &
  &      23x,I6.0,/,                                                 &
  & ' ERS1UWI    :',i6.0,                                           &
  &      63x,i6.0,/,                                                 &
  & /,' nombre total d''observations copiees  : ',i6.0,//)

RETURN
END SUBROUTINE batodb_saisieddr

!=============================================================

SUBROUTINE batodb_saisielndiap(kobs,kotp,kcodmes,ktypins,klndiap)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  arguments
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE
USE YOMCOCTP, ONLY : NSYNOP, NSATOB,  NTEMP, NPILOT, NSATEM, NAIRCD, &
 &   NAMDAR, NACARS, NWPPCD, NSTB86, NTDROP, NGTHR1, NGTHR2, NGTHRB, &
 &   NSCAT1, NEWPPCD, NRADOH
USE YOMVNMB, ONLY : NVNUMB
implicit none

  INTEGER_M, INTENT(IN)  :: kobs, kotp, kcodmes, ktypins
  INTEGER_M, INTENT(OUT) :: klndiap(JPMXVNM)
  INTEGER_M :: icmd, jst, ival, inb, jh, iheure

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
    do jst=1,SUM(INBLNDIAP(:))
      select case (kcodmes)
        case (14)    ; icmd=11    ! anciennes LN   SYNOP=11 ou 14
        case (24)    ; icmd=21    ! anciennes LN   SHIP =21 ou 24
        case default ; icmd=kcodmes
      end select
      ival=-1
      if (LN_DIAP(jst)%code == 'PROF') ival=jst
      if ( (CLSID(kobs) == LN_DIAP(jst)%cident).and. &
        &  ((kcodmes == LN_DIAP(jst)%icodmes).or.(icmd == LN_DIAP(jst)%icodmes)) ) then
        klndiap( LN_DIAP(jst)%ivarno ) = ival
        if ( kotp == NSYNOP ) then     !------- SYNOP -------------
          if ( LN_DIAP(jst)%ivarno == NVNUMB(10) ) then      ! temp 2m
            klndiap( NVNUMB( 7) ) = ival    ! hum 2m
            klndiap( NVNUMB(63) ) = ival    ! hum spec.
          else if ( LN_DIAP(jst)%ivarno == NVNUMB(7) ) then  ! hum 2m
            klndiap( NVNUMB(63) ) = ival
          endif
        else if ( kotp == NTEMP ) then !------- NTEMP -------------
          if ( LN_DIAP(jst)%ivarno == NVNUMB(3) ) then       ! geop.
            klndiap( NVNUMB( 5) ) = ival    ! hum
            klndiap( NVNUMB( 8) ) = ival    ! temp
            klndiap( NVNUMB( 9) ) = ival    ! temp pt de rosee
            klndiap( NVNUMB(58) ) = ival    ! hum. de couche
            klndiap( NVNUMB(63) ) = ival    ! hum spec.
          else if ( LN_DIAP(jst)%ivarno == NVNUMB(8) ) then  ! temp
            klndiap( NVNUMB( 5) ) = ival
            klndiap( NVNUMB(63) ) = ival
          else if ( LN_DIAP(jst)%ivarno == NVNUMB(5) ) then  ! hum
            klndiap( NVNUMB(63) ) = ival
          endif
        endif
      endif
    enddo
  endif

RETURN
END SUBROUTINE batodb_saisielndiap

!=====================================================================

SUBROUTINE batodb_saisielndiapw(klndiap,kw,klndiapw)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    11/2001
!  input
!     klndiap  : numero dans LN_DIAP
!     kw : numero de wagon
!  output  
!     klndiapw : -1=noir listage    1=forcage    0=rien
!
!-------------------------------------------------------------

#include "tsmbkind.h"
USE YOMDB
USE BATODB_MODULE

implicit none

INTEGER_M, INTENT(OUT) :: klndiapw
INTEGER_M, INTENT(IN) :: klndiap, kw
INTEGER_M :: j, inb
REAL_B :: zval

#include "openmp_obs.h"

  klndiapw = 0
  inb=int(LN_DIAP(klndiap)%vref(1))

  select case (LN_DIAP(klndiap)%code)
  case ('PROF')
    zval = ROBODY(kw,MDBPPP)/100.
    do j=1,inb+1  ! nb de niveaux de pression
      if(zval > LN_DIAP(klndiap)%vref(j+1)) then
        klndiapw = LN_DIAP(klndiap)%vref(inb+1+j)*(-1)
        RETURN
      endif
    enddo
  end select

RETURN
END SUBROUTINE batodb_saisielndiapw

!=====================================================================

SUBROUTINE batodb_saisielnloc(kotp,kcodmes,kcsid,klnloc)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    11/2001
!     klnloc     0 : aucune action 
!               <1 : action au niveau de l'obs ou tout les wagons
!                      abs = numero dans LN_LOC
!               >1 : action au niveau du wagon - numero dans LN_LOC
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE

implicit none

INTEGER_M, INTENT(OUT) :: klnloc
INTEGER_M, INTENT(IN) :: kotp, kcodmes
character*8, INTENT(IN) :: kcsid

INTEGER_M jst

  klnloc=0
  if ( INBLNLOC > 0 ) then
    blln : do jst=1,INBLNLOC
      if (LN_LOC(jst)%iotp == kotp) then
        if ((LN_LOC(jst)%icodmes == 0).or.(LN_LOC(jst)%icodmes == kcodmes)) then
	  if ((LN_LOC(jst)%cident == '').or.(adjustl(LN_LOC(jst)%cident) == adjustl(kcsid))) then
	    klnloc=jst
            if (LN_LOC(jst)%ivarno == 0) klnloc=-jst ! tous les wagons
            RETURN
	  endif
        endif
      endif
    enddo blln
  endif

RETURN
END SUBROUTINE batodb_saisielnloc

!=====================================================================

SUBROUTINE batodb_saisielnlocw(klnloc,kvnm,kobs,kw,klnlocw)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    11/2001
!  input
!     klnloc    0 : aucune action 
!              <1 : action au niveau de l'obs soit tous les wagons
!                      abs = numero dans LN_LOC
!     kvnm : type de variable 
!     kobs : numero de l'obs
!     kw : numero du wagon
!  output  
!     klnlocw : -1=noir listage    1=forcage    0=rien
!
!     klnpos
!-------------------------------------------------------------

#include "tsmbkind.h"
USE YOMDB
USE BATODB_MODULE

implicit none

INTEGER_M, INTENT(OUT) :: klnlocw
INTEGER_M, INTENT(IN) :: klnloc, kvnm, kobs, kw
INTEGER_M :: j, iln, ilnpos, inb
REAL_B :: zval, zlat, zlon

#include "openmp_obs.h"

  ilnpos = klnloc
  klnlocw = 0

  iln=iabs(ilnpos)

  select case (LN_LOC(iln)%code)
  case ('')
    if ( ilnpos < 0 ) then
      klnlocw = LN_LOC(iln)%iaction
    else
      if (LN_LOC(iln)%ivarno == kvnm) klnlocw=LN_LOC(iln)%iaction
    endif
  case ('PPPP')
    zval = ROBODY(kw,MDBPPP)
    do j=1,20
      if (LN_LOC(iln)%vref(j) == 0) RETURN
      if (LN_LOC(iln)%vref(j) == zval) then
        klnlocw=LN_LOC(iln)%iaction
        RETURN
      endif
    enddo
  case ('ZONB')
    zlat = ZOBIN(IADRO(kobs)+NCILAT)
    zlon = ZOBIN(IADRO(kobs)+NCILON)
    if ( (zlat < LN_LOC(iln)%vref(1)).or.(zlat > LN_LOC(iln)%vref(2)).or. &
       & (zlon < LN_LOC(iln)%vref(3)).or.(zlon > LN_LOC(iln)%vref(4)) )  &
       &   klnlocw=LN_LOC(iln)%iaction
  case ('ZONC')
    zlat = ZOBIN(IADRO(kobs)+NCILAT)
    zlon = ZOBIN(IADRO(kobs)+NCILON)
    if ( (zlat < LN_LOC(iln)%vref(1)).or.(zlat > LN_LOC(iln)%vref(2)).or. &
       & ((zlon > LN_LOC(iln)%vref(3)).and.(zlon < LN_LOC(iln)%vref(4))) )  &
       &   klnlocw=LN_LOC(iln)%iaction
  case ('TOVS')
    if (LN_LOC(iln)%ivarno /= int(ZDATALOC(kobs,11))) RETURN
    zval = ROBODY(kw,MDBPPP)
    do j=1,20
      if (LN_LOC(iln)%vref(j) == 0) RETURN
      if (LN_LOC(iln)%vref(j) == zval) then
	klnlocw=LN_LOC(iln)%iaction
	RETURN
      endif
    enddo
  case ('PROF')
    inb=int(LN_LOC(iln)%vref(1))
    zval = ROBODY(kw,MDBPPP)/100.
    do j=1,inb+1  ! nb de niveaux de pression
      if(zval > LN_LOC(iln)%vref(j+1)) then
	klnlocw = LN_LOC(iln)%vref(inb+1+j)*(-1)
	RETURN
      endif
    enddo
  end select

RETURN
END SUBROUTINE batodb_saisielnlocw
