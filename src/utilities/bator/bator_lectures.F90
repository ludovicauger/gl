!=============================================================
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  Sous-programmes 
!     bator_lecobsoul, bator_lecobsoul0
!     bator_lecbufr, bator_lecbufr0
!     bator_lecgrib
!     bator_leclndiap   : lecture liste noire
!     bator_leclloc : lecture liste locale  LISTE_LOC
!     bator_leclnchaine
!=============================================================

SUBROUTINE bator_lecobsoul(kfic,kobs,kw)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
! 
!  Sous-programmes utilises
!     bator_util : orders
!  Valeurs, Tableaux modifies
!     CLSID, INBOTP
!-------------------------------------------------------------
! Modification
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE
implicit none
INTEGER(KIND=JPIM), INTENT(IN) :: kfic              
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs, kw
INTEGER(KIND=JPIM) :: j,jobs ,jw ,ival , iw, ii, isup, ilw, ilnsup, kw0
REAL(KIND=JPRB), allocatable :: ztempo(:,:) 
REAL(KIND=JPRB) :: ZHOOK_HANDLE, val
CHARACTER(len=15) :: nomfic

! - 1 - initialisations
!--------------------------------------
IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL',0,ZHOOK_HANDLE)
if (TREF_FICOBS(kfic)%nomfic /= '') then
  write(nomfic,'(''OBSOUL.'',a8)') TREF_FICOBS(kfic)%nomfic
else
  nomfic='OBSOUL'
endif

! - 2 - initialisations
!--------------------------
allocate ( ztempo (JPNBWM,TREF_FICOBS(kfic)%ilwag) )
ilw=TREF_FICOBS(kfic)%ilwag
ilnsup=TREF_FICOBS(kfic)%ilsup
kw0=kw

! - 3 - ouverture du fichier issu de l'extraction
!       lectures initiales
!-------------------------------------------------------------
open (NULOBI,FILE=nomfic,FORM='FORMATTED',STATUS='OLD',ERR=901)
 
read (NULOBI,*,ERR=902) ival,ival

! lecture   format obsoul historique sans bloc 200 
!--------------------------------------------------
if ( ilnsup == 0 )  then    
  write(NULOUT,*) 'Lecture historique - sans bloc 200'
  do jobs=1,TREF_FICOBS(kfic)%nbobs
    read (NULOBI,*,ERR=902,END=100) &
      & ZENT(kobs+1,NCIRLN),ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
      & ZENT(kobs+1,NCILAT),ZENT(kobs+1,NCILON),CLSID(kobs+1),       &
      & ZENT(kobs+1,NCIDAT),ZENT(kobs+1,NCIETM),ZENT(kobs+1,NCIALT), &
      & ZENT(kobs+1,NCINLV),ZENT(kobs+1,NCIRFL),ZENT(kobs+1,NCISTD), &
      & ((ztempo(jw,j),j=1,ilw),jw=1,int(ZENT(kobs+1,NCINLV)))

    do jw=1,int(ZENT(kobs+1,NCINLV))
      ZWAGON (kw+jw,:)=ztempo(jw,:)
    enddo
    kw=kw+int(ZENT(kobs+1,NCINLV))
    if (kw-kw0 > TREF_FICOBS(kfic)%nbwag) go to 903
    kobs=kobs+1
  enddo

! lecture   format obsoul historique avec bloc 200 
!----------------------------------------------------
else if ( ilnsup == -999 ) then
  write(NULOUT,*) 'Lecture historique - avec bloc 200 en nombre variable'
  do jobs=1,TREF_FICOBS(kfic)%nbobs
    read (NULOBI,*,ERR=902,END=100) &
      & ZENT(kobs+1,NCIRLN),ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
      & ZENT(kobs+1,NCILAT),ZENT(kobs+1,NCILON),CLSID(kobs+1),       &
      & ZENT(kobs+1,NCIDAT),ZENT(kobs+1,NCIETM),ZENT(kobs+1,NCIALT), &
      & ZENT(kobs+1,NCINLV),ZENT(kobs+1,NCIRFL),ZENT(kobs+1,NCISTD), &
      & ((ztempo(jw,j),j=1,ilw),jw=1,int(ZENT(kobs+1,NCINLV)))
    ii=0
    do jw=1,int(ZENT(kobs+1,NCINLV))
      if (ztempo(jw,1) == 200) then
        do j=2,ilw
          ii=ii+1
          ZENTSUP(kobs+1,ii) = ztempo(jw,j)
        enddo
        ZENT(kobs+1,NCINLV)=ZENT(kobs+1,NCINLV)-1
      else
        kw=kw+1
        ZWAGON (kw,:)=ztempo(jw,:)
      endif
    enddo
    if (kw-kw0 > TREF_FICOBS(kfic)%nbwag ) go to 903
    kobs=kobs+1
  enddo

! lecture   format obsoul historique avec bloc 200 - fixe
!---------------------------------------------------------
else if ( ilnsup < 0 ) then
  write(NULOUT,*) 'Lecture historique - avec bloc 200 en nombre fixe'
  do jobs=1,TREF_FICOBS(kfic)%nbobs
    read (NULOBI,*,ERR=902,END=100) &
      & ZENT(kobs+1,NCIRLN),ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
      & ZENT(kobs+1,NCILAT),ZENT(kobs+1,NCILON),CLSID(kobs+1),       &
      & ZENT(kobs+1,NCIDAT),ZENT(kobs+1,NCIETM),ZENT(kobs+1,NCIALT), &
      & ZENT(kobs+1,NCINLV),ZENT(kobs+1,NCIRFL),ZENT(kobs+1,NCISTD), &
      & ((ztempo(jw,j),j=1,ilw),jw=1,int(ZENT(kobs+1,NCINLV)))

    do j=1,iabs(ilnsup)
      iw = ((j-1)/(ilw-1))+1
      ii = ((ilw-1)*(1-iw))+1
      ZENTSUP(kobs+1,j) = ztempo(iw,j+ii)
    enddo
    isup = ((iabs(ilnsup)-1)/(ilw-1)) + 1
    ZENT(kobs+1,NCINLV)=ZENT(kobs+1,NCINLV)-isup
    do jw=1,int(ZENT(kobs+1,NCINLV))
      ZWAGON (kw+jw,:)=ztempo(jw+isup,:)
    enddo
    kw=kw+int(ZENT(kobs+1,NCINLV))
    if (kw-kw0 > TREF_FICOBS(kfic)%nbwag) go to 903
    kobs=kobs+1
  enddo

! lecture    format obsoul 1 bloc 200 taille variable
!-------------------------------------------------------
else
  write(NULOUT,*) 'Lecture historique - 1 bloc 200 de taille variable'
  do jobs=1,TREF_FICOBS(kfic)%nbobs
    read (NULOBI,*,ERR=902,END=100) &
      & ZENT(kobs+1,NCIRLN),ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
      & ZENT(kobs+1,NCILAT),ZENT(kobs+1,NCILON),CLSID(kobs+1),       &
      & ZENT(kobs+1,NCIDAT),ZENT(kobs+1,NCIETM),ZENT(kobs+1,NCIALT), &
      & ZENT(kobs+1,NCINLV),ZENT(kobs+1,NCIRFL),ZENT(kobs+1,NCISTD), &
      & (ZENTSUP(kobs+1,j),j=1,ilnsup+1),                        &
      & ((ZWAGON(kw+jw,j),j=1,ilw),jw=1,int(ZENT(kobs+1,NCINLV)))
    kw=kw+int(ZENT(kobs+1,NCINLV))
    if (kw-kw0 > TREF_FICOBS(kfic)%nbwag) go to 903
    kobs=kobs+1
  enddo
endif

read (NULOBI,*,END=200) ztempo(1,1)
  write(NULOUT,*) 'WARNING : incoherence nbobs sur refdata : ', TREF_FICOBS(kfic)%format, &
    & '-',TREF_FICOBS(kfic)%nomfic
200 continue

! arret lecture sur fin de fichier
100 continue
if ( TREF_FICOBS(kfic)%nbobs /= jobs-1 ) then
  write(NULOUT,*) 'WARNING : incoherence nbobs sur refdata : ', TREF_FICOBS(kfic)%format, &
    & '-',TREF_FICOBS(kfic)%nomfic
  TREF_FICOBS(kfic)%nbobs = jobs-1
endif

close(NULOBI)
deallocate ( ztempo )

IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL',1,ZHOOK_HANDLE)
RETURN

!---------- Gestion des erreurs -------------------------------
901  continue
write(NULOUT,*) 'ERR : bator_lecobsoul : erreur ouverture ', nomfic
STOP 1

902  continue
write(NULOUT,*) 'ERR : bator_lecobsoul : erreur lecture OBSOUL ',jobs
STOP 1

903  continue
write(NULOUT,*) 'ERR : bator_lecobsoul : nb wagon > valeur refdata '
call flush(NULOUT)
STOP 1

END SUBROUTINE bator_lecobsoul

!===============================================================================

SUBROUTINE bator_lecobsoul0(kfic)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!  Objet : lecture preliminaire  
!  Valeur modifiee : INBOBS, INBWAG
!  arguments : klw = longueur d'un wagon = 5 si pas de refdata
!              klnsup = longueur entete complementaire 
!                    <0 -> ancien format (200 x x x x)*klnsup
!                          nouveau 200 x x x   (nb x = klnsup)
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCOCTP, ONLY : NSATOB, NGTHRB, NSCATT, NSTB87, NSSMI
USE BATOR_MODULE

implicit none
INTEGER(KIND=JPIM), INTENT(IN) :: kfic
INTEGER(KIND=JPIM) :: ival, inbw, j, iotp, ioch, icodmes, itb(0:3)
INTEGER(KIND=JPIM) :: ilnsup
CHARACTER(len=8) :: cval
CHARACTER(len=15) :: nomfic
REAL(KIND=JPRB) :: zval
REAL(KIND=JPRB), allocatable :: ztval(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! - 1 - ouverture du fichier issu de l'extraction
!       lecture initiale pour determiner le nb de donnees
!-------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL0',0,ZHOOK_HANDLE)

if (TREF_FICOBS(kfic)%nomfic /= '') then
  write(nomfic,'(''OBSOUL.'',a8)') TREF_FICOBS(kfic)%nomfic
else
  nomfic='OBSOUL'
endif
if ( TREF_FICOBS(kfic)%nbobs > 0 ) then  ! lecture initiale pas indispensable

  write(NULOUT,*) 'Pas de lecture initiale '
  INBOBS = INBOBS + TREF_FICOBS(kfic)%nbobs
  INBWAG = INBWAG + TREF_FICOBS(kfic)%nbwag

else  ! lecture initiale

  TREF_FICOBS(kfic)%nbobs=0
  TREF_FICOBS(kfic)%nbwag=0
  itb(:)=0
  allocate ( ztval(5) )
  open (NULOBI,FILE=nomfic,FORM='FORMATTED',STATUS='OLD',ERR=901)
  read (NULOBI,*,ERR=902,END=200) ival,ival
100 continue
  read (NULOBI,*,ERR=902,END=200) &
   & ival,iotp,ioch,zval,zval,cval,ival,ival,zval,inbw,ival,ival, &
   & (ztval(:),j=1,inbw)  
!x   & (ival,zval,zval,zval,ival,j=1,inbw)  
  TREF_FICOBS(kfic)%nbwag=TREF_FICOBS(kfic)%nbwag+inbw
  TREF_FICOBS(kfic)%nbobs=TREF_FICOBS(kfic)%nbobs+1
  icodmes = mod(ioch,1000)
  if (icodmes == NGTHRB) then
    inbw=inbw-3 ; itb(3)=1
  elseif ((iotp == NSATOB).and.(icodmes == NSTB87)) then
    inbw=inbw-1 ; itb(1)=1
  elseif (iotp == NSCATT) then
    inbw=inbw-1 ; itb(1)=1
  elseif (icodmes == NSSMI) then
    inbw=inbw-2 ; itb(2)=1
  else
    itb(0)=1
  endif
  go to 100
200 continue
  deallocate ( ztval )
  if ( sum(itb(:)) > 1 ) then
    ilnsup = -999
  else
    ilnsup = 0
    do j=1,3
      ilnsup = max(ilnsup,itb(j)*j)
    enddo
    ilnsup = ilnsup*(5-1)*(-1)
  endif
  TREF_FICOBS(kfic)%ilwag=5
  TREF_FICOBS(kfic)%ilsup=ilnsup
  INBWAG = INBWAG + TREF_FICOBS(kfic)%nbwag
  INBOBS = INBOBS + TREF_FICOBS(kfic)%nbobs

endif
write(NULOUT,601) nomfic,TREF_FICOBS(kfic)%nbobs, &
 & TREF_FICOBS(kfic)%nbwag

close(NULOBI)

IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL0',1,ZHOOK_HANDLE)
RETURN

! ----- formats
601 format(/,'fichier ',a15,' : INBOBS = ',i8,' INBWAG = ',i8)

!---------- Gestion des erreurs -------------------------------
901  continue
write(NULOUT,*) 'ERR : bator_lecobsoul0 : erreur ouverture ', nomfic
STOP 1

902  continue
write(NULOUT,*) 'ERR : bator_lecobsoul0 : erreur lecture OBSOUL ',INBOBS
STOP 1

END SUBROUTINE bator_lecobsoul0

!===============================================================================

SUBROUTINE bator_lecbufr(kfic,kobs,kw)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS    06/2004
!  Objet : appel du programme de decodage ad-hoc
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE
USE bufr_module

implicit none
INTEGER(KIND=JPIM), INTENT(IN) :: kfic    
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs,kw
CHARACTER(len=13) nomfic
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LECBUFR',0,ZHOOK_HANDLE)

! decodage du buffer
!---------------------
write(nomfic,'(''BUFR.'',a8)') TREF_FICOBS(kfic)%nomfic
select case (TREF_FICOBS(kfic)%type)
case ('airs')
  call bator_lbufr_airs(nomfic,kobs,kw)
case ('aqua')
  call bator_lbufr_airs_amsua(nomfic,kobs,kw)
case ('geowind')
    call bator_lbufr_geowind(nomfic,kobs,kw)
case ('sev')
  call bator_lbufr_sev(nomfic,kobs,kw)
case ('qscat')
  call bator_lbufr_qscat(nomfic,kobs,kw)
end select

IF (LHOOK) CALL DR_HOOK('BATOR_LECBUFR',1,ZHOOK_HANDLE)
RETURN

END SUBROUTINE bator_lecbufr

!===============================================================================

SUBROUTINE bator_lecbufr0(kfic)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS    02/2005
!  Objet : lecture preliminaire 
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE
USE bufr_module

implicit none
INTEGER(KIND=JPIM), INTENT(IN) :: kfic
INTEGER(KIND=JPIM) :: iret, iword, inbloc, inbsaut, nbw, inbsup
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(len=13) :: nomfic  

IF (LHOOK) CALL DR_HOOK('BATOR_LECBUFR0',0,ZHOOK_HANDLE)
 
! lecture du bufr
!----------------------------------
  inbloc=0
  iret=0
  write(nomfic,'(''BUFR.'',a8)') TREF_FICOBS(kfic)%nomfic
  call pbopen(NULOBI,trim(nomfic),'r',iret)
  if (iret /= 0) then
    write(NULOUT,801); STOP 1
  endif
  iret=0
100 continue
  call pbbufr(NULOBI,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(NULOUT,802); STOP 1
  endif
  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if (iret /= 0) then
    write(NULOUT,803); STOP 1
  endif
  iret=0
  inbloc=inbloc+ksup(6)
  go to 100
200 continue
  call pbclose(NULOBI,iret)

! determination du nombre de wagons
!---------------------------------------------
  inbsaut=1
  TREF_FICOBS(kfic)%ilwag=5
  select case (TREF_FICOBS(kfic)%type)
  case ('airs')
    if (NBSAUT /= 0) ITNBSAUT(11)=NBSAUT
    inbsaut=ITNBSAUT(11)
    nbw=324 ; inbsup=11
  case ('aqua')
    nbw=15 ; inbsup=10
  case ('geowind')
    nbw=2 ; inbsup=8
  case ('sev')
    nbw=8 ; inbsup=7
  case ('qscat')
    nbw=8 ; inbsup=4
  case default
    write(NULOUT,701) TREF_FICOBS(kfic)%type
    stop 1
  end select
  inbloc=nint(inbloc/real(inbsaut))
  INBOBS=INBOBS+inbloc
  INBWAG=INBWAG+inbloc*nbw
  TREF_FICOBS(kfic)%nbobs=inbloc
  TREF_FICOBS(kfic)%nbwag=inbloc*nbw
  TREF_FICOBS(kfic)%ilsup=inbsup
  write(NULOUT,601) nomfic,inbloc,inbloc*nbw

IF (LHOOK) CALL DR_HOOK('BATOR_LECBUFR',1,ZHOOK_HANDLE)
RETURN

! - 7 - formats
!---------------------------------
601 format(/,'fichier ',a15,' : INBOBS = ',i8,' INBWAG = ',i8)
701 format(/,'ERR : type bufr inconnu   cf refdata : ',a8,/)
801 format(/,'ERR : lecbufr0  Pb ouverture ',/)
802 format(/,'ERR : lecbufr0  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr0  Pb lecture bus012 ',/)

END SUBROUTINE bator_lecbufr0

!===============================================================================

SUBROUTINE bator_lecgrib(ctype)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS    07/2004
!          appel du programme de decodage ad-hoc
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

implicit none
CHARACTER(len=8), INTENT(IN) :: ctype
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LECGRIB',0,ZHOOK_HANDLE)
 
! decodage du buffer
!---------------------
if (trim(ctype) == 'sev' ) then  ! voir avec GRIB.xxx
  call bator_lgrib_sev
endif

IF (LHOOK) CALL DR_HOOK('BATOR_LECGRIB',1,ZHOOK_HANDLE)
RETURN

END SUBROUTINE bator_lecgrib

!===============================================================================

SUBROUTINE bator_leclndiap

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000

!  Sous-programmes utilises
!  Valeurs, Tableaux modifies
!-------------------------------------------------------------
! format de LISTE_NOIRE_DIAP
!   champ 1 : type d'observation                   : LN_DIAP(x)%iotp
!   champ 2 : code message format lettre simplifie : pas lu
!   champ 3 : code message                         : LN_DIAP(x)%icodmes
!   champ 4 : numero de variable "NVNUMB"          : LN_DIAP(x)%ivarno
!   champ 5 : indicatif                            : LN_DIAP(x)%cident
!   champ 6 : date - non utilise                   : pas lu
! facultatif
!   champ 7 : code indicatif de ce qui suit
!     PROF2 definition de 3 couches avec 2 niveaux de pression
!   suite des infos
!     PROF2 -> xxxx xxxx x x x xxxx=pression x=1 (action) Hxx
!        Hxx xx= heure reseau  facultatif
!-------------------------------------------------------------
! Modifications 
!    09/02/2000 : D. Puech : changement liste noire 
!        ajout de la valeur du code message dans LISTE_NOIRE_DIAP
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE

implicit none
INTEGER(KIND=JPIM) :: ivg, j, il
character :: chaine*180
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LECLNDIAP',0,ZHOOK_HANDLE)
INBLNDIAP(:)=0
LN_DIAP(:)%iaction=0 ! blacklistage
LN_DIAP(:)%code=''
LN_DIAP(:)%cident=''
do j=1,20
  LN_DIAP(:)%vref(j)=-1
enddo
il=0

! - 1 - ouverture/lecture du fichier LISTE_NOIRE_DIAP
!-------------------------------------------------------------
open (NULFLN,FILE='LISTE_NOIRE_DIAP',FORM='FORMATTED',STATUS='OLD',IOSTAT=ivg)
 
if ( ivg /= 0 ) then
  write (NULOUT,801) ivg
else
  do
    il=il+1
    2     continue
    read (NULFLN,FMT=100,ERR=2,END=1)    &
     & LN_DIAP(il)%iotp,                 &! type d'observation (NCMOTP)
     & LN_DIAP(il)%icodmes,              &! code message (NCMOCH)
     & LN_DIAP(il)%ivarno,               &! numero de variable (NCMVNM)
     & LN_DIAP(il)%cident,               &! indicatif 
     & chaine  
    INBLNDIAP(LN_DIAP(il)%iotp) = INBLNDIAP(LN_DIAP(il)%iotp) + 1
    if ((chaine(1:1) /= '').and.(chaine(1:1) /= '!')) &
     & call bator_leclnchaine(chaine,il,0)  
  enddo
endif
1 continue
close (NULFLN)

IF (LHOOK) CALL DR_HOOK('BATOR_LECLNDIAP',1,ZHOOK_HANDLE)
RETURN

!---------- Formats -------------------------------------------
100 format(i2,1x,10x,1x,i3,1x,i3,1x,a8,1x,8x,1x,180a)
801 format(//,' Warning : Ouverture LISTE_NOIRE_DIAP impossible :  ' &
 & 'Code : ',I13,//)  

!---------- Gestion des erreurs -------------------------------

END SUBROUTINE bator_leclndiap

!===============================================================================

SUBROUTINE bator_leclloc

!--------------------------------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    11/2001

!    lecture du fichier  LISTE_LOCALE  
!      format du fichier  action = a1, obstype = i3, codetype = i4, ident = a9 
!      + facultatif    code producteur i4 (cycle 26)
!       varno = i4, code/nbcode = a4i1 , nbcode*valeur = nbcode*i8
!      action =   N=black-liste (=0 defaut)   O=forcage (=1)   E=elimination (=-1)
!      code=PPPP -> niveaux tranche de pression, numero canal pour sat

!--------------------------------------------------------------------------------------
! Modifications  
!--------------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE
implicit none

character :: chaine*180, cc*1, cvarno*3
INTEGER(KIND=JPIM) :: il,in,ivg,j
REAL(KIND=JPRB) :: ZHOOK_HANDLE
 
IF (LHOOK) CALL DR_HOOK('BATOR_LECLLOC',0,ZHOOK_HANDLE)
LELIM=.false.
LN_LOC(:)%code=''
LN_LOC(:)%cident=''
LN_LOC(:)%ivarno=-999
do j=1,20
  LN_LOC(:)%vref(j)=0
enddo
il=0
open (NULFLN,FILE='LISTE_LOC',FORM='FORMATTED',STATUS='OLD',IOSTAT=ivg)

if ( ivg /= 0 ) then
  write (NULOUT,801) 
else
  do in=1,5
    read (NULFLN,*) 
  enddo
  ligne : do  ! lecture du fichier
    il=il+1
! lecture des donnees obligatoires
!------------------------------------
    read (NULFLN,'(a1,i3,i4,a9,i4,1x,a3,1x,180a)',IOSTAT=ivg,END=1) cc,           &
     & LN_LOC(il)%iotp,LN_LOC(il)%icodmes,LN_LOC(il)%cident,LN_LOC(il)%iprod, &
     & cvarno, chaine  
     if ( cvarno /= '   ') read(cvarno,'(i3)') LN_LOC(il)%ivarno
    if ( ivg > 0 ) then
      write (NULOUT,802) ivg
      stop 2
    endif
! lecture des donnees facultatives
!----------------------------------------------
    select case (cc)
      case ('N')  ; LN_LOC(il)%iaction=0   ! blacklist
      case ('E')  
        LN_LOC(il)%iaction=-1  ! elimination
	LELIM = .true.
      case ('O')  ; LN_LOC(il)%iaction=1   ! forcage
    end select
    if ((chaine(1:1) /= '').and.(chaine(1:1) /= '!')) &
     & call bator_leclnchaine(chaine,il,1)  
  enddo ligne
endif
1 continue
close(NULFLN)
INBLNLOC=il-1

IF (LHOOK) CALL DR_HOOK('BATOR_LECLLOC',1,ZHOOK_HANDLE)
RETURN

!---------- Formats -------------------------------------------
801 format(//,' Warning : pas de fichier LISTE_LOC ',//)
802 format(//,' ERR : pb de format sur LISTE_LOC ',i10,//)

END SUBROUTINE bator_leclloc

!===============================================================================

SUBROUTINE bator_leclnchaine(chaine,kl,ktype)

!--------------------------------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    06/2002
! 
!    decodage chaine  liste noire
! 
!--------------------------------------------------------------------------------------
! Modifications  
!--------------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE

implicit none

character :: chaine*180
INTEGER(KIND=JPIM) :: kl,ktype
INTEGER(KIND=JPIM) :: i0,in,ireso,iheure, inbcode
TYPE(TAB_LN) :: YL_TAB_LOC(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
 
IF (LHOOK) CALL DR_HOOK('BATOR_LECLNCHAINE',0,ZHOOK_HANDLE)
if (ktype == 0) then
  YL_TAB_LOC(1)=LN_DIAP(kl)
else
  YL_TAB_LOC(1)=LN_LOC(kl)
endif
i0=1
if ( chaine(1:1) /= 'H' ) then
  YL_TAB_LOC(1)%code=chaine(1:4)
  read(chaine(5:5),'(i1)') inbcode
  if (YL_TAB_LOC(1)%code /= 'PROF') then
    do in=1,inbcode
      i0=6+(in-1)*8
      read(chaine(i0:i0+8),*) YL_TAB_LOC(1)%vref(in)
    enddo
    i0=6+inbcode*8 + 2
  else
    YL_TAB_LOC(1)%vref(1)=inbcode
    do in=1,inbcode
      i0=6+(in-1)*8
      read(chaine(i0:i0+8),*) YL_TAB_LOC(1)%vref(in+1)
    enddo
    do in=1,inbcode+1
      i0=6+(inbcode)*8+(in-1)*2
      read(chaine(i0:i0+1),*) YL_TAB_LOC(1)%vref(in+inbcode+1)
    enddo
    i0=6+inbcode*8+(inbcode+1)*2 + 2
  endif
  if (ktype == 0) then
    LN_DIAP(kl)=YL_TAB_LOC(1)
  else
    LN_LOC(kl)=YL_TAB_LOC(1)
  endif
endif

if ((chaine(i0:i0) == ' ').or.(chaine(i0:i0) == '!')) then
   if(LHOOK) CALL DR_HOOK('BATOR_LECLNCHAINE',1,ZHOOK_HANDLE)
   return
endif

if (chaine(i0:i0) /= 'H') then
  write(NULOUT,*) 'Attention : revoir ecriture LISTE_LOC'
  IF (LHOOK) CALL DR_HOOK('BATOR_LECLNCHAINE',1,ZHOOK_HANDLE)
  return
endif
ireso=1
do while (chaine(i0:i0) == 'H')
  read(chaine(i0+1:i0+2),*) iheure
  if (iheure == NRESO) ireso=0
  i0=i0+4
enddo
if (kl > 1) kl=kl-ireso

IF (LHOOK) CALL DR_HOOK('BATOR_LECLNCHAINE',1,ZHOOK_HANDLE)
RETURN
END SUBROUTINE bator_leclnchaine

!===============================================================================

SUBROUTINE bator_lecrefdata(knbfic)

!--------------------------------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    06/2002
! 
!    decodage fichier refdata
!    initialisation TREF_FICOBS 
!--------------------------------------------------------------------------------------
! Modifications  
!--------------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE

implicit none
INTEGER(KIND=JPIM), INTENT(OUT) :: knbfic
INTEGER(KIND=JPIM) :: j, iret
CHARACTER(len=256) :: cl_env
CHARACTER(len=200) :: chaine(10)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LECREFDATA',0,ZHOOK_HANDLE)
TREF_FICOBS(:)%nomfic=""; TREF_FICOBS(:)%type=""; chaine(:)=""
knbfic=1 ; j=1
open(NULOBI,FILE='refdata',FORM='FORMATTED',STATUS='OLD',IOSTAT=iret)
read(NULOBI,'(a8,1x,a8,1x,a16,1x,i8,1x,i2,1x,a200)',IOSTAT=iret) &
    & TREF_FICOBS(j)%nomfic,TREF_FICOBS(j)%format,TREF_FICOBS(j)%type, &
    & TREF_FICOBS(j)%date,TREF_FICOBS(j)%heure,chaine(j)
if (TREF_FICOBS(j)%type(1:3) == "200") then   ! test ancien format  
  rewind(NULOBI)
  read(NULOBI,'(a8,1x,a8,1x,i8,1x,i2,1x,a200)',IOSTAT=iret) &
     & TREF_FICOBS(j)%type,TREF_FICOBS(j)%format,TREF_FICOBS(j)%date, &
     & TREF_FICOBS(j)%heure,chaine(j)
  TREF_FICOBS(j)%nomfic=TREF_FICOBS(j)%type
endif
if (iret /= 0) then   ! seul cas possible = obsoul -> init implicite
  TREF_FICOBS(j)%format='OBSOUL' 
  call getenv('ODB_ANALYSIS_DATE', cl_env)
    read(cl_env(1:8),'(i8)') NDATE
  call getenv('ODB_ANALYSIS_TIME', cl_env)
    read(cl_env(1:8),'(i8)') NRESO
    NRESO=NRESO/10000
else  ! possibilite plusieurs fichiers 
  do while (iret == 0)
    j=j+1
    read(NULOBI,'(a8,1x,a8,1x,a16,1x,i8,1x,i2,1x,a200)',IOSTAT=iret) &
       & TREF_FICOBS(j)%nomfic,TREF_FICOBS(j)%format,TREF_FICOBS(j)%type, &
       & TREF_FICOBS(j)%date,TREF_FICOBS(j)%heure,chaine(j)
    if( iret == 0) then
      if ((TREF_FICOBS(j)%date /= TREF_FICOBS(1)%date).or. &
      &   (TREF_FICOBS(j)%heure /= TREF_FICOBS(1)%heure)) then
        write(NULOUT,801) j,TREF_FICOBS(j)%date,TREF_FICOBS(j)%heure
	j=j-1
      endif
    endif
  enddo
  knbfic=j-1
  NDATE=TREF_FICOBS(1)%date ; NRESO=TREF_FICOBS(1)%heure   
endif
close(NULOBI)
do j=1,knbfic
  if ( chaine(j) /= '' ) then
    read (chaine(j),*) TREF_FICOBS(j)%nbobs,TREF_FICOBS(j)%nbwag, &
      & TREF_FICOBS(j)%ilwag,TREF_FICOBS(j)%ilsup
  else
    TREF_FICOBS(j)%nbobs=-999; TREF_FICOBS(j)%nbwag=-9
    TREF_FICOBS(j)%ilwag=5; TREF_FICOBS(j)%ilsup=0
  endif
enddo

IF (LHOOK) CALL DR_HOOK('BATOR_LECREFDATA',1,ZHOOK_HANDLE)
RETURN

! formats
!------------
801 format('ERR : lecrefdata  incoherence de date  ligne ',i2,3x,i8,'-',i2)

END SUBROUTINE bator_lecrefdata

!=============================================================
!**** *BATOR_LAMFLAG* - Select C+I observations and flag them
!-----------------------------------------------------------------------
!   PURPOSE
!   ---------
!     This subroutine signals those reports in ODB which are needed
!     for ALADIN data assimilation input.  
!
!   METHOD
!   --------------
!     This subroutine is able to work in two modes, controlled by logical
!     key LOBSONLY.
!
!     -Selection based on geographical position and observation
!      type (LOBSONLY=.F.).
!      In this mode the program scans through ODB for reports and if
!      the logical key for the observation type of a report is .T. 
!      (see namelist NAMFOBS) and it is inside the C+I zone, then
!      the following values will be put into ODB:
!        subtype@hdr=1
!        trlat@hdr=Y coordinate of report on the model grid
!        trlon@hdr=X coordinate of report on the model grid
!
!      If the LVAR=.F. (CANARI case), then reports in a CANZONE size
!      zone around the C+I domain are also accepted. The coordinates
!      can be computed in two ways: if LNEWGEOM=.F., then the origin of
!      the coordinate system is the "SW" corner of the whole domain 
!      otherwise the 
!      origin of the coordinate system is the centre of the C+I zone. 
!      For the rest of the reports the following values will be set:
!        subtype@hdr=0
!        trlat@hd=RMDI 
!        trlon@hdr=RMDI
! 
!      (For RMDI see module YOMANCS)
!
!     -Selection based on observation type only (LOBSONLY=.T.).
!      In this case the program scans through ODB for reports and 
!      if the logical key for the observation type of a report is .T. 
!      then the following value will be put into ODB:
!        subtype@hdr=1
!
!      Otherwise subtype will have a zero value:
!        subtype@hdr=0
!
!   NAMELISTS
!   ------------
!     For namelist description please see program documentation.
!
!   AUTHOR
!   ---------
!     W. SADIKI  2001-07
!   MODIFICATIONS
!   ---------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     S. KERTESZ 2001-09-28  rearrangement and selection based on obs type 
!     Z. SAHLAOUI  02-04-01  phase to CY25
!     S. KERTESZ 2002-07-05  fixing bugs
!     C. FISCHER 2002-09-19  plug in the model library geometry EGG* and 
!                            change SUBTYPE into ZONE
!     C. FISCHER 2002-10-10  introduce REDZONE (reduction inside C+I border)
!     C. FISCHER 2003-04-09  phase to CY26
!     C. FISCHER 2004-03-31  4 redzones (one for each border)
!     Z. SAHLAOUI 2004-10-14 explicit SW corner as origin of the coordinate 
!                            system when LNEWGEOM=.F.
!     JD. Gril 24-Nov-2004   Modifs for Mercator Rotated Tilted
!     C. Fischer 2005-04-29  Add new obstypes to cope with Arome
!     D. Puech               bator adaptation
!=============================================================

SUBROUTINE bator_lamflag

!-------------------------------------------------------
!  Declaration of variables
!-------------------------------------------------------

USE YOMDB
USE BATOR_MODULE
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE EGGANGLES , ONLY : ANGLE_DOMAIN
USE EGGPACK  , ONLY : LOLA,PARAM_PROJ,XY,LATLON_TO_XY,REF_DATAS, &
 & XY_STD_TO_NEW_ORIGIN,INFO_PP_PRINT
USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), PARAMETER :: JPOBST=15
LOGICAL :: LVAR,LNEWGEOM,LOBSONLY
LOGICAL :: LSYNOP,LAIREP,LSATOB,LDRIBU,LTEMP,LPILOT,LSATEM,LPAOB,LSCATT
LOGICAL :: LSLIMB,LOBT11,LOBT12,LRADAR,LOBT14,LOBT15
LOGICAL :: LLOBSOK,LLOBSCHK(1:JPOBST)
LOGICAL :: LMRT
CHARACTER(LEN=80) :: CL_CN  
INTEGER(KIND=JPIM) :: INFO(2), JOBS, INBOBSVAR, INBOBSOI, IN=13 ,  KULOUT=6
INTEGER(KIND=JPIM) :: NDLUN, NDLUX, NDGUX, NDGUN, IOTP, IOBSSEL(1:JPOBST),IOBSTOTAL(1:JPOBST)

TYPE (LOLA) :: YL_REF_COORD,YL_CEN_COORD,YL_ORIGIN_COORD,YL_ORIGIN0_COORD,&
 & YL_OBS0_COORD,YL_OBS_COORD
TYPE (XY) :: YL_OBS0_XY, YL_OBS_XY
TYPE (PARAM_PROJ) :: YL_P_PJ

REAL(KIND=JPRB) :: ZINFO, ZEXTX, ZEXTY, ZX, ZY, ZX1, ZX2, ZY1, ZY2, ZXL1, ZXL2,&
 & ZYL1, ZYL2, ZLATLIM, ZD2R, ZTPI, ZRT, ZRMDI, ZXHALF, ZYHALF  
REAL(KIND=JPRB) :: ELON0, ELAT0, ELONC, ELATC, ELON1, ELAT1, EDELX, EDELY
REAL(KIND=JPRB) :: Z_CANZONE, REDZONE, REDZONE_N, REDZONE_S, REDZONE_W, REDZONE_E
REAL(KIND=JPRB) :: Z_ORIGIN_LAT_IN_RAD
REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE


NAMELIST /NAMFCNT/LOBSONLY
NAMELIST /NAMFGEOM/ELAT0, ELON0, ELONC, ELATC, LMRT, ELAT1, ELON1, EDELX, EDELY, &
 & NDLUN, NDGUN, NDLUX, NDGUX,&
 & Z_CANZONE, LVAR, LNEWGEOM, REDZONE, REDZONE_N, REDZONE_S, REDZONE_W, REDZONE_E
NAMELIST /NAMFOBS/LSYNOP, LAIREP, LSATOB, LDRIBU, LTEMP, LPILOT, LSATEM,&
 & LPAOB, LSCATT, LSLIMB, LOBT11, LOBT12, LRADAR, LOBT14, LOBT15 

#include "abor1.intfb.h"
#include "openmp_obs.h"
!VERIFICATION
IF (LHOOK) CALL DR_HOOK('BATOR_LAMFLAG',0,ZHOOK_HANDLE)
write(NULOUT,*)
write(NULOUT,*) "############  ENTERING LAMFLAG_OBS_SELECT #################"

!-------------------------------------------
! Default namelist values
!-------------------------------------------
ZEPS=EPSILON(1.0_JPRB)*100.0_JPRB
REDZONE=0.0_JPRB
REDZONE_N=3.1415927_JPRB
REDZONE_S=3.1415927_JPRB
REDZONE_W=3.1415927_JPRB
REDZONE_E=3.1415927_JPRB

LOBSONLY=.FALSE.
LSYNOP=.TRUE.
LAIREP=.TRUE.
LSATOB=.TRUE.
LDRIBU=.TRUE.
LTEMP=.TRUE.
LPILOT=.TRUE.
LSATEM=.TRUE.
LPAOB=.TRUE.
LSCATT=.TRUE.
LSLIMB=.FALSE.
LOBT11=.FALSE.
LOBT12=.FALSE.
LRADAR=.FALSE.
LOBT14=.FALSE.
LOBT15=.FALSE.

LMRT=.FALSE.

!--------------------------------------------
!  Get namelists
!--------------------------------------------
  
CL_CN='NAM_lamflag'
OPEN (IN,file=CL_CN,STATUS='UNKNOWN')
READ(IN,NAMFCNT)
READ(IN,NAMFGEOM)
READ(IN,NAMFOBS) 
CLOSE(IN)

LLOBSCHK(1)=LSYNOP
LLOBSCHK(2)=LAIREP
LLOBSCHK(3)=LSATOB
LLOBSCHK(4)=LDRIBU
LLOBSCHK(5)=LTEMP
LLOBSCHK(6)=LPILOT
LLOBSCHK(7)=LSATEM
LLOBSCHK(8)=LPAOB
LLOBSCHK(9)=LSCATT
LLOBSCHK(10)=LSLIMB
LLOBSCHK(11)=LOBT11
LLOBSCHK(12)=LOBT12
LLOBSCHK(13)=LRADAR
LLOBSCHK(14)=LOBT14
LLOBSCHK(15)=LOBT15
 
ZEXTX=1000.0_JPRB*Z_CANZONE/EDELX
ZEXTY=1000.0_JPRB*Z_CANZONE/EDELY 
 
! Either actual values were read from namelist, or we reset defaults to redzone
IF (REDZONE_S == 3.1415927_JPRB) REDZONE_S=REDZONE
IF (REDZONE_N == 3.1415927_JPRB) REDZONE_N=REDZONE
IF (REDZONE_W == 3.1415927_JPRB) REDZONE_W=REDZONE
IF (REDZONE_E == 3.1415927_JPRB) REDZONE_E=REDZONE

!------------------------------------------
!   1 - Prepare geographical selection
!------------------------------------------
 
IF(.NOT.LOBSONLY) THEN
  
   !------------------------------------------
   ! 1.1 -  Define fundamental constants
   !------------------------------------------

  ZTPI=2.0_JPRB*ASIN(1.0_JPRB)
  ZRT=6371229._JPRB
  ZRMDI=-2147483647
  ZD2R=ZTPI/180._JPRB
  ZLATLIM=ZTPI/4.0_JPRB

   !-----------------------------------------------------------
   ! 1.2 -  Creation of structure definition projection type
   !-----------------------------------------------------------
  IF (LMRT .AND. (ABS(ELAT0) >= ZEPS)) THEN
    WRITE(KULOUT,*) 'bator_lamflag: ELAT0=',ELAT0,&
    & ' MUST EQUAL ZERO IF LMRT IS TRUE!'
    CALL ABOR1('bator_lamflag: LMRT & ELAT0 INCONSISTENT')
  ENDIF    
  YL_REF_COORD%LAT=ELAT0
  YL_REF_COORD%LON=ELON0
  YL_CEN_COORD%LAT=ELATC
  YL_CEN_COORD%LON=ELATC
  YL_REF_COORD=ANGLE_DOMAIN(YL_REF_COORD,ZTPI,"-+","D")
  YL_CEN_COORD=ANGLE_DOMAIN(YL_CEN_COORD,ZTPI,"-+","D")
  YL_P_PJ=REF_DATAS(YL_REF_COORD,ZTPI,ZRT,YL_CEN_COORD,LMRT)
  CALL  INFO_PP_PRINT(YL_P_PJ)
 
   !------------------------------------------------------------------
   ! 1.3 -  Compute the origin of the coordinate system: domain center
   !        when LNEWGEOM or southwest corner otherwise
   !------------------------------------------------------------------

  IF ( LNEWGEOM ) THEN
    YL_ORIGIN0_COORD%LAT=ELATC
    YL_ORIGIN0_COORD%LON=ELONC
    YL_ORIGIN_COORD=ANGLE_DOMAIN(YL_ORIGIN0_COORD,ZTPI,"-+","D")
    Z_ORIGIN_LAT_IN_RAD=ELATC*ZD2R
  ELSE
    YL_ORIGIN0_COORD%LAT=ELAT1
    YL_ORIGIN0_COORD%LON=ELON1
    YL_ORIGIN_COORD=ANGLE_DOMAIN(YL_ORIGIN0_COORD,ZTPI,"-+","D")
    Z_ORIGIN_LAT_IN_RAD=ELAT1*ZD2R
  ENDIF
  write(NULOUT,*) 'ORIG_COORIN',YL_ORIGIN_COORD%LAT,' ',YL_ORIGIN_COORD%LON

   !------------------------------------------------------------------------
   ! 1.4 - Compute the limits of C+I domain in the working grid
   !------------------------------------------------------------------------    
    
  IF ( LNEWGEOM ) THEN
    ZX1 = - REAL(NDLUX-NDLUN)/2._JPRB
    ZX2 =   REAL(NDLUX-NDLUN)/2._JPRB
    ZY1 = - REAL(NDGUX-NDGUN)/2._JPRB
    ZY2 =   REAL(NDGUX-NDGUN)/2._JPRB
  ELSE 
    ZX1 = REAL(NDLUN-1)
    ZX2 = REAL(NDLUX-1)
    ZY1 = REAL(NDGUN-1)
    ZY2 = REAL(NDGUX-1)
    ZXHALF=REAL(NDLUX-NDLUN)/2._JPRB
    ZYHALF=REAL(NDGUX-NDGUN)/2._JPRB
  ENDIF 

  write(NULOUT,*) ' Limits of C+I before reduction of zone '
  write(NULOUT,*) 'ZX1=',ZX1,' ZX2=',ZX2,' ZY1=',ZY1,' ZY2=',ZY2

  ZX1 = ZX1 + 1000.0_JPRB*REDZONE_S/EDELX
  ZX2 = ZX2 - 1000.0_JPRB*REDZONE_N/EDELX
  ZY1 = ZY1 + 1000.0_JPRB*REDZONE_W/EDELY
  ZY2 = ZY2 - 1000.0_JPRB*REDZONE_E/EDELY

  write(NULOUT,*) ' Limits of C+I after reduction of zone '
  write(NULOUT,*) 'ZX1=',ZX1,' ZX2=',ZX2,' ZY1=',ZY1,' ZY2=',ZY2

   !---------------------------------------------------------------------------
   ! 1.5 - Compute the limits of the CANARI domain in the working grid 
   !       (default value = C+I+1500km)
   !--------------------------------------------------------------------------- 
 
  IF (.NOT. LVAR) THEN
    ZXL1 = ZX1 - ZEXTX
    ZXL2 = ZX2 + ZEXTX
    ZYL1 = ZY1 - ZEXTY
    ZYL2 = ZY2 + ZEXTY
    write(NULOUT,*) 'ZXL1=',ZXL1,' ZXL2=',ZXL2,' ZYL1=',ZYL1,' ZYL2=',ZYL2
  ENDIF
ENDIF

!------------------------------------------------ 
! 2. "get db"
!------------------------------------------------ 
  
IF (INBOBS == 0 .AND. LHOOK) CALL DR_HOOK('BATOR_LAMFLAG',1,ZHOOK_HANDLE)
IF (INBOBS == 0) RETURN
  
INBOBSVAR=0
INBOBSOI=0
IOBSTOTAL(:)=0
IOBSSEL(:)=0

!---------------------------------------------------------- 
! 3. Loop over obs if only obstype selection is recquired
!---------------------------------------------------------- 
  
IF (LOBSONLY) THEN   
  loop_obs1 : DO JOBS=1,INBOBS
    ZENT(JOBS,NCIZON)=0 
    IOTP=NINT(ZENT(JOBS,NCIOTP))
    
    IF (IOTP >= 1 .AND. IOTP <= JPOBST) THEN
      IOBSTOTAL(IOTP)=IOBSTOTAL(IOTP)+1
      IF(LLOBSCHK(IOTP)) THEN
        ZENT(JOBS,NCIZON)=1
        IOBSSEL(IOTP)=IOBSSEL(IOTP)+1
      ENDIF
    ELSE
      write(NULOUT,*) 'INVALID OBSTYPE =', IOTP
    ENDIF 
  ENDDO loop_obs1
ENDIF 

!---------------------------------------------------------- 
! 4. - Loop over obs if geogr. (and obstype) selection is
!      recquired
!---------------------------------------------------------- 
 
IF (.NOT.LOBSONLY) THEN 
   
  loop_obs2 : DO JOBS=1,INBOBS
    ZENT(JOBS,NCIZON)=0 
   
    IOTP=NINT(ZENT(JOBS,NCIOTP))
    YL_OBS0_COORD%LAT=ZENT(JOBS,NCILAT)*ZD2R
    YL_OBS0_COORD%LON=ZENT(JOBS,NCILON)*ZD2R
    YL_OBS_COORD=ANGLE_DOMAIN(YL_OBS0_COORD,ZTPI,"-+","R")
     !write(NULOUT,*)  'OBSOLAT:',ZENT(JOBS,NCILAT)*ZD2R,'->',YL_OBS_COORD%LAT
     !write(NULOUT,*)  'OBSOLON:',ZENT(JOBS,NCILON)*ZD2R,'->',YL_OBS_COORD%LON
    IF (IOTP >= 1 .AND. IOTP <= JPOBST) THEN
      LLOBSOK=LLOBSCHK(IOTP)
      IOBSTOTAL(IOTP)=IOBSTOTAL(IOTP)+1    
    ELSE
      LLOBSOK=.FALSE.
      write(NULOUT,*) 'INVALID OBSTYPE =', IOTP
    ENDIF 
    
     !---------------------------------------------------------- 
     !  Check whether obs-lat is not too far from center-lat.
     !----------------------------------------------------------

    IF ( LLOBSOK .AND. ABS(YL_OBS_COORD%LAT-Z_ORIGIN_LAT_IN_RAD) < ZLATLIM ) THEN
       
        !---------------------------------------------------------------
        ! Transformation from the sphere to the working grid
        !---------------------------------------------------------------
       
      YL_OBS0_XY=LATLON_TO_XY(YL_OBS_COORD,YL_P_PJ,ZTPI)

        !write(NULOUT,*)  'OBSOX:',(YL_OBS0_XY%X/EDELX)+ZXHALF,YL_OBS0_XY%X,EDELX,ZXHALF
        !write(NULOUT,*)  'OBSOY:',(YL_OBS0_XY%Y/EDELY)+ZXHALF

        !---------------------------------------------------------------
        ! COMPUTE COORDINATES (WITH DOMAIN CENTER/ SW CORNER  AS ORIGIN)
        !---------------------------------------------------------------
        
      YL_OBS_XY=XY_STD_TO_NEW_ORIGIN(YL_ORIGIN_COORD,YL_OBS0_XY,YL_P_PJ,ZTPI)
      ZX=YL_OBS_XY%X/EDELX
      ZY=YL_OBS_XY%Y/EDELY
        !write(NULOUT,*)  '   OBS:',YL_OBS0_XY%X,YL_OBS0_XY%Y
  
        !---------------------------
        ! Select C+I 
        !---------------------------

      IF ( ZX >= ZX1.AND. ZX <= ZX2.AND.ZY >= ZY1.AND. ZY <= ZY2 ) then
        INBOBSVAR=INBOBSVAR+1
        ZENT(JOBS,NCIZON)=1
        ZENT(JOBS,NCITLA) = ZY
        ZENT(JOBS,NCITLO) = ZX 
        IOBSSEL(IOTP)=IOBSSEL(IOTP)+1
           !write(NULOUT,*) 'ZX_C+I=',ZX,' ZY_C+I=',ZY
           !write(NULOUT,*) 'lat(obs)_C+I=',YL_OBS0_COORD%LAT/ZD2R,' lon(obs)_C+I=',YL_OBS0_COORD%LON/ZD2R
           !write(NULOUT,*)  'OBS:',YL_OBS_COORD%LAT/ZD2R,YL_OBS_COORD%LON/ZD2R,ZX,ZY
      ENDIF
  
        !------------------------------------------
        ! Select data in the 1500km region around 
        ! C+I for CANARI
        !------------------------------------------

      IF ( .NOT.LVAR ) THEN
        IF (( ZX >= ZXL1.AND. ZX < ZX1.AND.ZY >= ZY1.AND. ZY <= ZY2 ).OR.&
           & ( ZX >= ZXL1.AND. ZX <= ZXL2.AND.ZY >= ZYL1.AND. ZY < ZY1 ).OR.&
           & ( ZX >= ZXL1.AND. ZX <= ZXL2.AND.ZY > ZY2.AND. ZY <= ZYL2 ).OR.&
           & ( ZX > ZX2.AND. ZX <= ZXL2.AND.ZY >= ZY1.AND. ZY <= ZY2 )) then  
          INBOBSOI=INBOBSOI+1
          ZENT(JOBS,NCIZON)=1
          ZENT(JOBS,NCITLA)=ZY
          ZENT(JOBS,NCITLO)=ZX
          IOBSSEL(IOTP)=IOBSSEL(IOTP)+1
        ENDIF
      ENDIF
    ENDIF
  
  ENDDO loop_obs2
  
  !--------------------------------------
  ! Output listing
  !--------------------------------------
   
  write(NULOUT,*) '' 
  write(NULOUT,*) 'LAMFLAG: C+I LISTING'
  write(NULOUT,*) '------------------------------------' 
  write(NULOUT,*) 'Obs num=',INBOBS
  write(NULOUT,*) 'Obs for C+I=',INBOBSVAR
  write(NULOUT,*) 'Obs around C+I for CANARI=',INBOBSOI
  write(NULOUT,*) '------------------------------------'  
  write(NULOUT,*) ''

ENDIF

!------------------------------------------
! 5. Output listing obstype
!------------------------------------------

write(NULOUT,*) ''
write(NULOUT,*) 'LAMFLAG: OBSERVATION LISTING'
write(NULOUT,*) '---------------------------------------------'
write(NULOUT,*) 'OBSTYPE      STATUS      TOTAL      SELECTED'
write(NULOUT,*) '---------------------------------------------'
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " SYNOP ",LLOBSCHK(1),IOBSTOTAL(1),IOBSSEL(1)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " AIREP ",LLOBSCHK(2),IOBSTOTAL(2),IOBSSEL(2)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " SATOB ",LLOBSCHK(3),IOBSTOTAL(3),IOBSSEL(3)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " DRIBU ",LLOBSCHK(4),IOBSTOTAL(4),IOBSSEL(4)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " TEMP  ",LLOBSCHK(5),IOBSTOTAL(5),IOBSSEL(5)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " PILOT ",LLOBSCHK(6),IOBSTOTAL(6),IOBSSEL(6)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " SATEM ",LLOBSCHK(7),IOBSTOTAL(7),IOBSSEL(7)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " PAOB  ",LLOBSCHK(8),IOBSTOTAL(8),IOBSSEL(8)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " SCATT ",LLOBSCHK(9),IOBSTOTAL(9),IOBSSEL(9)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " SLIMB ",LLOBSCHK(10),IOBSTOTAL(10),IOBSSEL(10)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " OBT11 ",LLOBSCHK(11),IOBSTOTAL(11),IOBSSEL(11)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " OBT12 ",LLOBSCHK(12),IOBSTOTAL(12),IOBSSEL(12)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " RADAR ",LLOBSCHK(13),IOBSTOTAL(13),IOBSSEL(13)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " OBT14 ",LLOBSCHK(14),IOBSTOTAL(14),IOBSSEL(14)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " OBT15 ",LLOBSCHK(15),IOBSTOTAL(15),IOBSSEL(15)
write(NULOUT,*)

IF (LHOOK) CALL DR_HOOK('BATOR_LAMFLAG',1,ZHOOK_HANDLE)
RETURN

END SUBROUTINE bator_lamflag

!=============================================================
!  D. Puech   CNRM/GMAP/AAD    11/2005
!     klw = dimension ZWAGON
! 
!  elim  LAMFLAG et ZENT(jobs,15)==1  (idem zone)
!        ou lecture LISTE_LOC (E)        
!=============================================================

SUBROUTINE bator_elim(klw)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE BATOR_MODULE
USE YOMCOCTP, ONLY : NSATEM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
implicit none
#include "bator_fonction.h"

INTEGER(KIND=JPIM), INTENT(IN) :: klw
INTEGER(KIND=JPIM) :: jobs, iotp, icodmes, iprod, inlv, itlnloc(50), inbniv
INTEGER(KIND=JPIM) :: ilnlocw, ivref, iw0, jw, iflgz, ivco, iovnm, iwecr, ioecr
REAL(KIND=JPRB) :: ZENTbis(INBOBS,NCILET),ZENTSUPbis(INBOBS,JPNBSUP)
REAL(KIND=JPRB) :: ZWAGONbis(INBWAG,klw), vppp
character(8) :: CLSIDbis(INBOBS)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_ELIM',0,ZHOOK_HANDLE)

! - 1 - Traitement 
!---------------------------------------------------------

write(NULOUT,101)

iw0=0 ; iwecr=0 ; ioecr=0


boucle_obs : do jobs=1,INBOBS
  iotp=int(ZENT(jobs,NCIOTP))
  icodmes = mod( int(ZENT(jobs,NCIOCH)) , 1000 )
  iprod = mod( int(ZENT(jobs,NCIOCH))/1000 , 1000 )
  inlv  = int(ZENT(jobs,NCINLV))  
  call bator_saisielnloc(iotp,icodmes,CLSID(jobs),iprod,itlnloc)

  if(iotp == NSATEM) then
    ivref = int(ZENTSUP(jobs,1))
    if (CLSID(jobs)(6:8) == '784') ivref = 11
  endif

  if ((.not.LAMFLAG).or.(int(ZENT(jobs,15)) == 1)) then   ! zone ok
    inbniv=inlv
    boucle_wagon : do jw=1,inlv
      ilnlocw=-999  
      iovnm = int(ZWAGON(iw0+jw,NCIVNM))
        if(iotp /= NSATEM) then
        ivref=iovnm
      endif
        iflgz = KBITLU(int(ZWAGON(iw0+jw,NCIFLG)),13,1)
      if(iflgz == 1) then
        write(NULOUT,102) iotp, icodmes, ivref
      else
        vppp=abs( ZWAGON(iw0+jw,NCIPPP) )
        if ((iovnm /= 119).and.(iovnm /= 192)) vppp=vppp/100.
        if(sum(itlnloc(:)) /= 0) call bator_saisielnlocw(itlnloc,ivref,jobs,vppp,ilnlocw)
      endif
      if ((ilnlocw == -1).or.(int(ZENT(jobs,15)) == -1)) then  ! elimination
        inbniv=inbniv-1 
      else ! ecriture
        iwecr=iwecr+1
        ZWAGONbis(iwecr,:)=ZWAGON(iw0+jw,:)
      endif
    enddo boucle_wagon
    if (inbniv > 0) then ! ecriture obs 
      ioecr=ioecr+1
      ZENTbis(ioecr,:)=ZENT(jobs,:)
      ZENTbis(ioecr,NCINLV)=inbniv
      if (ubound(ZENTSUP,1) > 0) ZENTSUPbis(ioecr,:)=ZENTSUP(jobs,:)
      CLSIDbis(ioecr)=CLSID(jobs)
    endif
  endif
      
enddo boucle_obs

if (ioecr > 0) then
  INBOBS=ioecr ; INBWAG=iwecr
  ZENT(1:ioecr,:)=ZENTbis(1:ioecr,:)
  if (ubound(ZENTSUP,1) > 0) ZENTSUP(1:ioecr,:)=ZENTSUPbis(1:ioecr,:)
  ZWAGON(1:iwecr,:)=ZWAGONbis(1:iwecr,:)
  CLSID(1:ioecr)=CLSIDbis(1:ioecr)
  write(NULOUT,103) INBOBS,INBWAG
else
  write(NULOUT,104)
endif

! - 2 - formats 
!---------------------------------------------------------
101     format(/,'Elimination de donnees ')
102     format('ERR - Pb LISTE-LOC - Elimination impossible (iotp,icodmes,ivar) ',3i5)
103     format(' INBOBS = ',i8,'  INBWAG = ',i12)
104     format('ERR : aucune donnee selectionnee')

IF (LHOOK) CALL DR_HOOK('BATOR_ELIM',1,ZHOOK_HANDLE)
END SUBROUTINE bator_elim

!=============================================================
