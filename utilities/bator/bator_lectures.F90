!=============================================================
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  Sous-programmes 
!     bator_lecobsoul, bator_lecobsoul0
!     bator_lecbufr
!     bator_lecgrib
!     bator_leclndiap   : lecture liste noire
!     bator_leclloc : lecture liste locale  LISTE_LOC
!     bator_leclnchaine
!=============================================================

SUBROUTINE bator_lecobsoul(chaine)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
! 
!  Sous-programmes utilises
!     bator_util : orders
!  Valeurs, Tableaux modifies
!     INBOBS, CLSID, INBOTP
!-------------------------------------------------------------
! Modifications  ODB
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE
implicit none
CHARACTER(len=256), INTENT(IN) :: chaine
INTEGER(KIND=JPIM) :: j, jobs, jw, inbw, ilw, ilnsup, ival
INTEGER(KIND=JPIM) :: jwagon, iw, ii, isup
REAL(KIND=JPRB), allocatable :: ztempo(:,:) 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! - 1 - determination du nb d'obs
!--------------------------------------
IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL',0,ZHOOK_HANDLE)
call bator_lecobsoul0(chaine,inbw,ilw,ilnsup)

! - 2 - allocates
!--------------------
allocate ( CLSID  (INBOBS) )  
allocate ( ZENT (INBOBS,NCILET) )
if (ilnsup == -999) then
  allocate ( ZENTSUP (INBOBS,JPNBSUP) )
else if (ilnsup /= 0) then
  allocate ( ZENTSUP (INBOBS,iabs(ilnsup)) )
endif
allocate ( ZWAGON (inbw,ilw) )
allocate ( ztempo (JPNBWM,ilw) )

! - 3 - initialisations
!--------------------------
CLSID(:) = '        '

! - 4 - ouverture du fichier issu de l'extraction
!       lectures initiales
!-------------------------------------------------------------
open (NULOBI,FILE='OBSOUL',FORM='FORMATTED',STATUS='OLD',ERR=901)
 
read (NULOBI,*,ERR=902) ival,ival

! lecture   format obsoul historique sans bloc 200 
!--------------------------------------------------
if ( ilnsup == 0 )  then    
  write(NULOUT,*) 'Lecture historique - sans bloc 200'
  jwagon=0
  do jobs=1,INBOBS
    read (NULOBI,*,ERR=902,END=100) &
      & ZENT(jobs,NCIRLN),ZENT(jobs,NCIOTP),ZENT(jobs,NCIOCH), &
      & ZENT(jobs,NCILAT),ZENT(jobs,NCILON),CLSID(jobs),       &
      & ZENT(jobs,NCIDAT),ZENT(jobs,NCIETM),ZENT(jobs,NCIALT), &
      & ZENT(jobs,NCINLV),ZENT(jobs,NCIRFL),ZENT(jobs,NCISTD), &
      & ((ztempo(jw,j),j=1,ilw),jw=1,int(ZENT(jobs,NCINLV)))

    do jw=1,int(ZENT(jobs,NCINLV))
      ZWAGON (jwagon+jw,:)=ztempo(jw,:)
    enddo
    jwagon=jwagon+int(ZENT(jobs,NCINLV))
  enddo

! lecture   format obsoul historique avec bloc 200 
!----------------------------------------------------
else if ( ilnsup == -999 ) then
  write(NULOUT,*) 'Lecture historique - avec bloc 200 en nombre variable'
  jwagon=0
  do jobs=1,INBOBS
    read (NULOBI,*,ERR=902,END=100) &
      & ZENT(jobs,NCIRLN),ZENT(jobs,NCIOTP),ZENT(jobs,NCIOCH), &
      & ZENT(jobs,NCILAT),ZENT(jobs,NCILON),CLSID(jobs),       &
      & ZENT(jobs,NCIDAT),ZENT(jobs,NCIETM),ZENT(jobs,NCIALT), &
      & ZENT(jobs,NCINLV),ZENT(jobs,NCIRFL),ZENT(jobs,NCISTD), &
      & ((ztempo(jw,j),j=1,ilw),jw=1,int(ZENT(jobs,NCINLV)))
    ii=0
    do jw=1,int(ZENT(jobs,NCINLV))
      if (ztempo(jw,1) == 200) then
	do j=2,ilw
	  ii=ii+1
	  ZENTSUP(jobs,ii) = ztempo(jw,j)
	  if (ZENTSUP(jobs,ii) == RABSI) ZENTSUP(jobs,ii) = RABSO
	enddo
	ZENT(jobs,NCINLV)=ZENT(jobs,NCINLV)-1
      else
	jwagon=jwagon+1
	ZWAGON (jwagon,:)=ztempo(jw,:)
      endif
    enddo
  enddo

! lecture   format obsoul historique avec bloc 200 - fixe
!---------------------------------------------------------
else if ( ilnsup < 0 ) then
  write(NULOUT,*) 'Lecture historique - avec bloc 200 en nombre fixe'
  jwagon=0
  do jobs=1,INBOBS
    read (NULOBI,*,ERR=902,END=100) &
      & ZENT(jobs,NCIRLN),ZENT(jobs,NCIOTP),ZENT(jobs,NCIOCH), &
      & ZENT(jobs,NCILAT),ZENT(jobs,NCILON),CLSID(jobs),       &
      & ZENT(jobs,NCIDAT),ZENT(jobs,NCIETM),ZENT(jobs,NCIALT), &
      & ZENT(jobs,NCINLV),ZENT(jobs,NCIRFL),ZENT(jobs,NCISTD), &
      & ((ztempo(jw,j),j=1,ilw),jw=1,int(ZENT(jobs,NCINLV)))

    do j=1,iabs(ilnsup)
      iw = ((j-1)/(ilw-1))+1
      ii = ((ilw-1)*(1-iw))+1
      ZENTSUP(jobs,j) = ztempo(iw,j+ii)
      if (ZENTSUP(jobs,j) == RABSI) ZENTSUP(jobs,j) = RABSO
    enddo
    isup = ((iabs(ilnsup)-1)/(ilw-1)) + 1
    ZENT(jobs,NCINLV)=ZENT(jobs,NCINLV)-isup
    do jw=1,int(ZENT(jobs,NCINLV))
      ZWAGON (jwagon+jw,:)=ztempo(jw+isup,:)
    enddo
    jwagon=jwagon+int(ZENT(jobs,NCINLV))
  enddo

! lecture    format obsoul 1 bloc 200 taille variable
!-------------------------------------------------------
else
  write(NULOUT,*) 'Lecture historique - 1 bloc 200 de taille variable'
  jwagon=0
  do jobs=1,INBOBS
    read (NULOBI,*,ERR=902,END=100) &
      & ZENT(jobs,NCIRLN),ZENT(jobs,NCIOTP),ZENT(jobs,NCIOCH), &
      & ZENT(jobs,NCILAT),ZENT(jobs,NCILON),CLSID(jobs),       &
      & ZENT(jobs,NCIDAT),ZENT(jobs,NCIETM),ZENT(jobs,NCIALT), &
      & ZENT(jobs,NCINLV),ZENT(jobs,NCIRFL),ZENT(jobs,NCISTD), &
      & (ZENTSUP(jobs,j),j=1,ilnsup+1),                        &
      & ((ZWAGON(jwagon+jw,j),j=1,ilw),jw=1,int(ZENT(jobs,NCINLV)))
  enddo
endif

100 continue
close(NULOBI)
deallocate ( ztempo )

IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL',1,ZHOOK_HANDLE)
RETURN

!---------- Gestion des erreurs -------------------------------
901  continue
write(NULOUT,'(''bator_lecobsoul : erreur ouverture OBSOUL '')')
STOP 1

902  continue
write(NULOUT,*) 'bator_lecobsoul : erreur lecture OBSOUL ',jobs
STOP 1

IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL',1,ZHOOK_HANDLE)
END SUBROUTINE bator_lecobsoul

!===============================================================================

SUBROUTINE bator_lecobsoul0(chaine,knbw,klw,klnsup)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!  Objet : lecture preliminaire 
!  Valeur modifiee : INBOBS
!  arguments : knbw = nombres de wagons de donnees
!              klw = longueur d'un wagon
!              klnsup = longueur entete complementaire 
!                    <0 -> ancien format (200 x x x x)*klnsup
!                          nouveau 200 x x x   (nb x = klnsup)
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCOCTP, ONLY : NSATOB, NGTHRB, NSCATT, NSTB87, NSSMI
USE BATOR_MODULE

implicit none
CHARACTER(len=256), INTENT(IN) :: chaine
INTEGER(KIND=JPIM), INTENT(OUT) :: knbw, klw, klnsup
INTEGER(KIND=JPIM) :: ilw, ival, inbw, j, iotp, ioch, icodmes, itb(0:3)
INTEGER(KIND=JPIM) :: ilsup
CHARACTER(len=8) :: cval
REAL(KIND=JPRB) :: zval
REAL(KIND=JPRB), allocatable :: ztval(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! - 1 - ouverture du fichier issu de l'extraction
!       lecture initiale pour determiner le nb de donnees
!-------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL0',0,ZHOOK_HANDLE)
 
INBOBS=-999; inbw=-9; ilw=5; ilsup=0
if ( chaine /= ' ' ) then
  read (chaine,*) INBOBS,inbw,ilw,ilsup
endif
allocate ( ztval(ilw) )

if ( INBOBS > 0 ) then  ! lecture initiale pas indispensable

  write(NULOUT,*) 'Pas de lecture initiale '
  knbw=inbw
  klw=ilw
  klnsup=ilsup

else  ! ancien format 

  INBOBS = 0
  knbw = 0
  itb(:)=0
  open (NULOBI,FILE='OBSOUL',FORM='FORMATTED',STATUS='OLD',ERR=901)
  read (NULOBI,*,ERR=902,END=200) ival,ival
100 continue
  read (NULOBI,*,ERR=902,END=200) &
   & ival,iotp,ioch,zval,zval,cval,ival,ival,zval,inbw,ival,ival, &
   & (ztval(:),j=1,inbw)  
!x   & (ival,zval,zval,zval,ival,j=1,inbw)  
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
  knbw = knbw + inbw
  INBOBS = INBOBS + 1
  go to 100
200 continue
  klw=ilw
  if ( sum(itb(:)) > 1 ) then
    klnsup = -999
  else
    klnsup = 0
    do j=1,3
      klnsup = max(klnsup,itb(j)*j)
    enddo
    klnsup = klnsup*(ilw-1)*(-1)
  endif

endif
deallocate ( ztval )
write(NULOUT,*); write(NULOUT,*) 'Nb wagons lus : ',knbw

close(NULOBI)

IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL0',1,ZHOOK_HANDLE)
RETURN

!---------- Gestion des erreurs -------------------------------
901  continue
write(NULOUT,'(''bator_lecobsoul : erreur ouverture OBSOUL '')')
STOP 1

902  continue
write(NULOUT,*) 'bator_lecobsoul : erreur lecture OBSOUL ',INBOBS
STOP 1

END SUBROUTINE bator_lecobsoul0

!===============================================================================

SUBROUTINE bator_lecbufr(ctype,chaine)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS    06/2004
!  Objet : lecture preliminaire 
!          appel du programme de decodage ad-hoc
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE
USE bufr_module

implicit none
CHARACTER(len=256), INTENT(IN) :: chaine
CHARACTER(len=8), INTENT(IN) :: ctype
INTEGER(KIND=JPIM) :: iret, iword, jvals, kel, inbmes
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LECBUFR',0,ZHOOK_HANDLE)
 
INBOBS = -999
if ( chaine /= ' ' ) then
   read (chaine,*) INBOBS
endif
INBOBS=inbmes

! determination du nombre d'observations
!---------------------------------------------
if ( INBOBS <= 0 ) then  ! lecture initiale 
  INBOBS=0
  iret=0
  jvals=200000
  call pbopen(NULOBI,'BUFR','r',iret)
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
  iword=kbufl/4+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if (iret /= 0) then
    write(NULOUT,803); STOP 1
  endif
  iret=0
  kel=jvals/ksup(6)
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
    & kel,cnames,cunits,jvals,values,cvals,iret)
  if (iret /= 0) go to 100
  INBOBS=INBOBS+ksup(6)
  go to 100
200 continue
  call pbclose(NULOBI,iret)
  write(NULOUT,*); write(NULOUT,*) 'INBOBS bufr = ',INBOBS; write(NULOUT,*)
else
  write(NULOUT,*); write(NULOUT,*) 'Nb message bufr = ',inbmes; write(NULOUT,*)
endif

! decodage du buffer
!---------------------
if (INBOBS <= 0) then
  write(NULOUT,804); STOP 1
endif
if (ctype == 'airs' ) then
  call bator_lbufr_airs
endif

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr  Pb ouverture ',/)
802 format(/,'ERR : lecbufr  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr  Pb lecture bus012 ',/)
804 format(/,'Warning : lecbufr - Pas de donnees ',/)

IF (LHOOK) CALL DR_HOOK('BATOR_LECBUFR',1,ZHOOK_HANDLE)
RETURN

!---------- Gestion des erreurs -------------------------------
901  continue
write(NULOUT,'(''bator_lecbufr : erreur ouverture OBSOUL '')')
STOP 1

902  continue
write(NULOUT,*) 'bator_lecbufr : erreur lecture OBSOUL ',INBOBS
STOP 1

END SUBROUTINE bator_lecbufr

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
if (ctype == 'sev' ) then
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
!     PROF2 -> xxxx xxxx x x x xxxx=pression x=1 blacklist Hxx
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
LN_DIAP(:)%iaction=-1 ! blacklistage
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

!---------- Formats -------------------------------------------
100 format(i2,1x,10x,1x,i3,1x,i3,1x,a8,1x,8x,1x,180a)
801 format(//,' Warning : Ouverture LISTE_NOIRE_DIAP impossible :  ' &
 & 'Code : ',I13,//)  

!---------- Gestion des erreurs -------------------------------

IF (LHOOK) CALL DR_HOOK('BATOR_LECLNDIAP',1,ZHOOK_HANDLE)
END SUBROUTINE bator_leclndiap

!===============================================================================

SUBROUTINE bator_leclloc

!--------------------------------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    11/2001

!    lecture du fichier  LISTE_LOCALE  
!      format du fichier  action = a1, obstype = i3, codetype = i4, ident = a9 
!      + facultatif    code producteur i4 (cycle 26)
!       varno = i4, code/nbcode = a4i1 , nbcode*valeur = nbcode*i8
!      action =   N=black-liste (=0 defaut)   O=forcage (=1)   (logique o/n)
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
LN_LOC(:)%iaction=-1 ! blacklistage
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
    if ( cc == 'O' ) LN_LOC(il)%iaction=1 ! forcage
    if ((chaine(1:1) /= '').and.(chaine(1:1) /= '!')) &
     & call bator_leclnchaine(chaine,il,1)  
  enddo ligne
endif
1 continue
close(NULFLN)
INBLNLOC=il-1

!---------- Formats -------------------------------------------
801 format(//,' Warning : pas de fichier LISTE_LOC ',//)
802 format(//,' ERR : pb de format sur LISTE_LOC ',i10,//)

IF (LHOOK) CALL DR_HOOK('BATOR_LECLLOC',1,ZHOOK_HANDLE)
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
END SUBROUTINE bator_leclnchaine

