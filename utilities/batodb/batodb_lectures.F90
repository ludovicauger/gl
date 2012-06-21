!=============================================================
!  D. Puech   CNRM/GMAP/AAD    01/2000

!  Sous-programmes 
!     batodb_lecdata : lecture du fichier obsoul
!     batodb_leclndiap   : lecture liste noire
!     batodb_leclloc : lecture liste locale  LISTE_LOC
!=============================================================

SUBROUTINE batodb_lecdata

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000

!  Sous-programmes utilises
!     batodb_util : orders
!  Valeurs, Tableaux modifies
!     ZOBIN, INBOBS, IADRO, CLSID, INBOTP
!-------------------------------------------------------------
! Modifications  ODB
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATODB_MODULE
implicit none
INTEGER(KIND=JPIM) :: j, ifin, jobs, jw, id, iotp, irlntot, iobs, inbp0, ipool
INTEGER(KIND=JPIM) :: ivnm(500), iflg(500)
REAL(KIND=JPRB) :: zppp(500),zprl(500),zvar(500)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! - 1 - determination du nb d'obs
!--------------------------------------
IF (LHOOK) CALL DR_HOOK('BATODB_LECDATA',0,ZHOOK_HANDLE)
call batodb_lecdata0(irlntot)

! - 2 - allocates
!--------------------
allocate ( IADRO  (INBOBS) )
allocate ( CLSID  (INBOBS) )
allocate ( ZOBIN  (irlntot) )
allocate ( ZDATALOC (INBOBS,25) )
allocate ( ITNBOPO (0:INBPOOL) )

! - 3 - initialisations
!--------------------------
IADRO(:)  = 0    ! adresses d'obs 
CLSID(:) = '        '
ITNBOPO(:)  = 0  ! nb d'obs par pool

! - 4 - ouverture du fichier issu de l'extraction
!       lectures initiales
!-------------------------------------------------------------
open (NULOBI,FILE='OBSOUL',FORM='FORMATTED',STATUS='OLD',ERR=901)
 
read (NULOBI,*,ERR=902) NDATE,NRESO

ifin   = 0
iobs   = 1
do jobs=1,INBOBS
  read (NULOBI,*,ERR=902,END=100) &
   & ZOBIN(ifin+NCIRLN),ZOBIN(ifin+NCIOTP),ZOBIN(ifin+NCIOCH), &
   & ZOBIN(ifin+NCILAT),ZOBIN(ifin+NCILON),CLSID(iobs), &
   & ZOBIN(ifin+NCIDAT),ZOBIN(ifin+NCIETM),ZOBIN(ifin+NCIALT), &
   & ZOBIN(ifin+NCINLV),ZOBIN(ifin+NCIRFL),ZOBIN(ifin+NCISTD), &
   & (ivnm(J),zppp(J),zprl(J),zvar(J),iflg(J), &
   & j=1,ZOBIN(ifin+NCINLV))  

  do jw=1,int(ZOBIN(ifin+NCINLV))
    id = ifin + NCILET + (jw-1)*NCILBO
    ZOBIN(id+NCIVNM) = ivnm(jw)
    ZOBIN(id+NCIPPP) = zppp(jw)
    ZOBIN(id+NCIPRL) = zprl(jw)
    ZOBIN(id+NCIVAR) = zvar(jw)
    ZOBIN(id+NCIFLG) = iflg(jw)
  enddo
  IADRO(iobs) = ifin
  iobs   = iobs + 1
  ifin   = ifin + int(ZOBIN(ifin+1))
enddo
100 continue
close(NULOBI)

! - 5 - tri des donnees
!-------------------------------------------------------------
call batodb_initdim
call batodb_initslot
inbp0=(INBOBS/INBPOOL)+1
do jobs=1,INBOBS
  ipool=(jobs/inbp0)+1  ! numero de pool
  ZDATALOC(jobs,8)=ipool
  ITNBOPO(ipool)=ITNBOPO(ipool)+1
  iotp=int(ZOBIN(IADRO(jobs)+NCIOTP))
  INBOTP(iotp)=INBOTP(iotp)+1
enddo

! - 6 - impression pour airep - avec tri avant
!-------------------------------------------------------------
IF( LLPRINT ) call impr_aero

IF (LHOOK) CALL DR_HOOK('BATODB_LECDATA',1,ZHOOK_HANDLE)
RETURN

!---------- Gestion des erreurs -------------------------------
901  continue
write(NULOUT,'(''batodb_lecdata : erreur ouverture OBSOUL '')')
STOP 1

902  continue
write(NULOUT,*) 'batodb_lecdata : erreur lecture OBSOUL ',jobs
STOP 1

IF (LHOOK) CALL DR_HOOK('BATODB_LECDATA',1,ZHOOK_HANDLE)
END SUBROUTINE batodb_lecdata

!===============================================================================

SUBROUTINE batodb_lecdata0(krlntot)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000

!  Objet : lecture preliminaire 

!  Valeur modifiee : INBOBS
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATODB_MODULE

implicit none
INTEGER(KIND=JPIM), INTENT(OUT) :: krlntot
INTEGER(KIND=JPIM) :: ilong, ival, inbw, j 
REAL(KIND=JPRB) :: zval
CHARACTER (LEN = 8) ::  CL_CVAL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! - 1 - ouverture du fichier issu de l'extraction
!       lecture initiale pour determiner le nb de donnees
!-------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BATODB_LECDATA0',0,ZHOOK_HANDLE)
open (NULOBI,FILE='OBSOUL',FORM='FORMATTED',STATUS='OLD',ERR=901)
 
read (NULOBI,*,ERR=902) NDATE,NRESO
write (NULOUT,101) NDATE,NRESO

INBOBS = 0
krlntot = 0

100 continue
read (NULOBI,*,ERR=902,END=200) &
 & ilong,ival,ival,zval,zval,CL_CVAL,ival,ival,zval,inbw,ival,ival, &
 & (ival,zval,zval,zval,ival,j=1,inbw)  
krlntot = krlntot + ilong
INBOBS = INBOBS + 1
go to 100

200 continue
close(NULOBI)

IF (LHOOK) CALL DR_HOOK('BATODB_LECDATA0',1,ZHOOK_HANDLE)
RETURN

!---------- Formats d'impressions -----------------------------
101  format(/,' Date du fichier           : ',I10,/, &
 & ' Reseau traite             : ',I10,//)  

!---------- Gestion des erreurs -------------------------------
901  continue
write(NULOUT,'(''batodb_lecdata : erreur ouverture OBSOUL '')')
STOP 1

902  continue
write(NULOUT,*) 'batodb_lecdata : erreur lecture OBSOUL ',INBOBS
STOP 1

IF (LHOOK) CALL DR_HOOK('BATODB_LECDATA0',1,ZHOOK_HANDLE)
END SUBROUTINE batodb_lecdata0

!===============================================================================

SUBROUTINE batodb_leclndiap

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
USE BATODB_MODULE

implicit none
INTEGER(KIND=JPIM) :: ivg, j, il
character :: chaine*180
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATODB_LECLNDIAP',0,ZHOOK_HANDLE)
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
     & call batodb_leclnchaine(chaine,il,0)  
  enddo
endif
1 continue
close (NULFLN)

!---------- Formats -------------------------------------------
100 format(i2,1x,10x,1x,i3,1x,i3,1x,a8,1x,8x,1x,180a)
801 format(//,' Warning : Ouverture LISTE_NOIRE_DIAP impossible :  ' &
 & 'Code : ',I13,//)  

!---------- Gestion des erreurs -------------------------------

IF (LHOOK) CALL DR_HOOK('BATODB_LECLNDIAP',1,ZHOOK_HANDLE)
END SUBROUTINE batodb_leclndiap

!===============================================================================

SUBROUTINE batodb_leclloc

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
USE BATODB_MODULE
implicit none

character :: chaine*180, CL_CC*1
INTEGER(KIND=JPIM) :: il,in,ivg,j
REAL(KIND=JPRB) :: ZHOOK_HANDLE
 
IF (LHOOK) CALL DR_HOOK('BATODB_LECLLOC',0,ZHOOK_HANDLE)
LN_LOC(:)%iaction=-1 ! blacklistage
LN_LOC(:)%code=''
LN_LOC(:)%cident=''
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
    read (NULFLN,'(a1,i3,i4,a9,i4,i4,1x,180a)',IOSTAT=ivg,END=1) CL_CC,           &
     & LN_LOC(il)%iotp,LN_LOC(il)%icodmes,LN_LOC(il)%cident,LN_LOC(il)%iprod, &
     & LN_LOC(il)%ivarno, chaine  
    if ( ivg > 0 ) then
      write (NULOUT,802) ivg
      stop 2
    endif
! lecture des donnees facultatives
!----------------------------------------------
    if ( CL_CC == 'O' ) LN_LOC(il)%iaction=1 ! forcage
    if ((chaine(1:1) /= '').and.(chaine(1:1) /= '!')) &
     & call batodb_leclnchaine(chaine,il,1)  
  enddo ligne
endif
1 continue
close(NULFLN)
INBLNLOC=il-1

!---------- Formats -------------------------------------------
801 format(//,' Warning : pas de fichier LISTE_LOC ',//)
802 format(//,' ERR : pb de format sur LISTE_LOC ',i10,//)

IF (LHOOK) CALL DR_HOOK('BATODB_LECLLOC',1,ZHOOK_HANDLE)
END SUBROUTINE batodb_leclloc

!===============================================================================

SUBROUTINE batodb_leclnchaine(chaine,kl,ktype)

!--------------------------------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    06/2002

!    decodage chaine  liste noire

!--------------------------------------------------------------------------------------
! Modifications  
!--------------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATODB_MODULE

implicit none

character :: chaine*180
INTEGER(KIND=JPIM) :: kl,ktype
INTEGER(KIND=JPIM) :: i0,in,ireso,iheure, inbcode
TYPE(TAB_LN) :: YL_TAB_LOC(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
 
IF (LHOOK) CALL DR_HOOK('BATODB_LECLNCHAINE',0,ZHOOK_HANDLE)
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

if ((chaine(i0:i0) == ' ').or.(chaine(i0:i0) == '!') .AND. LHOOK) CALL DR_HOOK('BATODB_LECLNCHAINE',1,ZHOOK_HANDLE)
if ((chaine(i0:i0) == ' ').or.(chaine(i0:i0) == '!')) return

if (chaine(i0:i0) /= 'H') then
  write(6,*) 'Attention : revoir ecriture LISTE_LOC'
  IF (LHOOK) CALL DR_HOOK('BATODB_LECLNCHAINE',1,ZHOOK_HANDLE)
  return
endif
ireso=1
do while (chaine(i0:i0) == 'H')
  read(chaine(i0+1:i0+2),*) iheure
  if (iheure == NRESO) ireso=0
  i0=i0+4
enddo
if (kl > 1) kl=kl-ireso

IF (LHOOK) CALL DR_HOOK('BATODB_LECLNCHAINE',1,ZHOOK_HANDLE)
END SUBROUTINE batodb_leclnchaine

