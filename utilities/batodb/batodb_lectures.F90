!=============================================================
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  Sous-programmes 
!     batodb_lecdata : lecture du fichier obsoul
!     batodb_leclndiap   : lecture liste noire
!     batodb_leclloc : lecture liste locale  LISTE_LOC
!=============================================================

SUBROUTINE batodb_lecdata

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  Sous-programmes utilises
!     batodb_util : orders
!  Valeurs, Tableaux modifies
!     ZOBIN, INBOBS, IADRO, CLSID, INBOTP
!-------------------------------------------------------------
! Modifications  ODB
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE
USE YOMCOCTP, ONLY : NAIREP, NSYNOP, NTEMP, NPILOT, NDRIBU
USE odbsort, ONLY : keysort

implicit none
  INTEGER_M j, ifin, jobs, jw, id, iotp, irlntot, iobs
  INTEGER_M, allocatable :: ioadro(:)
  INTEGER_M ivnm(500), iflg(500)
  REAL_B zppp(500),zprl(500),zvar(500)
  character, allocatable :: clnsid(:)*8

! - 1 - determination du nb d'obs
!--------------------------------------
  call batodb_lecdata0(irlntot)

! - 2 - allocates
!--------------------
  allocate ( ioadro (INBOBS) )
  allocate ( clnsid (INBOBS) )
  allocate ( IADRO  (INBOBS) )
  allocate ( ISORT  (INBOBS) )
  allocate ( CLSID  (INBOBS) )
  allocate ( ZOBIN  (irlntot) )
  allocate ( ZDATALOC (INBOBS,25) )
  allocate ( ITNBOPO (0:INBPOOL) )

! - 3 - initialisations
!--------------------------
  IADRO(:)  = 0    ! adresses d'obs - ordonnees
  CLSID(:) = '        '

! - 4 - ouverture du fichier issu de l'extraction
!       lectures initiales
!-------------------------------------------------------------
  open (NULOBI,FILE='OBSOUL',FORM='FORMATTED',STATUS='OLD',ERR=901)
 
  read (NULOBI,*,ERR=902) NDATE,NRESO

  ifin   = 0
  iobs   = 1
  ioadro(:) = 0
  do jobs=1,INBOBS
    read (NULOBI,*,ERR=902,END=100) &
     &    ZOBIN(ifin+NCIRLN),ZOBIN(ifin+NCIOTP),ZOBIN(ifin+NCIOCH), &
     &    ZOBIN(ifin+NCILAT),ZOBIN(ifin+NCILON),clnsid(iobs), &
     &    ZOBIN(ifin+NCIDAT),ZOBIN(ifin+NCIETM),ZOBIN(ifin+NCIALT), &
     &    ZOBIN(ifin+NCINLV),ZOBIN(ifin+NCIRFL),ZOBIN(ifin+NCISTD), &
     &    (ivnm(J),zppp(J),zprl(J),zvar(J),iflg(J), &
     &    j=1,ZOBIN(ifin+NCINLV))

    do jw=1,int(ZOBIN(ifin+NCINLV))
      id = ifin + NCILET + (jw-1)*NCILBO
      ZOBIN(id+NCIVNM) = ivnm(jw)
      ZOBIN(id+NCIPPP) = zppp(jw)
      ZOBIN(id+NCIPRL) = zprl(jw)
      ZOBIN(id+NCIVAR) = zvar(jw)
      ZOBIN(id+NCIFLG) = iflg(jw)
    enddo
    ioadro(iobs) = ifin
    iobs   = iobs + 1
    ifin   = ifin + int(ZOBIN(ifin+1))
  enddo
100 close(NULOBI)

! - 5 - tri des donnees
!-------------------------------------------------------------
  call batodb_initdim(ioadro)
  call batodb_obsort(ioadro)
  do jobs=1,INBOBS
    IADRO(jobs)=ioadro( ISORT(jobs) )
    CLSID(jobs)=clnsid( ISORT(jobs) )
    iotp=int(ZOBIN(IADRO(jobs)+NCIOTP))
    INBOTP(iotp)=INBOTP(iotp)+1
  enddo
  deallocate(ioadro)
  deallocate(clnsid)

! - 6 - impression pour airep - avec tri avant
!-------------------------------------------------------------
  IF( LLPRINT ) call impr_aero

RETURN

!---------- Gestion des erreurs -------------------------------
901  write(NULOUT,'(''batodb_lecdata : erreur ouverture OBSOUL '')')
     STOP1

902  write(NULOUT,*) 'batodb_lecdata : erreur lecture OBSOUL ',jobs
     STOP1

RETURN
END SUBROUTINE batodb_lecdata

!===============================================================================


SUBROUTINE batodb_lecdata0(krlntot)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  Objet : lecture preliminaire 
!
!  Valeur modifiee : INBOBS
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE

implicit none
  INTEGER_M, INTENT(OUT) :: krlntot
  INTEGER_M ilong, ival, inbw, j 
  REAL_B zval
  character*8 cval

! - 1 - ouverture du fichier issu de l'extraction
!       lecture initiale pour determiner le nb de donnees
!-------------------------------------------------------------
  open (NULOBI,FILE='OBSOUL',FORM='FORMATTED',STATUS='OLD',ERR=901)
 
  read (NULOBI,*,ERR=902) NDATE,NRESO
  write (NULOUT,101) NDATE,NRESO

  INBOBS = 0
  krlntot = 0

100 continue
  read (NULOBI,*,ERR=902,END=200) &
   &    ilong,ival,ival,zval,zval,cval,ival,ival,zval,inbw,ival,ival, &
   &    (ival,zval,zval,zval,ival,j=1,inbw)
  krlntot = krlntot + ilong
  INBOBS = INBOBS + 1
  go to 100

200 close(NULOBI)

RETURN

!---------- Formats d'impressions -----------------------------
101  format(/,' Date du fichier           : ',I10,/, &
            &' Reseau traite             : ',I10,//)

!---------- Gestion des erreurs -------------------------------
901  write(NULOUT,'(''batodb_lecdata : erreur ouverture OBSOUL '')')
     STOP1

902  write(NULOUT,*) 'batodb_lecdata : erreur lecture OBSOUL ',INBOBS
     STOP1

RETURN
END SUBROUTINE batodb_lecdata0

!===============================================================================

SUBROUTINE batodb_leclndiap

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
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

#include "tsmbkind.h"
USE BATODB_MODULE

implicit none
  INTEGER_M :: ivg, j, il
  character chaine*180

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
2     read (NULFLN,FMT=100,ERR=2,END=1)    &
        &   LN_DIAP(il)%iotp,               &  ! type d'observation (NCMOTP)
        &   LN_DIAP(il)%icodmes,            &  ! code message (NCMOCH)
        &   LN_DIAP(il)%ivarno,             &  ! numero de variable (NCMVNM)
        &   LN_DIAP(il)%cident,             &  ! indicatif 
	&   chaine
      INBLNDIAP(LN_DIAP(il)%iotp) = INBLNDIAP(LN_DIAP(il)%iotp) + 1
      if ((chaine(1:1) /= '').and.(chaine(1:1) /= '!')) &
	& call batodb_leclnchaine(chaine,il,0)
    enddo
  endif
1 close (NULFLN)

!---------- Formats -------------------------------------------
 100 format(i2,1x,10x,1x,i3,1x,i3,1x,a8,1x,8x,1x,180a)
 801 format(//,' Warning : Ouverture LISTE_NOIRE_DIAP impossible :  ' &
   &         'Code : ',I13,//)

!---------- Gestion des erreurs -------------------------------

RETURN
END SUBROUTINE batodb_leclndiap

!===============================================================================

SUBROUTINE batodb_leclloc

!--------------------------------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    11/2001
!
!    lecture du fichier  LISTE_LOCALE  
!      format du fichier  action = a1, obstype = i3, codetype = i4, ident = a9 
!      + facultatif    code producteur i4 (cycle 26)
!       varno = i4, code/nbcode = a4i1 , nbcode*valeur = nbcode*i8
!      action =   N=black-liste (=0 defaut)   O=forcage (=1)   (logique o/n)
!      code=PPPP -> niveaux tranche de pression, numero canal pour sat
!
!--------------------------------------------------------------------------------------
! Modifications  
!--------------------------------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE
USE YOMVNMB, ONLY : NVNUMB
USE YOMCOCTP, ONLY : NWPPCD, NEWPPCD, NMBPLT

implicit none

  character chaine*180, cc*1
  INTEGER_M il,in,ivg,j
 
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
      read (NULFLN,'(a1,i3,i4,a9,i4,i4,1x,180a)',IOSTAT=ivg,END=1) cc,           &
        & LN_LOC(il)%iotp,LN_LOC(il)%icodmes,LN_LOC(il)%cident,LN_LOC(il)%iprod, &
	& LN_LOC(il)%ivarno, chaine
      if ( ivg > 0 ) then
	write (NULOUT,802) ivg
	stop 2
      endif
! lecture des donnees facultatives
!----------------------------------------------
      if ( cc == 'O' ) LN_LOC(il)%iaction=1 ! forcage
      if ((chaine(1:1) /= '').and.(chaine(1:1) /= '!')) &
	& call batodb_leclnchaine(chaine,il,1)
    enddo ligne
  endif
  1 close(NULFLN)
  INBLNLOC=il-1

!---------- Formats -------------------------------------------
 801 format(//,' Warning : pas de fichier LISTE_LOC ',//)
 802 format(//,' ERR : pb de format sur LISTE_LOC ',i10,//)

RETURN
END SUBROUTINE batodb_leclloc

!===============================================================================

SUBROUTINE batodb_leclnchaine(chaine,kl,ktype)

!--------------------------------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    06/2002
!
!    decodage chaine  liste noire
!
!--------------------------------------------------------------------------------------
! Modifications  
!--------------------------------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE

implicit none

  character chaine*180
  INTEGER_M kl,ktype
  INTEGER_M i0,in,ireso,iheure, inbcode
  TYPE(TAB_LN) :: tab_loc(1)
 
  if (ktype == 0) then
    tab_loc(1)=LN_DIAP(kl)
  else
    tab_loc(1)=LN_LOC(kl)
  endif
  i0=1
  if ( chaine(1:1) /= 'H' ) then
    tab_loc(1)%code=chaine(1:4)
    read(chaine(5:5),'(i1)') inbcode
    if (tab_loc(1)%code /= 'PROF') then
      do in=1,inbcode
        i0=6+(in-1)*8
        read(chaine(i0:i0+8),*) tab_loc(1)%vref(in)
      enddo
      i0=6+inbcode*8 + 2
    else
      tab_loc(1)%vref(1)=inbcode
      do in=1,inbcode
        i0=6+(in-1)*8
        read(chaine(i0:i0+8),*) tab_loc(1)%vref(in+1)
      enddo
      do in=1,inbcode+1
        i0=6+(inbcode)*8+(in-1)*2
        read(chaine(i0:i0+1),*) tab_loc(1)%vref(in+inbcode+1)
      enddo
      i0=6+inbcode*8+(inbcode+1)*2 + 2
    endif
    if (ktype == 0) then
      LN_DIAP(kl)=tab_loc(1)
    else
      LN_LOC(kl)=tab_loc(1)
    endif
  endif

  if ((chaine(i0:i0) == ' ').or.(chaine(i0:i0) == '!')) return

  if (chaine(i0:i0) /= 'H') then
    write(6,*) 'Attention : revoir ecriture LISTE_LOC'
    return
  endif
  ireso=1
  do while (chaine(i0:i0) == 'H')
    read(chaine(i0+1:i0+2),*) iheure
    if (iheure == NRESO) ireso=0
    i0=i0+4
  enddo
  if (kl > 1) kl=kl-ireso

RETURN
END SUBROUTINE batodb_leclnchaine

