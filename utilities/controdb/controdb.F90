
PROGRAM controdb

!=====================================================================
!  Objet : controle du nombre d'obs
!     a integrer dans batodb par la suite
!  Appels : 
!
!  Auteur : Puech D.    CNRM/GMAP/AAD
!---------------------------------------------------------------------
! 01/08/2001 : V01 : re-ecriture pour odb (version assim obsob)
!=====================================================================


!---------------------  INITIALISATIONS  -----------------------------

!  - 0 -  Declaration et initialisation des variables

#include "tsmbkind.h"
USE YOMDB
implicit none
#include "openmp_obs.h"

! definitions odb
  character(len=4) :: nombase = 'ECMA'
  character clig*100
  character*15 cmess(350),cmess0,nomfic
  character*1 cpr(350,4)
  INTEGER_M :: info(32), ligne, k, jcdt, ierr, ic0, il
  INTEGER_M :: nbobs, NULOUT, jobs, icdt, idate, iheure
  INTEGER_M :: nbval(350,4), inbobs(350)

!  - 1 - initialisations
!-----------------------------------
  NULOUT=6
  ierr=0
  il=0
  inbobs(:)=0
  nbval(:,:)=0; cmess(:)=''; cpr(:,:)=''
  nomfic='fic_nbobs'
  open(11,FILE=nomfic,FORM='FORMATTED',STATUS='OLD',ERR=901)
  do ligne=1,4
    read(11,'(a100)',ERR=902,END=902) clig
  enddo
  do ligne=1,120
    read(11,'(a100)',ERR=902,END=902) clig
    if (clig(1:1) == '!' ) exit
    read(clig,'(i3,1x,a15,4a1,2x,4i7)',ERR=903)  &
        & icdt,cmess(icdt),(cpr(icdt,k),k=1,4),(nbval(icdt,k),k=1,4)
  enddo
  close(11)

!  - 2 -  lecture des donnees
!-----------------------------------
  call opendb(nombase,'READONLY',info,0)
  info(:)=0
  info(1)=-1
  info(2)=-1 ! nb pools 
  call getatdb('@DESC',-1,info,2)
  idate=ROBHDR(1,MDB_ANDATE_AT_DESC)
  iheure=ROBHDR(1,MDB_ANTIME_AT_DESC)/10000
  write(NULOUT,111) mod(idate,100),mod(idate/100,100),idate/10000,iheure 
  info(1)=-1
  call putatdb('@DESC',-1,info,2)
  info(:)=0
  info(1)=-1
  info(2)=-1 ! nb pools 
  call getatdb('@HDR',-1,info,2)
  nbobs=info(1)

!  - 3 -  verifications
!------------------------------------------------------------------
  do jobs=1,nbobs    ! decompte des obs
    icdt=IBITS(int(ROBHDR(jobs,MDBOCH)),0,10)
    if (icdt == 14) icdt=11
    if ( (icdt >= 21).and.(icdt <= 24) ) icdt=21
    if ((icdt == 211).or.(icdt == 210)) then
      ic0=icdt
      icdt=int(ROBHDR(jobs,MDB_IDENT_AT_HDR))+100
      if(nbval(icdt,1) == 0) then
        write(cmess(icdt),'(''TOVS '',i3)') int(ROBHDR(jobs,MDB_IDENT_AT_HDR))
        do k=1,4
          cpr(icdt,k)=cpr(ic0,k)
	  nbval(icdt,k)=nbval(ic0,k)
        enddo
      endif
    endif
    inbobs(icdt)=inbobs(icdt)+1
  enddo
  cmess(211)='';cpr(211,1)='';cpr(211,2)='';cpr(211,3)='';cpr(211,4)='';
  cmess(210)='';cpr(210,1)='';cpr(210,2)='';cpr(210,3)='';cpr(210,4)='';
  write(NULOUT,112)

  do jcdt=1,350
    cmess0=cmess(jcdt)
    if (cpr(jcdt,iheure/6+1) == 'T' ) write(NULOUT,113) cmess0  
  enddo
  write(NULOUT,114)
  do jcdt=1,350
    if ((inbobs(jcdt) == 0).and.(cpr(jcdt,iheure/6+1) /= 'T')) cycle
    cmess0=cmess(jcdt)
    write(NULOUT,115) cmess0,inbobs(jcdt),nbval(jcdt,iheure/6+1),&
      & cpr(jcdt,iheure/6+1)
    if ((inbobs(jcdt) < nbval(jcdt,iheure/6+1)).and.(cpr(jcdt,iheure/6+1) == 'T')) then   ! erreur
      if (ierr == 0) then
        ierr=1
	nomfic='CTR_O_MESS'
        open(11,FILE=nomfic,FORM='FORMATTED',STATUS='NEW',ERR=901)
        write(11,111) mod(idate,100),mod(idate/100,100),idate/10000,iheure 
	write(11,114)
      endif
      cmess0=cmess(jcdt)
      write(11,115) cmess0,inbobs(jcdt),nbval(jcdt,iheure/6+1),&
        & cpr(jcdt,iheure/6+1)
    endif
  enddo
  do jcdt=1,350
    cmess0=cmess(jcdt)
    if ((cmess0  == '' ).and.(inbobs(jcdt) > 0)) then
      if (ierr == 0) then
        ierr=1
	nomfic='CTR_O_MESS'
        open(11,FILE=nomfic,FORM='FORMATTED',STATUS='NEW',ERR=901)
        write(11,111) mod(idate,100),mod(idate/100,100),idate/10000,iheure 
      endif
      if (il == 0) then
	write(11,*)
	il=1
      endif
      write(11,117) inbobs(jcdt),jcdt
    endif
  enddo
  write(NULOUT,116)
  if (ierr == 1) then
    write(11,116)
    close(11)
  endif
  info(1)=-1
  call putatdb('@HDR',-1,info,2)

!  - 4 -  Fin de programme
!------------------------------------------------------------------
  call closedb(.false.)

  STOP

!------------------ FORMATS et ERREURS -------------------------------

!  - 5 -  Formats

 111  format(//,10x,10('*'),' Debut du controle du nombre d''observations ',10('*'),//, &
       &     ' fichier initial d''observation (input screening arpege) ',/, &
       &     ' date et heure  : ',2(i2.2,'/'),i4,' a ',i2.2,' h ',/)
 112  format(' Liste des types de messages indispensables : ',/,1x,42('-'))
 113  format(4x,a15)
 114  format(/,' type message',5x,'nb. mess.',4x,'nb mini',4x,'controle',/,1x,50('-'))
 115  format(4x,a15,i6,6x,i6,8x,'.',a1,'.')
 116  format(//,10x,10('*'),' Fin du controle ',36('*'))
 117  format(' Donnee inconnue - nbval =',i6,' - codetype = ',i3)
 9001 format(' Probleme lors de l''ouverture du fichier ',a15)
 9002 format(' Probleme lors de la lecture du fichier ',a15)
 9003 format(' Probleme lors du decodage du fichier ',a15)

!  - 6 -  Erreurs

 901  write(NULOUT,9001) nomfic 
 902  write(NULOUT,9002) nomfic
 903  write(NULOUT,9003) nomfic

END PROGRAM controdb

