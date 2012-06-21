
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
  character*15 cmess(1300),cmess0,nomfic
  character*1 cpr(1300,4),cpr0(4)
  INTEGER_M :: info(32), ligne, k, jcdt, ierr, il, indic
  INTEGER_M :: nbobs, NULOUT, jobs, icdt, icsat, idate, iheure
  INTEGER_M :: nbv0(4),nbval(1300,4), inbobs(1300)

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
    read(clig,'(i3,1x,a12,i3,1x,4a1,2x,4i7)',ERR=903)  &
        & icdt,cmess0,indic,(cpr0(k),k=1,4),(nbv0(k),k=1,4)
    if (indic > 0) then
      select case (icdt)
	case (88) ; icdt=indic+900
	case (211) ; icdt=indic+100
	case (210) ; icdt=indic+100
	case default ; write(NULOUT,8001) icdt
      end select
      write(cmess(icdt),'(a6,1x,i3)') cmess0(1:6),indic
    else
      cmess(icdt)=cmess0
    endif
    do k=1,4
      cpr(icdt,k)=cpr0(k)
      nbval(icdt,k)=nbv0(k)
    enddo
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
    if ((icdt == 88).or.(icdt == 211).or.(icdt == 210)) then     
      if (icdt == 88) then
        icsat=int(ROBHDR(jobs,MDB_IDENT_AT_HDR))+900
      else
	icsat=int(ROBHDR(jobs,MDB_IDENT_AT_HDR))+100
      endif
      if (cmess(icsat)(1:1) == ' ') then    
        write(cmess(icsat),'(a6,1x,i3)') cmess(icdt)(1:6),int(ROBHDR(jobs,MDB_IDENT_AT_HDR))
        do k=1,4
          cpr(icsat,k)=cpr(icdt,k)
	  nbval(icsat,k)=nbval(icdt,k)
        enddo
      endif
      inbobs(icsat)=inbobs(icsat)+1
    endif
    inbobs(icdt)=inbobs(icdt)+1
  enddo
  if (inbobs(88) /= 0) then
    cmess(88)='';cpr(88,1)='';cpr(88,2)='';cpr(88,3)='';cpr(88,4)='';inbobs(88)=0
  endif
  if (inbobs(211) /= 0) then
    cmess(211)='';cpr(211,1)='';cpr(211,2)='';cpr(211,3)='';cpr(211,4)='';inbobs(211)=0
  endif
  if (inbobs(210) /= 0) then
    cmess(210)='';cpr(210,1)='';cpr(210,2)='';cpr(210,3)='';cpr(210,4)='';inbobs(210)=0
  endif
  write(NULOUT,112)

  do jcdt=1,1300
    cmess0=cmess(jcdt)
    if (cpr(jcdt,iheure/6+1) == 'T' ) write(NULOUT,113) cmess0  
  enddo
  write(NULOUT,114)
  do jcdt=1,1300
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
  do jcdt=1,1300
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
 8001 format(' Warning : pas d''indicatif pour ce type de donnees - ',i3)
 9001 format(' Probleme lors de l''ouverture du fichier ',a15)
 9002 format(' Probleme lors de la lecture du fichier ',a15)
 9003 format(' Probleme lors du decodage du fichier ',a15)

!  - 6 -  Erreurs

 901  write(NULOUT,9001) nomfic 
 902  write(NULOUT,9002) nomfic
 903  write(NULOUT,9003) nomfic

END PROGRAM controdb

