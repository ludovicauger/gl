SUBROUTINE fcqodb_PILOT(nombase)

!==========================================================================
!==========================================================================

!  - 0 -  Declaration des variables
!----------------------------------
#include "tsmbkind.h"
USE YOMDB
USE FCQODB_MODULE
USE YOMVNMB, ONLY : NVNUMB
implicit none
#include "fcqodb_fonction.h"
#include "openmp_obs.h"

  character*4, INTENT(IN) :: nombase
  INTEGER_M :: icq(JPDIMCQ), ilela(JPDIMCQ)
  INTEGER_M :: info(2), nbobs, jobs, jw, ifo, ip, idecod, ictyp(5), jdata
  INTEGER_M :: idatobs, iheurobs, iamend, nbm, inivt, inbniv, jw0
  INTEGER_M :: ivnm, iflg, idsta, icln, icql, icu, icuH2M, icuT2M, icuSST
  REAL_B :: zinfo, zobs(700), zlat, zlon, zprl, znivp
  character centete*54, cform*6, clindic*8, cdata*20(5)
 
  INTEGER_M , allocatable :: itabniv (:,:,:)

  cdata(1)='PILOT               ' ; ictyp(1)=32 
  cdata(2)='PILOTSHIP           ' ; ictyp(2)=33 
  cdata(3)='PROFILER            ' ; ictyp(3)=34
  cdata(4)='EUROPROFIL          ' ; ictyp(4)=134 
  cdata(5)='PILOTMOBIL          ' ; ictyp(5)=132 

!  - 1 -  traitement des TEMP -  32 - 33 - 34 - 134 - 132
! ----------------------------------------------------------

  boucle_data : do jdata=1,5 
    info(:)=0
    nbobs=0
    call getdb('FCQ',0,nbobs,info,0,zinfo,0,-1,-1,-1,6,ictyp(jdata),-1)  ! version 0  choix obstype, codetype
  
    if (nbobs == 0) goto 100
    allocate (itabniv(nbobs,MLNKH2B(nbobs+1),2))  ! nb et num de wagons de niv pilot - Z

! preparation des informations sur les niveaux de pilot
    itabniv(:,:,:) = 0
    nbm = 0
    do jobs=1,nbobs
      znivp = -1 ; inivt = 0 ; inbniv = 0
      do jw=MLNKH2B(jobs),MLNKH2B(jobs+1)-1
        zprl = ROBODY(jw,MDBPRL)
        if (zprl /= znivp) then  ! nouveau niveau de pilot
          if (inivt > 0) then
            itabniv(jobs,jw-inbniv:jw-1,1) = inbniv
          endif
          nbm = nbm + 1
          inivt = 0
          znivp = zprl
          inbniv = 0 
        endif
        inivt = inivt + 1
        itabniv(jobs,jw,2) = inivt
        inbniv = inbniv + 1 
        jw0=jw
        if ((jw == MLNKH2B(jobs+1)-1).and.(inbniv > 0)) then
          itabniv(jobs,jw0-inbniv+1:jw0,1) = inbniv
        endif
      enddo
    enddo

    write (NULCQ,201) cdata(jdata),CLDATE,CLHEUR(1:6),nbm
201 format('  ''FLAG '' ''',a20,''' ''',a8,a6,'''',i7)

    icq   = 99
    ilela = -1
    boucle_obs : do jobs=1,nbobs
      iamend = KBITLU(MOBHDR(jobs,MDBSTD),1,4)
      idatobs = MOBHDR(jobs,MDBDAT)
      iheurobs = MOBHDR(jobs,MDBETM)
      clindic = transfer(ROBHDR(jobs,MDBSID),clindic)
      zlat = ROBHDR(jobs,MDBLAT) * RADDEG
      zlon = ROBHDR(jobs,MDBLON) * RADDEG
      boucle_wagon : do jw=MLNKH2B(jobs),MLNKH2B(jobs+1)-1
        ivnm = MOBODY(jw,MDBVNM)
        iflg = MOBODY(jw,MDBFLG)
        if (itabniv(jobs,jw,1) == 0) cycle boucle_wagon
! traitement sur ECMA apres screening
!----------------------------------------
        if ( nombase == 'ECMA' ) then
          icln  = 0 ; icql  = 0 ; icu   = 0
          idsta = MOBODY(jw,MDBDSTA)
          if (idsta /= int(RMDI)) icln = KBITLU(idsta,4,1) + 1
          if (iflg /= int(RMDI)) then
            if ( KBITLU(iflg,NCQFCO,1) == 1 ) then
              icql = 1
            else if ( KBITLU(iflg,NCQFPI,1) == 1 ) then
              icql = 2
            endif
            if ((KBITLU(iflg,NCQFPC,1) == 1).or.(KBITLU(iflg,NCQFIN,1) == 1)) icu = 2
          endif
! traitement sur CCMA apres canari
!-------------------------------------
        else
          icln = 1 ; icql = 1 ; icu  = 0
          if (ivnm == NVNUMB(7)) then   ! HU 2m
            idecod=NCUH2M
          else if ( ivnm == NVNUMB(10) ) then   ! T 2m
            idecod=NCUT2M
          else if ( ivnm == NVNUMB(12) ) then   ! Ts
            idecod=NCUSST
          else
            idecod=0
          endif
          if (idecod /= 0) then
            if (iflg /= int(RMDI)) then
              if ( KBITLU(iflg,idecod,1) == 1 ) then
                  icu = 1
                else
                  icu = 2
              endif
            endif
          else
            if ( ROBODY(jw,MDBIOMN(1)) /= RMDI ) then
              icu = 1
            else
              icu = 2
            endif
          endif
        endif
        ip=IPOS(MOBHDR(jobs,MDBOTP),ivnm)
        if (ip /= 20 ) then
          icq(ip)= icln*10 + icql
          ilela(ip) = 0
          icq(ip+1) = icu
          ilela(ip+1) = 0
        endif
        
        if (itabniv(jobs,jw,1) == itabniv(jobs,jw,2)) then  ! niveau d'ecriture
! mise a jour pour dd/ff a partir de u/v
          if ( ilela(3)+ilela(5) == 0 ) then      ! QC
            icq(3) = IDEM(icq(3)/10,icq(5)/10)*10 +  &
       &      IDEM(MOD(icq(3),10),MOD(icq(5),10))
          else
            icq(3)   = 99
            ilela(3) = -1
            ilela(5) = -1
          endif
          icq(5) = icq(3)
          if ( ilela(4)+ilela(6) == 0 ) then      ! utilisation
            icq(4) = IDEM(icq(4)/10,icq(6)/10)*10 + &
       &      IDEM(MOD(icq(4),10),MOD(icq(6),10))
          else
            icq(4)   = 99
            ilela(4) = -1
            ilela(6) = -1
          endif
          icq(6) = icq(4)
     
          icq(1:2)=0
          if ((iflg >=5).and.(iflg <=9)) then
            icq(2) = int(ROBODY(jw,MDBPRL))
          else
            icq(1) = int(ROBODY(jw,MDBPRL))
          endif
          ilela(1:2) = 0

          write(centete,301) zlat,zlon,idatobs,iheurobs,clindic
301 format(2(f11.5,1x),1x,'''',i8.8,i6.6,''' ''',a8,'  ''')
          write (NULCQ,*) centete,iamend,icq,ilela
          icq   = 99
          ilela = -1
        endif
    
      enddo boucle_wagon
  
    enddo boucle_obs
  
    deallocate(itabniv)
100 continue
    call putdb('FCQ',0,nbobs,info,0,zinfo,0)
  enddo boucle_data

RETURN
END SUBROUTINE fcqodb_PILOT
