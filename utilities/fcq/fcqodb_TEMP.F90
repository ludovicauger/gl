
SUBROUTINE fcqodb_TEMP(CD_NOMBASE)

!==========================================================================
!==========================================================================

!  - 0 -  Declaration des variables
!----------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE FCQODB_MODULE
USE YOMVNMB, ONLY : NVNUMB
implicit none

CHARACTER(LEN=4)  ,INTENT(IN)    :: CD_NOMBASE 
INTEGER(KIND=JPIM) :: icq(JPDIMCQ), ilela(JPDIMCQ)
INTEGER(KIND=JPIM) :: info(2), I_NBOBS, jobs, jw, ip, idecod, ictyp(4), jdata
INTEGER(KIND=JPIM) :: idatobs, iheurobs, iamend, I_NBM, inivt, inbniv, jw0
INTEGER(KIND=JPIM) :: ivnm, iflg, idsta, icln, icql, icu
REAL(KIND=JPRB) :: zinfo, zlat, zlon, zprl, znivp
character :: CL_CENTETE*54, clindic*8, cdata*20(4)
 
INTEGER(KIND=JPIM) , allocatable :: itabniv (:,:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcqodb_fonction.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('FCQODB_TEMP',0,ZHOOK_HANDLE)
cdata(1)='TEMP                ' ; ictyp(1)=35 
cdata(2)='TEMPSHIP            ' ; ictyp(2)=36 
cdata(3)='TEMPDROP            ' ; ictyp(3)=135
cdata(4)='TEMPMOBIL           ' ; ictyp(4)=37 

!  - 1 -  traitement des TEMP -  35 - 36 - 135 - 37
! ----------------------------------------------------------

boucle_data : do jdata=1,4 
  info(:)=0
  I_NBOBS=0
  call getdb('FCQ',0,I_NBOBS,info,0,zinfo,0,-1,-1,-1,5,ictyp(jdata),-1)  ! version 0  choix obstype, codetype
  
  if (I_NBOBS == 0) goto 100
  allocate (itabniv(I_NBOBS,MLNKH2B(I_NBOBS+1),2))  ! nb et num de wagons de niv temp - Z

! preparation des informations sur les niveaux de temp
  itabniv(:,:,:) = 0
  I_NBM = 0
  do jobs=1,I_NBOBS
    znivp = -1 ; inivt = 0 ; inbniv = 0
    do jw=MLNKH2B(jobs),MLNKH2B(jobs+1)-1
      zprl = ROBODY(jw,MDBPRL)
      if (zprl < 0) zprl = ROBODY(jw,MDBPPP)
      if (zprl > 120000.) zprl=RMDI
      if (zprl >= 1.) then
        if (zprl /= znivp) then  ! nouveau niveau de temp
          if (inivt > 0) then
            itabniv(jobs,jw-inbniv:jw-1,1) = inbniv
          endif
          I_NBM = I_NBM + 1
          inivt = 0
          znivp = zprl
          inbniv = 0 
        endif
        inivt = inivt + 1
        itabniv(jobs,jw,2) = inivt
        inbniv = inbniv + 1 
        jw0=jw
      endif
      if ((jw == MLNKH2B(jobs+1)-1).and.(inbniv > 0)) then
        itabniv(jobs,jw0-inbniv+1:jw0,1) = inbniv
      endif
    enddo
  enddo

  write (NULCQ,201) cdata(jdata),CLDATE,CLHEUR(1:6),I_NBM
  201 format('  ''FLAG '' ''',a20,''' ''',a8,a6,'''',i7)

  icq   = 99
  ilela = -1
  boucle_obs : do jobs=1,I_NBOBS
    iamend = KBITLU(ROBHDR(jobs,MDBSTD),1,4)
    idatobs = ROBHDR(jobs,MDBDAT)
    iheurobs = ROBHDR(jobs,MDBETM)
    clindic = transfer(ROBHDR(jobs,MDBSID),clindic)
    zlat = ROBHDR(jobs,MDBLAT) * RADDEG
    zlon = ROBHDR(jobs,MDBLON) * RADDEG
    boucle_wagon : do jw=MLNKH2B(jobs),MLNKH2B(jobs+1)-1
      ivnm = ROBODY(jw,MDBVNM)
      iflg = ROBODY(jw,MDBFLG)
      if (itabniv(jobs,jw,1) == 0) cycle boucle_wagon
! traitement sur ECMA apres screening
!----------------------------------------
      if ( CD_NOMBASE == 'ECMA' ) then
        icln  = 0 ; icql  = 0 ; icu   = 0
        idsta = ROBODY(jw,MDBDSTA)
        if (idsta /= int(RMDI)) icln = KBITLU(idsta,4,1) + 1
        if (iflg /= int(RMDI)) then
          if ( KBITLU(iflg,1,1) == 1 ) then
            icql = 1
          ELSEIF ( KBITLU(iflg,3,1) == 1 ) then
            icql = 2
          endif
          if ((KBITLU(iflg,2,1) == 1).or.(KBITLU(iflg,4,1) == 1)) icu = 2
        endif
! traitement sur CCMA apres canari
!-------------------------------------
      else
        icln = 1 ; icql = 1 ; icu  = 0
        if (ivnm == NVNUMB(7)) then   ! HU 2m
          idecod=NCUH2M
        ELSEIF ( ivnm == NVNUMB(10) ) then   ! T 2m
          idecod=NCUT2M
        ELSEIF ( ivnm == NVNUMB(12) ) then   ! Ts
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
      ip=IPOS(ROBHDR(jobs,MDBOTP),ivnm)
      if (ip /= 20 ) then
        icq(ip)= icln*10 + icql
        ilela(ip) = 0
        icq(ip+1) = icu
        ilela(ip+1) = 0
      endif
        
      if (itabniv(jobs,jw,1) == itabniv(jobs,jw,2)) then  ! niveau d'ecriture
! mise a jour pour dd/ff a partir de u/v
        if ( ilela(2)+ilela(4) == 0 ) then      ! QC
          icq(2) = IDEM(icq(2)/10,icq(4)/10)*10 +  &
           & IDEM(MOD(icq(2),10),MOD(icq(4),10))  
        else
          icq(2)   = 99
          ilela(2) = -1
          ilela(4) = -1
        endif
        icq(4) = icq(2)
        if ( ilela(3)+ilela(5) == 0 ) then      ! utilisation
          icq(3) = IDEM(icq(3)/10,icq(5)/10)*10 + &
           & IDEM(MOD(icq(3),10),MOD(icq(5),10))  
        else
          icq(3)   = 99
          ilela(3) = -1
          ilela(5) = -1
        endif
        icq(5) = icq(3)
     
        icq(1) = int(ROBODY(jw,MDBPRL))
        if (ROBODY(jw,MDBPRL) < 0) icq(1) = int(ROBODY(jw,MDBPPP))
        ilela(1) = 0

        write(CL_CENTETE,301) zlat,zlon,idatobs,iheurobs,clindic
        301 format(2(f11.5,1x),1x,'''',i8.8,i6.6,''' ''',a8,'  ''')
        write (NULCQ,*) CL_CENTETE,iamend,icq,ilela
        icq   = 99
        ilela = -1
      endif
    
    enddo boucle_wagon
  
  enddo boucle_obs
  
  deallocate(itabniv)
  100 continue
  call putdb('FCQ',0,I_NBOBS,info,0,zinfo,0)
enddo boucle_data

IF (LHOOK) CALL DR_HOOK('FCQODB_TEMP',1,ZHOOK_HANDLE)
END SUBROUTINE fcqodb_TEMP
