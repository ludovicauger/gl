
SUBROUTINE fcqodb_radome(CD_NOMBASE)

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
#include "fcqodb_fonction.h"

CHARACTER(LEN=4)  ,INTENT(IN)    :: CD_NOMBASE 
INTEGER(KIND=JPIM) :: icq(JPDIMCQ), ilela(JPDIMCQ)
INTEGER(KIND=JPIM) :: info(2), I_NBOBS, jobs, jw, ip, idecod
INTEGER(KIND=JPIM) :: idatobs, iheurobs, iamend
INTEGER(KIND=JPIM) :: ivnm, iflg, idsta
INTEGER(KIND=JPIM) :: icln, icql, icu 
REAL(KIND=JPRB) :: zinfo, zlat, zlon
character :: CL_CENTETE*54, clindic*8
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

!  - 1 -  traitement des NSYNOP - radome  16
! ----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FCQODB_RADOME',0,ZHOOK_HANDLE)
info(:)=0
call getdb('FCQ',0,I_NBOBS,info,0,zinfo,0,-1,-1,-1,1,16,-1)   ! version 0  choix obstype, codetype
if(I_NBOBS == 0 .AND. LHOOK) CALL DR_HOOK('FCQODB_RADOME',1,ZHOOK_HANDLE)
if(I_NBOBS == 0) return

write (NULCQ,201) 'RADOMEH             ',CLDATE,CLHEUR(1:6),I_NBOBS 
201 format('  ''FLAG '' ''',a20,''' ''',a8,a6,'''',i7)

boucle_obs : do jobs=1,I_NBOBS
  icq   = 99
  ilela = -1
  iamend = KBITLU(ROBHDR(jobs,MDBSTD),1,4)
  idatobs = ROBHDR(jobs,MDBDAT)
  iheurobs = ROBHDR(jobs,MDBETM)
  clindic = transfer(ROBHDR(jobs,MDBSID),clindic)
  zlat = ROBHDR(jobs,MDBLAT) * RADDEG
  zlon = ROBHDR(jobs,MDBLON) * RADDEG
  boucle_wagon : do jw=MLNKH2B(jobs),MLNKH2B(jobs+1)-1
    ivnm = ROBODY(jw,MDBVNM)
    iflg = ROBODY(jw,MDBFLG)
! traitement sur ECMA apres screening
!----------------------------------------
    if ( CD_NOMBASE == 'ECMA' ) then
      icln  = 0 ; icql  = 0 ; icu   = 0
      idsta = ROBODY(jw,MDBDSTA)
      if (idsta /= int(RMDI)) icln = KBITLU(idsta,4,1) + 1
      if (iflg /= int(RMDI)) then
        if ( KBITLU(iflg,NCQFCO,1) == 1 ) then
          icql = 1
        ELSEIF ( KBITLU(iflg,NCQFPI,1) == 1 ) then
          icql = 2
        endif
        if ((KBITLU(iflg,NCQFPC,1) == 1).or.(KBITLU(iflg,NCQFIN,1) == 1)) icu = 2
      endif
! traitement su CCMA apres canari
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
  
    if ((ivnm == NVNUMB(34)).and.(ilela(16) == 0)) then
      icq(15) = nint(ROBODY(jw,MDBPRL)) / 3600
      ilela(15) = 0
    endif
  enddo boucle_wagon

! mise a jour pour dd/ff a partir de u/v
  if ( ilela(1)+ilela(3) == 0 ) then      ! QC
    icq(1) = IDEM(icq(1)/10,icq(3)/10)*10 +  &
     & IDEM(MOD(icq(1),10),MOD(icq(3),10))  
  else
    icq(1)   = 99
    ilela(1) = -1
    ilela(3) = -1
  endif
  icq(3) = icq(1)
  if ( ilela(2)+ilela(4) == 0 ) then      ! utilisation
    icq(2) = IDEM(icq(2)/10,icq(4)/10)*10 + &
     & IDEM(MOD(icq(2),10),MOD(icq(4),10))  
  else
    icq(2)   = 99
    ilela(2) = -1
    ilela(4) = -1
  endif
  icq(4) = icq(2)

  write(CL_CENTETE,301) zlat,zlon,idatobs,iheurobs,clindic
  301 format(2(f11.5,1x),1x,'''',i8.8,i6.6,''' ''',a8,'  ''')
  write (NULCQ,*) CL_CENTETE,iamend,icq,ilela

enddo boucle_obs
call putdb('FCQ',0,I_NBOBS,info,0,zinfo,0)

IF (LHOOK) CALL DR_HOOK('FCQODB_RADOME',1,ZHOOK_HANDLE)
END SUBROUTINE fcqodb_radome
