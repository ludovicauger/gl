
SUBROUTINE fcqodb_SATOB

!==========================================================================
!==========================================================================

!  - 0 -  Declaration des variables
!----------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE FCQODB_MODULE
implicit none

INTEGER(KIND=JPIM) :: icq(JPDIMCQ), ilela(JPDIMCQ)
INTEGER(KIND=JPIM) :: info(2), I_NBOBS, jobs, jw, ip, ictyp(2), jdata
INTEGER(KIND=JPIM) :: idatobs, iheurobs, iamend, immv
INTEGER(KIND=JPIM) :: ivnm, iflg, idsta, icln, icql, icu
REAL(KIND=JPRB) :: zinfo, zlat, zlon, znivp
character :: CL_CENTETE*54, clindic*8, cdata*20(2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcqodb_fonction.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('FCQODB_SATOB',0,ZHOOK_HANDLE)
cdata(1)='SATOB               ' ; ictyp(1)=88
cdata(2)='SATGEO              ' ; ictyp(2)=89 

!  - 1 -  traitement des  SATOB 88 89
! ----------------------------------------------------------

boucle_data : do jdata=1,2
  info(:)=0
  I_NBOBS=0
  call getdb('FCQ',0,I_NBOBS,info,0,zinfo,0,-1,-1,-1,3,ictyp(jdata),-1)  ! version 0  choix obstype, codetype
  if(I_NBOBS == 0) goto 100

  write (NULCQ,201) cdata(jdata),CLDATE,CLHEUR(1:6),I_NBOBS 
  201 format('  ''FLAG '' ''',a20,''' ''',a8,a6,'''',i7)

  boucle_obs : do jobs=1,I_NBOBS
    icq   = 99
    ilela = -1
    iamend = KBITLU(ROBHDR(jobs,MDBSTD),1,4)
    idatobs = ROBHDR(jobs,MDBDAT)
    iheurobs = ROBHDR(jobs,MDBETM)
    clindic = transfer(ROBHDR(jobs,MDBSID),clindic)
    immv = KBITLU(ROBHDR(jobs,MDB_CODETYPE_AT_HDR),21,6)
    if ((immv < 1).or.(immv > 4)) immv = 0
    zlat = ROBHDR(jobs,MDBLAT) * RADDEG
    zlon = ROBHDR(jobs,MDBLON) * RADDEG
    znivp=-1
    boucle_wagon : do jw=MLNKH2B(jobs),MLNKH2B(jobs+1)-1
      ivnm = ROBODY(jw,MDBVNM)
      iflg = ROBODY(jw,MDBFLG)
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
  
      ip=IPOS(ROBHDR(jobs,MDBOTP),ivnm) 
      if (ip /= 20 ) then
        icq(ip)= icln*10 + icql
        ilela(ip) = 0
        icq(ip+1) = icu
        ilela(ip+1) = 0
      endif
    
      if (znivp == -1) then
        znivp = ROBODY(jw,MDBPPP)
        icq(2) = nint(znivp)
        ilela(2) = 0
      endif
    enddo boucle_wagon
    ilela(1)=0
  
! mise a jour pour dd/ff a partir de u/v
    icq(1) = KBITLU(ROBHDR(jobs,MDBSTD),5,4)
    if ( ilela(3)+ilela(5) == 0 ) then      ! QC
      icq(3) = IDEM(icq(3)/10,icq(5)/10)*10 +  &
       & IDEM(MOD(icq(3),10),MOD(icq(5),10))  
    else
      icq(3)   = 99
      ilela(3) = -1
      ilela(5) = -1
    endif
    icq(5) = icq(3)
    if ( ilela(4)+ilela(6) == 0 ) then      ! utilisation
      icq(4) = IDEM(icq(4)/10,icq(6)/10)*10 + &
       & IDEM(MOD(icq(4),10),MOD(icq(6),10))  
    else
      icq(4)   = 99
      ilela(4) = -1
      ilela(6) = -1
    endif
    icq(6) = icq(4)
  
    write(CL_CENTETE,301) zlat,zlon,idatobs,iheurobs,clindic(6:8),immv
    301 format(2(f11.5,1x),1x,'''',i8.8,i6.6,''' ''',a3,i2.2,'     ''')
    write (NULCQ,*) CL_CENTETE,iamend,icq,ilela
  
  enddo boucle_obs
  
  100 continue
  call putdb('FCQ',0,I_NBOBS,info,0,zinfo,0)
enddo boucle_data

IF (LHOOK) CALL DR_HOOK('FCQODB_SATOB',1,ZHOOK_HANDLE)
END SUBROUTINE fcqodb_SATOB
