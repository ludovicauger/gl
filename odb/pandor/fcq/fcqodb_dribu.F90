
SUBROUTINE fcqodb_DRIBU(CD_NOMBASE)

!==========================================================================
! 15/09/2014 F. GUILLAUME : preparation a la cohabitation avec les donnees
!                           BUFR. Utilisation de la colonne bufrtype :
!                           si == rmdi tables classiques.
!==========================================================================

!  - 0 -  Declaration des variables
!----------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE FCQODB_MODULE
USE YOMVNMB, ONLY : NVNUMB
implicit none
#include "getdb.h"
#include "putdb.h"

CHARACTER(LEN=4)  ,INTENT(IN)    :: CD_NOMBASE
INTEGER(KIND=JPIM) :: icq(30), ilela(30)
INTEGER(KIND=JPIM) :: info(2), I_NBOBS, jobs, jw, ip, idecod, ictyp(3), jdata
INTEGER(KIND=JPIM) :: idatobs, iheurobs, iamend, ipass
INTEGER(KIND=JPIM) :: ivnm, iflg, idsta, icln, icql, icu
INTEGER(KIND=jpim) :: NbObsValid
REAL(KIND=JPRB) :: zinfo(0), zlat, zlon
CHARACTER(LEN=54) :: CL_CENTETE
CHARACTER(LEN=8)  :: clindic
CHARACTER(LEN=20) :: cdata(3)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcqodb_fonction.func.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('FCQODB_DRIBU',0,ZHOOK_HANDLE)
ipass=12
cdata(1)='BUOY                ' ; ictyp(1)=165
cdata(2)='BATHY               ' ; ictyp(2)=63
cdata(3)='TESAC               ' ; ictyp(3)=64

!  - 1 -  traitement des DRIBU - 165 - 63 - 64
! ----------------------------------------------------------

boucle_data : do jdata=1,3
  info(:)=0
  I_NBOBS=0
  call getdb('FCQ',0,I_NBOBS,info,0,zinfo,0,-1,-1,-1,4,ictyp(jdata),-1)   ! version 0  choix obstype, codetype
  if(I_NBOBS == 0) GOTO 100
  NbObsValid = count(ROBHDR(1:I_NBOBS,MDB_BUFRTYPE_AT_HDR) == rmdi)
  if (NbObsValid == 0) GOTO 100

  write (6,201) cdata(jdata),CLDATE,CLHEUR(1:6),NbObsValid
  write (NULCQ,201) cdata(jdata),CLDATE,CLHEUR(1:6),NbObsValid,ipass
  201 format('  ''FLAG '' ''',a20,''' ''',a8,a6,'''',i7,i4)

  boucle_obs : do jobs=1,I_NBOBS
    if (ROBHDR(jobs,MDB_BUFRTYPE_AT_HDR) /= RMDI) cycle boucle_obs
    icq   = 99
    ilela = -1
    iamend = KBITLU(int(ROBHDR(jobs,MDBSTD)),1,4)
    idatobs = ROBHDR(jobs,MDBDAT)
    iheurobs = ROBHDR(jobs,MDBETM)
    clindic = transfer(ROBHDR(jobs,MDBSID),clindic)
    zlat = ROBHDR(jobs,MDBLAT) * RADDEG
    zlon = ROBHDR(jobs,MDBLON) * RADDEG
    boucle_wagon : do jw=MLNKH2B(jobs),MLNKH2B(jobs+1)-1
      ivnm = ROBODY(jw,MDBVNM)
! traitement sur ECMA apres screening
!----------------------------------------
      if ( CD_NOMBASE == 'ECMA' ) then
        icln  = 0 ; icql  = 0 ; icu   = 0
        idsta = ROBODY(jw,MDBDSTA)
        if (idsta /= int(RMDI)) then
          icln = KBITLU(idsta,4,1) + 1
          if ( KBITLU(idsta,1,1) == 1 ) then
            icql = 1
          endif
          if ( KBITLU(idsta,3,1) == 1 ) then
            icql = 2
          endif
          if ((KBITLU(idsta,2,1) == 1).or.(KBITLU(idsta,4,1) == 1)) icu = 2
        endif
! traitement sur CCMA apres canari
!-------------------------------------
      else
        iflg = ROBODY(jw,MDBFLG)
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
!*AF          if ( ROBODY(jw,MDBIOMN(1)) /= RMDI ) then
!*AF            icu = 1
!*AF          else
            icu = 2
!*AF          endif
        endif
      endif

      ip=IPOS(int(ROBHDR(jobs,MDBOTP)),ivnm)
      if (ip /= 20 ) then
        icq(ip)= icln*10 + icql
        ilela(ip) = 0
        icq(ip+1) = icu
        ilela(ip+1) = 0
      endif

    enddo boucle_wagon

! mise a jour pour dd/ff a partir de u/v
    if ( ilela(1) == 0 ) then      ! il existe du vent
      icq(1) = IDEM(icq(1)/10,icq(3)/10)*10 + IDEM(MOD(icq(1),10),MOD(icq(3),10))
      icq(3) = icq(1)
      icq(2) = IDEM(icq(2)/10,icq(4)/10)*10 + IDEM(MOD(icq(2),10),MOD(icq(4),10))
      icq(4) = icq(2)
    else
      icq(1:4)   = 99
      ilela(1:4) = -1
    endif

    write(CL_CENTETE,301) zlat,zlon,idatobs,iheurobs,clindic
    301 format(2(f11.5,1x),1x,'''',i8.8,i6.6,''' ''',a8,'  ''')
    write (NULCQ,302) CL_CENTETE,iamend,icq(1:ipass),ilela(1:ipass)
    302 format(a54,i3,30(1x,i2),30(1x,i2))

  enddo boucle_obs

  100 continue
  call putdb('FCQ',0,I_NBOBS,info,0,zinfo,0)
enddo boucle_data

IF (LHOOK) CALL DR_HOOK('FCQODB_DRIBU',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE fcqodb_DRIBU
