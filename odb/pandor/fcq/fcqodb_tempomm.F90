SUBROUTINE fcqodb_TEMPOMM(CD_NOMBASE)

!===========================================================================
! 30/09/2010 F. Guillaume : utilisation de la colonne press(MDBPPP) d'ODB au
!                           au lieu de press_rl (MDBPRL)
! 15/09/2014 F. GUILLAUME : preparation a la cohabitation avec les donnees
!                           BUFR. Utilisation de la colonne bufrtype :
!                           si == rmdi tables classiques.
!                           si <> rmdi table TEMPOMM.
!===========================================================================

!  - 0 -  Declaration des variables
!----------------------------------
USE PARKIND1  ,ONLY        : JPIM     ,JPRB
USE YOMHOOK   ,ONLY        : LHOOK,   DR_HOOK
USE YOMDB
USE FCQODB_MODULE
USE YOMVNMB, ONLY          : NVNUMB
USE BATOR_DATETIME_MOD
USE BATOR_UTIL_MOD, ONLY   : bator_formdate
implicit none
#include "getdb.h"
#include "putdb.h"

CHARACTER(LEN=4)  ,INTENT(IN)    :: CD_NOMBASE 
INTEGER(KIND=JPIM)               :: icq(30), ilela(30)
INTEGER(KIND=JPIM)               :: info(2), I_NBOBS, jobs, jw, ip, idecod, ictyp(4), jdata
INTEGER(KIND=JPIM)               :: idatobs, iheurobs, iamend, I_NBM, inivt, inbniv
INTEGER(KIND=JPIM)               :: ivnm, iflg, idsta, icln, icql, icu, ipass
INTEGER(KIND=jpim)               :: NbObsValid,TimeOffset
INTEGER(KIND=jpim), DIMENSION(6) :: t_date
REAL(KIND=JPRB)                  :: zinfo(0), zlat, zlon, zprl, znivp
CHARACTER(LEN=54)                :: CL_CENTETE
CHARACTER(LEN=8)                 :: clindic
CHARACTER(LEN=20)                :: cdata(4)
TYPE(TDate)                      :: LaunchDate
INTEGER(KIND=JPIM) , allocatable :: itabniv (:,:,:)
REAL(KIND=JPRB)                  :: ZHOOK_HANDLE

#include "fcqodb_fonction.func.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('FCQODB_TEMPOMM',0,ZHOOK_HANDLE)
ipass=11
cdata(1)='TEMPOMM             ' ; ictyp(1)=35 
cdata(2)='TEMPOMM             ' ; ictyp(2)=36 
cdata(3)='TEMPOMM             ' ; ictyp(3)=135
cdata(4)='TEMPOMM             ' ; ictyp(4)=37 

!  - 1 -  traitement des TEMP -  35 - 36 - 135 - 37
! ----------------------------------------------------------

boucle_data : do jdata=1,4 
  info(:)=0
  I_NBOBS=0
  call getdb('FCQ',0,I_NBOBS,info,0,zinfo,0,-1,-1,-1,5,ictyp(jdata),-1)  ! version 0  choix obstype, codetype
  if (I_NBOBS == 0) goto 100
  NbObsValid = count(ROBHDR(1:I_NBOBS,MDB_BUFRTYPE_AT_HDR) /= rmdi)
  if (NbObsValid == 0) GOTO 100
  allocate (itabniv(I_NBOBS,MLNKH2B(I_NBOBS+1),2))  ! nb et num de wagons de niv temp - Z

! preparation des informations sur les niveaux de temp
  itabniv(:,:,:) = 0
  I_NBM = 0
  boucle_prep : do jobs=1,I_NBOBS
    if (ROBHDR(jobs,MDB_BUFRTYPE_AT_HDR) == RMDI) cycle boucle_prep
    znivp = -1 ; inivt = 0 ; inbniv = 0
    do jw=MLNKH2B(jobs),MLNKH2B(jobs+1)-1
      zprl = ROBODY(jw,MDBPPP)
!      zprl = ROBODY(jw,MDBPRL)
!      if (zprl < 0) zprl = ROBODY(jw,MDBPPP)
      if (zprl > 120000.) zprl=RMDI
      if (zprl >= 1.) then
        if (zprl /= znivp) then  ! nouveau niveau de temp
          if (inivt > 0) then
!cdir NOVECTOR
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
      endif
      if ((jw == MLNKH2B(jobs+1)-1).and.(inbniv > 0)) then
!cdir NOVECTOR
        itabniv(jobs,jw-inbniv+1:jw,1) = inbniv
      endif
    enddo
  enddo boucle_prep

  write (6,201) cdata(jdata),CLDATE,CLHEUR(1:6),I_NBM
  write (NULCQ,201) cdata(jdata),CLDATE,CLHEUR(1:6),I_NBM,ipass
  201 format('  ''FLAG '' ''',a20,''' ''',a8,a6,'''',i7,i4)

  icq   = 99
  ilela = -1
  boucle_obs : do jobs=1,I_NBOBS
    if (ROBHDR(jobs,MDB_BUFRTYPE_AT_HDR) == RMDI) cycle boucle_obs
    iamend = KBITLU(int(ROBHDR(jobs,MDBSTD)),1,7)
    idatobs = ROBHDR(jobs,MDBDAT)
    iheurobs = ROBHDR(jobs,MDBETM)
!FGFG
    TimeOffset = -(NINT(ROBHDR(jobs,MDB_BUFRTYPE_AT_HDR))/100)
    CALL bator_formdate(idatobs,iheurobs,t_date(:))
    LaunchDate = Add_Date(New_DateFromArray(t_date(:)),TimeOffset)
    t_date(:)  = Return_DateArray(LaunchDate)
    idatobs    = t_date(1)*10000+t_date(2)*100+t_date(3)
    iheurobs  = t_date(4)*10000+t_date(5)*100+t_date(6)
!FGFG
    clindic = ADJUSTL(transfer(ROBHDR(jobs,MDBSID),clindic))
    zlat = ROBHDR(jobs,MDBLAT) * RADDEG
    zlon = ROBHDR(jobs,MDBLON) * RADDEG
    boucle_wagon : do jw=MLNKH2B(jobs),MLNKH2B(jobs+1)-1
      ivnm = ROBODY(jw,MDBVNM)
      if (itabniv(jobs,jw,1) == 0) cycle boucle_wagon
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
!*AF removed because not used anymore...          if ( ROBODY(jw,MDBIOMN(1)) /= RMDI ) then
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
        
      if (itabniv(jobs,jw,1) == itabniv(jobs,jw,2)) then  ! niveau d'ecriture
! mise a jour pour dd/ff a partir de u/v
        if ( ilela(2) == 0 ) then      ! il existe du vent
          icq(2) = IDEM(icq(2)/10,icq(4)/10)*10 + IDEM(MOD(icq(2),10),MOD(icq(4),10))  
          icq(3) = IDEM(icq(3)/10,icq(5)/10)*10 + IDEM(MOD(icq(3),10),MOD(icq(5),10))  
          icq(4) = icq(2)
          icq(5) = icq(3)
        else
          icq(2:5)   = 99
          ilela(2:5) = -1
        endif
     
        icq(1) = int(ROBODY(jw,MDBPPP))
!        icq(1) = int(ROBODY(jw,MDBPRL))
!        if (ROBODY(jw,MDBPRL) < 0) icq(1) = int(ROBODY(jw,MDBPPP))
        ilela(1) = 0

        write(CL_CENTETE,301) zlat,zlon,idatobs,iheurobs,clindic
        301 format(2(f11.5,1x),1x,'''',i8.8,i6.6,''' ''',a8,'  ''')
        write (NULCQ,302) CL_CENTETE,iamend,icq(1:ipass),ilela(1:ipass)
        302 format(a54,i3,1x,i8,29(1x,i2),30(1x,i2))
        icq   = 99
        ilela = -1
      endif
    
    enddo boucle_wagon
  
  enddo boucle_obs
  
  deallocate(itabniv)
  100 continue
  call putdb('FCQ',0,I_NBOBS,info,0,zinfo,0)
enddo boucle_data

IF (LHOOK) CALL DR_HOOK('FCQODB_TEMPOMM',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE fcqodb_TEMPOMM
