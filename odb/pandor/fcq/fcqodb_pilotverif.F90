SUBROUTINE fcqodb_PILOTVERIF(CD_NOMBASE)

!==========================================================================
! 23/01/2015 F. GUILLAUME : creation.
!==========================================================================

!  - 0 -  Declaration des variables
!----------------------------------
USE PARKIND1  ,ONLY        : JPIM     ,JPRB
USE YOMHOOK   ,ONLY        : LHOOK,   DR_HOOK
USE YOMDB
USE FCQODB_MODULE
USE VARNO_MODULE, ONLY : VARNO
USE YOMVNMB, ONLY          : NVNUMB

implicit none

#include "getdb.h"
#include "putdb.h"

CHARACTER(LEN=4)  ,INTENT(IN)    :: CD_NOMBASE 
INTEGER(KIND=JPIM)               :: icq(30), ilela(30)
INTEGER(KIND=jpim),DIMENSION(30) :: i_varno
REAL(KIND=JPRB),DIMENSION(30)    :: r_obsvalue
INTEGER(KIND=JPIM)               :: info(2), I_NBOBS, jobs, jw, ip, idecod, ictyp(3), jdata
INTEGER(KIND=JPIM)               :: idatobs, iheurobs, I_NBM, inivt, inbniv, LevelType
INTEGER(KIND=JPIM)               :: ivnm, iflg, idsta, icln, icql, icu, ipass, i, irst
REAL(KIND=JPRB)                  :: zinfo(0), zlat, zlon, zprl, znivp, Alti
CHARACTER(LEN=68)                :: CL_CENTETE
CHARACTER(LEN=8)                 :: clindic
CHARACTER(LEN=20)                :: cdata(3)
INTEGER(KIND=JPIM) , allocatable :: itabniv (:,:,:)
REAL(KIND=JPRB)                  :: ZHOOK_HANDLE

#include "fcqodb_fonction.func.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('FCQODB_PILOTVERIF',0,ZHOOK_HANDLE)
ipass    = 2
cdata(1) = 'PILOTVERIF          ' ; ictyp(1) =  32 
cdata(2) = 'PILOTVERIF          ' ; ictyp(2) =  33 
cdata(3) = 'PILOTVERIF          ' ; ictyp(3) = 132 

!  - 1 -  traitement des PILOT -  32 - 33 - 132
! ----------------------------------------------------------

boucle_data : do jdata=1,3 
  info(:) = 0
  I_NBOBS = 0
  call getdb('FCQ',0,I_NBOBS,info,0,zinfo,0,-1,-1,-1,6,ictyp(jdata),-1)  ! version 0  choix obstype, codetype
  if (I_NBOBS == 0) goto 100
  allocate (itabniv(I_NBOBS,MLNKH2B(I_NBOBS+1),2))  ! nb et num de wagons de niv pilot - Z

! preparation des informations sur les niveaux de pilot
  itabniv(:,:,:) = 0
  I_NBM          = 0
  boucle_prep : do jobs=1,I_NBOBS
    irst       = NINT(ROBHDR(jobs,MDBRST))
    IF (irst == int(rmdi)) cycle boucle_prep
    IF (KBITLU(irst,4,1) == 1) cycle boucle_prep
    znivp = -1 ; inivt = 0 ; inbniv = 0
    do jw=MLNKH2B(jobs),MLNKH2B(jobs+1)-1
      zprl = ROBODY(jw,MDBPRL)
      if (zprl /= znivp) then  ! nouveau niveau de pilot
        if (inivt > 0) then
!cdir NOVECTOR
          itabniv(jobs,jw-inbniv:jw-1,1) = inbniv
        endif
        I_NBM  = I_NBM + 1
        inivt  = 0
        znivp  = zprl
        inbniv = 0 
      endif
      inivt              = inivt + 1
      itabniv(jobs,jw,2) = inivt
      inbniv             = inbniv + 1 
      if ((jw == MLNKH2B(jobs+1)-1).and.(inbniv > 0)) then
!cdir NOVECTOR
        itabniv(jobs,jw-inbniv+1:jw,1) = inbniv
      endif
    enddo
  enddo boucle_prep

  write (6,201) cdata(jdata), CLDATE, CLHEUR(1:6), I_NBM
  write (NULCQ,202) cdata(jdata), I_NBM, ipass
  201 format('  ''FLAG '' ''',a20,''' ''',a8,a6,'''',i7,1x,i2)
  202 format('  ''FLAG '' ''',a20,''' ',i7,1x,i2)

  icq      = 99
  ilela    = -1
  i_varno(:)    = 0
  r_obsvalue(:) = rmdi
  LevelType = 0

  boucle_obs : do jobs=1,I_NBOBS
    irst       = NINT(ROBHDR(jobs,MDBRST))
    IF (irst == int(rmdi)) cycle boucle_obs
    IF (KBITLU(irst,4,1) == 1) cycle boucle_obs
    idatobs    = ROBHDR(jobs,MDBDAT)
    iheurobs   = ROBHDR(jobs,MDBETM)
    clindic    = ADJUSTL(transfer(ROBHDR(jobs,MDBSID),clindic))
    zlat       = ROBHDR(jobs,MDBLAT) * RADDEG
    zlon       = ROBHDR(jobs,MDBLON) * RADDEG
    Alti       = ROBHDR(jobs,MDBALT)
    IF (Alti == rmdi) Alti = 99999.9_jprb
    boucle_wagon : do jw=MLNKH2B(jobs),MLNKH2B(jobs+1)-1
      ivnm     = ROBODY(jw,MDBVNM)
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
        if (ivnm == VARNO%RH2M) then   ! HU 2m
          idecod = NCUH2M
        ELSEIF ( ivnm == VARNO%T2M ) then   ! T 2m
          idecod = NCUT2M
        ELSEIF ( ivnm == VARNO%TS ) then   ! Ts
          idecod = NCUSST
        else
          idecod = 0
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
            icu = 2
        endif
      endif

      ip = IPOS(int(ROBHDR(jobs,MDBOTP)),ivnm)

      if (ip /= 20 ) then
        icq(ip)     = icln*10 + icql
        ilela(ip)   = 0
        icq(ip+1)   = icu
        ilela(ip+1) = 0
        IF (LBiasCorr) THEN
          r_obsvalue(ip) = ROBODY(jw,MDBVAR)
        ELSE
          r_obsvalue(ip) = ROBODY(jw,MDBVAR) + ROBODY(jw,MDBTORB)
        ENDIF
         i_varno(ip)     = ivnm
      endif
        
      if (itabniv(jobs,jw,1) == itabniv(jobs,jw,2)) then  ! niveau d'ecriture
!FGFG identification du niveau
    IF (ibits(NINT(ROBODY(jw,MDB_LEVEL_AT_CONV_BODY)),6,1) == 1 ) LevelType = 1              !surface
    IF (ibits(NINT(ROBODY(jw,MDB_LEVEL_AT_CONV_BODY)),1,1) == 1 ) LevelType = LevelType + 2  !tropopause
    IF (ibits(NINT(ROBODY(jw,MDB_LEVEL_AT_CONV_BODY)),0,1) == 1 ) LevelType = LevelType + 4  !max wind
    IF (ibits(NINT(ROBODY(jw,MDB_LEVEL_AT_CONV_BODY)),7,1) == 1 ) LevelType = LevelType + 8  !sign wind
    IF (ibits(NINT(ROBODY(jw,MDB_LEVEL_AT_CONV_BODY)),8,1) == 1 ) LevelType = LevelType + 16 ! sign temp
    IF (ibits(NINT(ROBODY(jw,MDB_LEVEL_AT_CONV_BODY)),5,1) == 1 .OR. &
      & ibits(NINT(ROBODY(jw,MDB_LEVEL_AT_CONV_BODY)),3,1) == 1 ) LevelType = LevelType + 32 ! standard
!FGFG
! mise a jour pour dd/ff a partir de u/v
        if ( ilela(3) == 0 ) then      ! il existe du vent
          icq(3) = IDEM(icq(3)/10,icq(5)/10)*10 + IDEM(MOD(icq(3),10),MOD(icq(5),10))  
          icq(5) = icq(3)
          icq(4) = IDEM(icq(4)/10,icq(6)/10)*10 + IDEM(MOD(icq(4),10),MOD(icq(6),10))  
          icq(6) = icq(4)
        else
          icq(3:6)   = 99
          ilela(3:6) = -1
        endif
     
        icq(1:2)   = 0
!        if ((idsta >= 6).and.(idsta <= 9)) then
!FGFG
        IF (NINT(ROBODY(jw,MDBRBVC)) == 2) THEN
          icq(2)   = int(ROBODY(jw,MDBPRL))
        else
          icq(1)   = int(ROBODY(jw,MDBPRL))
        endif
!FGFG
        ilela(1:2) = 0

        write(CL_CENTETE,301) zlat, zlon, idatobs, iheurobs, clindic, ictyp(jdata), Alti
        301 format(2(f11.5,1x),1x,'''',i8.8,i6.6,''' ''',a8,'  '' ',I3.3,1x,f7.1,1x)
        write (NULCQ,FMT='(a68,1x,i8,1x,i8,1x,i2)',ADVANCE='NO') CL_CENTETE, icq(1), icq(2), LevelType
        DO i=1,ipass - 1
          WRITE(NULCQ,FMT='(1x,i3,1x,ES17.10,2(1x,i2))',ADVANCE='NO') i_varno(2*i+1), r_obsvalue(2*i+1), icq(2*i+1:2*i+2)
        ENDDO
          WRITE(NULCQ,FMT='(1x,i3,1x,ES17.10,2(1x,i2))') i_varno(2*i+1), r_obsvalue(2*i+1), icq(2*i+1:2*i+2)
        icq   = 99
        ilela = -1
        i_varno(:)    = 0
        r_obsvalue(:) = rmdi
        LevelType = 0
      endif
    
    enddo boucle_wagon
  
  enddo boucle_obs
  
  deallocate(itabniv)
  100 continue
  call putdb('FCQ',0,I_NBOBS,info,0,zinfo,0)
enddo boucle_data

IF (LHOOK) CALL DR_HOOK('FCQODB_PILOTVERIF',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE fcqodb_PILOTVERIF
