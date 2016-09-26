
SUBROUTINE fcqodb_solverif(CD_NOMBASE)

!==========================================================================
! 23/01/2015 F. GUILLAUME : creation.
!==========================================================================

!  - 0 -  Declaration des variables
!----------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE FCQODB_MODULE
USE VARNO_MODULE, ONLY : VARNO
USE YOMVNMB, ONLY   : NVNUMB

implicit none

#include "getdb.h"
#include "putdb.h"

CHARACTER(LEN=4), INTENT(IN)     :: CD_NOMBASE 
INTEGER(KIND=JPIM)               :: icq(30), ilela(30)
INTEGER(KIND=jpim),DIMENSION(30) :: i_varno
REAL(KIND=JPRB),DIMENSION(30)    :: r_obsvalue
INTEGER(KIND=JPIM)               :: info(2), I_NBOBS, jobs, jw, ip, idecod, ictyp(6), jdata
INTEGER(KIND=JPIM)               :: idatobs, iheurobs, ipass, i
INTEGER(KIND=JPIM)               :: ivnm, iflg, idsta, idev1, icln, icql, icu 
INTEGER(KIND=jpim)               :: SiteDep, Pmer
REAL(KIND=JPRB)                  :: zinfo(0), zlat, zlon, Alti
CHARACTER(LEN=74)                :: CL_CENTETE
CHARACTER(LEN=8)                 :: clindic
CHARACTER(LEN=20)                :: cdata(6)
REAL(KIND=JPRB)                  :: ZHOOK_HANDLE

#include "fcqodb_fonction.func.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('FCQODB_SOLVERIF',0,ZHOOK_HANDLE)

ipass    = 7
cdata(1) = 'SOLVERIF            ' ; ictyp(1) = 11
cdata(2) = 'SOLVERIF            ' ; ictyp(2) = 14
cdata(3) = 'SOLVERIF            ' ; ictyp(3) = 15
cdata(4) = 'SOLVERIF            ' ; ictyp(4) = 16
cdata(5) = 'SOLVERIF            ' ; ictyp(5) = 21
cdata(6) = 'SOLVERIF            ' ; ictyp(6) = 24

!  - 1 -  traitement des NSYNOP - 11 - 14 - 15 - 16 - 21 - 24
! --------------------------------------------------------------

boucle_data : do jdata=1,6
  info(:) = 0
  I_NBOBS = 0
  call getdb('FCQ',0,I_NBOBS,info,0,zinfo,0,-1,-1,-1,1,ictyp(jdata),-1)  
  if(I_NBOBS == 0) GOTO 100

  write (6,201) cdata(jdata), CLDATE, CLHEUR(1:6), I_NBOBS 
  write (NULCQ,202) cdata(jdata), I_NBOBS, ipass
  201 format('  ''FLAG '' ''',a20,''' ''',a8,a6,'''',i7,1x,i2)
  202 format('  ''FLAG '' ''',a20,''' ',i7,1x,i2)

  boucle_obs : do jobs=1,I_NBOBS
    icq        = 99
    ilela      = -1
    idatobs    = ROBHDR(jobs,MDBDAT)
    iheurobs   = ROBHDR(jobs,MDBETM)
    clindic    = ADJUSTL(transfer(ROBHDR(jobs,MDBSID),clindic))
    zlat       = ROBHDR(jobs,MDBLAT) * RADDEG
    zlon       = ROBHDR(jobs,MDBLON) * RADDEG
    Alti       = ROBHDR(jobs,MDBALT)
    IF (Alti == rmdi) Alti = 99999.9_jprb
    SiteDep    = NINT(ROBHDR(jobs,MDBSTD))
    i_varno    = 0
    r_obsvalue = rmdi
    Pmer      = 999999

    boucle_wagon : do jw=MLNKH2B(jobs),MLNKH2B(jobs+1)-1
      ivnm = ROBODY(jw,MDBVNM)
! traitement sur ECMA apres screening
!----------------------------------------
      if ( CD_NOMBASE == 'ECMA' ) then
        icln  = 0 ; icql  = 0 ; icu   = 0
        idev1 = ROBODY(jw,MDBDEV1)
        idsta = ROBODY(jw,MDBDSTA)
        if (idsta /= int(RMDI)) then
          icln = KBITLU(idev1,10,1) + 1
          icql = icln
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
        i_varno(ip)      = ivnm
      endif

! recuperation de la pmer
      if (ivnm == VARNO%PMSL) Pmer = NINT(ROBODY(jw,MDBVAR))

! varno=88 - ip=11   ip /= 20  -> ilela(12) ==0 dans tous les cas
      if ((ivnm == VARNO%RR).and.(ilela(14) == 0)) then  ! if (ivnm == VARNO%RR) 
        r_obsvalue(ip) = r_obsvalue(ip)*nint(ROBODY(jw,MDBPRL))
        icq(13)   = nint(ROBODY(jw,MDBPRL)) / 3600
        ilela(13) = 0
! duree de pluie supéreure à 24 rejetee
        if (icq(13) > 99) then
          icq(13)   = 99
          ilela(13) =-1
        endif
      endif
    enddo boucle_wagon

! mise a jour pour dd/ff a partir de u/v
    if ( ilela(1) == 0 ) then      ! => u et v sont presents
      icq(1) = IDEM(icq(1)/10,icq(3)/10)*10 + IDEM(MOD(icq(1),10),MOD(icq(3),10))  
      icq(3) = icq(1)
      icq(2) = IDEM(icq(2)/10,icq(4)/10)*10 + IDEM(MOD(icq(2),10),MOD(icq(4),10))  
      icq(4) = icq(2)
    else
      icq(1:4)   = 99
      ilela(1:4) = -1
    endif
    write(CL_CENTETE,301) zlat, zlon, idatobs, iheurobs, clindic, ictyp(jdata), Alti, Pmer
    301 format(2(f11.5,1x),1x,'''',i8.8,i6.6,''' ''',a8,'  '' ',I3.3,1x,f7.1,1x,I6.6,1x)
    write (NULCQ,FMT='(a74)',ADVANCE='NO') CL_CENTETE
        DO i=1,ipass
          SELECT CASE (i)
          CASE (7)
            WRITE(NULCQ,FMT='(1x,i3,1x,ES17.10,2(1x,i2))',ADVANCE='NO') i_varno(i*2), r_obsvalue(i*2), icq(i*2-1:i*2)
          CASE DEFAULT
            WRITE(NULCQ,FMT='(1x,i3,1x,ES17.10,2(1x,i2))',ADVANCE='NO') i_varno((i-1)*2+1), r_obsvalue((i-1)*2+1), icq((i-1)*2+1:(i-1)*2+2)
          END SELECT
        ENDDO
        WRITE(NULCQ,FMT='(1x)') 

  enddo boucle_obs
100 continue
  call putdb('FCQ',0,I_NBOBS,info,0,zinfo,0)
enddo boucle_data

IF (LHOOK) CALL DR_HOOK('FCQODB_SOLVERIF',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE fcqodb_solverif
