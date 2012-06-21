
!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!    sous-programmes d'impressions
!         impr_init  -> batodb_init
!         impr_aero  -> portion bator_ticoli
!-------------------------------------------------------------
!  Modifications ODB
!-------------------------------------------------------------

SUBROUTINE impr_init

USE BATODB_MODULE
USE YOMCOCTP, ONLY : NSYNOP, NDRIBU, NSATOB, NAIREP, NTEMP, NPILOT
USE YOMCST, ONLY : RG
 
  write (NULOUT,1001)
  do J=1,JPNVS
    write (NULOUT,1002) (REF_STAT(J,JJ),JJ=1,6)
  enddo
  write (NULOUT,1010)
  write (NULOUT,1011)
  write (NULOUT,1012) ECTERO(NSYNOP,1,1,1)/RG, &
    &                    (ECTERO(NSYNOP,1,JJ,1),JJ=2,4)
  write (NULOUT,1013) ECTERO(NSYNOP,2,1,1)/RG, &
    &                    (ECTERO(NSYNOP,2,JJ,1),JJ=2,5)
  write (NULOUT,1020)
  write (NULOUT,1021) (ECTERO(NAIREP,1,3,J1),J1=1,JPNVS)
  write (NULOUT,1022) (ECTERO(NAIREP,1,2,J1),J1=1,JPNVS)
  write (NULOUT,1030)
  write (NULOUT,1031) (ECTERO(NSATOB,1,3,J1),J1=1,JPNVS)
  write (NULOUT,1032) (ECTERO(NSATOB,2,3,J1),J1=1,JPNVS)
  write (NULOUT,1033) (ECTERO(NSATOB,3,3,J1),J1=1,JPNVS)
  write (NULOUT,1034) (ECTERO(NSATOB,4,3,J1),J1=1,JPNVS)
  write (NULOUT,1035) (ECTERO(NSATOB,5,3,J1),J1=1,JPNVS)
  write (NULOUT,1040)
  write (NULOUT,1041) ECTERO(NDRIBU,1,1,1)/RG,&
    &                 ECTERO(NDRIBU,1,2,1),ECTERO(NDRIBU,1,3,1),&
    &                 ECTERO(NDRIBU,1,5,1)
  write (NULOUT,1050)
  write (NULOUT,1051) (ECTERO(NTEMP,1,1,J1)/RG,J1=1,JPNVS)
  write (NULOUT,1052) (ECTERO(NTEMP,1,2,J1),J1=1,JPNVS)
  write (NULOUT,1053) (ECTERO(NTEMP,1,3,J1),J1=1,JPNVS)
  write (NULOUT,1054) (ECTERO(NTEMP,1,4,J1),J1=1,10)
  write (NULOUT,1060)
  write (NULOUT,1061) (ECTERO(NPILOT,1,3,J1),J1=1,JPNVS)
  write(NULOUT,1070)
  write(NULOUT,1071) (NINT(REF_STAT(J,1)*.01),J=JPNVS,2,-1)
  J0 = JPNVS*(JPNVS-1)/2 + 1
  do JB = JPNVS-1 , 1 , -1
    write (NULOUT,1072) NINT(REF_STAT(JB,1)*.01),&
      &                (ETEOST(J0-J1)/RG,J1=1,JPNVS-JB)
    J0 = J0 - JPNVS + JB
  enddo
  write (NULOUT,1073) (ETEOHU(J1),J1=1,3)
  
! Formats
!------------
1001  FORMAT(//,38X,53('*'),/,38X,'*   ECARTS-TYPES D''ERREURS D''OBS',&
     &       'ERVATION UTILISES   *',/,38X,53('*'),//,'  Unites :   ',&
     &       'niveaux pression        en hPa',/,'  ------     geopot',&
     &       'entiel            en m',/,'             temperature   ',&
     &       '          en degres',/,'             vent             ',&
     &       '       en m/s',/,'             humidite relative      ',&
     &       ' de 0 a 1',/,'             epaisseur de couche     en m',&
     &       /,'             SST                     en degres',//&
     &       '  Definition du modele statistique de reference ',/,2X,&
     &       45('-'),//,' pression   sigma phi   sigma t  sigma uv   ',&
     &       '  kp      portee',/)
1002  FORMAT(F9.0,1X,4F10.2,3X,F8.0)
1010  FORMAT(//'  Messages SYNOP, SHIP, etc...   (NSYNOP)',/,&
     &         '  ----------------------------',/)
1011  FORMAT(30X,'Z        T        u/v      Hu       SST')
1012  FORMAT('       SYNOP           ',4F9.2)
1013  FORMAT('        SHIP           ',5F9.2)
1020  FORMAT(//,'  Messages AIREP   (NAIREP)',/,'  --------------',/)
1021  FORMAT(' pression en hPa  1000   950   900   850   800   700',&
     &       '   600   500   400   300   250   200   150   100    ',&
     &       '70    50    30    20    10',/,&
     &       '      u/v        ',19F6.2)
1022  FORMAT('       T         ',19F6.2)
1030  FORMAT(//,'  Messages SATOB   (NSATOB)   u/v',/,'  ------------',&
     &       '--',//,' pression en hPa  1000   950   900   850   ',&
     &       '800   700   600   500   400   300   250   200   150   ',&
     &       '100    70    50    30    20    10 ',/)
1031  FORMAT('     METEOSAT    ',19F6.2)
1032  FORMAT('       GOES      ',19F6.2)
1033  FORMAT('  sat. japonais  ',19F6.2)
1034  FORMAT('   sat. indien   ',19F6.2)
1035  FORMAT('   autres sat.   ',19F6.2)
1040  FORMAT(//,'  Messages DRIBU  (NDRIBU)',/,'  --------------')
1041  FORMAT(/,30X,'Z        T       u/v      SST',/,&
     &       '       DRIBU           ',4F9.2)
1050  FORMAT(//,'  Messages TEMP   (NTEMP)',/,'  -------------',//,&
     &       ' pression en hPa  1000   950   900   850   800   700',&
     &       '   600   500   400   300   250   200   150   100    70',&
     &       '    50    30    20    10',/)
1051  FORMAT('       Z         ',19F6.2)
1052  FORMAT('       T         ',19F6.2)
1053  FORMAT('      u/v        ',19F6.2)
1054  FORMAT(/,'   couches en hPa    sol   1000/950   950/900   900/',&
     &       '850   850/800   800/700   700/600   600/500   500/400 ',&
     &       '  400/300  aut. niv.',//,'       Hu     ',10F10.2,&
     &       '     0.14 ')
1060  FORMAT(//,'  Messages PILOT   (NPILOT)',/,'  --------------',//,&
     &       ' pression en hPa  1000   950   900   850   800   700',&
     &       '   600   500   400   300   250   200   150   100    70 ',&
     &       '   50    30    20    10',/)
1061  FORMAT('      u/v        ',19F6.2)
1070  FORMAT(//,'  Messages SATEM  (NSATEM)',/,'  -------------- ',/)
1071  FORMAT(4X,19I4)
1072  FORMAT(I4,19F4.0)
1073  FORMAT(/,'      humidite ',/,'      -------- ',//,&
     &       ' 1000/700   700/500   500/300 ',/,3(F8.2,2X),/)

RETURN
END SUBROUTINE impr_init

!=================================================================

SUBROUTINE impr_aero

#include "tsmbkind.h"
USE BATODB_MODULE, ONLY : INBOTP, IOBIN, IADRO, NCIOCH, NCISTD, &
 & NULOUT
USE YOMCOCTP, ONLY : NAIREP

implicit none
  INTEGER_M jobs0, jobs, ioch, imes, ifv, isupac, j
  INTEGER_M inbmaif(4,5)

  inbmaif(:,:) = 0
  jobs0=SUM(INBOTP(1:NAIREP-1))
  isupac=mod(IOBIN(IADRO(jobs0+jobs)+NCISTD)/1000000,10)
  do jobs=1,INBOTP(NAIREP)
    ioch=IOBIN(IADRO(jobs0+jobs)+NCIOCH)
    select case ( mod(ioch,1000) )
      case (141)   ; imes=1
      case (144)   ; imes=2
      case (145)   ; imes=3
      case default ; imes=4
    end select
    select case ( mod(ioch/10000,10) )
      case (3:4)   ; ifv=1
      case (5)     ; ifv=2
      case (6)     ; ifv=3
      case default ; ifv=4
    end select
    if ( isupac /= 1 ) then     !XXXXXXXXXXXXXXXXXXXXX
      inbmaif(imes,ifv)=inbmaif(imes,ifv)+1
      inbmaif(imes,5)=inbmaif(imes,5)+1
    endif
  enddo
  write (NULOUT,301) (inbmaif(1,j),j=1,5)
  write (NULOUT,302) (inbmaif(2,j),j=1,5)
  write (NULOUT,303) (inbmaif(3,j),j=1,5)
  write (NULOUT,304) (inbmaif(4,j),j=1,5)

! Formats
!------------
301 format(10X,'Observations AIREP retenues ',//, &
   & 12X,49('-'),/,11X,'|   vol      montee  descente  ', &
   & '  autre     total  |',/,2X,59('-'),/,' |  AIREP  |', &
   & 5(I7,'  |'),/,2X,59('-'))
302 format(' |  AMDAR  |',5(I7,'  |'),/,2X,59('-'))
303 format(' |   ACAR  |',5(I7,'  |'),/,2X,59('-'))
304 format(' |  autre  |',5(I7,'  |'),/,2X,59('-'),/)

RETURN
END SUBROUTINE impr_aero
