MODULE BATOR_IMPR_MOD

USE YOMHOOK, ONLY  : LHOOK,   DR_HOOK
USE PARKIND1, ONLY : JPIM, JPRD
USE PARDIMO, ONLY  : JPNOTP
USE BATOR_MODULE

IMPLICIT NONE

CONTAINS

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!    sous-programmes d'impressions
!         bator_imprinit  -> bator_init
!-------------------------------------------------------------
!  Modifications ODB
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!-------------------------------------------------------------

SUBROUTINE bator_imprinit

  USE YOMCOCTP, ONLY : NSYNOP, NDRIBU, NSATOB, NAIREP, NTEMP, NPILOT, NPAOB
  USE YOMCST, ONLY   : RG
 
  INTEGER(KIND=jpim) :: j, jj
  REAL(KIND=JPRD)    :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_IMPRINIT',0,ZHOOK_HANDLE)
    WRITE (BATOUT,1001)
  DO J=1,JPNVS
    WRITE (BATOUT,1002) (REF_STAT(J,JJ),JJ=1,6)
  ENDDO
  WRITE (BATOUT,1010)
  WRITE (BATOUT,1011)
  WRITE (BATOUT,1012) ECTERO(NSYNOP,1,1,1)/RG,ECTERO(NSYNOP,1,39,1), &
                    & ECTERO(NSYNOP,1,41,1),ECTERO(NSYNOP,1,58,1)
  WRITE (BATOUT,1013) ECTERO(NSYNOP,2,1,1)/RG,ECTERO(NSYNOP,2,39,1), &
                    & ECTERO(NSYNOP,1,41,1),ECTERO(NSYNOP,2,58,1),ECTERO(NSYNOP,2,11,1)
  WRITE (BATOUT,1020)
  WRITE (BATOUT,1021) ECTERO(NAIREP,1,3,:)
  WRITE (BATOUT,1022) ECTERO(NAIREP,1,2,:)
  WRITE (BATOUT,1030)
  WRITE (BATOUT,1031) ECTERO(NSATOB,1,3,:)
  WRITE (BATOUT,1032) ECTERO(NSATOB,2,3,:)
  WRITE (BATOUT,1033) ECTERO(NSATOB,3,3,:)
  WRITE (BATOUT,1034) ECTERO(NSATOB,4,3,:)
  WRITE (BATOUT,1035) ECTERO(NSATOB,5,3,:)
  WRITE (BATOUT,1040)
  WRITE (BATOUT,1041) ECTERO(NDRIBU,1,1,1)/RG,ECTERO(NDRIBU,1,39,1), &
                    & ECTERO(NDRIBU,1,41,1),ECTERO(NDRIBU,1,11,1)
  WRITE (BATOUT,1050)
  WRITE (BATOUT,1051) ECTERO(NTEMP,1,1,:)/RG
  WRITE (BATOUT,1052) ECTERO(NTEMP,1,2,:)
  WRITE (BATOUT,1053) ECTERO(NTEMP,1,3,:)
  WRITE (BATOUT,1054) ECTERO(NTEMP,1,29,1:10)
  WRITE (BATOUT,1060)
  WRITE (BATOUT,1061) ECTERO(NPILOT,1,3,:)
  WRITE(BATOUT,1070)
  WRITE(BATOUT,1071) ECTERO(NPAOB,1,1,1:4)

 IF (LHOOK) CALL DR_HOOK('BATOR_IMPRINIT',1,ZHOOK_HANDLE)
  RETURN
  
! Formats
!------------
1001  FORMAT(//,38X,53('*'),/,38X,'*   ECARTS-TYPES D''ERREURS D''OBS',&
 & 'ERVATION UTILISES   *',/,38X,53('*'),//,'  Unites :   ',&
 & 'niveaux pression        en hPa',/,'  ------     geopot',&
 & 'entiel            en m',/,'             temperature   ',&
 & '          en degres',/,'             vent             ',&
 & '       en m/s',/,'             humidite relative      ',&
 & ' de 0 a 1',/,'             epaisseur de couche     en m',&
 & /,'             SST                     en degres',//&
 & '  Definition du modele statistique de reference ',/,2X,&
 & 45('-'),//,' pression   sigma phi   sigma t  sigma uv   ',&
 & '  kp      portee',/)  
1002  FORMAT(F9.0,1X,4F10.2,3X,F8.0)
1010  FORMAT(//'  Messages SYNOP, SHIP, etc...   (NSYNOP)',/,&
 & '  ----------------------------',/)  
1011  FORMAT(30X,'Z        T        u/v      Hu       SST')
1012  FORMAT('       SYNOP           ',4F9.2)
1013  FORMAT('        SHIP           ',5F9.2)
1020  FORMAT(//,'  Messages AIREP   (NAIREP)',/,'  --------------',/)
1021  FORMAT(' pression en hPa  1000   950   900   850   800   700',&
 & '   600   500   400   300   250   200   150   100    ',&
 & '70    50    30    20    10',/,&
 & '      u/v        ',19F6.2)  
1022  FORMAT('       T         ',19F6.2)
1030  FORMAT(//,'  Messages SATOB   (NSATOB)   u/v',/,'  ------------',&
 & '--',//,' pression en hPa  1000   950   900   850   ',&
 & '800   700   600   500   400   300   250   200   150   ',&
 & '100    70    50    30    20    10 ',/)  
1031  FORMAT('     METEOSAT    ',19F6.2)
1032  FORMAT('       GOES      ',19F6.2)
1033  FORMAT('  sat. japonais  ',19F6.2)
1034  FORMAT('   sat. indien   ',19F6.2)
1035  FORMAT('   autres sat.   ',19F6.2)
1040  FORMAT(//,'  Messages DRIBU  (NDRIBU)',/,'  --------------')
1041  FORMAT(/,30X,'Z        T       u/v      SST',/,&
 & '       DRIBU           ',4F9.2)  
1050  FORMAT(//,'  Messages TEMP   (NTEMP)',/,'  -------------',//,&
 & ' pression en hPa  1000   950   900   850   800   700',&
 & '   600   500   400   300   250   200   150   100    70',&
 & '    50    30    20    10',/)  
1051  FORMAT('       Z         ',19F6.2)
1052  FORMAT('       T         ',19F6.2)
1053  FORMAT('      u/v        ',19F6.2)
1054  FORMAT(/,'   couches en hPa    sol   1000/950   950/900   900/',&
 & '850   850/800   800/700   700/600   600/500   500/400 ',&
 & '  400/300  aut. niv.',//,'       Hu     ',10F10.2,&
 & '     0.14 ')  
1060  FORMAT(//,'  Messages PILOT   (NPILOT)',/,'  --------------',//,&
 & ' pression en hPa  1000   950   900   850   800   700',&
 & '   600   500   400   300   250   200   150   100    70 ',&
 & '   50    30    20    10',/)  
1061  FORMAT('      u/v        ',19F6.2)
1070  FORMAT(//,'  Messages PAOB   (NPAOB)',/,'  -------------- ',//,&
 & ' pression en hPa   990   965   935',/)  
1071  FORMAT(4X,10F8.2)

END SUBROUTINE bator_imprinit

!=================================================================

SUBROUTINE bator_imprblack

  INTEGER(KIND=JPIM) :: jl, inb, j, jaction, iecr
  REAL(KIND=JPRD)    :: ZHOOK_HANDLE
  CHARACTER(LEN=3)   :: chprod, chvarno
  CHARACTER(LEN=180) :: cformat
  CHARACTER(LEN=50)  :: chaine, chaine0

  IF (LHOOK) CALL DR_HOOK('BATOR_IMPRBLACK',0,ZHOOK_HANDLE)

  DO jaction=-1,0
    IF (jaction ==0) THEN
      WRITE(BATOUT,101)
    ELSE
      WRITE(BATOUT,102)
    ENDIF     
    WRITE(BATOUT,10)
    DO jl=1,SUM(NBLNLOC)
      IF (LN_LOC(jl)%iaction /= jaction) CYCLE
      iecr    = 1
      chprod  = ''
      chvarno = ''
      IF (LN_LOC(jl)%iprod > 0) WRITE(chprod,'(i3)') LN_LOC(jl)%iprod 
      IF (LN_LOC(jl)%ivarno > 0) WRITE(chvarno,'(i3)') LN_LOC(jl)%ivarno
      WRITE(chaine,201) LN_LOC(jl)%iotp,LN_LOC(jl)%icodmes, &
                      &  LN_LOC(jl)%cident, chprod, chvarno
      IF (chaine /= chaine0) WRITE(BATOUT,*) chaine
      chaine0 = chaine
      IF (LN_LOC(jl)%code /= '') THEN
        SELECT CASE (LN_LOC(jl)%code)
          CASE ('')
            WRITE(BATOUT,203) LN_LOC(jl)%code,LN_LOC(jl)%vref(1:inb)
          CASE ('ZONA','ZONB','ZONC')
            WRITE(BATOUT,202) LN_LOC(jl)%code,int(LN_LOC(jl)%vref(1:4))
          CASE ('PROF')
            inb = LN_LOC(jl)%vref(1)
            WRITE(cformat,20) inb,inb+1 
            WRITE(BATOUT,cformat) LN_LOC(jl)%code,INT(LN_LOC(jl)%vref(2:1+inb+inb+1))
          CASE ('TOVS')
            DO j=1,20
              IF (LN_LOC(jl)%vref(j) == 0) EXIT
            ENDDO
            inb = j-1
            WRITE(cformat,30) inb
            WRITE(BATOUT,cformat) LN_LOC(jl)%code,INT(LN_LOC(jl)%vref(1:inb))
        END SELECT
      ENDIF
    ENDDO
  ENDDO

! formats
!---------
10  FORMAT(' typeobs  codetype    ident   codeprod  varno/sensor ')
20  FORMAT('10x,a4,2x,',i2,'i7,',i2,'i3')
30  FORMAT('10x,a4,2x,',i2,'i7')
101 FORMAT(//,' Donnees blacklistees ',/,'----------------------',/)
102 FORMAT(//,' Donnees eliminees    ',/,'----------------------',/)
201 FORMAT(4x,i2,7x,i3,4x,a8,5x,a3,5x,a3)
202 FORMAT(10x,a4,2x,4i7)
203 FORMAT(10x,a4,2x,9i7)

  IF (LHOOK) CALL DR_HOOK('BATOR_IMPRBLACK',1,ZHOOK_HANDLE)
  RETURN

END SUBROUTINE bator_imprblack

!=================================================================

SUBROUTINE bator_imprdata (ktnbtot)

  USE YOMCOCTP, ONLY : NSYNOP, NAIREP, NSATOB, NDRIBU,  NTEMP, NPILOT, &
                     & NSATEM,  NPAOB, NSCATT, NSRSCD, NATSCD, NSHSCD, NABSCD, NSHRED,   &
                     & NATSHS, NSYRCD, NAIRCD, NAMDAR, NACARS, NSTBCD, NSTB86, NDRBCD,   &
                     & NBATHY, NTESAC, NLDTCD, NSHTCD, NMBTMP, NTDROP, NLDPCD, NSHPCD,   &
                     & NSTMCD, NGTHRB, NWPPCD, NEWPPCD, NMBPLT, NRADOH, NSTB87, NRADAR,  &
                     & NSSMI, NLIMB
 
  INTEGER(KIND=JPIM), DIMENSION(JPNOTP,12),INTENT(IN) :: ktnbtot
<<<<<<< HEAD
  REAL(KIND=JPRB)                                    :: ZHOOK_HANDLE
=======
  REAL(KIND=JPRD)                                     :: ZHOOK_HANDLE
>>>>>>> mf-CY46T1_bf.02

  IF (LHOOK) CALL DR_HOOK('BATOR_IMPRDATA',0,ZHOOK_HANDLE)

  WRITE(BATOUT,100) 
! impression synop
  IF (ktnbtot(NSYNOP,1) > 0) THEN
    WRITE(BATOUT,101) 'synop ', ktnbtot(NSYNOP,1)
    WRITE(BATOUT,102) 'synop de surface    ',ktnbtot(NSYNOP,2)
    WRITE(BATOUT,102) 'synop ship          ',ktnbtot(NSYNOP,3)
    WRITE(BATOUT,102) 'synor               ',ktnbtot(NSYNOP,4)
    WRITE(BATOUT,102) 'radome              ',ktnbtot(NSYNOP,5)
    WRITE(BATOUT,102) 'gps sol             ',ktnbtot(NSYNOP,6)
<<<<<<< HEAD
    WRITE(BATOUT,102) 'bufr synop de surf  ',ktnbtot(NSYNOP,7)
    WRITE(BATOUT,102) 'bufr synop ship     ',ktnbtot(NSYNOP,8)
=======
>>>>>>> mf-CY46T1_bf.02
    WRITE(BATOUT,102) 'autres              ',ktnbtot(NSYNOP,1)-SUM(ktnbtot(NSYNOP,2:12))
  ENDIF
! impression airep
  IF (ktnbtot(NAIREP,1) > 0) THEN
    WRITE(BATOUT,101) 'airep ', ktnbtot(NAIREP,1)
    WRITE(BATOUT,102) 'airep               ',ktnbtot(NAIREP,2)
<<<<<<< HEAD
    WRITE(BATOUT,102) 'amdar               ',ktnbtot(NAIREP,4)
    WRITE(BATOUT,102) 'acar                ',ktnbtot(NAIREP,5)
    WRITE(BATOUT,102) 'wigos amdar         ',ktnbtot(NAIREP,6)
    WRITE(BATOUT,102) 'mode-s ehs          ',ktnbtot(NAIREP,7)
    WRITE(BATOUT,102) 'tamdar              ',ktnbtot(NAIREP,8)
    WRITE(BATOUT,102) 'acars w mr          ',ktnbtot(NAIREP,9)
=======
    WRITE(BATOUT,102) 'amdar               ',ktnbtot(NAIREP,3)
    WRITE(BATOUT,102) 'acar                ',ktnbtot(NAIREP,4)
    WRITE(BATOUT,102) 'mode-s ehs          ',ktnbtot(NAIREP,7)
>>>>>>> mf-CY46T1_bf.02
    WRITE(BATOUT,102) 'autres              ',ktnbtot(NAIREP,1)-SUM(ktnbtot(NAIREP,2:12))
  ENDIF
! impression satob
  IF (ktnbtot(NSATOB,1) > 0) THEN
    WRITE(BATOUT,101) 'satob ', ktnbtot(NSATOB,1)
    WRITE(BATOUT,102) 'satob               ',ktnbtot(NSATOB,2)
    WRITE(BATOUT,102) 'haute resolution    ',ktnbtot(NSATOB,3)
    WRITE(BATOUT,102) 'amv                 ',ktnbtot(NSATOB,4)
    WRITE(BATOUT,102) 'autres              ',ktnbtot(NSATOB,1)-SUM(ktnbtot(NSATOB,2:12))
  ENDIF
! impression dribu
  IF (ktnbtot(NDRIBU,1) > 0) THEN
    WRITE(BATOUT,101) 'dribu ', ktnbtot(NDRIBU,1)
    WRITE(BATOUT,102) 'dribu/buoy          ',ktnbtot(NDRIBU,2)
    WRITE(BATOUT,102) 'bathy               ',ktnbtot(NDRIBU,3)
    WRITE(BATOUT,102) 'tesac               ',ktnbtot(NDRIBU,4)
<<<<<<< HEAD
    WRITE(BATOUT,102) 'bufr moored buoy    ',ktnbtot(NDRIBU,5)
    WRITE(BATOUT,102) 'bufr drifter buoy   ',ktnbtot(NDRIBU,6)
=======
>>>>>>> mf-CY46T1_bf.02
    WRITE(BATOUT,102) 'autres              ',ktnbtot(NDRIBU,1)-SUM(ktnbtot(NDRIBU,2:12))
  ENDIF
! impression temp
  IF (ktnbtot(NTEMP,1) > 0) THEN
    WRITE(BATOUT,101) 'temp  ', ktnbtot(NTEMP,1)
    WRITE(BATOUT,102) 'temp                ',ktnbtot(NTEMP,2)
    WRITE(BATOUT,102) 'temp ship           ',ktnbtot(NTEMP,3)
    WRITE(BATOUT,102) 'temp mobile         ',ktnbtot(NTEMP,4)
    WRITE(BATOUT,102) 'temp drop           ',ktnbtot(NTEMP,5)
<<<<<<< HEAD
    WRITE(BATOUT,102) 'bufr land temp      ',ktnbtot(NTEMP,6)
    WRITE(BATOUT,102) 'bufr ship temp      ',ktnbtot(NTEMP,7)
=======
#ifdef HIRLAM
    WRITE(BATOUT,102) 'bufr land temp      ',ktnbtot(NTEMP,6)
    WRITE(BATOUT,102) 'bufr ship temp      ',ktnbtot(NTEMP,7)
#endif
>>>>>>> mf-CY46T1_bf.02
    WRITE(BATOUT,102) 'autres              ',ktnbtot(NTEMP,1)-SUM(ktnbtot(NTEMP,2:12))
  ENDIF
! impression pilot
  IF (ktnbtot(NPILOT,1) > 0) THEN
    WRITE(BATOUT,101) 'pilot ', ktnbtot(NPILOT,1)
    WRITE(BATOUT,102) 'pilot terrestre     ',ktnbtot(NPILOT,2)
    WRITE(BATOUT,102) 'pilot ship          ',ktnbtot(NPILOT,3)
    WRITE(BATOUT,102) 'profileur           ',ktnbtot(NPILOT,4)
    WRITE(BATOUT,102) 'profileur euro.     ',ktnbtot(NPILOT,5)
! obsolete?    WRITE(BATOUT,102) 'pilot mobile        ',ktnbtot(NPILOT,6)
    WRITE(BATOUT,102) 'doppler wind lidar  ',ktnbtot(NPILOT,6)
<<<<<<< HEAD
    WRITE(BATOUT,102) 'bufr land pilot     ',ktnbtot(NPILOT,7)
    WRITE(BATOUT,102) 'bufr ship pilot     ',ktnbtot(NPILOT,8)
=======
#ifdef HIRLAM
    WRITE(BATOUT,102) 'bufr land pilot     ',ktnbtot(NPILOT,7)
    WRITE(BATOUT,102) 'bufr ship pilot     ',ktnbtot(NPILOT,8)
#endif
>>>>>>> mf-CY46T1_bf.02
    WRITE(BATOUT,102) 'autres              ',ktnbtot(NPILOT,1)-SUM(ktnbtot(NPILOT,2:12))
  ENDIF
! impression satem
  IF (ktnbtot(NSATEM,1) > 0) THEN
    WRITE(BATOUT,101) 'satem ', ktnbtot(NSATEM,1)
    WRITE(BATOUT,102) 'divers              ',ktnbtot(NSATEM,2)
    WRITE(BATOUT,102) 'airs                ',ktnbtot(NSATEM,3)
    WRITE(BATOUT,102) 'ssmi                ',ktnbtot(NSATEM,4)
    WRITE(BATOUT,102) 'autres              ',ktnbtot(NSATEM,1)-SUM(ktnbtot(NSATEM,2:12))
  ENDIF
! impression paob
  IF (ktnbtot(NPAOB,1) > 0) THEN
    WRITE(BATOUT,101) 'paob  ', ktnbtot(NPAOB,1)
  ENDIF
! impression scatt
  IF (ktnbtot(NSCATT,1) > 0) THEN
    WRITE(BATOUT,101) 'scatt ', ktnbtot(NSCATT,1)
  ENDIF
! impression radar
  IF (ktnbtot(NRADAR,1) > 0) THEN
    WRITE(BATOUT,101) 'radar ', ktnbtot(NRADAR,1)
  ENDIF
! impression limb
  IF (ktnbtot(NLIMB,1) > 0) THEN
    WRITE(BATOUT,101) 'limb ', ktnbtot(NLIMB,1)
  ENDIF
! impression globale
  WRITE(BATOUT,103) SUM(ktnbtot(1:JPNOTP,1))


! Formats
!-----------------------------------------
100 format(/,'****** Donnees archivees ******',/)
101 format('observations : ',a6,i10)
102 format(5x,a20,i10)
103 format('Nb total d''observations : ',i10) 

  IF (LHOOK) CALL DR_HOOK('BATOR_IMPRDATA',1,ZHOOK_HANDLE)
  RETURN

END SUBROUTINE bator_imprdata

END MODULE BATOR_IMPR_MOD
!=================================================================
