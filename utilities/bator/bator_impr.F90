
!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!    sous-programmes d'impressions
!         bator_imprinit  -> bator_init
!-------------------------------------------------------------
!  Modifications ODB
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!-------------------------------------------------------------

SUBROUTINE bator_imprinit

USE BATOR_MODULE
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCOCTP, ONLY : NSYNOP, NDRIBU, NSATOB, NAIREP, NTEMP, NPILOT, NPAOB
USE YOMCST, ONLY : RG
 
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('BATOR_IMPRINIT',0,ZHOOK_HANDLE)
write (NULOUT,1001)
do J=1,JPNVS
  write (NULOUT,1002) (REF_STAT(J,JJ),JJ=1,6)
enddo
write (NULOUT,1010)
write (NULOUT,1011)
write (NULOUT,1012) ECTERO(NSYNOP,1,1,1)/RG,ECTERO(NSYNOP,1,39,1), &
 & ECTERO(NSYNOP,1,41,1),ECTERO(NSYNOP,1,58,1)
write (NULOUT,1013) ECTERO(NSYNOP,2,1,1)/RG,ECTERO(NSYNOP,2,39,1), &
 & ECTERO(NSYNOP,1,41,1),ECTERO(NSYNOP,2,58,1),ECTERO(NSYNOP,2,11,1)
write (NULOUT,1020)
write (NULOUT,1021) ECTERO(NAIREP,1,3,:)
write (NULOUT,1022) ECTERO(NAIREP,1,2,:)
write (NULOUT,1030)
write (NULOUT,1031) ECTERO(NSATOB,1,3,:)
write (NULOUT,1032) ECTERO(NSATOB,2,3,:)
write (NULOUT,1033) ECTERO(NSATOB,3,3,:)
write (NULOUT,1034) ECTERO(NSATOB,4,3,:)
write (NULOUT,1035) ECTERO(NSATOB,5,3,:)
write (NULOUT,1040)
write (NULOUT,1041) ECTERO(NDRIBU,1,1,1)/RG,ECTERO(NDRIBU,1,39,1), &
 ECTERO(NDRIBU,1,41,1),ECTERO(NDRIBU,1,11,1)
write (NULOUT,1050)
write (NULOUT,1051) ECTERO(NTEMP,1,1,:)/RG
write (NULOUT,1052) ECTERO(NTEMP,1,2,:)
write (NULOUT,1053) ECTERO(NTEMP,1,3,:)
write (NULOUT,1054) ECTERO(NTEMP,1,29,1:10)
write (NULOUT,1060)
write (NULOUT,1061) ECTERO(NPILOT,1,3,:)
write(NULOUT,1070)
write(NULOUT,1071) ECTERO(NPAOB,1,1,1:4)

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

USE BATOR_MODULE
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
 
INTEGER(KIND=JPIM) :: jl, inb, j, jaction, iecr
REAL(KIND=JPRB) :: ZHOOK_HANDLE
character :: chprod*3, chvarno*3, cformat*180, chaine*50, chaine0*50
IF (LHOOK) CALL DR_HOOK('BATOR_IMPRBLACK',0,ZHOOK_HANDLE)

do jaction=-1,0
  if (jaction ==0) then
    write(NULOUT,101)
  else
    write(NULOUT,102)
  endif     
  write(NULOUT,10)
  do jl=1,INBLNLOC
    if (LN_LOC(jl)%iaction /= jaction) cycle
    iecr=1 ; chprod='' ; chvarno=''
    if (LN_LOC(jl)%iprod > 0) write(chprod,'(i3)') LN_LOC(jl)%iprod 
    if (LN_LOC(jl)%ivarno > 0) write(chvarno,'(i3)') LN_LOC(jl)%ivarno
    write(chaine,201) LN_LOC(jl)%iotp,LN_LOC(jl)%icodmes, &
      &  LN_LOC(jl)%cident, chprod, chvarno
    if (chaine /= chaine0) write(NULOUT,*) chaine
    chaine0=chaine
    if (LN_LOC(jl)%code /= '') then
      select case (LN_LOC(jl)%code)
      case ('')
        write(NULOUT,203) LN_LOC(jl)%code,LN_LOC(jl)%vref(1:inb)
      case ('ZONA','ZONB','ZONC')
        write(NULOUT,202) LN_LOC(jl)%code,int(LN_LOC(jl)%vref(1:4))
      case ('PROF')
        inb=LN_LOC(jl)%vref(1)
        write(cformat,20) inb,inb+1 
        write(NULOUT,cformat) LN_LOC(jl)%code,int(LN_LOC(jl)%vref(2:1+inb+inb+1))
      case ('TOVS')
        do j=1,20
          if (LN_LOC(jl)%vref(j) == 0) exit
        enddo
        inb=j-1
        write(cformat,30) inb
        write(NULOUT,cformat) LN_LOC(jl)%code,int(LN_LOC(jl)%vref(1:inb))
      end select
    endif
  enddo
enddo

! formats
!---------
10  FORMAT(' typeobs  codetype    ident   codeprod  varno/sensor ')
20  FORMAT('10x,a4,2x,',i2,'i7,',i2,'i3')
30  FORMAT('10x,a4,2x,',i2,'i7')
101 FORMAT(//,' Donnees blacklistees ',/,'----------------------',/)
102 FORMAT(//,' Donnees éliminees    ',/,'----------------------',/)
201 FORMAT(4x,i2,7x,i3,4x,a8,5x,a3,5x,a3)
202 FORMAT(10x,a4,2x,4i7)
203 FORMAT(10x,a4,2x,9i7)

IF (LHOOK) CALL DR_HOOK('BATOR_IMPRBLACK',1,ZHOOK_HANDLE)
RETURN

END SUBROUTINE bator_imprblack

!=================================================================
