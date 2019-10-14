MODULE BATOR_SAISIES_MOD

USE PARKIND1, ONLY : JPIM, JPRD
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
<<<<<<< HEAD
USE YOMCOCTP, ONLY : NSYNOP,  NAIREP,  NSATOB,  NDRIBU,   NTEMP,  NPILOT,  NSATEM, &
                   &  NPAOB,  NSCATT, &
                   & NSRSCD,  NATSCD,  NSHSCD,  NABSCD,  NSHRED,  NATSHS,  NSYRCD, &
                   & NBLSCD,  NBSSCD, &
                   & NAIRCD,  NAMDAR,  NACARS, NWAMDAR,  NMDEHS,NACARSMR, &
                   & NDRBCD,  NBATHY,  NTESAC, NBUOYM,   NBUOYD, &
                   & NLDTCD,  NSHTCD,  NMBTMP,  NTDROP,  NLBTEM,  NSBTEM, &
                   & NLDPCD,  NSHPCD,  NMBPLT, NBLDPCD, NBSHPCD,  NWPPCD, NEWPPCD,  &
                   & NSTBCD,  NSTB86,  NSTB87, &
                   & NSTMCD,  NGTHRB,  NRADOH,  NRADAR,  &
                   & NSSMI,   NLIMB,   NPGPS,  NTYPHO,  NGPSRO, NDWLPCD, NLIDAR
=======
USE YOMCOCTP, ONLY : NSYNOP, NAIREP, NSATOB, NDRIBU,  NTEMP, NPILOT, &
                   & NSATEM,  NPAOB, NSCATT, NSRSCD, NATSCD, NSHSCD, NABSCD, NSHRED,   &
                   & NATSHS, NSYRCD, NAIRCD, NAMDAR, NACARS, NSTBCD, NSTB86, NDRBCD,   &
                   & NBATHY, NTESAC, NLDTCD, NSHTCD, NMBTMP, NTDROP, NLDPCD, NSHPCD,   &
                   & NSTMCD, NGTHRB, NWPPCD, NEWPPCD, NMBPLT, NRADOH, NSTB87, NRADAR,  &
                   & NSSMI, NLIMB, NPGPS, NTYPHO, NGPSRO, NDWLPCD, NLIDAR, &
! the following ones are only used by HIRLAM
                   & NLBTEM, NSBTEM, NBLDPCD, NBSHPCD, NMDEHS
! end of HIRLAM use
>>>>>>> mf-CY46T1_bf.02
USE YOMCMDDR
USE PARDIMO, ONLY  : JPNOTP
USE PARCMA, ONLY   : JPXSATS
USE YOMDB
USE BATOR_MODULE
USE VARNO_MODULE, ONLY : VARNO
USE BATOR_IMPR_MOD

IMPLICIT NONE

!=============================================================
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  Sous-programmes 
!     bator_saisieloco   
!     bator_saisiewagons
!     bator_saisiesigmao
!     bator_saisieddr
!     bator_saisielndiap, bator_saisielndiapw
!     bator_saisielnloc, bator_saisielnlocw
!=============================================================

CONTAINS

SUBROUTINE bator_saisieloco

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!   ZDATALOC : (jobs,i)
!-------------------------------------------------------------
! Modifications  ODB
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        C.Payan       12-Dec-2008 CY35T2 SubCenter added for Scatt
!        F. Guillaume  06-Dec-2010 Subcenter added for atovs
!-------------------------------------------------------------

#include "bator_fonction.func.h"

  INTEGER(KIND=JPIM) :: jobs, iotp, icodmes, itypspe, idivers
  REAL(KIND=JPRD)    :: ZHOOK_HANDLE

! - 1 - caracteristique de l'obs NCMOCH
!=========================================================

  IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELOCO',0,ZHOOK_HANDLE)

  boucle_obs : DO jobs=1,INBOBS
    iotp    = INT(ZENT(jobs,NCIOTP))
    icodmes = MOD( INT(ZENT(jobs,NCIOCH)) , 1000 )
    itypspe = MOD( INT(ZENT(jobs,NCIOCH))/1000 , 1000 )
    idivers = INT(ZENT(jobs,NCIOCH))/1000000

    IF (icodmes==NDWLPCD) THEN ! LIDAR AEOLUS
      ZDATALOC(jobs,2) = icodmes
      ZDATALOC(jobs,3) = itypspe             ! code producteur
      ZDATALOC(jobs,4) = ZENTSUP(jobs,5)     ! retrtype
      ZDATALOC(jobs,8) = ZENTSUP(jobs,1)     ! sensor
      ZDATALOC(jobs,9) = idivers             ! code sous-producteur aeolus
    ELSEIF ( ANY(iotp==(/NSYNOP,NDRIBU,NTEMP,NPILOT/)) ) THEN  
      ZDATALOC(jobs,2) = icodmes
      ZDATALOC(jobs,3) = itypspe             ! type station
      ZDATALOC(jobs,4) = ZDATALOC(jobs,8)
      ZDATALOC(jobs,5) = idivers             ! gps sol 
    ELSEIF (iotp == NAIREP ) THEN
      ZDATALOC(jobs,2) = icodmes
      ZDATALOC(jobs,3) = MOD(itypspe,10)     ! systeme de navigation
      ZDATALOC(jobs,4) = itypspe/10          ! phase de vol
    ELSEIF (iotp == NSATOB ) THEN
      IF (MOD(icodmes,100) /= NSTB87 ) THEN  ! cases icodmes /= ?90
        ZDATALOC(jobs,2) = icodmes           
        ZDATALOC(jobs,4) = MOD(idivers,10)   ! methode de calcul des vents
      ELSE
        ZDATALOC(jobs,2) = NSTB87            ! icodmes=NSTB87 (=90)
        ZDATALOC(jobs,4) = INT(icodmes/100)  ! methode de calcul des vents OMM < 10
      ENDIF
      ZDATALOC(jobs,3) = itypspe             ! code producteur
      ZDATALOC(jobs,8) = ZENTSUP(jobs,6)     ! sensor
      ZDATALOC(jobs,9) = idivers             ! code sous-producteur
    ELSEIF (iotp == NSATEM ) THEN
      ZDATALOC(jobs,2) = icodmes
      ZDATALOC(jobs,3) = itypspe             ! code producteur
      ZDATALOC(jobs,9) = idivers             ! code sous-producteur
      ZDATALOC(jobs,8) = ZENTSUP(jobs,1)     ! sensor
      IF (CLSID(jobs)(6:8) == '784') ZDATALOC(jobs,8) = 11
    ELSEIF ( icodmes == NTYPHO) THEN         ! (paob)
      ZDATALOC(jobs,2) = icodmes
      ZDATALOC(jobs,3) = itypspe             ! code producteur
    ELSEIF (iotp == NSCATT ) THEN
      ZDATALOC(jobs,2) = icodmes
      ZDATALOC(jobs,3) = itypspe             ! code producteur
      ZDATALOC(jobs,8) = ZENTSUP(jobs,1)     ! sensor
      ZDATALOC(jobs,9) = idivers             ! code sous-producteur (EARS Ascat=1 sinon =0)
    ELSEIF ( iotp == NLIMB .AND. icodmes == NGPSRO) THEN ! (gpsro)
      ZDATALOC(jobs,2) = icodmes
      ZDATALOC(jobs,4) = ZENTSUP(jobs,4)     ! gpsro QC flag
      ZDATALOC(jobs,8) = ZENTSUP(jobs,6)     ! sensor
    ELSE
      ZDATALOC(jobs,2) = icodmes ! because use of ZDATALOC(jobs,2) in ecritures
    ENDIF

  ENDDO boucle_obs

  IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELOCO',1,ZHOOK_HANDLE)

END SUBROUTINE bator_saisieloco

!=============================================================

SUBROUTINE bator_saisieddr(KTNBDATA)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000

!  arguments
!-------------------------------------------------------------

#include "bator_fonction.func.h"

  INTEGER(KIND=JPIM),DIMENSION(INBPOOL,JPNOTP,12), INTENT(OUT) :: KTNBDATA
<<<<<<< HEAD
  INTEGER(KIND=JPIM),DIMENSION(JPXSATS,2)                      :: itnbsat
=======
  INTEGER(KIND=JPIM),DIMENSION(JPXSATS,2)                     :: itnbsat
>>>>>>> mf-CY46T1_bf.02
  INTEGER(KIND=JPIM),DIMENSION(JPNOTP,12)                      :: itnbtot
  INTEGER(KIND=JPIM) :: jobs, iotp, icodmes, jsat, j, iindic, ipool, jotp
  REAL(KIND=JPRD)    :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_SAISIEDDR',0,ZHOOK_HANDLE)
  KTNBDATA(:,:,:) = 0
  itnbsat(:,:)    = 0

! - 1 - decomptes des donnees
!-------------------------------------------------------------

  boucle_obs_1 : do jobs=1,INBOBS
    icodmes = MOD(INT(ZENT(jobs,NCIOCH)), 1000) ! eventually updated in NSTB87 case (iotp=NSATOB)
    iotp    = INT(ZENT(jobs,NCIOTP))
    ipool   = INT(ZDATALOC(jobs,6))

! - 1.1 - traitement des NSYNOP
!.............................................................
    IF (iotp == NSYNOP) THEN
      KTNBDATA(ipool,NSYNOP,1) = KTNBDATA(ipool,NSYNOP,1) + 1
      IF ((icodmes == NSRSCD).OR.(icodmes == NATSCD)) THEN
        KTNBDATA(ipool,NSYNOP,2) = KTNBDATA(ipool,NSYNOP,2) + 1
      ELSEIF ((icodmes == NSHSCD).OR.(icodmes == NABSCD).OR. &
            & (icodmes == NSHRED).OR.(icodmes == NATSHS)) THEN  
        KTNBDATA(ipool,NSYNOP,3) = KTNBDATA(ipool,NSYNOP,3) + 1
      ELSEIF (icodmes == NSYRCD) THEN
        KTNBDATA(ipool,NSYNOP,4) = KTNBDATA(ipool,NSYNOP,4) + 1
      ELSEIF (icodmes == NRADOH) THEN
        KTNBDATA(ipool,NSYNOP,5) = KTNBDATA(ipool,NSYNOP,5) + 1
      ELSEIF (icodmes == NPGPS) THEN
        KTNBDATA(ipool,NSYNOP,6) = KTNBDATA(ipool,NSYNOP,6) + 1
      ELSEIF (icodmes == NBLSCD) THEN
        KTNBDATA(ipool,NSYNOP,7) = KTNBDATA(ipool,NSYNOP,7) + 1
      ELSEIF (icodmes == NBSSCD) THEN
        KTNBDATA(ipool,NSYNOP,8) = KTNBDATA(ipool,NSYNOP,8) + 1
      ENDIF

! - 1.2 - traitement des NAIREP
!.............................................................
    ELSEIF (iotp == NAIREP) THEN
      KTNBDATA(ipool,NAIREP,1) = KTNBDATA(ipool,NAIREP,1) + 1
      IF (icodmes == NAIRCD) THEN
        KTNBDATA(ipool,NAIREP,2) = KTNBDATA(ipool,NAIREP,2) + 1
      ELSEIF (icodmes == NAMDAR) THEN
        KTNBDATA(ipool,NAIREP,4) = KTNBDATA(ipool,NAIREP,4) + 1
<<<<<<< HEAD
      ELSEIF (icodmes == NACARS) THEN
        KTNBDATA(ipool,NAIREP,5) = KTNBDATA(ipool,NAIREP,5) + 1
      ELSEIF (icodmes == NWAMDAR) THEN
        KTNBDATA(ipool,NAIREP,6) = KTNBDATA(ipool,NAIREP,6) + 1
      ELSEIF (icodmes == NMDEHS) THEN
        KTNBDATA(ipool,NAIREP,7) = KTNBDATA(ipool,NAIREP,7) + 1
      ELSEIF (icodmes == NACARSMR) THEN
        KTNBDATA(ipool,NAIREP,9) = KTNBDATA(ipool,NAIREP,9) + 1
=======
      ELSEIF (icodmes == NMDEHS) THEN
        KTNBDATA(ipool,NAIREP,7) = KTNBDATA(ipool,NAIREP,7) + 1
>>>>>>> mf-CY46T1_bf.02
      ENDIF

! - 1.3 - traitement des NSATOB
!.............................................................
    ELSEIF (iotp == NSATOB) THEN
      KTNBDATA(ipool,NSATOB,1) = KTNBDATA(ipool,NSATOB,1) + 1
      IF (MOD(icodmes,100) == NSTB87) icodmes=NSTB87 ! other cases /= ?90
      IF (icodmes == NSTBCD) THEN
        KTNBDATA(ipool,NSATOB,2) = KTNBDATA(ipool,NSATOB,2) + 1
      ELSEIF (icodmes == NSTB86) THEN
        KTNBDATA(ipool,NSATOB,3) = KTNBDATA(ipool,NSATOB,3) + 1
      ELSEIF (icodmes == NSTB87) THEN
        KTNBDATA(ipool,NSATOB,4) = KTNBDATA(ipool,NSATOB,4) + 1
      ENDIF

! - 1.4 - traitement des NDRIBU
!.............................................................
    ELSEIF (iotp == NDRIBU) THEN
      KTNBDATA(ipool,NDRIBU,1) = KTNBDATA(ipool,NDRIBU,1) + 1
      IF (icodmes == NDRBCD) THEN
        KTNBDATA(ipool,NDRIBU,2) = KTNBDATA(ipool,NDRIBU,2) + 1
      ELSEIF (icodmes == NBATHY) THEN
        KTNBDATA(ipool,NDRIBU,3) = KTNBDATA(ipool,NDRIBU,3) + 1
      ELSEIF (icodmes == NTESAC) THEN
        KTNBDATA(ipool,NDRIBU,4) = KTNBDATA(ipool,NDRIBU,4) + 1
      ELSEIF (icodmes == NBUOYM) THEN
        KTNBDATA(ipool,NDRIBU,5) = KTNBDATA(ipool,NDRIBU,5) + 1
      ELSEIF (icodmes == NBUOYD) THEN
        KTNBDATA(ipool,NDRIBU,6) = KTNBDATA(ipool,NDRIBU,6) + 1
      ENDIF

! - 1.5 - traitement des NTEMP
!.............................................................
    ELSEIF (iotp == NTEMP) THEN
      KTNBDATA(ipool,NTEMP,1) = KTNBDATA(ipool,NTEMP,1) + 1
      IF (icodmes == NLDTCD) THEN
        KTNBDATA(ipool,NTEMP,2) = KTNBDATA(ipool,NTEMP,2) + 1
      ELSEIF (icodmes == NSHTCD) THEN
        KTNBDATA(ipool,NTEMP,3) = KTNBDATA(ipool,NTEMP,3) + 1
      ELSEIF (icodmes == NMBTMP) THEN
        KTNBDATA(ipool,NTEMP,4) = KTNBDATA(ipool,NTEMP,4) + 1
      ELSEIF (icodmes == NTDROP) THEN
        KTNBDATA(ipool,NTEMP,5) = KTNBDATA(ipool,NTEMP,5) + 1
<<<<<<< HEAD
=======
#ifdef HIRLAM
>>>>>>> mf-CY46T1_bf.02
      ELSEIF (icodmes == NLBTEM) THEN
        KTNBDATA(ipool,NTEMP,6) = KTNBDATA(ipool,NTEMP,6) + 1
      ELSEIF (icodmes == NSBTEM) THEN
        KTNBDATA(ipool,NTEMP,7) = KTNBDATA(ipool,NTEMP,7) + 1
<<<<<<< HEAD
=======
#endif
>>>>>>> mf-CY46T1_bf.02
      ENDIF

! - 1.6 - traitement des NPILOT
!.............................................................
    ELSEIF (iotp == NPILOT) THEN
      KTNBDATA(ipool,NPILOT,1) = KTNBDATA(ipool,NPILOT,1) + 1
      IF (icodmes == NLDPCD) THEN
        KTNBDATA(ipool,NPILOT,2) = KTNBDATA(ipool,NPILOT,2) + 1
      ELSEIF (icodmes == NSHPCD) THEN
        KTNBDATA(ipool,NPILOT,3) = KTNBDATA(ipool,NPILOT,3) + 1
      ELSEIF (icodmes == NWPPCD) THEN
        KTNBDATA(ipool,NPILOT,4) = KTNBDATA(ipool,NPILOT,4) + 1
      ELSEIF (icodmes == NEWPPCD) THEN
        KTNBDATA(ipool,NPILOT,5) = KTNBDATA(ipool,NPILOT,5) + 1
!CP obsolete? see  sucmoctp.F90  ELSEIF (icodmes == NMBPLT) THEN
      ELSEIF (icodmes == NDWLPCD) THEN
        KTNBDATA(ipool,NPILOT,6) = KTNBDATA(ipool,NPILOT,6) + 1
<<<<<<< HEAD
=======
#ifdef HIRLAM
>>>>>>> mf-CY46T1_bf.02
      ELSEIF (icodmes == NBLDPCD) THEN
        KTNBDATA(ipool,NPILOT,7) = KTNBDATA(ipool,NPILOT,7) + 1
      ELSEIF (icodmes == NBSHPCD) THEN
        KTNBDATA(ipool,NPILOT,8) = KTNBDATA(ipool,NPILOT,8) + 1
<<<<<<< HEAD
=======
#endif
>>>>>>> mf-CY46T1_bf.02
      ENDIF

! - 1.7 - traitement des NSATEM
!.............................................................
    ELSEIF (iotp == NSATEM) THEN
      READ(CLSID(jobs)(6:8),'(i3)') iindic
      blsat : DO jsat=1,JPXSATS
        IF ((itnbsat(jsat,1) /= 0).AND.(iindic == itnbsat(jsat,1)).OR. &
          & (itnbsat(jsat,1) == 0)) THEN  
          itnbsat(jsat,1) = iindic
          itnbsat(jsat,2) = itnbsat(jsat,2) + 1
          EXIT blsat
        ENDIF
      ENDDO blsat
      KTNBDATA(ipool,NSATEM,1) = KTNBDATA(ipool,NSATEM,1) + 1
      IF (icodmes == NGTHRB) THEN                  
        IF (INT(ZDATALOC(jobs,8)) /= 11) THEN  ! pas airs   sensor=11
          KTNBDATA(ipool,NSATEM,2) = KTNBDATA(ipool,NSATEM,2) + 1
        ELSE
          KTNBDATA(ipool,NSATEM,3) = KTNBDATA(ipool,NSATEM,3) + 1
        ENDIF
      ELSEIF (icodmes == NSSMI) THEN
        KTNBDATA(ipool,NSATEM,4) = KTNBDATA(ipool,NSATEM,4) + 1
      ENDIF

! - 1.8 - traitement des NPAOB
!.............................................................
    ELSEIF (iotp == NPAOB) THEN
      KTNBDATA(ipool, NPAOB,1) = KTNBDATA(ipool, NPAOB,1) + 1

! - 1.9 - traitement des NSCATT
!.............................................................
    ELSEIF (iotp == NSCATT) THEN
      KTNBDATA(ipool,NSCATT,1) = KTNBDATA(ipool,NSCATT,1) + 1

! - 1.10 - traitement des NRADAR
!.............................................................
    ELSEIF (iotp == NRADAR) THEN
      KTNBDATA(ipool,NRADAR,1) = KTNBDATA(ipool,NRADAR,1) + 1

! - 1.11 - traitement des NLIMB 
!.............................................................
    ELSEIF (iotp == NLIMB) THEN
      KTNBDATA(ipool,NLIMB,1) = KTNBDATA(ipool,NLIMB,1) + 1
!*DP*  préventif autres limb
      IF (icodmes == NGPSRO) THEN ! (gpsro)
        KTNBDATA(ipool,NLIMB,2) = KTNBDATA(ipool,NLIMB,2) + 1
      ENDIF
! - 1.12 - traitement des NLIDAR AEOLUS
!.............................................................
    ELSEIF (iotp == NLIDAR) THEN
      KTNBDATA(ipool,NLIDAR,1) = KTNBDATA(ipool,NLIDAR,1) + 1
    ELSE
      WRITE(BATOUT,*)  'Decompte : donnee inconnue obstype-codetype',iotp,icodmes

    ENDIF

  ENDDO boucle_obs_1

! - 2 - impressions                       
!-------------------------------------------------------------

! - 2.1 - impressions  categorie satem                     
!.............................................................
  IF ( SUM(KTNBDATA(:,NSATEM,2)) >= 1 ) THEN   ! affichage tovs-brut
    WRITE(BATOUT,212)
    DO jsat=1,JPXSATS
      IF (itnbsat(jsat,2) /= 0) WRITE(BATOUT,210) itnbsat(jsat,1:2)  
    ENDDO
  ENDIF
  IF (SUM(KTNBDATA(:,NSATEM,3)) >= 1) THEN   ! affichage airs
    WRITE(BATOUT,213)
    DO jsat=1,JPXSATS
      IF (itnbsat(jsat,2) /= 0) WRITE(BATOUT,210) itnbsat(jsat,1:2)  
    ENDDO
  ENDIF
  IF (SUM(KTNBDATA(:,NSATEM,4)) >= 1) THEN   ! affichage ssmi
    WRITE(BATOUT,214)
    DO jsat=1,JPXSATS
      IF (itnbsat(jsat,2) /= 0) WRITE(BATOUT,210) itnbsat(jsat,1:2)  
    ENDDO
  ENDIF

! - 2.1 - impressions  generales
!.............................................................
  DO jotp=1,JPNOTP
    DO j=1,12
      itnbtot(jotp,j) = SUM(KTNBDATA(1:INBPOOL,jotp,j))
    ENDDO
  ENDDO
  CALL bator_imprdata(itnbtot)

  IF (LHOOK) CALL DR_HOOK('BATOR_SAISIEDDR',1,ZHOOK_HANDLE)
  RETURN

! Formats
!----------------------------------------------------------
210 format(7x,I3,5x,4I10,I12)
212 format(//,'  observations TOVS-brut de la categorie NSATEM',/,1x, &
 & 70('-'),/,4x,'indicatif',4x,'nb d''observations')    
213 format(//,'  observations AIRS de la categorie NSATEM',/,1x, &
 & 70('-'),/,4x,'indicatif',4x,'nb d''observations')    
214 format(//,'  observations SSMI de la categorie NSATEM',/,1x, &
 & 70('-'),/,4x,'indicatif',4x,'nb d''observations')    


END SUBROUTINE bator_saisieddr

!=============================================================

SUBROUTINE bator_saisielndiap(kobs,kotp,kcodmes,kformat,klndiap)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000

!  arguments
!-------------------------------------------------------------
! History :
!
!   30/03/2010 F. GUILLAUME : rajout de la variable obs_ident
!                             pour optimisation.
!   18/12/2014 F. GUILLAUME : rajout de l'argument kformat
!-------------------------------------------------------------

  INTEGER(KIND=JPIM), INTENT(IN)                     :: kobs, kotp, kcodmes, kformat
  INTEGER(KIND=JPIM),DIMENSION(JPMXVNM), INTENT(OUT) :: klndiap
  INTEGER(KIND=JPIM)                                 :: icmd, jst, ival
  CHARACTER(LEN=8)                                   :: obs_ident
  REAL(KIND=JPRD)                                    :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNDIAP',0,ZHOOK_HANDLE)
  klndiap(:) = 0

! - I.2.2.1 -  cas des NSATOB
!..............................
!                            positions   identifiants   typins
!  satellites    Meteosat 7       0           054         62
!                Meteosat 5      63           052         62
!                GMS            140           152         68      
!                GOES 10       -135           254         60
!                GOES  8        -75           252         60

! - I.2.2.8 -  gestion liste noire
!.................................

  IF ( NBLNDIAP(kotp) > 0 ) THEN
    obs_ident = ADJUSTL(CLSID(kobs))
    DO jst=1,SUM(NBLNDIAP(:))
      SELECT CASE (kcodmes)
      CASE (14)
        icmd = 11    ! anciennes LN   SYNOP=11 ou 14
      CASE (24)
        icmd = 21    ! anciennes LN   SHIP =21 ou 24
      CASE DEFAULT
        icmd = kcodmes
      END SELECT
      ival = -1
      IF (LN_DIAP(jst)%code == 'PROF') ival = jst
      IF ((obs_ident == LN_DIAP(jst)%cident).AND. &
        & (kformat == LN_DIAP(jst)%ifmt_mes).AND.&
        & ((kcodmes == LN_DIAP(jst)%icodmes).OR.(icmd == LN_DIAP(jst)%icodmes))) THEN  
        klndiap( LN_DIAP(jst)%ivarno ) = ival
        IF (kotp == NSYNOP) THEN     !------- SYNOP -------------
          IF (LN_DIAP(jst)%ivarno == VARNO%T2M) THEN      ! temp 2m
            klndiap(VARNO%RH2M) = ival    ! hum 2m
            klndiap(VARNO%Q) = ival    ! hum spec.
          ELSEIF (LN_DIAP(jst)%ivarno == VARNO%RH2M) THEN  ! hum 2m
            klndiap(VARNO%Q) = ival
          ENDIF
        ELSEIF (kotp == NTEMP) THEN !------- NTEMP -------------
          IF (LN_DIAP(jst)%ivarno == VARNO%Z) THEN       ! geop.
            klndiap(VARNO%RH) = ival    ! hum
            klndiap(VARNO%T) = ival    ! temp
            klndiap(VARNO%TD) = ival    ! temp pt de rosee
            klndiap(VARNO%RHLAY) = ival    ! hum. de couche
            klndiap(VARNO%Q) = ival    ! hum spec.
          ELSEIF (LN_DIAP(jst)%ivarno == VARNO%T) THEN  ! temp
            klndiap(VARNO%RH) = ival
            klndiap(VARNO%Q) = ival
          ELSEIF (LN_DIAP(jst)%ivarno == VARNO%RH) THEN  ! hum
            klndiap(VARNO%Q) = ival
          ENDIF
        ENDIF
      ENDIF
    ENDDO
  ENDIF

  IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNDIAP',1,ZHOOK_HANDLE)

END SUBROUTINE bator_saisielndiap

!=====================================================================

SUBROUTINE bator_saisielndiapw(klndiap,kw,klndiapw)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    11/2001
!  input
!     klndiap  : numero dans LN_DIAP
!     kw : numero de wagon
!  output  
!     klndiapw : -1=noir listage    1=forcage    0=rien
!-------------------------------------------------------------

  INTEGER(KIND=JPIM), INTENT(OUT) :: klndiapw
  INTEGER(KIND=JPIM), INTENT(IN)  :: klndiap, kw
  INTEGER(KIND=JPIM)              :: j, inb
  REAL(KIND=JPRD)                 :: zval
  REAL(KIND=JPRD)                 :: ZHOOK_HANDLE

#include "openmp_obs.h"

  IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNDIAPW',0,ZHOOK_HANDLE)
  klndiapw = 0
  inb      = INT(LN_DIAP(klndiap)%vref(1))

  SELECT CASE (LN_DIAP(klndiap)%code)
  CASE ('PROF')  ! RS/pilot uniquement 
    zval = ROBODY(kw,MDBPPP)/100.
    blmoins : DO j=1,inb+1  ! nb de niveaux de pression
      IF(zval >= LN_DIAP(klndiap)%vref(j+1)) THEN
        IF (LN_DIAP(klndiap)%vref(inb+1+j) == 1) klndiapw = -1
        EXIT blmoins
      ELSE
        IF (LN_DIAP(klndiap)%vref(inb+1+j+1) == 1) klndiapw = -1
      ENDIF
    ENDDO blmoins
  END SELECT

  IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNDIAPW',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE bator_saisielndiapw

!=====================================================================

SUBROUTINE bator_saisielnloc(kaction,kotp,kcodmes,kcsid,kprod,kprod_sec,ktlnloc)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    11/2001
!    ktlnloc     0 : aucune action 
!               <1 : action au niveau de l'obs ou tout les wagons
!                      abs = numero dans LN_LOC
!               >1 : action au niveau du wagon - numero dans LN_LOC
!    ktlnloc(:) numero ligne correspondant a l'obs
!  F. Guillaume : 06/12/2010 rajout du sous-centre producteur
!-------------------------------------------------------------

  INTEGER(KIND=JPIM),DIMENSION(NBLOCMAX), INTENT(OUT) :: ktlnloc
  INTEGER(KIND=JPIM), INTENT(IN)                      :: kaction, kotp, kcodmes, kprod, kprod_sec
  CHARACTER (LEN=8), INTENT(IN)                       :: kcsid
  INTEGER(KIND=JPIM)                                  :: jst,il ,i1,i2,i3
  REAL(KIND=JPRD)                                     :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNLOC',0,ZHOOK_HANDLE)
  ktlnloc(:) = 0
  il = 1
  IF (NBLNLOC(kaction+2) > 0) THEN
    blln : DO jst=1,sum(NBLNLOC) 
      i1 = LN_LOC(jst)%iotp+LN_LOC(jst)%icodmes*100
      i2 = kotp+kcodmes*100
      i3 = kotp
      IF ((i1 == i2) .OR. (i1==i3)) THEN
        IF ((LN_LOC(jst)%cident == '').OR.(ADJUSTL(LN_LOC(jst)%cident) == ADJUSTL(kcsid))) THEN
          IF ((LN_LOC(jst)%iprod == 0).OR.(LN_LOC(jst)%iprod == kprod)) THEN
            IF ((LN_LOC(jst)%iprod_sec == 0) .OR. (LN_LOC(jst)%iprod_sec == kprod_sec)) THEN
              ktlnloc(il) = jst
              IF (LN_LOC(jst)%ivarno == -999) ktlnloc(il) = -jst ! tous les wagons
              il = il+1 ! gestion lignes multiples
            ENDIF
          ENDIF
        ENDIF
      ENDIF
    ENDDO blln
  ENDIF

  IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNLOC',1,ZHOOK_HANDLE)

END SUBROUTINE bator_saisielnloc

!=====================================================================

SUBROUTINE bator_saisielnlocw(ktlnloc,kvnm,kobs,vppp,klnlocw)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    11/2001
!  input
!     ktlnloc    0 : aucune action 
!               <1 : action au niveau de l'obs soit tous les wagons
!                      abs = numero dans LN_LOC
!     kvnm : type de variable  ou   sensor pour NSATEM
!     kobs : numero de l'obs
!     vppp : valeur ROBODY(kobs,MDBPPP)
!  output  
!     klnlocw : -1=noir listage    1=forcage    0=rien

!     klnpos
!-------------------------------------------------------------

  INTEGER(KIND=JPIM), INTENT(OUT)                    :: klnlocw
  REAL(KIND=JPRD), INTENT(IN)                        :: vppp
  INTEGER(KIND=JPIM),DIMENSION(NBLOCMAX), INTENT(IN) :: ktlnloc
  INTEGER(KIND=JPIM), INTENT(IN)                     :: kvnm, kobs
  INTEGER(KIND=JPIM)                                 :: j, iln, ilnpos, inb, jl, ilnw
  REAL(KIND=JPRD)                                    :: zlat, zlon
  LOGICAL, SAVE                                      :: print = .true.
  REAL(KIND=JPRD)                                    :: ZHOOK_HANDLE

#include "openmp_obs.h"

  IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNLOCW',0,ZHOOK_HANDLE)
  klnlocw = -999
  DO jl=1,NBLOCMAX
    IF (ktlnloc(jl) == 0) THEN
      IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNLOCW',1,ZHOOK_HANDLE)
      RETURN
    ENDIF
    ilnpos = ktlnloc(jl)
    ilnw = -999

    iln = IABS(ilnpos)

    SELECT CASE (LN_LOC(iln)%code)
    CASE ('')
      IF (ilnpos < 0) THEN  ! tous les wagons
        ilnw = LN_LOC(iln)%iaction
      ELSE
        IF (LN_LOC(iln)%ivarno == kvnm) ilnw=LN_LOC(iln)%iaction
      ENDIF
    CASE ('PPPP')
      blppp : DO j=1,20
        IF (LN_LOC(iln)%vref(j) == 0) EXIT blppp
        IF (LN_LOC(iln)%vref(j) == vppp) THEN
          ilnw = LN_LOC(iln)%iaction
          EXIT blppp
        ENDIF
      ENDDO blppp
    CASE ('ZONA')
      zlat = ZENT(kobs,NCILAT)
      zlon = ZENT(kobs,NCILON)
      IF ((zlat > LN_LOC(iln)%vref(1)).AND.(zlat < LN_LOC(iln)%vref(2)).AND. &
        & (zlon > LN_LOC(iln)%vref(3)).AND.(zlon < LN_LOC(iln)%vref(4)))  &
        & ilnw = LN_LOC(iln)%iaction
    CASE ('ZONB')
      zlat = ZENT(kobs,NCILAT)
      zlon = ZENT(kobs,NCILON)
      IF ((zlat < LN_LOC(iln)%vref(1)).OR.(zlat > LN_LOC(iln)%vref(2)).OR. &
        & (zlon < LN_LOC(iln)%vref(3)).OR.(zlon > LN_LOC(iln)%vref(4)))  &
        & ilnw = LN_LOC(iln)%iaction  
    CASE ('ZONC')
      zlat = ZENT(kobs,NCILAT)
      zlon = ZENT(kobs,NCILON)
      IF ((zlat < LN_LOC(iln)%vref(1)).OR.(zlat > LN_LOC(iln)%vref(2)).OR. &
        & ((zlon > LN_LOC(iln)%vref(3)).AND.(zlon < LN_LOC(iln)%vref(4))))  &
        & ilnw = LN_LOC(iln)%iaction  
    CASE ('TOVS')
      IF (LN_LOC(iln)%ivarno == kvnm) THEN
        bltovs : DO j=1,20
          IF (LN_LOC(iln)%vref(j) == 0) EXIT bltovs
          IF (LN_LOC(iln)%vref(j) == vppp) THEN
            ilnw = LN_LOC(iln)%iaction
            EXIT bltovs 
          ENDIF
        ENDDO bltovs
      ENDIF
    CASE ('PROF')
      inb = INT(LN_LOC(iln)%vref(1))
      IF (LN_LOC(iln)%vref(2) > LN_LOC(iln)%vref(3)) THEN  ! RS/pilot
        blmoins : DO j=1,inb  ! nb de niveaux de pression
          ilnw = -999
          IF (vppp >= LN_LOC(iln)%vref(j+1)) THEN
            IF (LN_LOC(iln)%vref(inb+1+j) == 1) ilnw = LN_LOC(iln)%iaction
            EXIT blmoins
          ELSE
            IF (LN_LOC(iln)%vref(inb+1+j+1) == 1) ilnw = LN_LOC(iln)%iaction
          ENDIF
        ENDDO blmoins
      ELSE
        blplus : DO j=1,inb  ! nb de niveaux de pression
          ilnw = -999
          IF (vppp <= LN_LOC(iln)%vref(j+1)) THEN
            IF (LN_LOC(iln)%vref(inb+1+j) == 1) ilnw = LN_LOC(iln)%iaction
            EXIT blplus
          ELSE 
            IF (LN_LOC(iln)%vref(inb+1+j+1) == 1) ilnw = LN_LOC(iln)%iaction
          ENDIF
        ENDDO blplus
      ENDIF
    END SELECT

    IF (ilnw /= -999) THEN     ! gestion des actions 
      IF (klnlocw == -999) THEN
        klnlocw = ilnw
      ELSE
        IF (klnlocw /= ilnw) THEN   ! 2 actions differentes 
          klnlocw = MIN(klnlocw,ilnw)

        !  si forcage  write(BATOUT,802) iln
          IF (print) WRITE(BATOUT,801) kvnm,ABS(ilnpos)+5
          print = .false.
        ENDIF
      ENDIF
    ENDIF

  ENDDO

  IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNLOCW',1,ZHOOK_HANDLE)
  RETURN

801  format(/,' Warning : double action sur LISTE_LOC : varno ',i3,' ligne ',i3,/)
802  format(/,' Warning : Incoherence sur LISTE_LOC : ',i3,/)

#include "openmp_obs_undef.h"

END SUBROUTINE bator_saisielnlocw

!===============================================================================

SUBROUTINE bator_saisieradsta

!--------------------------------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    11/2004
!           16/06/2010 F. Guillaume       : call to ABOR1() instead using STOP
!--------------------------------------------------------------------------------------

  INTEGER(KIND=JPIM) :: ival, j, jj, ind, ios
  REAL(KIND=JPRD)    :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_SAISIERADSTA',0,ZHOOK_HANDLE)

  OPEN (NULOBI,FILE='radar_station',FORM='FORMATTED',STATUS='OLD',IOSTAT=ios)
  IF (ios == 0) THEN
    READ (NULOBI,*,ERR=902) ival,ival
    JPXRADS = JPXRADS+1

  100 continue
    READ (NULOBI,*,ERR=902,END=200)                          &
       &  TREF_RADAR(JPXRADS)%ident,TREF_RADAR(JPXRADS)%type,    &
       &  TREF_RADAR(JPXRADS)%lat,TREF_RADAR(JPXRADS)%lon,       &
       &  TREF_RADAR(JPXRADS)%stalt,TREF_RADAR(JPXRADS)%antenht, &
       &  TREF_RADAR(JPXRADS)%beamwidth, TREF_RADAR(JPXRADS)%frequency
    JPXRADS = JPXRADS+1
    GO TO 100
  200 continue
    CLOSE(NULOBI)
    JPXRADS = JPXRADS-1
  ELSE
    WRITE(BATOUT,'(''bator_saisieradsta : pas de fichier radar_station '')')
  ENDIF

! gestion de l'unicit 
  ind = 1 
  DO j=2,JPXRADS
    DO jj=1,ind
      IF (INT(TREF_RADAR(jj)%ident) == nabso .and. TREF_RADAR(jj)%type == TREF_RADAR(j)%type) THEN
        CYCLE
      ELSE
        IF (INT(TREF_RADAR(j)%ident) == INT(TREF_RADAR(jj)%ident)) CYCLE
      ENDIF
    ENDDO    
    ind = ind+1
    TREF_RADAR(ind) = TREF_RADAR(jj)
  ENDDO

  IF (LHOOK) CALL DR_HOOK('BATOR_SAISIERADSTA',1,ZHOOK_HANDLE)
  RETURN

902  continue
  CALL Abor1('bator_saisieradsta : erreur lecture radar_station')

END SUBROUTINE bator_saisieradsta

!===============================================================================

END MODULE BATOR_SAISIES_MOD
!===============================================================================
