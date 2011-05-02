!     ######spl
      SUBROUTINE AROINI_SURF(KULOUT,KDIM,KGPTOT_CAP,KPROMA,KSV,KSWB,&
                          KYEAR, KMONTH, KDAY, KSSSSS, KEXTI,KEXTJ,PCO2,&
                          PGEMU, PGELAM, PSOVR, PSINDEL, PCOSDEL,         &
                          PDIR_ALB,PSCA_ALB,PEMIS,PTSRAD,PSW_BANDS,KGPGLO,&
                          PLOCEN,PSTRET )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *INI_SURF* - routine to initialize externalised surface things for AROME
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	S.Malardel   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    02/2004
!!      A.Alias     06/2007 - setup for ARPEGE (Gaussian Grid)
!!      A.Alias     09/2007 - arguments added to AROINI_SURF (KULOUT/PLOCEN/PSTRET)
!!      Y.Seity     01/2008 - add consistency checks for date
!!      Y.Seity     09/2008 - modifications for DUSTS
!!      A.Alias     04/2008 - init surface file is from now in FA format for a ARPEGE run
!!      Y.Seity     10/2009 - Add missed deallocations
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
!
!
USE MODD_SURF_PAR,   ONLY   : XUNDEF
!
USE MODD_IO_SURF_ARO, ONLY :  COUT, NLUOUT, &
                              CFILE, CFILETYPE, COUTFILE, &
                              CMODE,                &
                              LGAUSS, NGPTOTG,      &
                              NIU, NJU, NIB, NJB, NIE, NJE, NI, NJ,&
                              NEXTI, NEXTJ, NGPTOT, NPROMA, NBLOCK,&
                              NBLOCKTOT, NINDX1, NINDX2, NKPROMA,  &
                              NMASDEV, NCOUNTR_TOT, LREAD, LCOUNTR,&
                              NCOUNTR, XGPGR,                      &
                              NDESINFM,NDESOUTFM,XLON0,XRPK,XBETA, &
                              NGPTOT_CAP
USE MODD_IO_SURF_FA, ONLY : NUNIT_FA, IVERBFA, CDNOMC, CFILEIN_FA
USE MODD_NSV,      ONLY   : CSV, NSV_CHEMBEG, NSV_CHEMEND, &
                            NSV_AERBEG, NSV_AEREND,        &
                            NSV_SLTBEG, NSV_SLTEND,        &
                            NSV_DSTBEG, NSV_DSTEND,        &
                            NSV_DSTDEPBEG, NSV_DSTDEPEND,  &
                            NSV_CO2

!
USE MODI_FMREAD
USE MODI_FMWRIT
!
USE MODI_INI_SUN
USE MODI_INI_SW_SETUP
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER,  INTENT(IN)    :: KULOUT     ! Logical unit for the output
INTEGER,  INTENT(IN)    :: KDIM       ! DIM of array
INTEGER,  INTENT(IN)    :: KGPTOT_CAP ! DIM of array excepted upper E aladin zone
INTEGER,  INTENT(IN)    :: KPROMA     ! NPROMA
INTEGER,  INTENT(IN)    :: KSWB       ! number of SW bands
INTEGER,  INTENT(IN)    :: KSV        ! number of passiv scalars 
                                      !for chemical scheme
INTEGER,  INTENT(IN)    :: KDAY       ! Current Day 
INTEGER,  INTENT(IN)    :: KMONTH     ! Current Month
INTEGER,  INTENT(IN)    :: KYEAR      ! Current Year
INTEGER,  INTENT(IN)    :: KSSSSS     ! Number of seconds since 0 TU
INTEGER,  INTENT(IN)    :: KEXTI      ! DIM of E zone along LONG axis
INTEGER,  INTENT(IN)    :: KEXTJ      ! DIM of E zone along LAT  axis
REAL,       INTENT(IN)  :: PCO2       ! CO2 concentration (kg/kg)
!
REAL, DIMENSION(KDIM),           INTENT(IN)   :: PGEMU      ! sin of latitude
REAL, DIMENSION(KDIM),           INTENT(IN)   :: PGELAM     ! longitude (radians)
!
REAL,                           INTENT(IN)   :: PSOVR      ! true solar time
REAL,                           INTENT(IN)   :: PSINDEL    ! sine of the solar declination angle
REAL,                           INTENT(IN)   :: PCOSDEL    ! cosine of the solar declination angle
REAL,             DIMENSION(KDIM,KSWB),INTENT(OUT) :: PDIR_ALB  ! direct albedo for each band
REAL,             DIMENSION(KDIM,KSWB),INTENT(OUT) :: PSCA_ALB  ! diffuse albedo for each band
REAL,             DIMENSION(KDIM),  INTENT(OUT) :: PEMIS     ! emissivity
REAL,             DIMENSION(KDIM),  INTENT(OUT) :: PTSRAD    ! radiative temperature
REAL,             DIMENSION(KSWB),  INTENT(IN)  :: PSW_BANDS ! centers of spectral bands
INTEGER,  OPTIONAL, INTENT(IN)                  :: KGPGLO    ! DIM of array excepted for Gaussian grid
REAL,     OPTIONAL, INTENT(IN)                  :: PLOCEN    ! Longitude of the pole of stretching
REAL,     OPTIONAL, INTENT(IN)                  :: PSTRET    ! Stretching factor
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER            :: IRESP          ! IRESP  : return-code if a problem appears
CHARACTER(LEN=32)  :: YDESFM         ! .des file name
INTEGER            :: ININAR         ! File management variables
INTEGER            :: IGPCOMP        ! DIM of array excepted upper E aladin zone
INTEGER            :: IGRID,ILENCH,ILEN                !             "
CHARACTER(LEN=100) :: YCOMMENT                    !             "
CHARACTER (LEN=16) :: YRECFM         ! Name of the desired field in LFIFM file

INTEGER            :: NIMAX_ll,NJMAX_ll


INTEGER, DIMENSION(3)  :: IDATE
REAL                   :: ZTIME
REAL, DIMENSION(:), ALLOCATABLE  :: ZCO2
REAL, DIMENSION(:), ALLOCATABLE  :: ZRHODREF
REAL, DIMENSION(:), ALLOCATABLE  :: ZZENITH
REAL, DIMENSION(:), ALLOCATABLE  :: ZAZIM
CHARACTER(LEN=6), DIMENSION(:) , ALLOCATABLE  :: YSV
INTEGER :: JLAT,JLAYER,IYPROC
INTEGER :: IGPTOTG,INB,ITYPTR,ITRONC,KNLATI,KNXLON,INIVER
INTEGER, DIMENSION(362)  :: INIP,INOZPA ! Revoir la dimension
INTEGER, DIMENSION(11)    :: KDATEF
REAL    :: ZSLAPO,ZCLOPO,ZSLOPO,ZFACDI,ZPREFR
REAL, DIMENSION(362)     :: ZSINLA ! Revoir la dimension
REAL, DIMENSION(1000)    :: ZAHYBR,ZBHYBR ! Revoir la dimension
LOGICAL :: LLGARD
!
REAL, DIMENSION(:,:), ALLOCATABLE :: ZW1, ZW2
REAL, DIMENSION(:),   ALLOCATABLE :: ZW3, ZW4
!
!-------------------------------------------------------------------------------

!
! ** IO initialisation
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AROINI_SURF',0,ZHOOK_HANDLE)
CMODE='RUN   '
!
IF( PRESENT(KGPGLO) ) THEN
  LGAUSS=.TRUE.
  NGPTOTG=KGPGLO
ENDIF
!
!    Ouverture fichier listing
!
COUT='OUTPUT_LISTING'
CALL FMATTR(COUT,COUT,NLUOUT,IRESP)
OPEN(UNIT=NLUOUT,FILE=COUT,FORM='FORMATTED')
!
!    Ouverture fichier FM-initial
!
IF(.NOT.LGAUSS) THEN
  CFILE='TEST'
  CALL FMOPEN('TEST','OLD',COUT,0,2,1,ININAR,IRESP)
  CFILETYPE='LFI'
ELSE
  CFILETYPE='FA'
  CDNOMC='INITSURF'
  CALL FAITOU(IRESP,NUNIT_FA,.TRUE.,CFILEIN_FA,'OLD',.TRUE.,.FALSE., &
     &       1,200,INB,CDNOMC)
ENDIF

!
!    Lecture dimensions dans fichier FM-initial
!
IF(.NOT.LGAUSS) THEN
  YRECFM='IMAX'
  CALL FMREAD(CFILE,YRECFM,COUT,ILEN,NIMAX_ll,IGRID,ILENCH,YCOMMENT,IRESP)
  YRECFM='JMAX'
  CALL FMREAD(CFILE,YRECFM,COUT,ILEN,NJMAX_ll,IGRID,ILENCH,YCOMMENT,IRESP)
!
  NI=NIMAX_ll
  NJ=NJMAX_ll
  NIU=NIMAX_ll+2
  NJU=NJMAX_ll+2
  NIB=2
  NJB=2
  NIE=NIMAX_ll+1
  NJE=NJMAX_ll+1
  NEXTI=KEXTI
  NEXTJ=KEXTJ
!
!    Lecture de parametres de projection
  CALL FMREAD(CFILE,'LON0',COUT,ILEN,XLON0,IGRID,ILENCH,YCOMMENT,IRESP)
  CALL FMREAD(CFILE,'RPK',COUT,ILEN,XRPK,IGRID,ILENCH,YCOMMENT,IRESP)
  CALL FMREAD(CFILE,'BETA',COUT,ILEN,XBETA,IGRID,ILENCH,YCOMMENT,IRESP)
!
!    Lecture de la date and consistency checks
  YRECFM='DTCUR%TDATE'
  CALL FMREAD(CFILE,YRECFM,COUT,ILEN,IDATE,IGRID,ILENCH,YCOMMENT,IRESP)
  YRECFM='DTCUR%TIME'
  CALL FMREAD(CFILE,YRECFM,COUT,ILEN,ZTIME,IGRID,ILENCH,YCOMMENT,IRESP)
  IF(KYEAR/=IDATE(1)) THEN
    WRITE(KULOUT,*) ' YEAR(surfex) =',IDATE(1),' MONTH(atm)=',KYEAR
    WRITE(KULOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Year different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Year different !!')
  ENDIF
  IF(KMONTH/=IDATE(2)) THEN
    WRITE(KULOUT,*) ' MONTH(surfex) =',IDATE(2),' MONTH(atm)=',KMONTH
    WRITE(KULOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Month different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Month different !!')
  ENDIF
  IF(KDAY/=IDATE(3)) THEN
    WRITE(KULOUT,*) ' DAY(surfex) =',IDATE(3),' DAY(atm)=',KDAY
    WRITE(KULOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Day different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Day different !!')
  ENDIF
  !add +- 60 because of CFU activation => surfex time increment at STEP 0 !
  IF(KSSSSS>INT(ZTIME).OR.KSSSSS<(INT(ZTIME)-60)) THEN
    WRITE(KULOUT,*) ' TIME(surfex) =',INT(ZTIME),' TIME(atm)=',KSSSSS
    WRITE(KULOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Time different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Time different !!')
  ENDIF
ELSE
!
!
  LLGARD=.TRUE.
  CALL FACIES(CDNOMC,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZFACDI, &
     &        ITRONC,KNLATI,KNXLON,INIP(1),INOZPA(1),ZSINLA(1), &
     &        INIVER,ZPREFR,ZAHYBR,ZBHYBR,LLGARD)
  IF( PRESENT(KGPGLO) ) THEN
    IGPTOTG=0
    DO JLAT=1,KNLATI/2
      IGPTOTG=INIP(JLAT)+IGPTOTG
    ENDDO
    IGPTOTG=2*IGPTOTG
    IF(IGPTOTG/=NGPTOTG) THEN
      WRITE(KULOUT,*) '     ---- NGPTOTG(surfex)=',IGPTOTG,' NGPTOTG(atm)=',NGPTOTG
      WRITE(KULOUT,*) 'AROINI_SURF : SURFEX grid and ATMOspheric grid different'
      CALL ABOR1_SFX('AROINI_SURF : SURFEX grid and ATMOspheric grid different')
    ENDIF
  ELSE
    WRITE(KULOUT,*) 'AROINI_SURF : Missing NGPTOTG in call to AROINI_SURF'
    CALL ABOR1_SFX('AROINI_SURF : Missing NGPTOTG in call to AROINI_SURF')
  ENDIF
  IF( PRESENT(PLOCEN) ) THEN
    IF(ZSLOPO/=PLOCEN) THEN
      WRITE(KULOUT,*) '     ---- LOPO(surfex)=',ZSLOPO,' RLOCEN(atm)=',PLOCEN
      WRITE(KULOUT,*) 'AROINI_SURF : SURFEX grid and ATMOspheric grid different - Long. Pole'
      CALL ABOR1_SFX('AROINI_SURF : SURFEX grid and ATMOspheric grid different - Long. Pole')
    ENDIF
  ELSE
   WRITE(KULOUT,*) 'AROINI_SURF : Missing RLOCEN in call to AROINI_SURF'
   CALL  ABOR1_SFX('AROINI_SURF : Missing RLOCEN in call to AROINI_SURF') 
  ENDIF
  IF( PRESENT(PSTRET) ) THEN
    IF(ZFACDI/=PSTRET) THEN
      WRITE(KULOUT,*) '     ---- CODIL(surfex)=',ZFACDI,' RSTRET(atm)=',PSTRET
      WRITE(KULOUT,*) 'AROINI_SURF : SURFEX grid and ATMOspheric grid different -stretching'
      CALL ABOR1_SFX('AROINI_SURF : SURFEX grid and ATMOspheric grid different -stretching')
   ENDIF
  ELSE
    WRITE(KULOUT,*) 'AROINI_SURF : Missing RSTRET in call to AROINI_SURF'
    CALL  ABOR1_SFX('AROINI_SURF : Missing RSTRET in call to AROINI_SURF')
  ENDIF
!
!    Lecture de la date and consistency checks
  CALL FADIES(IRESP,NUNIT_FA,KDATEF)
  CALL FAIRME(IRESP,NUNIT_FA,'OLD')
  IF(KYEAR/=KDATEF(1)) THEN
    WRITE(KULOUT,*) ' YEAR(surfex) =',KDATEF(1),' MONTH(atm)=',KYEAR
    WRITE(KULOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Year different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Year different !!')
  ENDIF
  IF(KMONTH/=KDATEF(2)) THEN
    WRITE(KULOUT,*) ' MONTH(surfex) =',KDATEF(2),' MONTH(atm)=',KMONTH
    WRITE(KULOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Month different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Month different !!')
  ENDIF
  IF(KDAY/=KDATEF(3)) THEN
    WRITE(KULOUT,*) ' DAY(surfex) =',KDATEF(3),' DAY(atm)=',KDAY
    WRITE(KULOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Day different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Day different !!')
  ENDIF
  !add +- 60 because of CFU activation => surfex time increment at STEP 0 !
  ZTIME=KDATEF(7)*3600+KDATEF(4)*3600+KDATEF(5)*60
  IF(KSSSSS>INT(ZTIME).OR.KSSSSS<(INT(ZTIME)-60)) THEN
    WRITE(KULOUT,*) ' TIME(surfex) =',INT(ZTIME),' TIME(atm)=',KSSSSS
    WRITE(KULOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Time different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Time different !!')
  ENDIF
  IDATE(1)=KDATEF(1)
  IDATE(2)=KDATEF(2)
  IDATE(3)=KDATEF(3)
ENDIF
NGPTOT=KDIM
NGPTOT_CAP=KGPTOT_CAP
NPROMA=KPROMA
!
IF(.NOT.LGAUSS) THEN
!
!    Lecture version Meso-NH origine fichier FM-initial
  CALL FMREAD(CFILE,'MASDEV',COUT,ILEN,NMASDEV,IGRID,ILENCH,YCOMMENT,IRESP)
ENDIF
!
!    Ouverture fichiers FM-sortie
! ATTENTION IL FAUT UN FICHIER PAR PAS DE SORTIE....
! IL FAUT AUSSI REMPLIR CERTAINS ArTICLES DANS LE FICHIER DE SORTIE
!
COUTFILE='SORTIE'
!
!    Unité logique fichier .des entree
!
IF(.NOT.LGAUSS) THEN
  YDESFM=ADJUSTL(ADJUSTR(CFILE)//'.des')
  CALL FMLOOK(YDESFM, COUT,NDESINFM, IRESP)
ENDIF
!
!
!    Unité logique fichier .des sortie
!
!YDESFM=ADJUSTL(ADJUSTR(COUTFILE)//'.des')
!CALL FMLOOK(YDESFM, COUT,NDESOUTFM, IRESP)
!
!
ALLOCATE(YSV(KSV))

ALLOCATE(ZCO2(KDIM))
ALLOCATE(ZRHODREF(KDIM))
ALLOCATE(ZZENITH (KDIM))
ALLOCATE(ZAZIM   (KDIM))
!
! ZRHODREF used only for chemistry, not used in AROME prototype
ZRHODREF(:)=1.16
!
ZCO2(:)=PCO2
!
!
! Astronomic parameter initialisation
!
CALL INI_SUN(PGEMU, PGELAM,IDATE(1),IDATE(2),IDATE(3), ZTIME, &
              PSOVR, PSINDEL, PCOSDEL,     &
             ZZENITH, PAZIMSOL=ZAZIM)


!
! Externalised Surface Initialisation
!
! fixed options : SIZE(CSV,1) passive scalar
!                 6 short-wave spectral bands
!
IF (KSV > 0) THEN
  YSV(:) = "     "
  DO JLAYER=1,SIZE(CSV,1)
    YSV(JLAYER)(1:6) = CSV(JLAYER)(1:6)
  END DO
  DO JLAYER=NSV_DSTBEG,NSV_DSTEND
    YSV(JLAYER) = TRIM(CSV(JLAYER))
  END DO
  DO JLAYER=NSV_DSTDEPBEG,NSV_DSTDEPEND
    YSV(JLAYER) = TRIM(CSV(JLAYER))
  END DO
  DO JLAYER=NSV_CHEMBEG,NSV_CHEMEND
    YSV(JLAYER) = '#'//TRIM(CSV(JLAYER))
  END DO
  DO JLAYER=NSV_AERBEG,NSV_AEREND
    YSV(JLAYER) = '@'//TRIM(CSV(JLAYER))
  END DO
  IF (NSV_CO2 > 0) YSV(NSV_CO2) = TRIM(CSV(NSV_CO2))
ENDIF

!
! Model number initialisation (or later NPROMA bloc number)
CALL WHICHPROC(IYPROC)
!
PDIR_ALB= XUNDEF
PSCA_ALB= XUNDEF
PEMIS= XUNDEF
PTSRAD= XUNDEF

!
IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
!
NBLOCKTOT = (IGPCOMP-1)/NPROMA + 1
!
!
NCOUNTR_TOT = 0 ! number of 2D fields to read
!
DO NBLOCK = 1, NBLOCKTOT
  NCOUNTR     = 0
  NINDX1=1+(NBLOCK-1)*NPROMA
  NINDX2=MIN(NBLOCK*NPROMA,IGPCOMP)
  NKPROMA=NINDX2-NINDX1+1
  LCOUNTR=(NBLOCK==1)
  LREAD  =(NBLOCK<=2)

  IF (NBLOCK==2) THEN
    ALLOCATE(XGPGR(IGPCOMP,NCOUNTR_TOT))
    XGPGR = XUNDEF
  END IF

  CALL GOTO_SURFEX(NBLOCK)

  ALLOCATE(ZW1(NKPROMA,KSWB))
  ALLOCATE(ZW2(NKPROMA,KSWB))
  ALLOCATE(ZW3(NKPROMA))
  ALLOCATE(ZW4(NKPROMA))

  CALL INIT_SURF_ATM_n('AROME ','ALL',                                        &
                       NKPROMA,                                               &
                       KSV, KSWB,                                             &
                       YSV,ZCO2(NINDX1:NINDX2),ZRHODREF(NINDX1:NINDX2),       &
                       ZZENITH(NINDX1:NINDX2),ZAZIM(NINDX1:NINDX2),PSW_BANDS, &
                       ZW1, ZW2, ZW3, ZW4,                                    &
                       IDATE(1), IDATE(2), IDATE(3), ZTIME,                   &
                       '                            ','      ',               &
                       'OK'                                                   )

  DO JLAYER=1,KSWB
    PDIR_ALB(NINDX1:NINDX2,JLAYER) = ZW1(:,JLAYER)
    PSCA_ALB(NINDX1:NINDX2,JLAYER) = ZW2(:,JLAYER)
  END DO
  PEMIS (NINDX1:NINDX2) = ZW3(:)
  PTSRAD(NINDX1:NINDX2) = ZW4(:)

  DEALLOCATE(ZW1)
  DEALLOCATE(ZW2)
  DEALLOCATE(ZW3)
  DEALLOCATE(ZW4)
END DO
!
IF (NBLOCKTOT > 1) DEALLOCATE(XGPGR)

DEALLOCATE(YSV)

DEALLOCATE(ZCO2)
DEALLOCATE(ZRHODREF)
DEALLOCATE(ZZENITH)
DEALLOCATE(ZAZIM)
!
!
!-------------------------------------------------------------------------------
!ALLOCATE(ZW3(NGPTOT))
!ZW3 = 0.
!CALL WHICHPROC(IYPROC)
!CALL ARO_SURF_DIAG( 0, 1, IYPROC, NGPTOT,      &
!                   ZW3, ZW3, ZW3, ZW3, ZW3, ZW3) 
!DEALLOCATE(ZW3)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('AROINI_SURF',1,ZHOOK_HANDLE)
END SUBROUTINE AROINI_SURF
