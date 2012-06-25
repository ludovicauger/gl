!     ######spl
      SUBROUTINE ARO_SURF_DIAG( KGPCOMP, KFREQFS, &
           KYPROC, KLON, PINPRR, PACPRR, PINPRS, PACPRS, PINPRG, PACPRG ) 
!     ###################################
!
!!****  *ARO_SURF_DIAG* - Interface pour preparer l'appel des output de la surface externalisee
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
!!
!!    MODIFICATIONS
!!    -------------
!!      July 2007 : A.Alias ajout du traitement de la grille de GAUSS
!!      June 2008 : Y.Seity codage sur 4 chiffres de l'echeance du AROMOUT
!!      Dec  2008 : A.Alias modifications to write surface files in FA format
!!      Juin 2009 : B. Decharme Bug calcul NKPROMA at NBLOCK=0
!-------------------------------------------------------------------------------

USE MODD_SURF_PAR, ONLY : XUNDEF
USE MODD_IO_SURF_ARO, ONLY : NCOUNT_TAG, COUT, COUTFILE, NMASDEV,    &
     LGAUSS, NGPTOTG, &
     NIU, NJU, NIB, NJB, NIE, NJE, NI, NJ,                            &
     NEXTI, NEXTJ, NGPTOTMX, NPROMA, NBLOCK, LWRITE, NGPTOT, &
     NINDX1, NINDX2, NKPROMA, NBLOCKTOT, XGPGW, NCOUNTW, LWRITE, &
     LCOUNTW, NCOUNTW_TOT, CFILETYPE, NGPTOT_CAP,XGPGR, &
     LREAD, LCOUNTR, NCOUNTR, NCOUNTR_TOT, LEXIT_READ

USE MODI_FMWRIT
USE MODD_DIAG_ISBA_n, ONLY : LPGD_FIX
USE MODD_IO_SURF_FA, ONLY : CFILEOUT_FA,CFILEOUT_TXT,NUNIT_FA,NUNIT_TXT, &
     CDNOMC, IVERBFA, CFILEIN_FA, LNOCOMPRESS
USE YOMARPHY, ONLY : LMPA
USE YOMCT0,   ONLY : NSTOP
USE YOMCT3,   ONLY : NSTEP
!
IMPLICIT NONE
!
INTEGER, INTENT(IN)                :: KGPCOMP,KFREQFS,KYPROC,KLON
REAL, DIMENSION(KLON), INTENT(IN)  :: PINPRR
REAL, DIMENSION(KLON), INTENT(IN)  :: PACPRR
REAL, DIMENSION(KLON), INTENT(IN)  :: PINPRS
REAL, DIMENSION(KLON), INTENT(IN)  :: PACPRS
REAL, DIMENSION(KLON), INTENT(IN)  :: PINPRG
REAL, DIMENSION(KLON), INTENT(IN)  :: PACPRG
!
!
CHARACTER (LEN=28) :: YFMFILE   ! name of the OUTPUT FM-file
CHARACTER (LEN=5)  :: YNUMBER   ! character string for the OUTPUT FM-file number
INTEGER            :: ILEN, JI, JJ, IGPTOT, IYPROC
INTEGER            :: IGRID          ! IGRID : grid indicator
INTEGER            :: ILENCH         ! ILENCH : length of comment string 
INTEGER            :: IGPCOMP
!
CHARACTER(LEN=16)  :: YRECFM         ! Name of the article to be written
CHARACTER(LEN=100) :: YCOMMENT       ! Comment string
CHARACTER(LEN=10)  :: YBIBUSER       ! user library
CHARACTER(LEN=28)  :: YDADNAME       ! dad name
CHARACTER (LEN=2)  :: YDIR           ! Type of the data field
INTEGER            :: IRESP, ININAR, IOUT, INB
LOGICAL            :: LLPGD_FIX
REAL, DIMENSION(:,:), ALLOCATABLE :: ZWORK  ! work array read in the file
REAL, DIMENSION(:),   ALLOCATABLE :: ZGPG! work array read in the file
INTEGER            :: IWORK
! Variables for FA files
INTEGER            :: ITYPTR, ITRONC, INLATI, INXLON
INTEGER, DIMENSION(:), ALLOCATABLE   :: INLOPA, INOZPA
REAL               :: ZSLAPO, ZCLOPO, ZSLOPO, ZCODIL, ZREFER
REAL   , DIMENSION(:), ALLOCATABLE :: ZSINLA, ZAHYBR, ZBHYBR
!
!-------------------------------------------------------------------------------

! Initialisation of writting counter
!
NCOUNT_TAG=0
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! IF KYPROC is the writting PROC (KYPROC=1), then
! open the MNH file
! write some basic REC
! close the MNH file
!
IF (KYPROC == 1) THEN
!
  IF (CFILETYPE=='LFI') THEN
    IOUT=KFREQFS
    WRITE (YNUMBER,FMT="('.',I4.4)") IOUT
    YFMFILE=ADJUSTL('AROMOUT_'//YNUMBER)

    CALL FMOPEN(YFMFILE,'NEW',COUT,0,1,5,ININAR,IRESP)

    YRECFM='STORAGE_TYPE'
    YCOMMENT=' '
    IGRID=0
    ILENCH=LEN(YCOMMENT)
    CALL FMWRIT(YFMFILE,YRECFM,COUT,ILEN,'SU',IGRID,ILENCH,YCOMMENT,IRESP)

    YRECFM='MASDEV'
    YCOMMENT=' '
    IGRID=0
    ILENCH=LEN(YCOMMENT)
    CALL FMWRIT(YFMFILE,YRECFM,COUT,ILEN,47,IGRID,ILENCH,YCOMMENT,IRESP)
!
    YRECFM='BUGFIX'
    YCOMMENT=' '
    IGRID=0
    ILENCH=LEN(YCOMMENT)
    CALL FMWRIT(YFMFILE,YRECFM,COUT,ILEN,0,IGRID,ILENCH,YCOMMENT,IRESP)
!
    YRECFM='BIBUSER'
    YCOMMENT=' '
    IGRID=0
    ILENCH=LEN(YCOMMENT)
    YBIBUSER = ' '
    CALL FMWRIT(YFMFILE,YRECFM,COUT,ILEN,YBIBUSER,IGRID,ILENCH,YCOMMENT,IRESP)
!
    YRECFM='PROGRAM'
    YCOMMENT=' '
    IGRID=0
    ILENCH=LEN(YCOMMENT)
    YBIBUSER = ' '
    CALL FMWRIT(YFMFILE,YRECFM,COUT,ILEN,'AROME ',IGRID,ILENCH,YCOMMENT,IRESP)
!
    YRECFM='SURF'
    YCOMMENT=' '
    IGRID=0
    ILENCH=LEN(YCOMMENT)
    CALL FMWRIT(YFMFILE,YRECFM,COUT,ILEN,'EXTE',IGRID,ILENCH,YCOMMENT,IRESP)
!
    YRECFM='MY_NAME'
    YCOMMENT=' '
    IGRID=0
    ILENCH=LEN(YCOMMENT)
    CALL FMWRIT(YFMFILE,YRECFM,COUT,ILEN,YFMFILE,IGRID,ILENCH,YCOMMENT,IRESP)
!
    YRECFM='DAD_NAME'
    YCOMMENT=' '
    IGRID=0
    ILENCH=LEN(YCOMMENT)
    YDADNAME = ' '
    CALL FMWRIT(YFMFILE,YRECFM,COUT,ILEN,YDADNAME,IGRID,ILENCH,YCOMMENT,IRESP)
!
    YRECFM='L1D'
    YCOMMENT=' '
    IGRID=0
    ILENCH=LEN(YCOMMENT)
    YDADNAME = ' '
    CALL FMWRIT(YFMFILE,YRECFM,COUT,ILEN,.FALSE.,IGRID,ILENCH,YCOMMENT,IRESP)
!
    YRECFM='L2D'
    YCOMMENT=' '
    IGRID=0
    ILENCH=LEN(YCOMMENT)
    YDADNAME = ' '
    CALL FMWRIT(YFMFILE,YRECFM,COUT,ILEN,.FALSE.,IGRID,ILENCH,YCOMMENT,IRESP)
!
    YRECFM='PACK'
    YCOMMENT=' '
    IGRID=0
    ILENCH=LEN(YCOMMENT)
    YDADNAME = ' '
    CALL FMWRIT(YFMFILE,YRECFM,COUT,ILEN,.FALSE.,IGRID,ILENCH,YCOMMENT,IRESP)
!
  ELSE IF (CFILETYPE=='FA') THEN
!   Get the CADRE of the init SURFEX file
    ALLOCATE(INLOPA(360+2))
    ALLOCATE(INOZPA(360+2))
    ALLOCATE(ZSINLA(360+2))
    ALLOCATE(ZAHYBR(1000))
    ALLOCATE(ZBHYBR(1000))
    CALL FAITOU(IRESP,NUNIT_FA,.TRUE.,CFILEIN_FA,'OLD',.TRUE.,.FALSE.,IVERBFA,0,INB,CDNOMC)
    CALL FACIES(CDNOMC,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,INLATI,INXLON, &
            INLOPA,INOZPA,ZSINLA,1,ZREFER,ZAHYBR,ZBHYBR,.TRUE.)
    CALL FAIRME(IRESP,NUNIT_FA,'CLOSE')
    WRITE(YNUMBER,FMT='(A1,I4.4)') '+',NSTEP
    CFILEOUT_FA=ADJUSTL('SFX'//YNUMBER//'.fa')
!   Surfex files have the same CADRE
    CALL FACADE(CDNOMC,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,INLATI,INXLON, &
            INLOPA,INOZPA,ZSINLA,1,ZREFER,ZAHYBR,ZBHYBR,.TRUE.)
    CALL FAITOU(IRESP,NUNIT_FA,.TRUE.,CFILEOUT_FA,'UNKNOWN',.TRUE.,.FALSE.,IVERBFA,0,INB,CDNOMC)
    DEALLOCATE(INLOPA)
    DEALLOCATE(INOZPA)
    DEALLOCATE(ZSINLA)
    DEALLOCATE(ZAHYBR)
    DEALLOCATE(ZBHYBR)
    CALL IO_BUFF_CLEAN_n
    CFILEOUT_TXT=ADJUSTL('SFX'//YNUMBER//'.txt')
    OPEN(UNIT=NUNIT_TXT,FILE=CFILEOUT_TXT,FORM='FORMATTED')
  ENDIF
!
  COUTFILE = YFMFILE
!
END IF
!
!!!!!    PROVISOIRE : ecriture des precipitations dans fichiers MNH
!
IF (LGAUSS) THEN
    IGPTOT=NGPTOTG
ELSE
!dimension du tableau 1D Aladin total (C+I+E)
    IGPTOT=(NIE-NIB+1+NEXTI)*(NJE-NJB+1+NEXTJ)
ENDIF

IF (.NOT.LGAUSS) THEN
!
! tableau contenant tout le domaine Aladin
  ALLOCATE(ZGPG(IGPTOT))
! tableau taille des champs ecrit dans fichier meso-NH
  ALLOCATE(ZWORK(NIU,NJU))
!
!!!      precip pluies instantanees
!
  ZGPG=0.
  NCOUNT_TAG=NCOUNT_TAG+1
  CALL WRGP_SURF(PINPRR,ZGPG,IYPROC,NCOUNT_TAG)
!
! Seulement si proc ecrivain
  IF (IYPROC==1) THEN
!  transvasement de la zone C+I du grand tableau Aladin dans la partie physique 
!  des champs MNH (partie hors points de garde)
!
    ZWORK(:,:) = 0.
    DO JJ=1,NJE-NJB+1
       DO JI=1,NIE-NIB+1
         ZWORK(NIB+JI-1,NJB+JJ-1) = ZGPG((JJ-1)*(NIE-NIB+1+NEXTI)+JI)
       END DO
    END DO
!
    YRECFM='INPRR'
    YCOMMENT=' '
    IGRID=4
    ILENCH=LEN(YCOMMENT)
    CALL FMWRIT(YFMFILE,YRECFM,COUT,ILEN,ZWORK(:,:)*3.6E6,IGRID,ILENCH,YCOMMENT,IRESP)
!
    IF (IRESP /=0) THEN
      WRITE(COUT,*) ' '
      WRITE(COUT,*) 'WARNING'
      WRITE(COUT,*) '-------'
      WRITE(COUT,*) ' '
      WRITE(COUT,*) 'error when writing article',YRECFM,'KRESP=',IRESP
      WRITE(COUT,*) ' '
      stop
    END IF
!
  ENDIF
!
!!!      precip pluies accumulees
!
  ZGPG=0.
  NCOUNT_TAG=NCOUNT_TAG+1
  CALL WRGP_SURF(PACPRR,ZGPG,IYPROC,NCOUNT_TAG)
!
! Seulement si proc ecrivain
  IF (IYPROC==1) THEN
!  transvasement de la zone C+I du grand tableau Aladin dans la partie physique 
!  des champs MNH (partie hors points de garde)
!
    ZWORK(:,:) = 0.
    DO JJ=1,NJE-NJB+1
       DO JI=1,NIE-NIB+1
          ZWORK(NIB+JI-1,NJB+JJ-1) = ZGPG((JJ-1)*(NIE-NIB+1+NEXTI)+JI)
       END DO
    END DO
!
    YRECFM='ACPRR'
    YCOMMENT=' '
    IGRID=4
    ILENCH=LEN(YCOMMENT)
    CALL FMWRIT(YFMFILE,YRECFM,COUT,ILEN,ZWORK(:,:)*1.E3,IGRID,ILENCH,YCOMMENT,IRESP)
!
    IF (IRESP /=0) THEN
      WRITE(COUT,*) ' '
      WRITE(COUT,*) 'WARNING'
      WRITE(COUT,*) '-------'
      WRITE(COUT,*) ' '
      WRITE(COUT,*) 'error when writing article',YRECFM,'KRESP=',IRESP
      WRITE(COUT,*) ' '
      stop
    END IF
!
  ENDIF
!
!!!      precip neige instantanees
!
  ZGPG=0.
  NCOUNT_TAG=NCOUNT_TAG+1
  CALL WRGP_SURF(PINPRS,ZGPG,IYPROC,NCOUNT_TAG)
!
! Seulement si proc ecrivain
  IF (IYPROC==1) THEN
!  transvasement de la zone C+I du grand tableau Aladin dans la partie physique 
!  des champs MNH (partie hors points de garde)
!
    ZWORK(:,:) = 0.
    DO JJ=1,NJE-NJB+1
       DO JI=1,NIE-NIB+1
          ZWORK(NIB+JI-1,NJB+JJ-1) = ZGPG((JJ-1)*(NIE-NIB+1+NEXTI)+JI)
       END DO
    END DO
!
    YRECFM='INPRS'
    YCOMMENT=' '
    IGRID=4
    ILENCH=LEN(YCOMMENT)
    CALL FMWRIT(YFMFILE,YRECFM,COUT,ILEN,ZWORK(:,:)*3.6E6,IGRID,ILENCH,YCOMMENT,IRESP)
!
    IF (IRESP /=0) THEN
      WRITE(COUT,*) ' '
      WRITE(COUT,*) 'WARNING'
      WRITE(COUT,*) '-------'
      WRITE(COUT,*) ' '
      WRITE(COUT,*) 'error when writing article',YRECFM,'KRESP=',IRESP
      WRITE(COUT,*) ' '
      stop
    END IF
!
  ENDIF
!
!!!      precip neige accumulees
!
  ZGPG=0.
  NCOUNT_TAG=NCOUNT_TAG+1
  CALL WRGP_SURF(PACPRS,ZGPG,IYPROC,NCOUNT_TAG)
!
! Seulement si proc ecrivain
  IF (IYPROC==1) THEN
!  transvasement de la zone C+I du grand tableau Aladin dans la partie physique 
! des champs MNH (partie hors points de garde)
!
    ZWORK(:,:) = 0.
    DO JJ=1,NJE-NJB+1
       DO JI=1,NIE-NIB+1
          ZWORK(NIB+JI-1,NJB+JJ-1) = ZGPG((JJ-1)*(NIE-NIB+1+NEXTI)+JI)
       END DO
    END DO
!
    YRECFM='ACPRS'
    YCOMMENT=' '
    IGRID=4
    ILENCH=LEN(YCOMMENT)
    CALL FMWRIT(YFMFILE,YRECFM,COUT,ILEN,ZWORK(:,:)*1.E3,IGRID,ILENCH,YCOMMENT,IRESP)
!
    IF (IRESP /=0) THEN
      WRITE(COUT,*) ' '
      WRITE(COUT,*) 'WARNING'
      WRITE(COUT,*) '-------'
      WRITE(COUT,*) ' '
      WRITE(COUT,*) 'error when writing article',YRECFM,'KRESP=',IRESP
      WRITE(COUT,*) ' '
      stop
    END IF
!
  ENDIF
!
!!!      precip graupel instantanees
!
  ZGPG=0.
  NCOUNT_TAG=NCOUNT_TAG+1
  CALL WRGP_SURF(PINPRG,ZGPG,IYPROC,NCOUNT_TAG)
!
! Seulement si proc ecrivain
  IF (IYPROC==1) THEN
!  transvasement de la zone C+I du grand tableau Aladin dans la partie physique
! des champs MNH (partie hors points de garde)
!
    ZWORK(:,:) = 0.
    DO JJ=1,NJE-NJB+1
       DO JI=1,NIE-NIB+1
          ZWORK(NIB+JI-1,NJB+JJ-1) = ZGPG((JJ-1)*(NIE-NIB+1+NEXTI)+JI)
       END DO
    END DO
!
    YRECFM='INPRG'
    YCOMMENT=' '
    IGRID=4
    ILENCH=LEN(YCOMMENT)
    CALL FMWRIT(YFMFILE,YRECFM,COUT,ILEN,ZWORK(:,:)*3.6E6,IGRID,ILENCH,YCOMMENT,IRESP)
!
    IF (IRESP /=0) THEN
      WRITE(COUT,*) ' '
      WRITE(COUT,*) 'WARNING'
      WRITE(COUT,*) '-------'
      WRITE(COUT,*) ' '
      WRITE(COUT,*) 'error when writing article',YRECFM,'KRESP=',IRESP
      WRITE(COUT,*) ' '
      stop
    END IF
!
  ENDIF
!
!!!      precip graupel cumulees
!
  ZGPG=0.
  NCOUNT_TAG=NCOUNT_TAG+1
  CALL WRGP_SURF(PACPRG,ZGPG,IYPROC,NCOUNT_TAG)
!
! Seulement si proc ecrivain
  IF (IYPROC==1) THEN
!  transvasement de la zone C+I du grand tableau Aladin dans la partie physique 
! des champs MNH (partie hors points de garde)
!
    ZWORK(:,:) = 0.
    DO JJ=1,NJE-NJB+1
       DO JI=1,NIE-NIB+1
          ZWORK(NIB+JI-1,NJB+JJ-1) = ZGPG((JJ-1)*(NIE-NIB+1+NEXTI)+JI)
       END DO
    END DO
!
    YRECFM='ACPRG'
    YCOMMENT=' '
    IGRID=4
    ILENCH=LEN(YCOMMENT)
    CALL FMWRIT(YFMFILE,YRECFM,COUT,ILEN,ZWORK(:,:)*1.E3,IGRID,ILENCH,YCOMMENT,IRESP)
!
    IF (IRESP /=0) THEN
      WRITE(COUT,*) ' '
      WRITE(COUT,*) 'WARNING'
      WRITE(COUT,*) '-------'
      WRITE(COUT,*) ' '
      WRITE(COUT,*) 'error when writing article',YRECFM,'KRESP=',IRESP
      WRITE(COUT,*) ' '
      stop
    END IF
!
  ENDIF
  DEALLOCATE(ZGPG)
  DEALLOCATE(ZWORK)
!
!
ENDIF !.NOT.LGAUSS : ecriture des precipitations pour MNH
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
LREAD=.FALSE.
LWRITE=.FALSE.
LNOCOMPRESS=.FALSE.
NCOUNTW_TOT = 0
!
IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)

NBLOCKTOT = (IGPCOMP-1)/NPROMA + 1
!
!* computes surface diagnostics
!
DO NBLOCK = 1,NBLOCKTOT
  CALL GOTO_SURFEX(NBLOCK)
  CALL DIAG_SURF_ATM_n('AROME ')
END DO
!
!* writes the surface fields
!
DO NBLOCK = 0,NBLOCKTOT

  NCOUNTW=0
  LCOUNTW=(NBLOCK==0)
  LWRITE =(NBLOCK==NBLOCKTOT)
  !
  NCOUNTR    = 0
  LCOUNTR    = (NBLOCK<=1)
  LREAD      = (NBLOCK<=2)
  IF (LCOUNTR) NCOUNTR_TOT = 0

  IWORK=MAX(1,NBLOCK)
  NINDX1=1+(IWORK-1)*NPROMA
  NINDX2=MIN(IWORK*NPROMA,IGPCOMP)
  NKPROMA=NINDX2-NINDX1+1

  IF (NBLOCK==1) THEN
    ALLOCATE(XGPGW(IGPCOMP,NCOUNTW_TOT))
    XGPGW = XUNDEF
  END IF

  IF (NBLOCK==2) THEN
    !print*, 'aro_surf_diag.mnh, processor # ',IYPROC,' : total number of 2D fields to read is NCOUNTR_TOT=', NCOUNTR_TOT
    ALLOCATE(XGPGR(NGPTOT_CAP,NCOUNTR_TOT))
    XGPGR = XUNDEF
  END IF

  !
  IF (NBLOCK==0) THEN
    CALL GOTO_SURFEX(1)
  ELSE
    CALL GOTO_SURFEX(NBLOCK)
  END IF
  !
  !print*, 'NBLOCK/NBLOCK_TOT=',NBLOCK,'/',NBLOCKTOT,' NCOUNTW_TOT=', NCOUNTW_TOT, 'NCOUNTR_TOT=', NCOUNTR_TOT
  IF (LGAUSS.AND.NSTEP==NSTOP) THEN
    LLPGD_FIX=LPGD_FIX
    LNOCOMPRESS=.TRUE.
    LPGD_FIX=.TRUE. 
  ENDIF

  CALL WRITE_SURF_ATM_n('AROME ','ALL')
  CALL WRITE_DIAG_SURF_ATM_n('AROME ','ALL')

  IF (LGAUSS.AND.NSTEP==NSTOP) THEN
    LNOCOMPRESS=.FALSE.
    LPGD_FIX=LLPGD_FIX
  ENDIF
END DO
!
DEALLOCATE(XGPGW)
IF (NBLOCKTOT > 1) DEALLOCATE(XGPGR)
!
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
IF (KYPROC == 1) THEN
 IF (CFILETYPE=='FA') THEN
   CLOSE(NUNIT_TXT)
   CALL FAIRME(IRESP,NUNIT_FA,'UNKNOWN')
 ELSE
   CALL FMCLOS(YFMFILE,'KEEP',COUT,IRESP)
 ENDIF
END IF
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
END SUBROUTINE ARO_SURF_DIAG
