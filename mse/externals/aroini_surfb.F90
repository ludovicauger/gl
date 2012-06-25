!     ######spl
      SUBROUTINE AROINI_SURFB(KYEAR, KMONTH, KDAY, KSSSSS, PLOCEN, PSTRET, &
                            & CDSUFF)
      USE PARKIND1, ONLY : JPRB, JPIM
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
!!     R. El Khatib 06/2010 - CDSURFEX_FNAME
!!     P.Marguinaud 07/2010 - Read only for NBLOCK==1 and distribute on other procs
!!     P.Marguinaud 08/2010 - Cleaning
!!     P.Marguinaud 09/2010 - Broadcast small parameters
!!     A.Voldoire   12/2010 - test on PLOCEN fixed and CALL FLUSH added
!!     A.Alias      12/2010 - Modification to deal with FA file for ALADIN
!!     B.Decharme   12/2010 - Put Earth System Model key into SURFEX
!!     A.Alias      06/2011 - Bugfix : no open of file .des when LLFA
!!     P.Marguinaud 07/2001 - Use YSURFEX_CACHE_IN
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
USE MODD_IO_SURF_ARO, ONLY : COUT, NLUOUT,                        &
                           & CFILE, CFILEPGD, CFILETYPE, COUTFILE,&
                           & LGAUSS, NGPTOTG,                     &
                           & NIU, NJU, NIB, NJB, NIE, NJE, NI, NJ,&
                           & NEXTI, NEXTJ, NGPTOT, NPROMA,        &
                           & NBLOCKTOT, NMASDEV,                  &
                           & NDESINFM,NDESOUTFM,XLON0,XRPK,XBETA, &
                           & NGPTOT_CAP,MYPROC,                   &
                           & SURFEX_FIELD_TIME,                   &
                           & SURFEX_FIELD_BUF_RESET,              &
                           & SURFEX_FIELD_BUF_DEALLOC,            &
                           & SURFEX_MPI_XCHG,                     &
                           & SURFEX_FIELD_BUF_READ_MISC,          &
                           & SURFEX_FIELD_BUF_CACHE,              &
                           & SURFEX_FIELD_BUF_GET,                &
                           & SURFEX_FIELD_BUF_DUMP,               &
                           & YSURFEX_CACHE_IN,                    &
                           & LFMWRIT, LFMREAD,                    &
                           & NDATE_IN, XTIME_IN
USE MODD_IO_SURF_FA, ONLY : NUNIT_FA, IVERBFA, CDNOMC, CFILEIN_FA
USE MODI_GET_FRAC_n
USE MODI_READ_ALL_NAMELISTS
USE MODI_INI_CSTS
!
USE MODI_FMREAD
USE MODI_FMWRIT
!
USE MODI_INI_SUN
USE MODI_INI_SW_SETUP

USE MODI_ABOR1_SFX
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER(KIND=JPIM),  INTENT(IN)    :: KYEAR      ! Current Year
INTEGER(KIND=JPIM),  INTENT(IN)    :: KMONTH     ! Current Month
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDAY       ! Current Day 
INTEGER(KIND=JPIM),  INTENT(IN)    :: KSSSSS     ! Number of seconds since 0 TU
REAL(KIND=JPRB),     OPTIONAL, INTENT(IN)          :: PLOCEN    ! Longitude of the pole of stretching
REAL(KIND=JPRB),     OPTIONAL, INTENT(IN)          :: PSTRET    ! Stretching factor
CHARACTER(LEN=16),   OPTIONAL, INTENT(IN)          :: CDSUFF (:)

#include "sugridsfx.intfb.h"

!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER            :: IRESP          ! IRESP  : return-code if a problem appears
CHARACTER(LEN=32)  :: YDESFM         ! .des file name
INTEGER            :: ININAR         ! File management variables
INTEGER            :: IGRID,ILENCH,ILEN                !             "
CHARACTER(LEN=100) :: YCOMMENT                    !             "
CHARACTER (LEN=16) :: YRECFM         ! Name of the desired field in LFIFM file

INTEGER            :: NIMAX_ll,NJMAX_ll


TYPE(SURFEX_FIELD_TIME) :: YLT
INTEGER :: JLAT,JLAYER
INTEGER :: IGPTOTG,INB,ITYPTR,ITRONC,INLATI,INXLON,INIVER
INTEGER, DIMENSION(362)  :: INIP,INOZPA ! Revoir la dimension
INTEGER, DIMENSION(11)    :: IDATEF
REAL    :: ZSLAPO,ZCLOPO,ZSLOPO,ZFACDI,ZPREFR
REAL, DIMENSION(362)     :: ZSINLA ! Revoir la dimension
REAL, DIMENSION(1000)    :: ZAHYBR,ZBHYBR ! Revoir la dimension
LOGICAL :: LLGARD,LLFA
!
!-------------------------------------------------------------------------------

!
! ** IO initialisation
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AROINI_SURFB',0,ZHOOK_HANDLE)

IF (.NOT. LFMREAD) THEN
  CALL SUGRIDSFX (CDSUFF)
  IF (.FALSE.) CALL SURFEX_FIELD_BUF_DUMP (YSURFEX_CACHE_IN, LDVAL=.TRUE., KUNIT=20)
ENDIF

LLFA=.FALSE.
IF(CFILETYPE == 'FA') THEN
  LLFA=.TRUE.
ENDIF

IF(.NOT.LLFA) THEN
  IF (MYPROC == 1) THEN
    IF (LFMREAD) CALL FMOPEN(CFILE,'OLD',COUT,0,2,1,ININAR,IRESP)
    IF (LFMREAD) CALL FMOPEN(CFILEPGD,'OLD',COUT,0,2,1,ININAR,IRESP)
  ENDIF
ELSE
  CDNOMC='INITSURF'
  CALL FAITOU(IRESP,NUNIT_FA,.TRUE.,CFILEIN_FA,'OLD',.TRUE.,.FALSE., &
     &       1,200,INB,CDNOMC)
ENDIF


!
!    Lecture dimensions dans fichier FM-initial
!
IF(.NOT.LLFA) THEN

  IF (LFMREAD) THEN
    IF (MYPROC == 1) THEN
      YRECFM='IMAX'
      CALL FMREAD(CFILE,YRECFM,COUT,ILEN,NIMAX_ll,IGRID,ILENCH,YCOMMENT,IRESP)
      YRECFM='JMAX'
      CALL FMREAD(CFILE,YRECFM,COUT,ILEN,NJMAX_ll,IGRID,ILENCH,YCOMMENT,IRESP)
    ENDIF
    CALL SURFEX_MPI_XCHG (NIMAX_ll)
    CALL SURFEX_MPI_XCHG (NJMAX_ll)
  ELSE
    YRECFM='IMAX'
    CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, NIMAX_ll, YRECFM)
    YRECFM='JMAX'
    CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, NJMAX_ll, YRECFM)
  ENDIF

!
  NI=NIMAX_ll
  NJ=NJMAX_ll
  NIU=NIMAX_ll+2
  NJU=NJMAX_ll+2
  NIB=2
  NJB=2
  NIE=NIMAX_ll+1
  NJE=NJMAX_ll+1
!
!    Lecture de parametres de projection
  IF (LFMREAD) THEN
    IF (MYPROC == 1) THEN
      CALL FMREAD(CFILE,'LON0',COUT,ILEN,XLON0,IGRID,ILENCH,YCOMMENT,IRESP)
      CALL FMREAD(CFILE,'RPK',COUT,ILEN,XRPK,IGRID,ILENCH,YCOMMENT,IRESP)
      CALL FMREAD(CFILE,'BETA',COUT,ILEN,XBETA,IGRID,ILENCH,YCOMMENT,IRESP)
    ENDIF
    CALL SURFEX_MPI_XCHG (XLON0)
    CALL SURFEX_MPI_XCHG (XRPK)
    CALL SURFEX_MPI_XCHG (XBETA)
  ELSE
    CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, XLON0, 'LON0')
    CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, XRPK, 'RPK')
    CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, XBETA, 'BETA')
  ENDIF

  NDATE_IN = 0
  XTIME_IN = 0.

!
!    Lecture de la date and consistency checks

  IF (LFMREAD) THEN
    IF (MYPROC == 1) THEN

      YRECFM='DTCUR%TDATE'
      CALL FMREAD(CFILE,YRECFM,COUT,ILEN,NDATE_IN,IGRID,ILENCH,YCOMMENT,IRESP)
      YRECFM='DTCUR%TIME'
      CALL FMREAD(CFILE,YRECFM,COUT,ILEN,XTIME_IN,IGRID,ILENCH,YCOMMENT,IRESP)
    ENDIF
    CALL SURFEX_MPI_XCHG (NDATE_IN)
    CALL SURFEX_MPI_XCHG (XTIME_IN)
  ELSE
    YRECFM='DTCUR'
    CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, YLT%KYEAR, YLT%KMONTH, &
                             & YLT%KDAY, YLT%PTIME, YRECFM)
    NDATE_IN (1) = YLT%KYEAR
    NDATE_IN (2) = YLT%KMONTH
    NDATE_IN (3) = YLT%KDAY
    XTIME_IN     = YLT%PTIME
  ENDIF

  IF(KYEAR/=NDATE_IN(1)) THEN
    WRITE(NLUOUT,*) ' YEAR(surfex) =',NDATE_IN(1),' YEAR(atm)=',KYEAR
    WRITE(NLUOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Year different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Year different !!')
  ENDIF
  IF(KMONTH/=NDATE_IN(2)) THEN
    WRITE(NLUOUT,*) ' MONTH(surfex) =',NDATE_IN(2),' MONTH(atm)=',KMONTH
    WRITE(NLUOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Month different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Month different !!')
  ENDIF
  IF(KDAY/=NDATE_IN(3)) THEN
    WRITE(NLUOUT,*) ' DAY(surfex) =',NDATE_IN(3),' DAY(atm)=',KDAY
    WRITE(NLUOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Day different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Day different !!')
  ENDIF
  !add +- 60 because of CFU activation => surfex time increment at STEP 0 !
  IF(KSSSSS>INT(XTIME_IN).OR.KSSSSS<(INT(XTIME_IN)-60)) THEN
    WRITE(NLUOUT,*) ' TIME(surfex) =',INT(XTIME_IN),' TIME(atm)=',KSSSSS
    WRITE(NLUOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Time different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Time different !!')
  ENDIF
ELSE
!
!
  LLGARD=.TRUE.

  CALL FACIES(CDNOMC,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZFACDI, &
     &        ITRONC,INLATI,INXLON,INIP(1),INOZPA(1),ZSINLA(1), &
     &        INIVER,ZPREFR,ZAHYBR,ZBHYBR,LLGARD)

  IFGAUSS : IF (LGAUSS) THEN

    IGPTOTG=0
    DO JLAT=1,INLATI/2
      IGPTOTG=INIP(JLAT)+IGPTOTG
    ENDDO
    IGPTOTG=2*IGPTOTG
    IF(IGPTOTG/=NGPTOTG) THEN
      WRITE(NLUOUT,*) '     ---- NGPTOTG(surfex)=',IGPTOTG,' NGPTOTG(atm)=',NGPTOTG
      WRITE(NLUOUT,*) 'AROINI_SURF : SURFEX grid and ATMOspheric grid different'
      CALL ABOR1_SFX('AROINI_SURF : SURFEX grid and ATMOspheric grid different')
    ENDIF

    IF( PRESENT(PLOCEN) ) THEN
      IF(ZSLOPO/=SIN(PLOCEN)) THEN
        WRITE(NLUOUT,*) '     ---- ZSLOPO(surfex)=',ZSLOPO,' SIN(RLOCEN(atm))=',SIN(PLOCEN)
        WRITE(NLUOUT,*) 'AROINI_SURF : SURFEX grid and ATMOspheric grid different - Long. Pole'
        CALL ABOR1_SFX('AROINI_SURF : SURFEX grid and ATMOspheric grid different - Long. Pole')
      ENDIF
    ELSE
     WRITE(NLUOUT,*) 'AROINI_SURF : Missing RLOCEN in call to AROINI_SURF'
     CALL  ABOR1_SFX('AROINI_SURF : Missing RLOCEN in call to AROINI_SURF') 
    ENDIF

    IF( PRESENT(PSTRET) ) THEN
      IF(ZFACDI/=PSTRET) THEN
        WRITE(NLUOUT,*) '     ---- CODIL(surfex)=',ZFACDI,' RSTRET(atm)=',PSTRET
        WRITE(NLUOUT,*) 'AROINI_SURF : SURFEX grid and ATMOspheric grid different -stretching'
        CALL ABOR1_SFX('AROINI_SURF : SURFEX grid and ATMOspheric grid different -stretching')
     ENDIF
    ELSE
      WRITE(NLUOUT,*) 'AROINI_SURF : Missing RSTRET in call to AROINI_SURF'
      CALL  ABOR1_SFX('AROINI_SURF : Missing RSTRET in call to AROINI_SURF')
    ENDIF

    ! Initialiser les variables pour ARPEGE
    NI=0
    NJ=0
    NEXTI=0
    NEXTJ=0

  ELSE IFGAUSS

    ! ALADIN
    NI=INXLON
    NJ=INLATI
    NIU=NI
    NJU=NJ
    NIB=1
    NJB=1
    NIE=NI
    NJE=NJ
  ENDIF IFGAUSS

!
!    Lecture de la date and consistency checks
  CALL FADIES(IRESP,NUNIT_FA,IDATEF)
  CALL FAIRME(IRESP,NUNIT_FA,'OLD')

  IF(KYEAR/=IDATEF(1)) THEN
    WRITE(NLUOUT,*) ' YEAR(surfex) =',IDATEF(1),' YEAR(atm)=',KYEAR
    WRITE(NLUOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Year different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Year different !!')
  ENDIF
  IF(KMONTH/=IDATEF(2)) THEN
    WRITE(NLUOUT,*) ' MONTH(surfex) =',IDATEF(2),' MONTH(atm)=',KMONTH
    WRITE(NLUOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Month different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Month different !!')
  ENDIF
  IF(KDAY/=IDATEF(3)) THEN
    WRITE(NLUOUT,*) ' DAY(surfex) =',IDATEF(3),' DAY(atm)=',KDAY
    WRITE(NLUOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Day different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Day different !!')
  ENDIF
  XTIME_IN=IDATEF(7)*3600+IDATEF(4)*3600+IDATEF(5)*60
  IF(KSSSSS>INT(XTIME_IN)) THEN
    WRITE(NLUOUT,*) ' TIME(surfex) =',INT(XTIME_IN),' TIME(atm)=',KSSSSS
    WRITE(NLUOUT,*) 'AROINI_SURF : SURFEX and ATMOspheric Time different !!'
    CALL ABOR1_SFX('AROINI_SURF : SURFEX and ATMOspheric Time different !!')
  ENDIF
  NDATE_IN(1)=IDATEF(1)
  NDATE_IN(2)=IDATEF(2)
  NDATE_IN(3)=IDATEF(3)
ENDIF
!
IF(.NOT.LLFA) THEN
!
!    Lecture version Meso-NH origine fichier FM-initial
  IF (LFMREAD) THEN
    IF (MYPROC == 1) THEN
      CALL FMREAD(CFILE,'MASDEV',COUT,ILEN,NMASDEV,IGRID,ILENCH,YCOMMENT,IRESP)
    ENDIF
    CALL SURFEX_MPI_XCHG (NMASDEV)
  ELSE
    CALL SURFEX_FIELD_BUF_GET (YSURFEX_CACHE_IN, NMASDEV, 'MASDEV')
  ENDIF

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
IF(.NOT.LLFA) THEN
  YDESFM=ADJUSTL(ADJUSTR(CFILE)//'.des')
  CALL FMLOOK(YDESFM, COUT,NDESINFM, IRESP)
ENDIF


IF (LHOOK) CALL DR_HOOK('AROINI_SURFB',1,ZHOOK_HANDLE)

END SUBROUTINE AROINI_SURFB
