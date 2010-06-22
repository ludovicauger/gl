PROGRAM bator

!***************************************************************************************************
! Source Filename  | Bator.F90
! Author           | D. Puech (CNRM/GMAP/AAD)
! Creation Date    | 12/1999
!---------------------------------------------------------------------------------------------------
! Description : passage de l'ascii oulan au cma_odb
! 
!===================================================================================================
!  ZDATALOC : (jobs,i)
!             1 = nb de wagon apres mise a jour
!             11-21 : partie optionnelle loco
!  ITNBDATA : (nbpool,jpnotp,6)
!---------------------------------------------------------------------------------------------------
! History :
!          01/10/2003 M. Hamrud          : CY28 Cleaning
!          17/06/2004 D. Puech           : nouvelle organisation
!          02/08/2006 R. El khatib & NEC : MPL_END
!          06/05/2009 F. Guillaume       : Bugfix (missing allocation)
!          22/06/2010 M. Lindskog        : Allow for 9999 pools
!***************************************************************************************************

  USE PARKIND1, ONLY : JPIM, JPRB, JPIB
  USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
  USE BATOR_MODULE
  USE BATOR_DECODBUFR_MOD
  USE BATOR_ECRITURES_MOD
  USE BATOR_IMPR_MOD
  USE BATOR_INIT_MOD
  USE BATOR_LECTURES_MOD
  USE BATOR_SAISIES_MOD
  USE BATOR_UTIL_MOD
  USE YOMDB  
  USE YOMCOCTP, ONLY : NSCATT, NRADAR
  USE CONTEXT, ONLY : mctx_debug_proc
  USE PARDIMO, ONLY : JPNOTP
  USE MPL_MODULE
  USE ODB_MODULE

  IMPLICIT NONE

! - 0 -  declarations et initialisations
!--------------------------------------------------------------------------------------------------
  INTERFACE
#include "opendb.h"
#include "swapoutdb.h"
#include "closedb.h"
  END INTERFACE

! definitions bator
  INTEGER(KIND=JPIM),DIMENSION(:,:,:),ALLOCATABLE :: ITNBDATA
  INTEGER(KIND=JPIM),DIMENSION(:,:),ALLOCATABLE   :: fic_list, pool_list
  INTEGER(KIND=JPIM),DIMENSION(:),ALLOCATABLE     :: inbfic_loc, inbpool_loc

  CHARACTER(LEN=256) :: cl_env

  INTEGER(KIND=JPIM) :: inbfic, ilnsup, jfic, jobs, ierr, nbpooltot, jpool, ipool0
  INTEGER(KIND=JPIM) :: rc, myproc, nproc, numfic, iproc, inbo, nbobstot, iretalloc

! definitions odb
  INTEGER(KIND=JPIM),DIMENSION(32) :: info

  CHARACTER(LEN=20) :: dbname
  CHARACTER(LEN=3)  :: type_open
  CHARACTER(LEN=1)  :: cdname

  INTEGER(KIND=JPIM) :: j, iw0, ilw, ilzw
  INTEGER(KIND=JPIB) :: jw, kulnam

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

! - 1 -  initialisation des modules 
!--------------------------------------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('BATOR',0,ZHOOK_HANDLE)
  rc = ODB_init(myproc=myproc, nproc=nproc)
  CALL bator_initloc

! - 2 -  parametres d'execution
!--------------------------------------------------------------------------------------------------
  CALL getenv('ODB_CMA',cl_env)
  IF (cl_env /= ' ') dbname = TRIM(cl_env)
  CALL getenv('TO_ODB_DEBUG',cl_env)
  L_debug = (TRIM(cl_env) == '1')
  CALL getenv('BATOR_NBSLOT',cl_env)
  INBSLOT = 0
  IF (cl_env /= ' ') READ(cl_env(1:2),'(i2)') INBSLOT
  CALL getenv('BATOR_NBPOOL',cl_env)
  nbpooltot = 1
  IF (cl_env /= ' ') READ(cl_env(1:4),'(i4)') nbpooltot
  call getenv('BATOR_BASE',cl_env)
  ipool0 = 0
  type_open = 'NEW'
  IF (cl_env /= ' ' .AND. (TRIM(cl_env) == 'OLD')) THEN
    ipool0 = -1 
    type_open = 'OLD'
  ENDIF  
  CALL getenv('BATOR_LAMFLAG',cl_env)
  LAMFLAG = (TRIM(cl_env) == '1')

! lecture du contenu de refdata, controles de coherences et init complementaires
  CALL bator_lecrefdata(inbfic) 
  IF (inbfic < nproc) THEN
    WRITE(BATOUT,803) nproc,inbfic
    STOP 1
  ENDIF
  IF (myproc == 1) THEN
    WRITE(BATOUT,100)
    WRITE(BATOUT,*)  'Parametres ',inbfic
    DO jfic = 1, inbfic
      WRITE(BATOUT,*)  '   Lecture   = ',TREF_FICOBS(jfic)%format,'  ', &
                     & TREF_FICOBS(jfic)%nomfic,'-',TREF_FICOBS(jfic)%type
    ENDDO
    WRITE(BATOUT,*)  '   Type base = ',dbname
    WRITE(BATOUT,*)  '   NB slot   = ',INBSLOT
    WRITE(BATOUT,*)  '   NB pool   = ',nbpooltot
    WRITE(BATOUT,*)  '   Date      = ',NDATE
    WRITE(BATOUT,*)  '   Heure     = ',NRESO
    CALL flush(BATOUT)
  ENDIF

! - 3 -  lecture initiale des donnees 
!--------------------------------------------------------------------------------------------------
  CALL bator_leclndiap
  CALL bator_leclloc
  ALLOCATE(fic_list(nproc,inbfic),STAT=iretalloc)
  IF (iretalloc /= 0) THEN
    WRITE(batout,*) "** ERROR : cannot allocate memory for fic_list(:,:)"
    STOP 1
  ENDIF
  ALLOCATE(inbfic_loc(nproc),STAT=iretalloc) 
  IF (iretalloc /= 0) THEN
    WRITE(batout,*) "** ERROR : cannot allocate memory for inbfic_loc(:)"
    STOP 1
  ENDIF
  inbfic_loc(:) = 0
  DO jfic = 1, inbfic
    iproc = MOD(jfic+nproc-1,nproc) + 1
    inbfic_loc(iproc) = inbfic_loc(iproc) + 1
    fic_list(iproc,inbfic_loc(iproc)) = jfic
  ENDDO
  ALLOCATE(inbpool_loc(nproc),STAT=iretalloc)
  IF (iretalloc /= 0) THEN
    WRITE(batout,*) "** ERROR : cannot allocate memory for inbpool_loc(:)"
    STOP 1
  ENDIF
  inbpool_loc(:)=0
  ALLOCATE(pool_list(nproc,nbpooltot),STAT=iretalloc)
  IF (iretalloc /= 0) THEN
    WRITE(batout,*) "** ERROR : cannot allocate memory for pool_list(:,:)"
    STOP 1
  ENDIF
  DO jpool = 1, nbpooltot
    iproc = MOD(jpool+nproc-1,nproc) + 1
    inbpool_loc(iproc) = inbpool_loc(iproc) + 1
    pool_list(iproc,inbpool_loc(iproc)) = jpool
  ENDDO
  INBPOOL = inbpool_loc(myproc)

  INBOBS = 0 
  INBWTOT = 0 
  DO jfic = 1, inbfic_loc(myproc)
    numfic = fic_list(myproc,jfic)
    IF (TRIM(TREF_FICOBS(numfic)%format) == 'OBSOUL') THEN
      CALL bator_lecobsoul0(numfic)  
    ELSE IF (trim(TREF_FICOBS(numfic)%format) == 'BUFR') THEN
      CALL bator_lecbufr0(numfic)
    ELSE IF (trim(TREF_FICOBS(numfic)%format) == 'GRIB') THEN 
      CALL bator_lecgrib0(numfic)
    ENDIF
    INBOBS = INBOBS + TREF_FICOBS(numfic)%nbobs
    INBWTOT = INBWTOT + TREF_FICOBS(numfic)%nbwag
  ENDDO 

! - 4 -  allocation des tableaux  
!--------------------------------------------------------------------------------------------------
  ilnsup = 0
  ilw = 0 
  DO jfic = 1, inbfic
    ilnsup = MAX0(IABS(ilnsup),IABS(TREF_FICOBS(jfic)%ilsup))
    ilw = MAX0(ilw,IABS(TREF_FICOBS(jfic)%ilwag))
  ENDDO
  IF (INBOBS > 0) THEN
    ALLOCATE(CLSID(INBOBS),STAT=iretalloc)    ! obsoul
    IF (iretalloc /= 0) THEN
      WRITE(batout,*) "** ERROR : cannot allocate memory for CLSID(:)"
      STOP 1
    ENDIF
    ALLOCATE(ZENT(INBOBS,NCILET),STAT=iretalloc)  ! obsoul
    IF (iretalloc /= 0) THEN
      WRITE(batout,*) "** ERROR : cannot allocate memory for ZENT(:,:)"
      STOP 1
    ENDIF
    ZENT(:,:) = RABSO
    lexsup = .FALSE.
    IF (ilnsup == 999) THEN
      ALLOCATE(ZENTSUP(INBOBS,JPNBSUP),STAT=iretalloc)  ! obsoul
      IF (iretalloc /= 0) THEN
        WRITE(batout,*) "** ERROR : cannot allocate memory for ZENTSUP(:,:)"
        STOP 1
      ENDIF
      lexsup = .TRUE. 
      ZENTSUP(:,:) = RABSO
    ELSE IF (ilnsup /= 0) THEN
      ALLOCATE(ZENTSUP(INBOBS,IABS(ilnsup)),STAT=iretalloc)  ! obsoul
      IF (iretalloc /= 0) THEN
        WRITE(batout,*) "** ERROR : cannot allocate memory for ZENTSUP(:,:)"
        STOP 1
      ENDIF
      lexsup = .TRUE. 
      ZENTSUP(:,:) = RABSO
    ENDIF
    ALLOCATE(ZWAGON(INBWTOT,ilw),STAT=iretalloc)  ! obsoul
    IF (iretalloc /= 0) THEN
       WRITE(batout,*) "** ERROR : cannot allocate memory for ZWAGON(:,:)"
       STOP 1
    ENDIF
    ZWAGON(:,:) = RABSO
  ENDIF

! - 5 -  lecture  des donnees - reajustement INBOBS 
!--------------------------------------------------------------------------------------------------
  IF (INBSLOT > 0) THEN
    ALLOCATE(IT_DATE_SLOT(0:INBSLOT,2),STAT=iretalloc)
    IF (iretalloc /= 0) THEN
      WRITE(batout,*) "** ERROR : cannot allocate memory for IT_DATE_SLOT(:,:)"
      STOP 1
    ENDIF
    CALL bator_initdate
  ELSE
    IDATDEB = 0 
    IDATFIN = 900000000
  ENDIF
  ALLOCATE(ITNBDATA(INBPOOL,JPNOTP,6),STAT=iretalloc)
  IF (iretalloc /= 0) THEN
    WRITE(batout,*) "** ERROR : cannot allocate memory for ITNBDATA(:,:,:)"
    STOP 1
  ENDIF
  jobs = 0 
  jw = 0
  DO jfic = 1, inbfic_loc(myproc)
    numfic = fic_list(myproc,jfic)
    IF (TRIM(TREF_FICOBS(numfic)%format) == 'OBSOUL') THEN
      WRITE(BATOUT,201) 'OBSOUL.'//TRIM(TREF_FICOBS(numfic)%nomfic)
      CALL bator_lecobsoul(numfic,jobs,jw) 
    ELSE IF (TRIM(TREF_FICOBS(numfic)%format) == 'BUFR') THEN
      WRITE(BATOUT,202) 'BUFR.'//TRIM(TREF_FICOBS(numfic)%nomfic), &
                       & TRIM(TREF_FICOBS(numfic)%type)
       CALL bator_lecbufr(numfic,jobs,jw) 
    ELSE IF (TRIM(TREF_FICOBS(numfic)%format) == 'GRIB') THEN
      WRITE(BATOUT,203) 'GRIB.'//TRIM(TREF_FICOBS(numfic)%nomfic), &
                       & TRIM(TREF_FICOBS(numfic)%type)
      CALL bator_lecgrib(numfic,jobs,jw)
    ELSE
      WRITE(BATOUT,801)
      STOP 1
    ENDIF
  ENDDO 
  INBOBS = jobs 
  INBWTOT = jw

! - 6 - Mise en forme des donnees
!--------------------------------------------------------------------------------------------------
  IF (INBOBS > 0) THEN
    WHERE (ZENT(1:INBOBS,:) == RABSI) ZENT(1:INBOBS,:) = RABSO
    IF (lexsup) THEN
      WHERE (ZENTSUP(1:INBOBS,:) == RABSI) ZENTSUP(1:INBOBS,:) = RABSO
    ENDIF
    WHERE (ZWAGON(1:INBWTOT,:) == RABSI) ZWAGON(1:INBWTOT,:) = RABSO
    ZENT(1:INBOBS,NCIZON) = 0

    IF (LAMFLAG) CALL bator_lamflag
    IF (LELIM .OR. LAMFLAG) CALL bator_elim
  ENDIF
  WRITE(BATOUT,204) INBOBS,INBWTOT

  nbobstot = INBOBS
  IF (nproc > 1) THEN
    IF (myproc == 1) THEN
      DO iproc = 2, nproc
        CALL MPL_RECV(inbo,ktag=211)
        nbobstot = nbobstot + inbo
      ENDDO
    ELSE
      CALL MPL_SEND(INBOBS,kdest=1,ktag=211)
    ENDIF
    IF (myproc == 1 .AND. nbobstot <= 0) THEN
      WRITE(BATOUT,802)
      STOP
    ENDIF
  ENDIF

  ALLOCATE(ITNBOPO(0:INBPOOL),STAT=iretalloc)
  IF (iretalloc /= 0) THEN
    WRITE(batout,*) "** ERROR : cannot allocate memory for ITNBOPO(:)"
    STOP 1
  ENDIF
  ITNBOPO(:) = 0  ! nb d'obs par pool
  IF (INBOBS > 0) THEN
    CALL bator_initgene
    CALL bator_saisieloco    ! -> zdataloc
    CALL bator_saisieddr(ITNBDATA)  ! -> itnbdata
    IF (myproc == 1) WRITE(BATOUT,205) nbobstot

! lecture eventuelle radar_station (obsoul) / unicite
    IF(SUM(ITNBDATA(:,NRADAR,1)) > 0) CALL bator_saisieradsta
  ENDIF

! - 7 - declaration pour odb et ouverture
!--------------------------------------------------------------------------------------------------
  info(:) = 0
  info(1) = 1
  CALL opendb(dbname,type_open,info,SIZE(info(:))) ! 1 pool / proc
  IF(mctx_debug_proc > 0) WRITE(BATOUT,300) 
  IF (ipool0 == 0) THEN ! base new
    IF (nbpooltot > 1) CALL addpoolsdb(nbpooltot-nproc) !new
  ELSE
    IF (nbpooltot > 0) CALL addpoolsdb(nbpooltot) ! old 
    ipool0 = info(1) ! old
  ENDIF

! - 8 - remplissage des tables
!--------------------------------------------------------------------------------------------------
  iw0 = 0
  DO jpool = 1, INBPOOL
    NUMPOOL = pool_list(myproc,jpool) + ipool0
    IF (ITNBOPO(jpool) == 0) THEN
      WRITE(BATOUT,804) NUMPOOL
      CYCLE
    ENDIF
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) ' **** Traitement du pool :',NUMPOOL,' ****'
    j = INT(SUM(ITNBOPO(0:jpool-1)))
    INBWAG = INT(SUM(ZDATALOC(j+1:j+ITNBOPO(jpool),1)))
    IF (INBWAG < 0 ) THEN
      WRITE(BATOUT,802)
      STOP 1
    ENDIF
    ilzw = 3   ! dimensionnement du tableau de travail 
    IF (ITNBDATA(jpool,NSCATT,1) > 0) ilzw = MAX(ilzw,13)
    IF (ITNBDATA(jpool,NRADAR,1) > 0) ilzw = MAX(ilzw,9) ! Claudia from 8 to 9 to save azimuth  03/12/07
    ALLOCATE(ZDATAWAG(INBWAG,ilzw),STAT=iretalloc)
    IF (iretalloc /=0) THEN
      WRITE(batout,*) "** ERROR : cannot allocate memory for ZDATAWAG(:,:)"
      STOP 1
    ENDIF
    IF(mctx_debug_proc > 0) WRITE(BATOUT,*) 'zdatawag ',SHAPE(ZDATAWAG(:,:))
    ZDATAWAG(:,:) = RABSO
    CALL bator_ecrloco(jpool,ITNBDATA(:,:,:))
    CALL bator_ecrbody(jpool,iw0)  
    CALL bator_ecrerrstat(jpool) 
    CALL bator_ecrgene(jpool)  ! desc, ddrs
    DEALLOCATE (ZDATAWAG)
    cdname = '*'
    CALL swapoutdb(cdname,NUMPOOL,.TRUE.)
  ENDDO
  WRITE(BATOUT,*)

! - 9 - fermeture base de donnees
!--------------------------------------------------------------------------------------------------
  CALL closedb(.TRUE.)
  CALL MPL_END(ierr)

  IF (LHOOK) CALL DR_HOOK('BATOR',1,ZHOOK_HANDLE)

! - 9 - formats
!---------------------------------
100 format(/,'****** Traitement initial ****** ')
201 format(/,'Traitement du fichier ',a17)
202 format(/,'Traitement du fichier ',a17,' - type :',a16)
203 format(/,'Traitement du fichier ',a17,' - type :',a16)
204 format(' INBOBS = ',i8,'  INBWAG = ',i12)
205 format(/,' Decompte global : nb obs = ',i8,/)
300 format(/,'****** Definition des tables ******',/,23('-')) 
801 format(/,'ERR : type de donnees inconnu ',/)
802 format(/,'ERR : nb de wagon > 2147483647',/)
803 format(/,'ERR : bator nbproc =',i2,' > nbfic',i2,/)
804 format(/,'WARNING : bator - pas de donnees sur pool ',i2,/)
805 format(/,'WARNING : bator - Pas de donnees ',/)

END PROGRAM bator
