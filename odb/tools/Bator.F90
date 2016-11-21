PROGRAM Bator

!***************************************************************************************************
! Source Filename  | Bator.F90
! Author           | D. Puech (CNRM/GMAP/AAD)
! Creation Date    | 12/1999
!---------------------------------------------------------------------------------------------------
! Description : passage de l'ascii oulan ou format bufr au cma_odb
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
!          17/04/2010 R. El Khatib       : dynamic allocations
!          16/06/2010 F. Guillaume       : call to ABOR1() instead using STOP
!          22/06/2010 M. Lindskog        : Allow for 9999 pools
!          10/07/2010 F. Guillaume       : call to ReadBufrConfig
!          17/04/2010 R. El Khatib       : dynamic allocations
!          15/10/2010 P. Marguinaud      : read number of procs on more than 2 chars
!          31/10/2010 R. El Khatib       : DEBUG printouts
!          07/07/2011 F. Guillaume       : call to ReadGpssolWhiteList
!          29/07/2015 F. Guillaume       : call to ReadNetcfdConfig and add NETCDF format.
!***************************************************************************************************

USE PARKIND1,           ONLY : jpim, jprd, jpib
USE YOMHOOK,            ONLY : lhook, Dr_Hook
USE BATOR_MODULE
USE BATOR_DECODBUFR_MOD
USE BATOR_ECRITURES_MOD
USE BATOR_IMPR_MOD
USE BATOR_INIT_MOD
USE BATOR_LECTURES_MOD
USE BATOR_SAISIES_MOD
USE BATOR_UTIL_MOD
USE BATOR_POOL_BALANCE_MOD
USE YOMDB  
USE YOMCOCTP,           ONLY : nscatt, nradar
USE CONTEXT,            ONLY : mctx_debug_proc
USE PARDIMO,            ONLY : jpnotp
USE MPL_MODULE
USE ODB_MODULE
USE BUFR_MODULE

IMPLICIT NONE

! 00 declarations et initialisations
!-----------------------------------
#include "opendb.h"
#include "swapoutdb.h"
#include "closedb.h"

! 00a definitions bator
!----------------------
INTEGER(KIND=jpim),DIMENSION(:,:,:),ALLOCATABLE :: ITNBDATA
INTEGER(KIND=jpim),DIMENSION(:,:),  ALLOCATABLE :: fic_list, pool_list
INTEGER(KIND=jpim),DIMENSION(:),    ALLOCATABLE :: inbfic_loc, inbpool_loc

CHARACTER(LEN=256) :: cl_env, cl_error

INTEGER(KIND=jpim) :: inbfic, ilnsup, jfic, jobs, ierr, nbpooltot, jpool, ipool0
INTEGER(KIND=jpim) :: numfic, iproc, inbo, nbobstot, iretalloc
INTEGER(KIND=jpim) :: myproc, nproc, tid, ntid, iretodb

! 00b definitions odb
!--------------------
INTEGER(KIND=jpim),DIMENSION(32) :: info

CHARACTER(LEN=20) :: dbname
CHARACTER(LEN=3)  :: type_open
CHARACTER(LEN=1)  :: cdname

INTEGER(KIND=jpim) :: j, ilw, ilzw
INTEGER(KIND=jpib) :: jw
REAL(KIND=JPRD) :: ZMEANZENT,ZMEANZWAGON

REAL(KIND=jprd) :: zhook_handle

! 01 initialisation des modules 
!------------------------------
IF (lhook) CALL Dr_Hook('BATOR',0,zhook_handle)

iretodb = ODB_Init(myproc=myproc, nproc=nproc, tid=tid, ntid=ntid)
IF (iretodb /=0) CALL Abor1('** ERROR - BATOR : odb_init() failed')

CALL Bufr_Alloc
CALL Bator_Initloc

! 02 parametres d'execution
!--------------------------
CALL get_environment_variable('ODB_CMA',cl_env)
IF (cl_env /= ' ') dbname = TRIM(cl_env)
CALL get_environment_variable('TO_ODB_DEBUG',cl_env)
L_debug = (TRIM(cl_env) == '1')
CALL get_environment_variable('BATOR_NBSLOT',cl_env)
INBSLOT = 0
IF (cl_env /= ' ') READ(cl_env,*) INBSLOT
CALL get_environment_variable('BATOR_NBPOOL',cl_env)
nbpooltot = 1
IF (cl_env /= ' ') READ(cl_env(1:4),'(i4)') nbpooltot
call get_environment_variable('BATOR_BASE',cl_env)
ipool0 = 0
type_open = 'NEW'
IF (cl_env /= ' ' .AND. (TRIM(cl_env) == 'OLD')) THEN
  ipool0 = -1 
  type_open = 'OLD'
ENDIF  
CALL get_environment_variable('BATOR_LAMFLAG',cl_env)
LAMFLAG = (TRIM(cl_env) == '1')

! 03 lecture du contenu de refdata, controles de coherences et init complementaires
!----------------------------------------------------------------------------------
IF (INBSLOT > 0) THEN
  ALLOCATE(CenterSlots(INBSLOT,3),STAT=iretalloc)
  IF (iretalloc /= 0 ) CALL Abor1('** ERROR - BATOR : cannot allocate memory for CenterSlots(:)')
  ALLOCATE(IT_DATE_SLOT(0:INBSLOT,2),STAT=iretalloc)
  IF (iretalloc /= 0) CALL Abor1('** ERROR - BATOR : cannot allocate memory for IT_DATE_SLOT(:,:)')
  CALL bator_initdate
ELSE
  CALL Abor1('** ERROR - BATOR : BATOR_NBSLOT not defined or = 0.')
ENDIF

CALL ReadNetcfdConfig
CALL ReadBufrConfig
CALL ReadGpssolWhiteList(INbAllowedGpssol,TS_Gpssol,GpssolMethod)
CALL Bator_LecRefdata(inbfic) 

IF (inbfic < nproc) THEN
  WRITE (cl_error,FMT='("** ERROR - BATOR : nbproc=",I2," > nbfic=",I2)') nproc,inbfic
  CALL Abor1(TRIM(cl_error)) 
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

! 04 lecture initiale des donnees 
!--------------------------------
CALL Bator_LecLndiap
CALL Bator_LecLloc
ALLOCATE(fic_list(nproc,inbfic),STAT=iretalloc)
IF (iretalloc /= 0) CALL Abor1('** ERROR - BATOR : cannot allocate memory for fic_list(:,:)')
ALLOCATE(inbfic_loc(nproc),STAT=iretalloc) 
IF (iretalloc /= 0) CALL Abor1('** ERROR - BATOR : cannot allocate memory for inbfic_loc(:)')
inbfic_loc(:) = 0
DO jfic = 1, inbfic
  iproc = MOD(jfic+nproc-1,nproc) + 1
  inbfic_loc(iproc) = inbfic_loc(iproc) + 1
  fic_list(iproc,inbfic_loc(iproc)) = jfic
ENDDO
ALLOCATE(inbpool_loc(nproc),STAT=iretalloc)
IF (iretalloc /= 0) CALL Abor1('** ERROR - BATOR : cannot allocate memory for inbpool_loc(:)')
inbpool_loc(:)=0
ALLOCATE(pool_list(nproc,nbpooltot),STAT=iretalloc)
IF (iretalloc /= 0) CALL Abor1('** ERROR -- BATOR : cannot allocate memory for pool_list(:,:)')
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
    CALL Bator_LecObsoul0(numfic)  
  ELSE IF (trim(TREF_FICOBS(numfic)%format) == 'BUFR') THEN
    CALL Bator_LecBufr0(numfic)
  ELSE IF (trim(TREF_FICOBS(numfic)%format) == 'GRIB') THEN 
    CALL Bator_LecGrib0(numfic)
  ELSE IF (trim(TREF_FICOBS(numfic)%format) == 'NETCDF') THEN 
    CALL Bator_LecNetcdf0(numfic)
  ENDIF
  INBOBS = INBOBS + TREF_FICOBS(numfic)%nbobs
  INBWTOT = INBWTOT + TREF_FICOBS(numfic)%nbwag
ENDDO 

! 05 allocation des tableaux  
!---------------------------
ilnsup = 0
ilw = 0 
DO jfic = 1, inbfic
  ilnsup = MAX0(IABS(ilnsup),IABS(TREF_FICOBS(jfic)%ilsup))
  ilw = MAX0(ilw,IABS(TREF_FICOBS(jfic)%ilwag))
ENDDO
IF (INBOBS > 0) THEN
  ALLOCATE(CLSID(INBOBS),STAT=iretalloc)    ! obsoul
  IF (iretalloc /= 0) CALL Abor1('** ERROR - BATOR : cannot allocate memory for CLSID(:)')
  CLSID(:)='xxxxxTBD'
  ALLOCATE(ZENT(INBOBS,NCILET),STAT=iretalloc)  ! obsoul
  IF (iretalloc /= 0) CALL Abor1('** ERROR - BATOR : cannot allocate memory for ZENT(:,:)')
  ZENT(:,:) = RABSO
  lexsup = .FALSE.
  IF (ilnsup == 999) THEN
    ALLOCATE(ZENTSUP(INBOBS,JPNBSUP),STAT=iretalloc)  ! obsoul
    IF (iretalloc /= 0) CALL Abor1('** ERROR - BATOR : cannot allocate memory for ZENTSUP(:,:)')
    lexsup = .TRUE. 
    ZENTSUP(:,:) = RABSO
  ELSE IF (ilnsup /= 0) THEN
    ALLOCATE(ZENTSUP(INBOBS,IABS(ilnsup)),STAT=iretalloc)  ! obsoul
    IF (iretalloc /= 0) CALL Abor1('** ERROR - BATOR : cannot allocate memory for ZENTSUP(:,:)')
    lexsup = .TRUE. 
    ZENTSUP(:,:) = RABSO
  ENDIF
  ALLOCATE(ZWAGON(INBWTOT,ilw),STAT=iretalloc)  ! obsoul
  IF (iretalloc /= 0) CALL Abor1('** ERROR - BATOR : cannot allocate memory for ZWAGON(:,:)')
  ZWAGON(:,:) = RABSO
ENDIF

! 06 lecture  des donnees - reajustement INBOBS 
!----------------------------------------------
ALLOCATE(ITNBDATA(INBPOOL,JPNOTP,6),STAT=iretalloc)
IF (iretalloc /= 0) CALL Abor1('** ERROR - BATOR : cannot allocate memory for ITNBDATA(:,:,:)')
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
  ELSE IF (trim(TREF_FICOBS(numfic)%format) == 'NETCDF') THEN
    WRITE(BATOUT,203) 'NETCDF.'//TRIM(TREF_FICOBS(numfic)%nomfic), &
                     & TRIM(TREF_FICOBS(numfic)%type)
    CALL Bator_LecNetcdf(numfic,jobs,jw)
  ELSE
    WRITE (cl_error,FMT='("** ERROR - BATOR : unknown type ",A)') TRIM(TREF_FICOBS(numfic)%format)
    CALL Abor1(TRIM(cl_error))
  ENDIF
ENDDO 
INBOBS = jobs 
INBWTOT = jw

! 07 Mise en forme des donnees
!-----------------------------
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

#ifdef DEBUG
! Check data
  WRITE(BATOUT,*) 'ZENT :MAXVAL/LOC MINVAL/LOC MEANVAL'
  DO JI=1,SIZE(ZENT,1)
    DO JJ=1,SIZE(ZENT,2)
      ZMEANZENT=ZMEANZENT+ZENT(JI,JJ)
    ENDDO
  ENDDO
  ZMEANZENT=ZMEANZENT/REAL(SIZE(ZENT,1)*SIZE(ZENT,2))
  WRITE(BATOUT,*) MAXVAL(ZENT),MAXLOC(ZENT),MINVAL(ZENT),MINLOC(ZENT),ZMEANZENT
  WRITE(BATOUT,*) 'ZWAGON :MAXVAL/LOC MINVAL/LOC MEANVAL'
  DO JI=1,SIZE(ZWAGON,1)
    DO JJ=1,SIZE(ZWAGON,2)
      ZMEANZWAGON=ZMEANZWAGON+ZWAGON(JI,JJ)
    ENDDO
  ENDDO
  ZMEANZWAGON=ZMEANZWAGON/REAL(SIZE(ZWAGON,1)*SIZE(ZWAGON,2))
  WRITE(BATOUT,*) MAXVAL(ZWAGON),MAXLOC(ZWAGON),MINVAL(ZWAGON),MINLOC(ZWAGON),ZMEANZWAGON
#endif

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
    CALL Abor1('** ERROR - BATOR : nbobstot <= 0')
  ENDIF
ENDIF

ALLOCATE(ITNBOPO(0:INBPOOL),STAT=iretalloc)
IF (iretalloc /= 0) CALL Abor1('** ERROR - BATOR : cannot allocate memory for ITNBOPO(:)')
ITNBOPO(:) = 0  ! nb d'obs par pool
IF (INBOBS > 0) THEN
  CALL bator_initgene
  CALL bator_saisieloco    ! -> zdataloc
  CALL bator_saisieddr(ITNBDATA)  ! -> itnbdata
  IF (myproc == 1) WRITE(BATOUT,205) nbobstot

! 08 lecture eventuelle radar_station (obsoul) / unicite
!-------------------------------------------------------
  IF(SUM(ITNBDATA(:,NRADAR,1)) > 0) CALL bator_saisieradsta
ENDIF

! 09 declaration pour odb et ouverture
!-------------------------------------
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

! 10 remplissage des tables
!--------------------------
DO jpool = 1, INBPOOL
  NUMPOOL = pool_list(myproc,jpool) + ipool0
  IF (ITNBOPO(jpool) == 0) THEN
    WRITE(BATOUT,804) NUMPOOL
    CYCLE
  ENDIF
  IF (mctx_debug_proc > 0) WRITE(BATOUT,*) ' **** Traitement du pool :',NUMPOOL,' ****'
  INBWAG = pool_balance_nwagons_odb(jpool)
  IF (INBWAG < 0 ) CALL Abor1('** ERROR - BATOR : nombre de wagon > 2147483647')
  ilzw = 3   ! dimensionnement du tableau de travail 
  IF (ITNBDATA(jpool,NSCATT,1) > 0) ilzw = MAX(ilzw,16)
  IF (ITNBDATA(jpool,NRADAR,1) > 0) ilzw = MAX(ilzw,9) ! Claudia from 8 to 9 to save azimuth  03/12/07
  ALLOCATE(ZDATAWAG(INBWAG,ilzw),STAT=iretalloc)
  IF (iretalloc /=0) CALL Abor1('** ERROR - BATOR : cannot allocate memory for ZDATAWAG(:,:)')
  IF(mctx_debug_proc > 0) WRITE(BATOUT,*) 'zdatawag ',SHAPE(ZDATAWAG(:,:))
  ZDATAWAG(:,:) = RABSO
  CALL bator_ecrloco(jpool,ITNBDATA(:,:,:))
  CALL bator_ecrbody(jpool)
  CALL bator_ecrerrstat(jpool) 
  CALL bator_ecrgene(jpool)  ! desc, ddrs
  DEALLOCATE (ZDATAWAG)
  cdname = '*'
  CALL swapoutdb(cdname,NUMPOOL,.TRUE.)
ENDDO
IF (INBOBS > 0) call pool_balance_free
WRITE(BATOUT,*)

! 11 fermeture base de donnees
!-----------------------------
CALL closedb(.TRUE.)
CALL MPL_END(ierr)

IF (lhook) CALL Dr_Hook('BATOR',1,zhook_handle)

! - 9 - formats
!---------------------------------
100 format(/,'****** Traitement initial ****** ')
201 format(/,'Traitement du fichier ',a17)
202 format(/,'Traitement du fichier ',a17,' - type :',a16)
203 format(/,'Traitement du fichier ',a17,' - type :',a16)
204 format(' INBOBS = ',i8,'  INBWAG = ',i12)
205 format(/,' Decompte global : nb obs = ',i8,/)
300 format(/,'****** Definition des tables ******',/,23('-')) 
804 format(/,'WARNING : bator - no data in pool ',i4,/)
805 format(/,'WARNING : bator - No data ',/)

END PROGRAM Bator
