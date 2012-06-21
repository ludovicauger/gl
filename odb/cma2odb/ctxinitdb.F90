SUBROUTINE ctxinitdb(cdname, cdretr, kversion, knmxupd)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE odbmp
USE yomdb
USE context, only : ctx, NMAXCTX, NMAXCTX_ALLOC, &
 & JPCASE_ROBHDR,  JPCASE_MOBHDR,  JPCASE_ROBODY, &
 & JPCASE_MOBODY,  JPCASE_SATHDR,  JPCASE_SATBODY, &
 & JPCASE_SATPRED, JPCASE_SATSLEV, JPCASE_SATMLEV, &
 & JPCASE_ROBSU,   JPCASE_MOBSU,   JPCASE_ROBDDR 
USE str, only : tolower, toupper
USE odbshared , only : maxvarlen
USE YOMCOCTP, only : NGTHRB, NGTHR1, NGTHR2, NSTRO3
USE YOMCOCTP, only : NSATEM, NSSMI, NSCATT, NSATOB
USE YOMCOCTP, only : NSTOVS, NSTMCD
USE yomct0, only : LSCREEN, NCONF
USE yomvar, only : NUPTRA, LTOVSCV
USE yomcma, only : NRESUPD
USE stackdb, only : init_stack, size_stack, push_stack, pop_stack, &
 & vecpush_stack 
USE YOMCT0B, ONLY : LECMWF

implicit none
INTERFACE
#include "append_num.h"
#include "abortdb.h"
END INTERFACE
character(len=*), intent(in) :: cdname, cdretr
INTEGER(KIND=JPIM), intent(in) :: kversion, knmxupd

TYPE nameid_t
SEQUENCE
CHARACTER(len=maxvarlen) :: name
INTEGER(KIND=JPIM)                :: id
INTEGER(KIND=JPIM)                :: version
character(len=maxvarlen) :: viewname
logical                  :: obsort_mask
END TYPE nameid_t

INTEGER(KIND=JPIM), parameter :: imult = 100

INTEGER(KIND=JPIM) :: idctx, j, jj, jjssa

TYPE(nameid_t) :: tables(28 + knmxupd)
logical :: LLretr
logical :: LLdbifs, LLtranslator, LLssa, LLdbifs_METEO
logical :: LLECMA, LLCCMA, LLECMASCR
logical :: LLminim, LLtraj

character(len=*), parameter ::    obsort_ = 'OBSORT_'
character(len=*), parameter ::    obsortca_ = 'OBSORTCA_'
character(len=4) ::  ssa_case(2)
character(len=5) ::  ssa_retr(2)
logical :: ssa_putdb(size(ssa_retr))
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "inumtdef.h"

IF (LHOOK) CALL DR_HOOK('CTXINITDB',0,ZHOOK_HANDLE)
LLCCMA    = (cdname == 'CCMA')
LLECMA    = (cdname == 'ECMA')
LLECMASCR = (cdname == 'ECMASCR')

if (.not. LLCCMA .and. &
   & .not. LLECMA .and. &
   & .not. LLECMASCR ) THEN 
  IF (LHOOK) CALL DR_HOOK('CTXINITDB',1,ZHOOK_HANDLE)
  return
ENDIF

LLretr = .FALSE.
if (len(cdretr) > 0) then
  LLretr = (cdretr(1:1) /= ' ')
endif

if (.not.allocated(ctx)) then
  CALL obsproc_init(0)
  call util_igetenv('ODB_MAXCTX', NMAXCTX, NMAXCTX_ALLOC)
  if (mod(NMAXCTX_ALLOC,2) == 0) NMAXCTX_ALLOC = NMAXCTX_ALLOC + 1
  allocate(ctx(NMAXCTX_ALLOC,inumt))
  do it=1,inumt
    do idctx=1,NMAXCTX_ALLOC
      ctx(idctx,it)%master       =  1
      ctx(idctx,it)%hashid       = -1
      ctx(idctx,it)%version      = -1
      ctx(idctx,it)%dbname       = ' '
      ctx(idctx,it)%retrieval    = ' '
      ctx(idctx,it)%PEvar        = ' '
      ctx(idctx,it)%activated    = .FALSE.
      ctx(idctx,it)%needs_poolmask = .FALSE.
      ctx(idctx,it)%poolno       = -1
      ctx(idctx,it)%replicate_PE =  0
      ctx(idctx,it)%numview      =  0
      nullify(ctx(idctx,it)%view)
    enddo
  enddo
  NMAXCTX = 0
endif

tables( 1) = nameid_t('SAT', JPCASE_SATHDR, 0, 'sat', .TRUE.)

tables( 2) = nameid_t('HDR', JPCASE_ROBHDR, 0, 'hdr', .TRUE.)

tables( 3) = nameid_t('BODY', JPCASE_ROBODY, 0, 'body', .TRUE.)

tables( 4) = nameid_t('ERRSTAT', JPCASE_ROBODY, 0, 'errstat', .TRUE.)

tables( 5) = nameid_t('SATHDR', JPCASE_SATHDR, NGTHRB*IMULT + NSATEM, 'atovs', .TRUE.)

tables( 6) = nameid_t('SATHDR', JPCASE_SATHDR, NSTRO3*IMULT + NSATEM, 'reo3', .TRUE.)

tables( 7) = nameid_t('SATHDR', JPCASE_SATHDR, NGTHR1*IMULT + NSATEM, 'rtovs', .TRUE.)
!-- Note: NGTHR2 will be shuffled implicitly via NGTHR1
tables( 8) = nameid_t('SATHDR', JPCASE_SATHDR, NGTHR2*IMULT + NSATEM, 'rtovs', .FALSE.)

tables( 9) = nameid_t('SATHDR', JPCASE_SATHDR,      0*IMULT + NSATOB, 'satob', .TRUE.)

tables(10) = nameid_t('SATHDR', JPCASE_SATHDR,      0*IMULT + NSCATT, 'scatt', .TRUE.)

tables(11) = nameid_t('SATHDR', JPCASE_SATHDR,  NSSMI*IMULT + NSATEM, 'ssmi', .TRUE.)

tables(12) = nameid_t('SATHDR', JPCASE_SATHDR, NSTOVS*IMULT + NSATEM, 'satem', .TRUE.)
!-- Note: NSTMCD will be shuffled implicitly via NSTOVS
tables(13) = nameid_t('SATHDR', JPCASE_SATHDR, NSTMCD*IMULT + NSATEM, 'satem', .FALSE.)

tables(14) = nameid_t('SATBODY', JPCASE_SATBODY, NGTHR1*IMULT + NSATEM, 'rtovs_body', .TRUE.)
!-- Note: NGTHR2 will be shuffled implicitly via NGTHR1
tables(15) = nameid_t('SATBODY', JPCASE_SATBODY, NGTHR2*IMULT + NSATEM, 'rtovs_body', .FALSE.)

tables(16) = nameid_t('SATBODY', JPCASE_SATBODY,      0*IMULT + NSCATT, 'scatt_body', .TRUE.)

tables(17) = nameid_t('SATBODY', JPCASE_SATBODY,  NSSMI*IMULT + NSATEM, 'ssmi_body', .TRUE.)

tables(18) = nameid_t('SATPRED', JPCASE_SATPRED, NGTHRB*IMULT + NSATEM, 'atovs_pred', .TRUE.)

tables(19) = nameid_t('SATPRED', JPCASE_SATPRED, NGTHR1*IMULT + NSATEM, 'rtovs_pred', .TRUE.)
!-- Note: NGTHR2 will be shuffled implicitly via NGTHR1
tables(20) = nameid_t('SATPRED', JPCASE_SATPRED, NGTHR2*IMULT + NSATEM, 'rtovs_pred', .FALSE.)

tables(21) = nameid_t('SATSLEV', JPCASE_SATSLEV, NGTHR1*IMULT + NSATEM, 'rtovs_slev', .TRUE.)
!-- Note: NGTHR2 will be shuffled implicitly via NGTHR1
tables(22) = nameid_t('SATSLEV', JPCASE_SATSLEV, NGTHR2*IMULT + NSATEM, 'rtovs_slev', .FALSE.)

tables(23) = nameid_t('SATSLEV', JPCASE_SATSLEV,  NSSMI*IMULT + NSATEM, 'ssmi_slev', .TRUE.)

tables(24) = nameid_t('SATMLEV', JPCASE_SATMLEV, NGTHR1*IMULT + NSATEM, 'rtovs_mlev', .TRUE.)
!-- Note: NGTHR2 will be shuffled implicitly via NGTHR1
tables(25) = nameid_t('SATMLEV', JPCASE_SATMLEV, NGTHR2*IMULT + NSATEM, 'rtovs_mlev', .FALSE.)

tables(26) = nameid_t('SATMLEV', JPCASE_SATMLEV,  NSSMI*IMULT + NSATEM, 'ssmi_mlev', .TRUE.)

tables(27) = nameid_t('INDEX' , JPCASE_MOBHDR ,  0, 'index', .TRUE.) ! Never executed ? Please check this

tables(28) = nameid_t('DDRS'  , JPCASE_ROBDDR ,  0, 'ddrs', .TRUE.)  ! Never executed ? Please check this

jj = 0
do j=size(tables)-knmxupd+1, size(tables)
  jj = jj + 1
  tables(j) = nameid_t(' ', JPCASE_ROBODY, 0, ' ', .TRUE.)
  CALL append_num(tables(j)%name, 'UPDATE_', jj)
  CALL append_num(tables(j)%viewname, 'update_', jj)
enddo

if (ODBMP_myproc == 1) then
  write(0,*) ODBMP_myproc,' : "'//trim(cdname)//'" : '//&
   & 'LSCREEN, LTOVSCV, NUPTRA, NRESUPD, NCONF, $nmxupd=',&
   & LSCREEN, LTOVSCV, NUPTRA, NRESUPD, NCONF, knmxupd 
endif

LLminim = (NCONF == 131)
LLtraj  = (NCONF ==   1)


!== Initialize retrievals i.e. map them to view(s)


LLtranslator = (NUPTRA == -9999) ! Set to this number in odbtools.F90 to indicate a kind of translator
LLssa        = (NUPTRA == -8888) ! Set to this number in control_ssa.F90 of SSA-vob to indicated SSA
LLssa        = (LLssa .and. (LLECMA .or. LLECMASCR))
LLdbifs = ((LLCCMA .or. LLECMA) .and. .not. LLtranslator .and. .not. LLssa)
LLdbifs_METEO = (.not.LECMWF .and. LLdbifs) ! IFS/ARPEGE canari

if (LLretr) then
!== Delayed retrieval initializations due to fact that
!   NCONF, NUPTRA & NRESUPD were not up to date when all other retrieval
!   were initialized

  CALL delayed_init()
  goto 9999
endif

!== SSA-retrievals

if (LLssa) then
  ssa_case(1) = 'snow'
  ssa_case(2) = '2m  '

  ssa_retr(1) = 'SSA'   ; ssa_putdb(1) = .FALSE.
!=== New on 16/05/2002: The long awaited surface analysis (snow, t2m, rh2m) feedback data gathering
  ssa_retr(2) = 'SSAFB' ; ssa_putdb(2) = .TRUE.

  do jjssa=1,size(ssa_retr)
    do j=1,size(ssa_case)
      CALL next_context(trim(ssa_retr(jjssa)), version=j, nviews=4) ! SSA-analysis
      do it=1,inumt
        ctx(idctx,it)%view(1)%name = 'ssa_robhdr_'//ssa_case(j)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

        ctx(idctx,it)%view(2)%name = 'ssa_mobhdr_'//ssa_case(j)
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
        ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
        ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

        ctx(idctx,it)%view(3)%name = 'ssa_robody_'//ssa_case(j)
        ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

        ctx(idctx,it)%view(4)%name = 'ssa_mobody_'//ssa_case(j)
        ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
        ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3

        ctx(idctx,it)%view(1:4)%putdb = ssa_putdb(jjssa)
      enddo ! do it=1,inumt
    enddo ! do j=1,size(ssa_case)
  enddo ! do jjssa=1,size(ssa_retr)
endif

!== Retrieval "SETTC"

if (LLdbifs) then
  CALL next_context('SETTC', version=0, nviews=4)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'robhdr_tc'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

    ctx(idctx,it)%view(2)%name = 'mobhdr_tc'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
    ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

    ctx(idctx,it)%view(3)%name = 'robody_tc'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

    ctx(idctx,it)%view(4)%name = 'mobody_tc'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3

    ctx(idctx,it)%view(1:4)%putdb = .FALSE.
  enddo
endif

!== Retrieval "MKGLOBSTAB"

if (LLdbifs) then
  CALL next_context('MKGLOBSTAB', nviews=2)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'mkglobstab'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(2)%name = 'mkglobstab_atovs'
    ctx(idctx,it)%view(2)%ncase = JPCASE_SATPRED
    ctx(idctx,it)%view(1:2)%putdb = .FALSE.
  enddo
endif

!== Retrieval "ECSET"

if (LLdbifs) then
  CALL next_context('ECSET')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'ecset'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo
endif

!== Retrieval "OBATABS"

if (LLdbifs) then
  CALL next_context('OBATABS', version=0)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'obatabs_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo
endif

!== Special METEO_FRANCE

if (LLdbifs_METEO) then

  CALL next_context('MANDALAY', version=0, nviews=4)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'manda_gene_hdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(2)%name = 'manda_gene_hdr'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.
    ctx(idctx,it)%view(2)%shared_index = 1
    ctx(idctx,it)%view(2)%mlnkh2b = 4

    ctx(idctx,it)%view(3)%name = 'manda_gene_body'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY
    ctx(idctx,it)%view(4)%name = 'manda_gene_body'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(4)%shared_index =3       ! ..., but use/share data from view#3
  enddo

  CALL next_context('SMALL',version=0)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'small'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo

  CALL next_context('EXTRTOVS', version=0, nviews=4)  ! French O/I only
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'extrtovs_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(2)%name = 'extrtovs_mobhdr'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
    ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists
  
    ctx(idctx,it)%view(3)%name = 'extrtovs_robody'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY
    ctx(idctx,it)%view(4)%name = 'extrtovs_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(4)%shared_index =3       ! ..., but use/share data from view#3
  enddo

  CALL next_context('MONITOR',version=0,nviews=5)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'moni_loco'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(2)%name = 'moni_mobhdr'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
    ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists
  
    ctx(idctx,it)%view(3)%name = 'moni_wagon'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY
    ctx(idctx,it)%view(4)%name = 'moni_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3

    ctx(idctx,it)%view(5)%name = 'moni_loco_rad'
    ctx(idctx,it)%view(5)%ncase = JPCASE_SATHDR
  enddo

  CALL next_context('CYCLE_BIASPREP', version=0, nviews=6)  ! French O/I only
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'cycle_biasprep_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(2)%name = 'cycle_biasprep_mobhdr'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
    ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists
  
    ctx(idctx,it)%view(3)%name = 'cycle_biasprep_robody'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY
    ctx(idctx,it)%view(4)%name = 'cycle_biasprep_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(4)%shared_index =3       ! ..., but use/share data from view#3
  
    ctx(idctx,it)%view(5)%name = 'cycle_biasprep_sathdr'
    ctx(idctx,it)%view(5)%ncase = JPCASE_SATHDR
    ctx(idctx,it)%view(6)%name = 'cycle_biasprep_satpred'
    ctx(idctx,it)%view(6)%ncase = JPCASE_SATPRED
  enddo

endif  ! fin special METEO_FRANCE

!== Retrieval "CAEXCO"

if (LLdbifs_METEO) then
  CALL next_context('CAEXCO')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'caexco'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo
endif

!== Retrieval "CAMELO"

if (LLdbifs_METEO) then
  CALL next_context('CAMELO', version=0, nviews=4)   ! French O/I only
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'camelo_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

    ctx(idctx,it)%view(2)%name = 'camelo_mobhdr'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.
    ctx(idctx,it)%view(2)%shared_index = 1
    ctx(idctx,it)%view(2)%mlnkh2b = 4

    ctx(idctx,it)%view(3)%name = 'camelo_robody'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

    ctx(idctx,it)%view(4)%name = 'camelo_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.
    ctx(idctx,it)%view(4)%shared_index = 3
  enddo
endif

!== Retrieval "CASTOR"

if (LLdbifs_METEO) then
  CALL next_context('CASTOR')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'castor'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo
endif

!== Retrieval "HRETR" for CANARI (separated from other parts for simplicity)

if (LLdbifs_METEO) then
  CALL next_context('HRETR_CA', version=0, nviews=4)   ! French O/I only
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'robhdr_screen'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

    ctx(idctx,it)%view(2)%name = 'mobhdr_screen'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.
    ctx(idctx,it)%view(2)%shared_index = 1
    ctx(idctx,it)%view(2)%mlnkh2b = 4

    ctx(idctx,it)%view(3)%name = 'hretr_canari_robody'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

    ctx(idctx,it)%view(4)%name = 'hretr_canari_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.
    ctx(idctx,it)%view(4)%shared_index = 3
  enddo
endif

!== Retrieval "HOP" for CANARI (separated from other parts for simplicity)

if (LLdbifs_METEO) then
  CALL next_context('HOP_CA', version=0, nviews=4)   ! French O/I only
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'hop_canari_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

    ctx(idctx,it)%view(2)%name = 'hop_canari_mobhdr'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.
    ctx(idctx,it)%view(2)%shared_index = 1
    ctx(idctx,it)%view(2)%mlnkh2b = 4

    ctx(idctx,it)%view(3)%name = 'hop_canari_robody'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

    ctx(idctx,it)%view(4)%name = 'hop_canari_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.
    ctx(idctx,it)%view(4)%shared_index = 3
  enddo
endif

!== Retrieval "CANCER"

if (LLdbifs_METEO) then
  CALL next_context('CANCER', version=0, nviews=4)   ! French O/I only
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'cancer_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

    ctx(idctx,it)%view(2)%name = 'cancer_mobhdr'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.
    ctx(idctx,it)%view(2)%shared_index = 1
    ctx(idctx,it)%view(2)%mlnkh2b = 4

    ctx(idctx,it)%view(3)%name = 'cancer_robody'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

    ctx(idctx,it)%view(4)%name = 'cancer_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.
    ctx(idctx,it)%view(4)%shared_index = 3
  enddo
endif

!== Retrieval "CAIFC1"

if (LLdbifs_METEO) then
  CALL next_context('CAIFC1', version=0, nviews=2)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'caifc1'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2

    ctx(idctx,it)%view(2)%name = 'caifc1'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo
endif

!== Retrieval "CAVISO"

if (LLdbifs_METEO) then
  CALL next_context('CAVISO', version=0, nviews=4)   ! French O/I only
  do it=1,inumt  
    ctx(idctx,it)%view(1)%name = 'caviso_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

    ctx(idctx,it)%view(2)%name = 'caviso_mobhdr'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.
    ctx(idctx,it)%view(2)%shared_index = 1
    ctx(idctx,it)%view(2)%mlnkh2b = 4

    ctx(idctx,it)%view(3)%name = 'caviso_robody'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

    ctx(idctx,it)%view(4)%name = 'caviso_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.
    ctx(idctx,it)%view(4)%shared_index = 3
  enddo
endif

!== Retrieval "CANTIK"

if (LLdbifs_METEO) then
  CALL next_context('CANTIK', version=0, nviews=4)   ! French O/I only
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'cantik_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

    ctx(idctx,it)%view(2)%name = 'cantik_mobhdr'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.
    ctx(idctx,it)%view(2)%shared_index = 1
    ctx(idctx,it)%view(2)%mlnkh2b = 4

    ctx(idctx,it)%view(3)%name = 'cantik_robody'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

    ctx(idctx,it)%view(4)%name = 'cantik_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.
    ctx(idctx,it)%view(4)%shared_index = 3
  enddo
endif

!== Retrieval "CANACO"

if (LLdbifs_METEO) then
  do j=0,1
    CALL next_context('CANACO', version=j, nviews=4)   ! French O/I quality control only
    do it=1,inumt
      ctx(idctx,it)%replicate_PE = -1
      ctx(idctx,it)%view(1)%name = 'canaco_robhdr'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

      ctx(idctx,it)%view(2)%name = 'canaco_mobhdr'
      ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
      ctx(idctx,it)%view(2)%execute = .FALSE.
      ctx(idctx,it)%view(2)%shared_index = 1
      ctx(idctx,it)%view(2)%mlnkh2b = 4

      ctx(idctx,it)%view(3)%name = 'canaco_robody'
      ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

      ctx(idctx,it)%view(4)%name = 'canaco_mobody'
      ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
      ctx(idctx,it)%view(4)%execute = .FALSE.
      ctx(idctx,it)%view(4)%shared_index = 3

      if (j==0) ctx(idctx,it)%view(1:4)%putdb = .FALSE.
    enddo
  enddo
endif

!== Retrieval "CAVODK"

if (LLdbifs_METEO) then
  do j=0,1
    CALL next_context('CAVODK', version=j, nviews=4)   ! French O/I quality control only
    do it=1,inumt
      ctx(idctx,it)%view(1)%name = 'cavodk_robhdr'          !  base updating
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

      ctx(idctx,it)%view(2)%name = 'cavodk_mobhdr'
      ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
      ctx(idctx,it)%view(2)%execute = .FALSE.
      ctx(idctx,it)%view(2)%shared_index = 1
      ctx(idctx,it)%view(2)%mlnkh2b = 4

      ctx(idctx,it)%view(3)%name = 'cavodk_robody'
      ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

      ctx(idctx,it)%view(4)%name = 'cavodk_mobody'
      ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
      ctx(idctx,it)%view(4)%execute = .FALSE.
      ctx(idctx,it)%view(4)%shared_index = 3

      if (j==0) ctx(idctx,it)%view(1:4)%putdb = .FALSE.
    enddo
  enddo
endif

!== Retrieval "CARCFO"

if (LLdbifs_METEO) then
  CALL next_context('CARCFO', version=0, nviews=2)   ! French O/I only
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'carcfo'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY

    ctx(idctx,it)%view(2)%name = 'carcfo_mobody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(2)%execute = .FALSE.
    ctx(idctx,it)%view(2)%shared_index = 1
  enddo
endif

!== Retrieval "OBS_BOXES"

if (LLdbifs) then
  CALL next_context('OBS_BOXES')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'obs_boxes'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo
endif

!== Retrieval "SUOBSADDR"

if (LLdbifs) then
  CALL next_context('SUOBSADDR')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'suobsaddr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBSU
  enddo
endif

!== Retrieval "OBSHOR"

if (LLdbifs) then
  CALL next_context('OBSHOR')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'obshor'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo
endif

!== Retrieval "GETSATID" and "GETSATOBID"

if (LLdbifs) then
  CALL next_context('GETSATID')
  do it=1,inumt
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'getsatid'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('GETSATOBID')
  do it=1,inumt
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'getsatobid'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo
endif

!== Retrieval "SUOBAREA" and "SUOBAREA_SAT" and "SUOBAREA_SATOB"

if (LLdbifs) then
  CALL next_context('SUOBAREA')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'suobarea'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo

  CALL next_context('SUOBAREA_SAT')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'suobarea_sat'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo

  CALL next_context('SUOBAREA_SATOB')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'suobarea_satob'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo
endif
   
!== Retrieval "DDRS" : two versions

if (LLdbifs .or. LLssa) then
  CALL next_context('DDRS', version=0) ! for READOBA
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'ddrdata'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBDDR
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('DDRS', version=1) ! for WRITEOBA
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'ddrdata'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBDDR
  enddo
endif

!== Retrieval "PRTGOM"

if (LLdbifs) then
  CALL next_context('PRTGOM')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'prtgom'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo
endif

!== Obtaining poolmask

if (LLdbifs) then
  do j=1,2
    CALL next_context('POOLMASK', version=j)
    do it=1,inumt
      CALL append_num(ctx(idctx,it)%view(1)%name, 'poolmask_', j)
      ctx(idctx,it)%view(1)%ncase = JPCASE_MOBSU
      ctx(idctx,it)%view(1)%putdb = .FALSE.
    enddo
  enddo
endif

!== Poolmask-filling & subsequent @desc-update

if (LLtranslator) then
  CALL next_context('GATHER4POOLMASK', nviews=2)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'gather4poolmask'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(1)%putdb = .FALSE.

    ctx(idctx,it)%view(2)%name = 'gather4poolmask_counts'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(2)%putdb = .FALSE.
  enddo

  CALL next_context('UPDATE_DESC', version=1)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'update_desc_1'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBSU
  enddo
endif

!== Get timeslots (from 'tslot@index') for constructing timeslot_index-table from scratch

if (LLtranslator) then
  CALL next_context('TSLOT')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'tslot'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo
endif

!== Reproducible sequence numbers

if (LLtranslator .and. (LLECMA .or. LLECMASCR)) then
  do j=1,3
    CALL next_context('REPROD_SEQNO', version=j)
    do it=1,inumt
      ctx(idctx,it)%replicate_PE = -1
      CALL append_num(ctx(idctx,it)%view(1)%name, 'reprod_seqno_', j);
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    enddo
  enddo
endif

!== Date and time

if (LLtranslator) then
  CALL next_context('DATE_AND_TIME')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'date_time'
    CALL tolower(ctx(idctx,it)%view(1)%name)
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo
endif

!== 'UPDATE_DDRS' view (only CCMA & ECMA involved)

if (LLtranslator .and. (LLCCMA .or. LLECMA)) then
  CALL next_context('UPDATE_DDRS')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'update_ddrs'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo
endif

!== 'MATCHUP' related views (only CCMA & ECMA involved)

if (LLtranslator .and. LLCCMA) then
  CALL next_context('MATCHUP_SENSORLIST')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'matchup_sensorlist'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBSU
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('MATCHUP_HDR')
  do it=1,inumt
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = 'matchup_hdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('MATCHUP_BODY')
  do it=1,inumt
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = 'matchup_body'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('MATCHUP_SAT', version=NGTHRB*imult + NSATEM)
  do it=1,inumt
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = 'matchup_atovs_pred'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('MATCHUP_SAT', version=NGTHR1*imult + NSATEM)
  do it=1,inumt
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = 'matchup_rtovs_pred'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  do j=1,knmxupd
    CALL next_context('MATCHUP_UPDATE', version=j)
    do it=1,inumt
      ctx(idctx,it)%PEvar = '$pe'
      CALL append_num(ctx(idctx,it)%view(1)%name, 'matchup_update_', j)
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
      ctx(idctx,it)%view(1)%putdb = .FALSE.
    enddo
  enddo

ELSEIF (LLtranslator .and. LLECMA) then
  CALL next_context('MATCHUP_HDR')
  do it=1,inumt
!!    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = 'matchup_hdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBHDR
  enddo

  CALL next_context('MATCHUP_BODY')
  do it=1,inumt
!!    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = 'matchup_body'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
  enddo

  CALL next_context('MATCHUP_SAT', version=NGTHRB*imult + NSATEM)
  do it=1,inumt
!!    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = 'matchup_atovs_pred'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo

  CALL next_context('MATCHUP_SAT', version=NGTHR1*imult + NSATEM)
  do it=1,inumt
!!    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = 'matchup_rtovs_pred'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo

  do j=1,knmxupd
    CALL next_context('MATCHUP_UPDATE', version=j)
    do it=1,inumt
!!      ctx(idctx,it)%PEvar = '$pe'
      CALL append_num(ctx(idctx,it)%view(1)%name, 'matchup_update_', j)
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
    enddo
  enddo

endif

!== ECMASCR -> ECMA with BUFR-data presence
!== ECMA    -> ECMA with BUFR-data presence
if (LLtranslator .and. (LLECMASCR .or. LLECMA)) then
  j = 0
  CALL next_context('BUFRDATA_PRESENCE', version=j)
  do it=1,inumt
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'bufrdata_presence'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo 

  j = 1
  CALL next_context('UPDATE_HDR', version=j)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'update_hdr_1'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBHDR
  enddo

  j = 0
  CALL next_context('CHECK_LINKSDB', version=j)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'check_linksdb'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo
endif

if (LLtranslator .and. LLECMA) then
  j = 2
  CALL next_context('UPDATE_HDR', version=j)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'update_hdr_2'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo
endif

if (LLtranslator .and. (LLECMA .or. LLECMASCR)) then
  j = 1
  CALL next_context('SATLINKS', version=j)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'update_links_atovs'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBSU
  enddo

  j = 2
  CALL next_context('SATLINKS', version=j)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'update_links_ssmi'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBSU
  enddo

  j = 3
  CALL next_context('SATLINKS', version=j)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'update_links_rtovs'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBSU
  enddo
endif

!== Discard (intermediate) departures (for the moment only for ECMA)

if (LLtranslator .and. LLECMA) then
  do j=1,knmxupd
    CALL next_context('DISCARD_DEP', version=j)
    do it=1,inumt
      CALL append_num(ctx(idctx,it)%view(1)%name, 'discard_dep_', j)
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
    enddo
  enddo
endif

!== 'OBSORT' related views (only ECMA & ECMASCR involved)

if (LLtranslator .and. (LLECMA .or. LLECMASCR)) then
  CALL next_context('OBSORT', version=0, nviews=2)
  do it=1,inumt
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'robhdr_obsort'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(2)%name = 'mobhdr_obsort'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%nghost = 2 ! Two ghost columns for integer (lat,lon) in OBSORT-routines
  enddo
endif

!== "OBSORT_" -retrievals (only ECMA & ECMASCR involved)

if (LLtranslator .and. (LLECMA .or. LLECMASCR)) then
  do j=1,size(tables)
    if (.not.tables(j)%obsort_mask) cycle
    if (tables(j)%name == 'HDR') then
      CALL next_context(obsort_//trim(tables(j)%name), version=tables(j)%version, nviews=2)
      do it=1,inumt
        ctx(idctx,it)%PEvar     = '$pe'
        ctx(idctx,it)%view(1)%name  = 'obsort_hdr'
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
        ctx(idctx,it)%view(2)%name  = 'obsort_hdr2body'
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBSU
        ctx(idctx,it)%view(1:2)%putdb = .FALSE.
      enddo
    ELSEIF (tables(j)%name == 'DDRS') then
      CALL next_context(obsort_//trim(tables(j)%name), version=tables(j)%version)
      do it=1,inumt
        ctx(idctx,it)%replicate_PE = -1
        ctx(idctx,it)%view(1)%name = obsort_//trim(tables(j)%viewname)
        CALL tolower(ctx(idctx,it)%view(1)%name)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBDDR
        ctx(idctx,it)%view(1)%putdb = .FALSE.
      enddo
    else
      CALL next_context(obsort_//trim(tables(j)%name), version=tables(j)%version)
      do it=1,inumt
        ctx(idctx,it)%PEvar     = '$pe'
        ctx(idctx,it)%view(1)%name = obsort_//trim(tables(j)%viewname)
        CALL tolower(ctx(idctx,it)%view(1)%name)
        ctx(idctx,it)%view(1)%ncase  = JPCASE_ROBSU
        ctx(idctx,it)%view(1)%putdb = .FALSE.
      enddo
    endif
  enddo
endif

!== 'OBSORT' CANARI related views (only ECMA & ECMASCR involved)

if (LLtranslator .and. (LLECMA .or. LLECMASCR) .and. (.not.LECMWF)) then
  CALL next_context('OBSORT',version=1, nviews=2)
  do it=1,inumt
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'robhdrca_obsort'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(2)%name = 'mobhdrca_obsort'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%nghost = 2 ! Two ghost columns for integer (lat,lon) in OBSORT-routines
  enddo
endif

!== "OBSORTCA_" -retrievals (only ECMA & ECMASCR involved)

if (LLtranslator .and. (LLECMA .or. LLECMASCR) .and. (.not.LECMWF)) then
  do j=1,size(tables)
    if (.not.tables(j)%obsort_mask) cycle
    if (tables(j)%name == 'HDR') then
      CALL next_context(obsortca_//tables(j)%name, version=tables(j)%version, nviews=2)
      do it=1,inumt
        ctx(idctx,it)%PEvar     = '$pe'
        ctx(idctx,it)%view(1)%name  = 'obsortca_hdr'
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
        ctx(idctx,it)%view(2)%name  = 'obsortca_hdr2body'
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBSU
        ctx(idctx,it)%view(1:2)%putdb = .FALSE.
      enddo
    ELSEIF (tables(j)%name == 'DDRS') then
      CALL next_context(obsortca_//tables(j)%name, version=tables(j)%version)
      do it=1,inumt
        ctx(idctx,it)%replicate_PE = -1
        ctx(idctx,it)%view(1)%name = obsort_//tables(j)%viewname
        CALL tolower(ctx(idctx,it)%view(1)%name)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBDDR
        ctx(idctx,it)%view(1)%putdb = .FALSE.
      enddo
    else
      if (tables(j)%version /= 0) cycle
      CALL next_context(obsortca_//tables(j)%name, version=tables(j)%version)
      do it=1,inumt
        ctx(idctx,it)%PEvar     = '$pe'
        ctx(idctx,it)%view(1)%name = obsortca_//tables(j)%viewname
        CALL tolower(ctx(idctx,it)%view(1)%name)
        ctx(idctx,it)%view(1)%ncase  = JPCASE_ROBSU
        ctx(idctx,it)%view(1)%putdb = .FALSE.
      enddo
    endif
  enddo
endif

!== Retrieval "FLAGO"

if ((LLdbifs).and.(.not.LECMWF)) then
  CALL next_context('FLAGO', version=0, nviews=2)  ! French O/I only
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'flago_mobhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where MOBODY exists

    ctx(idctx,it)%view(2)%name = 'flago_mobody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBODY
  enddo
endif

!== Retrieval "PRTDPST"

if ((LLdbifs).and.(.not.LECMWF)) then
  CALL next_context('PRTDPST', version=0, nviews=4)  ! French O/I only
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'prtdpst_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

    ctx(idctx,it)%view(2)%name = 'prtdpst_mobhdr'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
    ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

    ctx(idctx,it)%view(3)%name = 'prtdpst_robody'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

    ctx(idctx,it)%view(4)%name = 'prtdpst_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(4)%shared_index =3       ! ..., but use/share data from view#3
  enddo
endif

9999 continue

IF (LHOOK) CALL DR_HOOK('CTXINITDB',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE init_views()
!-- Initialize the retrieval view elements into reasonable defaults
implicit none
INTEGER(KIND=JPIM) :: jj
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('INIT_VIEWS',0,ZHOOK_HANDLE)
do it=1,inumt
  allocate(ctx(idctx,it)%view(ctx(idctx,it)%numview))
  do jj=1,ctx(idctx,it)%numview
    ctx(idctx,it)%view(jj)%name = ' '
    ctx(idctx,it)%view(jj)%handle = 0
    ctx(idctx,it)%view(jj)%execute = .TRUE.
    ctx(idctx,it)%view(jj)%processed = .FALSE.
    ctx(idctx,it)%view(jj)%putdb = .TRUE.
    ctx(idctx,it)%view(jj)%swapout = .FALSE.
    ctx(idctx,it)%view(jj)%swapout_save = .TRUE.
    ctx(idctx,it)%view(jj)%get_count = 0
    ctx(idctx,it)%view(jj)%put_count = 0
    ctx(idctx,it)%view(jj)%shared_index = 0
    ctx(idctx,it)%view(jj)%shared_array = 0
    ctx(idctx,it)%view(jj)%mlnkh2b = 0
    ctx(idctx,it)%view(jj)%mlnkh2sat = 0
    ctx(idctx,it)%view(jj)%ncase = 0
    ctx(idctx,it)%view(jj)%nra = 0
    ctx(idctx,it)%view(jj)%nrows = 0
    ctx(idctx,it)%view(jj)%ncols = 0
    ctx(idctx,it)%view(jj)%nghost = 0
    ctx(idctx,it)%view(jj)%kset = MDIDB
    ctx(idctx,it)%view(jj)%tslot = MDIDB
    ctx(idctx,it)%view(jj)%obstype = MDIDB
    ctx(idctx,it)%view(jj)%codetype = MDIDB
    ctx(idctx,it)%view(jj)%sensor = MDIDB
    ctx(idctx,it)%view(jj)%hdr_min = MDIDB
    ctx(idctx,it)%view(jj)%hdr_max = MDIDB
    ctx(idctx,it)%view(jj)%all = MDIDB
    ctx(idctx,it)%view(jj)%cdate(:) =   '      -1'
    ctx(idctx,it)%view(jj)%ctime(:) = '        -1'
    nullify(ctx(idctx,it)%view(jj)%colput)
    nullify(ctx(idctx,it)%view(jj)%colget)
    nullify(ctx(idctx,it)%view(jj)%colnames)
    nullify(ctx(idctx,it)%view(jj)%mdbnames)
    nullify(ctx(idctx,it)%view(jj)%fetch_col)
    nullify(ctx(idctx,it)%view(jj)%update_col)
    ctx(idctx,it)%view(jj)%saveidx%npools = 0
    nullify(ctx(idctx,it)%view(jj)%saveidx%mypoolids)
    nullify(ctx(idctx,it)%view(jj)%saveidx%nrows)
    nullify(ctx(idctx,it)%view(jj)%saveidx%ncols)
    nullify(ctx(idctx,it)%view(jj)%saveidx%nstart_pos)
    nullify(ctx(idctx,it)%view(jj)%saveidx%indices)
  enddo
enddo
IF (LHOOK) CALL DR_HOOK('INIT_VIEWS',1,ZHOOK_HANDLE)
END SUBROUTINE init_views

SUBROUTINE next_context(retrieval, version, nviews)
implicit none
character(len=*), intent(in) :: retrieval
INTEGER(KIND=JPIM)       , intent(in), OPTIONAL :: version, nviews
INTEGER(KIND=JPIM) :: rc, iversion, icurctx
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('NEXT_CONTEXT',0,ZHOOK_HANDLE)
if (present(version)) then
  iversion = version
else
  iversion = 0
endif

!== remember the highest context used so far

idctx = NMAXCTX

!== check if context is already present

icurctx = 0
CALL ctxid(cdname, retrieval, iversion, icurctx, rc)
if (rc < 0 .OR. icurctx <= 0) then
  idctx = idctx + 1
else
  idctx = icurctx ! re-use
  IF (LHOOK) CALL DR_HOOK('NEXT_CONTEXT',1,ZHOOK_HANDLE)
  return
endif

if (idctx > NMAXCTX_ALLOC) then
  CALL abortdb('CTXINITDB', &
   & 'Context id out of bounds for retr="'//trim(retrieval)// &
   & '". Allocated NMAXCTX in retcode.', NMAXCTX_ALLOC) 
endif

!== Registration of the new context

CALL ctxreg(cdname, retrieval, iversion, idctx, rc)
if (rc < 0) then
  CALL abortdb('CTXINITDB', &
   & 'Registration failed for retr="'//trim(retrieval)//'"', rc) 
endif

do it=1,inumt
  ctx(idctx,it)%hashid = rc
  ctx(idctx,it)%version = iversion
  ctx(idctx,it)%dbname = cdname
  ctx(idctx,it)%retrieval = retrieval
  if (present(nviews)) then
    ctx(idctx,it)%numview = nviews
  else
    ctx(idctx,it)%numview = 1
  endif
  if (ctx(idctx,it)%numview > JPMAXSIMVIEWS) then
    CALL abortdb('CTXINITDB','Too many views for retrieval "'&
     & //trim(retrieval)//'". Current maximum in return code.',&
     & JPMAXSIMVIEWS) 
  endif
enddo

CALL init_views()

if (idctx > NMAXCTX) NMAXCTX = idctx
IF (LHOOK) CALL DR_HOOK('NEXT_CONTEXT',1,ZHOOK_HANDLE)

END SUBROUTINE next_context


SUBROUTINE delayed_init()

!-- We need this routine to handle retrievals that depend on NUPTRA or LSCREEN etc.
!   variables that were NOT initially set

implicit none
INTEGER(KIND=JPIM), save :: black_nviews(7)  = (/7,7,7,7,7,7,7/)
INTEGER(KIND=JPIM), save :: screen_nviews(3) = (/4,4,4/)
INTEGER(KIND=JPIM), save :: decis_nviews(4) = (/4,4,4,4/)
INTEGER(KIND=JPIM), save :: redun_nviews(7) = (/4,4,4,4,4,4,4/)
INTEGER(KIND=JPIM), save :: sufger_nviews(1) = (/4/)
INTEGER(KIND=JPIM), save :: thinn_nviews(7) = (/4,4,4,4,4,4,4/)
INTEGER(KIND=JPIM), save :: pre_thinn_nviews(7) = (/4,4,4,4,4,4,4/)
INTEGER(KIND=JPIM), save :: new_thinn_nviews(7) = (/2,2,2,2,2,2,2/)
INTEGER(KIND=JPIM), save :: post_thinn_nviews(7) = (/4,4,4,4,4,4,4/)
INTEGER(KIND=JPIM), save :: conventional_nviews(1) = (/4/)
INTEGER(KIND=JPIM), save :: satem_nviews(1) = (/5/)
INTEGER(KIND=JPIM), save :: satob_nviews(1) = (/5/)
INTEGER(KIND=JPIM), save :: ssmitrmm_nviews(1) = (/8/)
INTEGER(KIND=JPIM), save :: level1cgeos_nviews(1) = (/6/)
INTEGER(KIND=JPIM), save :: scat_nviews(1) = (/6/)
INTEGER(KIND=JPIM), save :: tovsrtovs_nviews(1) = (/9/)
INTEGER(KIND=JPIM), save :: ozone_nviews(1) = (/5/)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('DELAYED_INIT',0,ZHOOK_HANDLE)
if (ODBMP_myproc == 1) then
  write(0,*) ODBMP_myproc,': DELAYED_INIT() : "'//trim(cdretr)//'", version=',kversion
endif

if (cdretr == 'COMTC') then

!== Retrieval "COMTC"

  if (LLdbifs) then
    CALL next_context('COMTC', version=kversion, nviews=4)
    do it=1,inumt
      ctx(idctx,it)%view(1)%name = 'robhdr_tc'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

      ctx(idctx,it)%view(2)%name = 'mobhdr_tc'
      ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
      ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
      ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
      ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

      ctx(idctx,it)%view(1:2)%putdb = .FALSE.

      ctx(idctx,it)%view(3)%name = 'robody_tc'
      ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

      j = kversion
      ctx(idctx,it)%view(4)%name = 'mobody_tc'
      ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
      ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
      ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3

    enddo ! do it=1,inumt
  endif

ELSEIF (cdretr == 'HOP' .or. cdretr == 'HOPTL' .or. cdretr == 'HOPAD') then

  if (LLdbifs) then
    CALL next_context(cdretr, version=kversion, nviews=8) ! *** Note: kversion means NUPTRA
    do it=1,inumt
      if (LLECMA) ctx(idctx,it)%needs_poolmask = .TRUE.

      ctx(idctx,it)%view(1)%name = 'robhdr'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

      ctx(idctx,it)%view(2)%name = 'mobhdr'
      ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
      ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
      ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
      ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

      if (LLminim) then
        write(ctx(idctx,it)%view(3)%name,'(a)') 'robody'
      ELSEIF (LLtraj) then
        write(ctx(idctx,it)%view(3)%name,'(a)') 'robody_traj'
      else
        ctx(idctx,it)%view(3)%name = '?robody?'   ! Will cause a blow-up
      endif
      ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

      ctx(idctx,it)%view(4)%name = 'mobody'
      ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
      ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
      ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3

      ctx(idctx,it)%view(5)%name = 'sat_atovs'
      ctx(idctx,it)%view(6)%name = 'sat_rtovs'
      ctx(idctx,it)%view(7)%name = 'sat_rtovs_mlev'
      ctx(idctx,it)%view(5:6)%ncase = JPCASE_SATHDR
      ctx(idctx,it)%view(7)%ncase = JPCASE_SATMLEV
      ctx(idctx,it)%view(8)%name = 'sat_satob'
      ctx(idctx,it)%view(8)%ncase = JPCASE_SATHDR
      ctx(idctx,it)%view(8)%putdb = .FALSE.  
    
      ctx(idctx,it)%view(6)%mlnkh2sat = -7  ! MLNKH2SAT-creation: Refers to view#7, where SATMLEV exists

!-- Never update views #6 and #7
      ctx(idctx,it)%view(6:7)%putdb = .FALSE.
    enddo ! do it=1,inumt
  endif

ELSEIF (cdretr == 'HRETR') then

  if (LLdbifs) then
    CALL next_context(cdretr, version=kversion, nviews=13) ! *** Note: kversion means NUPTRA
    do it=1,inumt
      if (LLECMA) ctx(idctx,it)%needs_poolmask = .TRUE.

      ctx(idctx,it)%view(1)%name = 'robhdr_screen'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

      ctx(idctx,it)%view(2)%name = 'mobhdr_screen'
      ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
      ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
      ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
      ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

      ctx(idctx,it)%view(3)%name = 'robody_screen'
      ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

      ctx(idctx,it)%view(4)%name = 'mobody_screen'
      ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
      ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
      ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3

      ctx(idctx,it)%view(5)%name = 'sathdr_screen_atovs'
      ctx(idctx,it)%view(5)%ncase = JPCASE_SATHDR
      ctx(idctx,it)%view(6)%name = 'sathdr_screen_rtovs'
      ctx(idctx,it)%view(6)%ncase = JPCASE_SATHDR
      ctx(idctx,it)%view(7)%name = 'satbody_screen_rtovs'
      ctx(idctx,it)%view(7)%ncase = JPCASE_SATBODY
      ctx(idctx,it)%view(8)%name = 'satmlev_screen_rtovs'
      ctx(idctx,it)%view(8)%ncase = JPCASE_SATMLEV
      ctx(idctx,it)%view(9)%name = 'sathdr_screen_ssmi'
      ctx(idctx,it)%view(9)%ncase = JPCASE_SATHDR
      ctx(idctx,it)%view(10)%name = 'satbody_screen_ssmi'
      ctx(idctx,it)%view(10)%ncase = JPCASE_SATBODY
      ctx(idctx,it)%view(11)%name = 'satmlev_screen_ssmi'
      ctx(idctx,it)%view(11)%ncase = JPCASE_SATMLEV
      ctx(idctx,it)%view(12)%name = 'sathdr_screen_satob'
      ctx(idctx,it)%view(12)%ncase = JPCASE_SATHDR
      ctx(idctx,it)%view(13)%name = 'sathdr_screen_reo3'
      ctx(idctx,it)%view(13)%ncase = JPCASE_SATHDR
    
      ctx(idctx,it)%view(6)%mlnkh2sat = -8  ! MLNKH2SAT-creation: Refers to view#8, where SATMLEV exists
      ctx(idctx,it)%view(9)%mlnkh2sat = -11 ! MLNKH2SAT-creation: Refers to view#11, where SATMLEV exists

    enddo ! do it=1,inumt
  endif


ELSEIF (cdretr == 'BLACK') then

!== Retrievals for "BLACK" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(black_nviews)
      CALL next_context('BLACK', version=j, nviews=black_nviews(j))
      do it=1,inumt
        write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'black_robhdr_',j
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

        write(ctx(idctx,it)%view(2)%name,'(a,i1)') 'black_mobhdr_',j
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
        ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
        ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

        write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'black_robody_',j
        ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

        write(ctx(idctx,it)%view(4)%name,'(a,i1)') 'black_mobody_',j
        ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
        ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3

!       if (j == 1) then
        ctx(idctx,it)%view(5)%name = 'black_atovs'
        ctx(idctx,it)%view(6)%name = 'black_rtovs'
        ctx(idctx,it)%view(7)%name = 'black_satob'
        ctx(idctx,it)%view(5:7)%ncase = JPCASE_SATHDR
        ctx(idctx,it)%view(5:7)%putdb = .FALSE.
!       endif
      enddo !do it=1,inumt
    enddo
  endif

ELSEIF (cdretr == 'SCREEN') then

!== Retrievals for "SCREEN" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(screen_nviews)
      CALL next_context('SCREEN', version=j, nviews=screen_nviews(j))
      do it=1,inumt
        write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'screen_robhdr_',j
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

        write(ctx(idctx,it)%view(2)%name,'(a,i1)') 'screen_mobhdr_',j
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
        ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
        ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

        write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'screen_robody_',j
        ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

        write(ctx(idctx,it)%view(4)%name,'(a,i1)') 'screen_mobody_',j
        ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
        ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3
      enddo ! do it=1,inumt
    enddo
  endif

ELSEIF (cdretr == 'DECIS') then

!== Retrievals for "DECIS" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(decis_nviews)
      CALL next_context('DECIS', version=j, nviews=decis_nviews(j))
      do it=1,inumt
        if (j == 3) then
          ctx(idctx,it)%replicate_PE = -1
        endif
        write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'decis_robhdr_',j
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

        write(ctx(idctx,it)%view(2)%name,'(a,i1)') 'decis_mobhdr_',j
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
        ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
        ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

        write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'decis_robody_',j
        ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

        write(ctx(idctx,it)%view(4)%name,'(a,i1)') 'decis_mobody_',j
        ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
        ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3

      enddo ! do it=1,inumt
    enddo
  endif

ELSEIF (cdretr == 'REDUN') then

!== Retrievals for "REDUN" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(redun_nviews)
      CALL next_context('REDUN', version=j, nviews=redun_nviews(j))
      do it=1,inumt
        if (j == 1 .or. &
           & j == 3 .or. &
           & j == 4 .or. &
           & j == 5 .or. &
           & j == 6 .or. &
           & j == 7       ) then 
          ctx(idctx,it)%replicate_PE = -1
        endif
        write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'redun_robhdr_',j
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

        write(ctx(idctx,it)%view(2)%name,'(a,i1)') 'redun_mobhdr_',j
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
        ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
        ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

        write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'redun_robody_',j
        ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

        write(ctx(idctx,it)%view(4)%name,'(a,i1)') 'redun_mobody_',j
        ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
        ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3

      enddo ! do it=1,inumt
    enddo
  endif

ELSEIF (cdretr == 'SUFGER') then

!== Retrievals for "SUFGER" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(sufger_nviews)
      CALL next_context('SUFGER', version=j, nviews=sufger_nviews(j))
      do it=1,inumt
        write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'sufger_robhdr_',j
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

        write(ctx(idctx,it)%view(2)%name,'(a,i1)') 'sufger_mobhdr_',j
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
        ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
        ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

        write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'sufger_robody_',j
        ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

        write(ctx(idctx,it)%view(4)%name,'(a,i1)') 'sufger_mobody_',j
        ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
        ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3
      enddo ! do it=1,inumt
    enddo
  endif

ELSEIF (cdretr == 'THINN') then

!== Retrievals for "THINN" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(thinn_nviews)
      CALL next_context('THINN', version=j, nviews=thinn_nviews(j))
      do it=1,inumt
        ctx(idctx,it)%needs_poolmask = .TRUE.

        ctx(idctx,it)%replicate_PE = -1
        write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'thinn_robhdr_',j
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

        write(ctx(idctx,it)%view(2)%name,'(a,i1)') 'thinn_mobhdr_',j
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
        ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
        ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

        write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'thinn_robody_',j
        ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

        write(ctx(idctx,it)%view(4)%name,'(a,i1)') 'thinn_mobody_',j
        ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
        ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3
      enddo ! do it=1,inumt
    enddo
  endif

ELSEIF (cdretr == 'PRE_THINN') then

!== Retrievals for "PRE_THINN" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(pre_thinn_nviews)
      CALL next_context('PRE_THINN', version=j, nviews=pre_thinn_nviews(j))
      do it=1,inumt
        ctx(idctx,it)%needs_poolmask = .TRUE.

!       ctx(idctx,it)%replicate_PE = -1
        write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'pre_thinn_robhdr_',j
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

        write(ctx(idctx,it)%view(2)%name,'(a,i1)') 'pre_thinn_mobhdr_',j
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
        ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
        ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

        write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'pre_thinn_robody_',j
        ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

        write(ctx(idctx,it)%view(4)%name,'(a,i1)') 'pre_thinn_mobody_',j

        ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
        ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3
      enddo ! do it=1,inumt
    enddo
  endif

ELSEIF (cdretr == 'NEW_THINN') then

!== Retrievals for "NEW_THINN" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(new_thinn_nviews)
      CALL next_context('NEW_THINN', version=j, nviews=new_thinn_nviews(j))
      do it=1,inumt
        ctx(idctx,it)%needs_poolmask = .TRUE.

        ctx(idctx,it)%replicate_PE = -1
        write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'new_thinn_robhdr_',j
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

        write(ctx(idctx,it)%view(2)%name,'(a,i1)') 'new_thinn_mobhdr_',j
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
        ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
!       ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

!       write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'new_thinn_robody_',j
!       ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

!       write(ctx(idctx,it)%view(4)%name,'(a,i1)') 'new_thinn_mobody_',j
!       ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
!       ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
!       ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3
      enddo ! do it=1,inumt
    enddo
  endif

ELSEIF (cdretr == 'POST_THINN') then

!== Retrievals for "POST_THINN" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(post_thinn_nviews)
      CALL next_context('POST_THINN', version=j, nviews=post_thinn_nviews(j))
      do it=1,inumt
        ctx(idctx,it)%needs_poolmask = .TRUE.

!       ctx(idctx,it)%replicate_PE = -1
        write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'post_thinn_robhdr_',j
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

        write(ctx(idctx,it)%view(2)%name,'(a,i1)') 'post_thinn_mobhdr_',j
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
        ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
        ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

        write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'post_thinn_robody_',j
        ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

        write(ctx(idctx,it)%view(4)%name,'(a,i1)') 'post_thinn_mobody_',j
        ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
        ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3
      enddo ! do it=1,inumt
    enddo
  endif

ELSEIF (cdretr == 'REINI') then

  if (LSCREEN .and. LLECMA) then
    CALL next_context('REINI', nviews=2)
    do it=1,inumt
      ctx(idctx,it)%view(1)%name = 'reini_hdr'
      ctx(idctx,it)%view(1)%ncase = JPCASE_MOBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = 2 ! MLNKH2B-creation: Refers to view#2, where MOBODY exists

      ctx(idctx,it)%view(2)%name = 'reini_body'
      ctx(idctx,it)%view(2)%ncase = JPCASE_MOBODY
    enddo ! do it=1,inumt
  endif

ELSEIF (cdretr == 'UPDATE_DESC' .and. kversion == 2) then

!== Update modification times to @desc table upon CLOSEDB()-time

  CALL next_context('UPDATE_DESC', version=2)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'update_desc_2'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo

ELSEIF (cdretr == 'CONVENTIONAL') then

!== Retrievals for "CONVENTIONAL" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(conventional_nviews)
      CALL next_context('CONVENTIONAL', version=j, nviews=conventional_nviews(j))
      do it=1,inumt
        write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'conventional_robhdr_',j
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

        write(ctx(idctx,it)%view(2)%name,'(a,i1)') 'conventional_mobhdr_',j
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
        ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
        ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

        write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'conventional_robody_',j
        ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

        write(ctx(idctx,it)%view(4)%name,'(a,i1)') 'conventional_mobody_',j
        ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
        ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3
      enddo ! do it=1,inumt
    enddo
  endif

ELSEIF (cdretr == 'SATEM') then

!== Retrievals for "SATEM" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(satem_nviews)
      CALL next_context('SATEM', version=j, nviews=satem_nviews(j))
      do it=1,inumt
        write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'satem_robhdr_',j
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

        write(ctx(idctx,it)%view(2)%name,'(a,i1)') 'satem_mobhdr_',j
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
        ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
        ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

        write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'satem_robody_',j
        ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

        write(ctx(idctx,it)%view(4)%name,'(a,i1)') 'satem_mobody_',j
        ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
        ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3

        ctx(idctx,it)%view(5)%name = 'sathdr_satem'
        ctx(idctx,it)%view(5)%ncase = JPCASE_SATHDR
      enddo ! do it=1,inumt
    enddo
  endif

ELSEIF (cdretr == 'SATOB') then

!== Retrievals for "SATOB" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(satob_nviews)
      CALL next_context('SATOB', version=j, nviews=satob_nviews(j))
      do it=1,inumt
        write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'satob_robhdr_',j
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

        write(ctx(idctx,it)%view(2)%name,'(a,i1)') 'satob_mobhdr_',j
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
        ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
        ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

        write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'satob_robody_',j
        ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

        write(ctx(idctx,it)%view(4)%name,'(a,i1)') 'satob_mobody_',j
        ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
        ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3

        ctx(idctx,it)%view(5)%name = 'sathdr_satob'
        ctx(idctx,it)%view(5)%ncase = JPCASE_SATHDR
      enddo ! do it=1,inumt
    enddo
  endif

ELSEIF (cdretr == 'SSMITRMM') then

!== Retrievals for "SSMITRMM" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(ssmitrmm_nviews)
      CALL next_context('SSMITRMM', version=j, nviews=ssmitrmm_nviews(j))
      do it=1,inumt
        write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'ssmitrmm_robhdr_',j
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

        write(ctx(idctx,it)%view(2)%name,'(a,i1)') 'ssmitrmm_mobhdr_',j
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
        ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
        ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

        write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'ssmitrmm_robody_',j
        ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

        write(ctx(idctx,it)%view(4)%name,'(a,i1)') 'ssmitrmm_mobody_',j
        ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
        ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3

        ctx(idctx,it)%view(5)%name = 'sathdr_ssmitrmm'
        ctx(idctx,it)%view(5)%ncase = JPCASE_SATHDR
        ctx(idctx,it)%view(6)%name = 'satslev_ssmitrmm'
        ctx(idctx,it)%view(6)%ncase = JPCASE_SATSLEV
        ctx(idctx,it)%view(7)%name = 'satbody_ssmitrmm'
        ctx(idctx,it)%view(7)%ncase = JPCASE_SATBODY
        ctx(idctx,it)%view(8)%name = 'satmlev_ssmitrmm'
        ctx(idctx,it)%view(8)%ncase = JPCASE_SATMLEV

        ctx(idctx,it)%view(8)%mlnkh2sat = -8 ! MLNKH2SAT-creation: Refers to view#8, w here SATMLEV exists
      enddo ! do it=1,inumt
    enddo
  endif

ELSEIF (cdretr == 'LEVEL1CGEOS') then

!== Retrievals for "LEVEL1CGEOS" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(level1cgeos_nviews)
      CALL next_context('LEVEL1CGEOS', version=j, nviews=level1cgeos_nviews(j))
      do it=1,inumt
        write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'level1cgeos_robhdr_',j
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

        write(ctx(idctx,it)%view(2)%name,'(a,i1)') 'level1cgeos_mobhdr_',j
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
        ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
        ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

        write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'level1cgeos_robody_',j
        ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

        write(ctx(idctx,it)%view(4)%name,'(a,i1)') 'level1cgeos_mobody_',j
        ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
        ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3

        ctx(idctx,it)%view(5)%name = 'sathdr_level1cgeos'
        ctx(idctx,it)%view(5)%ncase = JPCASE_SATHDR
        ctx(idctx,it)%view(6)%name = 'satpred_level1cgeos'
        ctx(idctx,it)%view(6)%ncase = JPCASE_SATPRED
      enddo ! do it=1,inumt
    enddo
  endif

ELSEIF (cdretr == 'SCAT') then

!== Retrievals for "SCAT" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(scat_nviews)
      CALL next_context('SCAT', version=j, nviews=scat_nviews(j))
      do it=1,inumt
        write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'scat_robhdr_',j
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

        write(ctx(idctx,it)%view(2)%name,'(a,i1)') 'scat_mobhdr_',j
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
        ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
        ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

        write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'scat_robody_',j
        ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

        write(ctx(idctx,it)%view(4)%name,'(a,i1)') 'scat_mobody_',j
        ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
        ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3

        ctx(idctx,it)%view(5)%name = 'sathdr_scat'
        ctx(idctx,it)%view(5)%ncase = JPCASE_SATHDR
        ctx(idctx,it)%view(6)%name = 'satbody_scat'
        ctx(idctx,it)%view(6)%ncase = JPCASE_SATBODY
      enddo ! do it=1,inumt
    enddo
  endif

ELSEIF (cdretr == 'TOVSRTOVS') then

!== Retrievals for "TOVSRTOVS" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(tovsrtovs_nviews)
      CALL next_context('TOVSRTOVS', version=j, nviews=tovsrtovs_nviews(j))
      do it=1,inumt
        write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'tovsrtovs_robhdr_',j
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

        write(ctx(idctx,it)%view(2)%name,'(a,i1)') 'tovsrtovs_mobhdr_',j
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
        ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
        ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

        write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'tovsrtovs_robody_',j
        ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

        write(ctx(idctx,it)%view(4)%name,'(a,i1)') 'tovsrtovs_mobody_',j
        ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
        ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3

        ctx(idctx,it)%view(5)%name = 'sathdr_tovsrtovs'
        ctx(idctx,it)%view(5)%ncase = JPCASE_SATHDR
        ctx(idctx,it)%view(6)%name = 'satslev_tovsrtovs'
        ctx(idctx,it)%view(6)%ncase = JPCASE_SATSLEV
        ctx(idctx,it)%view(7)%name = 'satpred_tovsrtovs'
        ctx(idctx,it)%view(7)%ncase = JPCASE_SATPRED
        ctx(idctx,it)%view(8)%name = 'satbody_tovsrtovs'
        ctx(idctx,it)%view(8)%ncase = JPCASE_SATBODY
        ctx(idctx,it)%view(9)%name = 'satmlev_tovsrtovs'
        ctx(idctx,it)%view(9)%ncase = JPCASE_SATMLEV

        ctx(idctx,it)%view(9)%mlnkh2sat = -9 ! MLNKH2SAT-creation: Refers to view#9, w here SATMLEV exists
      enddo ! do it=1,inumt
    enddo
  endif

ELSEIF (cdretr == 'OZONE') then

!== Retrievals for "OZONE" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(ozone_nviews)
      CALL next_context('OZONE', version=j, nviews=ozone_nviews(j))
      do it=1,inumt
        write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'ozone_robhdr_',j
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

        write(ctx(idctx,it)%view(2)%name,'(a,i1)') 'ozone_mobhdr_',j
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
        ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
        ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

        write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'ozone_robody_',j
        ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

        write(ctx(idctx,it)%view(4)%name,'(a,i1)') 'ozone_mobody_',j
        ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
        ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
        ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3

        ctx(idctx,it)%view(5)%name = 'sathdr_ozone'
        ctx(idctx,it)%view(5)%ncase = JPCASE_SATHDR
      enddo ! do it=1,inumt
    enddo
  endif

!== cdretr METEO_FRANCE

ELSEIF (cdretr == 'FCQ') then
  CALL next_context('FCQ',version=kversion, nviews=4)  
  do it=1,inumt
    write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'fcq_robhdr_',kversion
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(2)%name = 'fcq_mobhdr'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
    ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

    write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'fcq_robody_',kversion
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY
    ctx(idctx,it)%view(4)%name = 'fcq_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(4)%shared_index =3       ! ..., but use/share data from view#3
  enddo

!--else if (cdretr == 'xxx') then

endif  
IF (LHOOK) CALL DR_HOOK('DELAYED_INIT',1,ZHOOK_HANDLE)

END SUBROUTINE delayed_init

END SUBROUTINE ctxinitdb
