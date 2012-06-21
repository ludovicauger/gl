SUBROUTINE ctxinitdb(cdname, cdretr, kversion)

#include "tsmbkind.h"

USE odbmp, ONLY : ODBMP_myproc
USE yomdb
USE context, only : ctx, NMAXCTX, NMAXCTX_ALLOC, &
  JPCASE_ROBHDR,  JPCASE_MOBHDR,  JPCASE_ROBODY, &
  JPCASE_MOBODY,  JPCASE_SATHDR,  JPCASE_SATBODY, &
  JPCASE_SATPRED, JPCASE_SATSLEV, JPCASE_SATMLEV, &
  JPCASE_ROBSU,   JPCASE_MOBSU,   JPCASE_ROBDDR
USE str, only : tolower, toupper
USE odbshared , only : maxvarlen
USE YOMCOCTP, only : NGTHRB, NGTHR1, NGTHR2, NSTRO3
USE YOMCOCTP, only : NSATEM, NSSMI, NSCATT, NSATOB
USE yomct0, only : LSCREEN, LCANARI, NCONF
USE yomvar, only : NUPTRA, LTOVSCV
USE yomcma, only : NRESUPD
USE stackdb, only : init_stack, size_stack, push_stack, pop_stack, &
                    vecpush_stack
USE YOMCT0B, ONLY : LECMWF

implicit none
character(len=*), intent(in) :: cdname, cdretr
INTEGER_M, intent(in) :: kversion

TYPE nameid_t
  SEQUENCE
  CHARACTER(len=maxvarlen) :: name
  INTEGER_M                :: id
  INTEGER_M                :: version
  character(len=maxvarlen) :: viewname
END TYPE nameid_t

INTEGER_M, parameter :: imult = 100

INTEGER_M :: idctx, j, isize

TYPE(nameid_t) :: tables(27)
logical :: a_mask(size(tables))
logical :: obsort_mask(size(tables))
logical :: LLretr
logical :: LLdbifs, LLtranslator, LLssa, LLdbifs_CANARI
logical :: LLECMA, LLCCMA, LLECMASCR
logical :: LLminim, LLtraj

character(len=*), parameter ::    a_      = 'A_'
character(len=*), parameter ::    obsort_ = 'OBSORT_'
character(len=*), parameter ::    obsortca_ = 'OBSORTCA_'
character(len=4) ssa_case(2)

#include "inumtdef.h"

LLCCMA    = (cdname == 'CCMA')
LLECMA    = (cdname == 'ECMA')
LLECMASCR = (cdname == 'ECMASCR')

if (.not. LLCCMA .and. &
    .not. LLECMA .and. &
    .not. LLECMASCR ) return

LLretr = .FALSE.
if (len(cdretr) > 0) then
  LLretr = (cdretr(1:1) /= ' ')
endif

if (.not.allocated(ctx)) then
  CALL obsproc_init(0, .FALSE.)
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
      ctx(idctx,it)%poolno       = -1
      ctx(idctx,it)%replicate_PE =  0
      ctx(idctx,it)%numview      =  0
      nullify(ctx(idctx,it)%view)
    enddo
  enddo
  NMAXCTX = 0
endif

tables( 1) = nameid_t('SAT    ', JPCASE_SATHDR, 0, 'sat    ')

tables( 2) = nameid_t('HDR    ', JPCASE_ROBHDR, 0, 'hdr    ')

tables( 3) = nameid_t('BODY   ', JPCASE_ROBODY, 0, 'body   ')
tables( 4) = nameid_t('ERRSTAT', JPCASE_ROBODY, 0, 'errstat')
tables( 5) = nameid_t('UPDATE ', JPCASE_ROBODY, 0, 'update ')

tables( 6) = nameid_t('SATHDR ', JPCASE_SATHDR, NGTHRB*IMULT + NSATEM, 'atovs')
tables( 7) = nameid_t('SATHDR ', JPCASE_SATHDR, NSTRO3*IMULT + NSATEM, 'reo3')
tables( 8) = nameid_t('SATHDR ', JPCASE_SATHDR, NGTHR1*IMULT + NSATEM, 'rtovs')
tables( 9) = nameid_t('SATHDR ', JPCASE_SATHDR, NGTHR2*IMULT + NSATEM, 'rtovs')
tables(10) = nameid_t('SATHDR ', JPCASE_SATHDR,      0*IMULT + NSATOB, 'satob')
tables(11) = nameid_t('SATHDR ', JPCASE_SATHDR,      0*IMULT + NSCATT, 'scatt')
tables(12) = nameid_t('SATHDR ', JPCASE_SATHDR,  NSSMI*IMULT + NSATEM, 'ssmi ')

tables(13) = nameid_t('SATBODY', JPCASE_SATBODY, NGTHR1*IMULT + NSATEM, 'rtovs_body')
tables(14) = nameid_t('SATBODY', JPCASE_SATBODY, NGTHR2*IMULT + NSATEM, 'rtovs_body')
tables(15) = nameid_t('SATBODY', JPCASE_SATBODY,      0*IMULT + NSCATT, 'scatt_body')
tables(16) = nameid_t('SATBODY', JPCASE_SATBODY,  NSSMI*IMULT + NSATEM, 'ssmi_body ')

tables(17) = nameid_t('SATPRED', JPCASE_SATPRED, NGTHRB*IMULT + NSATEM, 'atovs_pred')
tables(18) = nameid_t('SATPRED', JPCASE_SATPRED, NGTHR1*IMULT + NSATEM, 'rtovs_pred')
tables(19) = nameid_t('SATPRED', JPCASE_SATPRED, NGTHR2*IMULT + NSATEM, 'rtovs_pred')

tables(20) = nameid_t('SATSLEV', JPCASE_SATSLEV, NGTHR1*IMULT + NSATEM, 'rtovs_slev')
tables(21) = nameid_t('SATSLEV', JPCASE_SATSLEV, NGTHR2*IMULT + NSATEM, 'rtovs_slev')
tables(22) = nameid_t('SATSLEV', JPCASE_SATSLEV,  NSSMI*IMULT + NSATEM, 'ssmi_slev ')

tables(23) = nameid_t('SATMLEV', JPCASE_SATMLEV, NGTHR1*IMULT + NSATEM, 'rtovs_mlev')
tables(24) = nameid_t('SATMLEV', JPCASE_SATMLEV, NGTHR2*IMULT + NSATEM, 'rtovs_mlev')
tables(25) = nameid_t('SATMLEV', JPCASE_SATMLEV,  NSSMI*IMULT + NSATEM, 'ssmi_mlev ')

tables(26) = nameid_t('INDEX' , JPCASE_MOBHDR ,  0, 'index')
tables(27) = nameid_t('DDRS'  , JPCASE_ROBDDR ,  0, 'ddrs')

a_mask(:) = .TRUE.
a_mask(1) = .FALSE.
a_mask(26) = .FALSE.
a_mask(27) = .FALSE.
!-- If "A_"'s are not be used --> turn them off by setting a_mask -flags to .FALSE.
!   a_mask(:) = .FALSE.

obsort_mask(:) = .TRUE.
obsort_mask(14) = .FALSE. ! We don't need this, since NGTHR1 will handle NGTHR2 implicitly

if (ODBMP_myproc == 1) then
  write(0,*) ODBMP_myproc,' : "'//trim(cdname)//'" : '//&
            'LSCREEN, LTOVSCV, NUPTRA, NRESUPD, NCONF=',&
             LSCREEN, LTOVSCV, NUPTRA, NRESUPD, NCONF
endif

LLminim = (NCONF == 131)
LLtraj  = (NCONF ==   1)

!
!== Initialize retrievals i.e. map them to view(s)
!

idctx = NMAXCTX

LLtranslator = (NUPTRA == -9999) ! Set to this number in odbtools.F90 to indicate a kind of translator
LLssa        = (NUPTRA == -8888) ! Set to this number in control_ssa.F90 of SSA-vob to indicated SSA
LLssa        = (LLssa .and. (LLECMA .or. LLECMASCR))
LLdbifs = ((LLCCMA .or. LLECMA) .and. .not. LLtranslator .and. .not. LLssa)
LLdbifs_CANARI = (.not.LECMWF).and.(LLdbifs .and. LCANARI) ! IFS/ARPEGE canari
LLdbifs_CANARI =.true.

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
  do j=1,size(ssa_case)
    CALL next_context('SSA', version=j, nviews=4) ! SSA-analysis (snow only)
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

      ctx(idctx,it)%view(1:4)%cancel = .TRUE.
      ctx(idctx,it)%view(1:4)%putdb = .FALSE.
    enddo
  enddo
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

    ctx(idctx,it)%view(1:4)%cancel = .TRUE.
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
    ctx(idctx,it)%view(1:2)%cancel = .TRUE.
    ctx(idctx,it)%view(1:2)%putdb = .FALSE.
  enddo
endif

!== Retrieval "ECSET"

if (LLdbifs) then
  CALL next_context('ECSET')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'ecset'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    allocate(ctx(idctx,it)%view(1)%update_col(2))
    ctx(idctx,it)%view(1)%update_col(1) = 'kset@index'
    ctx(idctx,it)%view(1)%update_col(2) = 'abnob@index'
  enddo
endif

!== Retrieval "OBATABS"

if (LLdbifs) then
  CALL next_context('OBATABS', version=0)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'obatabs_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    allocate(ctx(idctx,it)%view(1)%update_col(2))
    ctx(idctx,it)%view(1)%update_col(1) = 'trlat@hdr'
    ctx(idctx,it)%view(1)%update_col(2) = 'trlon@hdr'
  enddo
endif

!== Retrieval "CAEXCO"

if (LLdbifs_CANARI) then
  CALL next_context('CAEXCO')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'caexco'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%cancel = .TRUE.
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo
endif

!== Retrieval "CAMELO"

if (LLdbifs_CANARI) then
  CALL next_context('CAMELO', version=0, nviews=4)   ! French O/I only
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'camelo_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    allocate(ctx(idctx,it)%view(1)%update_col(1))
    ctx(idctx,it)%view(1)%update_col(1) = 'sortbox@hdr'

    ctx(idctx,it)%view(2)%name = 'camelo_mobhdr'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.
    ctx(idctx,it)%view(2)%shared_index = 1
    ctx(idctx,it)%view(2)%mlnkh2b = 4
    allocate(ctx(idctx,it)%view(2)%update_col(1))
    ctx(idctx,it)%view(2)%update_col(1) = 'sortbox@hdr'

    ctx(idctx,it)%view(3)%name = 'camelo_robody'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY
    allocate(ctx(idctx,it)%view(3)%update_col(9))
    ctx(idctx,it)%view(3)%update_col(1) = 'press@body'
    ctx(idctx,it)%view(3)%update_col(2) = 'press_rl@body'
    ctx(idctx,it)%view(3)%update_col(3) = 'mf_log_p@update'
    ctx(idctx,it)%view(3)%update_col(4) = 'final_obs_error@errstat'
    ctx(idctx,it)%view(3)%update_col(5) = 'obs_error@errstat'
    ctx(idctx,it)%view(3)%update_col(6) = 'repres_error@errstat'
    ctx(idctx,it)%view(3)%update_col(7) = 'pers_error@errstat'
    ctx(idctx,it)%view(3)%update_col(8) = 'rdbflag@body'
    ctx(idctx,it)%view(3)%update_col(9) = 'anflag@body'

    ctx(idctx,it)%view(4)%name = 'camelo_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.
    ctx(idctx,it)%view(4)%shared_index = 3
    allocate(ctx(idctx,it)%view(4)%update_col(2))
    ctx(idctx,it)%view(4)%update_col(1) = 'rdbflag@body'
    ctx(idctx,it)%view(4)%update_col(2) = 'anflag@body'
  enddo
endif

!== Retrieval "CASTOR"

if (LLdbifs_CANARI) then
  CALL next_context('CASTOR')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'castor'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    allocate(ctx(idctx,it)%view(1)%update_col(2))
    ctx(idctx,it)%view(1)%update_col(1) = 'kset@index'
    ctx(idctx,it)%view(1)%update_col(2) = 'abnob@index'
  enddo
endif

!== Retrieval "HOP" for CANARI (separated from other parts for simplicity)

if (LLdbifs_CANARI) then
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
    allocate(ctx(idctx,it)%view(3)%update_col(5))
    ctx(idctx,it)%view(3)%update_col(1) = 'fg_error@errstat'
    ctx(idctx,it)%view(3)%update_col(2) = 'fg_depar@update'
    ctx(idctx,it)%view(3)%update_col(3) = 'an_depar@update'
    ctx(idctx,it)%view(3)%update_col(4) = 'mf_log_p@update'
    ctx(idctx,it)%view(3)%update_col(5) = 'mf_stddev@update'

    ctx(idctx,it)%view(4)%name = 'hop_canari_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.
    ctx(idctx,it)%view(4)%shared_index = 3
  enddo
endif

!== Retrieval "CANCER"

if (LLdbifs_CANARI) then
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
    allocate(ctx(idctx,it)%view(3)%update_col(2))
    ctx(idctx,it)%view(3)%update_col(1) = 'fg_check_1@update'
    ctx(idctx,it)%view(3)%update_col(2) = 'anflag@body'

    ctx(idctx,it)%view(4)%name = 'cancer_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.
    ctx(idctx,it)%view(4)%shared_index = 3
    allocate(ctx(idctx,it)%view(4)%update_col(1))
    ctx(idctx,it)%view(4)%update_col(1) = 'anflag@body'
  enddo
endif

!== Retrieval "CAIFC1"

if (LLdbifs_CANARI) then
  CALL next_context('CAIFC1', version=0, nviews=2)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'caifc1'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2

    ctx(idctx,it)%view(2)%name = 'caifc1'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
    allocate(ctx(idctx,it)%view(2)%update_col(1))
    ctx(idctx,it)%view(2)%update_col(1) = 'hires_1@update'
  enddo
endif

!== Retrieval "CAVISO"

if (LLdbifs_CANARI) then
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

if (LLdbifs_CANARI) then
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
    allocate(ctx(idctx,it)%view(3)%update_col(1))
    ctx(idctx,it)%view(3)%update_col(1) = 'anflag@body'

    ctx(idctx,it)%view(4)%name = 'cantik_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.
    ctx(idctx,it)%view(4)%shared_index = 3
    allocate(ctx(idctx,it)%view(4)%update_col(1))
    ctx(idctx,it)%view(4)%update_col(1) = 'anflag@body'
  enddo
endif

!== Retrieval "CANACO"

if (LLdbifs_CANARI) then
  CALL next_context('CANACO', version=0, nviews=4)   ! French O/I quality control only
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

    ctx(idctx,it)%view(1:4)%cancel = .TRUE.
    ctx(idctx,it)%view(1:4)%putdb = .FALSE.
  enddo    

  CALL next_context('CANACO', version=1, nviews=4)   ! French O/I analysis only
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
    allocate(ctx(idctx,it)%view(3)%update_col(1))
    ctx(idctx,it)%view(3)%update_col(1) = 'anflag@body'

    ctx(idctx,it)%view(4)%name = 'canaco_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.
    ctx(idctx,it)%view(4)%shared_index = 3
    allocate(ctx(idctx,it)%view(4)%update_col(1))
    ctx(idctx,it)%view(4)%update_col(1) = 'anflag@body'
  enddo
endif

!== Retrieval "CAVODK"

if (LLdbifs_CANARI) then
  CALL next_context('CAVODK', version=0, nviews=4)   ! French O/I quality control only
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'cavodk_robhdr'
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

    ctx(idctx,it)%view(1:4)%cancel = .TRUE.
    ctx(idctx,it)%view(1:4)%putdb = .FALSE.
  enddo

  CALL next_context('CAVODK', version=1, nviews=4)   ! French O/I quality control only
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
    allocate(ctx(idctx,it)%view(3)%update_col(2))
    ctx(idctx,it)%view(3)%update_col(1) = 'fg_check_2@update'
    ctx(idctx,it)%view(3)%update_col(2) = 'anflag@body'

    ctx(idctx,it)%view(4)%name = 'cavodk_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.
    ctx(idctx,it)%view(4)%shared_index = 3
    allocate(ctx(idctx,it)%view(3)%update_col(1))
    ctx(idctx,it)%view(3)%update_col(1) = 'anflag@body'
  enddo
endif

!== Retrieval "CARCFO"

if (LLdbifs_CANARI) then
  CALL next_context('CARCFO', version=0, nviews=2)   ! French O/I only
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'carcfo'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
    allocate(ctx(idctx,it)%view(1)%update_col(2))
    ctx(idctx,it)%view(1)%update_col(1) = 'mf_log_p@update'
    ctx(idctx,it)%view(1)%update_col(2) = 'press_rl@body'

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
    ctx(idctx,it)%view(1)%cancel = .TRUE.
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
    ctx(idctx,it)%view(1)%cancel = .TRUE.
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('GETSATOBID')
  do it=1,inumt
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'getsatobid'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBSU
    ctx(idctx,it)%view(1)%cancel = .TRUE.
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo
endif

!== Retrieval "SUOBAREA" and "SUOBAREA_SAT" and "SUOBAREA_SATOB"

if (LLdbifs) then
  CALL next_context('SUOBAREA')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'suobarea'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    allocate(ctx(idctx,it)%view(1)%update_col(1))
    ctx(idctx,it)%view(1)%update_col(1) = 'obschar@hdr'
  enddo

  CALL next_context('SUOBAREA_SAT')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'suobarea_sat'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    allocate(ctx(idctx,it)%view(1)%update_col(1))
    ctx(idctx,it)%view(1)%update_col(1) = 'obschar@hdr'
  enddo

  CALL next_context('SUOBAREA_SATOB')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'suobarea_satob'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    allocate(ctx(idctx,it)%view(1)%update_col(1))
    ctx(idctx,it)%view(1)%update_col(1) = 'obschar@hdr'
  enddo
endif
   
!== Retrieval "DDRS" : two versions

if (LLdbifs .or. LLssa) then
  CALL next_context('DDRS', version=0) ! for READOBA
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'ddrdata'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBDDR
    ctx(idctx,it)%view(1)%cancel = .TRUE.
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('DDRS', version=1) ! for WRITEOBA
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'ddrdata'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBDDR
    ctx(idctx,it)%view(1)%update_col_flip = .TRUE. ! Means here: ALL columns will be updated
  enddo
endif

!== Retrieval "PRTGOM"

if (LLdbifs) then
  CALL next_context('PRTGOM')
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'prtgom'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(1)%cancel = .TRUE.
    ctx(idctx,it)%view(1)%putdb = .FALSE.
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
    ctx(idctx,it)%view(1)%cancel = .TRUE.
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo
endif

!== 'MATCHUP' related views (only CCMA & ECMA involved)

if (LLtranslator .and. LLCCMA) then
  CALL next_context('MATCHUP_HDR')
  do it=1,inumt
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = 'matchup_hdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBSU
    ctx(idctx,it)%view(1)%cancel = .TRUE.
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('MATCHUP_BODY')
  do it=1,inumt
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = 'matchup_body'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%cancel = .TRUE.
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('MATCHUP_SAT', version=NGTHRB*imult + NSATEM)
  do it=1,inumt
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = 'matchup_atovs_pred'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%cancel = .TRUE.
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('MATCHUP_SAT', version=NGTHR1*imult + NSATEM)
  do it=1,inumt
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = 'matchup_rtovs_pred'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%cancel = .TRUE.
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

else if (LLtranslator .and. LLECMA) then
  CALL next_context('MATCHUP_HDR')
  do it=1,inumt
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = 'matchup_hdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBHDR
    allocate(ctx(idctx,it)%view(1)%update_col(1))
    ctx(idctx,it)%view(1)%update_col_flip = .TRUE. ! Means: the update_cols below will NOT be updated
    ctx(idctx,it)%view(1)%update_col(1) = 'seqno@hdr'
  enddo

  CALL next_context('MATCHUP_BODY')
  do it=1,inumt
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = 'matchup_body'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
    ctx(idctx,it)%view(1)%update_col_flip = .TRUE. ! Means: the update_cols below will NOT be updated
    allocate(ctx(idctx,it)%view(1)%update_col(3))
    ctx(idctx,it)%view(1)%update_col(1) = 'seqno@hdr'
    ctx(idctx,it)%view(1)%update_col(2) = 'entryno@body'
    ctx(idctx,it)%view(1)%update_col(3) = 'fg_depar@update'
  enddo

  CALL next_context('MATCHUP_SAT', version=NGTHRB*imult + NSATEM)
  do it=1,inumt
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = 'matchup_atovs_pred'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    allocate(ctx(idctx,it)%view(1)%update_col(1))
    ctx(idctx,it)%view(1)%update_col_flip = .TRUE. ! Means: the update_cols below will NOT be updated
    ctx(idctx,it)%view(1)%update_col(1) = 'seqno@hdr'
  enddo

  CALL next_context('MATCHUP_SAT', version=NGTHR1*imult + NSATEM)
  do it=1,inumt
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = 'matchup_rtovs_pred'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    allocate(ctx(idctx,it)%view(1)%update_col(1))
    ctx(idctx,it)%view(1)%update_col_flip = .TRUE. ! Means: the update_cols below will NOT be updated
    ctx(idctx,it)%view(1)%update_col(1) = 'seqno@hdr'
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
    allocate(ctx(idctx,it)%view(2)%update_col(1))
    ctx(idctx,it)%view(2)%update_col(1) = 'target@index'
    ctx(idctx,it)%view(2)%nghost = 2 ! Two ghost columns for integer (lat,lon) in OBSORT-routines
  enddo
endif

!== "OBSORT_" -retrievals (only ECMA & ECMASCR involved)

if (LLtranslator .and. (LLECMA .or. LLECMASCR)) then
  do j=1,size(tables)
    if (.not.obsort_mask(j)) cycle
    if (tables(j)%name == 'HDR') then
      CALL next_context(obsort_//tables(j)%name, version=tables(j)%version, nviews=2)
      do it=1,inumt
        ctx(idctx,it)%PEvar     = '$pe'
        ctx(idctx,it)%view(1)%name  = 'obsort_hdr'
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
        ctx(idctx,it)%view(2)%name  = 'obsort_hdr2body'
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBSU
        ctx(idctx,it)%view(1:2)%cancel = .TRUE.
        ctx(idctx,it)%view(1:2)%putdb = .FALSE.
      enddo
    else if (tables(j)%name == 'DDRS') then
      CALL next_context(obsort_//tables(j)%name, version=tables(j)%version)
      do it=1,inumt
        ctx(idctx,it)%replicate_PE = -1
        ctx(idctx,it)%view(1)%name = obsort_//tables(j)%viewname
        CALL tolower(ctx(idctx,it)%view(1)%name)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBDDR
        ctx(idctx,it)%view(1)%cancel = .TRUE.
        ctx(idctx,it)%view(1)%putdb = .FALSE.
      enddo
    else
      CALL next_context(obsort_//tables(j)%name, version=tables(j)%version)
      do it=1,inumt
        ctx(idctx,it)%PEvar     = '$pe'
        ctx(idctx,it)%view(1)%name = obsort_//tables(j)%viewname
        CALL tolower(ctx(idctx,it)%view(1)%name)
        ctx(idctx,it)%view(1)%ncase  = JPCASE_ROBSU
        ctx(idctx,it)%view(1)%cancel = .TRUE.
        ctx(idctx,it)%view(1)%putdb = .FALSE.
      enddo
    endif
  enddo
endif

!== 'OBSORT' CANARI related views (only ECMA & ECMASCR involved)

if (LLtranslator .and. (LLECMA .or. LLECMASCR)) then
  CALL next_context('OBSORT',version=1, nviews=2)
  do it=1,inumt
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'robhdrca_obsort'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(2)%name = 'mobhdrca_obsort'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    allocate(ctx(idctx,it)%view(2)%update_col(1))
    ctx(idctx,it)%view(2)%update_col(1) = 'target@index'
    ctx(idctx,it)%view(2)%nghost = 2 ! Two ghost columns for integer (lat,lon) in OBSORT-routines
  enddo
endif

!== "OBSORTCA_" -retrievals (only ECMA & ECMASCR involved)

if (LLtranslator .and. (LLECMA .or. LLECMASCR)) then
  do j=1,size(tables)
    if (.not.obsort_mask(j)) cycle
    if (tables(j)%name == 'HDR') then
      CALL next_context(obsortca_//tables(j)%name, version=tables(j)%version, nviews=2)
      do it=1,inumt
        ctx(idctx,it)%PEvar     = '$pe'
        ctx(idctx,it)%view(1)%name  = 'obsortca_hdr'
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
        ctx(idctx,it)%view(2)%name  = 'obsortca_hdr2body'
        ctx(idctx,it)%view(2)%ncase = JPCASE_MOBSU
        ctx(idctx,it)%view(1:2)%cancel = .TRUE.
        ctx(idctx,it)%view(1:2)%putdb = .FALSE.
      enddo
    else if (tables(j)%name == 'DDRS') then
      CALL next_context(obsortca_//tables(j)%name, version=tables(j)%version)
      do it=1,inumt
        ctx(idctx,it)%replicate_PE = -1
        ctx(idctx,it)%view(1)%name = obsort_//tables(j)%viewname
        CALL tolower(ctx(idctx,it)%view(1)%name)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBDDR
        ctx(idctx,it)%view(1)%cancel = .TRUE.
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
        ctx(idctx,it)%view(1)%cancel = .TRUE.
        ctx(idctx,it)%view(1)%putdb = .FALSE.
      enddo
    endif
  enddo
endif

!== "A_" -retrievals for odb2ecma-translator (only ECMA & ECMASCR involved)

if (LLtranslator .and. (LLECMA .or. LLECMASCR)) then
  do j=1,size(tables)
    if (.not.a_mask(j)) cycle
    CALL next_context(a_//tables(j)%name, version=tables(j)%version)
    do it=1,inumt
      ctx(idctx,it)%view(1)%name = a_//tables(j)%viewname
      CALL tolower(ctx(idctx,it)%view(1)%name)
      ctx(idctx,it)%view(1)%ncase = tables(j)%id
      ctx(idctx,it)%view(1)%cancel = .TRUE.
      ctx(idctx,it)%view(1)%putdb = .FALSE.
      ctx(idctx,it)%view(1)%swapout = .TRUE. ! Reduces memory usage, increases I/O
    enddo
  enddo
endif

!== Retrieval "FLAGO"

if ((LLdbifs).and.(.not.LECMWF)) then
  CALL next_context('FLAGO', version=0, nviews=2)  ! French O/I only
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'flago_mobhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists
    allocate(ctx(idctx,it)%view(1)%update_col(2))
    ctx(idctx,it)%view(1)%update_col(1) = 'event1@hdr'
    ctx(idctx,it)%view(1)%update_col(2) = 'blacklist@hdr'

    ctx(idctx,it)%view(2)%name = 'flago_mobody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBODY
    allocate(ctx(idctx,it)%view(2)%update_col(4))
    ctx(idctx,it)%view(2)%update_col(1) = 'anflag@body'
    ctx(idctx,it)%view(2)%update_col(2) = 'status@body'
    ctx(idctx,it)%view(2)%update_col(3) = 'event1@body'
    ctx(idctx,it)%view(2)%update_col(4) = 'blacklist@body'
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

!== Set the actual value of contexts to "NMAXCTX"

NMAXCTX = idctx

RETURN

CONTAINS

SUBROUTINE init_views()
!-- Initialize the retrieval view elements into reasonable defaults
implicit none
INTEGER_M jj
do it=1,inumt
  allocate(ctx(idctx,it)%view(ctx(idctx,it)%numview))
  do jj=1,ctx(idctx,it)%numview
    ctx(idctx,it)%view(jj)%name = ' '
    ctx(idctx,it)%view(jj)%handle = 0
    ctx(idctx,it)%view(jj)%execute = .TRUE.
    ctx(idctx,it)%view(jj)%processed = .FALSE.
    ctx(idctx,it)%view(jj)%cancel = .FALSE.
    ctx(idctx,it)%view(jj)%putdb = .TRUE.
    ctx(idctx,it)%view(jj)%swapout = .FALSE.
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
    ctx(idctx,it)%view(jj)%hdr_min = MDIDB
    ctx(idctx,it)%view(jj)%hdr_max = MDIDB
    ctx(idctx,it)%view(jj)%all = MDIDB
    ctx(idctx,it)%view(jj)%cdate(:) =   '      -1'
    ctx(idctx,it)%view(jj)%ctime(:) = '        -1'
    ctx(idctx,it)%view(jj)%update_col_flip = .FALSE. ! Reverse update_col's from update to non-update
    nullify(ctx(idctx,it)%view(jj)%colput)
    nullify(ctx(idctx,it)%view(jj)%colnames)
    nullify(ctx(idctx,it)%view(jj)%mdbnames)
    nullify(ctx(idctx,it)%view(jj)%update_col)
    ctx(idctx,it)%view(jj)%saveidx%npools = 0
    nullify(ctx(idctx,it)%view(jj)%saveidx%mypoolids)
    nullify(ctx(idctx,it)%view(jj)%saveidx%nrows)
    nullify(ctx(idctx,it)%view(jj)%saveidx%ncols)
    nullify(ctx(idctx,it)%view(jj)%saveidx%nstart_pos)
    nullify(ctx(idctx,it)%view(jj)%saveidx%indices)
 enddo
enddo
END SUBROUTINE init_views

SUBROUTINE next_context(retrieval, version, nviews)
implicit none
character(len=*), intent(in) :: retrieval
INTEGER_M       , intent(in), OPTIONAL :: version, nviews
INTEGER_M rc, iversion
idctx = idctx + 1
if (idctx > NMAXCTX_ALLOC) then
  CALL abortdb('CTXINITDB', &
               'Context id out of bounds for retr="'//trim(retrieval)// &
               '". Allocated NMAXCTX in retcode.', NMAXCTX_ALLOC)
endif
if (present(version)) then
  iversion = version
else
  iversion = 0
endif
!== Registration of the new context
CALL ctxreg(cdname, retrieval, iversion, idctx, rc)
if (rc < 0) then
  CALL abortdb('CTXINITDB', &
               'Registration failed for retr="'//trim(retrieval)//'"', rc)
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
                 //trim(retrieval)//'". Current maximum in return code.',&
                 JPMAXSIMVIEWS)
  endif
enddo
CALL init_views()
END SUBROUTINE next_context


SUBROUTINE delayed_init()
!
!-- We need this routine to handle retrievals that depend on NUPTRA or LSCREEN etc.
!   variables that were NOT initially set
!
implicit none
INTEGER_M, save :: black_nviews(7)  = (/7,7,7,7,7,7,7/)
INTEGER_M, save :: screen_nviews(3) = (/4,4,4/)
INTEGER_M, save :: decis_nviews(4) = (/4,4,4,4/)
INTEGER_M, save :: redun_nviews(7) = (/4,4,4,4,4,4,4/)
INTEGER_M, save :: sufger_nviews(1) = (/4/)
INTEGER_M, save :: thinn_nviews(7) = (/4,4,4,4,4,4,4/)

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

      ctx(idctx,it)%view(1:2)%cancel = .TRUE.
      ctx(idctx,it)%view(1:2)%putdb = .FALSE.

      ctx(idctx,it)%view(3)%name = 'robody_tc'
      ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY

      j = kversion
      isize = 5
      if (j < NRESUPD) isize = isize + 1
      allocate(ctx(idctx,it)%view(3)%update_col(isize))
      ctx(idctx,it)%view(3)%update_col(1) = 'event1@body'
      ctx(idctx,it)%view(3)%update_col(2) = 'status@body'
      ctx(idctx,it)%view(3)%update_col(3) = 'anflag@body'
      ctx(idctx,it)%view(3)%update_col(4) = 'fg_check_1@update'
      ctx(idctx,it)%view(3)%update_col(5) = 'fg_check_2@update'
      if (j < NRESUPD) then
        if (j+1 <= 9) then
          write(ctx(idctx,it)%view(3)%update_col(6),'(a,i1,a)') 'initial_',j+1,'@update'
        else
          write(ctx(idctx,it)%view(3)%update_col(6),'(a,i2,a)') 'initial_',j+1,'@update'
        endif
      endif

      ctx(idctx,it)%view(4)%name = 'mobody_tc'
      ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
      ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
      ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3

      allocate(ctx(idctx,it)%view(4)%update_col(3))
      ctx(idctx,it)%view(4)%update_col(1) = 'event1@body'
      ctx(idctx,it)%view(4)%update_col(2) = 'status@body'
      ctx(idctx,it)%view(4)%update_col(3) = 'anflag@body'
    enddo ! do it=1,inumt
  endif

else if (cdretr == 'HOP' .or. cdretr == 'HOPTL' .or. cdretr == 'HOPAD') then

  if (LLdbifs) then
    CALL next_context(cdretr, version=kversion, nviews=8) ! *** Note: kversion means NUPTRA
    do it=1,inumt
      ctx(idctx,it)%view(1)%name = 'robhdr'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

      ctx(idctx,it)%view(2)%name = 'mobhdr'
      ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
      ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
      ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
      ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

      if (LLminim) then
        write(ctx(idctx,it)%view(3)%name,'(a)') 'robody'
      else if (LLtraj) then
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
      ctx(idctx,it)%view(8)%cancel = .TRUE.  

    
      ctx(idctx,it)%view(6)%mlnkh2sat = -7  ! MLNKH2SAT-creation: Refers to view#7, where SATMLEV exists

      allocate(ctx(idctx,it)%view(1)%update_col(1))
      ctx(idctx,it)%view(1)%update_col(1) = 'stalt@hdr'

      CALL init_stack()
      CALL push_stack('an_depar@update')
      if (LLminim .and. kversion == NRESUPD-1) then
        CALL push_stack('event1@body')
        CALL push_stack('status@body')
        CALL push_stack('anflag@body')
      endif
      if (LLtraj .and. kversion == 0) then
        CALL push_stack('fg_depar@update')
        CALL vecpush_stack('fg_check','@update',1,2)
      else if (LLtraj .and. kversion == 1) then
        CALL push_stack('event1@body')
        CALL push_stack('status@body')
        CALL push_stack('anflag@body')
        CALL push_stack('final_obs_error@errstat')
      else if (LLminim .and. kversion == NRESUPD-1) then
        CALL vecpush_stack('fg_check','@update',1,2)
      endif
      if (kversion /= NRESUPD) then
        if (LLtraj) then
          if (LSCREEN) CALL vecpush_stack('initial','@update',kversion+1)
          CALL vecpush_stack('hires','@update',kversion+1)
        else if (LLminim) then
          CALL vecpush_stack('initial','@update',kversion+1)
          CALL vecpush_stack('lores','@update',kversion+1)
          CALL vecpush_stack('final','@update',kversion+1)
        endif
      endif
      isize = size_stack()

      if (isize > 0) then
        allocate(ctx(idctx,it)%view(3)%update_col(isize))
        do j=isize,1,-1
          ctx(idctx,it)%view(3)%update_col(j) = pop_stack()
        enddo
      endif

      if (LLminim .and. kversion == NRESUPD-1) then
        allocate(ctx(idctx,it)%view(4)%update_col(3))
        ctx(idctx,it)%view(4)%update_col(1) = 'event1@body'
        ctx(idctx,it)%view(4)%update_col(2) = 'status@body'
        ctx(idctx,it)%view(4)%update_col(3) = 'anflag@body'
      endif

      CALL init_stack()
      if (LTOVSCV) then
        if (cdretr == 'HOPTL')   CALL vecpush_stack('predictor','@atovs_pred',14)
        if (kversion == 0)       CALL vecpush_stack('predictor','@atovs_pred',13)
        if (kversion /= NRESUPD) CALL vecpush_stack('skintemp','@atovs_pred',kversion+1)
      endif
      isize = size_stack()

      if (isize > 0) then
        allocate(ctx(idctx,it)%view(5)%update_col(isize))
        do j=isize,1,-1
          ctx(idctx,it)%view(5)%update_col(j) = pop_stack()
        enddo
      endif

!-- Never update views #6 and #7
      ctx(idctx,it)%view(6:7)%cancel = .TRUE.
      ctx(idctx,it)%view(6:7)%putdb = .FALSE.
    enddo ! do it=1,inumt
  endif

else if (cdretr == 'HRETR') then

  if (LLdbifs) then
    CALL next_context(cdretr, version=kversion, nviews=12) ! *** Note: kversion means NUPTRA
    do it=1,inumt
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
    
      ctx(idctx,it)%view(6)%mlnkh2sat = -8  ! MLNKH2SAT-creation: Refers to view#8, where SATMLEV exists
      ctx(idctx,it)%view(9)%mlnkh2sat = -11 ! MLNKH2SAT-creation: Refers to view#11, where SATMLEV exists

      allocate(ctx(idctx,it)%view(1)%update_col(4))
      ctx(idctx,it)%view(1)%update_col(1) = 'obschar@hdr'
      ctx(idctx,it)%view(1)%update_col(2) = 'event1@hdr'
      ctx(idctx,it)%view(1)%update_col(3) = 'status@hdr'
      ctx(idctx,it)%view(1)%update_col(4) = 'stalt@hdr'

      allocate(ctx(idctx,it)%view(3)%update_col(17))
      ctx(idctx,it)%view(3)%update_col(1) = 'blacklist@body'
      ctx(idctx,it)%view(3)%update_col(2) = 'event1@body'
      ctx(idctx,it)%view(3)%update_col(3) = 'status@body'
      ctx(idctx,it)%view(3)%update_col(4) = 'anflag@body'
      ctx(idctx,it)%view(3)%update_col(5) = 'rdbflag@body'
      ctx(idctx,it)%view(3)%update_col(6) = 'vertco_type@body'
      ctx(idctx,it)%view(3)%update_col(7) = 'varno@body'
      ctx(idctx,it)%view(3)%update_col(8) = 'final_obs_error@errstat'
      ctx(idctx,it)%view(3)%update_col(9) = 'obs_error@errstat'
      ctx(idctx,it)%view(3)%update_col(10) = 'fg_depar@update'
      ctx(idctx,it)%view(3)%update_col(11) = 'pers_error@errstat'
      ctx(idctx,it)%view(3)%update_col(12) = 'press@body'
      ctx(idctx,it)%view(3)%update_col(13) = 'press_rl@body'
      ctx(idctx,it)%view(3)%update_col(14) = 'biascorr@body'
      ctx(idctx,it)%view(3)%update_col(15) = 'obsvalue@body'
      ctx(idctx,it)%view(3)%update_col(16) = 'event2@body'
      ctx(idctx,it)%view(3)%update_col(17) = 'lores_1@update'

      allocate(ctx(idctx,it)%view(5)%update_col(23))
      do j=1,16
        if(j.lt.10) then
          write(ctx(idctx,it)%view(5)%update_col(j),'(a,i1,a)') 'predictor_',j,'@atovs_pred'
        else
          write(ctx(idctx,it)%view(5)%update_col(j),'(a,i2,a)') 'predictor_',j,'@atovs_pred'
        endif
      enddo
      ctx(idctx,it)%view(5)%update_col(17)= 'skintemp_1@atovs_pred'
      ctx(idctx,it)%view(5)%update_col(18)= 'cldptop_1@atovs'
      ctx(idctx,it)%view(5)%update_col(19)= 'cldptop_2@atovs'
      ctx(idctx,it)%view(5)%update_col(20)= 'cldptop_3@atovs'
      ctx(idctx,it)%view(5)%update_col(21)= 'cldne_1@atovs'
      ctx(idctx,it)%view(5)%update_col(22)= 'cldne_2@atovs'
      ctx(idctx,it)%view(5)%update_col(23)= 'cldne_3@atovs'

      allocate(ctx(idctx,it)%view(6)%update_col(29))
      ctx(idctx,it)%view(6)%update_col(1) = 'failure_1dvar@rtovs'
      ctx(idctx,it)%view(6)%update_col(2) = 'iterno_conv_1dvar@rtovs'
      ctx(idctx,it)%view(6)%update_col(3) = 'error_1dvar@rtovs'
      ctx(idctx,it)%view(6)%update_col(4) = 'iterno_1dvar@rtovs'
      ctx(idctx,it)%view(6)%update_col(5) = 'presat_flags@rtovs'
      ctx(idctx,it)%view(6)%update_col(6) = 't2m_1@rtovs_slev'
      ctx(idctx,it)%view(6)%update_col(7) = 't2m_2@rtovs_slev'
      ctx(idctx,it)%view(6)%update_col(8) = 'q2m_1@rtovs_slev'
      ctx(idctx,it)%view(6)%update_col(9)  = 'q2m_2@rtovs_slev'
      ctx(idctx,it)%view(6)%update_col(10) = 'cloud_amount_1@rtovs_slev'
      ctx(idctx,it)%view(6)%update_col(11) = 'cloud_amount_2@rtovs_slev'
      ctx(idctx,it)%view(6)%update_col(12) = 'cloud_top_press_1@rtovs_slev'
      ctx(idctx,it)%view(6)%update_col(13) = 'cloud_top_press_2@rtovs_slev'
      ctx(idctx,it)%view(6)%update_col(14) = 'mwave_surfemiss_1@rtovs_slev'
      ctx(idctx,it)%view(6)%update_col(15) = 'mwave_surfemiss_2@rtovs_slev'
      ctx(idctx,it)%view(6)%update_col(16) = 'surfpress_1@rtovs_slev'
      ctx(idctx,it)%view(6)%update_col(17) = 'surfpress_2@rtovs_slev'
      ctx(idctx,it)%view(6)%update_col(18) = 'skintemp_1@rtovs_slev'
      ctx(idctx,it)%view(6)%update_col(19) = 'skintemp_2@rtovs_slev'
      ctx(idctx,it)%view(6)%update_col(20) = 'totcol_ozone_1@rtovs_slev'
      ctx(idctx,it)%view(6)%update_col(21) = 'totcol_ozone_2@rtovs_slev'
      ctx(idctx,it)%view(6)%update_col(22) = 'channel_1dvar_0@rtovs'
      ctx(idctx,it)%view(6)%update_col(23) = 'channel_1dvar_1@rtovs'
      ctx(idctx,it)%view(6)%update_col(24) = 'predictor_9@rtovs_pred'
      ctx(idctx,it)%view(6)%update_col(25) = 'predictor_10@rtovs_pred'
      ctx(idctx,it)%view(6)%update_col(26) = 'predictor_11@rtovs_pred'
      ctx(idctx,it)%view(6)%update_col(27) = 'predictor_12@rtovs_pred'
      ctx(idctx,it)%view(6)%update_col(28) = 'predictor_15@rtovs_pred'
      ctx(idctx,it)%view(6)%update_col(29) = 'predictor_16@rtovs_pred'

      allocate(ctx(idctx,it)%view(7)%update_col(1))
      ctx(idctx,it)%view(7)%update_col(1) = 'radcost@rtovs_body'

      allocate(ctx(idctx,it)%view(8)%update_col(7))
      ctx(idctx,it)%view(8)%update_col(1) = 'ozone_1@rtovs_mlev'
      ctx(idctx,it)%view(8)%update_col(2) = 'ozone_2@rtovs_mlev'
      ctx(idctx,it)%view(8)%update_col(3) = 'press@rtovs_mlev'
      ctx(idctx,it)%view(8)%update_col(4) = 'q_1@rtovs_mlev'
      ctx(idctx,it)%view(8)%update_col(5) = 'q_2@rtovs_mlev'
      ctx(idctx,it)%view(8)%update_col(6) = 'temp_1@rtovs_mlev'
      ctx(idctx,it)%view(8)%update_col(7) = 'temp_2@rtovs_mlev'

      allocate(ctx(idctx,it)%view(9)%update_col(29))
      ctx(idctx,it)%view(9)%update_col(1) = 't2m_1@ssmi_slev'
      ctx(idctx,it)%view(9)%update_col(2) = 'q2m_1@ssmi_slev'
      ctx(idctx,it)%view(9)%update_col(3) = 'q2m_2@ssmi_slev'
      ctx(idctx,it)%view(9)%update_col(4) = 'clw_1@ssmi_slev'
      ctx(idctx,it)%view(9)%update_col(5) = 'clw_2@ssmi_slev'
      ctx(idctx,it)%view(9)%update_col(6) = 'pwc_1@ssmi_slev'
      ctx(idctx,it)%view(9)%update_col(7) = 'pwc_2@ssmi_slev'
      ctx(idctx,it)%view(9)%update_col(8) = 'u10m_1@ssmi_slev'
      ctx(idctx,it)%view(9)%update_col(9) = 'v10m_1@ssmi_slev'
      ctx(idctx,it)%view(9)%update_col(10) = 'wspeed10m_2@ssmi_slev'
      ctx(idctx,it)%view(9)%update_col(11) = 'surfpress_1@ssmi_slev'
      ctx(idctx,it)%view(9)%update_col(12) = 'skintemp_1@ssmi_slev'
      ctx(idctx,it)%view(9)%update_col(13) = 'iterno_conv_1dvar@ssmi'
      ctx(idctx,it)%view(9)%update_col(14) = 'rainrate_1dvar@ssmi'
      ctx(idctx,it)%view(9)%update_col(15) = 'failure_1dvar@ssmi'
      ctx(idctx,it)%view(9)%update_col(16) = 'clwpath_1dvar@ssmi'
      ctx(idctx,it)%view(9)%update_col(17) = 'tpw_1dvar@ssmi'
      ctx(idctx,it)%view(9)%update_col(18) = 'wspeed_1dvar@ssmi'
      ctx(idctx,it)%view(9)%update_col(19) = 'scattering_1dvar@ssmi'
      ctx(idctx,it)%view(9)%update_col(20) = 'clwpath_indep@ssmi'
      ctx(idctx,it)%view(9)%update_col(21) = 'tpw_indep@ssmi'
      ctx(idctx,it)%view(9)%update_col(22) = 'wspeed_indep@ssmi'
      ctx(idctx,it)%view(9)%update_col(23) = 'indep_clw@ssmi_slev'
      ctx(idctx,it)%view(9)%update_col(24) = 'indep_pwc@ssmi_slev'
      ctx(idctx,it)%view(9)%update_col(25) = 'indep_wspeed10m@ssmi_slev'
      ctx(idctx,it)%view(9)%update_col(26) = 'rainrate_indep@ssmi'
      ctx(idctx,it)%view(9)%update_col(27) = 'scattering_indep@ssmi'
      ctx(idctx,it)%view(9)%update_col(28) = 'surftype@ssmi'
      ctx(idctx,it)%view(9)%update_col(29) = 'QC_surftype@ssmi'

      allocate(ctx(idctx,it)%view(10)%update_col(1))
      ctx(idctx,it)%view(10)%update_col(1) = 'depar@ssmi_body'

      allocate(ctx(idctx,it)%view(11)%update_col(6))
      ctx(idctx,it)%view(11)%update_col(1) = 'press@ssmi_mlev'
      ctx(idctx,it)%view(11)%update_col(2) = 'temp_1@ssmi_mlev'
      ctx(idctx,it)%view(11)%update_col(3) = 'q_1@ssmi_mlev'
      ctx(idctx,it)%view(11)%update_col(4) = 'q_2@ssmi_mlev'
      ctx(idctx,it)%view(11)%update_col(5) = 'clw_1@ssmi_mlev'
      ctx(idctx,it)%view(11)%update_col(6) = 'clw_2@ssmi_mlev'

      allocate(ctx(idctx,it)%view(12)%update_col(57))! See below for number of columns
      ctx(idctx,it)%view(12)%update_col(1) = 't@satob'
      ctx(idctx,it)%view(12)%update_col(2) = 'zenith@satob'
      ctx(idctx,it)%view(12)%update_col(3) = 'shear@satob'
      ctx(idctx,it)%view(12)%update_col(4) = 't200@satob'
      ctx(idctx,it)%view(12)%update_col(5) = 't500@satob'
      ctx(idctx,it)%view(12)%update_col(6) = 'top_mean_t@satob'
      ctx(idctx,it)%view(12)%update_col(7) = 'top_wv@satob'
      ctx(idctx,it)%view(12)%update_col(8) = 'dt_by_dp@satob'
      ctx(idctx,it)%view(12)%update_col(9) = 'p_best@satob'
      ctx(idctx,it)%view(12)%update_col(10) = 'u_best@satob'
      ctx(idctx,it)%view(12)%update_col(11) = 'v_best@satob'
      ctx(idctx,it)%view(12)%update_col(12) = 'p_old@satob'
      ctx(idctx,it)%view(12)%update_col(13) = 'u_old@satob'
      ctx(idctx,it)%view(12)%update_col(14) = 'v_old@satob'
      do j=1,43           ! Should be the same as in view "sathdr_screen_satob"
        if(j.lt.10) then
          write(ctx(idctx,it)%view(12)%update_col(14+j),'(a,i1,a)') 'weight_',j,'@satob'
        elseif(j.lt.100) then
          write(ctx(idctx,it)%view(12)%update_col(14+j),'(a,i2,a)') 'weight_',j,'@satob'
        else
          write(ctx(idctx,it)%view(12)%update_col(14+j),'(a,i3,a)') 'weight_',j,'@satob'
        endif
      enddo

    enddo ! do it=1,inumt
  endif


else if (cdretr == 'BLACK') then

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

        allocate(ctx(idctx,it)%view(1)%update_col(2))
        ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'
        ctx(idctx,it)%view(1)%update_col(2) = 'blacklist@hdr'

        allocate(ctx(idctx,it)%view(2)%update_col(2))
        ctx(idctx,it)%view(2)%update_col(1) = 'status@hdr'
        ctx(idctx,it)%view(2)%update_col(2) = 'blacklist@hdr'

        allocate(ctx(idctx,it)%view(3)%update_col(5))
        ctx(idctx,it)%view(3)%update_col(1) = 'status@body'
	ctx(idctx,it)%view(3)%update_col(2) = 'event1@body'
        ctx(idctx,it)%view(3)%update_col(3) = 'anflag@body'
	ctx(idctx,it)%view(3)%update_col(4) = 'press@body'
        ctx(idctx,it)%view(3)%update_col(5) = 'blacklist@body'

        allocate(ctx(idctx,it)%view(4)%update_col(5))
        ctx(idctx,it)%view(4)%update_col(1) = 'status@body'
	ctx(idctx,it)%view(4)%update_col(2) = 'event1@body'
        ctx(idctx,it)%view(4)%update_col(3) = 'anflag@body'
	ctx(idctx,it)%view(4)%update_col(4) = 'press@body'
        ctx(idctx,it)%view(4)%update_col(5) = 'blacklist@body'

!       if (j == 1) then
          ctx(idctx,it)%view(5)%name = 'black_atovs'
          ctx(idctx,it)%view(6)%name = 'black_rtovs'
          ctx(idctx,it)%view(7)%name = 'black_satob'
          ctx(idctx,it)%view(5:7)%ncase = JPCASE_SATHDR
          ctx(idctx,it)%view(5:7)%cancel = .TRUE.
          ctx(idctx,it)%view(5:7)%putdb = .FALSE.
!       endif
      enddo !do it=1,inumt
    enddo
  endif

else if (cdretr == 'SCREEN') then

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

        if (j == 2) then
          isize = 2
          allocate(ctx(idctx,it)%view(1)%update_col(isize))
          ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(1)%update_col(2) = 'event1@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(2)%update_col(isize))
          ctx(idctx,it)%view(2)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(2)%update_col(2) = 'event1@hdr'

          isize = 3
          allocate(ctx(idctx,it)%view(3)%update_col(isize))
          ctx(idctx,it)%view(3)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(3)%update_col(2) = 'event1@body'
          ctx(idctx,it)%view(3)%update_col(3) = 'event2@body'

          isize = 3
          allocate(ctx(idctx,it)%view(4)%update_col(isize))
          ctx(idctx,it)%view(4)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(4)%update_col(2) = 'event1@body'
          ctx(idctx,it)%view(4)%update_col(3) = 'event2@body'
        else ! No updates otherwise
          ctx(idctx,it)%view(1:screen_nviews(j))%cancel = .TRUE.
          ctx(idctx,it)%view(1:screen_nviews(j))%putdb = .FALSE.
        endif
      enddo ! do it=1,inumt
    enddo
  endif

else if (cdretr == 'DECIS') then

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


        if (j == 1) then
          isize = 3
          allocate(ctx(idctx,it)%view(1)%update_col(isize))
          ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(1)%update_col(2) = 'event1@hdr'
          ctx(idctx,it)%view(1)%update_col(3) = 'modoro@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(2)%update_col(isize))
          ctx(idctx,it)%view(2)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(2)%update_col(2) = 'event1@hdr'

          isize = 5
          allocate(ctx(idctx,it)%view(3)%update_col(isize))
          ctx(idctx,it)%view(3)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(3)%update_col(2) = 'event1@body'
          ctx(idctx,it)%view(3)%update_col(3) = 'press@body'
          ctx(idctx,it)%view(3)%update_col(4) = 'final_obs_error@errstat'
          ctx(idctx,it)%view(3)%update_col(5) = 'obs_error@errstat'

          isize = 2
          allocate(ctx(idctx,it)%view(4)%update_col(isize))
          ctx(idctx,it)%view(4)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(4)%update_col(2) = 'event1@body'

        else if (j == 2) then
          isize = 4
          allocate(ctx(idctx,it)%view(1)%update_col(isize))
          ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(1)%update_col(2) = 'event1@hdr'
          ctx(idctx,it)%view(1)%update_col(3) = 'stalt@hdr'
          ctx(idctx,it)%view(1)%update_col(4) = 'modoro@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(2)%update_col(isize))
          ctx(idctx,it)%view(2)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(2)%update_col(2) = 'event1@hdr'

          isize = 7
          allocate(ctx(idctx,it)%view(3)%update_col(isize))
          ctx(idctx,it)%view(3)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(3)%update_col(2) = 'event1@body'
          ctx(idctx,it)%view(3)%update_col(3) = 'anflag@body'
          ctx(idctx,it)%view(3)%update_col(4) = 'press@body'
          ctx(idctx,it)%view(3)%update_col(5) = 'final_obs_error@errstat'
          ctx(idctx,it)%view(3)%update_col(6) = 'obs_error@errstat'
          ctx(idctx,it)%view(3)%update_col(7) = 'fg_error@errstat'
          isize = 3
          allocate(ctx(idctx,it)%view(4)%update_col(isize))
          ctx(idctx,it)%view(4)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(4)%update_col(2) = 'event1@body'
          ctx(idctx,it)%view(4)%update_col(3) = 'anflag@body'

        else if (j == 3) then
          isize = 1
          allocate(ctx(idctx,it)%view(1)%update_col(isize))
          ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'

          isize = 1
          allocate(ctx(idctx,it)%view(2)%update_col(isize))
          ctx(idctx,it)%view(2)%update_col(1) = 'status@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(3)%update_col(isize))
          ctx(idctx,it)%view(3)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(3)%update_col(2) = 'event1@body'

          isize = 2
          allocate(ctx(idctx,it)%view(4)%update_col(isize))
          ctx(idctx,it)%view(4)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(4)%update_col(2) = 'event1@body'

        else if (j == 4) then
          isize = 3
          allocate(ctx(idctx,it)%view(1)%update_col(isize))
          ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(1)%update_col(2) = 'event1@hdr'
          ctx(idctx,it)%view(1)%update_col(3) = 'event2@hdr'

          isize = 3
          allocate(ctx(idctx,it)%view(2)%update_col(isize))
          ctx(idctx,it)%view(2)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(2)%update_col(2) = 'event1@hdr'
          ctx(idctx,it)%view(2)%update_col(3) = 'event2@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(3)%update_col(isize))
          ctx(idctx,it)%view(3)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(3)%update_col(2) = 'event1@body'

          isize = 2
          allocate(ctx(idctx,it)%view(4)%update_col(isize))
          ctx(idctx,it)%view(4)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(4)%update_col(2) = 'event1@body'

        else ! No updates otherwise
          ctx(idctx,it)%view(1:decis_nviews(j))%cancel = .TRUE.
          ctx(idctx,it)%view(1:decis_nviews(j))%putdb = .FALSE.
        endif
      enddo ! do it=1,inumt
    enddo
  endif

else if (cdretr == 'REDUN') then

!== Retrievals for "REDUN" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(redun_nviews)
      CALL next_context('REDUN', version=j, nviews=redun_nviews(j))
      do it=1,inumt
        if (j == 1 .or. &
           &j == 3 .or. &
           &j == 4 .or. &
           &j == 5 .or. &
           &j == 6 .or. &
           &j == 7       ) then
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

        if (j == 1) then
          isize = 2
          allocate(ctx(idctx,it)%view(1)%update_col(isize))
          ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(1)%update_col(2) = 'event1@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(2)%update_col(isize))
          ctx(idctx,it)%view(2)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(2)%update_col(2) = 'event1@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(3)%update_col(isize))
          ctx(idctx,it)%view(3)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(3)%update_col(2) = 'event1@body'

          isize = 2
          allocate(ctx(idctx,it)%view(4)%update_col(isize))
          ctx(idctx,it)%view(4)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(4)%update_col(2) = 'event1@body'

        else if (j == 2) then

          isize = 3
          allocate(ctx(idctx,it)%view(3)%update_col(isize))
          ctx(idctx,it)%view(3)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(3)%update_col(2) = 'event1@body'
          ctx(idctx,it)%view(3)%update_col(3) = 'varno@body'

          isize = 3
          allocate(ctx(idctx,it)%view(4)%update_col(isize))
          ctx(idctx,it)%view(4)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(4)%update_col(2) = 'event1@body'
          ctx(idctx,it)%view(4)%update_col(3) = 'varno@body'

        else if (j == 3) then
          isize = 2
          allocate(ctx(idctx,it)%view(1)%update_col(isize))
          ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(1)%update_col(2) = 'event1@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(2)%update_col(isize))
          ctx(idctx,it)%view(2)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(2)%update_col(2) = 'event1@hdr'

          isize = 1
          allocate(ctx(idctx,it)%view(3)%update_col(isize))
          ctx(idctx,it)%view(3)%update_col(1) = 'status@body'

          isize = 1
          allocate(ctx(idctx,it)%view(4)%update_col(isize))
          ctx(idctx,it)%view(4)%update_col(1) = 'status@body'

        else if (j == 4) then
          isize = 2
          allocate(ctx(idctx,it)%view(1)%update_col(isize))
          ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(1)%update_col(2) = 'event1@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(2)%update_col(isize))
          ctx(idctx,it)%view(2)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(2)%update_col(2) = 'event1@hdr'

          isize = 1
          allocate(ctx(idctx,it)%view(3)%update_col(isize))
          ctx(idctx,it)%view(3)%update_col(1) = 'status@body'

          isize = 1
          allocate(ctx(idctx,it)%view(4)%update_col(isize))
          ctx(idctx,it)%view(4)%update_col(1) = 'status@body'

        else if (j == 5) then
          isize = 2
          allocate(ctx(idctx,it)%view(1)%update_col(isize))
          ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(1)%update_col(2) = 'event1@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(2)%update_col(isize))
          ctx(idctx,it)%view(2)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(2)%update_col(2) = 'event1@hdr'

          isize = 1
          allocate(ctx(idctx,it)%view(3)%update_col(isize))
          ctx(idctx,it)%view(3)%update_col(1) = 'status@body'

          isize = 1
          allocate(ctx(idctx,it)%view(4)%update_col(isize))
          ctx(idctx,it)%view(4)%update_col(1) = 'status@body'

        else if (j == 6) then
          isize = 3
          allocate(ctx(idctx,it)%view(1)%update_col(isize))
          ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(1)%update_col(2) = 'event1@hdr'
          ctx(idctx,it)%view(1)%update_col(3) = 'statid@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(2)%update_col(isize))
          ctx(idctx,it)%view(2)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(2)%update_col(2) = 'event1@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(3)%update_col(isize))
          ctx(idctx,it)%view(3)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(3)%update_col(2) = 'event1@body'

          isize = 2
          allocate(ctx(idctx,it)%view(4)%update_col(isize))
          ctx(idctx,it)%view(4)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(4)%update_col(2) = 'event1@body'

        else if (j == 7) then
          isize = 2
          allocate(ctx(idctx,it)%view(1)%update_col(isize))
          ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(1)%update_col(2) = 'statid@hdr'

          isize = 1
          allocate(ctx(idctx,it)%view(2)%update_col(isize))
          ctx(idctx,it)%view(2)%update_col(1) = 'status@hdr'

          isize = 3
          allocate(ctx(idctx,it)%view(3)%update_col(isize))
          ctx(idctx,it)%view(3)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(3)%update_col(2) = 'event1@body'
          ctx(idctx,it)%view(3)%update_col(3) = 'varno@body'

          isize = 3
          allocate(ctx(idctx,it)%view(4)%update_col(isize))
          ctx(idctx,it)%view(4)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(4)%update_col(2) = 'event1@body'
          ctx(idctx,it)%view(4)%update_col(3) = 'varno@body'

        else ! No updates otherwise
          ctx(idctx,it)%view(1:redun_nviews(j))%cancel = .TRUE.
          ctx(idctx,it)%view(1:redun_nviews(j))%putdb = .FALSE.
        endif
      enddo ! do it=1,inumt
    enddo
  endif

else if (cdretr == 'SUFGER') then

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

        if (j == 1) then

          isize = 2
          allocate(ctx(idctx,it)%view(3)%update_col(isize))
          ctx(idctx,it)%view(3)%update_col(1) = 'fg_depar@update'
          ctx(idctx,it)%view(3)%update_col(2) = 'fg_error@errstat'

        else ! No updates otherwise
          ctx(idctx,it)%view(1:sufger_nviews(j))%cancel = .TRUE.
          ctx(idctx,it)%view(1:sufger_nviews(j))%putdb = .FALSE.
        endif
      enddo ! do it=1,inumt
    enddo
  endif

else if (cdretr == 'THINN') then

!== Retrievals for "THINN" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(thinn_nviews)
      CALL next_context('THINN', version=j, nviews=thinn_nviews(j))
      do it=1,inumt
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

        if (j == 1) then
          isize = 2
          allocate(ctx(idctx,it)%view(1)%update_col(isize))
          ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(1)%update_col(2) = 'event1@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(2)%update_col(isize))
          ctx(idctx,it)%view(2)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(2)%update_col(2) = 'event1@hdr'

        else if (j == 2) then
          isize = 2
          allocate(ctx(idctx,it)%view(1)%update_col(isize))
          ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(1)%update_col(2) = 'event1@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(2)%update_col(isize))
          ctx(idctx,it)%view(2)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(2)%update_col(2) = 'event1@hdr'

        else if (j == 3) then
          isize = 2
          allocate(ctx(idctx,it)%view(1)%update_col(isize))
          ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(1)%update_col(2) = 'event1@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(2)%update_col(isize))
          ctx(idctx,it)%view(2)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(2)%update_col(2) = 'event1@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(3)%update_col(isize))
          ctx(idctx,it)%view(3)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(3)%update_col(2) = 'event1@body'

          isize = 2
          allocate(ctx(idctx,it)%view(4)%update_col(isize))
          ctx(idctx,it)%view(4)%update_col(1) = 'status@body'
          ctx(idctx,it)%view(4)%update_col(2) = 'event1@body'

        else if (j == 4) then
          isize = 2
          allocate(ctx(idctx,it)%view(1)%update_col(isize))
          ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(1)%update_col(2) = 'event1@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(2)%update_col(isize))
          ctx(idctx,it)%view(2)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(2)%update_col(2) = 'event1@hdr'

        else if (j == 5) then
          isize = 2
          allocate(ctx(idctx,it)%view(1)%update_col(isize))
          ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(1)%update_col(2) = 'event1@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(2)%update_col(isize))
          ctx(idctx,it)%view(2)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(2)%update_col(2) = 'event1@hdr'

      else if (j == 7) then
          isize = 2
          allocate(ctx(idctx,it)%view(1)%update_col(isize))
          ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(1)%update_col(2) = 'event1@hdr'

          isize = 2
          allocate(ctx(idctx,it)%view(2)%update_col(isize))
          ctx(idctx,it)%view(1)%update_col(1) = 'status@hdr'
          ctx(idctx,it)%view(1)%update_col(2) = 'event1@hdr'

        else ! No updates otherwise
          ctx(idctx,it)%view(1:thinn_nviews(j))%cancel = .TRUE.
          ctx(idctx,it)%view(1:thinn_nviews(j))%putdb = .FALSE.
        endif
      enddo ! do it=1,inumt
    enddo
  endif


else if (cdretr == 'REINI') then

  if (LSCREEN .and. LLECMA) then
    CALL next_context('REINI', nviews=2)
    do it=1,inumt
      ctx(idctx,it)%view(1)%name = 'reini_hdr'
      ctx(idctx,it)%view(1)%ncase = JPCASE_MOBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = 2 ! MLNKH2B-creation: Refers to view#2, where MOBODY exists
      ctx(idctx,it)%view(1)%update_col_flip = .TRUE. ! Means: the update_cols below will NOT be updated
      allocate(ctx(idctx,it)%view(1)%update_col(1))
      ctx(idctx,it)%view(1)%update_col(1) = 'LINKLEN(body)@hdr'

      ctx(idctx,it)%view(2)%name = 'reini_body'
      ctx(idctx,it)%view(2)%ncase = JPCASE_MOBODY
      ctx(idctx,it)%view(2)%update_col_flip = .TRUE. ! Means here: ALL columns will be updated
    enddo ! do it=1,inumt
  endif

!--else if (cdretr == 'xxx') then

endif  

END SUBROUTINE delayed_init

END SUBROUTINE ctxinitdb
