SUBROUTINE ctxinitdb(cdname, cdretr, kversion, knmxupd, knmxenkf, knmxenda, knmxfcdiag)
!*AF 26/07/2010 Added knmxfcdiag to make sure you can define new retrievals 
!*AF            for forecast diagnostics (for Gabor Radnoti)
!*AF Not used yet...

USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE odbmp
USE yomdb
USE context
USE str, only : tolower, toupper
USE odbshared , only : maxvarlen
USE YOMCOCTP, only   : NGTHRB, NSTRESAT, NSATEM, NALLSKY, NSSMI, NSCATT ,&
 & NSATOB, NRADAR, NLIMB, NRADA1, NSMOS, NGBRAD, NRADRR, NGPSRO, NRAINGG
USE yomct0, only     : LSCREEN, NCONF, LECMWF, L_OOPS
USE yomvar, only     : NUPTRA, LTOVSCV, LENDA, LCLDSINK
USE yomcma, only     : NRESUPD
USE yomgrib, only    : NENSFNB
USE ENKF_MIX, only   : LENKF,NSIZE_ENSEMBLE
USE YOMVAR   , ONLY  : LMONITOR_OBSTATFC
USE OML_MOD , ONLY   : OML_MAX_THREADS

implicit none

#include "append_num.h"

#include "abortdb.intfb.h"
#include "obsproc_init.intfb.h"

character(len=*), intent(in) :: cdname, cdretr
INTEGER(KIND=JPIM), intent(in) :: kversion, knmxupd, knmxenkf, knmxenda, knmxfcdiag
TYPE nameid_t
  SEQUENCE
  CHARACTER(len=maxvarlen) :: name
  INTEGER(KIND=JPIM)       :: id
  INTEGER(KIND=JPIM)       :: version
  character(len=maxvarlen) :: viewname
  logical                  :: obsort_mask
  character(len=maxvarlen) :: hdr2body_view
END TYPE nameid_t

INTEGER(KIND=JPIM), parameter :: imult = 100

INTEGER(KIND=JPIM) :: idctx, j, jj, jjssa, inumt_actual

TYPE(nameid_t) :: tables(37 + knmxupd)
TYPE(nameid_t) :: enda_tables(knmxenda), fcdiag_tables(knmxfcdiag)
logical :: LLretr
logical :: LLdbifs, LLtranslator, LLssa, LLdbifs_METEO
logical :: LLECMA, LLCCMA, LLECMASCR
logical :: LLminim, LLtraj

character(len=*), parameter ::    obsort_ = 'OBSORT_'
character(len=*), parameter ::    obsortca_ = 'OBSORTCA_'
character(len=6)            ::    matchup_prefix_ = '' ! set to ecmwf_ string at ECMWF
character(len=4) ssa_case(2)
character(len=5) ssa_retr(2)
logical ssa_putdb(size(ssa_retr))

CHARACTER(len=4) :: strj
REAL(KIND=JPRD) :: ZHOOK_HANDLE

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
endif

LLretr = .FALSE.
if (len(cdretr) > 0) then
  LLretr = (cdretr(1:1) /= ' ')
endif

inumt_actual = inumt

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
      ctx(idctx,it)%addr         =  0
      nullify(ctx(idctx,it)%view)
    enddo
  enddo
  NMAXCTX = 0
endif

tables( 1) = nameid_t('SAT', JPCASE_SATHDR, 0, 'sat', .TRUE., ' ')

tables( 2) = nameid_t('MODSURF', JPCASE_SATHDR, 0, 'modsurf', .TRUE., ' ')

tables( 3) = nameid_t('HDR', JPCASE_ROBHDR, 0, 'hdr', .TRUE., 'hdr2body')

tables( 4) = nameid_t('BODY', JPCASE_ROBODY, 0, 'body', .TRUE., ' ')

tables( 5) = nameid_t('ERRSTAT', JPCASE_ROBODY, 0, 'errstat', .TRUE., ' ')

tables( 6) = nameid_t('AUXILIARY', JPCASE_ROBHDR, 0, 'auxiliary', .TRUE., 'hdr2_auxiliary_body')

tables( 7) = nameid_t('AUXILIARY_BODY', JPCASE_ROBODY, 0, 'auxiliary_body', .TRUE., ' ')

tables( 8) = nameid_t('RADIANCE', JPCASE_ROBHDR,  0, 'radiance', .TRUE., 'hdr2radiance_body')

tables( 9) = nameid_t('ALLSKY', JPCASE_SATHDR,  NSSMI*IMULT +  NALLSKY, 'allsky', .TRUE., 'hdr2allsky_body')

tables(10) = nameid_t('SATHDR', JPCASE_SATHDR, NSTRESAT*IMULT + NSATEM, 'resat', .TRUE., 'hdr2resat_averaging_kernel')

tables(11) = nameid_t('SATHDR', JPCASE_SATHDR,      0*IMULT + NSATOB, 'satob', .TRUE., ' ')

tables(12) = nameid_t('SATHDR', JPCASE_SATHDR,      0*IMULT + NSCATT, 'scatt', .TRUE., 'hdr2scatt_body')

tables(13) = nameid_t('SATHDR', JPCASE_SATHDR,  NSSMI*IMULT + NALLSKY, 'ssmi', .TRUE., ' ')

tables(14) = nameid_t('SATHDR', JPCASE_SATHDR,      0*IMULT + NRADAR, 'radar_station', .TRUE., ' ')

tables(15) = nameid_t('SATHDR', JPCASE_SATHDR, NRADA1*IMULT + NRADAR, 'radar', .TRUE., 'hdr2radar_body')

tables(16) = nameid_t('SATBODY', JPCASE_SATBODY,      0*IMULT + NSCATT, 'scatt_body', .TRUE., ' ')

tables(17) = nameid_t('SATBODY', JPCASE_SATBODY,  NSSMI*IMULT + NALLSKY, 'ssmi_body', .TRUE., ' ')

tables(18) = nameid_t('SATBODY', JPCASE_SATBODY, NRADA1*IMULT + NRADAR, 'radar_body', .TRUE., ' ')

tables(19) = nameid_t('INDEX' , JPCASE_ROBHDR ,  0, 'index', .TRUE., ' ')

tables(20) = nameid_t('SATHDR', JPCASE_SATHDR,      0*IMULT + NLIMB, 'limb', .TRUE., ' ')

tables(21) = nameid_t('RESAT_AVERAGING_KERNEL', JPCASE_SATBODY, NSTRESAT*IMULT + NSATEM, 'resat_averaging_kernel', .TRUE., ' ')

tables(22) = nameid_t('ALLSKY_BODY', JPCASE_SATBODY, NSSMI*IMULT + NALLSKY, 'allsky_body', .TRUE., ' ')

tables(23) = nameid_t('CLOUD_SINK', JPCASE_SATHDR, 0, 'cloud_sink', .TRUE., ' ')

tables(24) = nameid_t('GBRAD', JPCASE_SATHDR,  NRADRR*IMULT + NGBRAD, 'gbrad', .TRUE., 'hdr2gbrad_body')

tables(25) = nameid_t('GBRAD_BODY', JPCASE_SATBODY, NRADRR*IMULT + NGBRAD, 'gbrad_body', .TRUE., ' ')

tables(26) = nameid_t('SATHDR', JPCASE_SATHDR, NSMOS*IMULT + NSATEM, 'smos', .TRUE., ' ')

tables(27) = nameid_t('RADIANCE_BODY', JPCASE_SATBODY, 0, 'radiance_body', .TRUE., ' ')

tables(28) = nameid_t('COLLOCATED_IMAGER_INFORMATION', JPCASE_SATHDR, NGTHRB*IMULT + NSATEM , &
              &    'collocated_imager_information', .TRUE., ' ')

tables(29) = nameid_t('SATHDR', JPCASE_SATHDR,  NGPSRO*IMULT + NLIMB, 'gnssro', .TRUE., 'hdr2gnssro_body')

tables(30) = nameid_t('SATBODY', JPCASE_SATBODY, NGPSRO*IMULT + NLIMB, 'gnssro_body', .TRUE., ' ')

tables(31) = nameid_t('CONV', JPCASE_SATHDR,  0, 'conv', .TRUE., 'hdr2conv_body')

tables(32) = nameid_t('CONV_BODY', JPCASE_SATBODY, 0, 'conv_body', .TRUE., ' ')

tables(33) = nameid_t('RAINGG', JPCASE_SATHDR,  NRADRR*IMULT + NRAINGG, 'raingg', .TRUE., 'hdr2raingg_body')

tables(34) = nameid_t('RAINGG_BODY', JPCASE_SATBODY, NRADRR*IMULT + NRAINGG, 'raingg_body', .TRUE., ' ')

tables(35) = nameid_t('AEOLUS_HDR', JPCASE_ROBHDR, 0, 'aeolus_hdr', .TRUE., ' ')

tables(36) = nameid_t('AEOLUS_AUXMET', JPCASE_SATHDR, 0, 'aeolus_auxmet', .TRUE., ' ')

tables(37) = nameid_t('AEOLUS_L2C', JPCASE_SATHDR, 0, 'aeolus_l2c', .TRUE., ' ')


jj = 0
do j=size(tables)-knmxupd+1, size(tables)
  jj = jj + 1
  tables(j) = nameid_t(' ', JPCASE_ROBODY, 0, ' ', .TRUE., ' ')
  CALL append_num(tables(j)%name, 'UPDATE_', jj)
  CALL append_num(tables(j)%viewname, 'update_', jj)
enddo


if (LMONITOR_OBSTATFC) then
  jj = 0
  do j=1, size(fcdiag_tables)
    jj = jj + 1
    fcdiag_tables(j) = nameid_t(' ', JPCASE_ROBODY, 0, ' ', .TRUE., ' ')
    CALL append_num(fcdiag_tables(j)%name, 'OBSTATFC_', jj)
    CALL append_num(fcdiag_tables(j)%viewname, 'obstatfc_', jj)
  enddo
endif

if (ODBMP_myproc == 1) then
  write(0,*) ODBMP_myproc,' : "'//trim(cdname)//'" : '//&
   & 'LSCREEN, LTOVSCV, NUPTRA, NRESUPD, NCONF, $nmxupd=, $nmxenkf=, knmxenda= ',&
   & LSCREEN, LTOVSCV, NUPTRA, NRESUPD, NCONF, knmxupd, knmxenkf, knmxenda 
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

  do j=1,size(ssa_case)
    CALL next_context('SSA', version=j, nviews=2) ! SSA-analysis
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'ssa_robhdr_'//ssa_case(j)
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = -2           ! MLNKH2B-creation: Refers to view#4, where ROBODY exists

      ctx(idctx,it)%view(2)%name = 'ssa_robody_'//ssa_case(j)
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY

      ctx(idctx,it)%view(1:2)%putdb = .TRUE.
    enddo ! do it=1,inumt_actual
  enddo ! do j=1,size(ssa_case)

  do j=1,size(ssa_case)
    CALL next_context('SSAFB', version=j, nviews=1) ! SSA-analysis
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'ssafb_surfbody_'//ssa_case(j)
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
      ctx(idctx,it)%view(1)%putdb = .TRUE.
    enddo ! do it=1,inumt_actual
  enddo ! do j=1,size(ssa_case)

 CALL next_context('NESDIS', version=1, nviews=1) ! get NESDIS data for SNOW analysis
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'nesdis_get'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%putdb = .TRUE.
    enddo ! do it=1,inumt_actual
endif

!== Retrieval "SETTC"

if (LLdbifs) then
  CALL next_context('SETTC', version=0, nviews=2)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'robhdr_tc'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#4, where ROBODY exists

    ctx(idctx,it)%view(2)%name = 'robody_tc'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY

    ctx(idctx,it)%view(1:2)%putdb = .FALSE.
  enddo
endif

!== Retrieval "MKGLOBSTAB"

if (LLdbifs) then
  CALL next_context('MKGLOBSTAB', nviews=2)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'mkglobstab'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(2)%name = 'mkglobstab_gpsro'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBDDR
    ctx(idctx,it)%view(1:2)%putdb = .TRUE.
  enddo
endif

!== Retrieval "SETUP_TOVSCV"

if (LLdbifs) then
  if (lcldsink) then
    if (l_oops) call abortdb('CTXINITDB','LCLDSINK=true not working for OOPS for >CY46',0)
    CALL next_context('SETUP_TOVSCV', nviews=3)
    do it=1,inumt_actual
  ! This mkglobstab is only for alignment, should be removed later /AF,MH
      ctx(idctx,it)%view(1)%name = 'mkglobstab'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
      ctx(idctx,it)%view(2)%name = 'setup_tovscv'
      ctx(idctx,it)%view(2)%ncase = JPCASE_SATPRED
      ctx(idctx,it)%view(3)%name = 'setup_tovscv_cloud_sink'
      ctx(idctx,it)%view(3)%ncase = JPCASE_SATHDR
      ctx(idctx,it)%view(1:3)%putdb = .FALSE.
    enddo
  else
    CALL next_context('SETUP_TOVSCV', nviews=2)
    do it=1,inumt_actual
!   This mkglobstab is only for alignment, should be removed later /AF,MH
      ctx(idctx,it)%view(1)%name = 'mkglobstab'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
      ctx(idctx,it)%view(2)%name = 'setup_tovscv'
      ctx(idctx,it)%view(2)%ncase = JPCASE_SATPRED
      !!ctx(idctx,it)%view(3)%name = 'setup_tovscv_cloud_sink'    !! not working at CY46 for OOPS
      !!ctx(idctx,it)%view(3)%ncase = JPCASE_SATHDR
      !!ctx(idctx,it)%view(1:3)%putdb = .FALSE.
      ctx(idctx,it)%view(1:2)%putdb = .FALSE.
    enddo
  endif
endif


!== Retrieval "NON_REPROD_SEQNO"

CALL next_context('NON_REPROD_SEQNO',version=0)
do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'non_reprod_seqno'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
enddo

!== Retrieval "UNIQUE_REPORTNO"

CALL next_context('UNIQUE_REPORTNO', version=0)
do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'unique_reportno'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
enddo

!== Retrieval "OBATABS"

if (LLdbifs) then
  CALL next_context('OBATABS', version=0)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'obatabs_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo
endif

!== Special METEO_FRANCE

if (LLdbifs_METEO) then

  CALL next_context('MANDALAY', version=0, nviews=2)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'manda_gene_hdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2

    ctx(idctx,it)%view(2)%name = 'manda_gene_body'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo

  CALL next_context('SMALL',version=0)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'small'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo

  CALL next_context('EXTRTOVS', version=0, nviews=2)  ! French O/I only
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'extrtovs_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists
  
    ctx(idctx,it)%view(2)%name = 'extrtovs_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo

  CALL next_context('MONITOR',version=0,nviews=3)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'moni_loco'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists
  
    ctx(idctx,it)%view(2)%name = 'moni_wagon'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY

    ctx(idctx,it)%view(3)%name = 'moni_loco_rad'
    ctx(idctx,it)%view(3)%ncase = JPCASE_SATHDR
  enddo

  CALL next_context('CYCLE_BIASPREP', version=0, nviews=4)  ! French O/I only
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'cycle_biasprep_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists
  
    ctx(idctx,it)%view(2)%name = 'cycle_biasprep_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  
    ctx(idctx,it)%view(3)%name = 'cycle_biasprep_sathdr'
    ctx(idctx,it)%view(3)%ncase = JPCASE_SATHDR

    ctx(idctx,it)%view(4)%name = 'cycle_biasprep_satpred'
    ctx(idctx,it)%view(4)%ncase = JPCASE_SATPRED
  enddo

endif  ! fin special METEO_FRANCE

!== Retrieval "CARACO"

if (LLdbifs_METEO) then
  CALL next_context('CARACO', version=0, nviews=1)   ! French O/I only
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'caraco_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo
endif

!== Retrieval "CALICO"

if (LLdbifs_METEO) then
  CALL next_context('CALICO', version=0, nviews=2)   ! French O/I only
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'calico_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2

    ctx(idctx,it)%view(2)%name = 'calico_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo
endif

!== Retrieval "CAREDO"

if (LLdbifs_METEO) then
  CALL next_context('CAREDO', version=0, nviews=2)   ! French O/I only
  do it=1,inumt
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'caredo_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2

    ctx(idctx,it)%view(2)%name = 'caredo_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo
  CALL next_context('CAREDO2', version=0, nviews=1)   ! French O/I only
  do it=1,inumt
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'caredo_robhdr_2'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo
endif

!== Retrieval "HRETR" for CANARI (separated from other parts for simplicity)

if (LLdbifs_METEO) then
  CALL next_context('HRETR_CA', version=0, nviews=3)   ! French O/I only
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'robhdr_screen'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2
    ctx(idctx,it)%view(1)%create_mbodyjobs = .TRUE.

    ctx(idctx,it)%view(2)%name = 'hretr_canari_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY

    ctx(idctx,it)%view(3)%name = 'robhdr_screen_conv'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBSU
  enddo
endif

!== Retrieval "HOP" for CANARI (separated from other parts for simplicity)

if (LLdbifs_METEO) then
  CALL next_context('HOP_CA', version=0, nviews=3)   ! French O/I only
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'hop_canari_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2
    ctx(idctx,it)%view(1)%create_mbodyjobs = .TRUE.

    ctx(idctx,it)%view(2)%name = 'hop_canari_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
    ctx(idctx,it)%view(3)%name = 'hop_canari_conv'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBSU
  enddo
endif

!== Retrieval "CANCER"

if (LLdbifs_METEO) then
  CALL next_context('CANCER', version=0, nviews=2)   ! French O/I only
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'cancer_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2

    ctx(idctx,it)%view(2)%name = 'cancer_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo
endif

!== Retrieval "CAIFC1"

if (LLdbifs_METEO) then
  CALL next_context('CAIFC1')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'caifc1'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
  enddo
endif

!== Retrieval "CAVISO"

if (LLdbifs_METEO) then
  CALL next_context('CAVISO', version=0, nviews=2)   ! French O/I only
  do it=1,inumt_actual  
    ctx(idctx,it)%view(1)%name = 'caviso_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2

    ctx(idctx,it)%view(2)%name = 'caviso_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo
endif

!== Retrieval "CANTIK"

if (LLdbifs_METEO) then
  CALL next_context('CANTIK', version=0, nviews=2)   ! French O/I only
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'cantik_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2

    ctx(idctx,it)%view(2)%name = 'cantik_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo
endif

!== Retrieval "CANACO"

if (LLdbifs_METEO) then
  CALL next_context('CANACO', version=0, nviews=2)   ! French O/I quality control only
  do it=1,inumt_actual
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'canaco_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2

    ctx(idctx,it)%view(2)%name = 'canaco_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo
endif

!== Retrieval "CAPOTX"

if (LLdbifs_METEO) then
  do j=0,1
    CALL next_context('CANADA', version=j, nviews=2)   ! French O/I quality control only
    do it=1,inumt_actual
      ctx(idctx,it)%replicate_PE = -1
      ctx(idctx,it)%view(1)%name = 'canada_robhdr'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = 2

      ctx(idctx,it)%view(2)%name = 'canada_robody'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY

      if (j==0) ctx(idctx,it)%view(1:2)%putdb = .FALSE. ! contrôle de qualité
    enddo
  enddo
endif

!== Retrieval "CARNAK"

if (LLdbifs_METEO) then
  CALL next_context('CARNAK')   ! French O/I quality control only
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'carnak'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
  enddo
endif

!== Retrieval "CARCFO"

if (LLdbifs_METEO) then
  CALL next_context('CARCFO')   ! French O/I only
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'carcfo'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
  enddo
endif

!== Retrieval "OBS_BOXES"

if (LLdbifs) then
  CALL next_context('OBS_BOXES')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'obs_boxes'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo
endif

!== Retrieval "SUOBSADDR"

if (LLdbifs) then
  CALL next_context('SUOBSADDR')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'suobsaddr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo
endif

!== Retrieval "SUGOMS"

if (LLdbifs) then
  CALL next_context('SUGOMS')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'sugoms'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo
endif

!== Retrieval "OBSHOR"

if (LLdbifs) then
  CALL next_context('OBSHOR')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'obshor'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo
endif

!== Retrieval "GETSATID", "GETSATOBID" and "GETLIMBID"

if (LLdbifs) then
  CALL next_context('GETSATID')
  do it=1,inumt_actual
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'getsatid'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('GETSATOBID')
  do it=1,inumt_actual
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'getsatobid'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('GETLIMBID')
  do it=1,inumt_actual
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'getlimbid'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('GETSATID_RESAT')
  do it=1,inumt_actual
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'getsatid_resat'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('GETAIREPID')
  do it=1,inumt_actual
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'getairepid'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('GETGBRADID')
  do it=1,inumt_actual
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'getgbradid'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('GETRSONDEID')
  do it=1,inumt_actual
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'getrsondeid'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('GETSFCOBSID')
  do it=1,inumt_actual
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'getsfcobsid'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

endif

!== Retrieval "SUOBAREA", "SUOBAREA_SAT", "SUOBAREA_SATOB", and "SUOBAREA_LIMB"

if (LLdbifs) then
  CALL next_context('SUOBAREA')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'suobarea'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo

  CALL next_context('SUOBAREA_SAT')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'suobarea_sat'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo

  CALL next_context('SUOBAREA_SATOB')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'suobarea_satob'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo

  CALL next_context('SUOBAREA_LIMB')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'suobarea_limb'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo

  CALL next_context('SUOBAREA_SCATT')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'suobarea_scatt'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo


endif
   
!== Retrieval TIME_INFO
if ((LLdbifs .or. LLssa).or.(.not.LECMWF).or.(LLtranslator)) then
  CALL next_context('TIME_INFO', version=0) ! for READOBA
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'time_numtsl'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBDDR
  enddo
  CALL next_context('TIME_INFO', version=1) ! for READOBA
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'time_info'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo
endif

!== Retrieval STAT_OBS
if ((LLdbifs .or. LLssa).or.(.not.LECMWF).or.(LLtranslator)) then
  CALL next_context('STAT_OBS', version=1)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'stat_obs_1'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo
  CALL next_context('STAT_OBS', version=2)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'stat_obs_2'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo
  CALL next_context('STAT_OBS', version=3)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'stat_obs_3'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%putdb = .FALSE.
    ctx(idctx,it)%replicate_PE  = -1            ! gather global statistics
  enddo
endif

if ((LLdbifs .or. LLssa).or.(.not.LECMWF).or.(LLtranslator)) then
  CALL next_context('EXP_INFO', version=1)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name  = 'exp_info_1'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%replicate_PE  = -1            ! everybody needs to know the andate, antime, number of timeslot, etc.
  enddo
endif

!== Obtaining poolmask

if (LLdbifs) then
  do j=1,2
    CALL next_context('POOLMASK', version=j)
    do it=1,inumt_actual
      CALL append_num(ctx(idctx,it)%view(1)%name, 'poolmask_', j)
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
      ctx(idctx,it)%view(1)%putdb = .FALSE.
    enddo
  enddo
endif

!== Poolmask-filling & subsequent @desc-update

!*AFif (LLtranslator) then
CALL next_context('GATHER4POOLMASK', nviews=2)
do it=1,inumt_actual
  ctx(idctx,it)%view(1)%name = 'gather4poolmask'
  ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  ctx(idctx,it)%view(1)%putdb = .FALSE.

  ctx(idctx,it)%view(2)%name = 'gather4poolmask_counts'
  ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  ctx(idctx,it)%view(2)%putdb = .FALSE.
enddo

  CALL next_context('UPDATE_DESC', version=1)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'update_desc_1'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo
!*AFendif

!== Get timeslots (from 'tslot@index') for constructing timeslot_index-table from scratch

!*AFif (LLtranslator) then
if (LLECMA .or. LLCCMA) then
  CALL next_context('TSLOT')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'tslot'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo
endif

!== Reproducible sequence numbers

if (LLtranslator .and. (LLECMA .or. LLECMASCR)) then
  do j=1,5
    CALL next_context('REPROD_SEQNO', version=j)
    do it=1,inumt_actual
      ctx(idctx,it)%replicate_PE = -1
      CALL append_num(ctx(idctx,it)%view(1)%name, 'reprod_seqno_', j);
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    enddo
  enddo
endif

!== Date and time

!*AFif (LLtranslator) then
if (LLECMA .or. LLCCMA) then
  CALL next_context('DATE_AND_TIME')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'date_time'
    CALL tolower(ctx(idctx,it)%view(1)%name)
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo
endif

!== OBSCOUNT(s)
if (LLECMA) then
  do j=1,2
    CALL next_context('OBSCOUNT', version=j)
    do it=1,inumt_actual
      CALL append_num(ctx(idctx,it)%view(1)%name, 'obscount_', j);
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
      ctx(idctx,it)%replicate_PE = -1
      ctx(idctx,it)%view(1)%putdb = .FALSE.
    enddo
  enddo
endif

!== 'MATCHUP' related views (only CCMA & ECMA involved)

if (LLCCMA) then
  if (LECMWF) matchup_prefix_ = 'ecmwf_'
  CALL next_context('MATCHUP_SENSORLIST')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'matchup_sensorlist'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('MATCHUP_HDR')
  do it=1,inumt_actual
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = trim(matchup_prefix_)//'matchup_hdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('MATCHUP_GBRAD', version=0)
  do it=1,inumt_actual
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = trim(matchup_prefix_)//'matchup_gbrad'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('MATCHUP_RAINGG', version=0)
  do it=1,inumt_actual
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = trim(matchup_prefix_)//'matchup_raingg'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('MATCHUP_BODY')
  do it=1,inumt_actual
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = trim(matchup_prefix_)//'matchup_body'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('MATCHUP_HPRIOR')
  do it=1,inumt_actual
    ctx(idctx,it)%PEvar = '$pe'
    CALL append_num(ctx(idctx,it)%view(1)%name, 'matchup_hprior_', NSIZE_ENSEMBLE);
!    ctx(idctx,it)%view(1)%name = 'matchup_hprior'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('MATCHUP_SAT', version=NGTHRB*imult + NSATEM)
  do it=1,inumt_actual
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = trim(matchup_prefix_)//'matchup_atovs_pred'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('MATCHUPSINK', version=NGTHRB*imult + NSATEM)
  do it=1,inumt_actual
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = trim(matchup_prefix_)//'matchupsink'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo
  
  CALL next_context('MATCHUP_AEOLUS_L2C', version=0)
  do it=1,inumt_actual
     ctx(idctx,it)%PEvar = '$pe'
     ctx(idctx,it)%view(1)%name = trim(matchup_prefix_)//'matchup_aeolus_l2c'
     ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
     ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('MATCHUP_ALLSKY_BODY', version=0)
  do it=1,inumt_actual
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = trim(matchup_prefix_)//'matchup_allsky_body'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  do j=1,knmxupd
    CALL next_context('MATCHUP_UPDATE', version=j)
    do it=1,inumt_actual
      ctx(idctx,it)%PEvar = '$pe'
      CALL append_num(ctx(idctx,it)%view(1)%name, trim(matchup_prefix_)//'matchup_update_', j)
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
      ctx(idctx,it)%view(1)%putdb = .FALSE.
    enddo
  enddo

elseif (LLECMA) then
  if (LECMWF) matchup_prefix_ = 'ecmwf_'
  CALL next_context('MATCHUP_PROCID')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'matchup_procid'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('MATCHUP_HDR')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = trim(matchup_prefix_)//'matchup_hdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo

  CALL next_context('MATCHUP_GBRAD')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = trim(matchup_prefix_)//'matchup_gbrad'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo

  CALL next_context('MATCHUP_RAINGG')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = trim(matchup_prefix_)//'matchup_raingg'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo

  CALL next_context('MATCHUP_BODY')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = trim(matchup_prefix_)//'matchup_body'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
  enddo

  CALL next_context('MATCHUP_HPRIOR')
<<<<<<< HEAD:src/odb/cma2odb/ctxinitdb.F90
  if (ODBMP_myproc == 1) write(0,*) 'NSIZE_ENSEMBLE ',NSIZE_ENSEMBLE
=======
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/ctxinitdb.F90
  do it=1,inumt_actual
    CALL append_num(ctx(idctx,it)%view(1)%name, 'matchup_hprior_', NSIZE_ENSEMBLE);
!    ctx(idctx,it)%view(1)%name = 'matchup_hprior'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
  enddo

  CALL next_context('MATCHUP_SAT', version=NGTHRB*imult + NSATEM)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = trim(matchup_prefix_)//'matchup_atovs_pred'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo

  CALL next_context('MATCHUPSINK', version=NGTHRB*imult + NSATEM)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = trim(matchup_prefix_)//'matchupsink'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo

  CALL next_context('MATCHUP_AEOLUS_L2C', version=0)
  do it=1,inumt_actual
     ctx(idctx,it)%view(1)%name = trim(matchup_prefix_)//'matchup_aeolus_l2c'
     ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
  enddo

  CALL next_context('MATCHUP_ALLSKY_BODY', version=0)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = trim(matchup_prefix_)//'matchup_allsky_body'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
  enddo

  do j=1,knmxupd
    CALL next_context('MATCHUP_UPDATE', version=j)
    do it=1,inumt_actual
      CALL append_num(ctx(idctx,it)%view(1)%name, trim(matchup_prefix_)//'matchup_update_', j)
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
    enddo
  enddo

endif

!== 'REVMATCHUP' related views (only CCMA & ECMA involved)

if (LLECMA) then
  CALL next_context('ADJUST_DISTRIBID')
  do it=1,inumt_actual
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'adjust_distribid'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo
  CALL next_context('REVMATCHUP_HDR')
  do it=1,inumt_actual
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = 'revmatchup_hdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

  CALL next_context('REVMATCHUP_BODY')
  do it=1,inumt_actual
    ctx(idctx,it)%PEvar = '$pe'
    ctx(idctx,it)%view(1)%name = 'revmatchup_body'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo

elseif (LLCCMA) then
  CALL next_context('ADJUST_DISTRIBID')
  do it=1,inumt_actual
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'adjust_ccma_distribid'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo
  CALL next_context('REVMATCHUP_HDR')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'revmatchup_hdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo

  CALL next_context('REVMATCHUP_BODY')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'revmatchup_body'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
  enddo
endif

!== ECMASCR -> ECMA with BUFR-data presence
!== ECMA    -> ECMA with BUFR-data presence
if (LLtranslator .and. (LLECMASCR .or. LLECMA)) then
  j = 1
  CALL next_context('UPDATE_HDR', version=j)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'update_hdr_1'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo

  j = 0
  CALL next_context('CHECK_LINKSDB', version=j)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'check_linksdb'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(1)%putdb = .FALSE.
  enddo
endif

if (LLtranslator .and. (LLECMA .or. LLECMASCR)) then
  j = 2
  CALL next_context('UPDATE_HDR', version=j)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'update_hdr_2'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo

  j = 3
  CALL next_context('UPDATE_HDR', version=j, nviews=2)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'update_hdr_3'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = -2          ! MLNKH2B-creation: Refers to view#2, where ROBODY exists
                                ! The minus sign means that we calculate MLNKH2B from seqno@hdr (MDBONM)
                                ! by matching up ROBHDR(:,MDBONM) with ROBODY(:,MDBONM) ... see ctxgetdb.F90
                                ! and are not using body.len@hdr (i.e. we would have had ...%mlnkh2b = +2)
                                ! see also file ctxgetdb.F90 for more discussion of whether + or -
    ctx(idctx,it)%view(2)%name = 'update_body_3'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo

  j = 4
  CALL next_context('UPDATE_HDR', version=j)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'update_hdr_4'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo
endif

if (LLECMA) then
  CALL next_context('INIT_TABLES', version=1, nviews=2)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'links_sat'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(2)%name = 'update_links_radiance'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBHDR
  enddo
    
  CALL next_context('INIT_TABLES', version=2, nviews=2)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'links_body'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(2)%name = 'update_links_allsky'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo

   CALL next_context('INIT_TABLES', version=3, nviews=1)
   do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'links_aeolus_hdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo

endif

if (LLECMA) then
  CALL next_context('INIT_AUXILIARY', version=1, nviews=1)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'links_auxiliary'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo

  CALL next_context('INIT_AUXILIARY', version=2, nviews=1)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'update_links_auxiliary'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo
endif

if (LLECMA) then
  do j=1,knmxupd
    CALL next_context('INIT_UPDATE', version=j)
    do it=1,inumt_actual
      CALL append_num(ctx(idctx,it)%view(1)%name, 'init_update_', j)
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    enddo
  enddo

  do j=1,knmxupd
    CALL next_context('INIT_UPDATE', version=j)
    do it=1,inumt_actual
      CALL append_num(ctx(idctx,it)%view(1)%name, 'init_update_', j)
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
    enddo
  enddo

  CALL next_context('INIT_GBRAD', version=1, nviews=1)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'links_gbrad'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo

  CALL next_context('INIT_GBRAD', version=2, nviews=1)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'update_links_gbrad'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo

  CALL next_context('INIT_RAINGG', version=1, nviews=1)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'links_raingg'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo

  CALL next_context('INIT_RAINGG', version=2, nviews=1)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'update_links_raingg'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo

  CALL next_context('INIT_MODSURF', version=1, nviews=1)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'links_modsurf'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo

  CALL next_context('INIT_SURFBODY_FEEDBACK', version=1, nviews=1)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'links_surfbody_feedback'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo

endif

if (LLECMA .AND. LENDA) then
  CALL next_context('STORE_ENDA', version=0, nviews=1)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'store_enda'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
  enddo
  CALL next_context('STORE_ENDA', version=1, nviews=1)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'links_ensemble'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo
endif

if (LLCCMA .AND. .NOT. LSCREEN .AND. LENKF ) then
   CALL next_context('UPDATE_HPRIOR', version=0, nviews=1)
   do it=1,inumt_actual
     CALL append_num(ctx(idctx,it)%view(1)%name, 'update_hprior_', NENSFNB);
     ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
   enddo
endif
! AF
if (LLECMA) then
do j=1, size(fcdiag_tables)
      CALL next_context(trim(fcdiag_tables(j)%name), version=0, nviews=1)
      do it=1,inumt_actual
        ctx(idctx,it)%view(1)%name  = trim(fcdiag_tables(j)%viewname)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
      enddo
enddo
endif
! AF

!== 'GRID_DISTRIBUTE' related views (only ECMA & CCMA involved)
if ((LLCCMA .or. LLECMA)) then
  CALL next_context('GRID_DISTRIBUTE', version=0, nviews=1)
  do it=1,inumt_actual
!*AF    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'robhdr_grid_distribute'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo
endif
! END AF

!*AF

!== 'OBSORT' related views (only ECMA & ECMASCR involved)

if (LLtranslator .and. (LLECMA .or. LLECMASCR)) then
  CALL next_context('OBSORT', version=0, nviews=2)
  do it=1,inumt_actual
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'robhdr_obsort'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(2)%name = 'mobhdr_obsort'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(2)%nghost = 2 ! Two ghost columns for integer (lat,lon) in OBSORT-routines
  enddo
endif

if (LLtranslator .and. (LLECMA .or. LLECMASCR)) then
  CALL next_context('OBSORT', version=2, nviews=2)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'robhdr_obsort'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(2)%name = 'mobhdr_obsort'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(2)%nghost = 2 ! Two ghost columns for integer (lat,lon) in OBSORT-routines
  enddo
endif


!== "OBSORT_" -retrievals (only ECMA & ECMASCR involved)

if (LLtranslator .and. (LLECMA .or. LLECMASCR)) then
  do j=1,size(tables)
    if (.not.tables(j)%obsort_mask) cycle
    if (tables(j)%hdr2body_view /= ' ') then
      ! Load-balanced shuffle
      CALL next_context(obsort_//trim(tables(j)%name), version=tables(j)%version, nviews=2)
      do it=1,inumt_actual
        ctx(idctx,it)%PEvar     = '$pe'
        ctx(idctx,it)%view(1)%name  = 'obsort_'//trim(tables(j)%viewname)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
        ctx(idctx,it)%view(2)%name  = 'obsort_'//trim(tables(j)%hdr2body_view)
        ctx(idctx,it)%view(2)%ncase = JPCASE_SATHDR
        if (tables(j)%name /= 'HDR') then
          ctx(idctx,it)%view(2)%addview_abort = .FALSE. ! Be resilient to missing (satellite specific) SQLs
        endif
        ctx(idctx,it)%view(1:2)%putdb = .FALSE.
      enddo

      ! Non-load-balanced shuffle
      CALL next_context('GETACTIVE_'//trim(tables(j)%name), version=tables(j)%version, nviews=2)
      do it=1,inumt_actual
        ctx(idctx,it)%view(1)%name  = 'getactive_'//trim(tables(j)%viewname)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
        ctx(idctx,it)%view(2)%name  = 'getactive_'//trim(tables(j)%hdr2body_view)
        ctx(idctx,it)%view(2)%ncase = JPCASE_SATHDR
        if (tables(j)%name /= 'HDR') then
          ctx(idctx,it)%view(2)%addview_abort = .FALSE. ! Be resilient to missing (satellite specific) SQLs
        endif
        ctx(idctx,it)%view(1:2)%putdb = .FALSE.
      enddo

    else
      ! Load-balanced shuffle
      CALL next_context(obsort_//trim(tables(j)%name), version=tables(j)%version)
      do it=1,inumt_actual
        ctx(idctx,it)%PEvar     = '$pe'
        ctx(idctx,it)%view(1)%name = obsort_//trim(tables(j)%viewname)
        CALL tolower(ctx(idctx,it)%view(1)%name)
        ctx(idctx,it)%view(1)%ncase  = JPCASE_ROBSU
        ctx(idctx,it)%view(1)%putdb = .FALSE.
      enddo

      ! Non-load balanced shuffle
      CALL next_context('GETACTIVE_'//trim(tables(j)%name), version=tables(j)%version)
      do it=1,inumt_actual
        ctx(idctx,it)%view(1)%name = 'getactive_'//trim(tables(j)%viewname)
        CALL tolower(ctx(idctx,it)%view(1)%name)
        ctx(idctx,it)%view(1)%ncase  = JPCASE_ROBSU
        ctx(idctx,it)%view(1)%putdb = .FALSE.
      enddo

    endif
  enddo
  CALL next_context('POOLRAD',version=0)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'data_radar_station'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo
endif



if (LLtranslator .and. LLCCMA) then
  CALL next_context('SATRAD',version=0)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'sat_radar'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo
endif

!== 'OBSORT' CANARI related views (only ECMA & ECMASCR involved)

if (LLtranslator .and. (LLECMA .or. LLECMASCR) .and. (.not.LECMWF)) then
  CALL next_context('OBSORT',version=1, nviews=2)
  do it=1,inumt_actual
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'robhdrca_obsort'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(2)%name = 'mobhdrca_obsort'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBSU
    ctx(idctx,it)%view(2)%nghost = 2 ! Two ghost columns for integer (lat,lon) in OBSORT-routines
  enddo
endif

!== "OBSORTCA_" -retrievals (only ECMA & ECMASCR involved)

if (LLtranslator .and. (LLECMA .or. LLECMASCR) .and. (.not.LECMWF)) then
  do j=1,size(tables)
    if (.not.tables(j)%obsort_mask) cycle
    if (tables(j)%hdr2body_view /= ' ') then
      CALL next_context(obsortca_//trim(tables(j)%name), version=tables(j)%version, nviews=2)
      do it=1,inumt_actual
        ctx(idctx,it)%PEvar     = '$pe'
        ctx(idctx,it)%view(1)%name  = 'obsortca_'//trim(tables(j)%viewname)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
        ctx(idctx,it)%view(2)%name  = 'obsortca_'//trim(tables(j)%hdr2body_view)
        ctx(idctx,it)%view(2)%ncase = JPCASE_SATHDR
        if (tables(j)%name /= 'HDR') then
          ctx(idctx,it)%view(2)%addview_abort = .FALSE. ! Be resilient to missing (satellite specific) SQLs
        endif
        ctx(idctx,it)%view(1:2)%putdb = .FALSE.
      enddo
    else
      if (tables(j)%version /= 0) cycle
      CALL next_context(obsortca_//trim(tables(j)%name), version=tables(j)%version)
      do it=1,inumt_actual
        ctx(idctx,it)%PEvar     = '$pe'
        ctx(idctx,it)%view(1)%name = obsortca_//tables(j)%viewname
        CALL tolower(ctx(idctx,it)%view(1)%name)
        ctx(idctx,it)%view(1)%ncase  = JPCASE_ROBSU
        ctx(idctx,it)%view(1)%putdb = .FALSE.
      enddo
    endif
  enddo
endif

!*AF
!== 'OBSDIST' version=0 related views (only ECMA & CCMA involved)
if ((LLCCMA .or. LLECMA)) then
  CALL next_context('OBSDIST', version=0, nviews=1)
  do it=1,inumt_actual
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'obsdist'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo
!== 'OBSDIST' version=1 related views (only ECMA & CCMA involved)
!    when using subwindows
  CALL next_context('OBSDIST', version=1, nviews=1)
  do it=1,inumt_actual
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'obsdist_windows'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo
!== 'OBSDIST_POOLNO' related views (only ECMA & CCMA involved)
  CALL next_context('OBSDIST_POOLNO', version=0, nviews=1)
  do it=1,inumt_actual
    ctx(idctx,it)%replicate_PE = -1
    ctx(idctx,it)%view(1)%name = 'obsdist_poolno'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo
endif


!== "OBSDIST_" -retrievals (only CCMA & ECMA involved)

if ((LLCCMA .or. LLECMA)) then
  do j=1,size(tables)
    if (.not.tables(j)%obsort_mask) cycle
    if (tables(j)%hdr2body_view /= ' ') then
      CALL next_context('OBSDIST_'//trim(tables(j)%name), version=tables(j)%version, nviews=2)
      do it=1,inumt_actual
        ctx(idctx,it)%PEvar     = '$pe'
        ctx(idctx,it)%view(1)%name  = 'obsdist_'//trim(tables(j)%viewname)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
        ctx(idctx,it)%view(2)%name  = 'obsdist_'//trim(tables(j)%hdr2body_view)
        ctx(idctx,it)%view(2)%ncase = JPCASE_SATHDR
        if (tables(j)%name /= 'HDR') then
          ctx(idctx,it)%view(2)%addview_abort = .FALSE. ! Be resilient to missing 
                                                        ! (satellite specific) SQLs
        endif
        ctx(idctx,it)%view(1:2)%putdb = .FALSE.
      enddo
    elseif (tables(j)%name == 'INDEX') then
      CALL next_context('OBSDIST_'//trim(tables(j)%name), version=tables(j)%version, nviews=2)
      do it=1,inumt_actual
        ctx(idctx,it)%PEvar     = '$pe'
!*AF        ctx(idctx,it)%replicate_PE = -1
        ctx(idctx,it)%view(1)%name = 'obsdist_'//trim(tables(j)%viewname)
        CALL tolower(ctx(idctx,it)%view(1)%name)
        ctx(idctx,it)%view(1)%ncase  = JPCASE_ROBSU
        ctx(idctx,it)%view(2)%name  = 'obsdist_index2hdr'
        ctx(idctx,it)%view(2)%ncase = JPCASE_SATHDR
        ctx(idctx,it)%view(2)%nghost = 1 ! one ghost column for integer offset in postproc_obsdist routine
        ctx(idctx,it)%view(1:2)%putdb = .FALSE.
      enddo
    else 
      CALL next_context('OBSDIST_'//trim(tables(j)%name), version=tables(j)%version)
      do it=1,inumt_actual
        ctx(idctx,it)%PEvar     = '$pe'
        ctx(idctx,it)%view(1)%name = 'obsdist_'//trim(tables(j)%viewname)
        CALL tolower(ctx(idctx,it)%view(1)%name)
        ctx(idctx,it)%view(1)%ncase  = JPCASE_ROBSU
        ctx(idctx,it)%view(1)%putdb = .FALSE.
      enddo
    endif
  enddo
!*AF not sure what to do for poolrad...
  CALL next_context('POOLRAD',version=0)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'data_radar_station'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
 enddo
endif
!*AF END 
!== Retrieval "FLAGO"

if ((LLdbifs).and.(.not.LECMWF)) then
  CALL next_context('FLAGO', version=0, nviews=2)  ! French O/I only
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'flago_mobhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

    ctx(idctx,it)%view(2)%name = 'flago_mobody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo
endif

!== Retrieval "PRTDPST"

if ((LLdbifs).and.(.not.LECMWF)) then
  CALL next_context('PRTDPST', version=0, nviews=2)  ! French O/I only
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'prtdpst_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

    ctx(idctx,it)%view(2)%name = 'prtdpst_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo
endif

!== Retrieval "FIXRESATLEN"
!antje
if (LLECMA .OR. LLCCMA) then
  CALL next_context('FIXRESATLEN',version=0, nviews=1)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'fixresatlen'
    ctx(idctx,it)%view(1)%ncase = JPCASE_SATHDR
  enddo
endif

!== Retrieval size_hdr    
! AF [01/07/2009] local (for each pool)
if (LLECMA) then
  CALL next_context('SIZE_HDR',version=0, nviews=1)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'size_hdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo
endif

!== Retrieval ADJUST_SEQNOS    
! AF [31/10/2008] to copy seqno to subseqno and revert it back
if (LLCCMA) then
  do j=1,2
    CALL next_context('ADJUST_SEQNOS',version=j, nviews=1)
    do it=1,inumt
      ctx(idctx,it)%view(1)%name = 'adjust_seqnos'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      if (j == 1) ctx(idctx,it)%replicate_PE = -1
    enddo
  enddo
  
endif
9999 continue

IF (LHOOK) CALL DR_HOOK('CTXINITDB',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE init_views()
!-- Initialize the retrieval view elements into reasonable defaults
implicit none
INTEGER(KIND=JPIM) :: jj
REAL(KIND=JPRD) :: ZHOOK_HANDLE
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
    ctx(idctx,it)%view(jj)%addview_abort = .TRUE.
    ctx(idctx,it)%view(jj)%create_mbodyjobs = .FALSE.
    ctx(idctx,it)%view(jj)%get_count = 0
    ctx(idctx,it)%view(jj)%put_count = 0
    ctx(idctx,it)%view(jj)%mlnkh2b = 0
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
    nullify(ctx(idctx,it)%view(jj)%mdbaddr)
  enddo
enddo
IF (LHOOK) CALL DR_HOOK('INIT_VIEWS',1,ZHOOK_HANDLE)
END SUBROUTINE init_views

SUBROUTINE next_context(retrieval, version, nviews)
implicit none
character(len=*), intent(in) :: retrieval
INTEGER(KIND=JPIM)       , intent(in), OPTIONAL :: version, nviews
INTEGER(KIND=JPIM) :: rc, iversion, icurctx, ifailmsg
REAL(KIND=JPRD) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('NEXT_CONTEXT',0,ZHOOK_HANDLE)
if (present(version)) then
  iversion = version
else
  iversion = 0
endif

!== remember the highest context used so far

idctx = NMAXCTX

!== check if context is already present

inumt_actual = inumt
icurctx = 0
ifailmsg = 0
CALL ctxid(cdname, retrieval, iversion, icurctx, ifailmsg, rc)
if (rc < 0 .OR. icurctx <= 0) then
  idctx = idctx + 1
else
  idctx = icurctx ! re-use
  inumt_actual = 0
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
!
! F. Duruisseau 26-sep-2018 : add BAY_THINN
!
implicit none
INTEGER(KIND=JPIM), parameter :: screen_nviews(3) = (/2,2,2/)
INTEGER(KIND=JPIM), parameter :: decis_nviews(4) = (/3,3,2,2/)
INTEGER(KIND=JPIM), parameter :: redun_nviews(7) = (/2,2,2,2,2,2,2/)
INTEGER(KIND=JPIM), parameter :: sufger_nviews(1) = (/2/)
INTEGER(KIND=JPIM), parameter :: pre_thinn_nviews(11) = (/2,2,2,2,2,2,2,2,2,2,2/)
INTEGER(KIND=JPIM), parameter :: new_thinn_nviews(11) = (/1,1,2,2,2,1,1,2,1,2,2/)
INTEGER(KIND=JPIM), parameter :: post_thinn_nviews(9) = (/2,2,2,2,2,2,2,2,2/)
INTEGER(KIND=JPIM), parameter :: conventional_nviews(1) = (/2/)
INTEGER(KIND=JPIM), parameter :: satob_nviews(1) = (/3/)
INTEGER(KIND=JPIM), parameter :: ssmitrmm_nviews(1) = (/4/)
INTEGER(KIND=JPIM), parameter :: level1cgeos_nviews(1) = (/2/)
INTEGER(KIND=JPIM), parameter :: scat_nviews(1) = (/4/)
INTEGER(KIND=JPIM), parameter :: ozone_nviews(1) = (/4/)
INTEGER(KIND=JPIM), parameter :: ascatsm_nviews(1) = (/2/)

REAL(KIND=JPRD) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('DELAYED_INIT',0,ZHOOK_HANDLE)
if (ODBMP_myproc == 1) then
  write(0,*) ODBMP_myproc,': DELAYED_INIT() : "'//trim(cdretr)//'", version=',kversion
endif

if (cdretr == 'COMTC') then

!== Retrieval "COMTC"

  if (LLdbifs) then
    CALL next_context('COMTC', version=kversion, nviews=2)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'robhdr_tc'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

      ctx(idctx,it)%view(2)%name = 'robody_tc'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY

      ctx(idctx,it)%view(1)%putdb = .FALSE.
      ctx(idctx,it)%view(2)%putdb = .TRUE.
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'HOP_RAD') then
  if (LLdbifs) then
    CALL next_context(cdretr, version=kversion, nviews=3) ! *** Note: kversion means NUPTRA
    do it=1,inumt_actual
      if (LLECMA) ctx(idctx,it)%needs_poolmask = .TRUE.
      ctx(idctx,it)%view(1)%name = 'robhdr_rad'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = -2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists
      ctx(idctx,it)%view(1)%create_mbodyjobs = .TRUE.
      ctx(idctx,it)%view(2)%name = 'robody_rad'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY

      ctx(idctx,it)%view(3)%name = 'sathdr_cloud_sink'
      ctx(idctx,it)%view(3)%ncase = JPCASE_ROBSU
    enddo
  endif
elseif (cdretr == 'HOP' .or. cdretr == 'HOPTL' .or. cdretr == 'HOPAD') then

  if (LLdbifs) then
    if (LLECMA) then
     CALL next_context(cdretr, version=kversion, nviews=22) ! *** Note: kversion means NUPTRA
    else
     CALL next_context(cdretr, version=kversion, nviews=21) ! *** Note: kversion means NUPTRA
    endif 
    do it=1,inumt_actual
      if (LLECMA) ctx(idctx,it)%needs_poolmask = .TRUE.

      ctx(idctx,it)%view(1)%name = 'robhdr'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists
      ctx(idctx,it)%view(1)%create_mbodyjobs = .TRUE.

      if (LLminim) then
        write(ctx(idctx,it)%view(2)%name,'(a)') 'robody'
      elseif (LLtraj) then
        write(ctx(idctx,it)%view(2)%name,'(a)') 'robody_traj'
      else
        ctx(idctx,it)%view(2)%name = '?robody?'   ! Will cause a blow-up
      endif
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY

      ctx(idctx,it)%view(3)%name = 'sat_atovs'
      ctx(idctx,it)%view(3)%ncase = JPCASE_SATHDR

      ctx(idctx,it)%view(4)%name = 'sat_satob'
      ctx(idctx,it)%view(4)%ncase = JPCASE_SATHDR
      ctx(idctx,it)%view(4)%putdb = .FALSE.  

      ctx(idctx,it)%view(5)%name = 'sat_lrad'
      ctx(idctx,it)%view(5)%ncase = JPCASE_SATHDR
      ctx(idctx,it)%view(5)%putdb = .FALSE.  

      ctx(idctx,it)%view(6)%name = 'sat_ssmi'
      ctx(idctx,it)%view(6)%ncase = JPCASE_SATHDR

      ctx(idctx,it)%view(7)%name='sathdr_radar'
      ctx(idctx,it)%view(7)%ncase = JPCASE_SATHDR
      ctx(idctx,it)%view(8)%name = 'satbody_radar'
      ctx(idctx,it)%view(8)%ncase = JPCASE_SATBODY
 
      ctx(idctx,it)%view(9)%name = 'ak_resat_averaging_kernel'
      ctx(idctx,it)%view(9)%ncase = JPCASE_SATBODY
      ctx(idctx,it)%view(9)%putdb = .FALSE.

      ctx(idctx,it)%view(10)%name = 'get_soe_resat'
      ctx(idctx,it)%view(10)%ncase = JPCASE_SATHDR

      ctx(idctx,it)%view(11)%name = 'satbody_allsky'
      ctx(idctx,it)%view(11)%ncase = JPCASE_SATBODY

      ctx(idctx,it)%view(12)%name = 'sathdr_cloud_sink'
      ctx(idctx,it)%view(12)%ncase = JPCASE_ROBSU

      ctx(idctx,it)%view(13)%name = 'gbrad_rr'
      ctx(idctx,it)%view(13)%ncase = JPCASE_SATHDR
      ctx(idctx,it)%view(14)%name = 'gbrad_body_rr'
      ctx(idctx,it)%view(14)%ncase = JPCASE_SATBODY

      ctx(idctx,it)%view(15)%name = 'satbody_atovs'
      ctx(idctx,it)%view(15)%ncase = JPCASE_SATBODY

      ctx(idctx,it)%view(16)%name = 'satbody_gpsro'
      ctx(idctx,it)%view(16)%ncase = JPCASE_SATBODY

      ctx(idctx,it)%view(17)%name = 'sat_gpsro'
      ctx(idctx,it)%view(17)%ncase = JPCASE_SATHDR

      if (LLECMA) then
        ctx(idctx,it)%view(18)%name = 'sat_aeolusl2c'
        ctx(idctx,it)%view(18)%ncase = JPCASE_SATHDR
      else
        ctx(idctx,it)%view(18)%name = 'sat_aeolus'
        ctx(idctx,it)%view(18)%ncase = JPCASE_SATHDR
      endif

      ctx(idctx,it)%view(19)%name = 'conv_hdr'
      ctx(idctx,it)%view(19)%ncase = JPCASE_ROBSU

      ctx(idctx,it)%view(20)%name = 'raingg_rr'
      ctx(idctx,it)%view(20)%ncase = JPCASE_SATHDR
      ctx(idctx,it)%view(21)%name = 'raingg_body_rr'
      ctx(idctx,it)%view(21)%ncase = JPCASE_SATBODY

      if (LLECMA) then
       ctx(idctx,it)%view(22)%name = 'sat_smos'
       ctx(idctx,it)%view(22)%ncase = JPCASE_SATHDR
      endif
   enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'HRETR') then

  if (LLdbifs) then
    CALL next_context(cdretr, version=kversion, nviews=12) ! *** Note: kversion means NUPTRA
    do it=1,inumt_actual
      if (LLECMA) ctx(idctx,it)%needs_poolmask = .TRUE.

      ctx(idctx,it)%view(1)%name = 'robhdr_screen'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists
      ctx(idctx,it)%view(1)%create_mbodyjobs = .TRUE.

      ctx(idctx,it)%view(2)%name = 'robody_screen'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY

      ctx(idctx,it)%view(3)%name = 'sathdr_screen_atovs'
      ctx(idctx,it)%view(3)%ncase = JPCASE_SATHDR

      ctx(idctx,it)%view(4)%name = 'sathdr_screen_satob'
      ctx(idctx,it)%view(4)%ncase = JPCASE_SATHDR

      ctx(idctx,it)%view(5)%name = 'sathdr_screen_resat'
      ctx(idctx,it)%view(5)%ncase = JPCASE_SATHDR    

      ctx(idctx,it)%view(6)%name = 'sathdr_screen_lrad'
      ctx(idctx,it)%view(6)%ncase = JPCASE_SATHDR    

      ctx(idctx,it)%view(7)%name='sathdr_radar'
      ctx(idctx,it)%view(7)%ncase = JPCASE_SATHDR

      ctx(idctx,it)%view(8)%name = 'satbody_radar'
      ctx(idctx,it)%view(8)%ncase = JPCASE_SATBODY

      ctx(idctx,it)%view(9)%name = 'satbody_screen_atovs'
      ctx(idctx,it)%view(9)%ncase = JPCASE_SATBODY

      ctx(idctx,it)%view(10)%name = 'sathdr_screen_cloud_sink'
      ctx(idctx,it)%view(10)%ncase = JPCASE_ROBSU

      ctx(idctx,it)%view(11)%name = 'sathdr_screen_gpsro'
      ctx(idctx,it)%view(11)%ncase = JPCASE_SATHDR

      ctx(idctx,it)%view(12)%name = 'robhdr_screen_conv'
      ctx(idctx,it)%view(12)%ncase = JPCASE_ROBSU
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'HRETR_AEOLUS') then

  if (LLdbifs) then
    CALL next_context(cdretr, version=kversion, nviews=2) ! *** Note: kversion means NUPTRA
    do it=1,inumt_actual
      if (LLECMA) ctx(idctx,it)%needs_poolmask = .TRUE.

      ctx(idctx,it)%view(1)%name = 'robhdr_screen'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists
      ctx(idctx,it)%view(1)%create_mbodyjobs = .TRUE.

      ctx(idctx,it)%view(2)%name = 'sathdr_screen_aeolus_auxmet'
      ctx(idctx,it)%view(2)%ncase = JPCASE_SATHDR
    
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'BLACK') then

!== Retrievals for "BLACK" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,10
      write (strj,'(I4)') j
      if (j == 5) cycle ! we don't have rtovs anymore
      CALL next_context('BLACK', version=j, nviews=2)
      do it=1,inumt_actual
        ctx(idctx,it)%needs_poolmask = .TRUE.

        write(ctx(idctx,it)%view(1)%name,'(a,a)') 'black_robhdr_',adjustl(strj)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
        ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

        write(ctx(idctx,it)%view(2)%name,'(a,a)') 'black_robody_',adjustl(strj)
        ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY

      enddo !do it=1,inumt_actual
    enddo
  endif

elseif (cdretr == 'SCREEN') then

!== Retrievals for "SCREEN" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(screen_nviews)
      write (strj,'(I4)') j
      CALL next_context('SCREEN', version=j, nviews=screen_nviews(j))
      do it=1,inumt_actual
        write(ctx(idctx,it)%view(1)%name,'(a,a)') 'screen_robhdr_',adjustl(strj)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
        ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

        write(ctx(idctx,it)%view(2)%name,'(a,a)') 'screen_robody_',adjustl(strj)
        ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
      enddo ! do it=1,inumt_actual
    enddo
  endif

elseif (cdretr == 'DECIS') then

!== Retrievals for "DECIS" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(decis_nviews)
      write (strj,'(I4)') j
      CALL next_context('DECIS', version=j, nviews=decis_nviews(j))
      do it=1,inumt_actual
        if (j == 3) then
          ctx(idctx,it)%replicate_PE = -1
          ctx(idctx,it)%needs_poolmask = .TRUE.
        endif
        write(ctx(idctx,it)%view(1)%name,'(a,a)') 'decis_robhdr_',adjustl(strj)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
        ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

        write(ctx(idctx,it)%view(2)%name,'(a,a)') 'decis_robody_',adjustl(strj)
        ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY

        if (decis_nviews(j) > 2) then
          write(ctx(idctx,it)%view(3)%name,'(a,a)') 'decis_convbody_',adjustl(strj)
          ctx(idctx,it)%view(3)%ncase = JPCASE_SATBODY
        endif
      enddo ! do it=1,inumt_actual
    enddo
  endif

elseif (cdretr == 'PERTOBS_UNCORR') then

!== Retrievals for "PERTOBS_UNCORR" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    CALL next_context('PERTOBS_UNCORR', version=1, nviews=2)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name  = 'pertobs_uncorr_robhdr'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

      ctx(idctx,it)%view(2)%name  = 'pertobs_uncorr_robody'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'PERTOBS_CORR') then

!== Retrievals for "PERTOBS_CORR" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    CALL next_context('PERTOBS_CORR', version=1, nviews=2)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name  = 'pertobs_corr_robhdr'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

      ctx(idctx,it)%view(2)%name  = 'pertobs_corr_robody'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'REDUN') then

!== Retrievals for "REDUN" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(redun_nviews)
      write (strj,'(I4)') j
      CALL next_context('REDUN', version=j, nviews=redun_nviews(j))
      do it=1,inumt_actual
        if (j == 1 .or. &
           &j == 3 .or. &
           &j == 4 .or. &
           &j == 5 .or. &
           &j == 6 .or. &
           &j == 7       ) then
          ctx(idctx,it)%replicate_PE = -1
        endif
        write(ctx(idctx,it)%view(1)%name,'(a,a)') 'redun_robhdr_',adjustl(strj)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
        ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

        write(ctx(idctx,it)%view(2)%name,'(a,a)') 'redun_robody_',adjustl(strj)
        ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
      enddo ! do it=1,inumt_actual
    enddo
  endif

elseif (cdretr == 'BTEMDUP') then

!== Retrievals for "BTEMDUP" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    CALL next_context('BTEMDUP', version=0, nviews=1)
    do it=1,inumt_actual
      ctx(idctx,it)%replicate_PE = -1
      ctx(idctx,it)%view(1)%name='btemdup_robhdr_1'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    enddo ! do it=1,inumt_actual
   endif

elseif (cdretr == 'SUFGER') then

!== Retrievals for "SUFGER" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    CALL next_context('SUFGER', version=1, nviews=5)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name='sufger_robhdr_1'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = -2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

      ctx(idctx,it)%view(2)%name='sufger_robody_1'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY

      ctx(idctx,it)%view(3)%name='sufger_allsky'
      ctx(idctx,it)%view(3)%ncase = JPCASE_SATHDR

      ctx(idctx,it)%view(4)%name='sufger_sat'
      ctx(idctx,it)%view(4)%ncase = JPCASE_SATHDR

      ctx(idctx,it)%view(5)%name='sufger_allsky_body'
      ctx(idctx,it)%view(5)%ncase = JPCASE_SATBODY

    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'PRE_THINN') then

!== Retrievals for "PRE_THINN" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(pre_thinn_nviews)
      write (strj,'(I4)') j
      if (j == 1) cycle ! we don't have rtovs anymore
      CALL next_context('PRE_THINN', version=j, nviews=pre_thinn_nviews(j))
      do it=1,inumt_actual
        ctx(idctx,it)%needs_poolmask = .TRUE.

!       ctx(idctx,it)%replicate_PE = -1
        write(ctx(idctx,it)%view(1)%name,'(a,a)') 'pre_thinn_robhdr_',adjustl(strj)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
        ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

        write(ctx(idctx,it)%view(2)%name,'(a,a)') 'pre_thinn_robody_',adjustl(strj)
        ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
      enddo ! do it=1,inumt_actual
    enddo
  endif

elseif (cdretr == 'NEW_THINN') then

!== Retrievals for "NEW_THINN" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(new_thinn_nviews)
      write (strj,'(I4)') j
      if (j == 1) cycle ! we don't have rtovs anymore
      CALL next_context('NEW_THINN', version=j, nviews=new_thinn_nviews(j))
      do it=1,inumt_actual
        ctx(idctx,it)%needs_poolmask = .TRUE.

        ctx(idctx,it)%replicate_PE = -1
        write(ctx(idctx,it)%view(1)%name,'(a,a)') 'new_thinn_robhdr_',adjustl(strj)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
       
        if(j==3 .or. j==4 .or. j==5 .or. j==8 .or. j==10 .or. j==11) then ! ROBODY,ROBODY for SATOB,SATAM, RADAR
           ctx(idctx,it)%view(1)%mlnkh2b = 2 ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

           write(ctx(idctx,it)%view(2)%name,'(a,a)') 'new_thinn_robody_',adjustl(strj)
           ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
        endif
      enddo ! do it=1,inumt_actual
    enddo
  endif

elseif (cdretr == 'POST_THINN') then

!== Retrievals for "POST_THINN" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(post_thinn_nviews)
      write (strj,'(I4)') j
      if (j == 1) cycle ! we don't have rtovs anymore
      CALL next_context('POST_THINN', version=j, nviews=post_thinn_nviews(j))
      do it=1,inumt_actual
        ctx(idctx,it)%needs_poolmask = .TRUE.

!       ctx(idctx,it)%replicate_PE = -1
        write(ctx(idctx,it)%view(1)%name,'(a,a)') 'post_thinn_robhdr_',adjustl(strj)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
        ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

        write(ctx(idctx,it)%view(2)%name,'(a,a)') 'post_thinn_robody_',adjustl(strj)
        ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
      enddo ! do it=1,inumt_actual
    enddo
  endif

elseif (cdretr == 'BAY_THINN') then

!== Retrievals for BAYRAD

  if (LSCREEN .and. LLECMA) then
      CALL next_context('BAY_THINN', version=0, nviews=2)
      do it=1,inumt_actual
        ctx(idctx,it)%needs_poolmask = .TRUE.
        !ctx(idctx,it)%replicate_PE = -1
        write(ctx(idctx,it)%view(1)%name,'(a,a)') 'bay_thinn_robhdr'
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
        ctx(idctx,it)%view(1)%mlnkh2b = 2
        !
        write(ctx(idctx,it)%view(2)%name,'(a,a)') 'bay_thinn_robody'
        ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
      enddo
  endif


elseif (cdretr == 'BAY_THINN1') then

!== Retrievals for BAYRAD

  if (LSCREEN .and. LLECMA) then
      CALL next_context('BAY_THINN1', version=0, nviews=1)
      do it=1,inumt_actual
        ctx(idctx,it)%needs_poolmask = .TRUE.
        ctx(idctx,it)%replicate_PE = -1
        write(ctx(idctx,it)%view(1)%name,'(a,a)') 'bay_thinn1_robhdr'
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
        !ctx(idctx,it)%view(1)%mlnkh2b = 2
        !
        !write(ctx(idctx,it)%view(2)%name,'(a,a)') 'bay_thinn1_robody'
        !ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
      enddo
  endif

elseif (cdretr == 'BAY_THINN2') then

!== Retrievals for BAYRAD

  if (LSCREEN .and. LLECMA) then
      CALL next_context('BAY_THINN2', version=0, nviews=1)
      do it=1,inumt_actual
        ctx(idctx,it)%needs_poolmask = .TRUE.
        ctx(idctx,it)%replicate_PE = -1
        write(ctx(idctx,it)%view(1)%name,'(a,a)') 'bay_thinn2_robhdr'
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
        !ctx(idctx,it)%view(1)%mlnkh2b = 2
        !
        !write(ctx(idctx,it)%view(2)%name,'(a,a)') 'bay_thinn2_robody'
        !ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
      enddo
  endif

elseif (cdretr == 'REINI') then

  if (LSCREEN .and. LLECMA) then
    CALL next_context('REINI', nviews=2)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'reini_hdr'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = 2 ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

      ctx(idctx,it)%view(2)%name = 'reini_body'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'UPDATE_DESC' .and. kversion == 2) then

!== Update modification times to @desc table upon CLOSEDB()-time

  CALL next_context('UPDATE_DESC', version=2)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'update_desc_2'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBSU
  enddo

elseif (cdretr == 'CONVENTIONAL') then

!== Retrievals for "CONVENTIONAL" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(conventional_nviews)
      write (strj,'(I4)') j
      CALL next_context('CONVENTIONAL', version=j, nviews=conventional_nviews(j))
      do it=1,inumt_actual
        write(ctx(idctx,it)%view(1)%name,'(a,a)') 'conventional_robhdr_',adjustl(strj)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
        ctx(idctx,it)%view(1)%mlnkh2b = -2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

        write(ctx(idctx,it)%view(2)%name,'(a,a)') 'conventional_robody_',adjustl(strj)
        ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
      enddo ! do it=1,inumt_actual
    enddo
  endif

 elseif (cdretr == 'AIREP_FLIGHT_STAGE') then
 
   if (LSCREEN .and. LLECMA) then
     CALL next_context('AIREP_FLIGHT_STAGE',  version=0, nviews=1)
     do it=1,inumt_actual
       ctx(idctx,it)%replicate_PE = -1
       ctx(idctx,it)%view(1)%name = 'airep_flight_phase_robhdr'
       ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
     enddo
   endif

elseif (cdretr == 'SATOB') then

!== Retrievals for "SATOB" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(satob_nviews)
      write (strj,'(I4)') j
      CALL next_context('SATOB', version=j, nviews=satob_nviews(j))
      do it=1,inumt_actual
        write(ctx(idctx,it)%view(1)%name,'(a,a)') 'satob_robhdr_',adjustl(strj)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
        ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

        write(ctx(idctx,it)%view(2)%name,'(a,a)') 'satob_robody_',adjustl(strj)
        ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY

        ctx(idctx,it)%view(3)%name = 'sathdr_satob'
        ctx(idctx,it)%view(3)%ncase = JPCASE_SATHDR
      enddo ! do it=1,inumt_actual
    enddo
  endif

elseif (cdretr == 'SSMITRMM') then

!== Retrievals for "SSMITRMM" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(ssmitrmm_nviews)
      write (strj,'(I4)') j
      CALL next_context('SSMITRMM', version=j, nviews=ssmitrmm_nviews(j))
      do it=1,inumt_actual
        write(ctx(idctx,it)%view(1)%name,'(a,a)') 'ssmitrmm_robhdr_',adjustl(strj)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
        ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

        write(ctx(idctx,it)%view(2)%name,'(a,a)') 'ssmitrmm_robody_',adjustl(strj)
        ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY

        ctx(idctx,it)%view(3)%name = 'sathdr_ssmitrmm'
        ctx(idctx,it)%view(3)%ncase = JPCASE_SATHDR

        ctx(idctx,it)%view(4)%name = 'satbody_ssmitrmm'
        ctx(idctx,it)%view(4)%ncase = JPCASE_SATBODY
      enddo ! do it=1,inumt_actual
    enddo
  endif

elseif (cdretr == 'LEVEL1CGEOS') then

!== Retrievals for "LEVEL1CGEOS" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(level1cgeos_nviews)
      write (strj,'(I4)') j
      CALL next_context('LEVEL1CGEOS', version=j, nviews=level1cgeos_nviews(j))
      do it=1,inumt_actual
        write(ctx(idctx,it)%view(1)%name,'(a,a)') 'level1cgeos_robhdr_',adjustl(strj)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
        ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

        write(ctx(idctx,it)%view(2)%name,'(a,a)') 'level1cgeos_robody_',adjustl(strj)
        ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY

      enddo ! do it=1,inumt_actual
    enddo
  endif

elseif (cdretr == 'SCAT') then

!== Retrievals for "SCAT" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(scat_nviews)
      write (strj,'(I4)') j
      CALL next_context('SCAT', version=j, nviews=scat_nviews(j))
      do it=1,inumt_actual
        write(ctx(idctx,it)%view(1)%name,'(a,a)') 'scat_robhdr_',adjustl(strj)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
        ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

        write(ctx(idctx,it)%view(2)%name,'(a,a)') 'scat_robody_',adjustl(strj)
        ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY

        ctx(idctx,it)%view(3)%name = 'sathdr_scat'
        ctx(idctx,it)%view(3)%ncase = JPCASE_SATHDR

        ctx(idctx,it)%view(4)%name = 'satbody_scat'
        ctx(idctx,it)%view(4)%ncase = JPCASE_SATBODY
      enddo ! do it=1,inumt_actual
    enddo
  endif

elseif (cdretr == 'OZONE') then

!== Retrievals for "OZONE" (only ECMA related [screening])

  if (LSCREEN .and. LLECMA) then
    do j=1,size(ozone_nviews)
      write (strj,'(I4)') j
      CALL next_context('OZONE', version=j, nviews=ozone_nviews(j))
      do it=1,inumt_actual
        write(ctx(idctx,it)%view(1)%name,'(a,a)') 'ozone_robhdr_',adjustl(strj)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
        ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

        write(ctx(idctx,it)%view(2)%name,'(a,a)') 'ozone_robody_',adjustl(strj)
        ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY

        ctx(idctx,it)%view(3)%name = 'sathdr_ozone'
        ctx(idctx,it)%view(3)%ncase = JPCASE_SATHDR

        ctx(idctx,it)%view(4)%name = 'nak_resat_averaging_kernel'
        ctx(idctx,it)%view(4)%ncase = JPCASE_SATBODY
      enddo ! do it=1,inumt_actual
    enddo
  endif

!== cdretr METEO_FRANCE

elseif (cdretr == 'FCQ') then
  CALL next_context('FCQ',version=kversion, nviews=2)  
  do it=1,inumt_actual
    write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'fcq_robhdr_',kversion
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

    write(ctx(idctx,it)%view(2)%name,'(a,i1)') 'fcq_robody_',kversion
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo

elseif (cdretr == 'BATOR_HDR') then
  CALL next_context('BATOR_HDR',version=kversion,nviews=1)
  write(6,*) 'BATOR_HDR ',kversion
  do it=1,inumt_actual
    write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'bator_hdr_',kversion
    write(6,*) 'NAME ',it,ctx(idctx,it)%view(1)%name
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo

elseif (cdretr == 'VARBC_SETUP') then

!== Retrievals for "VARBC_SETUP"

  CALL next_context('VARBC_SETUP', nviews=2)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'varbc_setup_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2    ! MLNKH2B-creation: Refers to view#2, where ROBODY exists
    ctx(idctx,it)%view(2)%name = 'varbc_setup_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo ! do it=1,inumt_actual

elseif (cdretr == 'VARBC_MODE_HIST') then

!== Retrievals for "VARBC_MODE_HISTP"

  CALL next_context('VARBC_MODE_HIST', nviews=2)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'varbc_mode_hist_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = -2    ! MLNKH2B-creation: Refers to view#2, where ROBODY exists
    ctx(idctx,it)%view(2)%name = 'varbc_mode_hist_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo ! do it=1,inumt_actual

elseif (cdretr == 'VARBC_RAD') then

!== Retrievals for "VARBC_RAD"

  CALL next_context('VARBC_RAD', nviews=2)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'varbc_rad_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2    ! MLNKH2B-creation: Refers to view#2, where ROBODY exists
    ctx(idctx,it)%view(2)%name = 'varbc_rad_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo ! do it=1,inumt_actual

elseif (cdretr == 'VARBC_ALLSKY') then

!== Retrievals for "VARBC_ALLSKY"

  CALL next_context('VARBC_ALLSKY', nviews=2)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'varbc_allsky_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = -2 
    ctx(idctx,it)%view(2)%name = 'varbc_allsky_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo ! do it=1,inumt_actual

elseif (cdretr == 'VARBC_TO3') then

!== Retrievals for "VARBC_TRESAT"

  CALL next_context('VARBC_TO3', nviews=2)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'varbc_to3_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = 2    ! MLNKH2B-creation: Refers to view#2, where ROBODY exists
    ctx(idctx,it)%view(2)%name = 'varbc_to3_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo ! do it=1,inumt_actual

elseif (cdretr == 'VARBC_TCWV') then

!== Retrievals for "VARBC_TCWV"

  CALL next_context('VARBC_TCWV', nviews=2)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'varbc_tcwv_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = -2 
    ctx(idctx,it)%view(2)%name = 'varbc_tcwv_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo ! do it=1,inumt_actual

elseif (cdretr == 'VARBC_AIREP') then

!== Retrievals for "VARBC_AIREP"

  CALL next_context('VARBC_AIREP', nviews=1)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'varbc_airep_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  enddo ! do it=1,inumt_actual

elseif (cdretr == 'VARBC_GBRAD') then

!== Retrievals for "VARBC_GBRAD"

  CALL next_context('VARBC_GBRAD', nviews=2)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'varbc_gbrad_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = -2
    ctx(idctx,it)%view(2)%name = 'varbc_gbrad_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo ! do it=1,inumt_actual

elseif (cdretr == 'VARBC_RSONDE') then

!== Retrievals for "VARBC_RSONDE"

  CALL next_context('VARBC_RSONDE', nviews=2)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'varbc_rsonde_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = -2
    ctx(idctx,it)%view(2)%name = 'varbc_rsonde_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo ! do it=1,inumt_actual

elseif (cdretr == 'VARBC_SFCOBS') then

!== Retrievals for "VARBC_SFCOBS"

  CALL next_context('VARBC_SFCOBS', nviews=2)
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'varbc_sfcobs_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(1)%mlnkh2b = -2 
    ctx(idctx,it)%view(2)%name = 'varbc_sfcobs_robody'
    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
  enddo ! do it=1,inumt_actual

elseif (cdretr == 'SUOBSCOR') then

!== Retrievals for "SUOBSCOR"

CALL next_context('SUOBSCOR', version=0, nviews=2)
do it=1,inumt
  ctx(idctx,it)%view(1)%name  = 'suobscor_robhdr'
  ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
  ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

  ctx(idctx,it)%view(2)%name  = 'suobscor_robody'
  ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
enddo ! do it=1,inumt

elseif (cdretr == 'WINDAUX') then
  CALL next_context('WINDAUX')
  do it=1,inumt_actual
    ctx(idctx,it)%view(1)%name = 'windaux'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
  enddo

!elseif (cdretr == 'MAP_SSMI_RAIN') then
!  CALL next_context('MAP_SSMI_RAIN',nviews=2)
!  do it=1,inumt_actual
!    ctx(idctx,it)%view(1)%name = 'map_ssmi_rain_ssmi'
!    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
!    !-- by the way: no links/ties between these SQLs !
!    ctx(idctx,it)%view(2)%name = 'map_ssmi_rain_body'
!    ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
!  enddo


elseif (cdretr == 'GP_GET_SSMI') then

  if (LLECMA) then
    CALL next_context(cdretr, version=0, nviews=2)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'robhdr_gp_get_ssmi'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = -2
                                ! The minus sign means that we calculate MLNKH2B from seqno@hdr (MDBONM)
                                ! by matching up ROBHDR(:,MDBONM) with ROBODY(:,MDBONM) ... see ctxgetdb.F90
                                ! and are not using body.len@hdr (i.e. we would have had ...%mlnkh2b = +2)
                                ! see also file ctxgetdb.F90 for more discussion of whether + or -
      ctx(idctx,it)%view(2)%name = 'robody_gp_get_ssmi'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'GP_PUT_SSMI') then

  if (LLECMA) then
    CALL next_context(cdretr, version=0, nviews=2)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'robhdr_gp_put_ssmi'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = 2

      ctx(idctx,it)%view(2)%name = 'robody_gp_put_ssmi'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'MWAVE_GET_SSMI') then

  if (LLECMA .OR. LLCCMA ) then
    CALL next_context(cdretr, version=0, nviews=2)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'robhdr_mwave_get_ssmi'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = -2
                                ! The minus sign means that we calculate MLNKH2B from seqno@hdr (MDBONM)
                                ! by matching up ROBHDR(:,MDBONM) with ROBODY(:,MDBONM) ... see ctxgetdb.F90
                                ! and are not using body.len@hdr (i.e. we would have had ...%mlnkh2b = +4)

      ctx(idctx,it)%view(2)%name = 'robody_mwave_get_ssmi'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'MWAVE_PUT_SSMI') then

  if (LLECMA .OR. LLCCMA ) then
    CALL next_context(cdretr, version=0, nviews=2)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'robhdr_mwave_put_ssmi'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = -2

      ctx(idctx,it)%view(2)%name = 'robody_mwave_put_ssmi'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'MWAVE_PROCESS_SMOS') then

  if (LLECMA) then
    CALL next_context(cdretr, version=0, nviews=2)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'robhdr_mwave_process_smos'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = -2

      ctx(idctx,it)%view(2)%name = 'robody_mwave_process_smos'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'MWAVE_COUNT_SMOS') then
  if (LLECMA) then
    CALL next_context(cdretr, version=1, nviews=1)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'robhdr_mwave_count_smos'
      ctx(idctx,it)%replicate_PE = -1
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'MWAVE_UPDATE_SMOS') then

  if (LLECMA) then
    CALL next_context(cdretr, version=0, nviews=2)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'robhdr_mwave_update_smos'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = -2

      ctx(idctx,it)%view(2)%name = 'robody_mwave_update_smos'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'SMOS_SEKF') then

!== Retrievals for SMOS data assimilation in SEKF

  if (LLECMA) then
    CALL next_context(cdretr, version=1, nviews=1)
    do it=1,inumt_actual
        ctx(idctx,it)%view(1)%name = 'robody_smos_sekf'
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY

       ! ctx(idctx,it)%view(1)%putdb = .FALSE.
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'UPDATE_TIMESLOT_INDEX') then

!== Update timeslot_index table with current model time step 

  if (LLECMA) then
    CALL next_context(cdretr, version=0, nviews=1)
    do it=1,inumt_actual
        ctx(idctx,it)%view(1)%name = 'update_modstep'
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR

       ! ctx(idctx,it)%view(1)%putdb = .FALSE.
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'MWAVE_PUT_SCREEN_SSMI') then

  if (LLECMA ) then
    CALL next_context(cdretr, version=0, nviews=2)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'robhdr_mwave_put_screen_ssmi'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = -2
  
      ctx(idctx,it)%view(2)%name = 'robody_mwave_put_screen_ssmi'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'MWAVE_GET_SCREEN_SSMI') then

  if (LLECMA ) then
    CALL next_context(cdretr, version=0, nviews=2)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'robhdr_mwave_get_screen_ssmi'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = -2
                                ! The minus sign means that we calculate MLNKH2B from seqno@hdr (MDBONM)
                                ! by matching up ROBHDR(:,MDBONM) with ROBODY(:,MDBONM) ... see ctxgetdb.F90
                                ! and are not using body.len@hdr (i.e. we would have had ...%mlnkh2b = +4)

      ctx(idctx,it)%view(2)%name = 'robody_mwave_get_screen_ssmi'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'GBRAD_GET_RR') then

  if (LLECMA .OR. LLCCMA ) then
    CALL next_context(cdretr, version=0, nviews=2)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'robhdr_gbrad_get_rr'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = -2
                                ! The minus sign means that we calculate MLNKH2B from seqno@hdr (MDBONM)
                                ! by matching up ROBHDR(:,MDBONM) with ROBODY(:,MDBONM) ... see ctxgetdb.F90
                                ! and are not using body.len@hdr (i.e. we would have had ...%mlnkh2b = +4)

      ctx(idctx,it)%view(2)%name = 'robody_gbrad_get_rr'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'GBRAD_PUT_RR') then

  if (LLECMA .OR. LLCCMA ) then
    CALL next_context(cdretr, version=0, nviews=2)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'robhdr_gbrad_put_rr'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = -2

      ctx(idctx,it)%view(2)%name = 'robody_gbrad_put_rr'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'RAINGG_GET_RR') then

  if (LLECMA .OR. LLCCMA ) then
    CALL next_context(cdretr, version=0, nviews=2)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'robhdr_raingg_get_rr'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = -2
                                ! The minus sign means that we calculate MLNKH2B from seqno@hdr (MDBONM)
                                ! by matching up ROBHDR(:,MDBONM) with ROBODY(:,MDBONM) ... see ctxgetdb.F90
                                ! and are not using body.len@hdr (i.e. we would have had ...%mlnkh2b = +4)

      ctx(idctx,it)%view(2)%name = 'robody_raingg_get_rr'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'RAINGG_PUT_RR') then

  if (LLECMA .OR. LLCCMA ) then
    CALL next_context(cdretr, version=0, nviews=2)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'robhdr_raingg_put_rr'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
      ctx(idctx,it)%view(1)%mlnkh2b = -2

      ctx(idctx,it)%view(2)%name = 'robody_raingg_put_rr'
      ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY
    enddo ! do it=1,inumt_actual
  endif

elseif (cdretr == 'ASCATSM') then

!== Retrievals for ascat soil moisture

  if (LSCREEN .and. LLECMA) then
    do j=1,size(ascatsm_nviews)
      write (strj,'(I4)') j
      CALL next_context('ASCATSM', version=j, nviews=ascatsm_nviews(j))
      do it=1,inumt
        ctx(idctx,it)%replicate_PE = -1

        write(ctx(idctx,it)%view(1)%name,'(a,a)') 'ascatsm_robhdr_',adjustl(strj)
        ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
        ctx(idctx,it)%view(1)%mlnkh2b = 2           ! MLNKH2B-creation: Refers to view#2, where ROBODY exists

        write(ctx(idctx,it)%view(2)%name,'(a,a)') 'ascatsm_robody_',adjustl(strj)
        ctx(idctx,it)%view(2)%ncase = JPCASE_ROBODY

      enddo ! do it=1,inumt
    enddo
  endif

elseif (cdretr == 'RALT') then
!== Retrievals for ralt (Radar Altimeter)

  if (LLECMA .OR. LLCCMA ) then
    CALL next_context(cdretr, version=0, nviews=1)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'ralt_wam'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    enddo
   endif

elseif (cdretr == 'SET_ACTIVE') then
    CALL next_context(cdretr, version=0, nviews=1)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'set_active'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    enddo ! do it=1,inumt_actual

    CALL next_context(cdretr, version=1, nviews=1)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'set_active_smos'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    enddo ! do it=1,inumt_actual
elseif (cdretr == 'AVERAGING_SMOS') then
    CALL next_context(cdretr, version=0, nviews=1)
    do it=1,inumt_actual
      ctx(idctx,it)%view(1)%name = 'averaging_smos'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    enddo ! do it=1,inumt_actual
!--elseif (cdretr == 'xxx') then

endif  
IF (LHOOK) CALL DR_HOOK('DELAYED_INIT',1,ZHOOK_HANDLE)

END SUBROUTINE delayed_init

#include "inumtdef_undef.h"

END SUBROUTINE ctxinitdb
