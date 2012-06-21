SUBROUTINE alloc_mem(cd_case)

#include "tsmbkind.h"

USE PAROBS
USE YOMARRAYS, ONLY : LSMASK_ADJ,RLSMASK_ADJ,LSMASK   ,RLSMASK  ,&
            &TSURF    ,INDEXV   ,ALAT     ,RLATLON  ,OROGRAPHY,&
            &T2M      ,TD2M     ,RH2M     ,SD_FIELD_PERS,&
            &SD_FIELD_CLIM,SD_FIELD ,SF_FIELD ,RMELTING ,RGROWTH  ,&
            &RINCR    ,TOTALINCR,FG_INPUT_FIELD,FG_CI   ,FG_SST   ,&
            &REF_FIELD,SAVEINC,SNOW_DENSITY,&
            &SST_NMC  ,SST_CLIMATE,SICE_CLIMATE,SICE,RLAKEMASK,&
            &LAKEMASK ,LANAL_NMC,SICE_NMC
USE YOMFIELDS, ONLY : NLEN_ONE_SUPERFIELD,NLEN_FIELDS,NUM_FIELDS,&
            &FIELDS   ,NFIELD_LEN,NFIELD_CODE,NFIELD_DATE,&
            &NFIELD_TIME,NFIELD_FILE
USE COMOBS   , ONLY : NLENDDR  ,NLENCMA  ,NRAW_OBS_ORIGINAL,&
            &N_SDEPTH ,N_SFALL  ,N_T2M    ,N_RH2M, &
            &OBS_RAWTABLE,&
            &OBS_SDEPTH,OBS_SFALL,OBS_T2M  ,OBS_RH2M
USE COMRES   , ONLY : NDGL     ,NLOEN    ,NLAT_PTR ,ARESOL
USE YOMSSA   , ONLY : NMAXSCAN ,L_USE_REFERENCE,&
            &L_SNOW_ANALYSIS,L_T2M_ANALYSIS,L_RH2M_ANALYSIS,L_SST_ANALYSIS,&
            &L_MAKEICE,L_OI     ,L_USE_REFERENCE
use yomiod   , only : nout, nstderr
use yomiodssa, only : ndevnull


IMPLICIT NONE

character*(*), intent(in) :: cd_case

! === END OF INTERFACE BLOCK ===
INTERFACE
#include "allocate_msg.h"
END INTERFACE

INTEGER_M :: iout

#ifdef FUJITSU
iout = NDEVNULL
#else
iout = NOUT
#endif

write(NOUT  ,*)'ALLOC_MEM: "'//cd_case//'"'

if (cd_case == 'RESOLUTION') then

  allocate(NLOEN(0:NDGL+1))
  call allocate_msg(iout,'NLOEN', JP_intlen, size(NLOEN), shape(NLOEN))

  allocate(NLAT_PTR(0:NDGL+1))
  call allocate_msg(iout,&
   &'NLAT_PTR', JP_intlen, &
   &size(NLAT_PTR), shape(NLAT_PTR))

  allocate(ARESOL(0:NDGL+1))
  call allocate_msg(iout,'ARESOL', JP_realen, size(ARESOL), shape(ARESOL))

else if (cd_case == 'OBS_FILE') then

  continue  

else if (cd_case == 'OBS_RAWTABLE') then

  allocate(OBS_RAWTABLE(JPRAW_MAXSIZE,nraw_obs_original))
  call allocate_msg(iout,&
   &'OBS_RAWTABLE',JP_realen, &
   &size(OBS_RAWTABLE), shape(OBS_RAWTABLE))

else if (cd_case == 'OBS_DATA') then

  if (L_snow_analysis) then

    OBS_SDEPTH => OBS_RAWTABLE(:,1:n_sdepth)
    call allocate_msg(iout,&
     &'OBS_SDEPTH', 0, &
     &size(OBS_SDEPTH), shape(OBS_SDEPTH))

    OBS_SFALL => OBS_RAWTABLE(:,n_sdepth+1:n_sdepth+n_sfall)
    call allocate_msg(iout,&
     &'OBS_SFALL',0, &
     &size(OBS_SFALL), shape(OBS_SFALL))

  else if (L_t2m_analysis) then

    OBS_T2M => OBS_RAWTABLE(:,1:n_t2m)
    call allocate_msg(iout,'OBS_T2M', 0, size(OBS_T2M), shape(OBS_T2M))

  else if (L_rh2m_analysis) then

    OBS_T2M => OBS_RAWTABLE(:,1:n_t2m)
    call allocate_msg(iout,'OBS_T2M', 0, size(OBS_T2M), shape(OBS_T2M))

    OBS_RH2M => OBS_RAWTABLE(:,n_t2m+1:n_t2m+n_rh2m)
    call allocate_msg(iout,'OBS_RH2M', 0, size(OBS_RH2M), shape(OBS_RH2M))

  endif

else if (cd_case == 'FIELDS') then

  allocate(FIELDS(nlen_fields))
  call allocate_msg(iout,'FIELDS',JP_realen, size(FIELDS), shape(FIELDS))

  allocate(NFIELD_LEN(num_fields))
  call allocate_msg(iout,&
   &'NFIELD_LEN',JP_intlen, &
   &size(NFIELD_LEN), shape(NFIELD_LEN))

  allocate(NFIELD_CODE(num_fields))
  call allocate_msg(iout,&
   &'NFIELD_CODE', JP_intlen, &
   &size(NFIELD_CODE), shape(NFIELD_CODE))

  allocate(NFIELD_DATE(num_fields))
  call allocate_msg(iout,&
   &'NFIELD_DATE', JP_intlen, &
   &size(NFIELD_DATE), shape(NFIELD_DATE))

  allocate(NFIELD_TIME(num_fields))
  call allocate_msg(iout,&
   &'NFIELD_TIME', JP_intlen, &
   &size(NFIELD_TIME), shape(NFIELD_TIME))

  allocate(NFIELD_FILE(num_fields))
  call allocate_msg(iout,&
   &'NFIELD_FILE', JP_intlen, &
   &size(NFIELD_FILE), shape(NFIELD_FILE))

  allocate(FG_INPUT_FIELD(nlen_one_superfield))
  call allocate_msg(iout,&
   &'FG_INPUT_FIELD', JP_realen,&
   &size(FG_INPUT_FIELD), shape(FG_INPUT_FIELD))

  allocate(SNOW_DENSITY(nlen_one_superfield))
  call allocate_msg(iout,&
   &'SNOW_DENSITY', JP_realen,&
   &size(SNOW_DENSITY), shape(SNOW_DENSITY))

  allocate(LSMASK(nlen_one_superfield))
  call allocate_msg(iout,'LSMASK', JP_loglen,size(LSMASK),shape(LSMASK))

  allocate(RLSMASK(nlen_one_superfield))
  call allocate_msg(iout,'RLSMASK', JP_realen,size(RLSMASK),shape(RLSMASK))

  allocate(OROGRAPHY(nlen_one_superfield))
  call allocate_msg(iout,&
   &'OROGRAPHY', JP_realen,&
   &size(OROGRAPHY),shape(OROGRAPHY))

  allocate(T2M(nlen_one_superfield))
  call allocate_msg(iout,'T2M', JP_realen,size(T2M),shape(T2M))

  allocate(RINCR(nlen_one_superfield))
  call allocate_msg(iout,'RINCR', JP_realen,size(RINCR), shape(RINCR))

  allocate(INDEXV(nlen_one_superfield))
  call allocate_msg(iout,'INDEXV', JP_intlen,size(INDEXV), shape(INDEXV))

  if (L_snow_analysis) then

    allocate(SD_FIELD_PERS(nlen_one_superfield))
    call allocate_msg(iout,&
     &'SD_FIELD_PERS', JP_realen,&
     &size(SD_FIELD_PERS),shape(SD_FIELD_PERS))

    allocate(SD_FIELD_CLIM(nlen_one_superfield))
    call allocate_msg(iout,&
     &'SD_FIELD_CLIM', JP_realen,&
     &size(SD_FIELD_CLIM),shape(SD_FIELD_CLIM))

    allocate(SD_FIELD(nlen_one_superfield))
    call allocate_msg(iout,&
     &'SD_FIELD', JP_realen,&
     &size(SD_FIELD), shape(SD_FIELD))

    allocate(SF_FIELD(nlen_one_superfield))
    call allocate_msg(iout,&
     &'SF_FIELD', JP_realen,&
     &size(SF_FIELD), shape(SF_FIELD))

    allocate(RMELTING(nlen_one_superfield))
    call allocate_msg(iout,&
     &'RMELTING', JP_realen,&
     &size(RMELTING), shape(RMELTING))

    allocate(RGROWTH(nlen_one_superfield))
    call allocate_msg(iout,&
     &'RGROWTH', JP_realen,&
     &size(RGROWTH), shape(RGROWTH))

  else if (L_rh2m_analysis) then

    allocate(TD2M(nlen_one_superfield))
    call allocate_msg(iout,'TD2M', JP_realen,size(TD2M),shape(TD2M))

    allocate(RH2M(nlen_one_superfield))
    call allocate_msg(iout,'RH2M', JP_realen,size(RH2M),shape(RH2M))
  else if (L_sst_analysis) then
    allocate(SST_NMC(nlen_one_superfield))
    call allocate_msg(iout, 'SST_NMC', JP_realen,size(SST_NMC),shape(SST_NMC))
    allocate(SICE_NMC(nlen_one_superfield))
    call allocate_msg(iout,'SICE_NMC',JP_realen,size(SICE_NMC),shape(SICE_NMC))
    allocate(SST_CLIMATE(nlen_one_superfield))
    call allocate_msg(iout, 'SST_CLIMATE', JP_realen,&
     & size(SST_CLIMATE),shape(SST_CLIMATE))
    allocate(SICE_CLIMATE(nlen_one_superfield))
    call allocate_msg(iout, 'SICE_CLIMATE', JP_realen,&
     & size(SICE_CLIMATE),shape(SICE_CLIMATE))
    allocate(SICE(nlen_one_superfield))
    call allocate_msg(iout, 'SICE', JP_realen,&
     &size(SICE),shape(SICE))
    allocate(RLAKEMASK(nlen_one_superfield))
    call allocate_msg(iout, 'RLAKEMASK', JP_realen,&
     &size(RLAKEMASK),shape(RLAKEMASK))
    allocate(LAKEMASK(nlen_one_superfield))
    call allocate_msg(iout, 'LAKEMASK', JP_loglen,&
     &size(LAKEMASK),shape(LAKEMASK))
    allocate(LANAL_NMC(nlen_one_superfield))
    call allocate_msg(iout, 'LANAL_NMC', JP_loglen,&
     &size(LANAL_NMC),shape(LANAL_NMC))
    allocate(FG_CI(nlen_one_superfield))
    call allocate_msg(iout, 'FG_CI', JP_realen,&
     &size(FG_CI),shape(FG_CI))
    allocate(FG_SST(nlen_one_superfield))
    call allocate_msg(iout, 'FG_SST', JP_realen,&
     &size(FG_SST),shape(FG_SST))

  endif

  if (L_use_reference) then
    allocate(REF_FIELD(nlen_one_superfield))
    call allocate_msg(iout,&
     &'REF_FIELD', JP_realen,&
     &size(REF_FIELD), shape(REF_FIELD))
  endif

  if (L_sst_analysis .or. L_makeice) then
    allocate(TSURF(nlen_one_superfield))
    call allocate_msg(iout,'TSURF', JP_realen,size(TSURF), shape(TSURF))
  endif

  if (L_makeice) then
    allocate(RLSMASK_ADJ(nlen_one_superfield))
    call allocate_msg(iout,&
     &'RLSMASK_ADJ', JP_realen,&
     &size(RLSMASK_ADJ), shape(RLSMASK_ADJ))

    allocate(LSMASK_ADJ(nlen_one_superfield))
    call allocate_msg(iout,&
     &'LSMASK_ADJ', JP_loglen,&
     &size(LSMASK_ADJ), shape(LSMASK_ADJ))
  else
    RLSMASK_ADJ => RLSMASK
    call allocate_msg(iout,&
     &'RLSMASK_ADJ', 0,&
     &size(RLSMASK_ADJ), shape(RLSMASK_ADJ))

    LSMASK_ADJ => LSMASK
    call allocate_msg(iout,&
     &'LSMASK_ADJ', 0,&
     &size(LSMASK_ADJ), shape(LSMASK_ADJ))
  endif

else if (cd_case == 'SAVEINC') then

  allocate(TOTALINCR(nlen_one_superfield))
  call allocate_msg(iout,&
   &'TOTALINCR', JP_realen,&
   &size(TOTALINCR), shape(TOTALINCR))

  if (.not. L_OI) then
    allocate(SAVEINC(nlen_one_superfield,nmaxscan))
    call allocate_msg(iout,&
     &'SAVEINC', JP_realen,&
     &size(SAVEINC), shape(SAVEINC))
  endif

else if (cd_case == 'COORDINATES') then

  allocate(ALAT(0:NDGL+1))
  call allocate_msg(iout,'ALAT',JP_realen, size(ALAT), shape(ALAT))

  allocate(RLATLON(2,nlen_one_superfield))
  call allocate_msg(iout,'RLATLON',JP_realen, size(RLATLON), shape(RLATLON))

else
  write(NSTDERR,*)'ALLOC_MEM: Unrecognized keyword "'//cd_case//'"'
  call ENDRUN
endif

END SUBROUTINE alloc_mem
