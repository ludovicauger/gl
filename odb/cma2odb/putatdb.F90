SUBROUTINE putatdb(cdretr, kset, kinfo, kinfolen)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE oml_mod
use odb_module
USE yomdb
USE YOMCOCTP, only : NGTHRB, NSCAT2, NSSMI, NSTRESAT, NSATEM, &
 & NSCATT, NSATOB, NRADAR, NLIMB, NSMOS, NGPSRO, NDWLPCD
USE context, only : mctx_debug_proc
USE yomct0, only : LECMWF

implicit none
#include "getactivedb.h"
#include "abortdb.h"
#include "append_num.h"

character(len=*)        , intent(in)    :: cdretr
INTEGER(KIND=JPIM)         , intent(in) :: kset, kinfolen
INTEGER(KIND=JPIM)      , intent(inout) :: kinfo(kinfolen)
INTEGER(KIND=JPIM)                      :: ipool, iret, inrow, ihandle
INTEGER(KIND=JPIM)                      :: itype, icdt, iobt, ikey(2), jup, imxupd
INTEGER(KIND=JPIM)                      :: iset, j, i
INTEGER(KIND=JPIM)      , parameter     :: imult = 100
character(len=80) ::  cltable, cl_link
logical :: LLeCMA, LLCCMA, LLPREODB, LLPRESCREEN
logical :: llput, llzerolinkptr
INTEGER(KIND=JPIM)      ,parameter      :: timesort_index_default = 1 ! == yes
INTEGER(KIND=JPIM)      ,save           :: timesort_index = timesort_index_default
logical                 , save          :: first_time = .TRUE.
character(len=len(cdretr)+20)           :: clhook
INTEGER(KIND=JPIM) :: ilen_clhook
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "activedb.h"
#include "openmp_obs.h"

ilen_clhook = len(clhook)
IF (LHOOK) CALL APPEND_NUM(CLHOOK, 'PUTATDB:'//trim(cdretr), kset, &
                          &cdelim=',', kdoutlen=ilen_clhook)
IF (LHOOK) CALL DR_HOOK(CLHOOK(1:ilen_clhook),0,ZHOOK_HANDLE)

!$ CALL OML_SET_LOCK

ihandle = getactivedb()

if (first_time) then
  CALL util_igetenv('ODB_TIMESORT_INDEX', timesort_index_default, timesort_index)
  first_time = .FALSE.
endif

LLECMA = (CACTIVEDB == 'ECMA' .or. CACTIVEDB == 'ECMASCR')
LLCCMA = (CACTIVEDB == 'CCMA')
LLPREODB = (CACTIVEDB == 'PREODB')
LLPRESCREEN = (CACTIVEDB == 'PRESCREEN')

inrow = 0
if (kinfolen >= 1) inrow = kinfo(1)
llput = (inrow >= 0)

ipool = -1
if (kinfolen >= 2) ipool = kinfo(2)

itype = 0
if (kinfolen >= 3) itype = kinfo(3)

llzerolinkptr = .FALSE.
if (kinfolen >= 4) llzerolinkptr = (kinfo(4) /= 0)

iset = kset
if (iset == MDIDB) iset = -1
iobt = -1
icdt = -1
cltable = '<default>'
if (len(cdretr) >= 6) then
  if (cdretr(1:6) == '@INDEX' .and. itype .eq. -1 .and. LLeCMA) then
! do not sort yet index table
     timesort_index = 0
     first_time = .TRUE.
  end if
end if
if (len(cdretr) >= 4) then
  if (cdretr(1:4) == '@SAT') then
    iobt = mod(itype, imult)
    icdt = itype/imult
    if (iobt == NSATEM) then
      IF (icdt == NSMOS) then
        cltable = '@smos'
      else if (icdt == NSTRESAT) then
        cltable = '@resat'
      endif
    else if (iobt == NLIMB .and. icdt == NGPSRO) then
       cltable = '@gnssro'
    else if (iobt == NSATOB) then
      cltable = '@satob'
    else if (iobt == NSCATT) then
      cltable = '@scatt'
    else if (iobt == NRADAR) then
      if (icdt == 0) then
        cltable = '@radar_station'
      ELSE
        cltable = '@radar'
      ENDIF
    else if (iobt == NLIMB) then
      cltable = '@limb'
    else if (icdt == NDWLPCD) then
      cltable = '@aeolus_hdr'
    endif
  endif
endif

if (mctx_debug_proc == -1 .or. mctx_debug_proc == ODBMP_myproc) then
  write(0,'(i4,a,i2,a)') &
   & ODBMP_myproc, '> PUTATDB[it#',it,'](retr='//trim(cdretr)// &
   & ', db='//trim(COPENDB(NACTIVEDB))
  write(0,'(a,i4,a,i3,a,i2,a,i3,a,i8,a,L1,a)') &
   & '       set=',iset,', poolno=',ipool, &
   & ', obstype=',iobt,', codetype=',icdt, &
   & ', inrow=',inrow,', llput=',llput, &
   & ', cltable='//trim(cltable)//')' 
endif

if (CACTIVERETR /= cdretr) then
  if (.not.LACTIVERETR) then
    CALL abortdb('PUTATDB', &
     & 'No retrieval active for "'//trim(cdretr)//'"',kset) 
  else
    CALL abortdb('PUTATDB', &
     & 'Wrong retrieval "'//trim(cdretr)//'". Active one is "'//&
     & trim(CACTIVERETR)//'"',kset) 
  endif
endif

select case (cdretr)
case ('@DESC')
  cltable = '@desc'
  if (llput) then
    if (LLPREODB) then
      CALL rlinks('hdr'  , MLNK_DESC2HDR , ROBHDR)
    ELSEIF (LLeCMA .or. LLCCMA) then
      CALL rlinks('timeslot_index' , MLNK_DESC2TIMESLOT_INDEX , ROBHDR, .TRUE.)
    endif
    iret = ODB_put(ihandle, cltable, ROBHDR, inrow, poolno=ipool)
  endif
  if (associated(ROBHDR)) then
    deallocate(ROBHDR)
    nullify(ROBHDR)
  endif
  NROWS_ROBHDR = 0
  NCOLS_ROBHDR = 0

case ('@POOLMASK')
  cltable = '@poolmask'
  if (llput) then
    iret = ODB_put(ihandle, cltable, ROBSU, inrow, poolno=ipool)
  endif
  if (associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif
  NROWS_ROBSU = 0
  NCOLS_ROBSU = 0

case ('@TIMESLOT_INDEX')
  cltable = '@timeslot_index'
  if (llput) then
    CALL rlinks('index' , MLNK_TIMESLOT_INDEX2INDEX , ROBHDR, .TRUE.)
    iret = ODB_put(ihandle, cltable, ROBHDR, inrow, poolno=ipool)
  endif
  if (associated(ROBHDR)) then
    deallocate(ROBHDR)
    nullify(ROBHDR)
  endif
  NROWS_ROBHDR = 0
  NCOLS_ROBHDR = 0

case ('@INDEX')
  cltable = '@index'
!*AF  write(0,*) 'putatdb llput = ', llput, ' itype = ', itype, 'LLECMA = ', LLeCMA
!*AF    do i=1, size(ROBHDR(:,1))
!*AF      write(0,*) 'ROBHDR-0 in putatdb ', ROBHDR(i,MDB_TSLOT_AT_INDEX), ROBHDR(i, MLNK_INDEX2HDR(1))
!*AF    end do
  if (llput) then
    if (itype .ne. 1 .or. LLeCMA) then  ! if CCMA in minimization, links are already computed
    CALL rlinks('hdr' , MLNK_INDEX2HDR , ROBHDR, .TRUE.)
    end if
    if (timesort_index /= 0) then ! need to sort only if we know timeslots
      ikey(1) =  MDB_TSLOT_AT_INDEX
      ikey(2) =  MLNK_INDEX2HDR(1)
      CALL keysort(iret,ROBHDR(:,1:),inrow,multikey=ikey(1:2))
    else if (itype .eq. -1) then
!     write(0,*)'*** @INDEX-table for pool=',ipool,' has NOT been time-sorted yet'
      timesort_index = timesort_index_default
    else
!     write(0,*)'***Warning: @INDEX-table for pool=',ipool,' has NOT been time-sorted'
    endif
!*AF    do i=1, size(ROBHDR(:,1))
!*AF      write(0,*) 'RBOHDR in putatdb ', ROBHDR(i,MDB_TSLOT_AT_INDEX), ROBHDR(i, MLNK_INDEX2HDR(1))
!*AF    end do
    iret = ODB_put(ihandle, cltable, ROBHDR, inrow, poolno=ipool)
  endif
  if (associated(ROBHDR)) then
    deallocate(ROBHDR)
    nullify(ROBHDR)
  endif
  NROWS_ROBHDR = 0
  NCOLS_ROBHDR = 0

case ('@HDR')
  cltable = '@hdr'
  if (llput) then
    if (LLPREODB .or. LLPRESCREEN) then
      CALL rlinks('body'   , MLNK_HDR2BODY   , ROBHDR)
    ELSEIF (LLeCMA .or. LLCCMA) then
      CALL rlinks('sat'    , MLNK_HDR2SAT    , ROBHDR, .TRUE.)
      CALL rlinks('modsurf', MLNK_HDR2MODSURF, ROBHDR, .TRUE.)
      CALL rlinks('surfbody_feedback', MLNK_HDR2SURFBODY_FEEDBACK, ROBHDR, .TRUE.)
      CALL rlinks('gbrad', MLNK_HDR2GBRAD, ROBHDR, .TRUE.)
      CALL rlinks('raingg', MLNK_HDR2RAINGG, ROBHDR, .TRUE.)
      CALL rlinks('conv', MLNK_HDR2CONV, ROBHDR, .TRUE.)
      CALL rlinks('body'   , MLNK_HDR2BODY   , ROBHDR, .TRUE.)
      CALL rlinks('auxiliary'   , MLNK_HDR2AUXILIARY   , ROBHDR, .TRUE.)
      imxupd = ODB_getval(ihandle, '$nmxupd')
      if (llzerolinkptr) then 
        do j=1,size(MLNK_HDR2BODY)
          ROBHDR(1:inrow,MLNK_HDR2ERRSTAT(j)) = ROBHDR(1:inrow,MLNK_HDR2BODY(j))
          do jup=1,imxupd
            ROBHDR(1:inrow,MLNK_HDR2UPDATE(j,jup)) = ROBHDR(1:inrow,MLNK_HDR2BODY(j))
          enddo ! do jup=1,imxupd
        enddo ! do j=1,size(MLNK_HDR2BODY)
      endif
    endif
!*AF    write(0,*) 'PUTATDB table @HDR inrow = ', inrow, ' ipool = ', ipool
    iret = ODB_put(ihandle, cltable, ROBHDR, inrow, poolno=ipool)
  endif
  if (associated(ROBHDR)) then
    deallocate(ROBHDR)
    nullify(ROBHDR)
  endif
  NROWS_ROBHDR = 0
  NCOLS_ROBHDR = 0

case ('@BODY')
  cltable = '@body'
  if (llput) then
    iret = ODB_put(ihandle, cltable, ROBODY, inrow, poolno=ipool)
  endif
  if (associated(ROBODY)) then
    deallocate(ROBODY)
    nullify(ROBODY)
  endif
  NROWS_ROBODY = 0
  NCOLS_ROBODY = 0

case ('@ERRSTAT')
  cltable = '@errstat'
  if (llput) then
    iret = ODB_put(ihandle, cltable, ROBODY, inrow, poolno=ipool)
  endif
  if (associated(ROBODY)) then
    deallocate(ROBODY)
    nullify(ROBODY)
  endif
  NROWS_ROBODY = 0
  NCOLS_ROBODY = 0

case ('@GBRAD')
cltable = '@gbrad'
if (llput) then
  if (LLeCMA .or. LLCCMA) then
    CALL rlinks('gbrad_body', MLNK_GBRAD2GBRAD_BODY, SATHDR, .TRUE.)
  endif
  iret = ODB_put(ihandle, cltable, SATHDR, inrow, poolno=ipool)
endif
if (associated(SATHDR)) then
  deallocate(SATHDR)
  nullify(SATHDR)
endif
NROWS_SATHDR = 0
NCOLS_SATHDR = 0

case ('@RAINGG')
cltable = '@raingg'
if (llput) then
  if (LLeCMA .or. LLCCMA) then
    CALL rlinks('raingg_body', MLNK_RAINGG2RAINGG_BODY, SATHDR, .TRUE.)
  endif
  iret = ODB_put(ihandle, cltable, SATHDR, inrow, poolno=ipool)
endif
if (associated(SATHDR)) then
  deallocate(SATHDR)
  nullify(SATHDR)
endif
NROWS_SATHDR = 0
NCOLS_SATHDR = 0

case ('@FCDIAGNOSTIC')
cltable = '@fcdiagnostic'
if (llput) then
  iret = ODB_put(ihandle, cltable, SATHDR, inrow, poolno=ipool)
endif  
if (associated(SATHDR)) then
  deallocate(SATHDR)
  nullify(SATHDR)
endif  
NROWS_SATHDR = 0
NCOLS_SATHDR = 0

case ('@AUXILIARY')
  cltable = '@auxiliary'
  CALL rlinks('auxiliary'   , MLNK_AUXILIARY2AUXILIARY_BODY   , SATHDR, .TRUE.)
  if (llput) then
    iret = ODB_put(ihandle, cltable, SATHDR, inrow, poolno=ipool)
  endif
  if (associated(SATHDR)) then
    deallocate(SATHDR)
    nullify(SATHDR)
  endif
  NROWS_SATHDR = 0
  NCOLS_SATHDR = 0

case ('@RADAR_BODY')
  cltable = '@radar_body'
  if (llput) then
    iret = ODB_put(ihandle, cltable, ROBODY, inrow, poolno=ipool)
  endif
  if (associated(ROBODY)) then
    deallocate(ROBODY)
    nullify(ROBODY)
  endif
  NROWS_ROBODY = 0
  NCOLS_ROBODY = 0

case ('@UPDATE')
  if (llput) then
    CALL append_num(cltable, '@update_', kset)
    iret = ODB_put(ihandle, cltable, ROBODY, inrow, poolno=ipool)
  endif
  if (associated(ROBODY)) then
    deallocate(ROBODY)
    nullify(ROBODY)
  endif
  NROWS_ROBODY = 0
  NCOLS_ROBODY = 0

case ('@FCDIAGNOSTIC_BODY')
  if (llput) then
    CALL append_num(cltable, '@fcdiagnostic_body_', kset)
    iret = ODB_put(ihandle, cltable, SATBODY, inrow, poolno=ipool)
  endif
  if (associated(SATBODY)) then
    deallocate(SATBODY)
    nullify(SATBODY)
  endif
  NROWS_SATBODY = 0
  NCOLS_SATBODY = 0

case ('@ENSEMBLE')
  cltable= '@ensemble'
  if (llput) then
! AF links are not set properly here; do it manually!!!
   iret = ODB_put(ihandle, cltable, SATHDR, inrow, poolno=ipool)
  endif
  if (associated(SATHDR)) then
    deallocate(SATHDR)
    nullify(SATHDR)
  endif
  NROWS_SATHDR = 0
  NCOLS_SATHDR = 0

case ('@ENKF')
  if (llput) then
    CALL append_num(cltable, '@enkf_', kset)
    iret = ODB_put(ihandle, cltable, ROBODY, inrow, poolno=ipool)
  endif
  if (associated(ROBODY)) then
    deallocate(ROBODY)
    nullify(ROBODY)
  endif
  NROWS_ROBODY = 0
  NCOLS_ROBODY = 0

case ('@ENDA')
  if (llput) then
    CALL append_num(cltable, '@enda_', kset)
    iret = ODB_put(ihandle, cltable, ROBODY, inrow, poolno=ipool)
  endif
  if (associated(ROBODY)) then
    deallocate(ROBODY)
    nullify(ROBODY)
  endif
  NROWS_ROBODY = 0
  NCOLS_ROBODY = 0
    
case ('@SAT')
cltable = '@sat'
if (llput) then
  CALL rlinks('radiance' , MLNK_SAT2RADIANCE  , SATHDR, .TRUE.)
  CALL rlinks('resat'    , MLNK_SAT2RESAT     , SATHDR, .TRUE.)
  CALL rlinks('satob'    , MLNK_SAT2SATOB     , SATHDR, .TRUE.)
  CALL rlinks('limb'     , MLNK_SAT2LIMB      , SATHDR, .TRUE.)
  CALL rlinks('scatt'    , MLNK_SAT2SCATT     , SATHDR, .TRUE.)
  CALL rlinks('ssmi'     , MLNK_SAT2SSMI      , SATHDR, .TRUE.)
  CALL rlinks('smos'     , MLNK_SAT2SMOS      , SATHDR, .TRUE.)
  CALL rlinks('radar'    , MLNK_SAT2RADAR     , SATHDR, .TRUE.)
  CALL rlinks('gnssro'   , MLNK_SAT2GNSSRO    , SATHDR, .TRUE.)
  CALL rlinks('aeolus_hdr' , MLNK_SAT2AEOLUS_HDR, SATHDR, .TRUE.)

  iret = ODB_put(ihandle, cltable, SATHDR, inrow, poolno=ipool)
endif
if (associated(SATHDR)) then
  deallocate(SATHDR)
  nullify(SATHDR)
endif
NROWS_SATHDR = 0
NCOLS_SATHDR = 0

case ('@RADIANCE')
cltable = '@radiance'
if (llput) then
  CALL rlinks('collocated_imager_information' , MLNK_RADIANCE2COLLOC_IM_INFO , ROBHDR, .TRUE.)
  CALL rlinks('allsky' , MLNK_RADIANCE2ALLSKY , ROBHDR, .TRUE.)
  CALL rlinks('cloud_sink' , MLNK_RADIANCE2CLOUD_SINK , ROBHDR, .TRUE.)
  CALL rlinks('radiance_body' , MLNK_RADIANCE2RADIANCE_BODY , ROBHDR, .TRUE.)

  iret = ODB_put(ihandle, cltable, ROBHDR, inrow, poolno=ipool)
endif
if (associated(ROBHDR)) then
  deallocate(ROBHDR)
  nullify(ROBHDR)
endif
NROWS_ROBHDR = 0
NCOLS_ROBHDR = 0

case ('@CONV')
cltable = '@conv'
if (llput) then
  if (LLeCMA .or. LLCCMA) then
    CALL rlinks('conv_body', MLNK_CONV2CONV_BODY, SATHDR, .TRUE.)
  endif
  iret = ODB_put(ihandle, cltable, SATHDR, inrow, poolno=ipool)
endif
if (associated(SATHDR)) then
  deallocate(SATHDR)
  nullify(SATHDR)
endif
NROWS_SATHDR = 0
NCOLS_SATHDR = 0

case ('@AEOLUS_AUXMET')
cltable = '@aeolus_auxmet'
if (llput) then
  iret = ODB_put(ihandle, cltable, SATHDR, inrow, poolno=ipool)
endif
if (associated(SATHDR)) then
  deallocate(SATHDR)
  nullify(SATHDR)
endif
NROWS_SATHDR = 0
NCOLS_SATHDR = 0

case ('@AEOLUS_L2C')
cltable = '@aeolus_l2c'
if (llput) then
  iret = ODB_put(ihandle, cltable, SATHDR, inrow, poolno=ipool)
endif
if (associated(SATHDR)) then
  deallocate(SATHDR)
  nullify(SATHDR)
endif
NROWS_SATHDR = 0
NCOLS_SATHDR = 0 

case ('@ALLSKY')
cltable = '@allsky'
if (llput) then
  if (LLeCMA .or. LLCCMA) then
    CALL rlinks('allsky_body', MLNK_ALLSKY2ALLSKY_BODY, SATHDR, .TRUE.)
  endif
  iret = ODB_put(ihandle, cltable, SATHDR, inrow, poolno=ipool)
endif
if (associated(SATHDR)) then
  deallocate(SATHDR)
  nullify(SATHDR)
endif
NROWS_SATHDR = 0
NCOLS_SATHDR = 0


case ('@COLLOCATED_IMAGER_INFORMATION')
cltable = '@collocated_imager_information'
if (llput) then
  iret = ODB_put(ihandle, cltable, SATHDR, inrow, poolno=ipool)
endif
if (associated(SATHDR)) then
  deallocate(SATHDR)
  nullify(SATHDR)
endif
NROWS_SATHDR = 0
NCOLS_SATHDR = 0

case ('@CLOUD_SINK')
cltable = '@cloud_sink'
if (llput) then
  iret = ODB_put(ihandle, cltable, SATHDR, inrow, poolno=ipool)
endif
if (associated(SATHDR)) then
  deallocate(SATHDR)
  nullify(SATHDR)
endif
NROWS_SATHDR = 0
NCOLS_SATHDR = 0

case ('@AUXILIARY_BODY')
  cltable = '@auxiliary_body'
  if (llput) then
    iret = ODB_put(ihandle, cltable, SATBODY, inrow, poolno=ipool)
  endif
  if (associated(SATBODY)) then
    deallocate(SATBODY)
    nullify(SATBODY)
  endif
  NROWS_SATBODY = 0
  NCOLS_SATBODY = 0

case ('@GBRAD_BODY')
  cltable = '@gbrad_body'
  if (llput) then
    iret = ODB_put(ihandle, cltable, SATBODY, inrow, poolno=ipool)
  endif
  if (associated(SATBODY)) then
    deallocate(SATBODY)
    nullify(SATBODY)
  endif
  NROWS_SATBODY = 0
  NCOLS_SATBODY = 0

case ('@RAINGG_BODY')
  cltable = '@raingg_body'
  if (llput) then
    iret = ODB_put(ihandle, cltable, SATBODY, inrow, poolno=ipool)
  endif
  if (associated(SATBODY)) then
    deallocate(SATBODY)
    nullify(SATBODY)
  endif
  NROWS_SATBODY = 0
  NCOLS_SATBODY = 0

case ('@ALLSKY_BODY')
  cltable = '@allsky_body'
  if (llput) then
    iret = ODB_put(ihandle, cltable, SATBODY, inrow, poolno=ipool)
  endif
  if (associated(SATBODY)) then
    deallocate(SATBODY)
    nullify(SATBODY)
  endif
  NROWS_SATBODY = 0
  NCOLS_SATBODY = 0

case ('@CONV_BODY')
  cltable = '@conv_body'
  if (llput) then
    iret = ODB_put(ihandle, cltable, SATBODY, inrow, poolno=ipool)
  endif
  if (associated(SATBODY)) then
    deallocate(SATBODY)
    nullify(SATBODY)
  endif
  NROWS_SATBODY = 0
  NCOLS_SATBODY = 0
  
case ('@RADIANCE_BODY')
  cltable = '@radiance_body'
  if (llput) then
!write(0,*) 'llput is true radiance_body', inrow, ipool
    iret = ODB_put(ihandle, cltable, SATBODY, inrow, poolno=ipool)
  endif
  if (associated(SATBODY)) then
    deallocate(SATBODY)
    nullify(SATBODY)
  endif
  NROWS_SATBODY = 0
  NCOLS_SATBODY = 0

case ('@SATHDR')
if (llput) then
  if (LLeCMA .or. LLCCMA) then
    if (cltable == '@satob') then
      continue
    else if (cltable == '@limb') then
      continue
    else if (cltable == '@gnssro') then
      CALL rlinks('gnssro_body', MLNK_GNSSRO2GNSSRO_BODY, SATHDR, .TRUE.)
    else if (cltable == '@scatt') then
      CALL rlinks('scatt_body', MLNK_SCATT2SCATT_BODY, SATHDR, .TRUE.)
    else if (cltable == '@ssmi') then
      CALL rlinks('ssmi_body', MLNK_SSMI2SSMI_BODY, SATHDR, .TRUE.)
    else if (cltable == '@radar') then
      CALL rlinks('radar_body', MLNK_RADAR2RADAR_BODY, SATHDR, .TRUE.)
    else if (cltable == '@aeolus_hdr') then
      CALL rlinks('aeolus_auxmet', MLNK_AEOLUS_HDR2AEOLUS_AUXMET, SATHDR, .TRUE.)
      CALL rlinks('aeolus_l2c', MLNK_AEOLUS_HDR2AEOLUS_L2C, SATHDR, .TRUE.)
    else if (cltable == '@resat') then
      CALL rlinks('resat_averaging_kernel', MLNK_RESAT2RESAT_AK, SATHDR, .TRUE.)
    endif
  endif
  iret = ODB_put(ihandle, cltable, SATHDR, inrow, poolno=ipool)
endif
if (associated(SATHDR)) then
  deallocate(SATHDR)
  nullify(SATHDR)
endif
NROWS_SATHDR = 0
NCOLS_SATHDR = 0

case ('@SATBODY')
  cltable = trim(cltable)//'_body'
  if (llput) then
    iret = ODB_put(ihandle, cltable, SATBODY, inrow, poolno=ipool)
  endif
  if (associated(SATBODY)) then
    deallocate(SATBODY)
    nullify(SATBODY)
  endif
  NROWS_SATBODY = 0
  NCOLS_SATBODY = 0

case ('@RESAT_AVERAGING_KERNEL')
  cltable = '@resat_averaging_kernel'
  if (llput) then
    iret = ODB_put(ihandle, cltable, SATBODY, inrow, poolno=ipool)
  endif
  if (associated(SATBODY)) then
    deallocate(SATBODY)
    nullify(SATBODY)
  endif
  NROWS_SATBODY = 0
  NCOLS_SATBODY = 0

case ('@SATPRED')
  cltable = trim(cltable)//'_pred'
  if (llput) then
    iret = ODB_put(ihandle, cltable, SATPRED, inrow, poolno=ipool)
  endif
  if (associated(SATPRED)) then
    deallocate(SATPRED)
    nullify(SATPRED)
  endif
  NROWS_SATPRED = 0
  NCOLS_SATPRED = 0

case ('@MODSURF')
  cltable = '@modsurf'
  if (llput) then
    iret = ODB_put(ihandle, cltable, SATHDR, inrow, poolno=ipool)
  endif
  if (associated(SATHDR)) then
    deallocate(SATHDR)
    nullify(SATHDR)
  endif
  NROWS_SATHDR = 0
  NCOLS_SATHDR = 0

case ('@SURFBODY_FEEDBACK')
  cltable = '@surfbody_feedback'
  if (llput) then
    iret = ODB_put(ihandle, cltable, SATBODY, inrow, poolno=ipool)
  endif
  if (associated(SATBODY)) then
    deallocate(SATBODY)
    nullify(SATBODY)
  endif
  NROWS_SATBODY = 0
  NCOLS_SATBODY = 0

case default
  CALL abortdb('PUTATDB','Unsupported retrieval ="'//trim(cdretr)//'"',kset)
end select

if (cltable /= ' ') then
  CALL unmapdb(it)
  if (L_swapout) then
    iret = ODB_swapout(ihandle, cltable, poolno=ipool, save=llput)
  endif
endif

if (mctx_debug_proc == -1 .or. mctx_debug_proc == ODBMP_myproc) then
  write(0,'(i4,a,i2,a)') &
   & ODBMP_myproc, '> PUTATDB[it#',it,'](retr='//trim(cdretr)// &
   & ', db='//trim(COPENDB(NACTIVEDB))
   write(0,'(a,i4,a,i3,a,i2,a,i3,a,i8,a,L1,a)') &
   & '       set=',iset,', poolno=',ipool, &
   & ', obstype=',iobt,', codetype=',icdt, &
   & ', inrow=',inrow,', llput=',llput, &
   & ', cltable='//trim(cltable)//')' 
endif

CACTIVERETR = ' '
LACTIVERETR = .FALSE.

9999 continue

!$ CALL OML_UNSET_LOCK

IF (LHOOK) CALL DR_HOOK(CLHOOK(1:ilen_clhook),1,ZHOOK_HANDLE)

CONTAINS

subroutine rlinks(clinktable, klink, parray, ldskip)
USE odbshared, ONLY : UNDEFDB_actual
USE odbgetput, ONLY : ODB_gethandle
implicit none
character(len=*), intent(in) :: clinktable
INTEGER(KIND=JPIM),          intent(in) :: klink(:)
REAL(KIND=JPRB),          intent(inout) :: parray(:,0:)
logical,intent(in), optional :: ldskip
INTEGER(KIND=JPIM) :: j, ioffset, idummy, itmp
logical :: llskip
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('PUTATDB:RLINKS',0,ZHOOK_HANDLE)

!-- Some safeguarding ...
if (size(klink) /= 2) goto 99999
if (klink(1) == UNDEFDB_actual) goto 99999
if (klink(2) == UNDEFDB_actual) goto 99999
iret = ODB_gethandle(ihandle, '@'//clinktable, abort=.FALSE.)
if (iret <= 0)  goto 99999 ! No such table present
!write(0,'(1x,a,2i15,a,i15)') &
!  & 'rlinks('//trim(clinktable)//',klink(1:2)=',klink(1:2),'); UNDEFDB_actual=',UNDEFDB_actual

llskip = .FALSE.
if (present(ldskip)) then
  llskip = ldskip
endif

if (llskip) then
  ioffset = 0
else
  iret = ODB_getsize(ihandle, '@'//clinktable,ioffset, idummy, poolno=ipool)
endif

if (L_debug) then
  write(0,*)ipool,': rlinks='//clinktable//' : ',&
   & ioffset, idummy, klink(:), inrow 
endif

do j=1,inrow
  itmp = parray(j,klink(2))
  if (itmp >= 0) then
    if (llzerolinkptr .OR. parray(j,klink(1)) == 0) then
      parray(j,klink(1)) = ioffset
    else
!--- !! Can be potentially hazardous, if klink(1)-column filled with rubbish !!
      ioffset = parray(j,klink(1))
    endif
    ioffset = ioffset + itmp
  endif
enddo

99999 continue
IF (LHOOK) CALL DR_HOOK('PUTATDB:RLINKS',1,ZHOOK_HANDLE)
end subroutine rlinks

#include "activedb_undef.h"
#include "openmp_obs_undef.h"

END SUBROUTINE putatdb
