SUBROUTINE feedback_odb

#include "tsmbkind.h"

use yomdb
USE YOMIODSSA, ONLY : NIOCMA
USE YOMSSA   , ONLY : C_CMAFILE_OUT,L_debug_yomssa => L_DEBUG  ,&
            &L_FIELD_PRINT,L_FEEDBACK,L_SNOW_ANALYSIS,&
            &L_T2M_ANALYSIS,L_RH2M_ANALYSIS
USE PAROBS
USE COMOBS   , ONLY : NLENDDR  ,NLENCMA  ,NRAW_OBS_ORIGINAL,&
            &OBS_RAWTABLE
USE NMBRING  , ONLY : NVNUMB
use yomnumc
use yomiod, only : nout, nstderr
use yomcmhdr, only : NCMHLN, NCMBLN, NCMRACBP,NCMRACOC,&
     &NCMNLV,NCMMOR,NCMRST,&
     &NCMRREBP,NCMRREOC
use yomcmbdy, only : NCMDSTA, NCMDACBP, NCMDACOC,NCMDREBP, NCMDREOC, NCMOMF
use yomcmddr, only : NCD1CT, NCD1CD
use ecsort, only : keysort


IMPLICIT NONE


! === END OF INTERFACE BLOCK ===
INTERFACE
#include "print_rawobs.h"
END INTERFACE

INTEGER_M :: Creation_Time, Creation_Date
INTEGER_M :: itime(8)
INTEGER_M :: i_ret
INTEGER_M :: j, jj, jb, n, i_ptrcma, ivarno
INTEGER_M :: i_hdrlen, i_bodylen, i_bodyptr
INTEGER_M :: i_status_body, i_active_body, i_rejected_body
INTEGER_M :: i_status_hdr,  i_active_hdr,  i_rejected_hdr
INTEGER_M :: i_nbodies, i_prev_ptrcma
INTEGER_M :: iversion, IRETDB, INFO(0)
REAL_B ::    zvar, zrefcoord, zmodor, zdepar, ZINFO(0)
logical LL_active, LL_rejected
logical, parameter :: LL_reject_hdr = .false.
!--   1/250 i.e. snow depth from [mm] of water back to [m] of snow
REAL_B, parameter :: zsd_scaling = 0.004_JPRB
INTEGER_M :: index(nraw_obs_original)

#include "stmfunc.h"

#include "openmp_obs.h"

if (.not. L_feedback) then
  write(NOUT,*)'FEEDBACK_ODB: No ODB-feedback requested'
  return
endif

if (L_snow_analysis) then
  iversion = 1
else if (L_t2m_analysis) then
  iversion = 2
else if (L_rh2m_analysis) then
  iversion = 2
else
  iversion = 0
endif

CALL GETDB('SSAFB', iversion, IRETDB, INFO, 0, ZINFO, 0, & 
            -1, -1, -1, -1, -1, -1)

!**   Print information about rejected observations


if (L_field_print .or. L_debug_yomssa) then
  call PRINT_RAWOBS(NOUT,'REJECTED OBS')
endif


!**   Sort OBS_RAWTABLE w.r.t jpraw_robhdr to get faster (i.e. sequential access)
!     to the ODB-data. 
!     Use index-table for sorting i.e. do not reshuffle
!     OBS_RAWTABLE physically.


n = nraw_obs_original

call KEYSORT(i_ret, OBS_RAWTABLE, n,&
     &key=jpraw_robhdr, &
     &index=index, init=.TRUE.,&
     &transposed=.TRUE.)


!**   Update ODB-data from OBS_RAWTABLE


do jj=1,n
  j = index(jj)
  if (OBS_RAWTABLE(jpraw_var_no,j) /= RMDI) then
    ivarno    = IGET_VARNO(OBS_RAWTABLE(jpraw_var_no,j))

    i_ptrcma  = OBS_RAWTABLE(jpraw_robhdr,j)
    if (i_ptrcma < 1 .or. i_ptrcma > NROWS_ROBHDR) then
      CALL ABORTDB('FEEDBACK_ODB','i_ptrcma < 1 .or. i_ptrcma > NROWS_ROBHDR',i_ptrcma)
    endif

    zrefcoord = OBS_RAWTABLE(jpraw_refcoord,j)
    zmodor    = OBS_RAWTABLE(jpraw_modor,j)
    zdepar    = OBS_RAWTABLE(jpraw_departure,j)
    zvar      = OBS_RAWTABLE(jpraw_var1,j)

    jb        = OBS_RAWTABLE(jpraw_robody,j)
    if (jb < 1 .or. jb > NROWS_ROBODY) then
      CALL ABORTDB('FEEDBACK_ODB','jb < 1 .or. jb > NROWS_ROBODY',jb)
    endif

    i_status_body   = MOBODY(jb,MDBDSTA)
    i_active_body   = IBITS(i_status_body,NCMDACBP,NCMDACOC)
    i_rejected_body = IBITS(i_status_body,NCMDREBP,NCMDREOC)

    if (int(zrefcoord) == INVALID_REFCOORD) then
!--   Body rejected: flag the status word within body
      i_rejected_body = 1
!     Disqualify orography to disallow its update below
      zmodor = RMDI
    else if (zdepar /= RMDI) then
!--   Update body's obs. departure 
      if (L_snow_analysis) then

        if (ivarno == NVNUMB(25)) then
!--   A genuine snow depth departure
          ROBODY(jb,MDBOMF) = zdepar * zsd_scaling
        else if (ivarno == NVNUMB(46) .and. zvar /= RMDI) then
!--   A snow fall "departure"; same as actual value, since never analyzed
          ROBODY(jb,MDBOMF) = zvar
        endif

      else if (L_t2m_analysis) then

        if (ivarno == NVNUMB(10)) then
!--   A genuine 2 meter temperature departure 
          ROBODY(jb,MDBOMF) = zdepar
        endif

      else if (L_rh2m_analysis) then
        if ( ivarno == NVNUMB(7) .and. zvar /= RMDI ) then
!--   The following is perhaps SLIGHTLY WRONG, but at least we retain
!     connection to the rh2m departure value through FOEEWMO()-conversion
!--   2 meter dew point temperature "departure" is constructed now from 
!     analyzed rh2m-departure and observed (NOT analyzed) 2 meter temperature 

!--   >>> Changed back to rh2m departures since conversion was WRONG <<<      
          ROBODY(jb,MDBOMF) = zdepar 
        endif

      endif
      i_active_body = 1
    endif

    i_status_body = INSERT(i_status_body, i_active_body  ,NCMDACBP)
    i_status_body = INSERT(i_status_body, i_rejected_body,NCMDREBP)

    MOBODY(jb,MDBOMF) = i_status_body

!--   Update report's orography only in the following cases:

!     zmodor /= RMDI  *AND*
!     == Snow analysis: S/D variable in concern
!     == T2M analysis : Always
!     == RH2M analysis: Always

    if ( zmodor /= RMDI .and. (&
     &(L_snow_analysis .and. ivarno == NVNUMB(25)) .or.&
     &(L_t2m_analysis) .or. (L_rh2m_analysis) ) ) then
      ROBHDR(i_ptrcma,MDBMOR) = zmodor
    endif
  endif

enddo

100 continue

!**   Update ODB

CALL PUTDB('SSAFB', iversion, IRETDB, INFO, 0, ZINFO, 0)

END SUBROUTINE feedback_odb
