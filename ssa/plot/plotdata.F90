SUBROUTINE plotdata
#include "tsmbkind.h"

USE PAROBS
USE YOMIODSSA, ONLY : NIOPLOT
USE YOMSSA   , ONLY : C_SSA_TYPE,C_PLOTDATA,&
            &L_PLOTFIELDS,L_PLOTOBS,L_SNOW_ANALYSIS,L_T2M_ANALYSIS,&
            &L_RH2M_ANALYSIS
USE COMOBS   , ONLY : MOBSFILE_DATE,MOBSFILE_TIME, OBS_RAWTABLE
use yomiod, only : nout


IMPLICIT NONE


! === END OF INTERFACE BLOCK ===
INTERFACE
#include "output.h"
#include "print_rawobs.h"
END INTERFACE


INTEGER_M :: i_date, i_time
logical LL_plotdata

!234567890c234567890c234567890c234567890c234567890c234567890c234567890--
!        1         2         3         4         5         6         7
!=======================================================================

LL_plotdata = L_plotfields .or. L_plotobs

if (.not. LL_plotdata) then
  write(NOUT,*)'PLOTDATA: Plot data files creation bypassed altogether'
  return
endif


!**   Output fields processing for plotting purposes


if (L_plotfields) call OUTPUT(.FALSE.)


!**   Observation stuff

!     To improve readability of this text file, both active and rejected
!     observations are sorted w.r.t. station id


if (L_plotobs) then

  open(NIOPLOT, file=C_plotdata, status='unknown', position='rewind')

  i_date = mod(mobsfile_date,1000000)
  i_time = mobsfile_time/10000

  write(NIOPLOT,'(1x,a)') '*** Observation data on '//C_SSA_type
  write(NIOPLOT,'(1x,a,i8.6,a,i6)')&
   &'*** Analysis date=',i_date,', time=',i_time

  call PRINT_RAWOBS(NIOPLOT, 'PLOT')

  close(NIOPLOT)

endif

END SUBROUTINE plotdata
