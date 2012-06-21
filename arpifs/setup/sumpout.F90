subroutine sumpout(kulout)

!**** *sumpout*   - Sets up distributed memory variables - part 0

!     Purpose.
!     --------
!           Define basic distributed memory variables

!**   Interface.
!     ----------
!        *call* *sump0a

!        explicit arguments :
!        --------------------

!        implicit arguments :
!        --------------------

!     method.
!     -------
!        see documentation

!     externals.
!     ----------

!     reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     author.
!     -------
!        MPP Group *ECMWF*

!     modifications.
!     --------------
!        original : 95-10-01

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NOUTPUT  ,LOUTPUT
USE YOMMP    , ONLY : MYPROC   ,MYSETA   ,MYSETB


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: kulout



character*6 clout
character*10 cldateod,cltimeod,clzoneod
INTEGER_M :: ivalues(8)

!     LOCAL LOGICAL SCALARS
LOGICAL :: lloutp


!   NOUTPUT determines which PEs are going produce diagnostic output
!   The others do not output (LOUTPUT=.F.) or sends data to /dev/null

if (noutput <= 0) then
  lloutp=.false.
elseif (noutput == 1) then
  if (myseta == 1.and.mysetb == 1) then
    lloutp=.true.
  else
    lloutp=.false.
  endif
else
  lloutp=.true.
endif

if (lloutp) then
  write(clout,'(i3.3,a1,i2.2)') myseta,'_',mysetb
  open (unit=kulout, file='NODE.'//clout,action='write')
  loutput=.true.
  call date_and_time(cldateod,cltimeod,clzoneod,ivalues)
  write(kulout,'(/a,i4,a)')&
   &'--- Start of IFS output from processor ',&
   &myproc,' ----------------------------------'
  write(kulout,'(a,a,'':'',a,'':'',a/)') ' TIME OF START= ',&
   &cltimeod(1:2),cltimeod(3:4),cltimeod(5:10) 
else
  open (unit=kulout, file='/dev/null')
  loutput=.false.
endif

return
end
