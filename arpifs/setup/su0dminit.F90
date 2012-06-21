subroutine su0dminit

!**** *su0dminit* - Sets up distributed memory environment by calling
!                   appropriate message passing interface routines.
!                   MPE_XXXX are ECMWF's message passing interface
!                   layer which presently calls MPI routines underneath.

!     Purpose.
!     --------
!           Define processor topology and environment 

!**   Interface.
!     ----------
!        *call* *su0dminit

!        explicit arguments :
!        --------------------

!        implicit arguments :
!        --------------------

!     method.
!     -------
!        see documentation

!     externals.
!     ----------
!        mpe_init   -  initialize message passing interface
!        mpe_myrank -  determines logical PE-number for this PE

!     reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     author.
!     -------
!        MPP Group *ECMWF*

!     modifications.
!     --------------
!        original : 95-10-01
!        modified : 00-04-17 J.Vivoda, LMESSP used with nproc=1 without MPE
!        modified : 00-05-26 E.Sevault, cleaning and introduction of LMPOFF
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,LMESSP   ,LMPOFF
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETA   ,MYSETB &
             &,LPARALLEL,MYSETV   ,MYSETW ,MYSETM   ,MYSETN


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: mpe_myrank

!     LOCAL INTEGER SCALARS
INTEGER_M :: ierror, jj

if ( lmessp .and. .not.lmpoff ) then

  myproc=mpe_myrank()
  if (myproc > nproc) then
    call abor1(' *** INCONSISTENCY IN NUMBER OF PROCESSORS USED ***')
  endif

else

  myproc=1

endif

do jj=1,nproc
  nprcids(jj)=jj
enddo

!     a-set and b-set for the actual PE is determined

call pe2set(myproc,myseta,mysetb,mysetw,mysetv)
mysetm=mysetw
mysetn=mysetv

return
end
