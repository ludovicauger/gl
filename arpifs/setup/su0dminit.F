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
!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPRTRNS  ,LMESSP
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETA   ,MYSETB   ,
     &            MYSETAF  ,LPARALLEL

      IMPLICIT LOGICAL (L)


      if (lmessp) then

!***    MPI version 
!       -----------

        if(.not.lparallel) then
          call mpe_init(.false.,ierror)
          lparallel=.true.
        endif

        myproc=mpe_myrank()
        if (myproc.gt.nproc) then
          call abor1(
     &        ' *** INCONSISTENCY IN NUMBER OF PROCESSORS USED ***')
        endif
      else
        myproc=1
      endif
      do jj=1,nproc
        nprcids(jj)=jj
      enddo

!     a-set and b-set for the actual PE is determined

      myseta=mod(myproc-1,nproca)+1
      mysetb=(myproc-1)/nproca+1
      mysetaf=mod(myproc-1,nprtrns)+1

      return
      end
