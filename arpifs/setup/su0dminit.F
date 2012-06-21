      subroutine su0dminit

!**** *su0dminit*   - Sets up distributed memory environment by calling
!                     appropriate PARMACS or MPI routines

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
     &            MYPID    ,MYFATHER ,NSONS    ,MYSETAF

      IMPLICIT LOGICAL (L)


      if (lmessp) then

!***    MPI version 
!       -----------

        call mpe_init(.false.,ierror)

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
      mypid=nprcids(myproc)
      myseta=mod(myproc-1,nproca)+1
      mysetb=(myproc-1)/nproca+1
      mysetaf=mod(myproc-1,nprtrns)+1

!***  We define a flat tree for global communication

      if (myproc.eq.1) then
        myfather=-1
        nsons=nproc-1
      else
        myfather=1
        nsons=0
      endif

      return
      end
