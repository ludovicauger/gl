      SUBROUTINE INIPGO(KBLOCKS,KNBARP)

!**** *INIPGO*  - DDH output : inititialize pseudo-grib coding

!     Purpose.
!     --------
!     Compute space needed for pseudo grib coding of DDH.
!     Allocate space for real and integer blocks for subsequent
!     pseudo grib coding and output of DDH data.
!     Reset pointers and counters used for coding.

!**   Interface.
!     ----------
!        *CALL* *INIPGO(..)*

!        Explicit arguments :     KBLOCKS - number of blocks : global=1
!        --------------------                                  zonal =NDHKD
!                                                              masks =NDHNOM
!                                 KNBARP  - number of records

!        Implicit arguments :      None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   ALLPGO - memory manager allocation
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-01
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMMDDH  , ONLY : NDHCVSU  ,NDHCSSU  ,NDHVV    ,NDHVS
      USE YOMPGO   , ONLY : NPTCH    ,NPTIN    ,NPTRE    ,NPTIND   ,
     &            NLENNAM  ,NLENRBL2 ,NLENREA  ,NLENIND  ,NLENINT  ,
     &            NLENCHA

      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------


!*       1.  COMPUTE DIMENSIONS NEEDED - ALLOCATE SPACE.
!            -------------------------------------------

      NLENREA=KBLOCKS*((NFLEVG+1)*(NDHCVSU+NDHVV)+(NDHCSSU+NDHVS))
     &        +1000
      NLENIND=KNBARP
      NLENINT=NLENIND+1000
      NLENCHA=6000
      NLENNAM=12

      CALL ALLPGO

!     ------------------------------------------------------------------


!*       2.  RESET POINTERS.
!            ---------------

      NPTCH=1
      NPTIN=1
      NPTRE=1
      NPTIND=0
      NLENRBL2=0

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE INIPGO
