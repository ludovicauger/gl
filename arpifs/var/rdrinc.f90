      SUBROUTINE RDRINC

!**** *RDRINC*  - reads in the increments x-xb

!     Purpose.
!     --------
!     reads in  the increments

!**   Interface.
!     ----------
!        *CALL* *RDRINC

!        Explicit arguments :      none
!        --------------------


!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------


!     Reference.
!     ----------
!       none (yet). 

!     Author.
!     -------
!        J.N. Thepaut  from RDTRA *ECMWF*

!     Modifications.
!     --------------
!        Original : 94-07-28
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!                   96-08-01 M.Fisher    Make I/O optional
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NSTART   ,NSTOP
      USE YOMDIM   , ONLY : NFPASS   ,NFLSUR   ,NSPEC2   ,NS3D     ,NS2D
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMNMIA  , ONLY : NITNMI
      USE YOMIOS   , ONLY : NIOTRFN
      USE YOMVWRK  , ONLY : NPCKFTR  ,NEXPBTR
      USE YOMRINC  , ONLY : NTLPLEN  ,SPA3I    ,SPA2I    ,LIORINC

      IMPLICIT LOGICAL(L)

      REAL, ALLOCATABLE :: ZBUF(:)
      INTEGER LOC

      INTERFACE
#include "emptb.h"
      END INTERFACE

!     ------------------------------------------------------------------

      IF (LIORINC) THEN

!*       0.1   DEFINE LENGTH OF BUFFER.
!              ------------------------

        IBLEN=((NS3D*NSPEC2*NFLSUR+NS2D*NSPEC2+
     &             NTLPLEN-1)/512+1)*512

        ALLOCATE (ZBUF(IBLEN))

!     ------------------------------------------------------------------

!*       1.    PREPARE TRAJECTORY FILE.
!              ------------------------

        IMAXRECS=NSTOP-NSTART+NITNMI+2
        INUMB=1
        IZBUFF=0
        IBUFLEN=0
        CALL MIOBUFR(NIOTRFN,INUMB,IZBUFF,IZBUFF,IBUFLEN)
        CALL MIOSREC(NIOTRFN,-1,0,IMAXRECS,0,0)


!     ------------------------------------------------------------------

!*       2.    READ INCREMENTS.
!              ----------------

        IREC=IMAXRECS
        IB=LOC(ZBUF)
        ILEN=0
        CALL MIOREAD(NIOTRFN,IREC,ILEN,IB,'WAIT')


!     ------------------------------------------------------------------

!*       3.    COPY AND UNPACK SPECTRAL DATA
!              ---------------------------

        IPACK=NPCKFTR
        IEXPB=NEXPBTR
        ISTA=1
        IWRDS=(NS3D-NFPASS)*NSPEC2*NFLSUR
        CALL EMPTB(IWRDS,SPA3,ZBUF,IBLEN,ISTA,IPACK,IEXPB)
        IWRDS=NS2D*NSPEC2
        CALL EMPTB(IWRDS,SPA2,ZBUF,IBLEN,ISTA,IPACK,IEXPB)

        DEALLOCATE (ZBUF)

      ELSE

!*       4.    COPY INCREMENT
!              --------------

        SPA3(:,:,:) = SPA3I(:,:,:)
        SPA2(:,:)   = SPA2I(:,:)
        DEALLOCATE (SPA3I,SPA2I)

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RDRINC
