      SUBROUTINE WRINC

!**** *WRINC*  - writes out the increments x-xb

!     Purpose.
!     --------
!     Write out the increments

!**   Interface.
!     ----------
!        *CALL* *WRINC

!        Explicit arguments :      none
!        --------------------


!        Implicit arguments :      The state varaibles of the model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Florence Rabier  from WRTRA *ECMWF*

!     Modifications.
!     --------------
!        Original : 94-07-04
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 96-08-01 M. Fisher  - Make I/O optional
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NSTART   ,NSTOP    ,LALLOPR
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
#include "fillb.h"
      END INTERFACE

      DATA LLFIRST /.TRUE./

!     ------------------------------------------------------------------

      IF (LIORINC) THEN

!*       0.1   DEFINE LENGTH OF BUFFER.
!              ------------------------

        IBLEN=((NS3D*NSPEC2*NFLSUR+NS2D*NSPEC2+
     &          NTLPLEN-1)/512+1)*512


        ALLOCATE (ZBUF(IBLEN))


!*       1.    PREPARE INCREMENT FILE.
!              -----------------------

        IMAXRECS=NSTOP-NSTART+NITNMI+2
        INUMB=1
        IZBUFF=0
        IBUFLEN=0
        CALL MIOBUFR(NIOTRFN,INUMB,IZBUFF,IZBUFF,IBUFLEN)
        CALL MIOSREC(NIOTRFN,-1,0,IMAXRECS,0,0)

!     ------------------------------------------------------------------

!*       2.    COPY AND PACK SPECTRAL DATA
!              ---------------------------

        IPACK=NPCKFTR
        IEXPB=NEXPBTR
        ISTA=1
        IWRDS=(NS3D-NFPASS)*NSPEC2*NFLSUR
        CALL FILLB(IWRDS,SPA3,ZBUF,IBLEN,ISTA,IPACK,IEXPB)
        IWRDS=NS2D*NSPEC2
        CALL FILLB(IWRDS,SPA2,ZBUF,IBLEN,ISTA,IPACK,IEXPB)

!     ------------------------------------------------------------------

!*       3.    WRITE INCREMENT
!              ---------------

        IREC=IMAXRECS
        ILEN=ISTA-1
        ILEN=((ILEN-1)/512+1)*512
        IB=LOC(ZBUF)
        CALL MIOWRITE(NIOTRFN,IREC,ILEN,IB,'WAIT')

        DEALLOCATE (ZBUF)

      ELSE

!*       4.    SAVE INCREMENT IN MEMORY
!              ------------------------

        IF (.NOT.ALLOCATED(SPA3I)) THEN
          ALLOCATE (SPA3I(NFLSUR,NSPEC2,NS3D))
          IF (LLFIRST.OR.LALLOPR) THEN 
            WRITE(NULOUT,9) 'SPA3I ',SIZE(SPA3I ),SHAPE(SPA3I)
          ENDIF
        ENDIF
        IF (.NOT.ALLOCATED(SPA2I)) THEN 
          ALLOCATE(SPA2I(NSPEC2,NS2D))
          IF (LLFIRST.OR.LALLOPR) THEN
            WRITE(NULOUT,9) 'SPA2I ',SIZE(SPA2I ),SHAPE(SPA2I)
            LLFIRST=.FALSE.
          ENDIF
        ENDIF

        SPA3I(:,:,:) = SPA3(:,:,:)
        SPA2I(:,:)   = SPA2(:,:)

      ENDIF

!     ------------------------------------------------------------------

 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END SUBROUTINE WRINC
