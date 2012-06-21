      SUBROUTINE WRSPEC

!**** *WRSPEC*  - write out spectral arrays

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *WRSPEC

!        Explicit arguments :      None.
!        --------------------


!        Implicit arguments :      None.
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
!        M.Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-11-18
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 98-30-30 R. El Khatib save aladin mean wind
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LIOSPEC  ,LALLOPR  ,LELAM
      USE YOMDIM   , ONLY : NFLSUR   ,NSPEC2   ,NS3D     ,NS2D
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPA3SAVE ,SPA2SAVE
      USE YOMIOS   , ONLY : NIOSPEC

      IMPLICIT LOGICAL(L)
      INTEGER LOC

      DATA LLFIRST /.TRUE./

!     ------------------------------------------------------------------

!*       1.    OPEN FILES
!              ----------


!        1.2   open files

      IF(LIOSPEC) THEN
        IMAXRECS=2
        IUSERS  =1
        INUMB=1
        IZBUFF=0
        IBUFLEN=0
        CALL MIOBUFR(NIOSPEC,INUMB,IZBUFF,IZBUFF,IBUFLEN)
        CALL MIOSREC(NIOSPEC,-1,0,IMAXRECS,0,0)


!     ------------------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA
!              -------------------

        IREC=1
        IB  =LOC(SPA3)
        ILEN=NS3D*NSPEC2*NFLSUR
        CALL MIOWRITE(NIOSPEC,IREC,ILEN,IB,'WAIT')
        IREC=2
        IB  =LOC(SPA2)
        ILEN=NS2D*NSPEC2
        CALL MIOWRITE(NIOSPEC,IREC,ILEN,IB,'WAIT')

!     ------------------------------------------------------------------

!*       3.    COPY SPECTRAL DATA
!              ------------------
      ELSE
        IF (.NOT.ALLOCATED(SPA3SAVE)) THEN
          ALLOCATE (SPA3SAVE(NFLSUR,NSPEC2,NS3D))
          IF (LLFIRST.OR.LALLOPR) THEN 
            WRITE(NULOUT,9) 'SPA3SAVE ',SIZE(SPA3SAVE ),SHAPE(SPA3SAVE)
          ENDIF
        ENDIF
        IF (.NOT.ALLOCATED(SPA2SAVE)) THEN 
          ALLOCATE(SPA2SAVE(NSPEC2,NS2D))
          IF (LLFIRST.OR.LALLOPR) THEN
            WRITE(NULOUT,9) 'SPA2SAVE ',SIZE(SPA2SAVE ),SHAPE(SPA2SAVE)
            LLFIRST=.FALSE.
          ENDIF
        ENDIF

        SPA3SAVE(:,:,:)=SPA3(:,:,:)
        SPA2SAVE(:,:)=SPA2(:,:)
      ENDIF   

!     ------------------------------------------------------------------

!*       4.    COPY ALADIN MEAN WIND
!              ---------------------

      IF (LELAM) THEN
        CALL EUVCOPY(.FALSE.)
      ENDIF
!     ------------------------------------------------------------------

 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

      RETURN
      END SUBROUTINE WRSPEC
