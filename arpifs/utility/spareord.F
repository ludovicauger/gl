      SUBROUTINE SPAREORD(KFLEV,PSPFILE,PSPBUF,LD_FILE_TO_MODEL)


      USE YOMDIM   , ONLY : NSMAX    ,NSEFRE   ,NSPEC2G
      USE YOMLAP   , ONLY : NSPINDX  ,NSPZERO
      USE YOMCT0   , ONLY : LMESSP
      USE YOMMPG   , ONLY : NDIM0G

#ifdef DOC

!**** *SPAREORD*  - Reorder spectral data from old to new (grib-like) ordering
!                  or the reverse.

!     Purpose.
!     --------
!           Reorder spectral data structure from file ordering to model ordering 
!           or vice-versa.
!           SM : model ordering is the global spectrum ordering used in the model.
:           DM : model ordering is the ordering suitable for distribution.

!**   Interface.
!     ----------
!        *CALL* *SPAREORD

!        Explicit arguments :
!        --------------------
!        PSPFILE          : Spectral array ready to be used for file
!        PSPBUF           : Spectral (buffer) array ready to be used in model
!        KFLEV            : Number of fields
!        LD_FILE_TO_MODEL : .TRUE. to order from file to model data structure

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     None

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-06-10
!        R. El Khatib : 98-02-13 : direct and reverse order ; DM aspect.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      LOGICAL, INTENT(IN) :: LD_FILE_TO_MODEL
      INTEGER, INTENT(IN) :: KFLEV
      REAL, INTENT(INOUT) :: PSPFILE(KFLEV,NSEFRE),PSPBUF(KFLEV,NSPEC2G)

!     ------------------------------------------------------------------

!*       1.   Rearrange spectral data structure 
!             ---------------------------------

      IF (LMESSP) THEN

        DO JLEV=1,KFLEV
          II=0
          DO JN=0,NSMAX
            IF (LD_FILE_TO_MODEL) THEN
              DO JM=-JN,JN
                IM=ABS(JM)
                IF (JM.LT.0) THEN
                  ISP=NDIM0G(IM)+(JN-IM)*2 +1
                ELSE
                  ISP=NDIM0G(IM)+(JN-IM)*2
                ENDIF 
                II = II + 1
                PSPBUF(JLEV,ISP)=PSPFILE(JLEV,II)
                IF (JM.EQ.0) THEN
                  PSPBUF(JLEV,ISP+1)=0.0 
                ENDIF
              ENDDO
            ELSE
              DO JM=-JN,JN
                IM=ABS(JM)
                IF (JM.LT.0) THEN
                  ISP=NDIM0G(IM)+(JN-IM)*2 +1
                ELSE
                  ISP=NDIM0G(IM)+(JN-IM)*2
                ENDIF
                II = II + 1
                PSPFILE(JLEV,II)=PSPBUF(JLEV,ISP)
              ENDDO
            ENDIF 
          ENDDO
        ENDDO

      ELSE

        DO JLEV=1,KFLEV
          IF (LD_FILE_TO_MODEL) THEN
            DO JSP=1,NSEFRE
              PSPBUF(JLEV,NSPINDX(JSP))=PSPFILE(JLEV,JSP)
            ENDDO
            DO JN=0,NSMAX
              PSPBUF(JLEV,NSPZERO(JN))=0.
            ENDDO
          ELSE
            DO JSP=1,NSEFRE
              PSPFILE(JLEV,JSP)=PSPBUF(JLEV,NSPINDX(JSP))
            ENDDO
          ENDIF
        ENDDO

      ENDIF
     

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPAREORD
