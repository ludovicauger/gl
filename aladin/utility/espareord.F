      SUBROUTINE ESPAREORD(KFLEV,PSPFILE,PSPBUF,LD_FILE_TO_MODEL)


      USE YOMDIM   , ONLY : NSMAX    ,NMSMAX    ,NSEFRE   ,NSPEC2G
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMCT0   , ONLY : LMESSP
      USE YOMMPG   , ONLY : NDIM0G

#ifdef DOC

!**** *ESPAREORD*  - Reorder spectral data from old to new (grib-like) ordering
!                  or the reverse.

!     Purpose.
!     --------
!           Reorder spectral data structure from file ordering to model ordering 
!           or vice-versa.
!           SM : model ordering is the global spectrum ordering used in the model.
:           DM : model ordering is the ordering suitable for distribution.

!**   Interface.
!     ----------
!        *CALL* *ESPAREORD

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

      INTEGER ISNAX(0:NMSMAX),ISMAX(0:NSMAX)
!     ------------------------------------------------------------------

!*       1.   Rearrange spectral data structure 
!             ---------------------------------

      IF (LMESSP) THEN

        CALL ELLIPS(NSMAX,NMSMAX,ISNAX,ISMAX)
        DO JLEV=1,KFLEV
          II=0
          DO JN=0,NSMAX
            DO JM=0,ISMAX(JN)
              IF (LD_FILE_TO_MODEL) THEN
                DO IFTM=0,3
                  ISP=NDIM0G(JM)+4*JN+IFTM
                  II=II+1
                  PSPBUF(JLEV,ISP)=PSPFILE(JLEV,II)
                ENDDO
              ELSE
                DO IFTM=0,3
                  ISP=NDIM0G(JM)+4*JN+IFTM
                  II=II+1
                  PSPFILE(JLEV,II)=PSPBUF(JLEV,ISP)
                ENDDO
              ENDIF 
            ENDDO
          ENDDO
        ENDDO

      ELSE

        DO JLEV=1,KFLEV
          IF (LD_FILE_TO_MODEL) THEN
            DO JSP=1,NSEFRE
              PSPBUF(JLEV,NSPINDX(JSP))=PSPFILE(JLEV,JSP)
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
      END SUBROUTINE ESPAREORD
