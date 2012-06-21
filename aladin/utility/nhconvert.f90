      SUBROUTINE NHCONVERT(LDMODEL_TO_FILE)

      USE YOMSP    , ONLY : SPSPD    ,SPSVD
      USE YOMLAP   , ONLY : NVALUE   ,RLAPIN   ,RLAPDI
      USE YOMDYN   , ONLY : SITLAF   ,SIDPHI
      USE YOMDIM   , ONLY : NFLEVL   ,NSPEC2

#ifdef DOC

!**** *NHCONVERT*  - Spectral array conversion

!     Purpose.
!     --------
!        To convert model spectral fields into the fields actually written on file, 
!        and vice-versa.
!        NH variables are scaled in model, unscaled in file.
!
!**   Interface.
!     ----------
!        *CALL* *NHCONVERT(LDMODEL_TO_FILE)

!        Explicit arguments :
!        --------------------
!           LDMODEL_TO_FILE : .TRUE. to convert from model to file
!                             .FALSE. to convert from file to model


!        Implicit arguments :
!        --------------------
!        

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
!        R. El Khatib  *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 98-03-30
!     ------------------------------------------------------------------
#endif

      LOGICAL,     INTENT(IN) :: LDMODEL_TO_FILE

!      -----------------------------------------------------------


      IF (LDMODEL_TO_FILE) THEN
 
!*       1.    FROM MODEL FIELDS TO FILE
!              -------------------------

        DO JLEV=1,NFLEVL
          DO JJ=1,NSPEC2
            SPSPD(JLEV,JJ)=SPSPD(JLEV,JJ)*SITLAF(JLEV)
            SPSVD(JLEV,JJ)=SPSVD(JLEV,JJ)*SIDPHI(JLEV)
          ENDDO
        ENDDO

      ELSE

!*       2.    FROM FILE FIELDS TO MODEL
!              -------------------------

        DO JLEV=1,NFLEVL
          DO JJ=1,NSPEC2
            SPSPD(JLEV,JJ)=SPSPD(JLEV,JJ)/SITLAF(JLEV)
            SPSVD(JLEV,JJ)=SPSVD(JLEV,JJ)/SIDPHI(JLEV)
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE NHCONVERT
