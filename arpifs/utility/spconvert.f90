      SUBROUTINE SPCONVERT(LDMODEL_TO_FILE)

      USE YOMSP    , ONLY : SPVOR    ,SPDIV
      USE YOMLAP   , ONLY : NVALUE   ,RLAPIN   ,RLAPDI
      USE YOMDIM   , ONLY : NSPEC2   ,NFLEVL   ,NFLSUR

#ifdef DOC

!**** *SPCONVERT*  - Spectral array conversion

!     Purpose.
!     --------
!        To convert model spectral fields into the fields actually written on file, 
!        NH variables are scaled.
!
!**   Interface.
!     ----------
!        *CALL* *SPCONVERT(LDMODEL_TO_FILE)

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
            SPVOR(JLEV,JJ)=SPVOR(JLEV,JJ)*RLAPIN(NVALUE(JJ)) ! VOR,DIV overwritten
            SPDIV(JLEV,JJ)=SPDIV(JLEV,JJ)*RLAPIN(NVALUE(JJ)) ! by PSI,KHY
          ENDDO
        ENDDO

      ELSE

!*       2.    FROM FILE FIELDS TO MODEL
!              -------------------------

        DO JLEV=1,NFLEVL
          DO JJ=1,NSPEC2
            SPVOR(JLEV,JJ)=SPVOR(JLEV,JJ)*RLAPDI(NVALUE(JJ))
            SPDIV(JLEV,JJ)=SPDIV(JLEV,JJ)*RLAPDI(NVALUE(JJ))
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPCONVERT
