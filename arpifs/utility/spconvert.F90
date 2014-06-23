SUBROUTINE SPCONVERT(LDMODEL_TO_FILE, YDSPEC)

!**** *SPCONVERT*  - Spectral array conversion

!     Purpose.
!     --------
!        To convert model spectral fields into the fields actually written on file, 
!        NH variables are scaled.

!**   Interface.
!     ----------
!        *CALL* *SPCONVERT(LDMODEL_TO_FILE)

!        Explicit arguments :
!        --------------------
!           LDMODEL_TO_FILE : .TRUE. to convert from model to file
!                             .FALSE. to convert from file to model

!        Implicit arguments :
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
!        R. El Khatib  *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 98-03-30
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLAP   , ONLY : YRLAP
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE

LOGICAL           ,INTENT(IN)    :: LDMODEL_TO_FILE 
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC

INTEGER(KIND=JPIM) :: JJ, JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------

ASSOCIATE(NFLEVL=>YRDIMV%NFLEVL, &
 & NSPEC2=>YRDIM%NSPEC2)
IF (LHOOK) CALL DR_HOOK('SPCONVERT',0,ZHOOK_HANDLE)
IF (LDMODEL_TO_FILE) THEN

!*       1.    FROM MODEL FIELDS TO FILE
!              -------------------------

  DO JLEV=1,NFLEVL
!OCL NOVREC
    DO JJ=1,NSPEC2
!     VOR,DIV overwritten by PSI,KHY
      YDSPEC%VOR(JLEV,JJ)=YDSPEC%VOR(JLEV,JJ)*YRLAP%RLAPIN(YRLAP%NVALUE(JJ))
      YDSPEC%DIV(JLEV,JJ)=YDSPEC%DIV(JLEV,JJ)*YRLAP%RLAPIN(YRLAP%NVALUE(JJ))
    ENDDO
  ENDDO

ELSE

!*       2.    FROM FILE FIELDS TO MODEL
!              -------------------------

  DO JLEV=1,NFLEVL
!OCL NOVREC
    DO JJ=1,NSPEC2
      YDSPEC%VOR(JLEV,JJ)=YDSPEC%VOR(JLEV,JJ)*YRLAP%RLAPDI(YRLAP%NVALUE(JJ))
      YDSPEC%DIV(JLEV,JJ)=YDSPEC%DIV(JLEV,JJ)*YRLAP%RLAPDI(YRLAP%NVALUE(JJ))
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPCONVERT',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SPCONVERT
