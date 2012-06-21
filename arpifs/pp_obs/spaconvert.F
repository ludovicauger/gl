      SUBROUTINE SPACONVERT(LDMODEL_TO_FILE)

      USE YOMCT0   , ONLY : LELAM    ,LNHDYN

#ifdef DOC

!**** *SPACONVERT*  - Spectral array conversion

!     Purpose.
!     --------
!        To convert model spectral fields into the fields actually written on file, 
!        and vice-versa.
!        Arpege/Ifs : Vor/Div in model is Psi/Khi in file
!        Aladin     : Vor/Div + mean wind in model is geographical wind in file
!        Both       : NH variables are scaled.
!
!**   Interface.
!     ----------
!        *CALL* *SPACONVERT(LDMODEL_TO_FILE)

!        Explicit arguments :
!        --------------------
!           LDMODEL_TO_FILE : .TRUE. to convert from model to file


!        Implicit arguments :
!        --------------------
!        None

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
      LOGICAL                 :: LLUNSCALE

!      -----------------------------------------------------------


      IF (LELAM) THEN
        CALL ESPCONVERT(LDMODEL_TO_FILE)
      ELSE
        CALL SPCONVERT(LDMODEL_TO_FILE)
      ENDIF

      IF (LNHDYN) THEN
        LLUNSCALE=LDMODEL_TO_FILE
        CALL NHCONVERT(LLUNSCALE)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPACONVERT
