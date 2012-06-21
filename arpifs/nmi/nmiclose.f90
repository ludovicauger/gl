      SUBROUTINE NMICLOSE


      USE YOMCT0   , ONLY : LIOHOU   ,LIOPIN
      USE YOMNMIA  , ONLY : LRPIMP   ,LNOINI
      USE YOMIOS   , ONLY : NIOSPH   ,NIOHOU   ,NIOPIN

#ifdef DOC

!**** *NMICLOSE* - ROUTINE TO CLOSE NMI MIO fILES

!     Purpose.   TO CLOSE MIO FILES CONTAINING NMI HELP ARRAYS,
!     --------   SO THAT THEY CAN BE SAVED AND RE-USED

!**   Interface.
!     ----------
!        *CALL* *NMICLOSE*

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments : YOMCT0,YOMNMIA,YOMIOS
!        --------------------

!     Method.
!     -------

!     Externals.      MIOCLOSE
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentaion of the MIO package

!     Author.
!     -------
!        D. Giard  *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 93-06-15
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      IF (LIOHOU.AND..NOT.LNOINI) THEN
        CALL MIOCLOSE(NIOSPH,'KEEP')
        CALL MIOCLOSE(NIOHOU,'KEEP')
      ENDIF
      IF (LIOPIN.AND..NOT.LNOINI.AND.LRPIMP) THEN
        CALL MIOCLOSE(NIOPIN,'KEEP')
      ENDIF

      RETURN
      END SUBROUTINE NMICLOSE
