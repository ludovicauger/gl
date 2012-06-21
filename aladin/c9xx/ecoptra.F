      SUBROUTINE ECOPTRA(CDCONF)

!**** *ECOPTRA*  - copies the trajectory of the model
!                     the mean for ALADIN
!     Purpose.
!     --------
!     Copy the trajectory

!**   Interface.
!     ----------
!        *CALL* *ECOPTRA(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      The additional state variables (the means
!                                 of u and v) of the ALADIN model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!      ALADIN internal documentation around TL and AD

!     Author.
!     -------
!           Andras Horanyi CNRM/GMAP/EXT (based on COPTRA)

!     Modifications.
!     --------------
!        Original : 95-07-19
!        Modified : 97-05-23 L.Dragulanescu  -for conf. 801 with L801TL

!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NTRALO   ,NSTART   ,NSTOP
      USE YOMCT3   , ONLY : NSTEP    ,NSPLI
      USE YOMDIM   , ONLY : NFLEV
      USE YEMSP    , ONLY : SPA1     ,SP5A1    ,SP7A1
      USE YEMSPT   , ONLY : SPA1T
      USE YEMSPT7  , ONLY : SPA1T7
      USE YOMVAR   , ONLY : LTRREF

      IMPLICIT LOGICAL(L)

      CHARACTER*1 CDCONF

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    WRITE TRAJECTORY IN CORE.
!              -------------------------

      IF(.NOT.LTRREF)THEN
        IF(NTRALO.EQ.1)THEN
          IF(CDCONF.EQ.'T')THEN
            WRITE(UNIT=NULOUT,FMT='('' WRITE THE TRAJECTORY IN CORE''
     &       ,'' NSTEP= '',I5,'' NSPLI = '',I5,2X,2I5)')
     &       NSTEP,NSPLI,NSTART,NSTOP

!*       1.1   COPY SPECTRAL MEAN FIELDS
            DO JVAR=1,2
              DO JLEV=1,NFLEV
                SPA1T(JLEV,JVAR,NSTEP,NSPLI)=SPA1(JLEV,JVAR)
              ENDDO
            ENDDO

!     ------------------------------------------------------------------

!*       2.    READ TRAJECTORY IN CORE.
!              ------------------------

          ELSEIF(CDCONF.EQ.'B'.OR.CDCONF.EQ.'V')THEN
            WRITE(UNIT=NULOUT,FMT='('' READ  THE TRAJECTORY IN CORE''
     &       ,'' NSTEP= '',I5,'' NSPLI = '',I5,2X,2I5)')
     &       NSTEP,NSPLI,NSTART,NSTOP
            DO JVAR=1,2
              DO JLEV=1,NFLEV
                SP5A1(JLEV,JVAR)=SPA1T(JLEV,JVAR,NSTEP,NSPLI)
              ENDDO
            ENDDO
          ENDIF
        ELSEIF(NTRALO.EQ.0)THEN
          WRITE(UNIT=NULOUT,FMT='('' ERROR NTRALO, COPY NOT MADE'')')
        ELSE
          CALL ABOR1('COPTRA')
        ENDIF
!     ------------------------------------------------------------------

      ELSE
!*       3.    WRITE Reference (needed for Jb) IN CORE.
!              ----------------------------------------

        IF(CDCONF.EQ.'T')THEN
          WRITE(UNIT=NULOUT,FMT='('' WRITE THE Reference IN CORE''
     &     ,'' NSTEP= '',I5,2X,2I5)')
     &     NSTEP,NSTART,NSTOP
          DO JVAR=1,2
            DO JLEV=1,NFLEV
              SPA1T7(JLEV,JVAR,NSTEP)=SPA1(JLEV,JVAR)
            ENDDO
          ENDDO

!     ------------------------------------------------------------------

!*       4.    Read Reference (needed for Jb) IN CORE.
!              ----------------------------------------

        ELSEIF(CDCONF.EQ.'B')THEN
          WRITE(UNIT=NULOUT,FMT='('' READ  THE Reference IN CORE''
     &     ,'' NSTEP= '',I5,2X,2I5)')
     &     NSTEP,NSTART,NSTOP
!C
          DO JVAR=1,2
            DO JLEV=1,NFLEV
              SP7A1(JLEV,JVAR)=SPA1T7(JLEV,JVAR,NSTEP)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------



      RETURN
      END SUBROUTINE ECOPTRA
