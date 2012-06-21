      SUBROUTINE EINTFAC(PUVAVG,KSIGN)

!**** *EINTFAC*- Interface between global spectral array(s) specific
!                for ALADIN and local ones

!     Purpose.
!     --------
!     COPIES GLOBAL ALADIN SPECTRAL ARRAY TO ARRAY FROM ARGUMENT
!     OR THE OTHER WAY ROUND
!**   Interface.
!     ----------
!        *CALL* *EINTFAC

!        Explicit arguments :
!        --------------------
!                            PUVAVG : INTERFACE ARRAY FOR SPA1
!                            KSIGN  : DIRECTION OF COPY
!                                     +1: FROM GLOB. TO LOC.
!                                     -1: FROM LOC. TO GLOB.
!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------


!     Externals.
!     ----------
!     Reference.
!     ----------

!     ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------

!       Gabor Radnoti GMAP/MICECO

!     Modifications.
!     --------------
!        Original : 92-12-24
!        Checked  : 95-05-04  F90-LD
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEV
      USE YEMSP    , ONLY : SPA1

      REAL PUVAVG(NFLEV,2)


!*       1. Copy
!           ----



      IF (KSIGN.NE.1.AND.KSIGN.NE.-1) THEN
        WRITE(6,*) ' KSIGN MUST BE 1 OR -1 IN *EINTFAC*'
        CALL ABOR1
      ENDIF
      IF (KSIGN.EQ.1) THEN
        DO JLEV=1,NFLEV
          PUVAVG(JLEV,1) = SPA1(JLEV,1)
          PUVAVG(JLEV,2) = SPA1(JLEV,2)
        ENDDO 
      ELSE
        DO JLEV=1,NFLEV
          SPA1(JLEV,1) = PUVAVG(JLEV,1)
          SPA1(JLEV,2) = PUVAVG(JLEV,2)
        ENDDO
      ENDIF
      RETURN
      END SUBROUTINE EINTFAC
