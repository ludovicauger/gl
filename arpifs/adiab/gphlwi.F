      SUBROUTINE GPHLWI(KPROMA,KSTART,KPROF
     &                 ,PLNPR,PALPH,PWW
     &                 )

!**** *GPHLWI* - to half-levels interpolation weights

!     Purpose.
!     --------
!           Compute weights for interpolation of winds to
!           half levels (in non-hydrostatic dynamics)

!**   Interface.
!     ----------
!        *CALL* *GPHLWI(

!        Explicit arguments :
!        --------------------


!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        Interpolation from full-levels using logaritmic pressure profile
!        Then modify values on the top and bottom using boundary condition
!        (at the bottom free-slip condition)
!        Store the weights of vertical interpolation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Radmila Bubnova,  CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : November 1997
!     ------------------------------------------------------------------
      USE YOMDIM   , ONLY : NFLEVG


!*       0.    ARGUMENTS.
!              ----------
      REAL PLNPR (KPROMA,NFLEVG), PALPH (KPROMA,NFLEVG)

      REAL PWW   (KPROMA,NFLEVG)

!     ------------------------------------------------------------------

      DO JROF=KSTART,KPROF
        DO JLEV=1, NFLEVG - 1

          PWW(JROF,JLEV)=(PLNPR(JROF,JLEV+1)-PALPH(JROF,JLEV+1))
     &         /(PLNPR(JROF,JLEV+1)-PALPH(JROF,JLEV+1)+PALPH(JROF,JLEV))

        ENDDO
      ENDDO

!     ------------------------------------------------------------------


      DO JROF=KSTART,KPROF

!* Bottom half level: 

        PWW(JROF,NFLEVG) = 0.

      ENDDO

      RETURN
      END SUBROUTINE GPHLWI
