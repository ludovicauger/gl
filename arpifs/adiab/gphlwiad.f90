      SUBROUTINE GPHLWIAD(KPROMA,KSTART,KPROF
     &                 ,PLNPR5,PALPH5,PWW5,PLNPR0,PALPH0,PWW0)

!**** *GPHLWIAD* - to half-levels interpolation weights for
!                  adjoint model

!     Purpose.
!     --------
!           Compute weights for interpolation of winds to
!           half levels (in non-hydrostatic dynamics)

!**   Interface.
!     ----------
!        *CALL* *GPHLWITL(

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
!        Martin Charron,  CNRM/GMAP - visiteur

!     Modifications.
!     --------------
!        Original : November 1998
!     ------------------------------------------------------------------
      USE YOMDIM   , ONLY : NFLEVG


!*       0.    ARGUMENTS.
!              ----------
      REAL PLNPR0 (KPROMA,NFLEVG), PALPH0 (KPROMA,NFLEVG)
      REAL PLNPR5 (KPROMA,NFLEVG), PALPH5 (KPROMA,NFLEVG)
      REAL PWW0   (KPROMA,NFLEVG)
      REAL PWW5   (KPROMA,NFLEVG)

!     ------------------------------------------------------------------

      DO JROF=KPROF,KSTART,-1
!* Bottom half level:
        PWW5(JROF,NFLEVG) = 0.
        PWW0(JROF,NFLEVG) = 0.
      ENDDO

      DO JROF=KPROF,KSTART,-1
        DO JLEV= NFLEVG - 1 , 1, -1
          PWW5(JROF,JLEV)=(PLNPR5(JROF,JLEV+1)-PALPH5(JROF,JLEV+1))
     &         /(PLNPR5(JROF,JLEV+1)-PALPH5(JROF,JLEV+1)+
     &           PALPH5(JROF,JLEV))
          PLNPR0(JROF,JLEV+1)=PLNPR0(JROF,JLEV+1)+
     &       PALPH5(JROF,JLEV)/(PLNPR5(JROF,JLEV+1)-PALPH5(JROF,JLEV+1)+
     &         PALPH5(JROF,JLEV))**2 * PWW0(JROF,JLEV)
          PALPH0(JROF,JLEV+1)=PALPH0(JROF,JLEV+1)-
     &       PALPH5(JROF,JLEV)/(PLNPR5(JROF,JLEV+1)-PALPH5(JROF,JLEV+1)+
     &         PALPH5(JROF,JLEV))**2 * PWW0(JROF,JLEV)
          PALPH0(JROF,JLEV  )=PALPH0(JROF,JLEV  )-
     &       (PLNPR5(JROF,JLEV+1)-PALPH5(JROF,JLEV+1))
     &       /(PLNPR5(JROF,JLEV+1)-PALPH5(JROF,JLEV+1)+
     &         PALPH5(JROF,JLEV))**2 * PWW0(JROF,JLEV)
          PWW0(JROF,JLEV)=0.
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPHLWIAD
