      SUBROUTINE SUGWD(KULOUT,KLEV,PVAH,PVBH)

!**** *SUGWD* INITIALIZE COMMON YOEGWD CONTROLLING GRAVITY WAVE DRAG

!     PURPOSE.
!     --------
!           INITIALIZE YOEGWD, THE COMMON THAT CONTROLS THE
!           GRAVITY WAVE DRAG PARAMETRIZATION.

!**   INTERFACE.
!     ----------
!        CALL *SUGWD* FROM *SUPHEC*
!              -----        ------

!        EXPLICIT ARGUMENTS :
!        --------------------
!        KULOUT      : LOGICAL UNIT FOR THE OUTPUT
!        PVAH,PVBH   : VERTICAL COORDINATE TABLE
!        KLEV        : NUMBER OF MODEL LEVELS

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOEGWD

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MARTIN MILLER             *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 90-01-01       ALSO : 95-01-20
!     ------------------------------------------------------------------

      USE YOEGWD   , ONLY : NKTOPG   ,GFRCRIT  ,GRCRIT   ,GVCRIT   ,
     &            GKDRAG   ,GKWAKE   ,GHMAX    ,GRAHILO  ,GSIGCR   ,
     &            GSSEC    ,GTSEC    ,GVSEC

      IMPLICIT LOGICAL(L)

!      ----------------------------------------------------------------

      REAL PVAH(KLEV+1),PVBH(KLEV+1)

!*       1.    SET THE VALUES OF THE PARAMETERS
!              --------------------------------


      GHMAX=10000.

      ZSIGT=0.94
      ZPR  =80000.

!  As a security measure when running with few levels,
!  we force NKTOPG=KLEV to make sure it is defined

      NKTOPG=KLEV

      DO JK=KLEV,1,-1
        ZPM1R=0.5*(PVAH(JK)+PVAH(JK+1)+
     &   ZPR*(PVBH(JK)+PVBH(JK+1)))
        IF((ZPM1R/ZPR).GE.ZSIGT)THEN
          NKTOPG=JK
        ENDIF
      ENDDO

      GSIGCR=0.80

      GKDRAG =0.3
      GKWAKE =1.0

      GRCRIT =0.25
      GFRCRIT=0.5

      GRAHILO=1.
      GVCRIT =0.0


!      ----------------------------------------------------------------

!*       2.    SET VALUES OF SECURITY PARAMETERS
!              ---------------------------------


      GVSEC=0.10
      GSSEC=1.E-12

      GTSEC=1.E-07

!      ----------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGWD
